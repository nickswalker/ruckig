# Profile strategy audit

Systematic enumeration of which profile shapes Ruckig's Step 1 searches can
produce and which acceptance conditions `Profile::check` verifies, per control
interface. The purpose is to make search-space holes visible as missing table
cells instead of as surprise inputs that throw, return limit-violating
trajectories, or return needlessly slow profiles.

Reference issue: [#213](https://github.com/pantor/ruckig/issues/213).

## Third-order position interface (`PositionThirdOrderStep1`)

Search sweeps (both direction parameterizations each):

| Strategy | Families emitted |
|---|---|
| `time_all_vel` | `ACC0_ACC1_VEL`, `ACC1_VEL`, `ACC0_VEL`, `VEL` |
| `time_acc0_acc1` | `ACC0_ACC1` (two solutions) |
| `time_all_none_acc0_acc1` | `NONE`, `ACC0`, `ACC1` (per-root candidates) |
| two-step fallbacks (`time_none/acc0/vel/acc1_vel_two_step`) | single-ramp repairs when no full profile was found |
| `time_all_single_step` | zero-limits special case |

Coverage: all eight `ReachedLimits` families are attempted; candidates are
built and accepted per root, both direction parameterizations are searched.
Gaps: none known in family coverage; see validation gaps below.

## Third-order velocity interface (`VelocityThirdOrderStep1`)

| Strategy | Families emitted |
|---|---|
| `time_none` | `NONE` (two closed-form solutions) |
| `time_acc0` | `ACC0` |
| `time_all_single_step` | zero-limits special case |

Missing relative to the position interface:

| Missing family / mechanism | Consequence |
|---|---|
| `ACC1`, `ACC0_ACC1`, `VEL`, `ACC0_VEL`, `ACC1_VEL` | inputs whose time-optimal profile holds an acceleration plateau on the target side, or cruises at the velocity limit, get no candidate of that shape |
| `UDUD` sign class | every candidate is built as `UDDU`; profiles that must start by *decreasing* acceleration while saturated at the velocity limit cannot be expressed |
| fallback strategies | inputs that need a repair shape throw instead of solving |

This is the root cause of #213: with `v0 = vMax`, `a0 < 0`, the searched
families produce exactly one acceptable candidate -- a `UDDU` `NONE` profile
whose first jerk-up phase pushes velocity past `vMax` mid-phase -- and the
validator (below) never tests for that, so the limit-violating profile is
returned as the answer.

## Acceptance conditions (`Profile::check*`)

| Check | position `check<>` | velocity `check_for_velocity` |
|---|---|---|
| phase times non-negative (with snapping) | yes | yes |
| total time bound | yes | yes |
| required plateau phases present | yes (per `ReachedLimits`) | partial (`ACC0` only) |
| acceleration within limits | boundaries `a[1],a[3],a[5]` (monotone within jerk phases ⇒ sufficient) | boundaries `a[1],a[3],a[5]` (same argument) |
| velocity within limits | boundary values `v[3..6]` **plus interior extremum test for `i > 1`** | **not tested anywhere** |
| target state reached | yes | yes |

Two structural validation gaps follow:

1. `check_for_velocity` never compares any velocity against `vMax`/`vMin`.
   Compliance is implicit: it holds only if the search happens to emit shapes
   that respect the limit. Any input that steers the search outside that
   assumption produces a silently limit-violating trajectory (#213).
2. The position interface's interior-extremum test skips `i <= 1`, so an early
   -phase velocity excursion (phase 0 or 1) passes `check<>` as well; the same
   blind spot exists for the first jerk phase of velocity-interface profiles.

## Quantified findings (validation-oracle sweep, 2000 random velocity inputs)

Classification: **A** = initial state and target both inside the limits, yet
the returned trajectory violates a limit (solver bug); **B** = target outside
the limits, accepted and chased through the limits (missing input validation);
**C** = initial state outside the limits with violations persisting after the
brake phase.

    A: 270 / 2000   (13.5%)
    B: 559 / 2000   (28.0%)
    C: 124 / 2000   (6.2%)

Root causes, in fix order:

1. **B -- `validate` never checks velocity-interface targets against the
   limits.** The target-state checks sit inside the `ControlInterface::Position`
   branch; for the velocity interface only NaN tests run. Fix: mirror the
   position checks (`vf` within `[vMin, vMax]`, `af` within `[aMin, aMax]`).
2. **A -- `check_for_velocity` contains no velocity-limit test**, so any
   candidate shape the search emits is accepted regardless of mid-phase
   overshoot (#213 peaks at exactly `vMax + aMax^2/(2*jMax)`-class values).
   Fix: thread `vMax/vMin` into the search and reject candidates whose phase
   boundaries or interior extrema leave the box. This alone converts the
   failures into errors (safe, but the inputs still do not solve).
3. **The search itself lacks profile families that feasible inputs need.**
   This does *not* apply to #213's input itself -- the Resolution section
   below proves that input infeasible -- but to a measurable share of random
   inputs: ~5% fail explicitly and ~14% solve measurably slower than the
   reference optimum because `VelocityThirdOrderStep1` searches only
   `NONE`/`ACC0` shapes in both direction parameterizations. The complete fix
   is a family extension comparable to the position interface's table above;
   newer upstream versions rewrote this area and are the natural reference.

## Resolution (landed on `bug-surface`)

**The #213 body input is infeasible, and the "~6.4 s hand construction" recorded
above was wrong** (its second segment drives acceleration to +5 > aMax before
the velocity recovers; three independent numeric searches -- closed-form
per-pattern enumeration, multistart Newton over all durations, and the
reference enumerator -- agree that no valid trajectory exists for any pattern
length up to 8). Proof of infeasibility for *any* jerk-bounded trajectory
reaching `(vf, af) = (4, -3)` under `v <= vMax = 5`:

Let `t*` be the last instant with `a(t*) = 0` (such an instant must exist:
otherwise the acceleration stays negative forever, and applying the descent
bound below at its last maximum `m in [a_f, 0)` gives
`v >= vf + (af^2 - m^2) / (2 jMax) >= 5.33 > vMax`). After `t*`, `a < 0`, and
reaching `af = -3` from `a = 0` with `|da/dt| <= jMax` costs at least
`af^2 / (2 jMax)` of velocity loss (the fastest possible drop). Hence
`v(t*) >= vf + af^2 / (2 jMax) = 4 + 9/6 = 5.5 > vMax`: every such trajectory
violates the limit mid-flight. ∎

The same argument in reverse shows why the searched families produced exactly
one acceptable candidate: the only profiles reaching the target ignore the
velocity box, and `check_for_velocity` never tested for it.

Landed changes:

1. `Profile::check_for_velocity` now takes `vMax/vMin` and rejects candidates
   whose phase-boundary velocities or interior velocity extrema leave the box,
   with entry-latching semantics matching the oracle for out-of-box starts.
2. `InputParameter::validate` runs the velocity-limit checks (limit sanity,
   target inside `[vMin, vMax]`, current state optionally) for the velocity
   interface too; previously the whole block sat inside the
   `ControlInterface::Position` branch.
3. `max_velocity` now defaults to `infinity()` like the other limits; it was
   left uninitialized (`InputParameter<3>` members are stack storage), and the
   velocity interface ignored it entirely.

Consequences: #213's input returns `Result::ErrorExecutionTimeCalculation`
(explicit safe failure) instead of a velocity-violating profile;
#213-comment still solves. Random-test inputs whose current/target state
necessarily violates the limits (unavoidable excursion `>= a^2/(2 jMax)`) are
accepted as explicit errors via `velocity_input_necessarily_violates` in
`test/test_target.cpp`; a feasible input failing to solve still fails the
tests.

## Enumerator sweep results (6000 structured random inputs, seeds 42/43/44)

| Class | Count | Share | Disposition |
|---|---|---|---|
| clean | 1749 | 29.2% | -- |
| rejected-invalid | 2287 | 38.1% | Correct: target outside limits (finding B, fixed) |
| both-miss, provably infeasible | 631 | 10.5% | Consistent refusal (boundary-doom criterion) |
| suboptimal | 826 | 13.8% | Known limitation: velocity Step 1 family hole |
| missed solution | 279 | 4.7% | Same root cause; now explicit errors instead of silent violations |
| violated (post-entry) | 71 | 1.2% | All have out-of-box initial states (class C, see below) |
| both-miss, open | 154 | 2.6% | Sampled 4: independent Newton search finds nothing up to 6 segments -- infeasible by subtler arguments (e.g. the descent bound above) |
| unverified | 3 | 0.05% | Reference coverage gap, negligible |

The family hole remains the dominant real defect: feasible inputs either fail
explicitly (~5%) or solve 2%-40% slower than the reference optimum (~14%).
Closing it needs the velocity Step 1 family table brought to parity with the
position interface (newer upstream versions did exactly that rewrite); that is
a rewrite-scale change outside this branch's scope.

Remaining known limitations, documented deliberately:

- Class C: with an out-of-box initial state, entry-latched validation accepts
  profiles that still violate limits after entering the box (1.2% of sweep
  inputs). Fixing this needs brake-aware acceptance semantics; an exact
  per-phase in-box interval analysis was prototyped and reverted (see git
  history) -- it rejected correctly on paper but exhibited unexplained
  misbehavior in situ and needs its own session.
- The second-order velocity interface (`check_for_second_order_velocity*`)
  got no velocity-limit test; its accel-saturated phases make boundary checks
  sufficient there, but they are simply absent.
- The `v_at_a_zero` inevitability checks in `validate` remain position-only;
  extending them to the velocity interface would front-run some
  now-explicit step-1 failures with clean validation errors.

## Tooling

`test/validation_oracle.cpp` (binary `validation-oracle`) implements the
independent validator implied by the right-hand column above: analytic
integration of the returned profile over every phase, including interior
extrema of *every* phase, asserting limits and target state with tolerances
decoupled from the solver's own. Its built-in cases pin the expected outcomes
for the two #213 inputs (body: explicit error; comment: clean solve).
`test/reference_enumerator.cpp` (binary `reference-enumerator`) enumerates
every jerk-sign pattern of up to four segments with independent closed-form
root finding per pattern and full direct-integration validation, and compares
against the fast path (`--sweep N SEED`, `--case v0 a0 vf af vmax amax jmax`);
the sweep table above is its output.
