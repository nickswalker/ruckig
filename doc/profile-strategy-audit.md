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
3. **A -- the search itself lacks the families those inputs need.** For #213's
   input, reaching `(vf, af)` requires at least four jerk segments (the
   acceleration must swing past its lower bound and return); two- and three-
   -segment fallbacks were implemented and verified insufficient. The complete
   fix is a family extension of `VelocityThirdOrderStep1` comparable to the
   position interface's table above; newer upstream versions rewrote this area
   and are the natural reference.

## Fix attempts recorded (do not re-derive blindly)

- **Velocity-limit validation in `check_for_velocity`** (thread `vMax/vMin`
  through the search, test boundaries and interior extrema): implemented and
  works -- #213's input then returns an explicit error instead of a
  limit-violating trajectory. It cannot land alone: two velocity test inputs
  that previously "solved" (with violating profiles) start throwing.
- **Two-segment down-first bisection strategy**: implemented; found nothing
  for #213 -- correct behavior, because reaching `(vf, af) = (4, -3)` from
  `(5, -1)` under symmetric jerk bounds requires the acceleration to swing
  *past* its lower bound and come back, which needs at least four segments.
- **Three- and four-segment alternating-sign strategies with closed-form
  per-grid-point solving**: implemented with affine feasibility intervals and
  quadratic root fitting; found zero admissible roots for #213. Either the
  feasibility-interval assembly or the residual sign convention still carries
  a defect, or the grid misses narrow feasible bands. The working reference is
  brute force: a valid ~6.4 s four-segment hand construction exists for #213
  (`j = -3` for 1 s to `a = -4`, then `+3` until `v` returns to 4 through an
  acceleration overshoot to +4, then hold and land), which any correct family
  extension must be able to reproduce.

The durable conclusion stands: this needs the velocity Step 1 family table
brought to parity with the position interface (newer upstream versions did
exactly that rewrite), plus the validation layer above landed together with
it.

## Tooling

`test/validation_oracle.cpp` (binary `validation-oracle`) implements the
independent validator implied by the right-hand column above: analytic
integration of the returned profile over every phase, including interior
extrema of *every* phase, asserting limits and target state with tolerances
decoupled from the solver's own. It flags the #213 input today; findings from
fixes turn its cases green one by one.
