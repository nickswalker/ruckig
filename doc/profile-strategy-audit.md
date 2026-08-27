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
| `time_all_vel` | bound-touch shape (velocity limit reached exactly at the end of `t2`; second Resolution) |
| `time_acc0_acc1` | both-plateau vertices (`t5 = 0` / `t1 = 0`; second Resolution) |
| `time_all_single_step` | zero-limits special case |

Still missing relative to a complete extremal inventory:

| Missing family / mechanism | Consequence |
|---|---|
| interior-cruise topologies between the touch shapes (`ACC1_VEL`-class) | a measurable share of inputs still solves measurably slower than the reference optimum (~13%) or fails explicitly (~5%) |
| fallback strategies | inputs that need a repair shape throw instead of solving |

(Both direction parameterizations are searched for every strategy, which is
also what realizes the `UDUD` sign class.)

Historic root cause of #213: with `v0 = vMax`, `a0 < 0`, the searched
families produced exactly one acceptable candidate -- a `UDDU` `NONE` profile
whose first jerk-up phase pushes velocity past `vMax` mid-phase -- and the
validator never tested for that, so the limit-violating profile was
returned as the answer. Both halves are fixed; see the Resolution sections.

## Acceptance conditions (`Profile::check*`)

| Check | position `check<>` | velocity `check_for_velocity` |
|---|---|---|
| phase times non-negative (with snapping) | yes | yes |
| total time bound | yes | yes |
| required plateau phases present | yes (per `ReachedLimits`) | partial (`ACC0` only) |
| acceleration within limits | boundaries `a[1],a[3],a[5]` (monotone within jerk phases ⇒ sufficient) | boundaries `a[1],a[3],a[5]` (same argument) |
| velocity within limits | boundary values `v[3..6]` **plus interior extremum test for `i > 1`** (early phases still unchecked) | boundary values **plus interior extrema, ordered against mid-phase entry latching** (event-ordering fix, see second Resolution) |
| target state reached | yes | yes |

Historic gaps, for the record:

1. ~~`check_for_velocity` never compares any velocity against
   `vMax`/`vMin`~~ -- fixed in the first Resolution section (entry-latching
   comparison threaded through with `vMax/vMin`).
2. The position interface's interior-extremum test skips early-phase
   excursions; the velocity interface's variant of the same blind spot is
   fixed (event ordering). Porting the treatment to `check<>` remains open.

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
   `NONE`/`ACC0` shapes in both direction parameterizations. No available
   reference contains the fix: upstream `main`, the local `numerical-stability`
   branch, and the forks under `other_forks/` all carry the same two-family
   search (upstream does not even thread `vMax/vMin` into its checker). The
   family table below was therefore derived from scratch; see the second
   Resolution section.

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

Consequences: #213's input fails explicitly instead of returning a
velocity-violating profile -- as of the Third Resolution below, with a clean
`ErrorInvalidInput` validation rejection backed by its target-upward-ascent
certificate; #213-comment still solves. Random-test inputs whose current or
target state necessarily violates the limits must be certified
(`velocity_input_necessarily_violates`, delegating to the same engine); a
feasible input failing to solve still fails the tests.

## Enumerator sweep results (reclassified 2026-08-25, certificate engine)

| Class | Before | After | Disposition |
|---|---|---|---|
| clean | 5425 | **5425** | -- (solver behavior unchanged for solvable inputs) |
| violated (post-entry) | 0 | **0** | -- |
| missed (brake domain) | 413 | **413** | Out-of-box/doomed starts; uncertifiable, listed open |
| suboptimal | 692 | **692** | Coast-recovery arcs in the brake domain (see GOAL.md Part 3) |
| unverified | 22 | **22** | Reference coverage gap, negligible |
| rejected-invalid | 5312 | **6187** | Includes **1030 certificate-backed rejections**: target-side descent-bound certificates now front-run in `validate_input` as `ErrorInvalidInput` what used to be explicit step-1 failures |
| both-miss, certified | 1845* | **404** | Machine-checkable descent-bound certificates (`infeasibility.hpp`) |
| both-miss, open | 446 | **857** | Honest residue: resists certification, explicitly listed open |

\* The old "provably infeasible" count came from doom checks applied without
the full-box entry-latching gate; those checks fire on inputs that admit valid
solutions. Sound gating moves most of them to rejected-certified or open.

Zero cert-conflicts across all 14,000 inputs (a certificate firing where the
enumerator or solver holds a validated solution fails the sweep).

### Open-set probe (2026-08-26)

The 857 then-open inputs were probed with a six-segment randomized witness
search (`--sweep-open`, `--deep-case`). Outcome: 85 witnesses (all
out-of-box starts on five-or-six-segment coast-recovery arcs -- feasible,
unserved by design), and 107 additional cases certified by the strengthened
one-signed transition rule. The latter came from a fully in-box open case: if
the requested velocity delta is smaller than the jerk-limited one-signed
acceleration transition `|af^2-a0^2|/(2j)`, acceleration must cross zero; the
terminal stretch then has the full-strength descent bound `M = 0`. Its
concrete bound was `vf - af^2/(2j) = -6.405 < vMin`.

An optional eight-segment probe (`DEEP_MAX_LEN=8`) with 1,000 samples per
pattern added no witness beyond the 85 six-segment results; one full-sample
seed-42 run confirmed the same result. The remaining 449 opens are
predominantly entry-latching: 107 were fully in-box before the new rule,
377 have an out-of-box velocity endpoint, and 86 have an out-of-box
acceleration endpoint (the categories overlap). The 107 fully in-box cases
are now covered by the one-signed transition certificate.

The sampled first-entry envelope probe (`OPEN_ENVELOPE=1`) adds held-outside
recovery, jerk-to-boundary, and velocity-to-boundary prefixes. First-entry
detection now splits every constant-jerk prefix at its exact quadratic
velocity-bound and linear acceleration-bound events, so a narrow inside
interval cannot be skipped. It then replans from the numerically refined
first full-box entry state and validates the concatenated trajectory.
Envelope-only runs produced zero additional witnesses, including attempts at
exact first-entry states and small positive offsets along the same continuous
prefix. This is negative evidence about the current reference replan, not a
certificate: the next safe lever is interval/boundary-aware entry-envelope
analysis rather than broader endpoint bounds. The 449 residue remains
explicitly open.

The finite entry-face scan (`OPEN_FACES=1`, three points per face) found
**3 additional feasible witnesses** across the 449 open cases, all with
out-of-box starts. It is positive evidence only: sampling the four boundary
faces does not cover the continuous first-entry envelope and cannot certify
the remaining cases.

The conservative interval envelope probe (`OPEN_INTERVAL=1`,
`ENTRY_INTERVAL_POINTS=32`) treats the entire closed four-face boundary as
the possible first-entry set, partitions each face into interval cells, and
requires one target-side descent certificate to hold for every state in every
cell. Across all 449 open cases it found **zero interval certificates** and
zero interval conflicts. The safe overapproximation is too broad to separate
the remaining cases; sharpening it requires an actual reachable-entry
analysis rather than more endpoint inequalities.

## Third Resolution (landed 2026-08-25): refusals with certificates

1. **Certificate engine** (`include/ruckig/infeasibility.hpp`). All rules are
   instances of the #213 descent-bound argument. Writing `g = -a`, any
   trajectory into a descending target passes through an interior instant
   with `v >= vf + (af^2 - M^2)/(2 jMax)`: `M = 0` when `a0 > 0` (a
   zero-crossing is forced by continuity; after the last crossing the
   fastest descent costs `af^2/(2 jMax)`), else `M = max(a0, af)` (a stays
   non-positive; at its last maximum the remaining descent is weakest).
   Mirrored rules cover ascending targets and, via time reversal, the start
   state; a boundary-pinned rule covers starts sitting at the box edge with
   acceleration pointing out. Every rule requires both endpoint states fully
   inside the kinematic box: entry latching keys on the *full* state, so an
   acceleration-out-of-box start makes all excursions pre-entry and no
   velocity bound says anything.
2. **`validate_input` velocity branch** runs target-side rules whenever
   targets are checked and start-side rules behind the current-state opt-in.
   Unlike the position branch's `v_at_a_zero` heuristic (conservative,
   rejects feasible short trajectories), only sound rules are implemented;
   certified targets reject as `ErrorInvalidInput` (#213-body now answers
   `ErrorInvalidInput` instead of `ErrorExecutionTimeCalculation`).
3. **Refusal classification.** `Result::ErrorInevitableLimitViolation`
   (-112) marks step-1 refusals backed by a certificate -- physics refuses,
   the answer is final, no nudge retry -- while generic
   `ErrorExecutionTimeCalculation` now means internal failure (a finding).

The headline change: the solver no longer returns a single limit-violating
trajectory across all 14,000 sweep inputs. The 171 previously-violating cases
were out-of-box or physically-doomed starts accepted through the
entry-latching flaw described below; they are now consistent refusals
(both-miss), brake-covered by design, or clean solves.

The classification is now complete for the swept distribution: **every
remaining missed or slow case has an out-of-box or physically-doomed state;
zero in-box misses and zero in-box suboptimals remain** at four-segment
reference resolution. The apparent ACC1-class and tangential-touch gaps from
the first histogram were measurement artifacts (reference recoveries that
deepen pre-existing acceleration violations). With the certificate engine in
place (Third Resolution above) the brake-domain residue is partitioned into
certified infeasibility, validation-front-run rejections, and an explicitly
listed open set -- closing GOAL.md Part 4 without changing what solves.


## Second Resolution (landed on `bug-surface`, same branch)

1. **Velocity Step 1 family extension (first slice).**
   `VelocityThirdOrderStep1` gains two strategies per direction
   parameterization, derived from the observation that the fixed jerk phases
   `t0=(aMax-a0)/j, t2=aMax/j, t4=-aMin/j, t6=(af-aMin)/j` satisfy delta-a
   identically, leaving `aMax*t1 + aMin*t5 = vd - K` as the only boundary
   equation:
   - `time_acc0_acc1`: the two vertices of that line (`t5 = 0` resp.
     `t1 = 0`) -- shapes that swing the acceleration across zero to both
     bounds without touching a velocity limit;
   - `time_all_vel`: the bound-touch shape, where reaching the binding
     velocity bound exactly at the end of `t2` pins `t1` and the residual
     pins `t5`. A positive cruise (`t3 > 0`) never dominates: truncating a
     hold at the bound stays feasible and is shorter.
   `VelocityThirdOrderStep2` gains matching reconstructions so time
   synchronization at `tf >= t_min` stays solvable (the ACC0_ACC1 line has
   three segment endpoints; the touch shape absorbs slack into the cruise).
2. **Block construction made total for the velocity interface.** The legacy
   families alone still feed `Block::calculate_block` (their parameterization
   pairing is what its {1,2,3,5}-count structure understands); extended
   candidates compete only for `p_min`/`t_min`, keeping blocked intervals
   conservative. When the legacy pool yields a count the block construction
   does not support (even counts after dedup -- previously a spurious
   `ErrorExecutionTimeCalculation`), the fastest overall candidate is
   returned without blocked intervals. Synchronization may then skip a
   feasible duration inside a stale gap (suboptimal, never wrong: Step 2
   revalidates whatever it is handed).
3. **Entry latching fixed to event ordering (solver and enumerator).**
   `Profile::check_for_velocity` evaluated an interior velocity extremum
   before the phase's end boundary could latch entry. For an out-of-box
   start whose trajectory enters the box mid-phase *before* the extremum,
   the extremum escaped the limit contract: e.g. `v0 = -3.83 < vMin =
   -3.81` with a long first jerk phase peaks at `v = 6.60 > vMax` after
   entering the box, yet passed the checker. The checker (and the
   enumerator's candidate validator) now compute the earliest in-box instant
   of each phase analytically (quadratic roots for velocity boundaries,
   linear for acceleration boundaries) and test the extremum only if it
   occurs at or after that instant. This is what eliminated the violated
   class; the previously documented class-C limitation (brake-aware
   acceptance) is subsumed for the third-order velocity interface.

Verification: 17/17 doctest cases (1.43M assertions), #213 oracle pins, and
the three sweeps in the table above.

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
the sweep table above is its output. The same binary carries the position
frontier probes: `--sweep-position-ref` (multistart Gauss-Newton witness
finder over the full seven phase durations per sign class, exact validation
gate) and `--sweep-position2-ref` (analytic bang-bang/cruise reference).
Across 14k third-order and 6k second-order position inputs: zero in-box
misses and zero in-box suboptimals -- every residual witness has an
out-of-box start, matching the velocity interface's brake-domain story.
