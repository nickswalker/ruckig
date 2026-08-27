# Goal: Make correctness provable across every Ruckig control interface

The `bug-surface` branch established independent validation for one slice of
the library: a third-order velocity oracle and reference enumerator. That
slice now has zero limit violations across 14,000 structured random inputs.
This campaign extends the same standard -- **independent validation, measured
before and after** -- to everything else, and closes the defects the first
slice exposed.

Standard inherited from the `numerical-stability` campaign: no change lands
without a measurement that moves, and no change lands that regresses the
correctness suites. Every fix is confirmed failing before it is confirmed
passing.

## Baseline (recorded 2026-08-22, this branch)

Reproduce with `reference-enumerator --sweep N SEED` (seeds 42/6000, 43/4000,
44/4000) after building:

| Metric | Value |
|---|---|
| violated (returned trajectory breaks a limit) | **0** across all seeds |
| suboptimal (>2% slower than reference optimum) | 1878 / 14000 (13.4%) |
| missed (feasible input, explicit error) | 717 / 14000 (5.1%) |
| both-miss open (likely infeasible, unproven) | 395 / 14000 (2.8%) |
| unverified (enumerator coverage gap) | 9 / 14000 (0.06%) |

Suites: `test-target` 17/17 cases (1.43M assertions), `validation-oracle`
pins for both #213 inputs.

## Part 1 -- One validator semantics everywhere

The event-ordering entry-latching fix landed only in
`Profile::check_for_velocity` and the enumerator's candidate validator.

| Surface | Symptom | Status |
|---|---|---|
| position `check<>` | interior-extremum test skips early phases (`i <= 1`); the exact flaw class just proven exploitable in the velocity checker | **done** |
| second-order velocity (`check_for_second_order_velocity*`) | no velocity-limit test at all; acceptance relies on shapes happening to respect the box | **done** |
| position first/second order checkers | not audited against event-ordered entry latching | **done** (first-order: constant-v single phase, `vUp` bound-checked by `_with_timing` -- nothing to order) |

Landed (2026-08-22):

- `Profile::check_limits_event_ordered` -- one shared event-ordered
  entry-latching evaluator used by `check<>`, `check_for_velocity`,
  `check_for_second_order`, and `check_for_second_order_velocity`. Bounds are
  normalized internally (flipped parameterizations pass swapped accel args),
  and acceptance uses a hard-limit slack of 1e-9 matching the independent
  validator's `kLimitSlack`: numeric dust in closed-form durations (observed
  at ~2e-12 with jMax~16) is tolerated identically by both sides.
- Velocity-limit threading for the second-order velocity interface:
  `VelocitySecondOrderStep1/2` now receive `vMax/vMin` from the calculator,
  and the phase-synchronization call sites check the box. Regression: the
  `velocity-second-random-3` suite case threw before the fix and passes now.
- Two subtle defects found by the port, both worth remembering:
  1. Entry-crossing roots sit exactly on a boundary by construction, so
     entry detection must use one extra tolerance of slack over the
     violation tests -- otherwise the extremum gate sees `t_entry = inf`
     and skips pre-entry-looking extrema that are actually post-entry.
  2. For out-of-box *acceleration* starts whose velocity is still in the
     box, an excursion can be physically inevitable (`a^2/(2 jMax)` descent
     bound); Ruckig answers these with its brake sub-profile by design.
     The position sweep classifier now separates such inevitably-violating
     inputs instead of counting them as solver defects.

Measurements after Part 1:

- Position third-order sweep (`validation-oracle --sweep-position`):
  **0 flagged** / 2000 seed 42 + 4000 seed 43; the 125 + 225 flags before
  classification were all inevitably-violating inputs answered by brakes.
- Velocity enumerator sweeps: violated stays **0** across seeds 42/43/44;
  missed rose ~1% (honest refusals of dust-tolerance profiles), suites green
  (17/17, 1.43M assertions).

Exit criteria: every `Profile::check*` variant implements identical
event-ordered semantics; each port has a regression case that fails before
the port (construct via out-of-box starts with mid-phase entries, as done for
the velocity case); full suites stay green.

## Part 2 -- Independent validation coverage per interface

The oracle and enumerator cover exactly one solver path: third-order
velocity, 1 DoF. Everything else runs on trust -- including the heavily
rewritten position Step 2 on `numerical-stability`.

Landed (2026-08-22):

- `validation-oracle --sweep-position N SEED`: position third-order interface
  under the same independent validator, with an inevitability pre-classifier
  (descent-bound `a^2/(2 jMax)` + out-of-limits endpoints) that separates
  brake-by-design inputs from genuine solver defects. Result: **0 flagged**
  across seeds 42/43 (2000 + 4000 inputs); all flags before classification
  were inevitable-violating inputs answered by brakes.
- Position-interface regression cases pin the classification; velocity
  second-order is covered by the suite (`velocity-second-random-3`).

Landed (2026-08-22, continued):

- **Position third-order reference probe** (`reference-enumerator
  --sweep-position-ref N SEED`): a numerical witness finder -- multistart
  Gauss-Newton with null-space time reduction over the full seven phase
  durations per jerk-sign class (solver-seeded starts test local optimality
  directly), gated by exact validation with the oracle's latching semantics.
  Positive control: probe reproduces feasible solutions for ~62% of solved
  inputs and matches solver duration within slack for ~78% of those.
  Results across seeds 42/43/44 (14k inputs): missed=0, unsolved=0, slow=678
  -- and **slow in-box = 0**: every suboptimality witness has an out-of-box
  start. The position third-order frontier joins the velocity one: closed
  in-box, residual is brake-domain.
- **Second-order position reference** (`--sweep-position2-ref`): analytic
  bang-bang + optional cruise evaluated over both accel orders; 6000 inputs:
  clean=3802, slow=0, missed=0. Closed exactly.
- First order: deterministic single-phase (duration = distance/velocity);
  nothing to search beyond the suites that already cover it.

Exit criteria status: no interface without an independent sweep --
satisfied. Any violated-class finding becomes a pinned regression before
its fix (none found).

## Part 3 -- Close the optimality gap with evidence, not guesses

Instrumentation landed: the enumerator histograms the winning jerk-sign
pattern of the reference optimum wherever the fast path errs or loses
(`HIST miss|slow <pattern> <count>`), and dumps full segment structure for
in-box slow cases.

**Findings (2026-08-22, three measurement corrections deep):**

1. The first histogram exposed a real defect: `check_for_velocity`'s stale
   unconditional plateau-acceleration conjunction rejected brake-covered
   out-of-box starts' early phases (clean 1860 -> 2321 on seed 42).
2. Tightening further showed the reference itself was over-permissive: its
   pattern search found recoveries that deepen a pre-existing acceleration
   violation (`|a|` growing past `max(|a0|, aMax)` pre-entry) -- motions no
   brake performs and no family table should express. A no-deepening
   envelope now applies to the *reference* validator only; the solver-side
   oracle keeps plain entry latching because pre-entry, jerk is the only
   hard input constraint and deepening is legitimate optimal control.
3. After both corrections the classification collapses cleanly:

| Class (seeds 42/43/44, 14k) | start | now |
|---|---|---|
| clean | 4171 | **5425** |
| violated | 171 | **0** |
| missed | 679 | 413 |
| suboptimal | 1931 | 692 |

Every remaining missed and slow case has an out-of-box or physically-doomed
state -- **zero in-box misses and zero in-box suboptimals remain** at this
reference resolution (four-segment patterns). The in-box frontier for the
third-order velocity interface is closed under this harness.

The residual classes are brake-domain, and the decision (2026-08-22) is to
**leave the behavior as is**: Ruckig runs in tight loops, where an error
means the caller's recovery policy proceeds with the plant and a future call
succeeds once the state is back inside the plannable box -- which the
zero-in-box-miss result guarantees is reachable. Library-side
brake-plus-replan composition would duplicate the loop's judgment with less
plant context, and composed legs would be locally optimal only. Boundary
condition: the caller owns the during-error policy (hold, previous plan,
hardware ramp); for physically-doomed states the dive deepens before
recovering, so "do nothing" is not itself a recovery policy. Possible future
refinement if loop users ask: distinguish brake-domain refusals from
internal failures (descent-bound certificate is already computed) instead of
returning the same generic ErrorExecutionTimeCalculation for both.

Multi-DoF synchronization (2026-08-22): a dedicated sweep
(`reference-enumerator --sweep-sync N SEED DOFS`, 2 and 3 DoF, Position and
Velocity, Time sync) validates three independent properties: per-DoF
Step-2 profiles against their own limits/targets at the shared t_sync
(exact validation over brake + main legs), duration consistency, and
minimality of t_sync via fixed-tf Gauss-Newton feasibility witnesses when
it exceeds the largest per-DoF minimum duration. Results across ~9k inputs:
**zero limit violations in the plannable domain, zero over-blocking**
(after scoping blocked intervals to their legacy landscape -- extended
families serve durations below it through Step 2), and every error fully
attributed: brake-domain states, one-DoF-infeasible inputs, or empty
intersection of per-DoF feasible-duration sets (per-DoF solvability does
not imply synchronized solvability). Multi-DoF sync is closed under this
harness; remaining depth (Phase synchronization mode, discrete duration
interactions) is future work.

Why four segments suffice in-box (PMP structure argument): pre-entry,
jerk is the only hard input constraint, so optimal arcs are bang-bang in
jerk; singular arcs (accel plateaus, velocity cruises/grazes) occur only at
constraint contacts, and an in-box trajectory makes at most one tangential
graze before reaching its target. Counting arcs -- at most one graze plus
the boundary-driven switchings -- yields at most four constant-jerk phases,
which is exactly the enumerator's coverage. Five-plus-segment in-box optima
would require a second constraint contact, which an in-box path cannot
accumulate. The empirical closure above therefore reflects structure, not
sample luck; extending the enumerator past four segments targets only
brake-domain recoveries.

## Part 4 -- Refusals with certificates -- LANDED (2026-08-25)

The descent-bound argument used to prove #213's body input infeasible is now
a library-level, machine-checkable certificate engine
(`include/ruckig/infeasibility.hpp`), consumed by three surfaces:

1. **`validate_input` (velocity interface, third order).** Target-side rules
   run whenever targets are checked, start-side rules behind the
   current-state opt-in -- mirroring the position branch's placement of its
   `v_at_a_zero` checks. A certified target rejects up front as
   `ErrorInvalidInput`, front-running what used to be an explicit step-1
   failure (#213-body now answers `ErrorInvalidInput`). Deliberate divergence
   from the position branch: the position checks are the upstream
   conservative heuristic (they reject feasible short trajectories); the
   velocity branch implements only the sound rules.
2. **Calculator Step-1 refusal path.** A refusal backed by a certificate
   returns the new `Result::ErrorInevitableLimitViolation` (-112) instead of
   the generic `ErrorExecutionTimeCalculation`: loop code can now tell
   "physics refuses" from "internal failure = finding". Certified inputs skip
   the nudge retry (the answer is final).
3. **Reference enumerator.** Classification shares the same engine;
   sweeps report per-kind certificate counts and fail on cert-conflicts
   (certificate fired, yet a valid solution exists).

Rules (all necessary conditions, gated on both endpoint states lying fully
inside the kinematic box -- velocity *and* acceleration, because entry
latching keys on the full state):

- *Boundary-pinned doom*: start at the box edge with acceleration pointing
  out -- the excursion is immediate.
- *Last-ascent* (`g = -a` telescoping on saturated jerk arcs): any trajectory
  into a descending target passes through an interior instant with
  `v >= vf + (af^2 - M^2)/(2 jMax)`; `M = 0` when `a0 > 0` (zero-crossing
  forced by continuity), else `M = max(a0, af)` (never-crossing case).
  Mirrored for ascending targets and, via time reversal, for the start side.

Soundness evidence: the cert-conflict counter caught two unsound drafts --
(a) certificates gated on velocities only missed that entry latching keys on
acceleration too (an out-of-acceleration-box start makes every excursion
pre-entry legal), and (b) the classic unconditional endpoint doom heuristic
is falsifiable by short trajectories that end before any zero-crossing
(`v0=-3.80, a0=+4.88, af=+4.52, vmax=4.32, j=0.55` admits a clean 1.27 s
witness). After both fixes: **zero cert-conflicts across all 14k sweep
inputs** (seeds 42/6000, 43/4000, 44/4000).

Sweep disposition after landing (same seeds, 14k): clean 5425, violated 0,
missed 413 (brake domain), suboptimal 692, unverified 22, rejected 6187 --
of which 1030 carry certificates -- and both-miss 1261, split 404 certified /
857 open. Every non-clean classification is now solved, rejected by input
validation (with certificate where applicable), accompanied by a descent-bound
certificate, or explicitly listed as open (857 both-miss open + 413
brake-domain misses) rather than silently lumped into infeasible.

### Part 4a -- Probing the open set (2026-08-26)

The 857 inputs that resisted certification were probed with a deeper
witness search (`reference-enumerator --sweep-open`, `--deep-case`): the
pattern alphabet extends to six segments, with an optional eight-segment
mode, and swaps the exhaustive leading-duration grid for randomized sampling
plus seed refinement under progressively longer time bounds. Findings:

- **85 / 857 (~10%) are feasible.** Every witness is an out-of-box start
  solved by a five-or-six-segment coast-recovery pattern -- exactly the arc
  class the four-segment reference cannot express. Zero in-box inputs are
  among them, consistent with the closed in-box frontier. These are brake-
  domain recoveries no Ruckig family table is required to express; they move
  from "possibly infeasible" to "known feasible, unserved by design".
- **107 / 857 were fully in-box open cases.** They resisted the prior
  six-segment probe but became certifiable after adding the one-signed
  transition test: if acceleration stayed one-signed, its jerk-limited
  endpoint transition requires at least `|af^2-a0^2|/(2j)` net velocity
  change; a smaller requested delta forces a zero-crossing and activates the
  full terminal descent bound. The representative
  `v0=-4.094, a0=-3.937, vf=-5.307, af=-3.445, vmax=5.802, j=0.387`
  has requested drop 1.213 versus that transition bound; its forced terminal
  bound is -24.139, below vMin.
- **107 / 857 additional inputs certify under that transition rule.** All
  three 14k cert-conflict sweeps remain at zero.
- **449 / 857 remain open** (~3.2% of all random inputs). Geometry stats
  classify 377 with an out-of-box velocity endpoint and 86 with an
  out-of-box acceleration endpoint (categories overlap); the residue is
  therefore predominantly entry-latching. An optional eight-segment probe
  added no witness beyond the existing 85, including one full-sample
  seed-42 run. The sampled first-entry envelope probe (`OPEN_ENVELOPE=1`)
  adds held-outside recovery, jerk-to-boundary, and velocity-to-boundary
  prefixes. First-entry detection now splits every constant-jerk prefix at
  its exact quadratic velocity-bound and linear acceleration-bound events,
  so a narrow inside interval cannot be skipped. It then replans from the
  numerically refined first full-box entry state and validates the
  concatenated trajectory. It produced no new witnesses in the bounded
  sample and could not recover a known witness from an exact boundary entry,
  exposing the remaining numerical knife-edge: reference Step 1 needs a
  boundary-robust entry-state treatment before an envelope can support
  certificates. No infeasibility labels are emitted by this probe. The next
  certificate-safe lever is therefore an interval/boundary-aware
  entry-envelope feasibility analysis, not broader endpoint bounds.

The envelope-only measurement over the nominal seed distributions produced
zero additional witnesses. The diagnostic tries exact first-entry states and
small positive offsets along the same continuous prefix; the known boundary
case still has no successful in-box replan. This is negative evidence about
the current reference replan, not an infeasibility proof, so the main
disposition remains unchanged.

Post-investigation disposition (seeds 42/6000, 43/4000, 44/4000): clean
5425, violated 0, missed 413 (brake domain), suboptimal 692, unverified 22,
rejected 6451 (1294 certificate-backed), both-miss 997 (548 certified /
449 open). The witnessed set remains out-of-box only; no witness became
certified, and cert-conflicts remain zero.

## Plan follow-through -- correctness, contract, and performance (2026-08-26)

Claude's assessment was implemented and measured:

1. **Independent checks now run under CTest.** `validation-oracle`, velocity
   and position reference smoke sweeps, the second-order position probe, and
   a synchronization smoke sweep are registered. `reference-enumerator`
   velocity sweeps now return nonzero for either a certificate conflict or a
   returned trajectory that violates the independent oracle.
2. **The oracle checks exact segment endpoints.** Its recursive post-entry
   interval checker now checks velocity and acceleration at both leaf
   endpoints, not only sampled top-level points; first entry is refined
   between samples before post-entry checking begins. This closes the
   acceleration-boundary resolution hole without changing the entry-latching
   contract.
3. **Bindings expose the full result taxonomy.** Python exposes
   `ErrorExecutionTimeCalculation` and `ErrorInevitableLimitViolation`;
   Rust maps -112 explicitly. README documents that target-side validation
   certificates remain `ErrorInvalidInput` for the boolean validation API,
   while -112 marks a certificate-backed Step-1 refusal.
4. **Finite/asymmetric velocity coverage landed.** The continuous velocity
   random test now uses finite limits, and a 2,000-case three-DoF test covers
   asymmetric velocity and acceleration bounds.
5. **The target benchmark has a velocity arm.** On this workstation, the
   current optimized build measured 3-DoF velocity calculation at 1.51 us
   average / 2.71 us end-to-end over 32,768 trajectories; the existing
   7-DoF position arm measured 9.99 us / 12.10 us. These are baseline
   measurements, not cross-machine performance claims.

All registered CTest tests pass, the target suite remains green, the
validation-oracle pins pass, Rust `cargo check` passes, and the Python result
enum round-trip check passes against the locally built extension.

The certificate boundary adversarial tests pin exact-boundary doom, zero
duration same-state requests, and tolerance-sized headroom. The current
certificate sweeps still report zero conflicts. Do not promote the sampled
entry-envelope probe into production: it remains a positive-evidence-only
tool and the remaining 449 cases stay open.

### Remaining-open constructive probe (2026-08-26)

The open-case tooling also probes a finite constructive family: monotone
jerk-limited acceleration transitions `a0 -> am -> af` with an optional hold
at `am`, sampling the acceleration interval boundaries and 32 interior
values. Every accepted trajectory is independently validated from the
original state, so a hit would prove feasibility without proving optimality.
The 449 open cases produced **zero additional witnesses** under this family.
This rules out that simple two-transition family as the dominant missing
shape; it does not prove infeasibility. The remaining open cases require
either more complex recovery ordering or a universal first-entry argument.

The sampled entry-face intersection probe (`OPEN_FACES=1`,
`ENTRY_FACE_POINTS=3`) independently solved a prefix into each of four box
faces and a suffix from that face to the target, then validated the
concatenation. It found **3 additional feasible witnesses** across the 449
open cases (seeds 42/6000, 43/4000, 44/4000), all out-of-box starts; no
certificate was inferred from the face scan. This confirms that the
remaining residue includes recoverable cases, while the finite face grid is

The conservative interval envelope probe (`OPEN_INTERVAL=1`,
`ENTRY_INTERVAL_POINTS=32`) treats the entire closed four-face boundary as
the possible first-entry set, partitions each face into interval cells, and
requires one target-side descent certificate to hold for every state in every
cell. Across all 449 open cases it found **zero interval certificates** and
zero interval conflicts. This is a useful negative result: the safe
overapproximation is too broad to separate the remaining cases, so sharpening
it requires an actual reachable-entry analysis rather than more endpoint
inequalities.

## Part 5 -- Convergence with `numerical-stability`

The branches diverged on shared surfaces: `profile.hpp` checker semantics
(this branch threads `vMax/vMin` + event ordering; that branch adds
`snap_phase_times` and slot-owning blocks), `Block::calculate_block`
structure, and `position_third_step*.cpp`. A text-level merge would silently
drop one side's fixes.

1. Port `numerical-stability`'s phase-time snapping into this branch's
   event-ordered checker (they compose: snap first, then order events).
2. Reconcile block construction: this branch's conservative-interval scheme
   vs that branch's live-slot scheme; decide once, document in the audit.
3. Re-run both campaigns' suites against the merged tree.

Neither branch merges anywhere until step 3 is green.

Scoping notes (2026-08-22, commit-level diff; both campaigns' latest work
sits uncommitted on their branches):

- At commit level `profile.hpp` is *identical* across the two branches --
  all checker divergence lives in uncommitted work. This branch adds
  `check_limits_event_ordered`, limit threading, and second-order velocity
  signatures; that branch adds `snap_phase_times`, slot-owning blocks, and
  its own checker rewrite. The merge is semantic, not textual.
- Heaviest non-overlapping surface: `position_third_step2.cpp` (+610 there)
  and `roots.hpp` (+263 there). Commit-level overlap on
  `velocity_third_step*.cpp` is trivial.
- Reconciliation order stands as listed above.

## Bookkeeping

- Update `doc/profile-strategy-audit.md` tables whenever a sweep moves.
- Every landed item gets: failing-first evidence, moving measurement, green
  suites -- recorded inline in this file's status tables.
