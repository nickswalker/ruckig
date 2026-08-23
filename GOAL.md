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

Still open:

- Reference enumerator for the position third-order interface (three boundary
  equations make trailing-duration solving cubic; reuse `roots.hpp` ideas,
  keep the implementation independent).
- Sweeps for position second-order and first order.

Exit criteria: no interface without an independent sweep; any violated-class
finding becomes a pinned regression before its fix.

## Part 3 -- Close the optimality gap with evidence, not guesses

Instrumentation landed: the enumerator histograms the winning jerk-sign
pattern of the reference optimum wherever the fast path errs or loses
(`HIST miss|slow <pattern> <count>` in sweep output).

**What the histogram exposed (2026-08-22):**

Chasing a dominated `slow` pattern found a real defect, not a missing family:
`check_for_velocity` still ended with an *unconditional* plateau-acceleration
conjunction (`a[1],a[3],a[5]` within bounds) left over from before entry
latching existed. For brake-covered starts whose acceleration begins out of
the box, early-phase plateau values are legitimately outside the box, so the
stale conjunction rejected exactly the profiles latching had just learned to
accept -- including time-optimal ones. Removing it (the event-ordered
evaluator's post-entry per-phase-end checks subsume it) moved:

| Metric | before | after |
|---|---|---|
| clean | 1860 | **2321** |
| suboptimal | 818 | **357** (-56%) |
| missed | 315 | 315 |
| violated | 0 | 0 |

Seeds 43/44 confirm (suboptimal 547->235, 558->246). This single stale check
was worth more than the entire family extension measured earlier -- families
only pay once candidates are not spuriously rejected downstream.

**Remaining gap, precisely identified by the histogram on the post-fix tree:**

- `missed` (~315/6000): reference optima with a *middle* acceleration
  plateau between alternating-sign jerk phases (`-0+-`, `+0-+`, `0+-+`,
  `0-+-`) -- the never-implemented ACC1-class topology. No current family
  constructs [J-swing, plateau-at-bound, J-swing] shapes for the velocity
  interface. Next family to derive, in both direction parameterizations,
  with Step 2 reconstruction for synchronization.
- `slow` (~357/6000): dominated by four-phase all-jerk alternations
  (`+-+-`, `-+-+`; 251 cases) -- tangential velocity-bound touches without
  cruise. Derive after ACC1-class lands; re-measure before keeping.

Also front-run avoidable step-1 failures: extend the `v_at_a_zero`
inevitability checks in `validate` (currently position-only) so doomed inputs
fail with clean input-validation errors instead of search errors.

## Part 4 -- Refusals with certificates

2.8% of inputs are classified "both-miss, open": neither solver nor
enumerator finds anything, but infeasibility is unproven (only sampled).

Automate the descent-bound argument used for #213: for each candidate input,
derive necessary-excursion bounds (`a^2/(2 jMax)`-class inequalities over
last-acceleration-zero instants) and emit a machine-checkable certificate.
Inputs that resist certification stay listed here as open problems rather
than silently lumped into infeasible.

Exit criteria: every non-miss classification in sweeps is either solved,
rejected by input validation, or accompanied by a certificate.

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
