# 03 Sprint 1 verification against the 5 December baseline

> **Legacy forms.** The numbers here were made with the defaults before [13](13_Default_Migration_Plan.md), now `sourceOptions('legacy')`. They remain the record of Sprint 1.

Baseline: `main` at `2181255`. Reviewed: `sprint1-correctness` at `91bec64`. Effects were measured by switching each correction on alone and in sequence
(`verification/sprint1Effects.m`, output in `verification/results/07_sprint1_effects.txt`). With every switch on `legacy` the 5 December numbers return to a relative
tolerance of 1e-12, so nothing else moved them.

**Verdict in one table.**

| Item | Sprint 1 change | Verdict of this audit |
|---|---|---|
| 1 Integer blade count | correct | Rounding rule sound (S p. 106). The count itself is 3 too high, from two older errors (F2, F3) |
| 2 Blade loading limit | correct | Equation right, two of its inputs wrong (F2, F3) |
| 3 Inlet sizing and incidence | not changed in Sprint 1 | Solved correctly. A's choke-related incidence limit is missing (F7) |
| 4 Geometry and spline | correct | A second error remained in the same function (F1), and one next to it (F6) |
| 5 Tip transition, continuity | mass now conserved | Part of the mismatch came from an area definition (F4), so Sprint 1 treated a symptom |
| 6 Mixing loss | mathematically correct | **May count a loss twice (F8). Not proven either way** |
| 7 Reynolds and clearance | not changed | Correct as published; inherits $L_B$ (F2) |
| 8 Design-point selection | correct | |
| 9 Pressure ratio matching | not changed | Correct |
| 10 Convergence reporting | correct for the loops covered | One geometry loop was not covered. Fixed now |
| 11 Acceptance criteria | correct | Correctly rejects both cases |
| 12 Rejected export | correct | |

## Measured effects

| State | $Z$ | $BL$ | $\beta_2$ | $b_2$ mm | PR | $\eta_p$ | $Q$ in | Throat margin |
|---|---|---|---|---|---|---|---|---|
| **JetCat mode 1**, 5 Dec | 16.448 | 0.900 | -32.82° | 6.232 | 4.3959 | 0.8411 | 1.2406 | -32.64 % |
| + spline | 16.448 | 0.900 | -32.82° | 6.232 | 4.3959 | 0.8411 | 1.2406 | -31.11 % |
| + integer count | 17 | 0.864 | -33.09° | 6.286 | 4.4005 | 0.8417 | 1.2514 | -33.60 % |
| + mixed-out = Sprint 1 | 17 | 0.864 | -33.09° | 6.286 | 4.3399 | 0.8338 | 1.2514 | -33.60 % |
| **NASA mode 1**, 5 Dec | 17.195 | 0.900 | -33.43° | 5.065 | 5.8400 | 0.8265 | 1.2531 | -35.55 % |
| + spline | 17.195 | 0.900 | -33.43° | 5.065 | 5.8400 | 0.8265 | 1.2531 | -34.67 % |
| + integer count | 18 | 0.850 | -33.81° | 5.112 | 5.8487 | 0.8272 | 1.2646 | -37.12 % |
| + mixed-out = Sprint 1 | 18 | 0.850 | -33.81° | 5.112 | 5.7422 | 0.8186 | 1.2646 | -37.12 % |
| **JetCat mode 3**, 5 Dec | 15.771 | 0.900 | -32.61° | 7.281 | 3.6000 | 0.8515 | 1.2411 | -31.25 % |
| Sprint 1 | 16 | 0.884 | -32.71° | 7.215 | 3.6000 | 0.8437 | 1.2404 | -23.12 % |

Mode 3 speed: 73 120 rpm before, 73 496 rpm after.

---

## 1. Integer blade count and reconvergence (ER-05)

- **Before.** Slip, blockage and backsweep were solved at $Z=16.448$. Only the inlet was re-run, at 16.
- **Why wrong.** No wheel has 16.448 blades. Worse, the inlet and the tip described two different wheels.
- **Change.** $Z=\lceil Z_{free}\rceil$, then inlet, slip, $\lambda$ and $\beta_2$ are re-solved at that integer.
- **Justification.** $BL\propto1/Z$ at a fixed triangle, so rounding up lowers $BL$ below its limit and rounding down breaks it.
- **Source.** S figs 3.5, 3.6 (inlet inside the loop). Rounding up: S p. 106.
- **Effect.** PR +0.1 %, $\eta_p$ +0.06 points, margin -2.5 points for each preset.
- **New assumption.** None beyond the rounding direction.
- **Audit.** Independent simultaneous solution gives the same $Z$, and $\beta_2$ within 0.001°. But $Z_{free}$ is too high because $L_B$ and $W_2$ are not the source's quantities. With both corrected JetCat has 14 blades in mode 1 and 13 in mode 3, instead of 17 and 16 ([11 §7](11_Solver_Verification.md)). For comparison, the four micro engine wheels in Czarnecki & Olsen (2018) have 12 blades.

## 2. Blade loading and BLmax (ER-05, ER-06)

- **Before.** $BL$ equalled 0.9 exactly by construction and was never checked at the wheel to be built.
- **Change.** $BL$ is recomputed at the integer count and is an item of the acceptance gate.
- **Source.** A 4-42, p. 67; 6-22, p. 121.
- **Effect.** 0.864 and 0.850, both below 0.9.
- **Audit.** F2: $L_B=63.5$ mm against a generated 82 mm. F3: $W_2=250.9$ m/s against 281.2 m/s in the tip triangle. Both push $BL$ up. The reported de Haller number (0.74) has the same error; the triangle gives 0.83.

## 3. Inlet sizing and incidence

- **Sprint 1.** Method unchanged. Only the convergence flag was repaired (item 10) and the blade count passed to it is now an integer.
- **Audit.** Continuous integral with a two-equation root find: $r_{1s}$ agrees within 0.09 %, $\bar r_1$ within 0.11 %. The difference is the first-order march with 40 slices and disappears with 640.
- **Open.** The incidence limit, A eq (6-15) = A95 eq (12), is not applied to the impeller (F7). The code does apply the same idea to the vaned diffuser. The hub incidence is -11.3°, outside CR's advice (p. 352).

## 4. Geometry and spline (ER-17)

- **Before.** The end-slope term was divided by $X_3-X_2$.
- **Why wrong.** Derivation in [01 §8](01_Mathematical_Foundation.md). The slope jumped by 3.25° at the interior knot on the JetCat shroud.
- **Change.** Divisor $X_3-X_1$. **Source.** A 7-17, p. 137.
- **Effect.** Margin +1.5 points (JetCat), +0.9 (NASA). No effect on PR or efficiency, because the model's losses do not see the contour.
- **Audit.** scipy's clamped cubic spline gives the same curve. **The same routine spaces its points wrongly (F1)**, and the control-point area ignores blade metal (F6). Sprint 1 fixed the curve but not
where the stations sit on it. That is worth 6 to 11 points of margin, more than all Sprint 1 changes together.

## 5. Tip transition and impeller-diffuser continuity (ER-08)

- **Before.** The blocked core state was passed to the full annulus: the diffuser received 1.24 times the design mass flow.
- **Change.** The state is recomputed on the full annulus with mass, angular momentum and energy conserved.
- **Effect.** $Q$ after the transition is 1 to within the gate's 0.1 %.
- **Audit.** Correct as mathematics. But $Q=1.2514$ is the product of two parts:

  $$Q=\underbrace{1.0897}_{\lambda}\times\underbrace{1.1483}_{\text{blade metal}}$$

  The first part exists only because the code puts $\lambda$ into $A_2$. In A and in S (3.53) $C_{m2}$ already is the mean velocity, and the factor disappears (F4).

## 6. Mixing loss (ER-08)

- **Before.** None at the transition.
- **Change.** Meridional momentum balance (Johnston & Dean 1966). It costs 0.92 % of $p_{02}$ for JetCat, 1.07 % for NASA.
- **Effect.** PR -1.4 % and -1.8 %, $\eta_p$ -0.79 and -0.86 points: the largest performance change of Sprint 1.
- **Audit of the arithmetic.** Solved independently as a quadratic: same $C_m$ within 0.003 %. Low-Mach limit equals Borda-Carnot, which is Johnston & Dean's eq (26), p. 55.
- **Audit against the paper itself.** Johnston & Dean's equation is incompressible. For the JetCat tip state (jet area ratio 0.80, swirl 2.16) it gives 0.39 % of $p_{02}$; the compressible balance in the code gives 0.92 % at $M_2=0.95$. The extension is legitimate, but it is mine, not theirs.
  They describe wakes of *separated* impeller flow and call the loss significant above a wake fraction of 0.25 (p. 56). Here it is 0.20, and it consists of blade metal and $\lambda$, not separation.
- **Audit of the physics.** The impeller efficiency is A eq (6-9). A's chapter 5 performance analysis charges, *inside the impeller*:
  - the distortion loss $\left[(\lambda-1)C_{m2}/W_1\right]^2$, "approximately equal to the well-known abrupt expansion loss" (5-36, p. 84);
  - the blade wake mixing loss, from the wake velocity to $C_{m2}A_2/(\pi d_2b_2)$ (5-38, 5-39, p. 84).

  These are the two mixing processes the Sprint 1 term describes. If $\eta_I$ came from that analysis, they would be counted twice.

  **Correction.** The first version of this document said that p. 114 states this origin for $\eta_I$. It does not. The page names $\lambda$, the parasitic work and the leakage; of $\eta_I$ it says only that it "has been correlated". Double counting is possible and unproven, and I withdraw the statement that `massAngMom` is better supported. The default stays `mixedOut` (D5, [11 §6](11_Solver_Verification.md)).

| JetCat mode 1 | PR | $\eta_p$ | $\eta_s$ |
|---|---|---|---|
| Sprint 1: $\lambda$ in area, mixed out | 4.340 | 0.8339 | 0.7972 |
| $\lambda$ in area, $p_0$ held | 4.380 | 0.8391 | 0.8033 |
| source $\lambda$, mixed out | 4.327 | 0.8322 | 0.7953 |
| **source $\lambda$, $p_0$ held** | 4.344 | 0.8344 | 0.7978 |

The two errors nearly cancel: the consistent combination differs from Sprint 1 by 0.1 % in PR and 0.05 points. The exit width does not cancel: 5.75 mm instead of 6.29 mm.

## 7. Reynolds number and clearance corrections

- **Sprint 1.** No change of method. Convergence of the coupled loop is now recorded (ER-21).
- **Audit.** All constants match CR p. 279, 307, 311, 313. Independent evaluation agrees within 0.01 %. $Re$ uses $L_B$; with the generated length $\Delta\eta_{Re}$ becomes slightly smaller.

## 8. Design-point selection (ER-04)

- **Before.** Candidates were evaluated with a fixed inlet angle, a different thickness and no size correction, and the optimised inlet angle was then dropped.
- **Why wrong.** The design that was selected was not the design that was solved.
- **Change.** One function, `impellerChain`, serves both. The inlet angle is carried over.
- **Effect (mode 3).** Inlet angle 54.14° instead of 60°. Margin -29.4 % with the old selector, -23.1 % with the new one. Efficiency unchanged to 0.01 points.
- **Audit.** Correct. The objective remains the target correlation, see [07](07_Optimization_Readiness.md).

## 9. Pressure ratio matching

- **Sprint 1.** Not changed. The secant works on $\ln PR$ at fixed $r_2$. Final error below 1e-4, checked by the gate. In modes 1 and 2, PR is an output. JetCat delivers 4.34 against a target of 3.6, and this is reported, not corrected.

## 10. Convergence reporting (ER-03, ER-10)

- **Before.** The inlet flag read a field that does not exist and defaulted to *true*. A choked diffuser march passed its last point off as the exit.
- **Change.** Flags are read from the fields the modules write. An incomplete march sets `converged.all = false`.
- **Audit.** Two gaps found and closed on this branch, with no change to any number:
  - the shroud control-point loop had no flag. It now has one (it takes 23 and 39 of 80 steps);
  - a missing rake balance fell back to $K=0$ with a warning only. The gate now rejects it.

## 11. Acceptance criteria (ER-06, ER-10, ER-19)

- **Before.** None. **Change.** Every limit is evaluated on the final state, and a check that did not run counts as failed.
- **Assumption.** Geometric margin > 0 (your decision). It is necessary, not sufficient. A's own threshold, $C_rA_{th}/A^*\ge1.1$, is stricter.
- **Audit.** Both cases are rejected for the throat alone, and rightly.

## 12. Rejected export (REQ-034)

- **Before.** Any geometry was written as if valid. **Change.** Failing designs go to `REJECTED_<name>/` with the reasons.
- **Audit.** Tests confirm that nothing reaches the accepted folder, and that `onFail='none'` writes nothing.
