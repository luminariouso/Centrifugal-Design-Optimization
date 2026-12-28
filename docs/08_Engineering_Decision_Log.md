# 08 Engineering decision log

> **Update, solver verification ([11](11_Solver_Verification.md)).** D1 to D4 and D7 exist as switches; all were off by default at that time. Margins of corrected designs in Part B are superseded. Open decisions with current numbers: [12 §9](12_Inlet_Verification.md).
>
> **Update, 28 December 2026.** Decided by you: D1 to D4 together are the candidate formulation of the thesis; zero incidence means zero *requested* mean incidence; D5 mixed out, D7 off and $k=0.010$ stay; D6 is a sensitivity case; no efficiency ranking across incidence settings. The defaults were unchanged then.
>
> **Update, default migration ([13](13_Default_Migration_Plan.md)).** On your instruction D1 to D4 became the package defaults together, on a development branch with a pull request for your review. D5, D6, D7, $k$, zero requested incidence, the acceptance rule and the ranking restrictions are unchanged. No tuning constant was introduced. The former defaults stay available and tested as `sourceOptions('legacy')`.

Part A lists what was changed on the review branch. Part B lists corrections I propose and have **not** made. Part C records earlier decisions.

Margins are geometric throat margins for JetCat mode 1 / NASA preset / JetCat mode 3. Single-change effects start from Sprint 1: -33.4 / -36.9 / -23.0 %.

---

## Part A. Implemented on `review/sprint1-audit`

No aerodynamic result changes. All four baselines and all stored values are identical.

| # | Change | Reason |
|---|---|---|
| A1 | `designStatus.m`: six status labels, ranking values only for accepted designs | you asked for it (section 5) |
| A2 | `sensitivityStudy`: converged points only for reference, derivatives, elasticity; accepted only for ranking; throat check on by default; blade-count jumps flagged | section 5.1 |
| A3 | `sweep`: separate efficiency and PR fields, status columns; `S.eta_p` removed | section 5.2 |
| A4 | Every acceptance item has a kind: numerical, evaluation, physical, constraint | needed by A1 |
| A5 | Shroud control-point loop and rake balance report convergence and enter the gate | an unconverged geometry could pass as converged |
| A6 | Headers of modified functions completed; the false statement about station spacing corrected | section 8 |
| A7 | 14 tests, `verification/`, `docs/` | |

---

## Part B. Proposed, waiting for your decision

### D1. Shroud stations at equal meridional fraction (F1) and net mid-passage area (F6)

| Option | For | Against |
|---|---|---|
| **a. Correct both (recommended)** | what S p. 28, 33-34 and A p. 131 describe; hub already does it | all geometry changes; new baseline file |
| b. Correct F1 only | the clearer error | passage stays too low |
| c. Leave, document | no rework | cited method is not the implemented one; an examiner can find this |

Effect alone: F1 -22.8 / -27.2 / -16.9 %. F6 -25.0 / -28.9 / -15.4 %. No effect on PR or efficiency.
**Confidence:** high for F1. Good for F6: S describes net areas in words and in (3.61), but his text is less explicit about the inlet value.

### D2. Camber length from the geometry (F2)

| Option | For | Against |
|---|---|---|
| **a. Compute $L_B$ in the loop (recommended)** | S figs 3.5, 3.6, p. 35; A p. 53 | one more outer iteration, several geometry builds per solve |
| b. `LBratio` = 1.28 | trivial | a tuned constant, true for one design |
| c. Keep $r_2$ | CR p. 245 calls $0.5D_2$ typical | 19 to 23 % shorter than the blade that is built |

Effect: $Z$ 17/18/16 → 13/14/13. Margin -23.0 / -26.8 / -16.1 %. Fewer blades mean more slip, so less backsweep: $\beta_2$ -33.1° → -30.5°.

### D3. $W_2$ from the velocity triangle (F3)

**Recommendation: correct it.** The code's value contradicts its own $C_{\theta2}$. No serious alternative. Effect: one blade fewer, +2 to +3 points. The reported de Haller number rises from 0.74 to 0.83.

### D4. Where $\lambda$ belongs (F4)

| Option | For | Against |
|---|---|---|
| **a. $A_2=\dot m/(\rho_2C_{m2})$, $\lambda$ in the work equation (recommended)** | A 4-3, 4-5, 6-20; **Aungier 1995 eq (17), p. 5**; S 3.53 and 3.31; mass is conserved at the tip without a correction | exit width 8.5 % smaller (6.29 → 5.75 mm) |
| b. Keep $A_2=\lambda\dot m/(\rho_2C_{m2})$ | S 3.28 | creates the mass mismatch that ER-08 then had to repair |

Effect: $\beta_2$ -33.1° → -30.8°. Margin -0.4 to -0.8 points. Decide together with D5.

### D5. Mixing loss at the tip (F8)

| Option | For | Against |
|---|---|---|
| **a. Keep `mixedOut` (current)** | conservative; same momentum balance as Johnston & Dean (1966) eq (25), (26) | may count A 5-36 and 5-39 a second time; their equation is incompressible and gives 0.39 %, the code 0.92 %; they treat separated wakes, with a loss that matters above a wake fraction of 0.25 (here 0.20) |
| b. `massAngMom` | consistent with A sec. 9.4 | optimistic if $\eta_I$ does not contain the mixing loss |
| c. Mixed out for blade metal only | separates the two effects | A 5-39 covers the metal wake as well |

**Recommendation withdrawn.** I had recommended (b) because I read A p. 114 as saying that $\eta_I$ was correlated with his loss analysis. The page does not say that. You asked to keep (a), and nothing in the sources contradicts it. Johnston & Dean confirm the mathematics and do not answer the double-counting question. Effect of b alone: PR +0.9 to +1.1 %, $\eta_p$ +0.5 points. With D4a: PR +0.1 % and $\eta_p$ +0.05 points (JetCat), so the headline performance hardly moves. The switch already exists: `opts.compat.diffuserInlet`.

### D6. Blade thickness (F5)

| Option | Blade thickness in the passage, hub / shroud side | For | Against |
|---|---|---|---|
| a. Keep $0.04r_2$ | 2.54 / 2.54 mm | robust, easy to mill | no source; four to five times thicker at the casing than both published examples |
| **b. CR example (recommended as interim)** | 1.9 / 0.64 mm | published (p. 649); taper law already in the code (`ThicknessLaw='tapered'`) | an illustration in a stress chapter, not a design rule; leading-edge value still assumed |
| c. NASA CR-134782 distribution | 2.4 / 0.48 mm at 10 % | a real machined transonic impeller | read from a curve; larger wheel |
| d. Your own stress calculation | | the defensible end state | work |

Effect of b alone: -13.8 / -15.9 / -8.2 %. **Do not adopt b without a root-stress check** at 532 m/s (CR 19.1 to 19.6, p. 649). This is a decision about structure as much as aerodynamics.

### D7. Inducer incidence (F7)

| Option | For | Against |
|---|---|---|
| a. Keep mean 0° | A's first estimate | hub at -11.3°; chokes |
| b. A eq (6-15) exactly as printed | literal | impossible: needs $\sin\beta_1>1$ in all three cases |
| **c. The same limit with the meridional velocity (recommended)** | calculated, not chosen; matches its stated purpose; brings the hub to about 0° | the reading is my inference and must be declared as such in the thesis; the NASA case gets +9.2° |
| d. Set +4° by hand | NASA CR-134782 uses +2 to +4.4° | an arbitrary number |

The equation was unreadable at the time of the first audit. I found it in Aungier 1995, eq (12), p. 4 ([04 §5](04_Throat_Choking_Investigation.md)). No option carries an incidence loss, because the model has none.

With D1 to D4 and D6b: c gives +5.4 / +11.0 / +5.3 %, d gives +2.1 / +1.2 / +3.7 %. With D1 to D4 and the present thickness, c gives -1.0 / -0.9 / -1.8 %.

### D8. Order of splitters

| Option | For | Against |
|---|---|---|
| a. Sprint 2 = splitters now | planned | Sprint 1 geometry + splitters still chokes (-11 to -20 %) |
| **b. Corrections D1 to D7 first (recommended)** | splitters then add a real 3 to 4 points | Sprint 2 starts later |

### D9. Name of the NASA preset

**Recommendation:** rename it in reports to "high-speed test case". It does not represent the machine of CR-134782 ([06 §4](06_Verification_and_Validation.md)).

### D10. Diffuser friction constant $k$ (new)

| Option | For | Against |
|---|---|---|
| **a. Keep 0.010 until Japikse (1996) is read, and always quote the band (recommended)** | $C_f=0.0095$, inside Johnston & Dean's 0.005 to 0.01; pessimistic side | too much loss for their test stage, see [06 §5](06_Verification_and_Validation.md) |
| b. $k=0.008$ ($C_f=0.0075$) | middle of their range | no source names this value; PR 4.43 moves further from the rated 3.6 |
| c. $k=0.0042$, the authors' $C_f=0.005$ at their $Re$ | their own test | one stage at low speed; below the range quoted from Japikse |

Efficiency of JetCat mode 1 over their range: 0.862 to 0.831, that is +2.8 to -0.3 points from today. **Do not choose $k$ to improve the match with the rated PR.** That would be tuning on one number.

### Combined effect

| | $Z$ | PR | $\eta_p$ | $\eta_s$ | Margin |
|---|---|---|---|---|---|
| JetCat mode 1, Sprint 1 | 17 | 4.340 | 0.834 | 0.797 | -33.4 % |
| D1 to D5 | 13 | 4.332 | 0.833 | 0.796 | -12.0 % |
| + D6b | 13 | 4.306 | 0.829 | 0.792 | -5.9 % |
| + D7d, +4° | 14 | 4.308 | 0.830 | 0.792 | +2.1 % |
| + D7c instead, +5.7° | 14 | 4.308 | | | +5.4 % |
| JetCat mode 3 speed, Sprint 1 | 16 | 3.600 | 0.844 | 0.814 | -23.0 % |
| all, with D7d | 13 | 3.581 | 0.840 | 0.810 | +3.7 % |

Computed with the independent Python code, not with changed MATLAB. PR and efficiency barely react because the loss model does not see these changes ([07](07_Optimization_Readiness.md)).

---

## Part C. Earlier decisions

| Decision | By | Status after the audit |
|---|---|---|
| Diffuser inlet mixed out | you, on my advice | kept (D5) |
| Acceptance: geometric margin > 0 | you | keep. Consider A's $C_rA_{th}/A^*\ge1.1$ later |
| Rejected designs to `REJECTED_<name>/` | you | keep |
| Round $Z$ up | Schiff p. 106 | keep |
| $\lambda$ coefficient 0.022, hub cubic factor 2, incidence split 25 % | before Sprint 1 | confirmed against A |
| $k=0.010$ | before Sprint 1 | upper part of the range Johnston & Dean recommend; now D10 |
