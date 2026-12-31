# 19 Aungier (2000) read on the printed page

> **31 December 2026:** the meridional length $L$ used here belongs to another mean line than $L_B$ and is about 6 % too short. The hub-to-shroud loss is therefore 0.18 to 0.20 points too high and the clearance loss 0.02. Correct numbers of the analysis: [21](21_Fixed_Impeller_Analysis.md), section 6.

Sprint 2A, 31 December 2026. **Investigation only: no package file, default or baseline changed.** Source: your scan of the whole book, read as page images. The text layer was not used. The critical equations were enlarged from the 300 dpi scan.

**[P]** printed, **[I]** my interpretation, **[D]** derived here, **[N]** computed here. A95 = Aungier (1995), also on the page. Points = points of stage polytropic efficiency.

## 1. Results

- **All eight open items are readable, and all eight are as I had read them.**
- **One point stays open in the print itself:** which discharge state (5-25) means (section 3). **Decided by you on 31 December:** entropy preserved as primary, actual state as sensitivity.
- **Two errors of mine came to light elsewhere,** in equations I had not listed as open: the length in the clearance loss and the missing wall roughness. Together they add 0.19 to 0.30 points to the loss of a finished design.
- **The package's impeller equations from this book are as printed,** with one exception: the inlet area in (6-4). Its effect is small (section 5).
- **The book has four misprints** that matter for this work (section 4).

## 2. Equation by equation

| Page | Equation | On the page [P] | My earlier reading | Consequence |
|---|---|---|---|---|
| 58 | (4-12) tip blockage | $\bar\omega_{SF}\dfrac{p_{v1}}{p_{v2}}\sqrt{\dfrac{W_1d_H}{W_2b_2}}+\left[0.3+\dfrac{b_2^2}{L_B^2}\right]\dfrac{A_R^2\rho_2b_2}{\rho_1L_B}+\dfrac{\delta_{CL}}{2b_2}$ | same | none |
| 58 | (4-13) area ratio | $\beta_{th}$ is the angle of the blade **suction surface** at the throat | camber surface | 0.0001 in $B_2$ or less |
| **59-60** | **(4-18), (4-19) clearance** | length $L$: **meridional**, nomenclature p. 53. A95 (40), (41) the same | blade length $L_B$ | **+0.07 to +0.10 points.** The leakage work does not change |
| **74-75** | **(5-1) to (5-6) friction** | smooth, rough and transition | smooth wall only | **+0.12 to +0.21 points** with $R_a=1.6$ µm of the design data. He needs the peak-to-valley height; $e=\pi R_a$ follows from his sine wave, (5-8) [D] |
| 80 | (5-24), (5-25) | $f_c=\rho'_{t2}T'_{t2}/(\rho'_{t1}T'_{t1})$, no index *id* | same, ideal state | open, section 3 |
| 82 | (5-27) incidence | $0.8\,[1-C_{m1}/(W_1\sin\beta_1)]^2+[z_{FB}t_{b1}/(2\pi r_1\sin\beta_1)]^2$ | same | metal term confirmed, **outside** the factor 0.8, with *full* blades only |
| 82 | weights | loss *coefficients* of shock and incidence, mean value ten times hub and shroud | same | confirmed |
| 82-83 | (5-28) to (5-30) | loss less the incidence loss, not below zero; lower bound from the stall criterion on | same, but (5-30) was missing in the script | added. Inactive in all designs checked |
| 83 | (5-31), (5-32) | $X=11-10\,C_rA_{th}/A^*$ | same | confirmed. A95 (21) and Kovář et al. (2021) print the inverse ratio |
| 84 | (5-36) | $\lambda$ comes from (4-4) and **(4-12)** | $\lambda$ of the package used | see [20](20_Closed_Impeller_Analysis.md) |
| 84 | (5-37) to (5-39) | meridional components only, $W_{SEP}=W_2$ or $W_2D_{eq}/2$ | same | confirmed |
| 84-85 | (5-41), (5-42) | $0.4\,[(M'_1-M'_{cr})W_{max}/W_1]^2$ | same | confirmed, one prime missing (section 4) |

**Check values.** The answers on p. 294 to 296 contain worked numbers. My relations give the same: torque coefficients (4.3), roughness limit (4.4), blade angle 45.2° (4.5), blade work (4.6, 4.7), loss coefficient (2.2, 2.4) [N].

## 3. The open point: the state in (5-25)

- (5-24) writes $p'_{t2id}$ with an index for the ideal state. (5-25), just below, has none [P]. **Taken literally, it is the actual state.**
- He gives the purpose twice: the entropy rise must be the same whether the loss is taken at the inlet or at the discharge, p. 30 and p. 80 [P].
- For a finite loss only the ideal state does that exactly. The actual state falls short by the second order [D].
- **Size:** 0.8 to 1.1 points less loss with the actual state [N].

**My recommendation:** follow the stated purpose. Take the entropy of the loss at the inlet and carry it to the discharge. Mark it in the thesis as an interpretation, with the literal reading as a sensitivity case.

## 4. Misprints in the book

| Page | Printed | Should be | Why |
|---|---|---|---|
| 84, (5-41) | $M'_{cr}=M_1W^*/W_{max}$ | $M'_1$ | (5-42) subtracts it from $M'_1$; A95 (27) has the prime |
| 85, (5-43) | $h'_{t2}=h'_{t1}+IU_2^2$ | without primes | the sentence above it says *absolute* total enthalpy; (4-1) agrees |
| 145, (7-41) | $S_z=\sin\alpha_C\sin\bar\beta$ | $\cos\alpha_C\sin\bar\beta$ | $dz/dm=\cos\alpha_C$, or the tangent is no unit vector [D]. In an axial inlet the printed form gives no axial component |
| 67, exercise 4.3 | $Re=2\,000\,000$ | $200\,000$ | his answers on p. 296 fit only the second [N] |

The package does not use (7-41). It differentiates the generated surface.

## 5. The package against the page

- **As printed,** differences below $10^{-7}$ on seven designs [N]: slip (4-7) to (4-10), work and stage efficiency (6-2), $\lambda$ (6-5), parasitic work (6-8), $\eta_I$ (6-9), exit angle (6-10), blade angle (6-20), loading (6-22).
- **The exception: $A_1$ in (6-4).** `impellerOuterLoop.m` uses the open annulus. He defines $A$ as a passage area (p. 110), inside the blades (p. 53, 71) [P]. D1 also puts station 1 between the blades. With that area $\lambda$ rises by 0.002 to 0.004 and the backsweep falls by 0.04 to 0.08° [N].
- **Proposed correction, not implemented:** use the area between the blades there. It changes a production equation and every baseline slightly, so it is your decision and should wait for the next planned migration.

## 6. What else the pages say

- **The set belongs together.** Single loss models cannot be validated alone, p. 70. The blockage equation probably also corrects weaknesses of the slip and parasitic models, p. 57. So (4-12) must not go into the package by itself.
- **The book replaces the 1995 paper.** Head loss was "obsolete", p. 70; the blockage equation got "minor refinements", p. 58. This supports your choice of the 2000 set.
- **New difference:** the factor on the disk torque is 0.75 in (4-31), and 0.8 in A95 (38).
- **Range,** p. 70: flow coefficient 0.009 to 0.16, detailed validation to a pressure ratio of about 3.5, use to about 4.2, industrial compressors. He says that the validity beyond is not established.
- **The analysis feeds the design.** Efficiency, parasitic work and distortion factor of the preliminary design are to be revised from the analysis and the design repeated, answer 6.1, p. 297.
- **Inlet station:** still not stated for the impeller. For the vaned diffuser he says that incidence is best defined with the flow inside the vanes, metal included, p. 177. My inference stays an inference.

## 7. Blade construction, sections 7.4 and 7.5

| Page | On the page [P] | Compared with the package and document 16 |
|---|---|---|
| 144-145 | (7-36) to (7-39): straight line elements, stream surface found along them | same |
| 145-146 | (7-40) to (7-46): thickness normal to the mean blade surface | same. The package also normalises $\vec T$, so the thickness is exact when $\vec S$ and $\vec B$ are not at right angles |
| 146 | surfaces of three-dimensional blades: points at hub and shroud joined by straight lines | the **ruled flanks** of document 18, your separate sensitivity study |
| 146 | a constant-radius trailing edge is usual practice | supports your choice for CFD |
| 146 | (7-49): $\theta=\bar\theta\pm\tan^{-1}[t_\theta/(2r)]$ | document 16 left out the arctangent |

**Correction due in document 16:** in its comparison of four ways, the row "(7-49)" becomes 6.4 µm instead of 6.2 µm and a kink of 4.34° instead of 4.50° [N]. The conclusion there, and the exported blade, do not change. I leave that branch as it is until your native MATLAB run is done.

## 8. What was read

Pages 16-18, 21-24, 30-34, 36-42, 49, 51-86, 110-128, 143-146, 153, 177-178, 294-302. The rest was not read for this, among it the diffuser and volute relations of chapter 5 from p. 87 on.
