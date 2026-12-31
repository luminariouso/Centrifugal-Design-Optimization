# 17 Inlet continuity, blade count, averaging, correction factor, stations

> **31 December 2026:** the meridional length $L$ used here belongs to another mean line than $L_B$ and is about 6 % too short. The hub-to-shroud loss is therefore 0.18 to 0.20 points too high and the clearance loss 0.02. Correct numbers of the analysis: [21](21_Fixed_Impeller_Analysis.md), section 6.

Sprint 2A, 29 December 2026, revised 30 and 31 December. **Investigation only: no file of the package, no default and no baseline is changed.**
Your decisions taken as given: Aungier (2000) complete, (1995) for comparison, velocity between the blades, generated contraction ratio, zero requested incidence as reference.

Labels: **[P]** published equation or statement, **[I]** my interpretation of a published text, **[D]** derived here, **[N]** computed here on finished designs. None of it is validation.
Document 16 is on the branch `dev/bladegen-export-geometry`.

A00 = Aungier (2000), read on the page images on 31 December ([19](19_Aungier_2000_Printed_Pages.md)). A95 = Aungier (1995b), printed page. S = Schiff (2013). Points = points of stage polytropic efficiency.

**Revised after two independent reviews** (of `33cef40` and of `d5dca7d`). Section 9 lists each finding and what I did. New: loading with the velocity of the generated blade, loading ceilings 0.80, 0.90 and 1.00, throat velocity marked *unavailable* on choked designs, four ways to normalise the incidence loss.

## 1. Results

| Question | Answer |
|---|---|
| **Inlet continuity** | In the five designs checked, the generated blade leaves 0.5 to 1.2 % less flow area than the sizing assumed. Solved on the generated blade, $C_{m1}$ rises by 0.7 to 1.5 % and mean incidence falls by 0.2 to 0.4°. Throat capacity does not change |
| **Jump at 62°** | The blade count goes from 13 to 14 at +6.53°, where 13 blades reach $BL=0.9$. One blade costs 2.1 % capacity. With a fixed count there is no jump |
| **Fixed counts** | All limits met with $BL\le0.90$: 0 points of 80 for 11 and 12 blades, 1 for 13, **18 for 14**, 9 for 15, 5 for 16. None at the reference incidence, zero |
| **Loading ceiling** | 0.80: only 15 and 16 blades pass (7 and 5). 1.00: 13 blades pass most often (23). So the "best" count follows the ceiling |
| **Loading, corrected velocity** | $BL$ falls by 0.04 to 0.28 %. The 0.90 crossing at 62° moves from +6.53° to **+6.90°**. No count changes at 0.80 or 0.90 |
| **Averaging** | Mean radius, RMS or equal net area: 0.01 points or less. **What is averaged matters more:** loss coefficients instead of local energies make the metal term of case A 2019.5 instead of 1798.7 J/kg |
| **(5-24), (5-25)** | Read on p. 80: as derived. **One ambiguity stays:** the print does not say *ideal* in the factor; his stated purpose needs it. The actual state gives 0.8 to 1.1 points less loss |
| **Stations** | Only incidence (up to 1.3 points) and the supercritical loss (up to 0.22) react clearly to the inlet station. Every other loss moves by less than 0.07. Section 7 has the station for each |

## 2. Inlet continuity on the generated blade

**Cause.** The sizing assumes a blade angle linear in radius, S (3.54), p. 31 [P]. The straight-line-element blade has another law between hub and shroud ([docs/12](12_Inlet_Verification.md)) [D]. It is steeper, so the metal blocks more:
$$A_{1}=\int_{r_h}^{r_s}\left(2\pi r-\frac{Z\,t}{\cos\beta(r)}\right)dr.$$
In case A, -0.88 % comes from the angle law and -0.21 % from the radial steps of the sizing.

**Solution for a fixed blade [D].** Geometry and duty are given, so the velocity has to follow. Uniform state, $\rho(C)\,C_{m1}A_{1}^{gen}=\dot m$, subsonic root. A small change grows by $1/(1-M_m^2)$, $M_m=C_{m1}/a_1$.

| Design [N] | $A_1$ | $C_{m1}$, m/s | Mean incidence | $M'_{1s}$ | $W_{1s}/W_{th}$ | Loss, points |
|---|---|---|---|---|---|---|
| Case A, 80 000 rpm | -1.10 % | 167.10 → 169.60 | -1.89 → -2.26° | 1.290 → 1.294 | **unavailable** | (8.52 → 8.61) |
| Reference, 54.2°/0° | -0.48 % | 183.41 → 184.68 | -1.18 → -1.37° | 1.185 → 1.188 | **unavailable** | (7.61 → 7.63) |
| 62°/+6° | -1.14 % | 145.43 → 147.52 | +2.95 → +2.61° | 1.203 → 1.206 | **unavailable** | (7.82 → 7.80) |
| 62°/+8° | -1.17 % | 145.66 → 147.79 | +4.72 → +4.37° | 1.205 → 1.208 | 1.369 → 1.372 | 7.75 → 7.73 |
| 64°/+14° | -1.15 % | 135.93 → 137.83 | +9.72 → +9.41° | 1.212 → 1.214 | 1.716 → 1.719 | 8.57 → 8.50 |

- **The first three designs choke.** No subsonic throat velocity exists, so the stall ratio $W_{1s}/W_{th}$ does not either. My first version printed 1.299, 1.200 and 1.226. Those were $W_{1s}/a^*$, the shroud velocity over the *sonic* one, and should not have stood there.
- **Losses in brackets are diagnostics.** Friction and entrance diffusion need a throat velocity and get $a^*$ there. They describe no operating point and do not belong in a comparison.
- **Two projected areas at one station.** Continuity uses $A_m=\int(2\pi r-Zt/\cos\beta)\,dr$. The contraction ratio (5-31) uses the area normal to the blade, $A_{LE}=\int(2\pi r\cos\beta-Zt)\,dr$. Case A: 5250.9 and 2578.2 mm². Integrating the second over the span is a choice of this project [I]: A00 writes it for a mean line.
- **Over all 623 solved points:** area -2.07 to -0.08 %, $C_{m1}$ +0.16 to +2.60 %, incidence -0.58 to -0.05°.
- **The capacity ratio stays exactly the same.** It depends on throat, rothalpy and blade speed, not on $C_{m1}$.
- **Proposal for the analysis solver:** always solve $C_{m1}$ on the generated blade. Then continuity closes by construction. **Leave the sizing as it is** and keep reporting the residual. The sizing with the generated law exists already, as an experiment in docs/12.
- **Hypothesis, stated:** $C_{m1}$ is the velocity between the blades. No sentence of A00 says so for the impeller inlet.
- **Assumption kept:** uniform $C_{m1}$, no boundary layer, no curvature (A00 (5-26) left out, [docs/15](15_Primary_Source_Verification.md)).

Incidence in degrees at hub / mean / shroud, and the mean radius used [N]:

| Design | Mean radius, mm | Requested | Generated, sizing $C_{m1}$ | Generated, corrected $C_{m1}$ |
|---|---|---|---|---|
| Case A | 34.548 | -11.19 / 0 / -2.80 | -11.15 / -1.89 / -2.81 | -11.52 / -2.26 / -3.11 |
| Reference | 33.042 | -9.34 / 0 / -2.33 | -9.30 / -1.18 / -2.34 | -9.46 / -1.37 / -2.51 |
| 62°/+6° | 35.499 | -0.35 / +6.00 / -0.09 | -0.32 / +2.95 / -0.10 | -0.69 / +2.61 / -0.37 |
| 62°/+8° | 35.555 | +3.51 / +8.00 / +0.88 | +3.54 / +4.72 / +0.87 | +3.16 / +4.37 / +0.59 |
| 64°/+14° | 36.171 | +14.59 / +14.00 / +3.65 | +14.61 / +9.72 / +3.64 | +14.24 / +9.41 / +3.39 |

The radius that halves the *generated* annulus differs from the one used by -0.011 to +0.043 mm over all points. `feasibility_counts.csv` holds both, `r1m` and `r1m_gen`.

## 3. The jump between +6.5° and +7° at 62°

![Jump](figures/17_blade_count_jump.png)

*Inlet flow angle 62°, steps of 0.1°. Circles: the count the package chooses. **(a)** Blade loading. **(b)** Contracted throat area over the sonic area needed.*

| Requested incidence [N] | What happens |
|---|---|
| +6.09° | 13 blades begin to pass the flow |
| **+6.53°** | 13 blades reach $BL=0.9$. The package takes 14. Capacity drops from 1.009 to 0.988 |
| +7.24° | 14 blades begin to pass the flow |

**So the gap from +6.53° to +7.24° is not aerodynamic.** It comes from a whole number and a sharp limit. Neither curve has a step of its own: the largest change per 0.1° is 0.002.

**Where the 2.1 % go**, at +6.5°, 13 to 14 blades [N]: throat area -2.05 %, sonic area needed -0.28 %, contraction ratio -0.35 %.

**How firm is 0.9?** [P] A00 (6-22), p. 121 sizes the count with $2\Delta W/(W_1+W_2)\le0.9$. On p. 153, (7-60), he prefers 0.8 and says that values above 1.0 should be avoided. At +8°, 13 blades have 0.906. It is a design rule, not a cliff.

**Loading with the velocity of the generated blade [D].** Same work, length, exit state and mean radius; only the inlet velocity is corrected, $W_{1,g}=\sqrt{C_{m1,g}^2+(\Omega r_{1m})^2}$:
$$BL_g=BL\,\frac{W_1+W_2}{W_{1,g}+W_2}.$$

| 62°, 13 blades [N] | $BL=0.90$ is reached at |
|---|---|
| sizing velocity (what the package selects with) | +6.53° |
| velocity of the generated blade | **+6.90°** |
| the same, at the radius that halves the generated annulus | +6.92° |

At +6.8° the loading is 0.9011 with the first and 0.8996 with the second; four rows of the scan change sides. **So the position of the jump is known to about 0.4°, no better.** The package keeps its selection rule. A coupled redesign would also move radius, work and exit triangle.

## 4. Maps for fixed blade counts

![Fixed counts](figures/17_fixed_counts.png)

*80 designs per panel, 73 576 rpm, PR 3.595 to 3.606, D1 to D4, package thickness. Colour: contracted throat area over need, generated contraction ratio. No symbol: the throat is too small.*

| Limit | Source [P] | Range found [N] |
|---|---|---|
| Capacity $C_rA_{th}\ge A^*$ | A00 (5-31), (5-32), p. 83 | 0.78 to 1.19 |
| Loading $BL\le0.90$, **your decision** for the sizing | A00 (6-22), p. 121; S p. 24 | 0.69 to 1.11 |
| $D_{eq}\le2$; 1.6 to 1.7 advised at design | A00 (4-41), p. 66-67; p. 153 | 1.48 to 1.72, **never decisive** |
| $W_2/W_1\ge0.65$; 0.75 desirable | A00 p. 153 | 0.79 to 0.88, never decisive |
| Stall $W_{1s}/W_{th}<1.75$ | A00 (5-29), p. 82 | decisive at a few points; **unavailable** where the flow does not pass |

| Blades | Flow passes | and $BL\le0.9$ | All limits | All, if $BL\le1.0$ | Capacity ≥ 1.1 |
|---|---|---|---|---|---|
| 11 | 42 | 0 | **0** | 0 | 10 |
| 12 | 36 | 0 | **0** | 15 | 6 |
| 13 | 24 | 1 | **1** (64°/+8°) | 23 | 3 |
| 14 | 18 | 18 | **18** | 18 | 1 |
| 15 | 9 | 9 | **9** | 9 | 0 |
| 16 | 5 | 5 | **5** | 5 | 0 |

**The ceiling decides the count** [N], points of 80 that meet all limits:

| $BL$ at most | Role | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|
| 0.80 | sensitivity | 0 | 0 | 0 | 0 | **7** | 5 |
| **0.90** | sizing | 0 | 0 | 1 | **18** | 9 | 5 |
| 1.00 | sensitivity | 0 | 15 | **23** | 18 | 9 | 5 |
| 1.00, corrected velocity | sensitivity | 0 | 17 | **23** | 18 | 9 | 5 |

At 0.80 and 0.90 the corrected velocity changes no entry.

- **With the smallest count that respects the ceiling** at each point, 8 of 80 pass at 0.80 (14 to 16 blades), 18 at 0.90 (13 or 14), 28 at 1.00 (12 or 13).
- **Of all fixed-count points at 0.90, 33 pass and one has $C_rA_{th}/A^*\ge1.1$.** Passing the limits does not mean free of choking loss.
- **Each further blade** costs 1.3 to 3.3 % capacity and saves 6 to 8 % loading.
- **Fewer blades are limited by loading, more blades by the throat.** Under the 0.90 rule 14 blades leave the most room on this grid. That is no optimum: it depends on the ceiling, the grid and its limits.
- **Stall** removes 5 points with 11 blades, 3 with 12, 1 with 13, none from 14 on. It is unavailable at 38, 44, 56, 62, 71 and 75 points (11 to 16 blades), all choked, and counted there as neither pass nor fail.
- **The lowest requested incidence that works on this 2° grid is +8°.** In the finer scan of section 3, 13 blades at 62° meet all limits from +6.09 to +6.53°. Your reference, zero, never passes.
- **Capacity 1.1**, where A00's choking loss vanishes, is met once with 14 blades, at 64°/+14° (1.103), at $W_{1s}/W_{th}=1.72$, just below the stall limit.
- **No optimisation.** The map ranks nothing by efficiency.

## 5. Incidence: which average?

Three choices are often mixed up. All with the angle of the **generated** blade and the velocity between the blades.

**(a) Angle.** Degrees [N], $C_{m1}$ of the sizing:

| | Hub | Mean line | Shroud | Weighted 1:10:1 | Integral over the net annulus |
|---|---|---|---|---|---|
| Case A | -11.15 | **-1.89** | -2.81 | -2.74 | -2.98 |
| Reference | -9.30 | **-1.18** | -2.34 | -1.96 | -2.27 |
| 62°/+8° | +3.54 | **+4.72** | +0.87 | +4.35 | +4.40 |

**(b) Mean radius.** First term of A00 (5-27), J/kg [N], case A:

| Mean radius | mm | Loss 1:10:1 | Points |
|---|---|---|---|
| RMS, halves the open annulus | 34.267 | 272.6 | 0.132 |
| Halves the net annulus, sizing law | 34.553 | 276.5 | 0.134 |
| Halves the net annulus, generated law | 34.567 | 276.7 | 0.134 |
| Arithmetic mean | 29.476 | 243.5 | 0.118 |

**(c) What is averaged** [N]. With $q=\tfrac12W_1^2$ and $\langle\cdot\rangle$ the weights 1:10:1, $\langle h\rangle$ is not $q_m\langle h/q\rangle$. A00 p. 82 weights loss *coefficients* [P]. J/kg:

| | Without metal | With metal | Metal alone | Points, without / with |
|---|---|---|---|---|
| **Case A** | | | | |
| local energies, RMS radius | 272.59 | 2058.69 | 1786.09 | 0.13 / 1.01 |
| local energies, mean radius of the package | 276.43 | 2075.15 | 1798.71 | 0.13 / 1.02 |
| **coefficients times $q_m$**, same radius | 295.38 | 2314.92 | **2019.54** | 0.14 / 1.14 |
| entropy of every stream tube, mass average | | | | 0.16 / 1.05 |
| **62°/+8°** | | | | |
| local energies, RMS radius | 564.18 | 1677.66 | 1113.48 | 0.33 / 0.99 |
| local energies, mean radius of the package | 563.52 | 1683.52 | 1120.00 | 0.33 / 0.99 |
| **coefficients times $q_m$**, same radius | 563.35 | 1819.65 | **1256.30** | 0.33 / 1.07 |
| entropy of every stream tube, mass average | | | | 0.25 / 0.91 |

- **A correction.** `primarySource.py` gave 2038.48 J/kg for the metal term of case A. It subtracted a loss averaged as energy from one averaged as coefficient. Switching the metal term alone, everything else equal, gives **2019.54**; the other 18.94 come from the averaging. The numbers in documents 14 and 15 did not use the wrong value.
- **The two averages differ by up to 0.13 points** in the table above. The mass average of the entropy lies nearer to the energy average. It is a check, not a replacement: the weights belong to his empirical set.

**(d) Weights** [N], RMS radius, local energies:

| Design | Term | 1:10:1 | Integral | Difference, points |
|---|---|---|---|---|
| Case A | first term | 272.6 | 357.7 | +0.04 |
| | with metal | 2059 | 2186 | +0.06 |
| 62°/+8° | first term | 564.2 | 425.2 | -0.08 |
| | with metal | 1678 | 1573 | -0.06 |

**The convention I propose**
1. **Mean surface:** equal *flow* areas on both sides, A00 p. 73 [P]. With metal in the flow area that is the net annulus of the generated blade [I]. It is also what S (3.59) and the package mean. Use RMS only to compare with the diagnostic value 272.59.
2. **Weights 1:10:1 on the loss coefficients**, A00 p. 82 [P]. They belong to his empirical set, so do not replace them by an integral. Report the integral as a check.
3. **Never average the angle.** The loss is quadratic, and -1.89°, -2.74° and -2.98° are all "the mean incidence" of the same blade. Quote hub, mean and shroud.

4. **Switch one term at a time** when its size is quoted: same radius, weights, velocities and normalisation on both sides.

## 6. The correction factor (5-24), (5-25)

**Text [P], A00 p. 80:** the loss coefficients refer to the inlet, but are applied at the discharge. The factor keeps the entropy rise unchanged. He refers to (2-8).
$$p'_{t2}=p'_{t2,id}-f_c\,(p'_{t1}-p_1)\sum\bar\omega,\qquad f_c=\frac{\rho'_{t2}T'_{t2}}{\rho'_{t1}T'_{t1}}$$

**Derivation [D].** At constant total enthalpy, (2-8) gives $T\,ds=-v\,dp$, so $ds=-dp/(\rho T)$. The same $ds$ at both stations:
$$\frac{\Delta p_2}{\rho'_{t2}T'_{t2}}=\frac{\Delta p_1}{\rho'_{t1}T'_{t1}}\ \Rightarrow\ f_c=\frac{\rho'_{t2}T'_{t2}}{\rho'_{t1}T'_{t1}}\quad\text{as printed.}$$
For a perfect gas $\rho T=p/R$, so $f_c=p'_{t2}/p'_{t1}$. For a *finite* loss:

| Discharge state in $f_c$ | Result for $p'_{t2}$ | Entropy |
|---|---|---|
| **ideal** | $p'_{t2,id}\,(1-\Delta p_1/p'_{t1})$ | **exactly** that of the loss at the inlet |
| actual | $p'_{t2,id}\,/\,(1+\Delta p_1/p'_{t1})$ | too small by second order |

**On p. 80 the factor carries no index *id*, although (5-24), one line above, uses it** [P]. Read literally, the factor takes the actual state. His stated purpose, on p. 30 and again on p. 80, is an unchanged entropy rise [P], and only the ideal state gives that for a finite loss [D]. So the ideal state stays my derivation, supported by his text but not printed in his formula.

**Checks** [N], 62°/+8°. With no loss both forms give zero. With the ideal state the entropy residual is zero for every loss. With the actual state it is $-(\Delta p_1/p'_{t1})^2$ to leading order:

| $\sum\bar\omega$ | Entropy at the inlet, $\Delta s/R$ | Residual, ideal | Residual, actual |
|---|---|---|---|
| 0 | 0 | 0 | 0 |
| 0.001 | 4.284·10⁻⁴ | 0 | -1.8·10⁻⁷ |
| 0.01 | 4.293·10⁻³ | 0 | -1.8·10⁻⁵ |
| 0.260 (the design) | 0.1179 | 0 | -1.2·10⁻² |

| Points [N] | $\sum\bar\omega$ | $f_c$ ideal | Loss at the inlet | (5-25) ideal | (5-25) actual | without $f_c$ | A95 (32), (33), same coefficients |
|---|---|---|---|---|---|---|---|
| Case A | 0.292 | 2.516 | 8.52 | **8.52** | 7.41 | 3.24 | 10.20 |
| Reference | 0.247 | 2.321 | 7.61 | **7.61** | 6.82 | 3.17 | 9.03 |
| 62°/+8° | 0.260 | 2.196 | 7.75 | **7.75** | 6.93 | 3.42 | 9.12 |
| 64°/+14° | 0.287 | 2.166 | 8.57 | **8.57** | 7.58 | 3.82 | 10.05 |

**Against A95 [P], p. 363.** His earlier factor corrects a *head* loss:
$$f_c=\frac{2T'_{T2}}{T'_{T1}+T'_{T2}}\cdot\frac{2(P'_{T1}-P_1)}{\rho_1W_1^2}.$$
Its first part moves the loss from mid passage to the tip. Its second part turns a velocity head into a velocity pressure. I checked this on the printed page.

**A correction to how document 15 reads.** It says the two sets give similar totals (8.07 against 7.61 at the reference design). **That is two differences cancelling** [N]: A95 has no metal term, which makes it smaller; its factor makes the same coefficients about 19 % larger (8.07 against 6.78). Never combine coefficients of one edition with the factor of the other.

**Proposal for the solver [D]:** no factor at all. Take $p'_{t1}-\Delta p_1$ and $T'_{t1}$, read the entropy, and find $p'_{t2}$ from that entropy and $h'_{t2}$. This is his requirement itself. It equals (5-24), (5-25) for a perfect gas, holds for any gas model, and avoids the ambiguity.

**One geometry for one budget.** The choking loss at 62°/+8° is 6.93 points with my throat area (ratio 1.01317) and 7.09 with the package's (1.01289). Both stand in the results file. In the solver only one calculation may feed all losses.

**Second printed source:** none found. Schiff's thesis has no such factor.

## 7. The station of each loss

**Two ways to depend on the inlet [D].** Most coefficients have the form $(X/W_1)^2$ and are multiplied by $p'_{t1}-p_1$. Then $W_1$ only normalises, and the station enters through $(p'_{t1}-p_1)/W_1^2$. That differs by 1.2 to 2.5 % between the two stations. Only where $W_1$, $C_{m1}$ or $M'_1$ drives the loss itself does the choice matter.

"Ahead" is the open annulus. Points [N] at the reference design, 62°/+8°, 64°/+14°. **The reference design chokes: its values are diagnostics** (section 2).

| Loss | A00 | Station | Basis | Between | Change if ahead |
|---|---|---|---|---|---|
| **Normal shock** | p. 81-82 | **just ahead of the leading edge**, hub, mean, shroud | [P] it accounts for bow shocks (p. 81); [I] a bow shock stands before the metal | 0.027, 0.034, 0.036 | -0.018, -0.014, -0.012 |
| **Incidence, velocity term** | (5-27), p. 82 | **between the leading edges**, after the shock | [I] docs/15, section 3; [D] ahead, it would charge the metal twice | 0.064, 0.299, 1.227 | **+0.20, +1.03, +1.30** |
| **Metal term** | (5-27), p. 82 | **between**, right behind the edge | [D] exact for $W_1$ in the passage | 0.741, 0.783, 0.659 | -0.08, -0.05, -0.03 |
| **Entrance diffusion** | (5-28), p. 82 | between, to the throat on the mean surface | [P] throat velocity from mass and rothalpy, with blockage; [I] $W_1$ | 0, 0, 0 | 0 |
| **Inducer stall** | (5-29), (5-30), p. 82-83 | shroud between the blades, to the throat | [P] ratio; [I] station of $W_{1s}$ | **unavailable**, 1.372, 1.719 (ratio) | -0.03, -0.03 |
| **Choking** | (5-31), (5-32), p. 83 | **throat**: relative total state there, area with $C_r$ | [P]; [I] $A_1$ in $C_r$ is the generated one | not in the sums | none |
| **Skin friction** | (5-33), p. 83 | whole passage: $W_1$, $W_{th}$, $W_2$; $d_H$ from throat and tip | [P] | 3.10, 3.06, 2.91 | +0.07, -0.07, -0.04 |
| **Blade loading** | (5-34), (4-42), p. 83, 67 | whole passage, from the blade work | [P] | 0.88, 0.75, 0.78 | +0.02 |
| **Hub to shroud** | (5-35), p. 83 | whole passage, mean of $W_1$ and $W_2$ | [P] | 1.28, 1.62, 1.72 | -0.06, -0.04, -0.02 |
| **Distortion** | (5-36), p. 84 | **tip, inside the blades**: $C_{m2}$, $\lambda$ | [P] | 0.10, 0.09, 0.09 | +0.002 |
| **Wake mixing** | (5-37) to (5-39), p. 84 | **tip, from inside to outside** the blades, meridional part only | [P] | 0.11, 0.13, 0.13 | +0.003 |
| **Clearance** | (5-40), (4-17) to (4-19), p. 84, 59-60 | whole blade, mean pressure difference, meridional length $L$ | [P] | 0.68, 0.53, 0.50 | -0.02, -0.01, 0 |
| **Supercritical** | (5-41), (5-42), p. 84-85 | $M'_1$, $W_1$ **between**; sonic velocity at mid passage | [P] mid passage; [I] $M'_1$ | 0.64, 0.43, 0.45 | **-0.22, -0.10, -0.08** |
| **Total pressure** | (5-24), (5-25), p. 80 | loss taken at the inlet, entropy carried to the tip | [P], section 6 | | |
| **Sum** | | | | 7.63, 7.73, 8.50 | -0.09, +0.78, +1.13 |

- **Shock ahead, everything else between,** changes the sum by -0.01 to -0.02 points. So the one open station hardly matters. I propose it for physical consistency.
- **Order at the leading edge:** shock, then incidence, A00 p. 82 [P]. His text does not say that the incidence uses the velocities behind the shock. The bracket in (5-27) is the same either way ([docs/15](15_Primary_Source_Verification.md), section 4) [D].
- **Do not move single terms.** "Ahead" for incidence belongs to another model, Galvas after Stanitz, with its own metal correction ([docs/14](14_Impeller_Loss_Investigation.md), section 3).

## 8. Decisions

| # | Question | State |
|---|---|---|
| 1 | Loading ceiling | **decided by you:** 0.90 for the preliminary sizing, 0.80 and 1.00 as sensitivity cases |
| 2 | Requested incidence | **decided by you:** zero stays the reference |
| 3 | Performance model | **decided by you:** complete Aungier (2000). The pages are read, [19](19_Aungier_2000_Printed_Pages.md) |
| 4 | $C_{m1}$ in the analysis solver | open. My advice: solve it on the generated blade; sizing unchanged |
| 5 | Map with a fixed count | open. My advice: report 13, 14 and 15 separately, plus the jump of section 3 as one explanatory figure |
| 6 | Averaging | open. My advice: section 5, coefficients with 1:10:1, three angles instead of one mean |
| 7 | Correction factor | **decided by you:** through the entropy; the actual state as sensitivity, [21](21_Fixed_Impeller_Analysis.md). For A95 only his own (32), (33) |
| 8 | Shock station | open. My advice: ahead of the leading edge; an interpretation |

## 9. Answers to the two reviews

| Finding | Checked | What changed |
|---|---|---|
| Loading used the sizing velocity | **right.** +6.53° → +6.90°, +6.92° with the new radius: same numbers | sections 3 and 4; columns `BLg`, `Deqg`, `W2W1g`, `W1g` in the CSV |
| Sonic velocity stood in for the throat velocity on choked designs | **right** | the ratio is unavailable there; $W_{1s}/a^*$ has its own name; losses marked as diagnostics |
| Metal term 2038.48 J/kg mixes two averages | **right:** 2019.54 | `primarySource.py`, section 5 (c) |
| Averages: energies or coefficients | same six values | section 5 (c), and a mass average of the entropy |
| Ideal or actual pressure in (5-25) | same 6.77 points at 62°/+8° (6.93 since 31 December) | labelled as derivation; zero-loss limit and residual in section 6 |
| Two areas at one station | right | section 2 |
| Counts at 0.80, 0.90, 1.00; one point of 480 above 1.10 | same numbers | section 4 |
| Two throat calculations in one budget | right: 6.91 and 7.07 points (6.93 and 7.09 since 31 December) | section 6 |
| Inverse ratio in the choking loss, also in Kovář et al. (2021) (20) | right, read on the publisher's page | [15](15_Primary_Source_Verification.md), section 6: now a *suspected* inversion, with both limits |
| Mean radius used, three angles | added | section 2 |
| 2019.54 J/kg does not show which average Aungier recommends (third review, of `d57d753`) | right. It isolates one term under one convention. The convention itself is on p. 82: he averages coefficients, [19](19_Aungier_2000_Printed_Pages.md) | confirmed on the page |
| Eckardt thickness from velocity plots; DLR and NASA records | noted as leads, not read | 15, section 9 |

## 10. Limits, and how to repeat it

- **Finished designs, nothing iterated.** With the new losses the exit state moves: [20](20_Closed_Impeller_Analysis.md).
- **Loss models outside their evidence:** shroud Mach number 1.16 to 1.26 over the maps, above what A00 documents ([docs/14](14_Impeller_Loss_Investigation.md), section 5).
- **The map belongs to this duty,** thickness and speed.

```
octave-cli --eval "addpath('investigation'); feasibilityMap('m/map_Z14.json', {}, 73576.15382, 46:2:64, 0:2:14, 14);"     # 11 to 16, NaN = free
octave-cli --eval "addpath('investigation'); feasibilityMap('m/scan62_Z14.json', {}, 73576.15382, 62, 6:0.1:8, 14);"       # 13, 14, NaN
octave-cli --eval "addpath('investigation'); dumpDesigns('designs1.json', 1);"
octave-cli --eval "addpath('investigation'); dumpDesigns('check.json', [], [54.2304065909 0; 62 6; 62 8; 64 8; 62 10; 64 14], 73576.15382);"
python3 investigation/inletStations.py designs1.json check.json m feasibility_counts.csv > inlet_stations.txt
```
Results: `investigation/results/inlet_stations.txt`, `feasibility_counts.csv` (623 designs, angles in degrees, otherwise SI). About 40 minutes in Octave.
