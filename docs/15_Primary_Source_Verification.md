# 15 Aungier 1995 against 2000, and the corrected throat ratios

> **31 December 2026:** the meridional length $L$ used here belongs to another mean line than $L_B$ and is about 6 % too short. The hub-to-shroud loss is therefore 0.18 to 0.20 points too high and the clearance loss 0.02. Correct numbers of the analysis: [21](21_Fixed_Impeller_Analysis.md), section 6.

| | |
|---|---|
| Status | **for review.** Sprint 2A. No package file was changed. The performance predictions are unchanged |
| Branch | `dev/sprint2a-investigation`, separate from pull request 3 |
| Code | `investigation/feasibilityMap.m` (corrected), `primarySource.py` (new), `impeller1d.py` (corrected and extended) |
| Numbers | `investigation/results/s2a_primary_source.txt`, `s2a_numbers.txt`, `map.txt`, `map_D6.txt`. GNU Octave 8.4.0 and Python |

**Labels.** **[P]** published. **[A]** assumption of this project. **[D]** derivation made here. **[N]** number computed here. No number here is compared with a measurement.

**Sources.** **A95** [Aungier 1995](https://doi.org/10.1115/1.2835669), all seven pages, equations read on the printed page. **A00** Aungier (2000), read on the page images on 31 December 2026, result in [19](19_Aungier_2000_Printed_Pages.md). Other letters as in [14](14_Impeller_Loss_Investigation.md). "Points" are points of $\eta_p$.

## 1. Results

1. **Your reviewer was right.** All 160 generated ratios were missing. They are now complete: **1.01289** at 62°/+8° and **1.10343** at 64°/+14°, as predicted.
2. **More designs pass.** With the generated blade 18 of 80 points have a contracted ratio above 1, not 13. One point, 64°/+14°, reaches 1.1 and has no choking loss.
3. **The original equations confirm A00**, with four differences: the metal term, the wake mixing, the correction factor, and the first term of the tip blockage. A fifth, in the choking loss, looks like an inverted ratio in A95 (section 6).
4. **Inlet station: between the blades.** Neither text says it outright for the impeller inlet, but five pieces of evidence point there. **My recommendation in 14, "ahead of the blades", was wrong.** The package's own inlet velocity is the matching one.
5. **Shocks:** both texts treat them alike, and neither gives an equation.
6. **I found two transcription errors of my own** in the loss module of 14 (section 8). The explicit loss totals rise from 4.7-7.5 to 6.6-8.4 points. Two more followed from the page images (section 8): now **6.9-8.6 points**.

## 2. The feasibility map

### 2.1 The error

`feasibilityMap.m` asked for `d.checks.throatReal.CrRatio`. That field does not exist. The solver stores `d.checks.CrRatio_real`. A guard for missing fields turned the mistake into a silent blank. Now a missing value stops the run.

Both maps were repeated, 80 points each. Margins, sizing ratios and pressure ratios are identical to the first run. No generated ratio is missing [N].

### 2.2 Three areas, three throat velocities

All use the same 3D throat area $A_{th}$ and sonic area $A^*$. They differ in the contraction ratio $C_r$, A95 (20) = A00 (5-31).

| Area | $C_r$ from | Use |
|---|---|---|
| geometric | none | acceptance rule of the package, CR (11.30) to (11.34) |
| sizing | $A_1\sin\beta_1$ with the linear blade angle of the inlet sizing | `design.throat` today |
| **generated** | $A_1\sin\beta_1$ of the blade that is really built | **the consistent one for a finished design** |

$W_{th}$ is solved from mass and rothalpy for each area. $W_{1s}/W_{th}$, the diffusion loss and the choking loss follow from it.

| Map result [N] | Geometric | Generated | Sizing |
|---|---|---|---|
| **Package blade:** ratio above 1 | 28 | **18** | 13 |
| ratio at least 1.1, no choking loss | 3 | **1** | 0 |
| largest ratio | 1.1352 | **1.1034** | 1.0619 |
| lowest requested incidence that passes | 5.8° | **6.3°** | 7.5° |
| largest $W_{1s}/W_{th}$ (stall from 1.75) | 1.804 | **1.714** | 1.583 |
| **D6 blade:** ratio above 1 | 60 | **59** | 57 |
| ratio at least 1.1 | 23 | **21** | 18 |
| stalled | 10 | **9** | 7 |
| ratio at least 1.1 and not stalled | 13 | **12** | 11 |

![Throat areas](figures/15_throat_areas.png)

*Package blade. **(a, b)** Throat capacity over the flow needed. **(c, d)** Stall ratio with the throat velocity of the same area. Points that choke have no subsonic throat velocity.*

- **The sizing ratio is too low for the finished blade**, by up to 3.9 %, because the generated angles are less tangential than the linear law.
- **It also hides stall.** A smaller area gives a higher $W_{th}$ and a lower $W_{1s}/W_{th}$. At 64°/+14° the generated value is 1.714, close to the limit.
- **So the room between choking and stall is narrow.** With the package blade one map point has neither a choking loss nor inducer stall. It has +14.6° hub incidence.

### 2.3 Independent check

Own Python code: throat distances minimised on splines, leading-edge area by Gauss integration, sonic area and throat velocity from the relations. The package uses polylines and strips.

| | 62°/+8° | 64°/+14° |
|---|---|---|
| Expected | 1.01289 | 1.10343 |
| Package, generated | **1.01289** | **1.10343** |
| Own leading-edge area with the package's throat | 1.01289 | 1.10343 |
| Fully independent | 1.01317 (+0.03 %) | 1.10418 (+0.07 %) |
| $A_{th}$, own / package, mm² | 2966.58 / 2966.45 | 3238.38 / 3237.42 |
| $W_{th}$, generated, own, m/s | 293.2 | 235.9 |
| $W_{1s}/W_{th}$, own / package | 1.369 / 1.368 | 1.716 / 1.714 |
| Sizing ratio, package | 0.98937, chokes | 1.06192 |

- **The small rest** is the position of the throat on the blade, spline against polyline. With 41 instead of 21 spanwise layers my values become 1.01377 and 1.10479.
- **62°/+8° changes verdict:** the sizing area chokes, the generated area passes.
- **64°/+14° clears 1.1 by 0.003 only.** That is not a safe margin.

### 2.4 A point for the package, not changed

`impellerThroat.m` forms `Wth`, `W1s_Wth`, `stall` and `aungierOK` with the **sizing** area, and `meanlineReport.m` prints them. No default decision uses them, because the geometric rule governs. For a finished blade they should use the generated area. **Proposed correction**, for your review with step 2B-2.

## 3. Inlet station and blade metal

**The question:** is $C_{m1}$ the velocity between the leading edges (annulus less metal) or ahead of them (open annulus)?

| Evidence | Points to |
|---|---|
| Both nomenclatures: $A$ is "an area inside the blade passage" (A95 p. 361; A00 p. 71) [P] | between |
| At the exit both use $A_2$ inside the blades, against $\pi d_2b_2$ outside (A95 (26), p. 363; A00 (5-38), p. 84) [P] | between |
| Vaned diffuser, same loss system: he defines incidence with the flow inside the vanes, metal blockage included (A00 p. 177) [P] | between |
| Return channel: the inlet width carries the metal blockage (A00 (6-29), p. 123) [P] | between |
| The metal term is $B^2$ with $B=Zt/(2\pi r\cos\beta)$. An abrupt area change loses exactly $\tfrac12W_1^2B^2$ if $W_1$ is the velocity **in the passage**. With $W_1$ ahead it would be $B^2/(1-B)^2$ [D] | between |
| Station 1 is the "leading edge condition" (A95 p. 361); the mean velocity follows from "conservation of mass" (p. 362), no area named [P] | open |

**Conclusion.** Between the blades. It is an inference: no sentence states it for the impeller inlet. It is also the package's own definition (S 3.56 to 3.58), so sizing, incidence, contraction ratio and losses use one $A_1$.

**In 14 I wrote that the metal term only makes sense with the velocity ahead.** The derivation above shows the opposite.

**The metal term is not in A95.** He added it in 2000 and calls it "normally negligible". For our blade it is not: the metal fills 14 to 18 % of the annulus and the term is 0.65 to 1.1 points.

| Impeller loss, points, choking left out [N] | Between | Ahead |
|---|---|---|
| Reference design, 54.2°/0° | **7.61** | 7.54 |
| 62°/+8° | **7.75** | 8.50 |
| 64°/+14° | **8.57** | 9.63 |
| Case A of 14 | **8.52** | 8.32 |

**Curvature.** A95 (15) and A00 (5-26) agree; the signs differ because A00 defines $\kappa_m=-\partial\alpha_C/\partial m$ (3-19). For full inducers he accepts uniform inflow in the sizing (A00 p. 118). On our contours the correction changes the loss by 0.12 points at the reference design and by less than 0.04 at the two check points. Its value rests on a shroud line that turns inwards at the inlet, so I would leave it out at first and report it.

## 4. Shock

| | A95 p. 362 | A00 p. 82 |
|---|---|---|
| When | any of the three relative velocities above sonic | same |
| Model | normal shock, down to a subsonic velocity | same |
| Balances named | mass, momentum | mass, momentum, energy |
| Loss | head loss $\Delta q_{sh}$ | total pressure loss |
| Weights hub, mean, shroud | 1:10:1, together with incidence | same |
| Equation number | none | none |

- **Order:** shock first, then incidence. Does the incidence loss then use the velocities behind the shock? Neither text says.
- **It hardly matters.** A normal shock shortens $W_1$ and $C_{m1}$ by the same factor, so the bracket in (5-27) stays the same [D]. In the head form of A95 the difference is at most 0.04 points in the designs checked [N].
- **The shock itself** costs 0.03 to 0.07 points in the set [N].
- **Nothing in either text** covers unique incidence, a detached shock at a blunt choked leading edge, or shock and boundary-layer interaction, except the supercritical estimate (5-42).

**What Krain et al. measured** ([1995](https://doi.org/10.1115/95-gt-079), inlet tip Mach number 1.3): the shock stands ahead of the leading edge and reaches from mid-span to the shroud. In their computation the exit wake did not come from the shock. Neither the computation nor the data could settle whether the shock separates the flow. This supports a normal shock ahead of the blade, and leaves the separation penalty unproven.

## 5. Incidence

- **Same relation:** $\Delta q_{inc}U_2^2=0.4\,(W_1-C_{m1}/\sin\beta_1)^2$, A95 (16), is the first term of A00 (5-27). It is the form that K uses; this explains why K has no metal term.
- **Your 272.59, 45.13 and 45.20 J/kg are A95 (16)** with the velocity between the blades. That is the station the evidence supports.
- **With the metal term of A00** they become 2058.7, 1634.4 and 1634.5 J/kg [N]. The order A above B and C stays. B and C remain experiments, and zero requested incidence remains the reference.
- **Neither text gives an optimum incidence** for impellers. In the sizing he starts from $i_1=0$ and adds a lower limit on the blade angle as a guard against choke (A00 (6-15), p. 117).
- **Raising incidence against choke is his own advice:** to widen the range from design to choke flow, increase the impeller design incidence or use splitter blades (A00 exercise 6.5d, p. 128, answer p. 297).

## 6. Equation by equation

$\Delta q$ in A95 is a head over $U_2^2$. $\bar\omega$ in A00 is a pressure loss over $p'_{01}-p_1$. They match if $\bar\omega=2\Delta q\,(U_2/W_1)^2$ [D]. "Same" was also checked in numbers on seven impellers: differences below $10^{-11}$ J/kg.

| Item | A95 | A00 | Result |
|---|---|---|---|
| Blade work, slip | (1) to (5), p. 360 | (4-1) to (4-10), p. 51-56 | same. A95 prints $\sigma_*$ without the sine |
| **Tip blockage** | (7), (8), p. 361 | (4-12), (4-13), p. 58 | **first term differs**: A95 friction and hub-to-shroud loss over $W_2^2$; A00 friction only, with a pressure and length ratio. 0.133-0.155 against 0.135-0.161. $\beta_{th}$ is the angle of the blade *suction surface* at the throat |
| Loading, $D_{eq}$, recirculation | (11) to (13), p. 362 | (4-41) to (4-43), p. 66-67 | same |
| Curvature | (15), p. 362 | (5-26), p. 82 | same |
| **Incidence, metal** | (16), p. 362 | (5-27), p. 82 | first term same; **metal term only in A00** |
| Entrance diffusion | (17), p. 362 | (5-28), p. 82 | same form. A00 subtracts an incidence loss that contains the metal |
| Stall | (18), (19), p. 362 | (5-29), (5-30), p. 82-83 | same, 1.75. A95 prints $>$, A00 $\ge$ |
| Contraction | (20), p. 362 | (5-31), p. 83 | same |
| **Choking** | (21), p. 363 | (5-32), p. 83 | constants same; **A95 has the ratio upside down** (below) |
| Friction | (22), p. 363 | (5-33), p. 83 | same |
| Blade and hub-to-shroud loading | (23), p. 363 | (5-34), (5-35), p. 83 | same |
| Distortion | (24), p. 363 | (5-36), p. 84 | same |
| Clearance | (25), (39) to (41), p. 363, 366 | (5-40), (4-17) to (4-19), p. 59-60, 84 | same, both with the **meridional** length $L$. A95 leaves the index of the density open |
| **Wake mixing** | (26), p. 363 | (5-37) to (5-39), p. 84 | **differs**, section 7 |
| Supercritical | (27), (28), p. 363 | (5-41), (5-42), p. 84-85 | same |
| **Correction factor** | (31) to (33), p. 363 | (5-24), (5-25), p. 80 | **differs**: head loss against total pressure loss |
| Range | $\phi$ 0.009-0.15, PR to about 3.5; turbochargers to 4.2 | $\phi$ 0.009-0.16, PR as before, p. 70 | JetCat: $\phi$ 0.126, PR 3.60, $U_2/a_{01}$ 1.44. His highest tabulated value is 1.38 |

**The choking loss in A95: a suspected inversion.** Printed: $x=10\,(1.1-A^*_{th}/(C_rA_{th})$, with a bracket missing. A00 (5-32) has the ratio the other way round. [Kovář et al. 2021](https://doi.org/10.3390/en14248545), eq. (20), print it as A95 does. With $a=A^*/(C_rA_{th})$, need over capacity [N]:

| $a$ | Throat | $x$, A00: $11-10\,C_rA_{th}/A^*=11-10/a$ | $x$ as printed in A95 and Kovář: $11-10a$ |
|---|---|---|---|
| 0.5 | twice as large as needed | -9: no loss | +6: a large loss |
| 0.909 | the limit of 1.1 | 0 | +1.9 |
| 1.0 | just passes | +1 | +1 |
| 1.1 | chokes | +1.9 | 0: no loss |
| 2.0 | half as large as needed | +6: a large loss | -9: no loss |

The printed 1995 form rewards a throat that is too small. That is why I suspect an inversion, and why **A00 (5-32) is the version used here**. An erratum or the definition of the symbols in the original would settle it; I have neither.

**Constants confirmed on the printed page of A95:** 0.4 (0.8), 1.75, 0.5 (1), 0.05 and 7, 2 (4), 48 (24), 12 (6), $D_{eq}=2$, 0.816, 0.2 (0.4). In brackets the value in the notation of A00.
**Read on the page of A00 since:** (4-12), (5-25), the metal term of (5-27), (5-32), (5-37) to (5-39), (5-41), (5-42), all as used here. (5-32) has the ratio as in the second column of the table above. One more difference turned up: the factor on the disk torque is 0.8 in A95 (38) and 0.75 in A00 (4-31).

## 7. Mixing: which of his two versions?

You chose his complete set including its mixing. There are two:

| | A95 (26) | A00 (5-37) to (5-39) |
|---|---|---|
| Loss | $\tfrac12(W_{SEP}-W_{OUT})^2$, whole relative velocity | $\tfrac12(C_{m,wake}-C_{m,mix})^2$, meridional part only |
| Reason given | none | no blade force acts outside, so angular momentum fixes the tangential velocity (p. 84) |
| Size [N] | 0.07 to 0.08 points | 0.11 to 0.13 points |

D5, the balance in the present solver, gives 0.14 to 0.16 points for the same designs.

**Recommendation: A00.** It is his later version, it gives a reason, and the same step changed the loss definition for the whole set. A95 serves as a cross-check. With (5-39) active, **D5 must not add its own loss**: the step from the passage exit to the diffuser inlet is then isentropic (A00 p. 80-81).

**The two sets give similar totals** [N], choking left out. This is two differences cancelling: A95 has no metal term, and its correction factor is about 19 % larger ([17](17_Inlet_Blade_Count_and_Stations.md), section 6).

| Points | A95 set, his 1995 factor | A00 set | Package today, $\eta_I$ and size rows |
|---|---|---|---|
| Reference design | 8.07 | **7.61** | 6.79 |
| 62°/+8° | 8.12 | **7.75** | 6.79 |
| 64°/+14° | 9.26 | **8.57** | 6.79 |

- **At the reference design the explicit set is 0.8 points above the present rows.** This is an evaluation on finished designs, not a prediction. The reference design also chokes, and that loss is not in the table.
- **Choking loss with the generated ratio:** 6.9 points at 62°/+8°, 1.2 at 64°/+8°, 0.9 at 62°/+10°, none at 64°/+14°. The seventh power makes it very sensitive: 0.03 % of capacity is worth 0.16 points at 62°/+8°.
- **Tip blockage from (4-12) is 0.14 to 0.16.** The package takes 0.08 from the correlation (6-5). The complete set therefore also changes the work of a given impeller.

## 8. Four errors of mine in the loss module

| Where | Wrong | Right | Effect |
|---|---|---|---|
| (5-25), correction factor | $f_c=p'_{02}T'_{01}/(p'_{01}T'_{02})$ | $f_c=\rho'_{02}T'_{02}/(\rho'_{01}T'_{01})=p'_{02}/p'_{01}$ for a perfect gas. It keeps the entropy rise, as he requires [D] | all explicit losses 21 to 24 % too small |
| (5-33), lower limit of the mean velocity | $(W_{th}+W_2)/2$ | $\sqrt{(W_{th}^2+W_2^2)/2}$, printed in A95 (22) | below 0.03 points |
| (4-18), (4-19) and A95 (40), (41), clearance; found on 31 December | blade length $L_B$ | **meridional** length $L$, nomenclature p. 53 and A95 p. 361 | +0.07 to +0.10 points |
| (5-3) to (5-5), friction; found on 31 December | smooth wall | rough wall with the $R_a$ of the design data | +0.12 to +0.21 points |

All sat in `investigation/impeller1d.py`. The package never used them. The comparison with A95 exposed the first two, the page images of A00 the others. Document 14 is corrected, and its explicit losses now use the velocity between the blades and the generated ratio.

## 9. Eckardt and Krain as test cases

| | [Eckardt 1976](https://doi.org/10.1115/1.3448334) | [Krain, Hoffmann & Pak 1995](https://doi.org/10.1115/95-gt-079) |
|---|---|---|
| Impeller | 20 full blades, radial at the exit | 13 full and 13 splitter blades, 38° backsweep |
| Given | inlet 90/280 mm, exit 400 mm, $b_2$ 26 mm, length 130 mm, clearance 2.7 % of $b_2$ | inlet 60/156 mm, exit 224 mm, $b_2$ 10.2 mm, tip angle 26.5° from tangential, clearance 0.5/0.3 mm |
| Data | 14 000 rpm, 5.31 kg/s, stage PR 2.1, efficiency 0.88; five laser planes | 50 000 rpm, 2.55 kg/s, rotor PR 6.1, efficiency 0.84; stage map; four laser planes |
| Inside A's range? | **yes**: $\phi$ 0.118, $U_2/a_{01}$ 0.86 [N] | **no**: PR 6.1, $U_2/a_{01}$ 1.72 [N] |
| Missing | blade thickness, blade angles in numbers, the test map | blade thickness, blade angles over the span |
| Use | **step 2B-3**, once thickness and map are found | shock position and wake only. The package has no splitters |

The missing parts are probably in:
- [Eckardt 1975](https://doi.org/10.1115/1.3445999) (not read in full): test rig details and the complete map, according to Eckardt 1976.
- Eckardt's blade thickness: Kovář et al. (2021), section 4, rebuilt it from velocity plots, says your reviewer. Such values are digitised and need an uncertainty.
- Two records your reviewer named, not read: [DLR 37926](https://elib.dlr.de/37926/) and NASA index entry N94-34447.
- Pak, Krain & Hoffmann 1992, AGARD CP-537, paper 17 (not read in full): the same main dimensions **with full blades only**. A better match for this package than the splitter version.

## 10. Decisions for you

**Answered on 29 December 2026:** 1 and 3 accepted; 2 and 5 accepted provisionally. Continued in [17](17_Inlet_Blade_Count_and_Stations.md).

| # | Question | My recommendation |
|---|---|---|
| 1 | Which edition of the set, mixing included? | **A00 as a whole.** A95 as a cross-check |
| 2 | Inlet station | **between the blades**, one $A_1$ everywhere. This replaces my earlier advice |
| 3 | Metal term | keep it, it belongs to A00; show it on its own line |
| 4 | Curvature (5-26) | leave out at first, report its size |
| 5 | Contraction ratio for losses, throat velocity and stall | the generated blade; the sizing ratio stays as information |

Recorded as decided by you: his complete set including mixing, subject to this check; zero requested incidence as the reference.

## 11. How to repeat it

```
octave-cli --eval "addpath('investigation'); feasibilityMap('map.json', {}, 73576.15382, 46:2:64, 0:2:14);"
octave-cli --eval "addpath('investigation'); feasibilityMap('map_D6.json', {'D6'}, 73576.15382, 46:2:64, 0:2:14);"
octave-cli --eval "addpath('investigation'); dumpDesigns('check.json', [], [54.2304065909 0; 62 6; 62 8; 64 8; 62 10; 64 14], 73576.15382);"
python3 investigation/primarySource.py check.json designs1.json
```

`designs1.json` comes from `dumpDesigns('designs1.json', 1)`.
