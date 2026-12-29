# 06 Verification and validation

**Short version.** The code is verified. The model is not validated: neither case has measured data to compare with. One module, the vaneless diffuser, now has a first comparison with a measurement (section 5). It shows too much loss, and the source figure has a flaw.

## 1. What each word means here

| Term | Question | Evidence in this project | Status |
|---|---|---|---|
| Code verification | Does the code do what its equations say? | exact cascade, worked values from CR and GTT, Borda-Carnot limit, conservation checks | done, except the vaned exit system in depth |
| Mathematical verification | Are the equations transcribed and derived correctly? | [01](01_Mathematical_Foundation.md), [02](02_Equation_Traceability.md) | done for the vaneless path; found F1 to F4 and F6 |
| Numerical convergence | Does the answer depend on the grid? | [05](05_Numerical_Methods.md) | below 0.3 points of margin |
| Regression | Did anything move since last time? | four fixtures | unchanged |
| Physical validation | Do the trends agree with physics? | partly. Incidence and choking have no effect on efficiency, which is unphysical | incomplete |
| Experimental validation | Does it agree with measurements? | vaneless diffuser only, one low-speed test stage (section 5) | stage: not done |

Agreement with an older version of the code is regression. It is never evidence that a number is right.

## 2. Test suite

| | Reviewed commit `91bec64` | This branch |
|---|---|---|
| Passed | 140 | 154 |
| Failed | 2 | 2 |
| Skipped (MATLAB only) | 1 | 1 |

The two failures are the same: "flow passes geometric throat", once per preset. They are genuine and stay visible. The 14 new tests cover the status classes and the two sweep tools. All four stored baselines are byte-identical to the reviewed commit.

| Fixture | Role |
|---|---|
| `testReference_legacy.mat` | before 24 November, frozen |
| `testReference_2026-11-24.mat` | frozen |
| `testReference_2026-12-05.mat` | 5 December package, frozen |
| `testReference.mat` | defaults from Sprint 1 to [13](13_Default_Migration_Plan.md), frozen; compared with the explicit legacy forms |
| `testReference_sourceForms.mat` | D1 to D4 by name, D6, Schiff's example |
| `testReference_thesis.mat` | the defaults since [13](13_Default_Migration_Plan.md), modes 1 and 2 |
| `testReference_mode3.mat` | JetCat in mode 3, both formulations |

Correcting F1 to F6 moved the results. The old file was kept unchanged and a new one added. No command replaces a stored baseline (`writeReference.m`), and `verification/baselineCheck.m` finds missing, added and changed files.

## 3. JetCat P500: where each number comes from

| Quantity | Value | Category | Source |
|---|---|---|---|
| Mass flow | 0.90 kg/s | manufacturer specification | JetCat P500-PRO data sheet V1.1, 02/2023 |
| Maximum speed | 80 000 rpm | manufacturer specification | same |
| Pressure ratio | 3.6 | manufacturer specification | JetCat product page, P500-PRO-GL |
| Thrust | 500 N (data sheet), 492 N (S-GH product page) | manufacturer specification | not used |
| Tip radius 63.5 mm |  | prescribed input | your thesis Table 4.1, as recorded in `calibrationStudy.m`. The data sheet does not give it, so its origin should be documented |
| Hub radius 12 mm, blade thickness, clearance, roughness |  | assumed | no published value for this engine |
| $T_{01}=287$ K, $p_{01}=94\,598$ Pa |  | prescribed input | about 600 m altitude; the data sheet states no reference condition |
| Vaneless diffuser, $r_5/r_2=1.8$ |  | assumed | micro engines of this type use vaned diffusers (Czarnecki & Olsen 2018) |
| $\eta_s=0.831$ |  | derived, not measured | your thesis ch. 4.1, cycle analysis |
| PR 4.325, $\eta_p$ 0.832, $Z$ 14, margin -14.5 % |  | calculated | this package, defaults D1 to D4. Legacy forms: 4.340, 0.834, 17, -33.6 % |

**What can be compared:** only PR at the rated speed. Mode 1 gives 4.33 against 3.6, **20.1 % too high** (legacy forms: 4.34, 20.6 %). That is a real discrepancy, and mode 3 hides it by lowering the speed to 73 576 rpm. Candidate reasons: the wheel absorbs less work than A's correlation says, the diffuser
or size losses are too small, the rated speed is not the compressor's design point, or the assumed inlet state is wrong. One number cannot separate them.

## 4. "NASA 8:1" preset: not validation

The report behind it, NASA CR-134782 (Osborne, Runstadler & Stacy 1974), is a **design** report. It contains predicted performance and mechanical checks, no aerodynamic measurements. The preset is not that machine either:

| | CR-134782 | Preset |
|---|---|---|
| Speed | 75 000 rpm | 90 000 rpm (the report's 120 % overspeed) |
| Tip radius | 79.76 mm | 63.5 mm |
| Tip speed | 626 m/s | 598 m/s |
| Inducer tip radius, hub ratio | 43.72 mm, 0.5 | 46.7 mm, 0.26 (calculated from a 12 mm hub) |
| Blades | 19 full, no splitters | 18 (calculated) |
| Backsweep | -30° | -33.8° (calculated) |
| Mean incidence | about +3 to +4° | 0° |
| Diffuser | 17 channels | vaneless |
| Inlet | 288.2 K, 101.4 kPa | 287 K, 94.6 kPa |
| Pressure ratio | 8 (design target) | 5.74 delivered |

It is useful as a numerical stress case. Please call it "high-speed test case", not "NASA validation".

**What the report is good for** is its published inducer geometry, used in [04 §2.5](04_Throat_Choking_Investigation.md). That check is design against design.

## 5. Vaneless diffuser against Johnston & Dean (1966)

Their test stage (p. 57-59): $r_i=225.6$ mm, $r_i/b=16$, parallel walls to $R=1.8$, air, about 76 m/s, $Re=7.5\times10^4$. `verifyVanelessDiffuser.m` runs the package's own `vanelessDiffuser.m` on it. Output: `verification/results/11`.

**Code.** For $M\to0$ the march agrees with their equations (13), (14): 0.31067 against 0.31076. My integration of those equations also reproduces their charts (Fig 3).

**Experiment.** Loss coefficient from the four total-pressure traverses, which the authors call their most reliable data:

| Flow factor | Swirl | Measured, as printed | Code, $k=0.010$ | Code against printed | Code against the axis shifted by 0.1 |
|---|---|---|---|---|---|
| 0.158 | 6.35 | 0.412 | 0.544 | +32 % | +74 % |
| 0.252 | 3.45 | 0.317 | 0.410 | +29 % | +89 % |
| 0.388 | 2.10 | 0.232 | 0.318 | +37 % | +141 % |
| 0.463 | 1.72 | 0.249 | 0.288 | +16 % | +93 % |

**The flaw in the source.** The theory curves in Fig 14 do not follow from the paper's own equations. Both lie 0.10 to 0.11 too high wherever I could trace them (flow factor 0.285 to 0.435). One axis division is 0.1, and the axis starts at 0.1. Three observations suggest that the axis numbers are one division off (`jd_fig14_check.py`, `results/10`):

1. A constant shift of 0.106 fits both curves with an rms error of 0.004. A friction factor twice as large fits five times worse.
2. The authors write that $C_f$ slightly below 0.005 fits best. Only the shifted reading comes close to that (0.0046 to 0.0060 from the four traverses). As printed, the points need 0.0080 to 0.0109.
3. As printed, the diffuser would take 11.5 of the 13 points of loss at peak efficiency, leaving 1.5 for the impeller. With the shift the split is 6.5 and 6.5.

One observation points the other way: the flow angles measured at $R=1.8$ (Fig 13) imply $C_f$ of about 0.015 to 0.020, more than either reading. That much friction would also mean more loss than was measured, so the angle and pressure data contradict each other in this simple model. The authors call the angle data possibly only qualitative (footnote 21).

**Conclusion.** The shift is probable, not proven. Under either reading $k=0.010$ gives too much loss *for this stage*. The matching values are $k=0.0059$ to 0.0083 as printed and 0.0035 to 0.0046 shifted. This is one low-speed stage at a third of our Reynolds number, so it does not fix $k$ for a micro compressor. Decision D10. I have not changed $k$.

## 6. Data that would allow experimental validation

| Source | What it offers | Status |
|---|---|---|
| Eisenlohr et al. (1998), 98-GT-024 | high-pressure-ratio impeller, choke behaviour | reference known from CR; not read |
| Rodgers (1998), 98-GT-032 | small centrifugal compressors | needs library access |
| Czarnecki & Olsen (2018) | measured wheels and rated points of four micro engines; one compressor map efficiency (GT60, 0.76) | already used in `calibrationStudy.m`, `vanedValidation.m` |
| Karlsson (2018), Lund | micro impeller with CFD choke flow of 0.473 kg/s | in the project files. Blade thickness is not published, and CFD is not experiment |

Minimum needed for one real validation: hub and shroud coordinates, blade angles and thickness, blade count, clearance, and a measured speed line up to choke.

## 7. Limits of this audit

*Schiff's printed example (his figs 8.8, 8.9) is now repeated with the package: [11 §11](11_Solver_Verification.md).*

- The vaned diffuser, bend and deswirl modules were checked for equation numbers and by the existing tests. They were not re-derived.
- The CR-134782 curves and Johnston & Dean's figures were read by eye or traced from the scan.
- My independent code shares my reading of the sources. A second reader should check F1 to F6 against the printed pages.
