# 06 Verification and validation

**Short version.** The code is verified. The model is not validated: neither case has measured data to compare with.

## 1. What each word means here

| Term | Question | Evidence in this project | Status |
|---|---|---|---|
| Code verification | Does the code do what its equations say? | exact cascade, worked values from CR and GTT, Borda-Carnot limit, conservation checks | done, except the vaned exit system in depth |
| Mathematical verification | Are the equations transcribed and derived correctly? | [01](01_Mathematical_Foundation.md), [02](02_Equation_Traceability.md) | done for the vaneless path; found F1 to F4 and F6 |
| Numerical convergence | Does the answer depend on the grid? | [05](05_Numerical_Methods.md) | below 0.3 points of margin |
| Regression | Did anything move since last time? | four fixtures | unchanged |
| Physical validation | Do the trends agree with physics? | partly. Incidence and choking have no effect on efficiency, which is unphysical | incomplete |
| Experimental validation | Does it agree with measurements? | **none** | not done |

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
| `testReference.mat` | Sprint 1 defaults |

Correcting F1 to F6 will move the results. The present file should then be kept under a dated name, as was done in Sprint 1, and a new one added. Never overwrite it to make a test pass.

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
| PR 4.340, $\eta_p$ 0.834, $Z$ 17, margin -33.6 % |  | calculated | this package |

**What can be compared:** only PR at the rated speed. Mode 1 gives 4.34 against 3.6, **20.6 % too high**. That is a real discrepancy, and mode 3 hides it by lowering the speed to 73 496 rpm. Candidate reasons: the wheel absorbs less work than A's correlation says, the diffuser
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

## 5. Data that would allow experimental validation

| Source | What it offers | Status |
|---|---|---|
| Eisenlohr et al. (1998), 98-GT-024 | high-pressure-ratio impeller, choke behaviour | reference known from CR; not read |
| Rodgers (1998), 98-GT-032 | small centrifugal compressors | needs library access |
| Czarnecki & Olsen (2018) | measured wheels and rated points of four micro engines; one compressor map efficiency (GT60, 0.76) | already used in `calibrationStudy.m`, `vanedValidation.m` |
| Karlsson (2018), Lund | micro impeller with CFD choke flow of 0.473 kg/s | in the project files. Blade thickness is not published, and CFD is not experiment |

Minimum needed for one real validation: hub and shroud coordinates, blade angles and thickness, blade count, clearance, and a measured speed line up to choke.

## 6. Limits of this audit

- The vaned diffuser, bend and deswirl modules were checked for equation numbers and by the existing tests. They were not re-derived.
- The CR-134782 curves were read by eye.
- My independent code shares my reading of the sources. A second reader should check F1 to F6 against the printed pages.
