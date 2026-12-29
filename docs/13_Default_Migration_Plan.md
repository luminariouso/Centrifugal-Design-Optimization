# 13 Default migration: D1 to D4

| | |
|---|---|
| Status | **implemented on `dev/sprint1-thesis-defaults`, pull request open, not merged.** Reviewed by the thesis author on 29 December 2026, who approved D1 to D4 as defaults **subject to a successful native MATLAB run**. The merge remains the author's decision |
| Built on | `dab6c51` of `dev/sprint1-matlab-evidence`. No intervening work: `main` was still `fba37e2`, no tags, pull request 1 untouched |
| **Candidate** | commit **`35dfa2db51a40580b42be8e67eccd6033ae713e9`**. Later commits on the branch hold documents and logs only |
| Earlier candidate | `d73666889cc2891e8b1591bf5d6a8568143e917a`, 28 December. It differs in tests and evidence scripts only: a Mode 3 baseline and a stricter `matlabEvidence`. No solver file differs |
| Candidate, file by file | `verification/candidate_manifest.txt`, SHA-256 of 92 files; .mat files byte for byte |
| Old main, for comparison | `fba37e2`, 69 files, fingerprint 388288988 |
| **Still missing** | the three suites in **native MATLAB on this candidate** (section 9) |

Sources: **S** Schiff (2013), **A** Aungier (2000), **A95** Aungier (1995) 95-GT-78, **CR** Casey & Robinson (2021). **[R n]** is the file `verification/results/n_*.txt`; its first lines name the commit.

## 1. What changed

Five defaults in `meanlineConfig.m`, all together. Nothing else changes a result.

| Option in `opts.source` | `legacy`, before | `thesis`, now | Source of the new form |
|---|---|---|---|
| `shroudStations` (D1) | `rotatedX` | `arcLength` | S App. B, p. 131 |
| `midArea` (D1) | `gross` | `net` | S (3.61), p. 34 |
| `camberLength` (D2) | `fixedRatio` | `geometry` | S App. C, p. 135-140 |
| `exitW2` (D3) | `alongBlade` | `triangle` | S fig. 3.5, p. 29 |
| `tipDistortion` (D4) | `area` | `work` | A95 (17), p. 5; A (6-20), p. 121 |

**Unchanged, and tested as defaults:** zero *requested* mean incidence with the generated one reported beside it, D5 mixed out, $k=0.010$, D6 as a sensitivity case only, D7 off, acceptance by the geometric throat margin. The ranking restrictions of [12](12_Inlet_Verification.md) are untouched.

**Both formulations have a name.** `sourceOptions('legacy')` and `sourceOptions('thesis')` set all five fields. A list that sets only some of them is an error. `formulationOf(cfg)` reads the forms back from the finished configuration.

## 2. JetCat before and after

Calculated values [R 63], repeated on the present candidate [R 81]: old = `dab6c51`, new = the candidate, both with their ordinary defaults, in GNU Octave 8.4.0. **This is numerical verification. No value here has been compared with a measurement.**

| | Mode 1, before | Mode 1, after | Mode 3, before | Mode 3, after | Equation |
|---|---|---|---|---|---|
| Blades | 17 | **14** | 16 | **13** | A (6-22), p. 121; S p. 106 |
| Stage PR | 4.3399 | 4.3254 | 3.6000 | 3.6000 | diffuser march, S ch. 6 |
| Speed, rpm | 80 000 (given) | 80 000 (given) | 73 496 | 73 576 | trimmed to the PR in mode 3 |
| Exit width, mm | 6.286 | **5.588** | 7.215 | **6.405** | S (3.60), p. 34 |
| Mean incidence, requested | 0° | 0° | 0° | 0° | S (2.20), p. 15 |
| Mean incidence, **generated** | -2.30° | -1.89° | -1.83° | -1.18° | same definition, built surface |
| Geometric throat margin | -33.6 % | **-14.5 %** | -23.1 % | **-8.9 %** | CR (11.30)-(11.34), p. 356 |
| Contracted capacity $C_rA_{th}/A^*$, sizing angles | 0.532 | 0.839 | 0.710 | 0.904 | A (5-31), p. 83 |
| the same, generated blade | 0.580 | 0.849 | 0.729 | 0.908 | same |
| Stage $\eta_p$ / $\eta_s$, raw | 0.8338 / 0.7972 | 0.8319 / 0.7949 | 0.8437 / 0.8138 | 0.8421 / 0.8119 | A (6-9), p. 114, and the losses after it |
| Design status | converged, **chokes** | converged, **still chokes** | converged, **chokes** | converged, **still chokes** | rule of this project |

**JetCat still chokes.** The change moves the package to the published equations. It does not make this design work.

**Why the values move** (single changes from the legacy forms [R 13], repeated without a difference [R 71]):

| Value | Reason |
|---|---|
| Fewer blades | The real blade is longer than $r_2$ (75.0 against 63.5 mm, D2), and the real $W_2$ is higher (D3). Both lower the loading |
| Less backsweep | Fewer blades slip more, and the work must stay the same. $\lambda$ now acts in the work equation (D4) |
| Narrower exit | $\lambda$ no longer enlarges the exit area (D4) |
| More throat area | Net area and equal stations at mid passage (D1), fewer blades (D2, D3) |
| Slightly lower stage efficiency and PR | Narrower diffuser, more wall friction: $C_p$ 0.531 to 0.522 in mode 1 [R 62]. The impeller efficiency itself rises by 0.06 points |

Of the 48 stored values of the two presets, **38 change** and 10 are identical: $\phi$, $I_B$, the mismatch and the two thicknesses of each preset [R 62]. The NASA preset goes from 18 to 14 blades and from -37.1 to -16.0 %. It stays a regression case only.

## 3. Evidence

**What "0 fields differ" means.** Exact numerical agreement: every pair is equal under `==`, without a tolerance; NaN counts as equal to NaN. Binary representations are not compared, so -0 and 0 count as equal.

| Check | Result |
|---|---|
| Same named configuration, old against new revision, 8 cases, modes 1 and 3 | **0 of 273 fields differ in each case**, 0 options differ [R 63, 81] |
| **New defaults = former explicit D1 to D4**, modes 1 and 3 | **0 of 273 fields differ** [R 63, 81] |
| **`legacy` = former defaults**, modes 1 and 3 | **0 of 273 fields differ** [R 63, 81] |
| Deliberate default differences, listed apart | exactly the five options above [R 63] |
| Planted faults: exit width changed by the smallest step a double allows, one option, one changed and one missing package file | all found [R 74] |
| Schiff's example, tip width | legacy **14.2187 mm**, D1 to D4 **12.1859 mm**, printed 12.2069 mm (S fig. 8.9, p. 106) [R 68] |
| Nine stored studies repeated with named forms | the same numbers; eight lines differ in wording only [R 71] |
| Named options alone, before the defaults changed (`22510f3`) | all suites as at `dab6c51` [R 75] |
| Independent Python solution, 9 designs with D1 to D4 | largest difference 0.162 % [R 23], repeated without a difference [R 71] |

**Test suites**, full options with the damaged-copy checks, GNU Octave 8.4.0, clean checkout.

| Suite | `dab6c51` [R 56-58] | Candidate [R 77-80] | Expected in MATLAB |
|---|---|---|---|
| `runTests` | 154 pass, 2 fail, 1 skip | **162** pass, **2 fail**, 1 skip | 163 pass, 2 fail, 0 skip |
| `testSourceForms` | 39 pass, 1 `MISS` | **49** pass, 1 `MISS` | the same |
| `testInletChecks` | 87 pass, 3 `MISS` | **99** pass, 3 `MISS` | the same |

- **Failures.** The two known ones, by name: `DESIGN: flow passes geometric throat (margin > 0)` for JetCat and for NASA. They are true and stay visible.
- **Skipped in Octave.** ER-18, because Octave has no string class. It must run and pass in MATLAB.
- **`MISS` is a design finding, not a failed test.** The generated blade misses the D7 bound: D7 without D6, the control with D7 off, D7 in mode 1, D7 in mode 3.

**Why the counts change.** No test was removed and no tolerance was changed.

| Suite | New tests |
|---|---|
| `runTests` +8 | Mode 3 against its own baseline, both formulations (2); effective formulation of the defaults (2 presets and mode 3); `testReference.mat` against the named legacy forms (2); the old mode 3 selector is refused with the new forms (1) |
| `testSourceForms` +10 | "every option is off by default" became two tests, new forms on and everything else kept (+1); named options (1); D1 alone leaves D2 to D4 off (1); partial lists refused (1); cases of `solverVerification` (2); defaults equal explicit D1 to D4, exact numerical agreement (1); `LBratio` note (1); Schiff's four columns and two widths (2) |
| `testInletChecks` +12 | Mode 3 baseline: stored values, a planted change in each kind of value, missing file (4); evidence reader: good log, stopped suite, wrong counts, a second or another failure (3); SHA-256 against published values (2); missing, added, changed baseline found (1); restored folder (1); `writeReference` never replaces (1) |

One test changed its input: "conflicting experiment settings are rejected" relied on the old default and now names `legacy`. Since the defaults include D2, the numerical tests of `runTests` now run on the new forms. The old forms are held by the four frozen comparisons.

## 4. Callers that relied on an omitted setting

| File | Before | Now |
|---|---|---|
| `schiffExample.m` | two legacy columns inherited the defaults | all four columns name their forms; pressure relation and size correction stay paired |
| `solverVerification.m` | "one change at a time" started from the defaults | starts from `legacy`; every solve checks the finished configuration |
| `dumpMatlabReference.m`, `sprint1Effects.m`, `variableAudit.m`, `verifyThroatNumerics.m` | defaults | `legacy`, the forms their stored results and the Python check use. The last two accept `'thesis'` |
| `compareRevisions.m` | "defaults" compared with "defaults" | named cases; defaults against the case with equal options; deliberate differences apart |
| `calibrationStudy.m`, `vanedValidation.m` | defaults | follow the defaults; `'Source'` names another form |
| `inletStudy.m`, `dumpSourceCases.m` | D1 to D4 named | no change needed |

The low-level functions `impellerOuterLoop`, `impellerGeometry` and `clampedSpline3` keep the legacy forms as their own fallback values. The package always passes the forms, so they act only if someone calls these functions directly.

## 5. Stored baselines

| File | Role | SHA-256, first 12 digits |
|---|---|---|
| `testReference.mat` | defaults before this change; compared with explicit `legacy` | `3c9ca77026be` |
| `testReference_2026-11-24.mat` | frozen | `218fb2fac8ce` |
| `testReference_2026-12-05.mat` | frozen | `651abdcfab8e` |
| `testReference_legacy.mat` | frozen | `7c0955f2ffee` |
| `testReference_sourceForms.mat` | D1 to D4 by name, D6, Schiff | `283b34e43b7e` |
| **`testReference_thesis.mat`** | **the new defaults**, modes 1 and 2, own commit `e391e19` | `8176bd386945` |
| **`testReference_mode3.mat`** | **JetCat, mode 3, both formulations**, own commit `ce6dedd` | `e70b8bf60ecd` |

The five older files are byte for byte the ones of `dab6c51`. `baselineCheck.m` holds the seven names and full hashes. It runs before and after `testInletChecks` and `matlabEvidence` and finds missing, added and changed files. A comparison run writes nothing. `writeReference.m` is the only code that stores a baseline, and it refuses an existing file. All files hold calculated values: agreement with them is regression, not validation.

**Mode 3 has its own file**, because mode 3 trims the speed to the pressure ratio and none of the other files covers that path. 14 values per formulation: speed, blade count, exit width, stage PR, $\eta_p$, $\eta_s$, blade loading, generated incidence at hub, mean and shroud, throat area, geometric margin and the two contracted capacities. Tolerance $10^{-6}$, and $2\cdot10^{-5}$ for the eight values that follow the inlet angle. The reason is the search for that angle, which stops within $10^{-4}$ degrees; a shift of that size moves the generated mean incidence by $1.0\cdot10^{-5}$ and everything else by less [R 76]. The two tolerances are new and belong to this file only.

## 6. Remaining uncertainties

| Point | State |
|---|---|
| Native MATLAB | not yet run on the candidate |
| **The one hardware comparison gets slightly worse** | vane angle of four micro engines (Czarnecki & Olsen 2018): mean difference 2.5° with the legacy forms, **2.9°** now. GT60 and KJ66 are closer, TK50 and MW54 further away. The impellers are the package's own designs, so this tests D1 to D4 only indirectly [R 70] |
| JetCat pressure ratio | mode 1 gives 4.33 against the manufacturer's 3.6, 20.1 % too high (before: 20.6 %). Not explained by D1 to D4 |
| Mixing loss (D5), $k$ of the friction law | open, as in [12](12_Inlet_Verification.md), section 6 |
| Shroud contour | its radius first falls below the inlet radius, by 2.2 mm (JetCat) in the new form and 2.9 mm in the old one [R 73]. `impellerGeometry` warns about it. Not new; the warning now repeats, because the geometry is inside the blade-count loop |
| Interpretation of the sources | the independent Python code shares my reading |
| Run time | longer, because the geometry is inside the loop (D2). In Octave mode 1 goes from about 1 to 3 s and mode 3 from about 5 to 90 s [R 73] |

## 7. Results made with the legacy forms

The numbers in documents [01](01_Mathematical_Foundation.md) and [03](03_Sprint1_Verification.md) to [07](07_Optimization_Readiness.md), and the tables in the README, were made before this change. Each document says so at the top. They stay reproducible with `sourceOptions('legacy')`. In the thesis, quote the formulation with every table.

## 8. Back out

One command takes back code, test selection, fixtures and documents together. A partial return, for example only the five lines, leaves the tests pointing to the wrong baseline.

| Situation | Command | Result |
|---|---|---|
| Not merged | do not merge, or close the pull request | `main` is untouched |
| Merged with a merge commit | `git revert -m 1 <merge commit>` | every file as in `fba37e2`: old defaults, old tests, five baselines, old documents |
| Merged by squash | `git revert <squash commit>` | the same |

| Must go back together | Files |
|---|---|
| Code | the five defaults and their comments in `meanlineConfig.m` |
| Test selection | the baseline name in `runTests.m`; the default test in `testSourceForms.m`; the seven names in `testInletChecks.m` and `baselineCheck.m`; `mode3Reference.m`, `suiteEvidence.m`; `candidate_manifest.txt` |
| Fixtures | `testReference_thesis.mat` and `testReference_mode3.mat` leave; the five others never moved |
| Documents | README, this file, `docs/02`, `06`, `08`, `09`, `11`, `12` |

Rehearsed in a copy: merge into `fba37e2`, then the first command. No file differs from `fba37e2` afterwards [R 72, 82]. To merge again later, revert the revert first.

For a single calculation no return is needed: add `sourceOptions('legacy')`.

## 9. What must happen before a merge

In MATLAB, in a folder with exactly the candidate or the head of the branch (clone, or ZIP download of that commit):

```matlab
cd('<folder>'); addpath('verification'); matlabEvidence
```

It writes a fresh folder `verification/results/matlab_<date>_<time>` with three logs, the file list and `summary.txt`. The end of the summary shows each condition as met or not met:

| Condition | Checked by |
|---|---|
| native MATLAB | program name |
| the package files are those of the candidate | SHA-256 of every file against `candidate_manifest.txt`, also without Git |
| all three suites ran to their end | each log ends with `COMPLETED <suite>`, exactly once |
| **test counts are the expected ones** | 163, 49 and 99 passes, 2, 0 and 0 failures, no skip, 1 and 3 `MISS` |
| **no test was skipped that should run** | skipped tests by name; in MATLAB none is allowed |
| ER-18 executed and passed | by name |
| seven baselines present and unchanged, no other | before and after |
| the failures are exactly the two known ones | by name, **each exactly once** |

Send the whole folder. If a comparison fails only at the 1e-12 or 1e-6 level, look at the difference first. Do not widen a tolerance.

**The MATLAB run of 28 December 2026** [R 61] is user-reported console output. **The commit it ran on is unknown.** It is evidence for the older code only in that sense, and it says nothing about this candidate. Test counts do not identify a revision. If its folder is compared later, the result will be recorded separately.

## 10. Corrections to earlier statements

| Statement | Correction |
|---|---|
| [12](12_Inlet_Verification.md), section 11: the 87 passes point to a revision from `ffab1c5` on | withdrawn. Counts are not evidence of a revision |
| Dry run in the first version of this document: "`testInletChecks`: no failure" | wrong. The log shows one failure [R 59], a test that relied on the old default. Repaired here, see section 3 |
