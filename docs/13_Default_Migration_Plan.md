# 13 Default migration plan: D1 to D4 (proposal, **not applied**)

| | |
|---|---|
| State today | package defaults unchanged. D1 to D4 are switched on by `sourceOptions('thesis')` |
| Proposal | make D1 to D4 together the default, after your go-ahead |
| Checked by | a dry run in a scratch copy, 28 December 2026 [R 59]. Nothing of it is in the repository |

Labels as in [12](12_Inlet_Verification.md). "Dry run" means: the five lines below changed in a copy, all suites run there, no baseline written.

## 1. Conditions before anything changes

| # | Condition | State |
|---|---|---|
| 1 | `verification/matlabEvidence.m` run in native MATLAB: ER-18 **executed**, only the two known failures, five baseline files unchanged. Expected: `runTests` 155 pass, 2 fail, 0 skip; `testSourceForms` 39 pass; `testInletChecks` 87 pass | **met** on 28 December 2026 in R2026b: exactly these numbers [R 61]. The commit was not recorded; fingerprint to be confirmed ([12](12_Inlet_Verification.md), section 11) |
| 2 | the summary is reviewed and you give the go-ahead | reviewed, no objection found. **Your go-ahead is open** |
| 3 | the candidate formulation is confirmed: D1, D2, D3 and D4 **together** | decided |

If a comparison fails in MATLAB only at the 1e-12 or 1e-6 level, look at the difference first. Do not widen a tolerance and do not write a new baseline to make it pass.

## 2. What would change

Five lines in `meanlineConfig.m`:

| Option in `opts.source` | Now | Then | Source |
|---|---|---|---|
| `shroudStations` (D1) | `rotatedX` | `arcLength` | S App. B, p. 131 |
| `midArea` (D1) | `gross` | `net` | S (3.61), p. 34 |
| `camberLength` (D2) | `fixedRatio` | `geometry` | S App. C, p. 135-140 |
| `exitW2` (D3) | `alongBlade` | `triangle` | S fig. 3.5, p. 29 |
| `tipDistortion` (D4) | `area` | `work` | A95 Eq. (17), p. 5 |

**Stays as it is:** D5 mixed out, D7 off, $k=0.010$, the package thickness (D6 stays a sensitivity case), zero *requested* mean incidence, the Schiff reproduction settings, the acceptance rule.

## 3. Effect on JetCat

| | Mode 1, now [R 59] | Mode 1, then [R 59] | Mode 3, now [R 21] | Mode 3, then [R 21, 33] |
|---|---|---|---|---|
| Blades | 17 | **14** | 16 | **13** |
| Exit width | 6.286 mm | **5.588 mm** | 7.215 mm | **6.405 mm** |
| Exit blade angle | -33.1° | **-29.0°** | -32.7° | **-28.5°** |
| Speed | 80 000 rpm | 80 000 rpm | 73 496 rpm | 73 576 rpm |
| Stage PR | 4.340 | 4.325 | 3.600 | 3.600 |
| Raw $\eta_p$ | 0.8338 | 0.8319 | 0.8437 | 0.8421 |
| Geometric throat margin | -33.6 % | **-14.5 %** | -23.1 % | **-8.9 %** |
| Built mean incidence | -2.30° | -1.89° | -1.83° | -1.18° |
| Verdict | chokes | **still chokes** | chokes | **still chokes** |

The NASA preset of the regression suite moves too (18 to 14 blades, margin -37.1 to -16.0 %). It is listed in the log and not analysed here.

## 4. What the dry run showed

| Run | Result |
|---|---|
| `runTests`, five lines changed, nothing else | **stops**: the historic comparisons combine the new default D2 with the old blade count, which the configuration rejects |
| the same, old forms named explicitly in the historic comparisons | **stops**: with D2, an inlet that cannot converge ended in an index error. A real defect, **now fixed** in `meanStreamline.m`, with a test |
| the same, after the fix | runs through. **Exactly one new failure, `reference comparison`**, which is the purpose of the change. All historic baselines still reproduced. The two known throat failures remain |
| `testSourceForms` | one expected failure: `every source option is off by default` |
| `testInletChecks` (without the runs on damaged copies) | no failure |

## 5. Steps, in one development branch

1. Run `matlabEvidence` and store its folder. Tag the last revision with the old defaults.
2. Change the five lines and their comments in `meanlineConfig.m`.
3. In `runTests.m`, name the old forms explicitly in the three historic comparisons:

```matlab
legacySource = {'opts.source.shroudStations', 'rotatedX', 'opts.source.midArea', 'gross', ...
                'opts.source.exitW2', 'alongBlade', 'opts.source.camberLength', 'fixedRatio', ...
                'opts.source.tipDistortion', 'area'};
legacyCompat = [legacySource, legacyCompat];
```

4. Keep `testReference.mat` as it is and add a comparison that reproduces it with `legacySource`. Then the old defaults stay verifiable.
5. Write the new defaults to a **new** file, `testReference_thesis.mat`, by an explicit command, in its own commit, with the 38 changed values listed in the message.
6. Turn the default check in `testSourceForms.m` around.
7. Update README, [08](08_Engineering_Decision_Log.md), [11](11_Solver_Verification.md) and [12](12_Inlet_Verification.md): "candidate" becomes "default". Agreement with the new file is regression, not validation.
8. Run all suites in Octave **and** MATLAB. `compareRevisions` must show 0 differing fields for the cases with explicit switches.
9. You review, then merge.

**Back out:** restore the five lines. All old results stay reproducible with `legacySource`.

## 6. Risks

| Risk | Handling |
|---|---|
| Old and new results are mixed in the thesis | the report prints the formulation of every design; quote it with each table |
| Scripts that rely on 17 blades or the old exit width | they change without a message. Search for them before step 2 |
| D2 makes each solve slower, since the geometry is in the loop | acceptable: a few seconds per design |
| The change reads as progress on choking | it is not. JetCat still chokes with the candidate defaults |
