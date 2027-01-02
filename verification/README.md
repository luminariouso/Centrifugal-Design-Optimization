# Verification scripts

Written for the December 2026 audit ([docs](../docs)). They check the package from outside. None of them changes it.

| File | What it does | Output |
|---|---|---|
| `dumpMatlabReference.m` | writes the MATLAB results used below | `matlab_reference.json` |
| `independent_chain.py` | solves the same equations by other methods and compares 31 quantities per case | `results/01` |
| `throat_investigation.py` | other throat definitions, grid study, attribution along the blade | `results/02` |
| `throat_corrections.py` | throat margin when each departure from the sources is removed; incidence, thickness, splitters | `results/03` |
| `nasa_cr134782_check.py` | throat method applied to a published inducer | `results/04` |
| `tip_transition_check.py` | tip distortion and mixing options | `results/05` |
| `verifyThroatNumerics.m` | exact cascade test and MATLAB grid study | `results/06` |
| `sprint1Effects.m` | effect of each Sprint 1 correction | `results/07` |
| `new_sources_check.py` | Aungier (1995) eq (12) in both readings, throat margins with it, mixing loss and friction range of Johnston & Dean | `results/09` |
| `jd_fig14_check.py` | their Fig 3 and Fig 14 against their own equations | `results/10` |
| `verifyVanelessDiffuser.m` | the package's diffuser march: low-Mach limit and measured loss | `results/11` |
| `variableAudit.m` | which variables the efficiency reacts to (several minutes) | `results/08` |
| `schiffExample.m` | Schiff's figs 8.8, 8.9 from his published inputs | `results/12` |
| `solverVerification.m` | effects, blade count, incidence, transition, thickness, incidence limit, friction, contributions, mode 3, grid study | `results/13` to `22` |
| `dumpSourceCases.m`, `independent_sources.py` | nine designs with the published forms, solved again by other methods | `results/23` |
| `audit_reconciliation.py` | from the audit's corrected margins to the present ones, step by step | `results/26` |
| `sourceOptions.m` | names for the switches in `cfg.opts.source`: `'legacy'`, `'thesis'` (D1 to D4), single items on a named base, D5 to D7 | |
| `formulationOf.m` | reads the five forms back from a finished configuration | |
| `inletStudy.m` | requested against built incidence, both sides of Eq. (12), continuity split, fixed and updated target, the opt-in inlet experiment, modes 1 and 3, finer grids ([docs/12](../docs/12_Inlet_Verification.md)) | `results/27` to `34`, `39` |
| `independent_inlet.py` | the experiment's designs solved again in Python, all inlet unknowns at once | `inlet_reference.json`, `results/43` |
| `compareRevisions.m` | exact numerical agreement (`==`, no tolerance) of two revisions; binary representations are not compared: named configurations; defaults against the case with equal options; deliberate default differences apart | `results/44`, `52` (first version), `63`, `81` |
| `check_terms.py` | endwall and flow-angle term of the requested incidence, 11 stored designs, plain Python | `results/50` |
| `matlabEvidence.m` | all three suites with full defaults, environment, commit, expected completion, counts, skipped tests and known failures of each suite, `MISS` findings by name, ER-18, seven baselines, file list, conditions of [docs/13](../docs/13_Default_Migration_Plan.md); **meant for native MATLAB** | a fresh folder `results/matlab_<time>`; earlier user-reported run, commit unknown: `results/61` |
| `suiteEvidence.m` | reads one suite log: last line, counts, skipped tests, each known failure exactly once | |
| `dumpImpellerAnalysis.m`, `impeller_analysis_check.py` | inputs and results of the optional analysis as a table; the same exit states solved again in Python, and the size of the omitted curvature correction (5-26) ([docs/21](../docs/21_Fixed_Impeller_Analysis.md)) | `results/101` to `103` |
| `stageCases.m`, `dumpStageAnalysis.m`, `stage_analysis_check.py` | the designs of the optional stage analysis; its inputs, geometry and results as a table; the same chain solved again in Python ([docs/22](../docs/22_Impeller_to_Diffuser_Interface.md), [docs/23](../docs/23_Radial_to_Axial_Exit.md)) | `results/112`, `113` |
| `stageTables.m` | static and total state, velocity components, Mach number, loss coefficient and pressure recovery at every station, all wheels | `results/111`, `123` |
| `vanedDiffuserTable.m` | 18 measured vaned diffusers of Aungier (2000), Table 9-1, against his chapter 9 and his section 5.5 | `results/114` |
| `mode3Reference.m` | the 14 values of the Mode 3 baseline and their comparison | `results/76` |
| `baselineCheck.m` | the seven stored baselines by name and SHA-256: missing, added, changed | |
| `packageManifest.m`, `candidate_manifest.txt` | SHA-256 of every package file: write, or check a folder against the list | |
| `sha256File.m` | SHA-256 without Java or .NET | |
| `packageFingerprint.m` | one number for the content of the package files, for machines without git | |
| `plot_inlet.py` | figure of docs/12 | `docs/figures/12_inlet_angles.png` |

`results/110` to `123` belong to docs/22 and docs/23: `110` the two scripts of the independent assessment on a clean copy of `8907c81`, `111` to `114` and `123` see above, `115` `investigation/exit_system.py`, `116` `testStageAnalysis`, `117` deliberate errors, `118` to `121` the four existing suites, `122` `compareRevisions`.

`results/24` and `results/25` are the outputs of `runTests` and `testSourceForms` at the earlier revision; `results/40`, `41` and `42` are `runTests`, `testSourceForms` and `testInletChecks` at `2e93695`.
`results/45` to `52` are the second round of docs/12 (`identity`, `ratios`, `ranking`, `refine`, `independent_inlet.py`, `check_terms.py`, `refine3`, `compareRevisions`), `53` to `55` the suites before and `56` to `58` after it, `60` is `refine3fixed`, `59` the dry run of [docs/13](../docs/13_Default_Migration_Plan.md).
`results/62` to `75` belong to the default migration: `62` new baseline against the old one, `63` `compareRevisions`, `64` to `67` the suites, `68` Schiff, `69` forms of every study case, `70` calibration and vaned studies with both formulations, `71` stored studies repeated, `72` rehearsal of the way back, `73` contour and run time, `74` planted faults, `75` the suites with the named options only. `76` to `81` belong to the second candidate: `76` Mode 3 baseline and the reason for its tolerances, `77` to `80` the suites and their summary, `81` `compareRevisions`, `82` rehearsal of the way back.
Logs `01` to `08`, `13` to `22` and `24` were made while the legacy forms were the defaults; "default" in them means `sourceOptions('legacy')`.
`results/35` to `38` repeat `schiffExample` and the friction, transition and thickness parts of `solverVerification` there. `results/03` and part D of `results/09` hold the audit's corrected designs;
their margins are superseded (docs/11, section 10).

Run, from this folder (Python 3 with numpy and scipy):

    octave-cli --eval "dumpMatlabReference('matlab_reference.json')"
    python3 independent_chain.py matlab_reference.json
    python3 throat_corrections.py matlab_reference.json
    python3 new_sources_check.py matlab_reference.json
    python3 jd_fig14_check.py
    octave-cli --eval "verifyVanelessDiffuser('results/11_vaneless_diffuser.txt')"
    octave-cli --eval "schiffExample('results/12_schiff_example.txt')"
    octave-cli --eval "solverVerification('mode3', 'results/21_mode3.txt')"      (about 8 minutes; 'resolution' the same)
    octave-cli --eval "dumpSourceCases('source_reference.json')"
    python3 independent_sources.py source_reference.json
    python3 audit_reconciliation.py source_reference.json
    octave-cli --eval "inletStudy('mode3a', 'results/33_mode3a.txt')"            (modes 1 and 3 and the fine grids take minutes)
    octave-cli --eval "inletStudy('dump', 'inlet_reference.json')"
    python3 independent_inlet.py inlet_reference.json
    octave-cli --eval "inletStudy('refine', 'results/48_refine.txt')"            (also identity, ratios, ranking, refine3)
    python3 plot_inlet.py inlet_reference.json ../docs/figures/12_inlet_angles.png
    python3 check_terms.py
    octave-cli --eval "stageTables('results/111_stage_analysis.txt', 'results/123_stations.csv')"      (a few minutes)
    octave-cli --eval "dumpStageAnalysis('results/113_stage_analysis_values.csv')"
    python3 stage_analysis_check.py results/113_stage_analysis_values.csv
    python3 ../investigation/exit_system.py results/113_stage_analysis_values.csv
    octave-cli --eval "vanedDiffuserTable"
    octave-cli --eval "matlabEvidence"                                          (in MATLAB: matlabEvidence)

`throat_corrections.py` is analysis only. Its corrected designs exist in Python, not in the MATLAB package.
Independent means other numerical methods and a fresh transcription from the books. It does not mean another reader: the interpretation of the sources is shared.
