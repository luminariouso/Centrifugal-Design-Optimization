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
| `sourceOptions.m` | names D1 to D7 for the switches in `cfg.opts.source` | |

`results/24` and `results/25` are the outputs of `runTests` and `testSourceForms`. `results/03` and part D of `results/09` hold the audit's corrected designs;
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

`throat_corrections.py` is analysis only. Its corrected designs exist in Python, not in the MATLAB package.
Independent means other numerical methods and a fresh transcription from the books. It does not mean another reader: the interpretation of the sources is shared.
