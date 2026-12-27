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

Run, from this folder (Python 3 with numpy and scipy):

    octave-cli --eval "dumpMatlabReference('matlab_reference.json')"
    python3 independent_chain.py matlab_reference.json
    python3 throat_corrections.py matlab_reference.json
    python3 new_sources_check.py matlab_reference.json
    python3 jd_fig14_check.py
    octave-cli --eval "verifyVanelessDiffuser('results/11_vaneless_diffuser.txt')"

`throat_corrections.py` is analysis only. Its corrected designs exist in Python, not in the MATLAB package.
Independent means other numerical methods and a fresh transcription from the books. It does not mean another reader: the interpretation of the sources is shared.
