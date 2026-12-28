# 10 Computational flowchart

Equation numbers in brackets refer to the row numbers of [02](02_Equation_Traceability.md). F-numbers mark where an audit finding acts. F1 to F4 and F6 act in the legacy forms only; the defaults are the published forms ([13](13_Default_Migration_Plan.md)).

## 1. Whole program

```mermaid
flowchart TD
  U["runMeanline (prompts) or script"] --> C["meanlineConfig<br/>defaults, preset, overrides"]
  C --> M{mode}
  M -->|"1 preset, 2 given r2 and N"| V["validateConfig"]
  M -->|"3 given PR"| DP["designPoint<br/>scan phi, pick best target efficiency"]
  DP --> DF{"point within limits?"}
  DF -->|no| DW["warn, dp.feasible = false,<br/>least-violating point"]
  DF -->|yes| TR
  DW --> TR["trimStagePR<br/>secant on N at fixed r2"]
  TR -->|"each step"| S0["meanlineSolve"]
  S0 --> TC{"PR error under 1e-4?"}
  TC -->|"no, under 12 steps"| TR
  TC -->|"no, 12 steps"| TW["warn, trim.converged = false"]
  TC -->|yes| V
  TW --> V
  V --> S["meanlineSolve, see 2"]
  S --> R["meanlineReport"]
  S --> ST["designStatus"]
  ST --> SW["sweep, sensitivityStudy"]
  S --> T["runTests"]
```

## 2. One solve (`meanlineSolve`)

```mermaid
flowchart TD
  A["thermoCalc: cycle enthalpy rise"] --> B["impellerChain, see 3"]
  B --> G["impellerGeometry, see 4"]
  G --> TH{"opts.throat.enabled?"}
  TH -->|yes| IT["impellerThroat, see 5"]
  TH -->|no| NT["throat = empty<br/>gate item 'evaluated' fails"]
  IT --> D{diffuserType}
  NT --> D
  D -->|vaneless| TT["impellerTipTransition<br/>rows 63, 64; F8"]
  TT --> VD["vanelessDiffuser: RK4 march, rows 65 to 71"]
  VD --> CH{"M cos(alpha) reaches 1?"}
  CH -->|yes| INC["stop, complete = false"]
  CH -->|no| SB
  INC --> SB
  D -->|vaned| EX["exitSystem: gap, vanedDiffuser,<br/>extension, radialAxialBend, deswirlCascade"]
  EX --> SB["stageBookkeeping: PR, eta_p, eta_s, target"]
  SB --> EN["checkEnvelope: warnings only"]
  EN --> CV["design.converged: AND of all flags"]
  CV --> AG["acceptanceGate: every limit on the final state"]
  AG --> OK{"all items pass?"}
  OK -->|yes| XA["export to the accepted folder"]
  OK -->|"no, rejectedFolder"| XR["export to REJECTED_name + reasons"]
  OK -->|"no, none"| XN["write nothing"]
```

## 3. Impeller chain (`impellerChain`)

```mermaid
flowchart TD
  P["phi, rows 1 to 5: aungierHead"] --> I1["impellerDesign, pass 1 at Z = 15"]
  I1 --> INL["iterateInletSizing, rows 24 to 30<br/>loop: Cm1, T1, rho1, endwallIncidence, 40-slice march"]
  INL --> IC{"radii change under 1e-9 m?"}
  IC -->|"no, under 100"| INL
  IC -->|"no, 100"| IF["flag false"]
  IC -->|yes| O1
  IF --> O1["impellerOuterLoop, Z free<br/>rows 6 to 23; F2, F3, F4"]
  O1 --> OC{"dZ, d beta2, d lambda small?"}
  OC -->|"no, under 60"| O1
  OC -->|"yes, or 60 with flag false"| SC["sizeCorrection, rows 32 to 39"]
  SC --> SD{"change of d eta under 1e-7?"}
  SD -->|"no, under 6"| O1
  SD -->|yes| ZI["Z = ceil(Z free)"]
  ZI --> I2["impellerDesign at Z"]
  I2 --> O2["impellerOuterLoop with Z fixed + sizeCorrection"]
  O2 --> BL{"BL at most 0.9?"}
  BL -->|"no, under 4 passes: Z + 1"| I2
  BL -->|"yes, or flag BLok false"| E["chain result"]
```

In the source (S figs 3.5, 3.6) the geometry of section 4 is **inside** this loop, because $L_B$ comes from it. In the code it is outside. That is F2.

## 4. Geometry (`impellerGeometry`)

```mermaid
flowchart TD
  L["axial length, row 41"] --> H["hub arc and line, row 42<br/>equal steps along the arc"]
  H --> T["bladeThickness, rows 50, 51; F5"]
  T --> B["exit width b2, row 47"]
  B --> SP["clampedSpline3, row 43<br/>equal steps in rotated X; F1"]
  SP --> AR["mid quasi-normal area, rows 45, 46; F6"]
  AR --> AC{"area error under 1e-10 m2?"}
  AC -->|"no, under 80: move point"| SP
  AC -->|"yes, or flag false"| BA["blade angles, row 48"]
  BA --> K["rake: scan and bisect K, row 49"]
  K --> KF{"bracket found?"}
  KF -->|no| K0["K = 0, rakeFound = false"]
  KF -->|yes| W["wrap angles, camber curves"]
  K0 --> W
```

## 5. Throat (`impellerThroat`)

```mermaid
flowchart TD
  S1["bladeSurface: 21 span layers, row 53"] --> S2["throatGeometry: minimum distance<br/>blade to rotated blade, rows 54, 55"]
  S2 --> S3["rms radius, blade speed u"]
  S3 --> S4["T*, rho*, a*, rows 57, 58"]
  S4 --> S5["A* and margin = Ath/A* - 1"]
  S2 --> S6["leading-edge area, row 56"]
  S6 --> S7["contraction Cr, row 59"]
  S5 --> S8{"flow under Cr Ath rho* a*?"}
  S7 --> S8
  S8 -->|yes| S9["throat velocity, stall check, row 61"]
  S8 -->|no| S10["choked: throat velocity = NaN"]
```

## 6. Status (`designStatus`)

```mermaid
flowchart TD
  A{"solver error?"} -->|yes| F["numerically failed"]
  A -->|no| B{"all loops converged?"}
  B -->|no| N["not converged"]
  B -->|yes| B2{"PR and efficiencies finite?"}
  B2 -->|no| F
  B2 -->|yes| C{"throat computed?"}
  C -->|no| E["converged, not fully evaluated"]
  C -->|yes| D{"margin above 0 and all physical items pass?"}
  D -->|no| I["converged, physically infeasible"]
  D -->|yes| G{"all gate items pass?"}
  G -->|no| J["feasible, rejected by constraints"]
  G -->|yes| H{"hypothesis, experiment or undeclared origin?"}
  H -->|yes| X["exploratory: own list"]
  H -->|no| K["accepted"]
  K --> R{"same incidence setting as the others?"}
  R -->|yes| V["rankable: ranking values set"]
  R -->|no| W["not comparable: raw values only"]
```

## 7. Files

| Layer | Functions |
|---|---|
| Input | `runMeanline`, `meanlineConfig`, `gasProperties` |
| Selection | `designPoint`, `stageTargetEta` |
| Solve | `meanlineSolve`, `impellerChain`, `aungierHead`, `polytropic`, `thermoCalc`, `sizeCorrection` |
| Inlet and tip | `impellerDesign`, `iterateInletSizing`, `endwallIncidence`, `incidenceTerms`, `incidenceSetting`, `efficiencyComparison`, `impellerOuterLoop` |
| Geometry | `impellerGeometry`, `clampedSpline3`, `bladeThickness`, `bladeSurface` |
| Throat | `impellerThroat`, `throatGeometry` |
| Diffusers | `impellerTipTransition`, `vanelessDiffuser`, `exitSystem`, `vanedDiffuser`, `radialAxialBend`, `deswirlCascade`, `flowState` |
| Judgement | `checkEnvelope`, `acceptanceGate` (in `meanlineSolve`), `designStatus` |
| Studies | `sweep`, `sensitivityStudy`, `calibrationStudy`, `vanedValidation` |
| Output | `meanlineReport`, `exportBladeGen`, `exportExitSystem` |
| Checks | `runTests`, `checkPackage.py`, `verification/` |
