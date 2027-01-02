# 21 Optional analysis of the fixed impeller

Sprint 2B, 31 December 2026. **Opt-in function `impellerAnalysis.m`. No existing file, option, default or baseline changed.** Nothing is compared with a measurement.

Decided by you on 31 December 2026: Aungier (2000) as the model, the entropy-preserving reading of (5-25) as primary, the actual state as sensitivity, the omission of (5-26) to be stated.

**[P]** printed in Aungier (2000), **[I]** interpretation, **[D]** derived here, **[N]** computed here. Points in the tables: inlet flow angle / requested incidence, 73 576 rpm, 0.90 kg/s.

## 1. Use

```matlab
design = meanlineSolve(meanlineConfig(3, 'm_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635));
out = impellerAnalysis(design, 'Verbose', true);
out.flags                    % separate answers, section 4
out.entropy, out.actual      % primary result, sensitivity
out.assumptions              % every interpretation, approximation and omission
```

The solver never calls it. It reads a finished design and asks: **which exit state do his equations allow for this blade and this flow, and is there one at all?**

## 2. Results

Choking loss (5-32) included. PR is the total pressure ratio at the **impeller exit**, no stage value [N].

| | 62°/+8° | 64°/+8° | 62°/+10° | 64°/+14° |
|---|---|---|---|---|
| Blades | 14 | 13 | 14 | 14 |
| Contracted throat area over need | 1.0129 | 1.0369 | 1.0412 | 1.1034 |
| PR, package | 3.970 | 3.972 | 3.970 | 3.970 |
| **PR, entropy preserved (primary)** | **no exit state** | **3.644** | **3.678** | **3.707** |
| PR, actual state (sensitivity) | 3.291 | 3.766 | 3.793 | 3.816 |
| Largest exit flow over the duty, primary / sensitivity | **0.991** / 1.050 | 1.094 / 1.123 | 1.097 / 1.124 | 1.101 / 1.128 |
| Work $I$, package / primary | 0.656 / – | 0.656 / 0.629 | 0.656 / 0.631 | 0.656 / 0.633 |
| Impeller efficiency, package / primary | 0.906 / – | 0.907 / 0.879 | 0.906 / 0.883 | 0.906 / 0.886 |

![Exit mass flow](figures/21_exit_closure.png)

*Exit mass flow that follows from each exit velocity. The impeller works where the curve crosses the duty flow on its rising side. **(a)** With the entropy preserved the curve stays 0.9 % below the duty. **(b)** Both readings cross.*

- **62°/+8° depends on the reading.** With the primary reading the impeller cannot pass the flow, with the sensitivity it can. It is the regression case of the tests.
- **The reading is worth 2.9 to 3.3 % of pressure ratio** at the other three points.
- **Primary reading against the package:** pressure ratio 6.6 to 8.2 % lower, work 3.5 to 4.1 % lower, impeller efficiency 2.0 to 2.7 points lower.
- **The reference inlet (54.2°/0°) and 62°/+6° fail the throat screen.** Nothing is evaluated behind it.
- **The largest exit flow is no choke flow.** The duty stays fixed inside the correlations. The number only says whether an exit state exists.

## 3. The two readings of (5-25)

$L=(1-p_1/p'_{t1})\sum\bar\omega$ is the loss as a fraction of the inlet relative total pressure, $y=p'_{t2}/p'_{t2,id}$ the fraction kept at the exit. Perfect gas, constant total enthalpy [D]:

| Reading | $f_c$ | $y$ | Entropy rise |
|---|---|---|---|
| **entropy preserved, primary [I]** | $p'_{t2,id}/p'_{t1}$ | $1-L$ | $-R\ln(1-L)$, exactly that of the loss at the inlet |
| actual state, as printed | $p'_{t2}/p'_{t1}$ | $1/(1+L)$ | $R\ln(1+L)$ |

They differ by $L^2/(1+L)$. For the thesis: he states the purpose, an unchanged entropy rise, on p. 30 and p. 80 [P]. The formula itself does not name the state. **So the primary reading is an interpretation and must be called one.**

## 4. Separate flags

| Flag | Question | Values |
|---|---|---|
| `throatScreen` | does the contracted throat pass the flow, (5-31), p. 83 | pass, fail |
| `exitClosure.entropy`, `.actual` | does an exit state exist | root, no root, not evaluated |
| `readingsAgree` | do both readings answer that alike | yes, no, not evaluated |
| `inducerStall`, `bladeStall` | (5-29), p. 82; $D_{eq}>2$, p. 67 | yes, no, not evaluated |
| `evidence` | flow coefficient and stage pressure ratio against p. 70 | our 3.6 is above the detailed validation (about 3.5), within the application (about 4.2) |

He states no limit for the relative Mach number (1.21 to 1.22 here) and says nothing on machine size.

## 5. Omitted: the inlet curvature correction (5-26)

**The analysis does not apply it.** Printed on p. 82 [P]:
$$C_{m,h1}=C_{m1}\left(1+\tfrac12\kappa_{m1}b_1\right),\qquad C_{m,s1}=C_{m1}\left(1-\tfrac12\kappa_{m1}b_1\right),\qquad \kappa_m=-\frac{\partial\alpha_C}{\partial m}\ \text{(3-19), p. 41}.$$

- **What is used instead:** the same $C_{m1}$ at hub, mean and shroud. The omission acts on shock loss, incidence loss and stall ratio.
- **Why:** the package's shroud contour turns inwards right behind the leading edge. Its curvature there is +62 to +89 1/m, that of the hub -23 1/m. With the shroud value alone $\tfrac12\kappa_{m1}b_1$ exceeds 1, and the shroud velocity would be negative. The contours give no usable local value.
- **Support:** for the *sizing* of full-inducer impellers he accepts a uniform inlet flow, p. 118 [P]. His *analysis* contains the correction. So this is a departure from the complete published model.

**Size**, with the curvature of the mean streamline at the leading edge [N]:

| | 62°/+8° | 64°/+8° | 62°/+10° | 64°/+14° |
|---|---|---|---|---|
| $\kappa_{m1}$, 1/m | +0.7 | +6.3 | +1.9 | +8.9 |
| $C_m$ at hub / shroud | ±1.2 % | ±11.9 % | ±3.5 % | ±16.7 % |
| Hub incidence, uniform → corrected | 3.2 → 2.8° | 2.5 → -0.4° | 7.1 → 6.2° | 14.2 → 10.3° |
| Shroud incidence | 0.6 → 0.8° | 0.4 → 2.7° | 1.6 → 2.3° | 3.4 → 6.5° |
| PR, primary | no exit state either way | -0.07 % | -0.01 % | **-0.26 %** |
| $W_{1s}/W_{th}$, limit 1.75 | 1.370 → 1.368 | 1.500 → 1.480 | 1.497 → 1.490 | 1.717 → 1.686 |

- **At these four points the pressure ratio hardly notices the omission, the local incidence does.**
- **At the reference inlet (54.2°/0°) it is larger:** -27 % at the hub, +27 % at the shroud, and the coefficients of shock, incidence and diffusion rise from 0.0269 to 0.0333. That design fails the throat screen, so no pressure ratio follows. The small effect must not be assumed for other inlets.

Do not quote hub and shroud incidence of these blades as finer than a few degrees. A shroud contour without the inward turn would allow the correction; that is a geometry change and not part of this work.

## 6. Model

Equations of [20](20_Closed_Impeller_Analysis.md), section 2, read on the page in [19](19_Aungier_2000_Printed_Pages.md). Remaining simplifications, all in `out.assumptions`:

| Item | Used | His model |
|---|---|---|
| Parasitic work | the package's (6-8) | leakage, windage and recirculation of chapter 4. Windage needs the gap behind the disk, which is not design data |
| Inlet velocities | between the blades, continuity on the generated blade | station not named |
| Incidence | velocities ahead of the shock | not named |
| Gas | perfect, constant properties | any gas |
| Scope | open impeller, full blades, axial inflow; anything else stops with an error | also covered impellers, splitters, swirl |

**Difference to the trial in document 20.** Two things changed, both on purpose:
- **Meridional length.** The trial took $L$ and $L_B$ from two different mean lines, so $L$ was 6 % too short. That was my error. Both now belong to the mean stream surface that halves the passage area (p. 73; Schiff App. C), the one the package uses. Effect: up to +0.8 % PR.
- **Throat.** Now the package's own, one throat for all losses. Effect: below 0.1 % PR, except -0.4 % for the sensitivity at 62°/+8°.

With both set back, the trial's numbers return to within 0.0002. **The numbers here replace those of document 20.** In the finished-design tables of 14, 15, 17 and 19 the hub-to-shroud loss is 0.18 to 0.20 points too high and the clearance loss 0.02 for the same reason.

## 7. Verification

Code commit `0c9a5e8a5884b12e0f58f137fca074cd5c008dcd`, GNU Octave 8.4.0. **Not run in native MATLAB.**

| Check | Result | File |
|---|---|---|
| Independent solution in Python, written from the printed equations, density and distortion factor solved together | 15 roots and one missing root agree, largest relative difference $10^{-12}$ | `results/102`, `103` |
| Conservation from the end states: mass, rothalpy, Euler work, entropy | residuals about $10^{-15}$ | `results/104` |
| `testImpellerAnalysis` | **34 pass** | `results/104` |
| Eleven deliberate errors in copies, such as a wrong length, equal weights, an inverted choking ratio | **all noticed** | `results/109` |
| `runTests` | 162 pass, **2 known failures** (throat), 1 skip (MATLAB only) | `results/105` |
| `testSourceForms`, `testInletChecks` | 49 and 99 pass; 1 and 3 `MISS` | `results/106`, `107` |
| These three suites against their stored logs | no test line differs | |
| Exact comparison with `894f464` | **0 of 273 result fields differ** in 8 named configurations and in the defaults of modes 1 and 3 | `results/108` |
| Files of the package | four new ones, none changed; seven baselines unchanged | |

**What this shows and what not.** The equations are implemented as read. Both codes share the geometry evaluation, my reading of the pages and the approximations of section 6. So the agreement says nothing about the accuracy of the model.

## 8. Answers to the independent assessment of 31 December

| Finding | Checked | Result |
|---|---|---|
| Table of both readings | with the supplied script, SHA-256 `76ef9a02…`, on `ddb54cd` | **reproduced in every printed digit**; 15 of 16 cases have a root (`results/100`) |
| 62°/+8° changes its answer | also with the package's throat, own function, own Python code | **confirmed.** 0.991 instead of 0.988 |
| Curvature correction to be tested apart, sign of (3-19) | done | section 5 |
| Separate flags for throat, closure, assumptions | adopted | section 4 |
| Flow over the peak is no choke flow | right | said in section 2 and in the function |
| Preliminary parasitic work, uniform inlet velocity | right | section 6 and `out.assumptions` |
| (7-49) with the arctangent: 0.253 µm, 6.44 µm, 4.343° | same numbers | **correction waits** until the exporter candidate is verified; the cut file does not depend on it |
| Export figures: gap 4.680 µm to 0, blockage 10.19543 %, axial stations 40.569 and 34.981 mm, chord 63.483 mm | on my own export files | same numbers |
| TurboGrid: 8 % of span, extent of the curves, cut-off edge excludes ATM3D, no tolerance | guide 2024 R2, by an automatic reader | same. Check in your installed release |
| JetCat: 175 mm is the engine diameter | data sheet, by an automatic reader | same. It gives no pressure ratio. I did not open the brochure for 3.6 |
| Ruled flanks +0.112 to +0.514° | document 18 | same numbers |

## 9. Open

- **Native MATLAB:** not run. Command: `testImpellerAnalysis`.
- **Stage value:** done on 1 January 2027, [22](22_Impeller_to_Diffuser_Interface.md) and [23](23_Radial_to_Axial_Exit.md).
- **Test case:** Eckardt's impeller. Until then this is a consistent model, not a validated one.
- **No ranking and no optimisation** with these numbers.
