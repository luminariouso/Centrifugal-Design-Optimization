# 05 Numerical methods

> **Legacy forms.** The numbers here were made with the defaults before [13](13_Default_Migration_Plan.md), now `sourceOptions('legacy')`. Grid study with D1 to D4: [11](11_Solver_Verification.md), `results/22`.

For every iteration: what is unknown, where it starts, what is driven to zero, how it is updated, when it stops, what happens if it does not, and why this method.

## 1. Iterations

| Loop | Function | Unknowns | Start | Residual and tolerance | Update | Limit | On failure |
|---|---|---|---|---|---|---|---|
| Inlet sizing | `iterateInletSizing` | $r_{1s},\bar r_1$ | $0.55r_2$ and mean of hub and shroud guess | change of both radii < 1e-9 m, before relaxation | successive substitution, relaxation 0.7 | 100 (13 used) | flag false, warning |
| Blade count, backsweep, $\lambda$ | `impellerOuterLoop` | $Z,\beta_2,\lambda$ | 15, -30°, 1.3 | 1e-4; 1e-6 rad; 1e-5 | successive substitution, none | 60 (5 used) | flag false, warning |
| Size correction | `impellerChain` | $\Delta\eta$ | 0 | 1e-7 | fixed point | 6 (4 used) | flag false |
| Integer count (legacy forms) | `impellerChain` | $Z$ | $\lceil Z_{free}\rceil$ | $BL\le BL_{max}(1+10^{-6})$ | $Z+1$ | 4 passes | `BLok` false |
| Blade length per count (D2, the default) | `impellerChain` | $L_B$ at a fixed integer $Z$ | $r_2$, then the last converged value | $L_B$(blade) $-L_B$(used) < 1e-9 m | substitution, halved if it alternates | 40 (3 to 5 used) | count marked FAILED with its reason, never ranked |
| Inlet experiment per count (opt-in, [12](12_Inlet_Verification.md) section 3) | `impellerChain`, `convergeExperiment` | requested incidence, slope ratio $q$, $L_B$ | the angle in `opts.inlet`, 0.65, $r_2$ then the last converged value | 1e-10 rad; 1e-9; 1e-9 m | substitution | 40 (10 used in case V) | count marked FAILED with the last residuals, not selected |
| Hub angle and rake (option D1) | `impellerGeometry` | mid-passage hub angle | mean of the ends | 1e-10 rad | substitution | 30 | flag false |
| Shroud control point | `impellerGeometry` | distance from hub | half the inlet height | mid area error < 1e-10 m² | Newton-like, slope reduced by 1.2 | 80 (23, 39 used) | **flag added in this audit** |
| Rake parameter $K$ | `impellerGeometry` | $K$ | 29-point scan of [-0.4, 1] | bracket after 60 halvings, about 1e-19 | bisection | 60 | $K=0$; **gate rejects since this audit** |
| Mixed-out state | `impellerTipTransition` | $C_m$ | bracket below the momentum minimum | `fzero` default | bracketed root | n/a | error |
| Diffuser march | `vanelessDiffuser` | $M^2,\tan\alpha,\theta$ | tip state | none (initial value problem) | RK4, 400 steps | n/a | stops at $M\cos\alpha=1$, incomplete flag |
| Stage PR | `meanlineConfig` | $N$ | selector's $N$, one step from $\ln PR\sim N^2$ | relative PR error < 1e-4 | secant on $\ln PR$, step limited to 0.5 to 1.5 | 12 | flag false, warning |
| Design point | `designPoint` | $\phi$ | 15-point scan | `fminbnd`, `fzero` defaults | n/a | n/a | `feasible` false |
| Vaned system | `vanedDiffuser`, `deswirlCascade` | vane deviation; row solidity and deviation | 0 | 1e-10 deg (deviation) | fixed point | 50, 100 | **no flag** |

**Why these methods.** The two main loops are weakly coupled: the exit triangle is fixed before the outer loop starts, and the radius update contracts. Substitution is then simple and safe. The relaxation of 0.7 in the inlet loop damps early
passes in which the shroud guess overshoots. Bracketing methods are used where two roots exist (subsonic and supersonic) or where the function is undefined in part of the range (rake).

**Remaining gap.** The loops of the vaned system report no convergence. They contract strongly, and the baselines do not use them. A flag is proposed, not implemented.

## 2. What `design.converged.all` now covers

Inlet (both passes), outer loop (free and integer), size correction, shroud control point, diffuser march. It does **not** cover the two loops of the vaned system.

## 3. Verification by a different method

`verification/independent_chain.py` solves the same equations in another way:

| Part | MATLAB | Independent |
|---|---|---|
| Inlet | 40-slice march, relaxation | adaptive quadrature, two-equation root find |
| Tip | fixed-point loop | simultaneous root find |
| Spline | hand-derived three-knot formula | scipy clamped cubic |
| Blade surface | finite differences, 101 points | 2001 points |
| Choke flux | closed form | numerical maximum of $\rho W$ |
| Tip mixing | `fminbnd` + `fzero` | quadratic formula |
| Diffuser | RK4, 400 steps | adaptive Runge-Kutta, relative tolerance 1e-10 |

Largest difference over all quantities and cases: **0.79 %**, on a throat margin. PR and efficiencies agree within 0.005 %. $r_{1s}$ differs by 0.09 % and $A_{th}$ by 0.2 to 0.4 %.

This shows that the MATLAB solves its equations correctly. **It does not show that they are the right equations.** Findings F1 to F9 came from comparing with the sources, not from this test.

## 4. Discretisation study of the throat (MATLAB)

| Setting | JetCat margin | NASA margin |
|---|---|---|
| Default: 40 slices, 101 points, 21 layers | -33.60 % | -37.12 % |
| 160 slices | -33.50 % | -36.98 % |
| 640 slices | -33.47 % | -36.95 % |
| 201 contour points | -33.54 % | -37.06 % |
| 401 contour points | -33.59 % | -37.04 % |
| 41 layers | -33.55 % | -37.08 % |
| Search window 0.4 or 0.9 | -33.60 % | -37.12 % |
| All refined | -33.43 % | -36.86 % |

The inlet march converges at first order: errors relative to 640 slices are 0.13 and 0.03 points at 40 and 160 slices, a factor of 4 for 4 times the slices. This is expected, because S (3.57) evaluates the blockage at the lower edge of each slice. It also explains why the summed mass
flow is 0.27 to 0.29 % below $\dot m$ at 40 slices. The defaults are adequate for preliminary design.

## 5. Finite differences in the sensitivity study

Central difference if both neighbours of the reference converged, one-sided if one did, none otherwise. The stencil never bridges an unconverged point.
The integer blade count makes every response a staircase with smooth treads. If $Z$ differs across the stencil, the result is a jump divided by a step length, not a derivative; `stencil.bladeJump` says so. Example: PR against $N$ from 70 000 to 90 000 rpm in steps of 5000 changes $Z$ from 16 to 17.

An optimiser that uses gradients will fail on this staircase. Use a gradient-free method, or fix $Z$ in an outer loop.

## 6. Environment

All results were produced with GNU Octave 8.4. The three test suites were also run in native MATLAB R2026b on 28 December 2026, with the expected result ([12](12_Inlet_Verification.md), section 11). The studies themselves were not repeated there. One test, string keys (ER-18), can only run in MATLAB.
