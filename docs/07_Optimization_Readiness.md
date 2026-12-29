# 07 Optimisation readiness

> **Legacy forms.** The numbers here were made with the defaults before [13](13_Default_Migration_Plan.md), now `sourceOptions('legacy')`. The sensitivities have not been repeated with D1 to D4 (`variableAudit('', 'thesis')`).

**Verdict: not ready.** The efficiency in this package is a design correlation plus a diffuser march. It does not react to most of the variables an optimiser would move. A search today would exploit the gaps, not improve a compressor.

## 1. The problem to solve

Maximise stage efficiency at fixed mass flow and pressure ratio:

$$\max_{\mathbf x}\ \eta_s(\mathbf x)\quad\text{with}\quad \dot m=\dot m_0,\quad \left|\frac{PR(\mathbf x)}{PR_0}-1\right|<10^{-4},\quad g_j(\mathbf x)\le0$$

$g_j$: throat margin, blade loading, relative Mach number, diffuser limits, radius, speed, and later stress.

**Design correlation and performance model.** A design correlation answers "what does a good stage of this $\phi$ usually reach?" A performance model answers "what does *this* geometry reach?" Only the second can be optimised. A eqs (6-1), (6-2), (6-9) are the first kind: they assume the design is good. A's chapter 5 (loss by loss, p. 79-85) is the second kind and is **not implemented**.

## 2. What the efficiency reacts to

Measured at fixed duty: 0.9 kg/s, PR 3.6 re-trimmed at every point, $r_2\le63.5$ mm. Base: $\eta_p=0.8437$, $Z=16$, margin -23.1 %. Output: `verification/results/08_variable_audit.txt`.

| Variable | Low / high | $\Delta\eta_{p,stage}$ points | $\Delta$ throat margin, points | Does the model see its physics? |
|---|---|---|---|---|
| Radius limit | 60 / 67 mm | +0.61 / -0.61 | +2.0 / -2.0 | partly: $\phi$ and size only, no Mach loss |
| Inlet hub radius | 10 / 14 mm | 0.00 / 0.00 | -3.3 / +3.4 | **no** |
| Inlet flow angle | 57 / 63° | 0.00 / 0.00 | +3.7 / -5.4 | **no** |
| Mean incidence | -2 / +6° | 0.00 / 0.00 | -2.2 / +6.7 | **no** |
| Blade loading limit (blade count) | 0.7 / 1.1 | -0.01 / -0.01 | -10.0 / +4.6 | **no** |
| Camber length ratio | 0.8 / 1.3 | -0.08 / +0.06 | -8.0 / +6.9 | **no**, only through $Re$ |
| Leading-edge thickness | 0.4 / 1.6 mm | -0.01 / 0.00 | -11.9 / +4.3 | **no** |
| Passage thickness | 0.8 / 3.2 mm | -0.13 / 0.00 | +21.6 / -11.3 | **no** |
| Tip clearance | 0.1 / 0.4 mm | +0.47 / -0.94 | 0 | yes, exchange rate |
| Roughness | 0.8 / 3.2 µm | +0.08 / -0.13 | 0 | yes |
| Diffuser radius ratio | 1.5 / 2.0 | +1.37 / -0.63 | +0.2 / -0.1 | partly: friction yes, lost exit velocity **no** |
| Diffuser pinch | 0.8 / 1.0 | -0.61 / +0.42 | 0 | partly: friction yes, stability **no** |
| Friction constant $k$ | 0.0056 / 0.025 | **+2.47 / -7.06** | | not a variable: an uncertain input |

Six of the variables that shape the impeller move the throat by up to 33 points and the efficiency by nothing.

**The last row matters most for credibility.** The range above is the one quoted from Japikse and is worth 9.5 points. Johnston & Dean (p. 59) recommend $C_f=0.005$ to 0.01, which corresponds to $k=0.0053$ to 0.0105 here. That narrows it to +2.5 to -0.3 points, with today's value at the pessimistic end. Three points are still more than any design variable is worth. Calibrate $k$ before comparing designs by tenths of a point.

## 3. How an optimiser would cheat

| Exploit | Why the model rewards it | What is missing |
|---|---|---|
| Short diffuser, $r_5/r_2\to1.5$ or less | less friction; efficiency is total-to-total, so the unrecovered velocity is free | use total-to-static, or limit the exit Mach number |
| No pinch | less friction | diffuser stability limit |
| Small radius, high speed | $\eta_I$ rises with $\phi$; no Mach loss | shock loss; CR target 10.55 |
| Zero clearance, polished wheel | exchange rates | manufacturing limits as bounds |
| Very thin blades | wider throat, no penalty | stress and vibration |
| High incidence | wider throat, no penalty | incidence loss, stall limit |
| Few blades | wider throat; loading only as a limit | blade loading, diffusion and slip losses |
| Calibration offset `dEta` | adds efficiency directly | never a variable |
| Unconverged or choked points | looked like valid numbers | **closed in this audit**, see 5 |

## 4. Variable by variable

| Variable | Physical effect | Suggested range now | Needed before it may vary |
|---|---|---|---|
| $\phi$ or $r_2$ | friction against inlet Mach number | $0.06\le\phi\le0.125$ (A's reference stages end at 0.125) | Mach loss |
| Backsweep, or $I_B$ | higher stability and reaction; more tip speed for the same PR | fixed by A's $I_B(\phi)$ | $\alpha_2$ and $I_B$ as free inputs, impeller losses, stress |
| Blade count, splitters | slip against friction and throat | from $BL\le0.9$ | loading, friction and diffusion losses; splitter model |
| Inlet angle, hub radius | relative Mach number, blockage | near minimum $M'_{1s}$ | incidence and shock loss |
| Incidence | throat against leading-edge loss | fixed input | incidence loss (A p. 82-83); lower bound from A 6-15 (D7) |
| Thickness | strength against blockage | fixed, sourced | stress check |
| $r_5/r_2$, pinch | recovery against friction and stability | 1.5 to 2.0; 0.8 to 1.0 | exit-loss accounting, stability limit |

Losses to add, in order of leverage: calibrated diffuser friction; the impeller loss set of A chapter 5 (incidence, choking 5-32, skin friction 5-33, loading 5-34 and 5-35, distortion 5-36, wake 5-39, clearance 5-40, supercritical 5-42). They must be added **as a set and replace** eq (6-9). Adding single losses on top of $\eta_I$ would count them twice, the error discussed under F8.

## 5. What is now in place

`designStatus.m` gives every solved design one of six labels:

| Label | Converged | Checks run | Flow possible | All rules met |
|---|---|---|---|---|
| accepted | yes | yes | yes | yes |
| feasible, rejected by constraints | yes | yes | yes | no |
| converged, physically infeasible | yes | yes | no | |
| converged, not fully evaluated | yes | no | unknown | |
| not converged | no | | | |
| numerically failed | error | | | |

- `eta_p_rank` and `eta_s_rank` are `NaN` unless the design is *accepted* **and comparable**, that is, at zero requested mean incidence or in a study with one fixed incidence. An optimiser that reads only these cannot pick an invalid or unchecked design, nor one that wins by an incidence the model does not charge for ([12](12_Inlet_Verification.md), section 8). **Incidence must not be a design variable until an incidence loss exists.**
- `sensitivityStudy` uses converged points only for the reference, changes, derivatives and elasticities, and accepted points only for the ranking, and only if the incidence setting does not vary. It previously accepted any finite PR.
- `sweep` reports the correlation target, impeller polytropic, stage polytropic and stage isentropic efficiency, target and delivered PR, and the PR residual as separate columns. The old `S.eta_p` was the correlation value. It no longer exists, so old scripts fail visibly.
- The throat check is on by default in `sensitivityStudy`. Without it no point can be called feasible.

At present **no design in either baseline is accepted**, so every ranking is empty. That is the correct answer.

## 6. Polytropic or isentropic efficiency as objective?

Polytropic efficiency measures the quality of the process and hardly depends on pressure ratio. Isentropic efficiency is what the cycle feels: the compressor work is

$$w_c=\frac{c_pT_{01}}{\eta_s}\left(PR^{(\gamma-1)/\gamma}-1\right)=c_pT_{01}\left(PR^{(\gamma-1)/(\gamma\eta_p)}-1\right).$$

In a turbojet the turbine must supply $w_c$. A smaller $w_c$ leaves more pressure in the nozzle, hence more specific thrust at the same turbine inlet temperature, but it also lowers the compressor exit temperature, so more fuel is needed to reach that temperature. The net effect on specific fuel consumption has to come from the cycle calculation.

**At fixed PR the two rank designs identically**, because the second equation is monotonic in $\eta_p$ (JetCat, PR 3.6: $\eta_p=0.8437\leftrightarrow\eta_s=0.8138$). They disagree only when PR differs between the designs, and then neither is a fair comparison.

**Recommendation.** Objective: $\eta_s$ at fixed PR and mass flow, because it enters the cycle directly (GTT p. 60 makes the same distinction). Report $\eta_p$ beside it for comparison with other stages. Use total-to-static efficiency, or an exit Mach number limit, as long as the exit system is not modelled.

## 7. Order of work before an optimiser is useful

1. Decide and correct F1 to F8.
2. Get one accepted design.
3. Replace the $\eta_I$ correlation with A's loss set and check it against one measured stage.
4. Calibrate $k$ (D10; first comparison in [06 §5](06_Verification_and_Validation.md)).
5. Add stress limits.
6. Then optimise, gradient-free, on `eta_s_rank`, in mode 3.
