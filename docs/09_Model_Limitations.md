# 09 Model limitations

## Known departures from the cited method

F1 shroud station spacing, F2 camber length, F3 exit relative velocity, F4 place of $\lambda$, F6 mid-passage area: corrected in the defaults since [13](13_Default_Migration_Plan.md); the old forms remain as `sourceOptions('legacy')` ([11](11_Solver_Verification.md)). F7 incidence limit: the printed form cannot be met; only a hypothesis is available. F8: possible double mixing loss, not proven. F9: the ruled blade does not have the incidence that the inlet was sized for (about -2° at the mean radius), inherent in the published method ([12](12_Inlet_Verification.md)). **There is no incidence loss**: a manual incidence opens the throat at almost no computed cost, so an "accepted" design with a large incidence is not thereby a good one. See [04](04_Throat_Choking_Investigation.md), [08](08_Engineering_Decision_Log.md).

## Physics that is not modelled

| Missing | Consequence |
|---|---|
| Losses that depend on impeller geometry | efficiency ignores blade shape, count, incidence and choking |
| Mach number loss | $\phi$ correlation used at $M_{u2}=1.57$. A gives no information there (CR p. 326) |
| Shock-boundary layer interaction | shroud relative Mach 1.31 to 1.46. CR p. 344 quotes separation from about 1.3 |
| Hub-to-shroud velocity variation at the inlet | real hub incidence differs (CR p. 352) |
| Stress, vibration, burst | none of the geometries is shown to be buildable |
| Off-design, surge, stall | one operating point only |
| Heat transfer, inlet distortion | neglected |
| Exit velocity as a loss | efficiencies are total-to-total |

## Range of validity

| Quantity | Source range | JetCat m1 | NASA preset |
|---|---|---|---|
| $\phi$ | 0.009 to 0.125, extended to 0.003 to 0.2 (A p. 111) | 0.116 | 0.104 |
| Stage PR | up to 3.5 (A p. 111) | **4.34** | **5.74** |
| Diameter | above 250 mm, corrected below 200 mm (CR p. 326) | **127 mm** | **127 mm** |
| Shroud relative Mach | up to 1.2 to 1.3 (CR p. 344) | **1.31** | **1.46** |
| $b/R_c$ | up to 0.5 (A p. 120) | 0.493 | 0.497 |
| Hub incidence | well below 10° (CR p. 352) | **-11.3°** | **-11.1°** |

Bold: outside. The JetCat case is outside the correlations in four respects, so its efficiency is an extrapolation.

## Uncertain inputs

| Input | Value | Known to | Effect on $\eta_{p,stage}$ |
|---|---|---|---|
| Diffuser friction $k$ | 0.010 | 0.0053 to 0.0105 (Johnston & Dean p. 59, $C_f$ 0.005 to 0.01) | +2.8 to -0.3 points |
| the same | | 0.0056 to 0.025 (Japikse via S p. 86) | +2.5 to -7.1 (mode 3) |
| Tip clearance | 0.2 mm | 0.1 to 0.4 | +0.5 to -0.9 |
| Roughness | 1.6 µm | 0.8 to 3.2 | ±0.1 |
| Size correction | -1.6 points | 25 % of itself (CR p. 313) | ±0.4 |
| Blade thickness | $0.04r_2$ | 0.0075 to $0.053r_2$ published | small; throat ±10 points and more |

## What the results may be used for

- **Yes:** first estimate of radius, speed, power and exit angle; study of the method; identifying where the throat closes.
- **With care:** PR and efficiency trends with $\phi$, clearance and diffuser size at a fixed blade.
- **No:** manufacture; efficiency claims to better than about ±3 points; ranking of blade shapes; optimisation.

"±3 points" is my judgement from the table above, not a statistical result.
