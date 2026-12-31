# 20 Aungier's impeller analysis closed for a fixed blade

> **Replaced by [21](21_Fixed_Impeller_Analysis.md), 31 December 2026.** The analysis is now an optional function of the package. The trial below used a meridional length about 6 % too short, so its pressure ratios are up to 0.8 % too low. It is kept because the independent assessment refers to it.

Sprint 2A, 31 December 2026. **A trial in the investigation folder. The package does not use it.** No constant is fitted and nothing is compared with a measurement. Labels as in [19](19_Aungier_2000_Printed_Pages.md).

## 1. Question and answer

Until now the losses were evaluated on finished designs, with the exit state of the package. Here the blade is fixed and the exit state follows from his equations, as in his flow chart (figure 5-6, p. 81).

**With his complete set the same blade delivers less than the package says** [N]:

| At the impeller exit, against the package | Change |
|---|---|
| total pressure | **-5.5 to -7.3 %** |
| work coefficient $I$ | -3.1 to -3.7 % |
| polytropic efficiency | -1.4 to -2.3 points |

- **The lower work causes most of it at three of the four points,** and about half at 64°/+14°, where the losses are larger. The distortion factor $\lambda$ is 1.15 to 1.16 from (4-12), and 1.085 from the sizing correlation (6-5). More distortion means less swirl from the same blade.
- **This is no error in the package.** (6-5) is his own first estimate for the sizing. He asks to correct it from the analysis afterwards (answer 6.1, p. 297) [P]. The package has no such step yet.
- **It is no validated prediction either.** Our Mach number, and possibly our size, lie outside what he documents.

## 2. Equations

| Quantity | Relation |
|---|---|
| Inlet | $C_{m1}$ from continuity on the generated blade, between the blades |
| Work | $I_B=\sigma(1-\lambda\phi_2\cot\beta_2)-U_1C_{U1}/U_2^2$, (4-5); slip (4-7) to (4-10) |
| Distortion | $\lambda=1/(1-B_2)$, (4-4); $B_2$ from (4-12), (4-13) |
| Losses | shock, (5-27) to (5-42), without the choking loss and with it |
| Total pressure | (5-24), (5-25) with the ideal state |
| Closure | $\rho_2C_{m2}A_2=\dot m$, p. 85 |
| Outside | parasitic work added as enthalpy at the passage's static pressure, p. 80-81, 85; its size from (6-8), as in the package |

**Checks** [N]: mass, rothalpy, Euler work and entropy close to about $10^{-15}$. Without losses the entropy rise is zero. A simultaneous solution gives the same root to $10^{-13}$.

## 3. Results

Points that pass the flow, inlet flow angle / requested incidence. The reference design (54.2°/0°), 62°/+6° and case A choke, so they have no operating point here.

| | 62°/+8° | 64°/+8° | 62°/+10° | 64°/+14° |
|---|---|---|---|---|
| Contracted throat capacity over need | 1.013 | 1.037 | 1.041 | 1.104 |
| **$p_{02}/p_{01}$, package** | 3.970 | 3.972 | 3.970 | 3.970 |
| explicit losses, $\lambda$ of the package | 3.919 | 3.904 | 3.906 | 3.832 |
| **explicit losses, $\lambda$ from (4-12)** | **3.752** | **3.744** | **3.749** | **3.681** |
| the same with the choking loss (5-32) | **no solution** | 3.614 | 3.652 | 3.681 |
| $\lambda$, package / (4-12) | 1.085 / 1.158 | 1.085 / 1.159 | 1.085 / 1.154 | 1.084 / 1.148 |
| $I$, package / (4-12) | 0.656 / 0.635 | 0.656 / 0.635 | 0.656 / 0.635 | 0.656 / 0.632 |
| Impeller efficiency, package / (4-12) | 0.906 / 0.893 | 0.907 / 0.891 | 0.906 / 0.892 | 0.906 / 0.883 |

- **62°/+8° does not work with the choking loss.** The impeller exit then passes at most 98.8 % of the flow. That loss grows with the seventh power, so the point is fragile.
- **Largest losses at 62°/+8°,** points: friction 3.3, hub-to-shroud loading 1.7, incidence with metal 1.1, blade loading 0.7, clearance 0.5, supercritical 0.5, distortion 0.3.
- **Friction makes most of the blockage:** 0.11 of 0.14 in $B_2$ on the finished designs. The position of the angle $\beta_{th}$ over the span moves $B_2$ by less than 0.01.
- **Parasitic work.** Leakage (4-40) 0.005, windage (4-31), (4-32) 0.006, recirculation 0. Together 0.011, against 0.016 from (6-8). The gap behind the disk is not in the design data; between 2 and 10 % of $r_2$ it changes the sum by 0.0006.

## 4. What this means for the design

- **The pressure ratio of 3.6 rests on the first estimate of $\lambda$.** With 5.5 to 7.3 % less total pressure at the impeller exit, the same wheel would very likely miss it. I have not carried the change through the diffuser, so I give no stage value.
- **Do not put (4-12) into the package alone.** It belongs to the complete set ([19](19_Aungier_2000_Printed_Pages.md), section 6).
- **No ranking.** The table compares two calculations on the same blade. It does not say which point is the best design.

## 5. Proposal: step 2B-2

An opt-in function `impellerAnalysis.m` in the package:

1. Fixed geometry in, exit state and one loss table out; defaults and sizing unchanged.
2. The equations of section 2, one throat calculation for all losses, entropy form of (5-24), (5-25).
3. $\eta_I$, the size correction and D5 are replaced **inside this analysis only**, so no loss counts twice.
4. Tests: conservation, zero-loss limit, his worked answers, agreement with this Python version.
5. Afterwards, as a separate decision: the design loop with $\lambda$, parasitic work and efficiency from the analysis.

## 6. Decisions

| # | Question | My recommendation |
|---|---|---|
| 1 | State in (5-25) | **decided by you:** unchanged entropy rise as primary, the actual state as sensitivity |
| 2 | Start step 2B-2 | **decided by you:** yes. Done in [21](21_Fixed_Impeller_Analysis.md) |
| 3 | Gap behind the disk, for the windage | give a value from the engine or a drawing; until then keep (6-8) |
| 4 | Inlet area in (6-4), [19](19_Aungier_2000_Printed_Pages.md), section 5 | correct it with the next planned change of the baselines, not now |

## 7. Limits, and how to repeat it

- **Interpretations kept:** velocities between the blades, 1:10:1 with the net-area mean radius, incidence with the velocities before the shock, contraction ratio of the generated blade, sonic velocity at the mean of $U_1$ and $U_2$.
- **Outside his evidence:** shroud Mach number about 1.21 between the blades. He states no limit for the Mach number or the machine size.
- **Only one flow and speed.** No speed line.
- Without a test case this shows consistency, not accuracy. Eckardt's impeller remains the next step for that.

```
python3 investigation/closedImpeller.py check.json designs1.json > closed_impeller.txt
```
Inputs as in document 17, section 10. Results: `investigation/results/closed_impeller.txt`.
