# 23 Radial-to-axial exit system

Sprint 2B, 1 January 2027. **Opt-in functions `exitGeometry.m`, `exitAnalysis.m`, `vanedAnalysis.m`, `cascadeAnalysis.m`. No production file, option, default or baseline changed, no blade changed, nothing optimised.** Nothing is compared with a measurement of this compressor.

**[P]** printed, **[I]** interpretation, **[D]** derived here, **[N]** computed here. Pages without a name: Aungier (2000). C&R: Casey and Robinson (2021). Angles of the radial vanes from the **tangent**, of axial rows from the **axis**. Points: inlet flow angle / requested incidence, 73 576 rpm, 0.90 kg/s. 127 mm is your provisional wheel diameter, 175 mm the outside of the engine.

## 1. Answers

1. **The independent assessment is confirmed in every printed digit** (section 2).
2. **Radial vanes, bend and axial rows do not fit into 175 mm** behind a 127 mm wheel without breaking a limit of both books. At the lowest useful area ratio they need 194 to 226 mm. What fits are short vanes that take 8 % of the swirl out and leave the diffusion to the axial rows (section 5).
3. **The 33 to 34° have three causes:** the wheel was sized for a vaneless diffuser (+6.3°), the flow coefficient is high (+4.3°), and the sizing raises the incidence too far (+3.2°, half of it through a throat estimate that is too small) (section 4).
4. **New: as sized, the vanes stand beyond Aungier's stall limit at the design point**, $K+K_0$ = 0.46 to 0.47 against 0.39. In his tests this limit falls together with the surge of the stage (p. 102). Neither the package nor the assessment checks it.
5. **On one fixed geometry the stage gives 3.29 to 3.36 (primary) and 3.37 to 3.43 (sensitivity).** The sizing rates the same geometry 3.41 to 3.47 (section 3).
6. **A vaned stage needs another wheel.** The existing option `'diffuserType', 'vaned'` gives a vane angle of 26.3° instead of 33.8°, 3.4° of room between choking loss and stall instead of 0.5°, and a pressure ratio of 3.49. The blade now under ANSYS verification was sized for a vaneless diffuser.
7. **A crossover fits the diameter if about 40 mm of axial length are free** behind the wheel. Mean-line methods based on Aungier exist for engines of this class. I have computed no performance (section 7).
8. **The gas path of the P500 is not known.** Five dimensions on your engine would settle the architecture (section 6).

## 2. Reproduction on `8907c81`

The assessment's script `checkAxialExitFit.m`, unchanged, on a clean copy (GNU Octave 8.4.0, `results/110`), and the same sizing written again in Python from the printed equations [N]:

| | 64°/+8° | 62°/+10° | 64°/+14° |
|---|---|---|---|
| Outer gas-path diameter, mm | 222.991 | 221.574 | 220.938 |
| Stage pressure ratio of the sizing | 3.41276 | 3.44310 | 3.47074 |
| Vane inlet angle | 33.85° | 33.30° | 33.05° |
| Python: diameter, pressure ratio | $8\cdot10^{-5}$, $3\cdot10^{-4}$ | the same | the same |
| Gas-path radius 87.5 mm | no geometry | no geometry | no geometry |

The small Python differences come from $c_p=1005$ against 1004.5 J/(kg K) ([22](22_Impeller_to_Diffuser_Interface.md), section 4).

## 3. Fixed geometry, both readings of (5-25)

**Sizing and performance are now separate.** `exitGeometry` runs the unchanged `exitSystem.m` once, for the primary exit state, and keeps only the geometry. `exitAnalysis` rates this geometry and sizes nothing. 62°/+8° has no primary state, so its geometry comes from the sensitivity state.

| [N] | 62°/+8° | 64°/+8° | 62°/+10° | 64°/+14° | 64°/+8°, **wheel for vanes** |
|---|---|---|---|---|---|
| Diameter, mm | 230.2 | 223.0 | 221.6 | 220.9 | 228.1 |
| $r_3$, $r_4$, mm | 70.8, 102.2 | 70.6, 98.7 | 70.6, 97.9 | 70.6, 97.5 | 69.9, 98.1 |
| Vanes; $\beta_3$, $\beta_4$ | 15; 37.1, 38.8° | 14; 33.8, 33.9° | 15; 33.3, 33.7° | 15; 33.1, 33.5° | 15; 26.3, 30.3° |
| **Primary: pressure ratio at station 6** | no exit state | **3.291** | **3.333** | **3.362** | 3.489 |
| polytropic efficiency, Mach number at 6 | – | 0.810, 0.211 | 0.817, 0.208 | 0.820, 0.207 | 0.847, 0.155 |
| $K+K_0$, limit 0.39 | – | 0.472 | 0.461 | 0.457 | 0.293 |
| **Sensitivity: pressure ratio at 6** | **2.919** | **3.371** | **3.408** | **3.432** | 3.566 |
| $K+K_0$ | 0.591 | 0.515 | 0.504 | 0.497 | 0.318 |
| The sizing's own rating | 3.099 | 3.413 | 3.443 | 3.471 | 3.514 |

The last column is a **diagnosis**: another blade (exit width 7.99 instead of 6.41 mm, $\beta_2$ -36.4° instead of -28.6°), not a proposal for this project's geometry.

**Station by station**, 64°/+8°, primary. $T_0$ = 436.84 K everywhere:

| Station | $r$, mm | $p$, kPa | $p_0$, kPa | $T$, K | $C_m$ | $C_u$ | $C$, m/s | $M$ | Angle from meridional |
|---|---|---|---|---|---|---|---|---|---|
| 2 impeller tip | 63.50 | 200.9 | 344.7 | 374.4 | 188.3 | 300.1 | 354.3 | 0.913 | 57.9° |
| 3 vane inlet | 70.57 | 226.9 | 337.7 | 389.9 | 156.3 | 264.3 | 307.1 | 0.776 | 59.4° |
| 3 between vanes | 70.57 | 224.6 | 337.7 | 388.8 | 163.3 | 264.3 | 310.7 | 0.786 | 58.3° |
| 4 between vanes | 98.68 | 277.2 | 319.3 | 419.6 | 103.8 | 154.8 | 186.4 | 0.454 | 56.2° |
| 4 vane exit | 98.68 | 278.6 | 319.3 | 420.1 | 98.1 | 154.8 | 183.3 | 0.446 | 57.6° |
| 5 axial annulus | 108.29 | 281.8 | 313.1 | 423.9 | 89.1 | 134.4 | 161.3 | 0.391 | 56.5° |
| between the rows | 108.29 | 295.6 | 312.0 | 430.2 | 86.2 | 77.2 | 115.8 | 0.278 | 41.8° |
| 6 combustor inlet | 108.29 | 301.8 | 311.3 | 433.0 | 85.0 | 22.8 | 88.0 | 0.211 | 15.0° |

Passage width 6.41 mm throughout. Coefficients on the velocity pressure $p_0-p$ at the inlet of each part:

| Part | Loss coefficient | Pressure recovery | Share of the loss |
|---|---|---|---|
| Vaneless gap | 0.049 | 0.181 | 21 % |
| Radial vanes | 0.166 | 0.466 | 55 % |
| Bend | 0.152 | 0.080 | 19 % |
| Axial row 1, 82 vanes | 0.036 | 0.442 | 3 % |
| Axial row 2, 118 vanes | 0.039 | 0.380 | 2 % |
| **Tip to combustor inlet** | 0.232 | 0.702 | |

Vane loss by term: friction 0.098, incidence 0.058 (beyond stall, (5-73)), least incidence loss 0.006, blockage and wake below 0.001, choking 0. All wheels and both readings, with areas: `results/111`, as a table `123`.

**Conservation.** Every part starts from mass flow, $T_0$, $p_0$ and $rC_u$ of the part before (p. 102) and finds its own velocities. Mass and energy close to $10^{-10}$ at every station. In gap and bend an independent integral of the wall shear closes the angular momentum to $4\cdot10^{-5}$. For the vanes the same balance defines the torque on them.

**Mixing is charged once.** Behind the wheel in (5-36) to (5-39), behind the vanes in (5-82), (5-83), both down to the full annulus. No part mixes again at its inlet.

## 4. Why the vane angle is 33 to 34°

His recommendation is 16 to 22° (p. 177). Measured vanes of four small engines have 17.5 to 24° ([README](../README.md), vaned diffuser).

| Contribution to $\beta_3-22°$ [N] | 64°/+8° | 62°/+10° | 64°/+14° | 64°/+8°, wheel for vanes |
|---|---|---|---|---|
| Flow coefficient 0.126: (6-13) asks for $\alpha_2$ = 26.3° already | +4.3 | +4.3 | +4.3 | +4.3 |
| Wheel sized for a vaneless diffuser, (6-10): 32.6° | **+6.3** | **+6.3** | **+6.3** | 0 |
| Analysed exit state instead of the sizing state | -0.5 | -1.1 | -1.3 | -1.4 |
| Vaneless gap, $b_3=b_2$ | -1.5 | -1.5 | -1.4 | -0.9 |
| Incidence for 10 % choke margin | +1.5 | +1.8 | +1.8 | +1.0 |
| More incidence, because the throat is estimated too small | +1.7 | +1.5 | +1.5 | +1.3 |
| **Sum** | **+11.8** | **+11.3** | **+11.1** | **+4.3** |

- **Aungier foresees this.** For higher flow coefficients $b_3\le b_2$ forces $\alpha_3\approx\alpha_2$, and vaned diffusers lose their effect (p. 116). On a wheel made for a vaneless diffuser a good vaned one may not exist at all (p. 177).
- **Low angle and small diameter pull in opposite directions.** (6-13) gives 22° only below $\phi$ = 0.094. At the same flow and tip speed that is a 147 mm wheel.
- **$b_3>b_2$** as a sudden step is his way out (p. 177, loss (9-18)). He expects less from it than the equations say, and it makes the bend larger.

**Choke and stall leave almost no room**, 64°/+8°, sized for one incidence at a time [N]:

| Incidence, flow between the vanes | -1.2° | -0.2° | **+0.3°** | +0.8° | **+2.1° (as sized)** |
|---|---|---|---|---|---|
| $C_rA_{th}/A^*$, 1.1 for no choking loss | 1.058 | 1.088 | 1.104 | 1.119 | 1.157 |
| $K+K_0$, limit 0.39 | 0.274 | 0.334 | 0.365 | 0.395 | 0.472 |
| Pressure ratio at 6 (Python, 0.001 below the MATLAB value) | 3.324 | 3.343 | **3.350** | 3.347 | 3.290 |

![Criteria](figures/23_criteria.png)

*(a) Incidence between choke and stall; blue: neither choking loss nor stall. The wheels for a vaneless diffuser leave 0.5 to 0.7°, or nothing (62°/+8°). (b) Smallest outer diameter for each area ratio, all limits kept.*

The sizing takes $W_3-t$ as throat width. Constructed on the vane, as p. 182 asks, the throat is 9 % wider (18.6 instead of 17.0 mm). With it the same rule stops at +0.3°, before stall.

**How firm is the stall finding?** It rests on the constructed throat. With $A_3$ read as the full annulus $K+K_0$ is 0.41 to 0.43, still beyond the limit. The limit would be met if the throat were 3 to 4 % narrower than constructed (primary). With the sizing's own estimate, 8 to 9 % narrower, the vanes would count as not stalled (0.29 to 0.30).

## 5. Does the conventional layout fit?

**No.** 24.0 mm of radius are free outside the wheel. A 6 % gap takes 3.8 mm and the bend by (6-30) 12.8 mm. 7.4 mm are left. The vanes as sized now take 28.

Limits kept: $2\theta_c\le11°$, $L\le\tfrac13$ (p. 172), $K+K_0\le0.39$ (p. 91), no choking loss, $b_3=b_2$, throat constructed. Smallest outer diameter at area ratio 1.4, the lowest his sizing tries (p. 122) [N]:

| | 64°/+8° | 62°/+10° | 64°/+14° | Wheel for vanes |
|---|---|---|---|---|
| Aungier's limits used up: $r_3/r_2$ 1.06, 10 to 20 vanes, bend (6-30) | 226 | 218 | 217 | 206 mm |
| Most compact values of both books: 1.05 and 23 vanes (C&R p. 437), bend radius = width (C&R p. 456) | none | 223 | 213 | 194 mm |
| The same without stall and choke | 190 | 190 | 190 | 191 mm |
| At 175 mm, most compact values, area ratio 1.2: $L$ of (6-27), flow along the vanes, limit 0.33 | 0.63 | 0.62 | 0.62 | 0.75 |

- **Inside 175 mm vanes by Aungier's rules do not even overlap.** There is no covered passage.
- **What sets the diameter:** behind wheels for a vaneless diffuser stall and choke (207 to 226 mm on their own), then loading (200 mm). Behind the wheel for vanes loading (202 mm). Divergence never does (185 to 187 mm).
- "None" means none up to 259 mm: the shorter gap raises the Mach number at the vanes, and choke and stall leave no room.
- **Most compact vanes at 175 mm:** to lead the flow through an area ratio of 1.2 they need twice the allowed loading. The flow does not follow them. With the deviation of (5-85) to (5-88), 19 vanes take out 8 % of the angular momentum, at $L$ 0.34 to 0.36, $K+K_0$ 0.39 to 0.41 and 5 % choke margin instead of 10 %. Behind the wheel for vanes 23 vanes take out 18 to 30 %, but at $L$ 0.64 to 0.79.
- **The axial rows would then be the diffuser:** 58 to 59° of swirl at Mach 0.58 ahead of them. His model still gives 3.29 to 3.37 at station 6 (wheel for vanes 3.46 to 3.50), as much as with the large system. C&R start from 50° (p. 459) and call much turning at high Mach number a very difficult duty (p. 399). I have no checked model for axial rows with that duty, so these numbers show only that pressure ratio is not the obstacle.
- **I relaxed no limit.** Above the loading limit he saw an abrupt deterioration (p. 93). The scans behind this table show what the limits allow. They select no design.

![Meridional sections](figures/23_meridional.png)

*To scale, 64°/+8°. (a) As sized now. (b) Crossover estimate of section 7.*

## 6. The real envelope

175 mm is the outside of the engine. The gas path is smaller by wall and clearance, and every millimetre of wall takes two in diameter.

| | Wheel, mm | Outside, mm | Ratio | Source |
|---|---|---|---|---|
| JetCat P500 | 127, provisional | 175 | 1.38 | your measurement; data sheet |
| JetCat P400 | 106 to 107 | 148 | 1.38 to 1.40 | de Leon (2022), Bauer (2020) \* |
| NASA HECC, gas path only | – | – | 1.45 | NASA/CR-2014-218114, TM-2015-218455 \* |
| Section 5, gas path only | 127 | 194 to 226 | 1.53 to 1.78 | [N] |

- **The ratio of the P400 supports your 127 mm**, and so does the work: $c_pT_{01}(PR^{(\gamma-1)/\gamma}-1)/U_2^2$ is 0.452 for the P500 (80 000 rpm, 3.6) and 0.446 to 0.455 for the P400 (98 000 rpm, 3.8) [N].
- **Real engines of this class are more compact than both books allow.** If 127 mm is right, the P500 does not follow these rules. JetCat speaks of a radial and an axial diffuser in its 2022 brochure \*. The smaller P200 has 17 radial and 34 axial vanes (Tikhonov et al. 2020) \*.

**Please measure on the engine:** (1) wheel diameter and exit width, (2) inner diameter of the casing at the diffuser, (3) radial vanes: inner and outer diameter, width, count, (4) axial vanes: inner and outer diameter, length, count, (5) axial length from the back of the wheel to the combustor. These five settle the layout. To analyse the real part with `exitGeometry([], 'Fixed', s)` I also need the vane angles at both ends, the vane thickness and the radius of the bend.

## 7. Crossover diffuser

One vane row that starts radially, follows the bend and ends axially.

**Evidence**
- Burger, van der Spuy and von Backström (2019) replaced a size-limited radial diffuser and axial deswirl row of an existing micro gas turbine by a compact crossover, designed with a mean-line code. 75 mm wheel, 18 vanes, $r_3/r_2$ 1.1, 30° of exit swirl, static pressure ratio 2.93 → 3.83 in CFD, 2.62 → 3.65 extrapolated from tests \*.
- van Eck et al. (2022, 2024) publish a MATLAB mean-line tool for mixed-flow wheels with crossover, mainly after Aungier (2000), corrected and compared with CFD.
- Kock (2017) designs a crossover for an engine of 600 N, the class of the P500.
- C&R mention vanes that run on through the bend for return channels, mainly in pumps (p. 458). They give no design method for it.
- **Weak point:** a narrower operating range. Choke and stall both start in the vanes (van Eck et al. 2023).

**Length it needs**, first estimate [N]: outer diameter 175 mm, $r_3=1.06\,r_2$, mean $b/R$ 0.8 in the bend (p. 193), flow angle linear along the path, $L\le\tfrac13$ and $2\theta_c\le11°$. Those two limits were found on **radial** vanes, their use here is an assumption.

| 64°/+8°, constant width | Area ratio | Mach number behind | Axial length with 15, 18, 20 vanes |
|---|---|---|---|
| 30° of swirl left | 2.10 | 0.28 | 36, 26, 22 mm |
| 20° left, limit of C&R p. 17 | 2.27 | 0.26 | 50, 38, 32 mm |
| 20° left, 25 % wider at the end | 2.82 | 0.21 | 80, 63, 55 mm |

**Mean-line model: possible, as an extension.** `vanedAnalysis.m` covers vanes between parallel radial walls, the only type he qualified (p. 89). Missing: camber and throat on a curved stream surface, the curvature loss (5-56) between the vanes, axial discharge. Changing width is in (5-74) already. Published test and CFD cases exist to check it against.

**Export**
- The vane is a set of sections $(r,\theta,z)$ with thickness, like the impeller blade. The exporter candidate (`1b405a6`, untouched) writes that form. A crossover needs its own hub and shroud curves and a converging check of the sections in the bend.
- **UNVERIFIED:** whether TurboGrid's automatic topology handles a vane from radial to axial. I found no statement of ANSYS. The published crossovers used NUMECA. One trial vane in your installed release answers it.

**Third way, short radial vanes and strong axial rows.** NASA's HECC stage works like that: $r_4/r_2$ 1.32, 20 + 20 splitter vanes, 60 axial vanes \*. Geometry and test data are public. It is the best test case for `exitAnalysis`. With 40 vanes inside 175 mm the model takes 28 to 34 % of the angular momentum out ahead of the bend and gives 3.28 to 3.35, but at $K+K_0$ 0.57 to 0.58. His stall limit is an average over ordinary vanes and may not hold for splitters.

## 8. Audit of the existing sizing

The formulas stand in the [README](../README.md), "Equations and their sources".

**Confirmed on the printed page.** (6-25) to (6-30), p. 122–123, with the readings that the README had marked as uncertain ($M_2^2/15$; $b_4\le b_6\le2b_4$; $R_{ch}=(b_6+b_4)/2$); the scan 10.5 to 7°, 2.4 to 1.4; (9-1) to (9-16), p. 170–174; (9-20) to (9-29), p. 178–181; (5-54), (5-56), p. 87. Saravanamuttoo (5.7), (5.29), (5.33) to (5.38); C&R (7.35), p. 244. The bend's entropy form equals (5-45), (5-46) without $dI_D/dm$ and with $B=0$ [D].

The headers of `radialAxialBend.m` and `vanedDiffuser.m` still call (5-45), (6-29), (6-30), (9-24) and the constants of (5-85) hard to read. I left the production files untouched, comments included.

**Departures.** Effect on the stage pressure ratio at 64°/+8°, one term at a time [N]:

| Existing sizing | Source | Effect |
|---|---|---|
| Rates vanes with the correlation of chapter 9 | he calls it superseded by chapter 5, p. 174 | 3.7 % too high, all terms together |
| No stall check | (5-64) to (5-66), p. 90–91 | sized beyond stall, 1.8 % |
| Throat estimated as $W_3-t$ | construct the vane, p. 182 | 9 % too narrow; the same geometry would look 2.2 % better |
| Incidence against the full annulus | area between the vanes, p. 177 | 1.1° |
| No friction or incidence term of its own for the vanes | (5-67) to (5-73), p. 92 | 3.7 % and 2.2 % |
| Deviation with camber in the middle, no incidence effect | (5-85) to (5-88), p. 94 | small |
| $r_3$ from the Mach number between the impeller blades, before the transition | (6-25) | 0.4 mm |
| Flow into the axial rows undisturbed by the bend | blockage (5-90), p. 95: 3.6 % | not in the new analysis either |
| Axial vanes as long as the passage is high: 82 + 118 vanes of 6.4 mm, 359 for 62°/+8° | real engines: 34 to 60 | chord Reynolds number $0.7$ to $1.0\cdot10^5$. Below $2\cdot10^5$ C&R treat blades as laminar, p. 308 |
| Choice of the candidate with the highest $p_{04}$; mixing behind the vanes at constant $p_4$ | the package's own | – |

**Misprints and gaps in the book**
- (5-15), (5-85), (5-103) print 0.02 for 0.002. Howell's rule has 0.1/50 (Saravanamuttoo (5.29)).
- (9-19) prints $\theta_C$ for $2\theta_C$.
- **Section 5.5 never prints how the blockage $B_4$ becomes a loss.** It announces the coefficient (p. 92–93) and lists none. Here: abrupt expansion as in (5-36) [I]. For our vanes this term is below 0.001 either way. Aungier (1990), ASME FED 101, 27–44, should have it. I have not seen that paper.

## 9. Equations of the new analysis

| Part | Equations |
|---|---|
| Gap | `vanelessDiffuser.m`, [22](22_Impeller_to_Diffuser_Interface.md), section 3 |
| Vane inlet, throat | mass flow through $A_3=b_3(2\pi r_3-zt_3/\sin\beta_3)$, p. 90, 177 [I]; $C_r=\sqrt{A_3\sin\beta_3/A_{th}}$, choke at $C_rA_{th}=\dot m/(\rho^*C^*)$ (5-62), p. 90 |
| Stall | $K=\frac{r_3}{h_{th}}\left(\frac{\cos\alpha_3}{\cos\alpha_{th}}-1\right)$, $\sin\alpha_{th}=A_{th}/A_3$, $K_0=\frac{M_3^2\sin^2\beta_3\cos\beta_3}{1-M_3^2\sin^2\beta_3}$, $K+K_0=0.39$ (5-64) to (5-66), p. 90–91 |
| Friction | $4c_f(\bar C/C_3)^2L_B/d_H/(2\delta/d_H)^{0.25}$, $2\delta/d_H=5.142\,c_fL_B/d_H\le1$ (5-67) to (5-69), p. 92; $c_f$ (5-1) to (5-6), p. 74–75; $\bar C$ as (5-33) [I] |
| Incidence | $C_3^*=C_{m3}/\sqrt{\sin\beta_3\sin\alpha_{th}}$; $0.8\left(\frac{C_3^*-C_{th}}{C_3}\right)^2+\left(\frac{zt_3}{2\pi r_3}\right)^2$; $0.8\left(\frac{C_3-C_3^*}{C_3}\right)^2$, beyond stall (5-73); (5-70) to (5-73), p. 92. Choking (5-32), p. 83 |
| Blockage | $2\theta_c$, $L$, $B_4=[K_1+K_2(\bar C_R^2-1)]L_B/w_4$ (5-74) to (5-80), p. 93; loss $[(\lambda-1)C_{m4}/C_3]^2$, $\lambda=1/(1-B_4)$ [I] |
| Wake | $C_{sep}=C_3/(1+2C_\theta)\ge C_4$, $[(C_{m,wake}-C_{m,mix})/C_3]^2$ (5-81) to (5-83), p. 93–94 |
| Discharge | $p_{t4}=p_{t3}-(p_{t3}-p_3)\sum\bar\omega$ (5-84); deviation (5-85) to (5-88), p. 94; $C_{m4}$ from the mass flow, p. 95 |
| Bend | `radialAxialBend.m`: (5-44) to (5-46) with $I_C$ (5-56), $B=0$, p. 86–87 |
| Axial rows | camber, deviation, least-loss and stall incidence, $D_{eq}$, loss: (5-13) to (5-21), p. 77–78. He prints them for inlet guide vanes as transformed axial-compressor methods [I] |
| Camber line, throat | (9-22), (9-26) to (9-29), p. 180–181; throat = shortest distance from a vane nose to the vane ahead, Fig. 5-10, p. 91 |

## 10. Verification

Code commit `9d82dec60536f83377d10672099cd957a64de369`, GNU Octave 8.4.0. **Not run in native MATLAB.**

| Check | Result | File |
|---|---|---|
| Independent Python, consistent gas | geometry $8\cdot10^{-9}$, vanes $7\cdot10^{-8}$, whole chain $1.3\cdot10^{-4}$. The last one is the first-order step of the existing bend: it halves with the step | `results/112` |
| `testStageAnalysis` | **55 of 55 pass** | `116` |
| Deliberate errors in copies | **19 of 19 noticed** | `117` |
| 18 measured vaned diffusers, Table 9-1 (p. 172) | see below | `114` |
| The four existing suites | as before: `runTests` 162 pass, 2 known throat failures, 1 skip; `testSourceForms` 49 pass, 1 `MISS`; `testInletChecks` 99 pass, 3 `MISS`; `testImpellerAnalysis` 34 pass | `118` to `121` |
| Production results against `894f464`; the seven baselines | 0 of 273 fields differ in any case; baselines unchanged byte for byte | `122` |

**The 18 diffusers** (Yoshinaga et al. 1980; Aungier 1988). He quotes a test uncertainty of 0.03 in pressure recovery.

| Method | Mean error | rms | Within 0.03 |
|---|---|---|---|
| Chapter 9, as in the package | +0.006 | 0.021 | 15 of 18, as in Fig. 9-6 |
| Section 5.5, new | +0.013 | 0.052 | 8 of 18 |
| – inside $L\le\tfrac13$, $2\theta_c\le11°$ | -0.008 | 0.046 | 5 of 11 |

- Chapter 9 was made from these data. Its agreement checks the programming only.
- Section 5.5 has no tie to the table and nothing was fitted. But the table omits size, width, thickness and incidence. I assumed them. Other assumptions shift the mean by -0.03 to +0.04.
- **So expect ±0.05 in vane recovery**, about ±2 % in stage pressure ratio. The step from 3.41 to 3.29 is twice that. The stall finding does not depend on the loss model.

## 11. Open points

**Uncertain**
- Vane model: last point above. Stall limit: an empirical average over many diffusers. Our stage ($\phi$ 0.126, tip Mach number 1.44) lies above his vaned test stage (0.095, 1.38, Fig. 5-19).
- Axial rows: Reynolds number, distortion by the bend, no metal thickness.
- Not run in native MATLAB. Command: `testStageAnalysis`.

**Corrections to the sizing that I propose and have not made:** constructed throat; stall check, and the incidence chosen between choke and stall; rating by section 5.5; (5-90) ahead of the axial rows; realistic axial vane counts.

**Your decisions**
1. **Measure the P500 diffuser first?** I recommend it. It decides between the layouts of section 7 and gives the first fixed geometry.
2. **Which architecture:** crossover, or short radial vanes with strong axial rows.
3. **When to size the wheel for vanes.** The ANSYS work on the present blade stays useful as a check of the method. The final blade will differ.

## Sources

Read by me: Aungier (2000) on the page images; Casey and Robinson (2021), doi:10.1017/9781108241663, and Saravanamuttoo et al., *Gas Turbine Theory*, 7th ed., in your project files.

Abstract or thesis text, **numbers marked \* came through an automatic reader; check them on the page before you quote them:**
- Burger, van der Spuy, von Backström (2019), Int. J. Turbo Jet-Engines 36(4), 347–357, doi:10.1515/tjj-2017-0021; Burger (2016), MEng thesis, Stellenbosch, hdl:10019.1/98634
- van Eck, van der Spuy, von Backström (2022), Int. J. Turbo Jet-Engines 40(s1), s207–s218, doi:10.1515/tjj-2022-0008; van Eck, van der Spuy, Gannon (2023), Aerotec. Missili Spazio 102, 219–231, doi:10.1007/s42496-023-00160-x; van Eck, van der Spuy (2024), Int. J. Turbo Jet-Engines 42(2), 317–330, doi:10.1515/tjj-2024-0016
- Kock (2017), MEng thesis, Stellenbosch, hdl:10019.1/100997
- Tikhonov, Borovkov, Tamm (2020), IOP Conf. Ser.: Mater. Sci. Eng. 986, 012052, doi:10.1088/1757-899X/986/1/012052
- de Leon (2022), AFIT-ENY-MS-22-M-286; Bauer (2020), AFIT-ENY-MS-20-M-254
- Medic et al. (2014), NASA/CR-2014-218114; NASA/TM-2015-218455

Not seen: Aungier (1990), ASME FED 101, 27–44; Aungier (1988), ASME FED 69, 27–34; Yoshinaga et al. (1980), J. Fluids Eng. 102, 486–493, doi:10.1115/1.3240730.
