# 11 Solver verification: Schiff example and JetCat cases

> **Update, 27 December 2026 ([12](12_Inlet_Verification.md)).** The two designs called "accepted, HYPOTHESIS" below met the D7 bound with the *requested* incidence only. Their generated blades do not meet it. They are now labelled *exploratory* and kept out of the ordinary ranking. Their own list, `rank_exploratory`, is sorted by efficiency only when all points share one incidence setting. All numbers below stand and are reproduced bit for bit; they belong to `f0912b5`.
>
> **Update, default migration ([13](13_Default_Migration_Plan.md)).** In this document "default" means the forms before that change, now `sourceOptions('legacy')`. D1 to D4 are the defaults since.

| | |
|---|---|
| Starting revision | `b5245578da4f523bac04d770485025bb4f9c6e5f` (audit) |
| Revision tested | `f0912b5e0879a0ccb118d6260d5ebfe8ad52b005` on `dev/sprint1-solver-verification` |
| Work in progress at the start | none: clean tree, no stash, no other branch ahead of the audit |
| `main`, stored baselines | unchanged |
| Outputs | `verification/results/12` to `26`; the first line of each file names the commit |

Angles are from **meridional**, backsweep negative, unless "tangent" is written. Sources: **S** Schiff (2013), **A95** Aungier (1995), 95-GT-78, **A** Aungier (2000), **JD** Johnston & Dean (1966), **CR** Casey & Robinson (2021).
Labels: **[P]** published relation, **[D]** my derivation, **[H]** provisional interpretation.

## 1. Results in short

1. **D1 to D4 reproduce Schiff's printed example.** 11 of 20 quantities agree to the printed digits, the other nine within 0.2 % (0.16° for the blade angle). The present defaults miss the tip width by +16.5 %, $W_2$ by -12.5 % and the blade angle by -4.3°.
2. **JetCat still chokes with D1 to D4.** Mode 1: -14.5 % margin at 14 blades. Mode 3: -8.9 % at 13 blades. The audit reported -12.0 % and -8.2 %. Those values contained errors of mine and are superseded (section 10).
3. **13 or 14 blades.** Mode 1 needs 14, because 13 blades exceed the loading limit (0.921 against 0.90). Mode 3 needs 13.
4. **The incidence gap is explained.** A blade made of straight lines averages the *tangents* of the hub and shroud angles; the inlet sizing averages the *angles*. No coding error.
5. **D5 cannot be proven either way.** Aungier does not say what his impeller efficiency contains. Schiff's wording leans towards the present default. With D4 the question is worth 0.15 points of efficiency.
6. **Among these cases only the D7 hypothesis opens the throat** (mode 1 +3.2 %, mode 3 +3.0 %). It is not published, and the generated blades miss its own bound ([12](12_Inlet_Verification.md)). It stays off.
7. **Nothing changed by default in this phase.** Every item below is a switch in `cfg.opts.source`. D1 to D4 became the defaults later ([13](13_Default_Migration_Plan.md)).

## 2. D1: shroud stations and mid-passage area

**Published [P].** Hub and shroud points of one blade element lie at the same fraction of meridional length (S p. 28, 33-34, App. B p. 131-133; A p. 131). The net annulus area, S (3.61) p. 34 = (C.8) p. 137:

$$dA=\Big(2\pi r-\frac{Z\,t}{\cos\beta}\Big)\cos\varepsilon\,d\chi$$

$\chi$ [m] runs along the quasi-normal from the hub, $r$ [m] and $\beta$ are local, $t$ [m] is blade thickness, $\varepsilon$ is the angle between the quasi-normal and the true normal (C.1 to C.6). $\beta$ is linear in $\chi$ (C.7). The area at mid passage is the mean of the two ends (S p. 34).

**What was wrong.** Points were spaced evenly in the rotated spline coordinate, so index 0.10 sat at 13.2 % of the shroud. The mid area was compared without blade metal.

**Code.** `clampedSpline3.m` (`'arcLength'`), `impellerGeometry.m` (`Stations`, `MidArea`). Position and tangent come from the same station, the tangent from the analytic spline slope.

**Approximations.**

- S re-spaces points along the chords of a polyline and calls it approximate. Here the arc length of the spline itself is integrated (Simpson). Spacing error 1.3e-8 of the length.
- S marches equal *areas*; here equal *widths* are summed. Same integral, second-order convergence (tested).
- Mid passage needs a hub angle, which depends on the rake, which depends on the contour. This loop is solved to 1e-10 rad.
- S neglects the blockage caused by blade lean (p. 25). So does this code.

| JetCat mode 1 | default | D1 |
|---|---|---|
| shroud length fraction at index 0.10 | 0.132 | 0.100 |
| net mid area, generated / target | 3234 / 3715 mm² | 3715 / 3715 mm² |
| throat margin | -33.6 % | -19.5 % |

## 3. D2: blade length

**Published [P].** The loading rule uses the mean streamline length of the blade that is built (S 3.33 p. 24, figs 3.5, 3.6, p. 35). App. C: the mean streamline halves the passage area (C.10, C.11, p. 137-139), and

$$L_B=\sum\frac{\sqrt{\Delta z^2+\Delta r^2}}{\cos\bar\beta}\qquad\text{(C.13 to C.15)}$$

**What was wrong.** $L_B=r_2=63.5$ mm was assumed. The default blade is 78.8 mm long.

**Code.** `meanStreamline.m`; loop in `impellerChain.m`, `convergeCount`.

**[H] Which area is halved.** S p. 137 speaks of equal increments without naming them; (C.11) uses the *passage* area. I use the passage area. In his example it gives 122.59 mm, the annulus area 121.66 mm, and he prints 122.71 mm.

**Limit.** App. C uses the blade angle that is linear along the span. The same line on the real ruled surface is 4.4 % longer for JetCat (78.3 against 75.1 mm) and 0.1 % longer in S's example. This matters for the blade count, section 7.

| JetCat mode 1 | default | D2 alone |
|---|---|---|
| $L_B$ used / generated | 63.5 / 78.8 mm | 78.5 / 78.5 mm |
| $Z$ | 17 | 14 |
| throat margin | -33.6 % | -25.8 % |

## 4. D3: relative velocity at the tip

**Published [P].** $W_2$ belongs to the tip triangle (S fig 3.5, p. 29): $W_2=\sqrt{C_{m2}^2+(U_2-C_{\theta2})^2}$ [m/s].

**What was wrong.** $C_{m2}/\cos\beta_2$ assumes that the flow follows the blade. That contradicts the slip used in the same function.

**Evidence.** S prints $W_2=106.391$ m/s. His own printed values give 106.391 with the triangle and 88.10 along the blade.

**Code.** `impellerOuterLoop.m` (`W2Model`). Alone: $W_2$ 250.9 → 281.2 m/s, $Z$ 17 → 16, margin -33.6 → -31.1 %.

## 5. D4: tip distortion factor

**Published [P].** A95 (17) p. 5, tangent angles; with angles from meridional and no prewhirl it reads

$$I_B=\sigma\Big(1+\lambda\frac{C_{m2}}{U_2}\tan\beta_2\Big)$$

| Symbol | Meaning | Unit |
|---|---|---|
| $C_{m2}$ | **mean** meridional velocity on the net area $A_2$ (A 4-3, 6-20; S 3.53) | m/s |
| $\lambda C_{m2}$ | velocity of the **core** outside the blocked part | m/s |
| $\lambda=1/(1-B_2)$ | distortion factor; $B_2$ aerodynamic blockage (A 6-4, 6-5) | - |
| $\sigma$, $I_B$ | slip factor, blade work coefficient $C_{\theta2}/U_2$ | - |

**Exit area [D].** Mass flow is mean velocity times net area: $\dot m=\rho_2C_{m2}A_2$, so $A_2=\dot m/(\rho_2C_{m2})$ (the same as S 3.53). Written for the core, $\dot m=\rho_2(\lambda C_{m2})\,A_2(1-B_2)$, which is identical.

**Where each blockage enters.**

- *Aerodynamic blockage* enters the **work**. The core moves faster along the blade, so the blade needs less backsweep. It does not enter $A_2$.
- *Blade metal* enters the **width** only: $b_2=A_2/(2\pi r_2-Zt_{B2}/\cos\beta_2)$, S (3.60) p. 34.

S (3.28) p. 23 has $\lambda$ in the area and contradicts his own (3.53). His printed example follows (3.53): width 12.19 mm without $\lambda$, 14.10 mm with it, printed 12.21 mm.

**Code.** `impellerOuterLoop.m` (`TipDistortion`), selected with `opts.source.tipDistortion='work'`.

| JetCat mode 1, 14 blades, D1 to D3 on | $\lambda$ in area | $\lambda$ in work |
|---|---|---|
| $C_{m2}$ mean / core | 193.0 / 210.2 | 210.2 / 228.8 m/s |
| $\beta_2$ | -31.31° | -29.05° |
| $b_2$ | 6.10 mm | 5.59 mm |
| mass flow into the diffuser before the transition, relative to design | 1.216 | 1.114 (metal only) |

## 6. D5: diffuser transition and losses

The default `mixedOut` is retained. Both placements of $\lambda$ with both transitions, D1 to D3 on, $Z=14$ in all four:

| $\lambda$ in | transition | mixing loss, % of $p_{02}$ | points of $\eta_p$ | PR | $\eta_p$ | $\eta_s$ |
|---|---|---|---|---|---|---|
| area | mixed out | 0.73 | 0.42 | 4.3413 | 0.8340 | 0.7974 |
| area | $p_0$ held | 0 | 0 | 4.3730 | 0.8382 | 0.8022 |
| work | mixed out | 0.26 | 0.15 | 4.3254 | 0.8319 | 0.7949 |
| work | $p_0$ held | 0 | 0 | 4.3365 | 0.8334 | 0.7966 |

**Loss trace [D]**, impeller inlet to diffuser outlet, D1 to D4, mixed out (`lossTrace.m`). Steps are measured by entropy, $\Delta s/R=\frac{c_p}{R}\ln\frac{T_{0b}}{T_{0a}}-\ln\frac{p_{0b}}{p_{0a}}$, because entropy adds up and pressure losses do not. The sum closes on $1-\eta_p$ to 1e-16.

| Step | Points of $\eta_p$ | $p_0$ after | Inside $\eta_I$? |
|---|---|---|---|
| inlet | | 94.6 kPa | |
| parasitic work (A 6-8) | 2.58 | 525.6 | **No**, shown: $\eta_I=\mu_p/I_B$ is based on *blade* work (S 3.18, p. 21; his printed $p_{02}$ confirms it) |
| impeller internal, $\eta_I$ (A 6-9) | 5.29 | 478.9 | itself |
| size, Reynolds, clearance (CR) | 1.56 | 465.9 | **not known** whether A's data contained some clearance loss |
| tip transition, mixed out | 0.15 | 464.7 | **not known** |
| vaneless wall friction (S 6.34) | 7.23 | 409.2 | No: downstream of the impeller |
| **sum** | **16.81** | | |

**What the evidence shows.** A p. 114 says that $\lambda$, the parasitic work and the leakage were developed with his chapter 5 analysis. That analysis charges distortion (5-36) and wake mixing (5-39), p. 84, to the impeller. For $\eta_I$ he writes only that it has been correlated in the given form. **He does not say from what.** My audit claimed more than the page says (section 10).

S p. 21 describes $\eta_I$ as covering losses inside the flow passage. Read literally, mixing after the trailing edge is then *not* included, which supports `mixedOut`. This is Schiff's description, not Aungier's. On the same page he reports an objection by Japikse (1996) to combining a blockage factor with a fully mixed flow calculation. I have not read that source (**UNVERIFIED**).

So double counting is possible, and neither shown nor excluded.

*Missing evidence:* the data behind (6-9), or a test with total pressure measured both at the tip and after mixing.

**Check with JD (26), p. 55 [P]**, incompressible: $\Delta p_0=\tfrac12\rho C_m^2\big[(1-AR)/AR\big]^2$. $AR$ is jet area over annulus area, $C_m$ the mixed meridional velocity.

| Tip Mach number, $AR=0.898$ | code / JD (26) |
|---|---|
| 0.976 (design) | 2.49 |
| 0.493 | 1.26 |
| 0.198 | 1.03 |
| 0.049 | 0.993 |

The code tends to JD's result at low speed. The last 0.7 % comes from the package's rounded gas constants ($R/c_p$ is not exactly $(\gamma-1)/\gamma$); with consistent constants the test agrees within 0.5 %. At the design point JD (26) gives 0.10 % and the compressible balance 0.26 %. The compressible form is my extension **[D]**.

## 7. Blade count

**Published [P].** Blades are added until the loading is at or below the limit (S p. 106). Loading: $BL=2\Delta W/(W_1+W_2)\le0.9$, $\Delta W=4\pi r_2C_{\theta2}/(ZL_B)$ (S 3.32, 3.33, p. 24).

**Algorithm.** Each integer count gets its own converged inlet, tip and blade length. The smallest converged count within the limit wins, and the next lower count must have been tested. Failed counts stay in `design.bladeCount.candidates` with their reason and are never ranked.

| JetCat mode 1 | $Z$ | passes | residual | $L_B$ mm | $W_1$ / $W_2$ m/s | $BL$ | |
|---|---|---|---|---|---|---|---|
| D1 to D4 | 13 | 3 | 5e-11 m | 75.02 | 332.4 / 281.2 | **0.9207** | above 0.90 |
| | **14** | 3 | 7e-11 | 75.05 | 334.2 / 281.2 | 0.8521 | selected |
| | 16 | 4 | 3e-11 | 75.00 | 337.8 / 281.2 | 0.7417 | |
| + D6 | 13 | 3 | 3e-10 | 76.45 | 323.3 / 281.2 | **0.9171** | above 0.90 |
| | **14** | 3 | 5e-10 | 76.64 | 324.2 / 281.2 | 0.8482 | selected |

**Tests.**

| Question | Result |
|---|---|
| Starting values | $L_B$ from 0.6 to 1.8 $r_2$ and $Z$ from 7 to 30 give the same count and the same $L_B$ within 5e-10 m |
| Oscillation | none in any real case. Forced on purpose, it is detected, damped, and ends at the same answer |
| Exhaustion | forced in both loops. All counts are shown as FAILED, status "not converged", no ranking value |
| Loading from final values | recomputed from $W_1$, $W_2$, $L_B$ of the finished blade: equal to the reported $BL$ within 1e-7 |

**The count depends on the length definition.** Measured along the 3D surface (about 78 mm) the loading at 13 blades would be 0.88 to 0.89, and 13 would pass, as it did in the audit. App. C is the published method, so 14 stands, but the two are close.

**Contributions**, recomputed after convergence. Shapley average over all 64 combinations, all converged, mode 1:

| Cause | Throat margin, points | $\eta_p$, points | PR |
|---|---|---|---|
| D1, station spacing | +6.4 | +0.01 | +0.001 |
| D1, net mid area | +2.6 | 0.00 | 0.000 |
| D2, blade length | +4.1 | +0.01 | +0.001 |
| D3, $W_2$ | +1.5 | -0.02 | -0.001 |
| D4, distortion | -0.6 | -0.26 | -0.020 |
| D6, thickness | +10.6 | -0.19 | -0.014 |
| **Sum** | -33.6 → -9.0 % | 83.4 → 82.9 % | 4.340 → 4.305 |

The efficiency hardly moves because the loss model does not see these geometry changes.

## 8. Incidence and leading-edge metal

`leadingEdgeIncidence.m` takes the tangent of the generated 3D camber surface and compares it with the same local flow angle. $i=\beta-\alpha'$; positive means the blade is less tangential than the flow.

| JetCat mode 1 | hub, requested / realized | mean | shroud |
|---|---|---|---|
| default | -11.34 / -11.30° | 0.00 / **-2.30°** | -2.84 / -2.84° |
| D1 to D4 | -11.19 / -11.15 | 0.00 / **-1.89** | -2.80 / -2.81 |
| + D6 | -10.69 / -10.65 | 0.00 / **-1.90** | -2.67 / -2.68 |
| + D6 + D7 **[H]** | +0.64 / +0.67 | +5.83 / **+3.06** | +0.16 / +0.15 |

**Your case, +5.66° requested and +2.92° realized.** Two separate things are in it.

*The values.* My audit code sized the inlet with a uniform mean thickness of $0.010r_2$, but built the blade with 0.015 at the hub and 0.005 at the shroud. With the same metal in both places the pair becomes **+5.83° and +3.06°** (section 10). The MATLAB package never had this error.

*The gap* of -2.76° remains with consistent metal. It has three parts:

| Part | Effect |
|---|---|
| The straight-line blade averages tangents, S (3.54) p. 31 averages angles | -5.58° |
| Hub and shroud differ in length per station (74.7 against 48.3 mm) | +2.82° |
| Finite difference on the 101-point surface | -0.005° |

**Derivation [D].** Blade lines join equal fractions $\zeta$. With $s'=ds/d\zeta$ [m] at the leading edge and span fraction $f$:

$$\tan\beta(f)=\frac{(1-f)\,s'_h\tan\beta_{1h}+f\,s'_s\tan\beta_{1s}}{(1-f)\,s'_h+f\,s'_s}$$

It matches the extracted tangent within 0.01°. Hub and shroud are exact; only the span between them differs. The cause is the published method: S sizes the inlet with one angle law and builds the blade with another.

**Consequences.** The generated blade is more tangential at mid span, so its net inlet annulus is 0.3 to 1.6 % smaller than sized. To *realize* +5.83° the sizing must *request* +8.98°; the margin is then +9.2 % instead of +3.2 %. I did not change the angle law, because no source gives one for a ruled blade. This needs your decision (section 13).

**Metal in the package.** Blade thickness at the hub 1.270 / 1.270 mm and at the shroud 1.270 / 1.270 mm (sizing / blade); with D6 0.953 / 0.953 and 0.318 / 0.318 mm. Equal in every case. The acceptance gate now checks it, and a test confirms that a mismatch is caught.

## 9. D6, D7, D10

### D6 Blade thickness: sensitivity only

**[P]** blade thickness in the passage, $0.03r_2$ at the hub and $0.01r_2$ at the shroud (CR p. 649, an example in a stress chapter). **[H]** half of that at the leading edge: my assumption, CR gives no value there. JetCat mode 1, D1 to D4:

| Passage | Leading edge / passage | $Z$ | Margin |
|---|---|---|---|
| package, 0.04 / 0.04 | 0.5 | 14 | -14.5 % |
| CR, 0.03 / 0.01 | 1.00 | 13 | -5.1 % |
| CR | 0.75 | 14 | -6.6 % |
| CR | **0.50** (audit assumption) | 14 | -9.0 % |
| CR | 0.25 | 14 | -11.2 % |
| uniform 0.02 / 0.02 | 0.5 | 14 | -7.6 % |

The published passage values bring +5.5 points with my leading edge and +9.4 with a full-thickness one. **A thinner leading edge makes the margin worse**, because the inlet is sized around it and the blade then thickens before the throat. Doubling the assumed blend length to 20 % adds 1.2 points. The blend *shape* matters too: S p. 25 uses a linear ramp, the package's `tapered` law an elliptical one without a source, which costs 1.7 to 1.9 points (`results/26`). The assumed part matters as much as the published part.

**Checks required before this becomes a default:**

| Check | Why |
|---|---|
| Root stress with bending, by FEA | The simple force formula (CR 19.3, 19.6) gives 108 MPa in aluminium and 177 MPa in titanium, against proof stresses of 250 and 830 MPa at room temperature (CR table 19.1). CR p. 650 warns that lean adds bending and that the formula does not represent a real impeller |
| Material strength at temperature | tip total temperature is 475 K; the table is for room temperature |
| Disc and bore stress, spin test | CR p. 647: overspeed test at least 15 % above maximum speed |
| Blade vibration | thinner blades lower the natural frequencies; Campbell and Goodman diagrams (CR ch. 19) |
| Running shape | CR p. 652: centrifugal load twists the inducer tip and *reduces* the throat |
| Manufacture | the *blade* at the shroud is 0.635 mm thick in the passage and 0.3175 mm at the leading edge (not a casing wall). Ask the shop for its minimum thickness and tolerance; CR p. 253 notes that manufacture may force relatively thicker blades in very small machines. I found no published limit |

### D7 Incidence limit

**[P]** A95 (12) p. 4 = A (6-15) p. 117, tangent angles, exactly as printed: $\sin\beta_1\ge1.2\,W_1/a_1^{*\prime}$, with $W_1$ the relative and $a_1^{*\prime}$ the critical velocity [m/s].

| JetCat mode 1 | $W_1$ | $a_1^{*\prime}$ | printed bound on $\sin\beta_1$ | **[H]** bound with $C_{m1}$ | incidence [H] needs |
|---|---|---|---|---|---|
| default | 339.7 | 332.5 | 1.226, **unattainable** | 0.613 | +7.8° |
| D1 to D4 | 334.2 | 331.8 | 1.209, **unattainable** | 0.604 | +7.2° |
| + D6 | 324.2 | 330.6 | 1.177, **unattainable** | 0.588 | +6.1° |

A sine cannot exceed 1. The code reports the printed bound with `attainable = false` and never clips it. The input incidence (0°) stays the baseline.

**[H]** With the meridional velocity $C_{m1}$ in place of $W_1$ the bound can be met. This is my inference, off by default (`incidenceLimit='meridionalHypothesis'`). A design that uses it carries the word HYPOTHESIS in its status.

### D10 Diffuser friction

**[P]** $c_f=k\,(1.8\times10^5/Re)^{0.2}$, $Re=\rho Cb/\mu$ (S 6.34, 6.35, p. 82-83). $k=0.010$ is kept provisionally.

| $r/r_2$ | $Re$ | local $c_f$ | $M$ |
|---|---|---|---|
| 1.0 | 211 000 | 0.0097 | 0.98 |
| 1.2 | 162 000 | 0.0102 | 0.76 |
| 1.4 | 136 000 | 0.0106 | 0.60 |
| 1.8 | 98 600 | 0.0113 | 0.42 |

| $k$ | mean $c_f$ | PR | $\eta_p$ | change, points |
|---|---|---|---|---|
| 0.0053 | 0.0055 | 4.565 | 0.8625 | +3.06 |
| 0.0075 | 0.0079 | 4.446 | 0.8476 | +1.57 |
| **0.010** | **0.0106** | 4.325 | 0.8319 | |
| 0.0105 | 0.0111 | 4.303 | 0.8290 | -0.30 |
| 0.025 | 0.0273 | 3.790 | 0.7568 | -7.51 |

Ten percent more $k$ costs 0.60 points. The mean $c_f$ is slightly above the 0.005 to 0.01 that JD recommend (p. 59).

JD Fig 14 is kept **as printed** (`results/10`, `results/11`, [06 §5](06_Verification_and_Validation.md)). The suspected offset of its axis is a separate column there, an interpretation of mine. Nothing in the code uses either reading, and $k$ is not fitted to them.

## 10. Corrections of my audit

| Audit statement | Correct |
|---|---|
| "$\eta_I$ was correlated with the chapter 5 analysis (p. 114)", so mixing is "probably" counted twice | The page says this of $\lambda$, parasitic work and leakage, not of $\eta_I$. Not proven either way |
| Rounding $Z$ up has no source | S p. 106 describes it |
| Corrected mode 1 margins -12.0 / -5.9 / +5.4 % | -14.5 / -9.0 / +3.2 %, reasons below |
| Corrected "mode 3" margins, -8.2 / -2.7 / +5.3 % | They used the Sprint 1 speed and gave PR 3.58, not 3.600. Solved again: -8.9 / -5.1 / +3.0 % |
| Audit loop for $Z$ and $L_B$ | $Z$ floated inside the loop. One case jumped between 13 and 14 for all 60 passes, one stopped at $BL=0.9012$. Neither was reported |

**From the audit's mode 1 margins to the present ones**, one change at a time (`audit_reconciliation.py`, independent Python, `results/26`):

| Step | D1 to D4 | + D6 | + D6 + D7 **[H]** |
|---|---|---|---|
| Audit | -12.0 % (13) | -5.9 % (13) | +5.4 % (14) |
| (a) blockage with local angle and thickness, S (3.61); the audit used one mean angle | -12.9 (13) | -6.4 (13) | +4.9 (14) |
| (b) same metal in inlet sizing and blade | | -6.6 (13) | +5.0 (14), incidence 5.66 → 5.83° |
| (c) elliptical thickness ramp, as in the package; the audit used a linear one | | -8.3 (13) | +3.1 (14) |
| (d) $L_B$ along App. C's streamline; the audit used the mid-span line of the 3D surface | **-14.4 (14)** | **-9.0 (14)** | **+3.1 (14)** |

Blade count in brackets. Steps (a), (b) and (d) correct my audit. Step (c) is a choice, not a correction.

## 11. Schiff's example (figs 8.8, 8.9, p. 105-106)

Only the inputs of fig 8.8 are used; nothing is fitted. Difference = package minus printed. No size correction (S has none); $p_{02}$ by S (3.17) as printed.

| Quantity | Unit | Printed | D1 to D4 | Difference | Default |
|---|---|---|---|---|---|
| Flow coefficient | - | 0.0644928 | 0.0644928 | 0.000 % | 0.00 % |
| Inlet velocity | m/s | 68.2936 | 68.299 | +0.008 % | +0.01 % |
| Inlet relative velocity | m/s | 136.588 | 136.598 | +0.007 % | +0.01 % |
| Inlet width | m | 0.0335517 | 0.0335589 | +0.021 % | +0.02 % |
| **Tip width** | m | 0.0122069 | 0.0121859 | **-0.172 %** | **+16.48 %** |
| Tip total pressure | bar | 1.52861 | 1.52861 | 0.000 % | 0.00 % |
| Tip total temperature | K | 327.855 | 327.855 | 0.000 % | 0.00 % |
| Tip absolute / relative flow angle | ° | 65.6067 / -46.7541 | same | 0.000 | 0.00 |
| **Tip blade angle** | ° | -34.1733 | -34.3299 | **-0.157** | **-4.29** |
| Tip absolute velocity | m/s | 176.495 | 176.495 | 0.000 % | 0.00 % |
| **Tip relative velocity** | m/s | 106.391 | 106.391 | 0.000 % | **-12.50 %** |
| Tip speed | m/s | 238.237 | 238.237 | 0.000 % | 0.00 % |
| Slip factor | - | 0.888231 | 0.888386 | +0.017 % | +0.35 % |
| Impeller internal efficiency | - | 0.942247 | 0.942247 | 0.000 % | 0.00 % |
| Blades | - | 20 | 20 | 0 | 0 |
| Blade loading | - | 0.880673 | 0.881501 | +0.094 % | -0.14 % |
| **$b_2/L_B$** | - | 0.0994747 | 0.0994007 | -0.074 % | **+9.95 %** |
| **Mean streamline length** | m | 0.122714 | 0.122593 | -0.098 % | **+5.94 %** |
| Power | kW | 40.0543 | 40.0543 | 0.000 % | 0.00 % |

19 blades give a loading of 0.930, so 20 is the smallest count, as printed.

**Remaining differences.**

- *Blade angle and tip width.* The printed numbers disagree with each other: the printed slip factor needs -34.10°, the printed width needs -37.36°, and -34.17° is printed. **[H]** His program may have printed values from different iterations.
- *Shroud shape.* It differs by up to 1.1 mm normal to the contour (fig 8.10, read by eye, ±0.4 mm). S p. 34 uses a straight tip segment and end slopes "tuned for the specific design" without giving values. Not reproducible, not tuned.
- *Fig 8.11.* Incidence at hub and shroud: -2.3 / -0.57° printed, -2.31 / -0.58° here.
- *Grid.* 101 to 801 contour points change $L_B$ by 0.003 % and the tip width by less than 1e-6.

This verifies that the code carries out his method. It does not validate the method against a test.

## 12. JetCat, mode 1 and mode 3

Common: 0.9 kg/s, 287 K, 94 598 Pa, $r_2=63.5$ mm. PR is total to total, impeller inlet to diffuser outlet. **Geometric margin** $=A_{th}/A^*-1$. **Capacity** $=C_rA_{th}/A^*$ includes Aungier's contraction and should reach 1.1 (A 5-32, p. 83).

### Mode 1: 80 000 rpm. PR is an output, 20 % above the 3.6 target

| Case | $Z$ | $BL$ | $i$ mean, requested / realized | Margin | Capacity | PR | PR/3.6 - 1 | $\eta_p$ | $\eta_s$ | Warnings | Status |
|---|---|---|---|---|---|---|---|---|---|---|---|
| default | 17 | 0.864 | 0 / -2.30° | -33.6 % | 0.53 | 4.340 | +20.6 % | 0.834 | 0.797 | 6 | rejected: throat |
| D1 to D4 | 13 | **0.921** | 0 / -1.91 | -13.1 % | 0.86 | 4.323 | +20.1 % | 0.832 | 0.795 | 5 | rejected: loading, throat |
| | **14** | 0.852 | 0 / -1.89 | **-14.5 %** | 0.84 | 4.325 | +20.2 % | 0.832 | 0.795 | 5 | rejected: throat |
| + D6 | 13 | **0.917** | 0 / -1.91 | -8.3 % | 0.91 | 4.303 | +19.5 % | 0.829 | 0.792 | 4 | rejected: loading, throat |
| | **14** | 0.848 | 0 / -1.90 | **-9.0 %** | 0.90 | 4.305 | +19.6 % | 0.829 | 0.792 | 4 | rejected: throat |
| + D6 + D7 **[H]** | 13 | **0.941** | +5.74 / +2.97 | +3.6 % | 1.02 | 4.303 | +19.5 % | 0.829 | 0.792 | 3 | rejected: loading |
| | **14** | 0.871 | +5.83 / +3.06 | **+3.2 %** | 1.02 | 4.305 | +19.6 % | 0.829 | 0.792 | 3 | requested angle meets the bound, generated blade does not: exploratory, HYPOTHESIS |

### Mode 3: PR 3.600, solved from the start for each case

The search picks $\phi$, $r_2$ and the inlet angle, then trims the speed at fixed $r_2$. $r_2$ ends at its limit of 63.5 mm in every case. The search gives 73 897 rpm at $\phi=0.126$; the trim lowers it by 200 to 400 rpm in three solutions.

| Case | $Z$ | Speed rpm | PR/3.6 - 1 | $BL$ | $i$ mean, requested / realized | Margin | Capacity | $\eta_p$ | $\eta_s$ | Warnings | Status |
|---|---|---|---|---|---|---|---|---|---|---|---|
| default | 16 | 73 496 | -8e-7 | 0.884 | 0 / -1.83° | -23.1 % | 0.71 | 0.844 | 0.814 | 4 | rejected: throat |
| D1 to D4 | **13** | 73 576 | -6e-7 | 0.895 | 0 / -1.18 | **-8.9 %** | 0.90 | 0.842 | 0.812 | 4 | rejected: throat |
| | 14 | 73 560 | -6e-7 | 0.829 | 0 / -1.16 | -10.3 % | 0.89 | 0.842 | 0.812 | 4 | rejected: throat |
| + D6 | **13** | 73 697 | -2e-7 | 0.891 | 0 / -1.32 | **-5.1 %** | 0.95 | 0.840 | 0.809 | 4 | rejected: throat |
| | 14 | 73 684 | -3e-7 | 0.825 | 0 / -1.31 | -5.7 % | 0.94 | 0.840 | 0.809 | 4 | rejected: throat |
| + D6 + D7 **[H]** | 13 | 73 699 | -2e-7 | **0.908** | +5.07 / +3.19 | +3.4 % | 1.03 | 0.840 | 0.809 | 3 | rejected: loading |
| | **14** | 73 687 | -3e-7 | 0.840 | +5.17 / +3.29 | **+3.0 %** | 1.02 | 0.840 | 0.809 | 3 | requested angle meets the bound, generated blade does not: exploratory, HYPOTHESIS |

**One blade more costs 0.4 to 1.5 points of margin** and changes PR and efficiency by less than 0.1 %. Bold counts are the ones the loading limit selects.

### Speed adjustment only against the complete search

*Speed only*: inlet flow angle kept at mode 1's 60°, speed trimmed to PR 3.600. *Complete*: the inlet angle is also chosen, for the lowest shroud Mach number.

| Case | Speed only: rpm, $Z$, margin | Complete: rpm, angle, $Z$, margin |
|---|---|---|
| default | 73 494, 16, -29.4 % | 73 496, 54.1°, 16, -23.1 % |
| D1 to D4 | 73 571, 13, -11.6 % | 73 576, 54.2°, 13, -8.9 % |
| + D6 | 73 692, 13, -7.0 % | 73 697, 54.8°, 13, -5.1 % |
| + D6 + D7 **[H]** | 73 694, 13, +0.9 % | 73 687, 54.7°, 14, +3.0 % |

The speed is the same within 8 rpm. The better throat of mode 3 comes from the inlet angle (2 to 6 points) as well as from the lower speed.

### Finer resolution

Everything refined together: inlet slices, contour points, steps along the quasi-normal, span layers, diffuser steps. Base 40/101/40/21/400, fine 160/201/80/41/800, finest 640/401/160/81/1600.

| Throat margin | $Z$ | Base | Fine | Finest |
|---|---|---|---|---|
| Mode 1, D1 to D4 | 13 | -13.06 % | -12.90 | -12.86 |
| | 14 | -14.53 | -14.43 | -14.38 |
| Mode 1, + D6 | 13 | -8.34 | -8.22 | -8.22 |
| | 14 | -9.02 | -8.90 | -8.94 |
| Mode 1, + D6 + D7 **[H]** | 13 | +3.61 | +3.68 | +3.69 |
| | 14 | +3.18 | +3.19 | +3.19 |
| Mode 3, D1 to D4 | 13 | -8.91 | -8.83 | not run |
| | 14 | -10.29 | -10.19 | not run |
| Mode 3, + D6 | 13 | -5.14 | -5.03 | not run |
| | 14 | -5.74 | -5.69 | not run |
| Mode 3, + D6 + D7 **[H]** | 13 | +3.43 | +3.46 | not run |
| | 14 | +3.01 | +3.01 | not run |

The largest shift is 0.2 points. Loading changes by at most 0.0004, PR, efficiency and speed not in the printed digits. No blade count, status or acceptance changes.

## 13. Decisions for you

| # | Decision | Options | My recommendation and what follows |
|---|---|---|---|
| 1 | Make D1 to D4 the default? | all, some, none | **All four.** They are the cited method, and Schiff's example confirms them. A new default baseline is then needed; the old files stay. JetCat still chokes |
| 2 | D5 | mixed out, $p_0$ held | **Keep mixed out** as you asked. Cost if it is wrong: 0.15 points and 0.26 % PR with D4 |
| 3 | D6 | package, CR taper, your own | **Not yet.** I need: material, manufacturing process, minimum thickness. Then an FEA |
| 4 | D7 | off, hypothesis on | **Off.** A worked example or a later edition would settle it. The only designs here with an open throat depend on it |
| 5 | Requested or realized incidence | (a) keep the angle law, report both; (b) size the inlet with the angle the ruled blade really has | **(a) now.** (b) is consistent but it is my derivation, not a published method |
| 6 | D10 | keep 0.010, change | **Keep** until Japikse (1996), *Centrifugal Compressor Design and Performance*, is read |

## 14. What was run

| Test | Environment | Result |
|---|---|---|
| `runTests` (existing suite, untouched) | Octave 8.4.0 | 154 pass, **2 fail**, 1 skipped. The failures are the known ones: both presets choke. Skipped: string keys (ER-18), MATLAB only |
| Default designs against `b524557`, `==` without tolerance (JetCat, high-speed preset, tapered, vaned, mode 3) | Octave 8.4.0 | exact numerical agreement. The acceptance list has one item more (leading-edge metal) |
| `testSourceForms` (new) | Octave 8.4.0 | 36 pass, 0 fail |
| `solverVerification`, `schiffExample` | Octave 8.4.0 | all sections completed |
| `independent_sources.py`: other numerical methods, 9 designs (6 in mode 1, 2 in mode 3, Schiff) | Python 3 | agrees: largest difference 0.16 % (throat area), 0.19 points of margin, 0.003 % in PR |
| `audit_reconciliation.py` | Python 3 | reproduces the audit values and explains the difference |
| `checkPackage.py`: static check | Python 3 | no problems |
| **`runTests`, `testSourceForms`** | **MATLAB** | done on 28 December 2026 in R2026b with a later revision, as expected ([12](12_Inlet_Verification.md), section 11) |

**Not covered.**

- The independent Python shares my reading of the sources. It tests the solution, not the interpretation.
- No comparison with measurements in this phase. NASA work, splitters and optimisation are deferred; the existing NASA regression tests still run.
- The loops of the vaned diffuser still report no convergence flag ([05](05_Numerical_Methods.md)).
- S figs 8.10 and 8.11 were read by eye.

**One early failure.** Two new arc-length tests failed at first. The test interpolated against the axial coordinate, which does not work where the shroud turns radial. The test was corrected to the rotated coordinate, with the tolerances unchanged.

## 15. New regression baseline

`testReference_sourceForms.mat` is a **new** file, committed separately. The four existing files were unchanged and protected the defaults of that time. It holds JetCat mode 1 with D1 to D4 and with D6, and Schiff's example. It is regression, not validation.

| Quantity, JetCat mode 1 | default baseline | D1 to D4 | + D6 | Why it changed |
|---|---|---|---|---|
| $Z$ | 17 | 14 | 14 | real blade length (D2), real $W_2$ (D3) |
| $BL$ | 0.8642 | 0.8521 | 0.8482 | same; next integer below exceeds 0.90 |
| $L_B$ mm | 63.50 | 75.05 | 76.64 | App. C instead of $r_2$ |
| $\beta_2$ | -33.09° | -29.05° | -29.03° | fewer blades slip more (D2, D3); $\lambda$ in the work (D4) |
| $b_2$ mm | 6.286 | 5.588 | 5.288 | $\lambda$ out of the area (D4); less metal (D6) |
| $r_{1s}$ mm | 47.66 | 46.95 | 45.17 | less metal at the inlet |
| Throat margin | -33.60 % | -14.53 % | -9.02 % | section 7 |
| PR | 4.3399 | 4.3254 | 4.3054 | narrower diffuser, more wall friction |
| $\eta_p$ | 0.8338 | 0.8319 | 0.8293 | same |
