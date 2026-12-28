# 12 Inlet verification: the angle that is requested and the angle that is built

| | |
|---|---|
| Starting revision | `c85c6a19dd4be0e0dd7f2c0023906cb1949e9c99` (nothing had advanced on it) |
| Revision tested | `2e936955fed01590087a0f667f405a37c20fd67f`, branch `dev/sprint1-inlet-verification` |
| `main`, five baseline files, package defaults | unchanged |
| Outputs | `verification/results/27` to `44`; each names its commit and its command |

Scope: Schiff's example and the two JetCat modes. Angles are from **meridional**, incidence $i=\beta-\alpha'$, positive when the blade is less tangential than the flow.
Sources: **S** Schiff (2013), **A95** Aungier (1995) 95-GT-78, **CR** Casey & Robinson (2021). Labels: **[P]** published, **[D]** my derivation, **[H]** unpublished hypothesis, **[R]** numerical result with its file.

## 1. Conclusion

1. **The blade that is built has 1.2 to 3.2° less incidence at the mean radius than the sizing requests** [R 32, 33]. The acceptance test looked at the requested angle only.
2. **The two D7 designs miss their own criterion.** With the built angle the left side is 0.546 against 0.585 (mode 1) and 0.625 against 0.650 (mode 3). They are no longer "accepted" but *exploratory*, and cannot enter a ranking.
3. **Their throats are still open** (+3.2 %, +3.0 %). The criterion asks for spare area at the leading edge. It is not a choke test (section 2).
4. **With D7 off, JetCat chokes in every main case**, also when the *built* blade gets 0° incidence.
5. **D1 to D4 are not affected.** The gap exists with the old forms too (-2.30° with the defaults, `results/15`). It comes from how the sources size the inlet and build the blade.

| JetCat, D1 to D4, D7 off | Mode 1, 80 000 rpm, 14 blades | Mode 3, PR 3.600, 13 blades |
|---|---|---|
| **Before:** 0° requested | built **-1.89°**, margin **-14.5 %** | built **-1.18°**, margin **-8.9 %** |
| **Experiment:** 0° built, inlet sized with the built angles | requested +2.22°, margin **-9.7 %** | requested +1.34°, margin **-6.6 %** |

| JetCat, D1 to D4 + D6, D7 on | Mode 1, 14 blades | Mode 3, 14 blades |
|---|---|---|
| Requested / built incidence | +5.83 / +3.06° | +5.17 / +3.29° |
| Criterion, requested angle | met | met |
| Criterion, built angle | **missed by 0.0397** | **missed by 0.0252** |
| Status before → now | accepted → **exploratory, not ranked** | accepted → **exploratory, not ranked** |

**Recommendation on D1 to D4:** promote all four, after `runTests`, `testSourceForms` and `testInletChecks` have run once in native MATLAB (section 9).

## 2. The discrepancy (reproduced before any change)

**[P]** A95 Eq. (12), p. 4, as printed, angles from tangent: $\sin\beta_1\ge1.2\,W_1/a_1^{*\prime}$. Nomenclature, p. 1-2: $W$ relative velocity, $a$ sound speed, $*$ sonic condition, $'$ relative frame, subscript 1 impeller blade inlet.
**[H] D7** replaces $W_1$ by the meridional $C_{m1}$. The paper defines a separate subscript $m$ for "meridional component" and does not use it here. That speaks against my reading.
In this package $\sin\beta_1$ (tangent) is $\cos\beta_1$ (meridional). Station: inlet mean radius, my assumption, since the paper names none.

| 14 blades, D1 to D4 + D6 [R 27] | right side | requested: left, residual | built: left, residual |
|---|---|---|---|
| Mode 1, printed ($W_1$) | **1.1706** | 0.5853, -0.585, no | 0.5456, -0.625, no |
| Mode 1, D7 ($C_{m1}$) **[H]** | 0.58532 | 0.58532, -6e-14, **yes** | 0.54558, **-0.03973, no** |
| Mode 3, printed | **1.1230** | 0.6498, -0.473, no | 0.6245, -0.498, no |
| Mode 3, D7 **[H]** | 0.64979 | 0.64979, -4e-14, **yes** | 0.62454, **-0.02525, no** |

These are the numbers of your check. The printed right side exceeds 1, so no angle can meet it. It stays visible.

**Which angle does what.**

| Angle | Origin | Used for |
|---|---|---|
| requested | an **input** (0° by default); with D7 on, raised until the bound is met | sizing the inlet; until now, the D7 check |
| built (generated) | **tangent of the finished 3D surface** at the mean radius | throat area and margin; now also the D7 check |
| acceptance | no incidence rule applies when D7 is off | the geometric margin, loading, convergence |

**Why a positive margin can go with a missed criterion.** They ask different questions at different places.
- The *criterion* looks at the leading edge at one radius. Written as area **[D]**, it wants the flow area there to be $1.2\rho^*/\rho_1$ times the sonic area.
- The *margin* looks at the narrowest passage over the whole span and needs only more than 1.

| Area / sonic area [R 27] | Mode 1 | Mode 3 |
|---|---|---|
| what the criterion asks at the leading edge | 1.171 | 1.129 |
| leading edge, requested angle | 1.171 | 1.129 |
| leading edge, built angle | 1.092 | 1.085 |
| throat of the built blade | **1.032** | **1.030** |

So the built blade has 9 % spare area at the leading edge instead of the 17 % asked for, and 3 % is left at the throat. It misses the allowance and still passes the design flow.
This is a calculation with one stream tube and no losses. It is **not** an experimental choke point.

![Requested and built incidence, and both sides of Eq. (12)](figures/12_inlet_angles.png)

Mode 1, 14 blades, D1 to D4 + D6. (a) Incidence over the leading edge; symbols mark the mean radius. (b) D7 off, the requested incidence is varied by hand. The requested angle reaches the hypothetical bound at 5.8°, the built blade at 8.9°. Script: `verification/plot_inlet.py`.

## 3. Schiff's inlet, the ruled blade, and the experiment

**[P]** Reference, unchanged and reproducible: blade angle linear in radius, S (3.54) p. 31. A95 p. 4 also calls the linear variation an assumption, reasonable for modest rake.
**[P]** Both sources build the blade from straight lines between hub and shroud (S p. 28, A95 p. 4).

**[D]** The two statements do not fit together exactly. A straight line between equal fractions $\zeta$ of hub and shroud gives, at span fraction $f$ of the leading edge,

$$\tan\beta(f)=\frac{(1-f)\tan\beta_{1h}+f\,q\,\tan\beta_{1s}}{(1-f)+f\,q},\qquad q=\frac{(ds/d\zeta)_{shroud}}{(ds/d\zeta)_{hub}}$$

It averages **slopes** ($\tan\beta$), weighted with the meridional length per station. S (3.54) averages **angles**. For JetCat $ds/d\zeta$ is 74.7 mm at the hub and 47 to 48 mm at the shroud, so $q\approx0.63$ to 0.65.

| Mode 1, 14 blades, D7 off [R 28] | gap at the mean | from slopes instead of angles | from unequal lengths |
|---|---|---|---|
| D1 to D4, 0° requested | **-1.89°** | -4.25 | +2.36 |
| D1 to D4, +8° requested | **-2.93°** | -6.31 | +3.38 |
| D1 to D4 + D6, 0° | **-1.90°** | -4.05 | +2.16 |

Imposed and built angles, D1 to D4, 0° requested. Other prescribed incidences (2, 4, 6, 8°) are in [R 28].

| Station | radius | flow | imposed (3.54) | built | incidence imposed / built |
|---|---|---|---|---|---|
| hub | 12.00 mm | -31.03° | -42.22° | -42.18° | -11.19 / -11.15° |
| mean | 34.55 | -60.00 | -60.00 | -61.89 | **0.00 / -1.89** |
| shroud | 46.95 | -66.98 | -69.78 | -69.79 | -2.80 / -2.81 |

**Hub and shroud incidence.** The ratio stays $i_{1s}=0.25\,i_{1h}$. S contradicts himself; the equation, his own discussion of fig. 8.11 and Aungier agree against the prose:

| Place | Says |
|---|---|
| S p. 31, prose, and p. 28 | hub incidence is a quarter of the shroud's |
| S (3.55), p. 31 | the denominator $1-\tfrac34 f$ follows only if the *shroud* has a quarter of the *hub* **[D]** |
| S p. 108, on fig. 8.11 | shroud incidence is a quarter of the hub's |
| A95 p. 4 | shroud incidence is a quarter of the hub's |

Derivation: with $i(f)=i_h[1+f(k-1)]$ and $k=i_s/i_h$, the denominator is $1+f(k-1)$. It equals $1-\tfrac34f$ for $k=0.25$; for $k=4$ it would be $1+3f$. So the prose is a slip. `endwallIncidence.m` carries this argument and checks at run time that the mean incidence comes out as requested.

### Continuity with the built angles

The inlet is sized so that the net annulus passes the flow. Metal blocks $Zt/\cos\beta$ per unit radius (S 3.56, p. 31), so a more tangential blade blocks more. $\rho_1C_{m1}A/\dot m-1$ at the original flow state, 14 blades [R 28, 29]:

| | total | slice discretisation | angle law |
|---|---|---|---|
| D1 to D4, 0° | **-1.09 %** | -0.21 % | **-0.88 %** |
| D1 to D4 + D6, 0° | -0.33 % | +0.05 % | -0.38 % |
| D1 to D4 + D6, D7 on | -0.32 % (5439.3 against 5456.9 mm²) | +0.04 % | -0.36 % |

With 16 times more slices the discretisation part falls to +0.003 %. The angle-law part does not move, because it is not a numerical error.

### Experiment: ask for the built angle

**[D] A derivation of this project, off by default** (`opts.experiment`). Designs that use it are exploratory. For each blade count, solved together:

| Unknown | Residual | Tolerance |
|---|---|---|
| requested mean incidence | target - built mean incidence | 1e-10 rad |
| slope ratio $q$ (only if the inlet is sized with the built angles) | $q$ of the blade - $q$ used | 1e-9 |
| blade length $L_B$ | length of the blade - length used | 1e-9 m |

$r_{1s}$ and $\bar r_1$ are solved again inside every pass, so continuity and the equal-area mean radius belong to the same state. Update by substitution, at most 40 passes; case V takes 10 (trace in [R 30]). Failure (limit reached, bound above 1, request beyond ±25°, geometry error) marks the count as not converged, with reason and last residuals. It is never selected or ranked.

**Case letters.** A: 0° requested. B: 0° built, inlet sized by Schiff. C: 0° built, inlet sized with the built angles. H: D7 on the requested angle. F: built angle = the number H requested, held **fixed**. U: built angle on the D7 bound of the **final** state. V: as U, inlet sized with the built angles. **H, F, U and V rest on D7 [H].**

## 4. Fixed and updated target

Mode 1, 14 blades, D1 to D4 + D6 [R 30]:

| | requested | built | bound at the final state | residual of the built blade | margin |
|---|---|---|---|---|---|
| H | +5.825° | +3.064° | 0.58532 | -0.0397 | +3.18 % |
| F, fixed target 5.825° | **+8.984** | +5.825 | 0.58414 | +0.0012 | +9.22 % |
| U, updated target | **+8.893** | +5.745 | 0.58417 | 0 (7e-11) | +9.05 % |
| V, updated, built angles in the sizing | **+8.949** | +5.788 | 0.58479 | 0 (6e-11) | +9.43 % |

The +8.98° of docs/11 (`solverVerification.m`, lines 89 to 94) is case F. It answers "what must I request to build 5.825°?". But 5.825° belonged to the flow state of H. The new inlet has another bound, so F overshoots slightly. U answers the consistent question.

**The origin stays visible.** Case F enters as a plain number, so it carries the text "D7 bound of case H, held fixed" (`opts.inlet.i1_basis`) into status, report, sweep, CSV and export note. A copied angle *without* a text is caught if it still sits on the bound (within about 0.01°). A frozen value such as 8.98° does not, so the text is the only complete record.

**Sizing with the built angles** removes the angle-law part of the continuity error (-0.375 % → +0.0004 %) and puts $\bar r_1$ on the equal-area radius within 1 µm (15 µm before) with the D6 blade [R 29].

**Failures on purpose** [R 30]: three passes only, a target of 26°, and a flow angle of 40° (bound above 1). All three end as "not converged" with the reason.

## 5. Results

Common: 0.9 kg/s, 287 K, 94 598 Pa, $r_2=63.5$ mm; D5 mixed out; $k=0.010$. *Capacity* is $C_rA_{th}/A^*$ with Aungier's contraction $C_r$; below 1 the flow does not pass. Nothing is tuned.

### Selected by the solver

**Mode 1, 80 000 rpm** [R 32]. PR is an output here, 20 % above 3.6 (D1 to D4) and 19.6 % (+ D6).

| Case | $Z$ | $BL$ | requested / built | margin | capacity | PR | $\eta_p$ | $\eta_s$ | warnings | status |
|---|---|---|---|---|---|---|---|---|---|---|
| **D1-D4** A | 14 | 0.852 | 0 / -1.89° | **-14.5 %** | 0.839 | 4.325 | 0.8319 | 0.7949 | 5 | chokes |
| B | 14 | 0.862 | +2.21 / 0 | -10.2 | 0.877 | 4.325 | 0.8319 | 0.7949 | 5 | chokes |
| C | 14 | 0.861 | +2.22 / 0 | **-9.7** | 0.895 | 4.325 | 0.8319 | 0.7949 | 5 | chokes |
| V **[H]** | 14 | 0.890 | +9.80 / +6.67 | +2.3 | 0.996 | 4.324 | 0.8318 | 0.7948 | 4 | exploratory |
| **+ D6** A | 14 | 0.848 | 0 / -1.90 | **-9.0** | 0.904 | 4.305 | 0.8293 | 0.7919 | 4 | chokes |
| C | 14 | 0.857 | +2.25 / 0 | **-3.9** | 0.959 | 4.305 | 0.8293 | 0.7918 | 4 | chokes |
| H **[H]** | 14 | 0.871 | +5.83 / +3.06 | +3.2 | 1.019 | 4.305 | 0.8292 | 0.7918 | 3 | exploratory |
| V **[H]** | 14 | 0.881 | +8.95 / +5.79 | +9.4 | 1.089 | 4.305 | 0.8292 | 0.7917 | 3 | exploratory |

**Mode 3, full search to stage total PR 3.600** [R 33]. Speed is an output. PR residual at most 7e-5 (tolerance 1e-4).

| Case | rpm | $Z$ | $BL$ | requested / built | margin | capacity | $\eta_p$ | $\eta_s$ | warnings | status |
|---|---|---|---|---|---|---|---|---|---|---|
| **D1-D4** A | 73 576 | 13 | 0.895 | 0 / -1.18° | **-8.9 %** | 0.904 | 0.8421 | 0.8119 | 4 | chokes |
| B | 73 579 | 13 | 0.900 | +1.38 / 0 | -6.8 | 0.924 | 0.8421 | 0.8118 | 4 | chokes |
| C | 73 579 | 13 | 0.899 | +1.34 / 0 | **-6.6** | 0.929 | 0.8421 | 0.8118 | 4 | chokes |
| **+ D6** A | 73 697 | 13 | 0.891 | 0 / -1.32 | **-5.1** | 0.946 | 0.8396 | 0.8089 | 4 | chokes |
| C | 73 698 | 13 | 0.896 | +1.51 / 0 | **-2.4** | 0.975 | 0.8396 | 0.8089 | 4 | chokes |
| H **[H]** | 73 687 | 14 | 0.840 | +5.17 / +3.29 | +3.0 | 1.023 | 0.8398 | 0.8092 | 3 | exploratory |
| F **[H]** | 73 687 | 14 | 0.845 | +7.32 / +5.17 | +6.5 | 1.056 | 0.8398 | 0.8091 | 3 | exploratory |
| U **[H]** | 73 688 | 14 | 0.845 | +7.14 / +5.05 | +6.1 | 1.052 | 0.8398 | 0.8091 | 3 | exploratory |
| V **[H]** | 73 688 | 14 | 0.845 | +7.20 / +5.12 | +6.3 | 1.059 | 0.8398 | 0.8091 | 3 | exploratory |

- **With D1 to D4 alone, even case V fails on capacity** (0.996 in mode 1): the contraction uses up its 2.3 % margin. The gate tests the geometric margin, as you decided, and shows the capacity beside it.
- **The built 0° case still chokes** in both modes, with and without D6. Asking for the built angle instead of the requested one (A to C) gives 4.9 to 5.1 points of margin in mode 1 and 2.3 to 2.8 in mode 3.
- The solver takes the smallest converged count with $BL\le0.9$. In mode 3 that is 13 without D7. More incidence raises $BL$ slightly, 13 then exceeds 0.9, and 14 is taken.
- **Warnings by name** [R 34]: tip Mach number $M_{u2}$ 1.44 to 1.57 (the package warns above 1.0, because Aungier's efficiency target has no Mach loss, CR 10.7.1), stage PR above 3.5, $r_{1h}/r_{1s}$ 0.26 to 0.28 (below 0.3), choked throat (cases A to C), and $r_{1s}/r_2=0.739$ in mode 1 with D1 to D4.

### Fixed counts, diagnostics only

$Z$ is forced; the solver would take the count in **bold**. 13 and 14 are full solutions, not a rescaled result [R 32, 33].

| Case | mode 1, 13: $BL$, margin | mode 1, **14**: $BL$, margin | mode 3, 13: $BL$, margin | mode 3, 14: $BL$, margin |
|---|---|---|---|---|
| D1-D4, A | 0.921, -13.1 % | **0.852, -14.5 %** | **0.895, -8.9 %** | 0.829, -10.3 % |
| D1-D4, C | 0.930, -7.9 | **0.861, -9.7** | **0.899, -6.6** | 0.832, -8.1 |
| + D6, A | 0.917, -8.3 | **0.848, -9.0** | **0.891, -5.1** | 0.825, -5.7 |
| + D6, C | 0.927, -3.3 | **0.857, -3.9** | **0.896, -2.4** | 0.829, -3.0 |
| + D6, H **[H]** | 0.941, +3.6 | **0.871, +3.2** | 0.908, +3.4 | **0.840, +3.0** |
| + D6, V **[H]** | 0.952, +9.9 | **0.881, +9.4** | 0.913, +6.7 | **0.845, +6.3** |

One blade less gives 0.4 to 1.8 points of margin and breaks the loading limit in every mode 1 case. The conclusion is the same for both counts.

### Finer grids

Inlet slices / contour points / steps across the passage / span layers / diffuser steps: base 40/101/40/21/400, fine 160/201/80/41/800, finest 640/401/160/81/1600 [R 39].

| Case | built incidence: base, fine, finest | margin: base, fine, finest |
|---|---|---|
| Mode 1, D1-D4, A | -1.893, -1.894, -1.895° | -14.53, -14.43, -14.38 % |
| Mode 1, D1-D4, C | 0 | -9.67, -9.50, -9.46 |
| Mode 1, + D6, A | -1.901, -1.898, -1.897 | -9.02, -8.90, -8.94 |
| Mode 1, + D6, H **[H]** | +3.064, +3.064, +3.064 | +3.18, +3.19, +3.19 |
| Mode 1, + D6, V **[H]** | +5.788, +5.785, +5.784 | +9.43, +9.45, +9.46 |
| Mode 3, D1-D4, A | -1.183, -1.182 | -8.91, -8.83 |
| Mode 3, D1-D4, C | 0 | -6.63, -6.52 |
| Mode 3, + D6, H **[H]** | +3.294, +3.294 | +3.01, +3.01 |

The largest change is 0.21 points of margin and 0.01° of built incidence. Blade counts, status and warnings do not change. Mode 3 was run on the fine grid only, not on the finest.

## 6. What the efficiencies cannot tell you

The loss model has **no incidence loss**. Mode 1, D1 to D4 + D6, 14 blades, D7 off, incidence typed in by hand [R 31]:

| requested / built | hub | margin | $\eta_p$ | status by the ordinary rules |
|---|---|---|---|---|
| 0 / -1.90° | -10.6° | -9.0 % | 0.82931 | chokes |
| +6 / +3.22 | +1.0 | +3.5 | 0.82924 | "accepted" |
| +12 / +8.53 | +12.6 | +14.6 | 0.82918 | "accepted" |

Twelve degrees of incidence cost 0.013 points of efficiency here. A real blade would lose far more at some point; how much, this model cannot say.
- **"Accepted" means only that the listed checks pass.** It is not advice to raise the incidence. I did not do so in any main case.
- Efficiency differences between A, B, C, H, F, U and V are meaningless as a ranking.
- An optimiser would buy throat margin with incidence for free. Do not run one before an incidence loss exists.

**Mixing and friction stay uncertain** (D5, D10; unchanged from [11](11_Solver_Verification.md), run again [R 36, 37]):
- Mixed out costs 0.15 points of $\eta_p$ in mode 1 with D4. Whether $\eta_I$ already contains it is not stated by Aungier.
- $k=0.010$ is provisional. Ten percent more $k$ costs 0.60 points:

| $k$ | 0.0053 | 0.0075 | **0.010** | 0.0105 | 0.025 |
|---|---|---|---|---|---|
| $\eta_p$, mode 1, D1 to D4 | 0.8625 | 0.8476 | **0.8319** | 0.8290 | 0.7568 |

**D6 is a sensitivity case.** **[P]** blade thickness in the passage $0.03r_2$ at the hub and $0.01r_2$ at the shroud (CR p. 649, a stress example). **Assumption, not published:** half of it at the leading edge. The blade at the shroud is then 0.635 mm thick in the passage and 0.3175 mm at the leading edge. This is *blade* thickness, not a casing wall. Material, process, minimum finished thickness and tolerances are unspecified. **No structural, vibration or manufacturing approval is implied.**

## 7. Schiff's example, settings labelled

Verification against a published calculation, **not** validation against a test. Inputs of S fig. 8.8, results of fig. 8.9 (p. 105-106) [R 35].

| Quantity | Printed | Reproduction, D1-D4 | Reproduction, package forms | Ordinary run, D1-D4 | Ordinary run, package forms |
|---|---|---|---|---|---|
| Pressure relation / size correction | | **S (3.17) / off** | **S (3.17) / off** | polytropic / **on** | polytropic / **on** |
| Tip width | 0.0122069 m | -0.17 % | +16.5 % | +0.06 % | +16.8 % |
| Tip blade angle | -34.17° | -0.16° | -4.29° | -0.15° | -4.29° |
| Tip relative velocity | 106.391 m/s | 0.00 % | -12.5 % | 0.00 % | -12.5 % |
| Tip total pressure | 1.52861 bar | 0.00 % | 0.00 % | **-0.23 %** | -0.25 % |
| Blades | 20 | 20 | 20 | 20 | 20 |
| Blade loading | 0.88067 | +0.09 % | -0.14 % | +0.12 % | -0.14 % |
| Mean streamline length | 0.122714 m | -0.10 % | +5.94 % | -0.12 % | +5.94 % |

Both reproduction columns share the thesis pressure relation and have the size correction off. The ordinary run uses the package's own clearance (0.2 mm) and roughness (1.6 µm), which are not Schiff's inputs. Its closer tip width is a coincidence of two opposite effects, not a better reproduction.

## 8. Status, ranking and baselines

**Five questions are now separate** (`designStatus.m`): convergence; geometric margin; incidence checks; what the design rests on (hypothesis, experiment); eligibility for ranking.

| Situation | Before | Now |
|---|---|---|
| passes everything, rests on D7 | "accepted", ranked, exported as accepted | "exploratory, rests on a HYPOTHESIS"; `rankable = false`; own list `rank_exploratory`; folder `EXPLORATORY_<name>` with the reasons |
| D7 off, bound missed | not shown | shown, no effect on status |
| copied D7 angle | looked like any input | recognised or declared, see section 4 |
| old results in `results/14`, `21`, `22` | "accepted" | `labelBefore` returns the same word, so they stay identifiable |

**Baseline comparison.** Until now a NaN passed (`NaN > tol` is false), a missing case or field was skipped, and `runTests` wrote a missing baseline by itself. Now each of these is a failure, on either side (`compareReference.m`, `loadReference.m`). Two frozen files are compared in part, as always; the fields are listed in `runTests.m` as named exceptions. Nothing is written without `'Update', true`.

## 9. Decision on D1 to D4

**Promote all four together, after the native MATLAB run.**

| For | Against, or open |
|---|---|
| They are the published equations ([11](11_Solver_Verification.md)) | Native MATLAB is pending |
| They reproduce Schiff's example; the package forms miss the tip width by 16.5 % | It is one example, and program output |
| The incidence gap does not depend on them: -2.30° with the defaults, -1.89° with D1 to D4 | |
| Independent Python agrees within 0.15 points of margin [R 43] | It shares my reading of the sources |

**What follows:** a new default baseline, in a new file; blade counts, exit width and angles of all reports change; JetCat still chokes.

**Decide separately:** what "0° incidence" shall mean in the tool.

| Option | For | Against |
|---|---|---|
| **(a) requested, and report the built one (now)** | the published procedure; Schiff's inlet stays reproducible | the blade has -1.2 to -1.9° |
| (b) built, inlet sized with the built angles (case C) | what is asked is what is built; continuity closes | my derivation, no source |

I recommend (a) for the thesis baseline and (b) as a labelled variant. D5, D7 (off) and $k$ stay as they are.

## 10. Equation to code

| Relation | Source | Code |
|---|---|---|
| blade angle linear in radius | S (3.54), p. 31 | `iterateInletSizing.m`, `AngleLaw = 'linear'` |
| hub and shroud incidence, ratio 0.25 | S (3.55), p. 31, p. 108; A95 p. 4 | `endwallIncidence.m` |
| net inlet area with metal | S (3.56), p. 31 | `iterateInletSizing.m` |
| angle of a straight-line blade | [D] section 3 | `leadingEdgeIncidence.m`, `le.station.formula`; sizing: `ruledAngle` in `iterateInletSizing.m` |
| built angle, continuity split, equal-area radius | [D] | `leadingEdgeIncidence.m`, `le.station.beta_real`, `le.continuity` |
| Eq. (12), both readings, both angles | A95 (12), p. 4; second reading [H] | `incidenceLimit.m`, `L.check` |
| experiment | [D] section 3 | `impellerChain.m`, `convergeExperiment` |
| status and ranking | rule of this project | `designStatus.m`, `sweep.m`, `sensitivityStudy.m`, `meanlineReport.m`, export in `meanlineSolve.m` |

## 11. Tests

| Command | Environment | Result |
|---|---|---|
| `octave-cli --eval "runTests();"` | Octave 8.4.0 | **154 pass, 2 fail, 1 skip**, as before [R 40] |
| `octave-cli --eval "testSourceForms();"` | Octave 8.4.0 | 39 pass, 0 fail, 1 finding `MISS` [R 41] |
| `octave-cli --eval "testInletChecks();"` (new) | Octave 8.4.0 | 52 pass, 0 fail, 3 findings `MISS` [R 42] |
| `compareRevisions` (new): bit comparison with `c85c6a1`, defaults and D1 to D7, modes 1 and 3 | Octave 8.4.0 | 273 fields in each of 7 cases, none differs [R 44] |
| `python3 independent_inlet.py inlet_reference.json` (new) | Python 3.13 | 11 designs (9 of mode 1, 2 of mode 3), each solved in one simultaneous root find: incidence within 0.014°, margin 0.15 points, PR 0.00015 [R 43] |
| `python3 -I checkPackage.py .` | Python 3.13 | no problems |
| **all three suites** | **native MATLAB** | **PENDING, not available here** |

- The two failures of `runTests` are the original ones: both presets choke, and their inputs and criteria have not changed. The skipped test needs MATLAB strings.
- `MISS` means that a built blade misses the hypothetical bound: three D7 designs and the control without D7. It is a finding about the design, not about the code, so it is printed and not counted as a failure.
- Injected into temporary copies and caught: NaN, Inf, -Inf, complex, vector, empty, text, missing field, missing case, missing file. The five real files are byte for byte unchanged.

**Reproduce** (from the repository root; a study is `inletStudy('<name>')`):

```
octave-cli --eval "addpath('verification'); inletStudy('reproduce')"
octave-cli --eval "addpath('verification'); inletStudy('mode1', 'mode1.txt')"
octave-cli --eval "addpath('verification'); schiffExample()"
cd verification && octave-cli --eval "inletStudy('dump', 'inlet_reference.json')" && python3 independent_inlet.py inlet_reference.json
```

**Limits.** No measurement enters anywhere. The independent code shares my reading of the sources. In Python, mode 3 designs were solved at the speed the package found; the search for that speed was not repeated. The mean radius as the station of Eq. (12) is my assumption.
