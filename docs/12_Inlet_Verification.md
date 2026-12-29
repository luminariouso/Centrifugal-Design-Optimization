# 12 Inlet verification: the angle that is requested and the angle that is built

| | |
|---|---|
| First round (27 December 2026) | started at `c85c6a1`, tested `2e936955fed01590087a0f667f405a37c20fd67f`, report `32388a8`. Outputs `verification/results/27` to `44` |
| Second round (28 December 2026) | started at `32388a8cde354462867003d3c94a63f8f66b84f9` (nothing had advanced on it), tested **`ffab1c54d8c8e7731f56dfdaaa5c1f5df9173e71`**, branch `dev/sprint1-thesis-baseline`. Outputs `45` to `60` |
| Results of the first round | still valid: 0 differing fields between `32388a8` and `ffab1c5` in seven cases [R 52] |
| Added after the tested revision | only `verification/inletStudy.m`, section `refine3fixed` [R 60], and documents |
| Five baseline files, package defaults | unchanged by this work. The defaults changed afterwards, see [13](13_Default_Migration_Plan.md): "default" below means the forms before that, now `sourceOptions('legacy')` |
| `main` | not touched by this work. It received one commit meanwhile: `75c366a`, `verifySprint1Native.m`. Not merged here. That script checks `c85c6a1` with two suites; for this branch use `verification/matlabEvidence.m` |

Scope: Schiff's example and the two JetCat modes. Angles are from **meridional**, incidence $i=\beta-\alpha'$, positive when the blade is less tangential than the flow.
Sources: **S** Schiff (2013), **A95** Aungier (1995) 95-GT-78, **CR** Casey & Robinson (2021). Labels: **[P]** published, **[D]** my derivation, **[H]** unpublished hypothesis, **[R]** numerical result with its file. *Reference procedure:* zero incidence means zero **requested** mean incidence.

## 1. Conclusion

1. **The blade that is built has 1.2 to 3.2° less incidence at the mean radius than the sizing requests** [R 32, 33]. The acceptance test looked at the requested angle only.
2. **The two D7 designs miss their own criterion.** With the built angle the left side is 0.546 against 0.585 (mode 1) and 0.625 against 0.650 (mode 3). They are no longer "accepted" but *exploratory*, and stay out of the ordinary ranking.
3. **Their throats are still open** (+3.2 %, +3.0 %). The criterion asks for spare area at the leading edge. It is not a choke test (section 2).
4. **With D7 off, JetCat chokes in every main case**, also when the *built* blade gets 0° incidence.
5. **D1 to D4 are not affected.** The gap exists with the old forms too (-2.30° with the defaults, `results/15`). It comes from how the sources size the inlet and build the blade.
6. **The efficiency model cannot tell a good incidence from a bad one.** It has no incidence loss. The tool therefore no longer ranks designs across incidence settings (section 8).

| JetCat, D1 to D4, D7 off | Mode 1, 80 000 rpm, 14 blades | Mode 3, PR 3.600, 13 blades |
|---|---|---|
| **Before:** 0° requested | built **-1.89°**, margin **-14.5 %** | built **-1.18°**, margin **-8.9 %** |
| **Experiment:** 0° built, inlet sized with the built angles | requested +2.22°, margin **-9.7 %** | requested +1.34°, margin **-6.6 %** |

| JetCat, D1 to D4 + D6, D7 on | Mode 1, 14 blades | Mode 3, 14 blades |
|---|---|---|
| Requested / built incidence | +5.83 / +3.06° | +5.17 / +3.29° |
| Criterion, requested angle | met | met |
| Criterion, built angle | **missed by 0.0397** | **missed by 0.0252** |
| Status before → now | accepted → **exploratory** | accepted → **exploratory** |

### Decisions

| Topic | Decision | Status |
|---|---|---|
| D1 to D4 | together, the **formulation of the thesis**: `sourceOptions('thesis')` | the package defaults since [13](13_Default_Migration_Plan.md), pull request under review |
| Zero incidence | zero requested mean incidence. Built hub, mean and shroud values are reported beside it | in force |
| Case C, built 0° | a labelled derivation, exploratory | kept; its remaining continuity error is in section 5 |
| D5 / $k$ | mixed out / 0.010, both uncertain (section 6) | kept |
| D6 | a sensitivity case. No alloy, process, tolerance or minimum blade thickness is chosen | kept, named in every report |
| D7 | **HYPOTHESIS**, off | kept off |
| Efficiency ranking across incidence settings | not possible: the model has no incidence loss | **blocked** in both lists (section 8) |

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

| Area / sonic area [R 27] | where, and how it is formed | Mode 1 | Mode 3 |
|---|---|---|---|
| what the criterion asks **[H]** | leading edge, **mean radius only**, isentropic, one stream tube **[D]** | 1.1715 (+17.15 %) | 1.1286 |
| requested angle | the same | 1.1715 | 1.1286 |
| built angle | the same | 1.0919 (**+9.19 %**) | 1.0847 |
| throat of the built blade | **whole passage**, hub to shroud, 3D blade surfaces | 1.0318 (**+3.18 %**) | 1.0301 |

The built blade misses the allowance at the mean radius and still passes the design flow.
**Do not subtract these numbers.** The first three are local estimates at one radius. The last one is an area integrated over the span, at another station and another blade speed. Their difference is neither a loss nor an area that went missing. None of them is an experimental choke point.

### Three throat ratios

All three use the same throat area $A_{th}$ (smallest distance between the blades, summed over the span) and the same sonic area $A^*$.

| Ratio, mode 1, 14 blades, D1 to D4 [R 46] | A | C | V **[H]** | + D6: A | C | H **[H]** | V **[H]** |
|---|---|---|---|---|---|---|---|
| geometric $A_{th}/A^*$ (CR 11.30-11.34) | 0.8547 | 0.9033 | **1.0227** | 0.9098 | 0.9609 | **1.0318** | 1.0943 |
| contracted, leading-edge area by the **sizing law** | 0.8385 | 0.8948 | 0.9961 | 0.9037 | 0.9591 | 1.0188 | 1.0888 |
| contracted, leading-edge area of the **built surface** | 0.8489 | 0.8948 | 0.9961 | 0.9088 | 0.9591 | 1.0284 | 1.0889 |

- **Contraction [P]:** $C_r=\sqrt x\le1-(x-1)^2$, $x=A_{LE}/A_{th}$, Aungier (2000) Eq. (5-31), p. 83. It is his correlation for the blockage of the throat. Here $x$ is 1.03 to 1.22 and the upper limit $1-(x-1)^2$ always decides.
- **Valid** when $0<x<2$ and the throat does not sit at the end of the search window. Both hold in every case above.
- **1.0** means sonic in that model. **1.1** is where Aungier's choking *loss* begins, Eq. (5-32), p. 83. It is an option (`opts.accept.choke = 'aungier'`).
- **Acceptance uses the geometric ratio only:** above 1 passes, as you decided. The contracted ratios are shown beside it.

![Requested and built incidence, and both sides of Eq. (12)](figures/12_inlet_angles.png)

*Mode 1, 80 000 rpm, 14 blades, D1 to D4. **Both panels use the D6 thickness assumption.*** **(a)** Requested and built incidence over the leading edge, with D7 on (requested +5.83°) and off (0°). Symbols mark the inlet mean radius. **(b)** Both sides of the **hypothetical** meridional form of Aungier (1995) Eq. (12), with $C_{m1}$ in place of the printed $W_1$. The vertical axis is dimensionless. The 13 points are runs with a manual incidence and **D7 off**. The requested angle meets the hypothetical bound at 5.83°, the built blade at 8.89°. With the printed $W_1$ the right side is about 1.17 and lies outside the plot. Script: `verification/plot_inlet.py`.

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

### The two terms of the requested incidence (corrected)

The first version of this section wrote $i(f)=i_h[1+f(k-1)]$. That is incomplete: it leaves out that the relative flow angle is **not** linear in radius. The code was right all along; the numerator in `endwallIncidence.m` contains the missing term. Only texts changed.

**[D]**, from S (2.20), p. 15, $i=\beta-\alpha'$, and S (3.54), p. 31. Angles in degrees from meridional, negative against rotation. $f=(r-r_h)/(r_s-r_h)$, $k=i_s/i_h$.

$$\beta_{req}(f)=(1-f)\,\beta_h+f\,\beta_s,\qquad \beta_h=\alpha'_h+i_h,\quad \beta_s=\alpha'_s+k\,i_h$$

$$i_{req}(f)=\beta_{req}(f)-\alpha'(f)=\underbrace{i_h\,[1+f(k-1)]}_{\text{endwall term}}+\underbrace{(1-f)\,\alpha'_h+f\,\alpha'_s-\alpha'(f)}_{\text{flow-angle term}}$$

- The **endwall term** interpolates the incidences at hub and shroud.
- The **flow-angle term** is the straight line between the end flow angles minus the real flow angle, $\alpha'(r)=\arctan[(C_{u1}-\omega r)/C_{m1}]$. It is zero at hub and shroud, and in between only if $\alpha'$ is straight.
- At the mean radius, $i_{req}=\bar i_1$. Solved for $i_h$ this is S (3.55). The coefficient of $i_h$ is $1+f(k-1)$, which is $1-\tfrac34f$ for $k=0.25$. For $k=4$, the prose, it would be $1+3f$. So the equation needs $i_s=0.25\,i_h$, and the discussion on p. 108 says the same. The prose is a slip.

**The built blade is a second, separate effect.** Take the tangent of the built surface and the same local flow angle:

$$i_{gen}(f)=i_{req}(f)+[\beta_{gen}(f)-\beta_{req}(f)]$$

| JetCat mode 1, 14 blades, mean radius [R 45, 50] | Endwall | Flow angle | **Requested** | Surface minus linear law | **Built** |
|---|---|---|---|---|---|
| D1 to D4, case A | -5.77556° | +5.77556° | **0.00000°** | -1.89262° | **-1.89262°** |
| D1 to D4 + D6, case H with D7 **[H]** | +0.33026° | +5.49501° | **+5.82527°** | -2.76093° | **+3.06434°** |
| *case A at $f=0.25$, away from the mean* | -9.09135° | +6.09521° | -2.99613° | -1.55153° | -4.54766° |

These are your reference values. Plain Python confirms the identity for all 11 stored designs within 1e-8° (`verification/check_terms.py`). Without the flow-angle term each of them would be wrong by 4.7 to 5.8° at the mean radius. `incidenceTerms.m` evaluates both terms at any radius and never divides by $i_h$.

**Why the hub is at -11° when 0° is requested.** The flow-angle term is +5.78° at the mean. To reach zero there, the endwall term must be -5.78°, hence $i_h=-11.19°$ and $i_s=-2.80°$.

### Continuity with the built angles

The inlet is sized so that the net annulus passes the flow. Metal blocks $Zt/\cos\beta$ per unit radius (S 3.56, p. 31), so a more tangential blade blocks more. $\rho_1C_{m1}A/\dot m-1$ at the original flow state, 14 blades [R 28, 29]:

| | total | slice discretisation | angle law |
|---|---|---|---|
| D1 to D4, 0° | **-1.09 %** | -0.21 % | **-0.88 %** |
| D1 to D4 + D6, 0° | -0.33 % | +0.05 % | -0.38 % |
| D1 to D4 + D6, D7 on | -0.32 % (5439.3 against 5456.9 mm²) | +0.04 % | -0.36 % |

With 16 times more slices the discretisation part falls to +0.003 %. The angle-law part does not move, because it is not a numerical error. For case C it is removed; what is left of its continuity error is in section 5.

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

**The origin stays visible.** Case F enters as a plain number, so it carries the text "D7 bound of case H, held fixed" (`opts.inlet.i1_basis`) into status, report, sweep, CSV and export note. A copied angle *without* a text that still sits on the bound (within about 0.01°) is held as exploratory until its origin is declared; that is a question, not a finding (section 8). A frozen value such as 8.98° no longer sits on a bound and gives only the notice "origin not declared". So the text is the only complete record.

**Sizing with the built angles** removes the angle-law part of the continuity error (-0.375 % → +0.0004 %) and puts $\bar r_1$ on the equal-area radius within 1 µm (15 µm before) with the D6 blade [R 29].

**Failures on purpose** [R 30]: three passes only, a target of 26°, and a flow angle of 40° (bound above 1). All three end as "not converged" with the reason.

## 5. Results

Common: 0.9 kg/s, 287 K, 94 598 Pa, $r_2=63.5$ mm; D5 mixed out; $k=0.010$. *Capacity* is the contracted ratio with the sizing law (section 2). Below 1 the flow does not pass *in Aungier's contraction model*. The efficiencies are raw values: **no order of merit between rows with different incidence** (section 6). Nothing is tuned.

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

- **Case V with D1 to D4 alone is a borderline case.** Its geometric ratio is 1.023, its contracted ratio 0.996. The gate passes it on the geometric ratio. See "Case V" below.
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

**Case C, 0° built: what is left of the continuity error** [R 48, 51, 60]. $\rho_1C_{m1}A_{built}/\dot m-1$, in percent:

| | base | fine | finest |
|---|---|---|---|
| Mode 1, D1 to D4, 14 blades | -0.216564 | -0.054379 | -0.013592 |
| *of which angle law* | +0.001185 | +0.000440 | +0.000132 |
| Mode 1, D1 to D4 + D6, 14 blades | +0.034411 | +0.008654 | +0.002166 |
| Mode 3, D1 to D4, 13 blades, at the speed and inlet angle of the base search [R 60] | -0.142772 | -0.035928 | -0.008994 |

It falls by a factor of 4 when the slices are 4 times finer: a first-order numerical error of the slice march, not a flaw of the derivation. A complete mode 3 search on the fine grid gives -0.035887 % [R 51].

**Case V, D1 to D4 without D6, mode 1, 14 blades** **[H]**, exploratory [R 48]. Unrounded:

| | base | fine | finest |
|---|---|---|---|
| requested / built incidence | 9.80170045 / 6.66691650° | 9.81977820 / 6.68442610° | 9.82438465 / 6.68885148° |
| geometric $A_{th}/A^*$ | 1.02270821 | 1.02299953 | 1.02353576 |
| $C_r$, sizing law | 0.97396766 | 0.97357743 | 0.97362479 |
| **contracted, sizing law** | **0.99608472** | **0.99596925** | **0.99653978** |
| **contracted, built surface** | **0.99613425** | **0.99599419** | **0.99656183** |

- **Resolution:** the contracted ratio moves by 0.0006 and stays below 1 on all three grids. Refining one grid parameter at a time gives 0.9952 to 0.9967.
- **Contraction model, a different question:** $C_r$ takes away 2.6 to 2.7 %. If $C_r$ were 0.4 % larger, the ratio would be above 1. Aungier gives no uncertainty for this correlation on p. 83, and I have not looked for one elsewhere. So the grid result is clear, but "below 1" is not a firm physical statement.

## 6. What the efficiencies cannot tell you

The loss model has **no incidence loss**. Mode 1, D1 to D4 + D6, 14 blades, D7 off, incidence typed in by hand [R 31]:

| requested / built | hub | margin | $\eta_p$ | status by the ordinary rules |
|---|---|---|---|---|
| 0 / -1.90° | -10.6° | -9.0 % | 0.82931 | chokes |
| +6 / +3.22 | +1.0 | +3.5 | 0.82924 | "accepted" |
| +12 / +8.53 | +12.6 | +14.6 | 0.82918 | "accepted" |

Twelve degrees of incidence cost 0.013 points of efficiency here. A real blade would lose far more at some point; how much, this model cannot say.
- **"Accepted" means only that the listed checks pass.** It is not advice to raise the incidence. I did not do so in any main case.
- **Efficiency is no order of merit between designs with different incidence.** Since this round the code gives none (section 8).
- Even against a fixed design, an efficiency from this model says nothing about whether its incidence is good.
- An optimiser would buy throat margin with incidence for free. An incidence-loss model must come first.

**Mixing and friction stay uncertain** (D5, D10; unchanged from [11](11_Solver_Verification.md), run again [R 36, 37]):
- Mixed out costs 0.15 points of $\eta_p$ in mode 1 with D4. Whether $\eta_I$ already contains it is not stated by Aungier.
- $k=0.010$ is provisional. Ten percent more $k$ costs 0.60 points:

| $k$ | 0.0053 | 0.0075 | **0.010** | 0.0105 | 0.025 |
|---|---|---|---|---|---|
| $\eta_p$, mode 1, D1 to D4 | 0.8625 | 0.8476 | **0.8319** | 0.8290 | 0.7568 |

**D6 is a sensitivity case, not a thickness choice.** Every report and CSV says so (`opts.geom.thickness_basis`). **[P]** blade thickness in the passage $0.03r_2$ at the hub and $0.01r_2$ at the shroud (CR p. 649, a stress example). **Assumption, not published:** half of it at the leading edge. The blade at the shroud is then 0.635 mm thick in the passage and 0.3175 mm at the leading edge. This is *blade* thickness, not a casing wall. Material, process, minimum finished thickness and tolerances are unspecified. **No structural, vibration or manufacturing approval is implied.**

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

**Passing the checks is not the same as being comparable.** Four words, four meanings:

| | Meaning | D7 design | manual +6° | 0° requested, open throat |
|---|---|---|---|---|
| `design.accept.ok` | the ordinary numerical and geometric checks pass. Ignores hypotheses | yes | yes | yes |
| `accepted` | `accept.ok`, and nothing unpublished or undeclared | **no** | yes | yes |
| `rankable` | `accepted`, and its efficiency may be compared | no | **no** by itself; yes in a study that keeps +6° fixed | yes |
| `rank_exploratory` | separate list of `sensitivityStudy` for exploratory points. It **is sorted by stage efficiency**, but only if the incidence setting is the same at every point | listed | - | - |

**Rule** (`efficiencyComparison.m`). If the incidence setting varies over a study, no point gets a ranking value and no best design is named, in either list. Setting means: which angle is prescribed, where the number came from, the inlet angle law, and the value within $10^{-6}$ degrees. All raw values stay.

| Study [R 47], mode 1, D1 to D4 + D6, 14 blades | raw $\eta_p$ | accepted | rank | exploratory list |
|---|---|---|---|---|
| incidence 0, +6, +12° | 0.82931, 0.82924, 0.82918 | -, yes, yes | **none** | none |
| the same with the copied D7 angle | | -, held, yes, yes | **none** | none |
| friction $k$ at 0° requested | 0.83578, 0.82931, 0.82303 | choked | comparable, none accepted | none |
| friction $k$ at +6° fixed | 0.83570, 0.82924, 0.82296 | yes, yes, yes | **1, 2, 3** | none |
| friction $k$, D7 on **[H]** | 0.83570, 0.82924, 0.82296 | exploratory | none | **1, 2, 3** |
| speed, D7 on **[H]**: incidence is solved, 5.15 to 5.83° | 0.83268, 0.83096, 0.82924 | exploratory | none | **none** |

**Origin of a manual incidence.** It is what you declare in `opts.inlet.i1_basis`, not what the number looks like.

| Input | Now | Before |
|---|---|---|
| 0°, no label | reference procedure | the same |
| +6° or +12°, no label | accepted, "origin not declared", not rankable by itself | accepted **and ranked** |
| copied D7 angle, no label | held as exploratory, **asks for the origin**. Not called D7: the closeness may be chance | called a hypothesis from the closeness alone |
| copied D7 angle, named | exploratory, basis shown | the same |
| the same number, `'independent'` | accepted, with a notice | accepted and ranked |

**What travels with every point** in `sweep`, `sensitivityStudy`, the report and the CSV: raw efficiencies and PR, blade count, $BL$, requested and built incidence at hub, mean and shroud, the three throat ratios with their validity, origin of the incidence, thickness basis, warnings by name, and the restriction with its reason.

**Old results** in `results/14`, `21`, `22` stay identifiable: `labelBefore` returns the word they used.

**Baseline comparison** (first round). Before, a NaN passed (`NaN > tol` is false), a missing case or field was skipped, and `runTests` wrote a missing baseline by itself. Now each of these is a failure, on either side (`compareReference.m`, `loadReference.m`). Two frozen files are compared in part, as always; the fields are listed in `runTests.m` as named exceptions. Nothing is written without `'Update', true`.

## 9. Decision on D1 to D4

**D1 to D4 together are the formulation of the thesis.** They became the package defaults in a later step, with its own evidence and pull request: [13](13_Default_Migration_Plan.md).

| For | Against, or open |
|---|---|
| They are the published equations ([11](11_Solver_Verification.md)) | |
| All suites gave the expected result in native MATLAB R2026b, as reported by the user [R 61] | the commit that ran is unknown (section 11) |
| They reproduce Schiff's example; the package forms miss the tip width by 16.5 % | It is one example, and program output |
| The incidence gap does not depend on them: -2.30° with the defaults, -1.89° with D1 to D4 | |
| Independent Python agrees within 0.15 points of margin [R 43] | It shares my reading of the sources |

**Kept apart:** the Schiff reproduction (his pressure relation, no size correction, section 7) and the ordinary JetCat settings.

**Zero incidence** is zero *requested* mean incidence. That is the published procedure, and Schiff's inlet stays reproducible. The built blade then has -1.2 to -1.9° at the mean in the main cases, and every report shows it. Case C (0° built) stays a labelled derivation.

## 10. Equation to code

| Relation | Source | Code |
|---|---|---|
| blade angle linear in radius | S (3.54), p. 31 | `iterateInletSizing.m`, `AngleLaw = 'linear'` |
| definition $i=\beta-\alpha'$ | S (2.20), p. 15 | everywhere |
| hub and shroud incidence, ratio 0.25 | S (3.55), p. 31, p. 108; A95 p. 4 | `endwallIncidence.m` |
| endwall and flow-angle term | [D] section 3, from S (2.20), (3.54) | `incidenceTerms.m` |
| net inlet area with metal | S (3.56), p. 31 | `iterateInletSizing.m` |
| angle of a straight-line blade | [D] section 3 | `leadingEdgeIncidence.m`, `le.station.formula`; sizing: `ruledAngle` in `iterateInletSizing.m` |
| built angle, continuity split, equal-area radius | [D] | `leadingEdgeIncidence.m`, `le.station.beta_real`, `le.continuity` |
| Eq. (12), both readings, both angles | A95 (12), p. 4; second reading [H] | `incidenceLimit.m`, `L.check` |
| geometric throat ratio | CR (11.30)-(11.34) | `impellerThroat.m`, `margin_geo` |
| contraction, choking loss onset | Aungier (2000) (5-31), (5-32), p. 83 | `impellerThroat.m`, `CrRatio`; three ratios: `throatRatios` in `meanlineSolve.m` |
| comparison rule, origin of the incidence | rule of this project | `efficiencyComparison.m`, `incidenceSetting.m` |
| experiment | [D] section 3 | `impellerChain.m`, `convergeExperiment` |
| status and ranking | rule of this project | `designStatus.m`, `sweep.m`, `sensitivityStudy.m`, `meanlineReport.m`, export in `meanlineSolve.m` |

## 11. Tests

| Suite, full default options, no baseline update | Before, `32388a8` [R 53, 54, 55] | After, `ffab1c5` [R 56, 57, 58] |
|---|---|---|
| `runTests` | 154 pass, **2 fail**, 1 skip | 154 pass, **2 fail**, 1 skip. Every line the same |
| `testSourceForms` | 39 pass, 0 fail, 1 `MISS` | 39 pass, 0 fail, 1 `MISS`. Every line the same |
| `testInletChecks` | 52 pass, 0 fail, 3 `MISS` | **87 pass**, 0 fail, 3 `MISS` |

Environment: GNU Octave 8.4.0, Linux x86-64. Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1.

| Other check | Result |
|---|---|
| exact numerical agreement (`==`) of `32388a8` with `ffab1c5`, defaults and D1 to D7, modes 1 and 3 | 273 fields in each of 7 cases, none differs [R 52] |
| `independent_inlet.py`, 11 designs, one simultaneous root find each | incidence within 0.014°, margin 0.15 points, PR 0.00015. Final residuals at most 1e-12 [R 49] |
| SciPy warnings, kept and printed | one, in case U: "not making good progress" from the inner `fsolve` (asked for 1e-13). Its final residual is 1.1e-16 |
| `check_terms.py`, plain Python | 11 of 11 within 1e-8° [R 50] |
| `python3 -I checkPackage.py .` | no problems |
| **native MATLAB** R2026b Update 1, Windows, **user-reported** console output of 28 December 2026 [R 61] | `runTests` 155 pass, 2 fail, 0 skip; `testSourceForms` 39 pass, 1 `MISS`; `testInletChecks` 87 pass, 3 `MISS`. **ER-18 executed and passed.** The two failures are the known ones, no new one. Baseline files unchanged |
| revision of the MATLAB run | **unknown.** MATLAB did not find git, and test counts do not identify a revision. For a later comparison of that folder: `main` at `fba37e2` has 69 files, fingerprint 388288988. Such a comparison will be recorded separately |

**Failures.** The two failures of `runTests` are the known ones, in both columns: `DESIGN: flow passes geometric throat (margin > 0)` for the **JetCat** preset and the same for the **NASA** preset. Both choke with the package defaults. **No new failure.**

**Skipped** in Octave only: `ER-18 string-key test`, since Octave has no string class. In MATLAB it ran and passed, which is the 155th pass.

**Design findings (`MISS`), not failures.** The built blade misses the hypothetical bound: D7 without D6 (`testSourceForms`); the control without D7, D7 in mode 1 and D7 in mode 3 (`testInletChecks`).

**Expectations I changed in `testInletChecks`.** Each is marked with its date in the file.

| Case | Old expectation | New expectation |
|---|---|---|
| manual +12° | accepted **and rankable** | accepted, **not** rankable; the same for +6° |
| copied D7 angle, no label | called a hypothesis | held as exploratory, origin asked for |
| the same angle, declared independent | rankable | accepted, not rankable by itself |
| study over [5.83°, 12°] | rank = the +12° design | **no** best design, in either list |
| D7 design by itself | has an exploratory ranking value | none; its raw efficiency stays |

New are the two terms of the incidence with negative controls (17 tests), the comparison rule, the thickness basis, the throat ratios and one repaired defect.

**Repaired defect.** With D2 on, an inlet that cannot converge could stop the solver with an index error in `meanStreamline.m`. It is now reported as not converged. No converged result changes [R 52]. The dry run of [13](13_Default_Migration_Plan.md) found it.

- Injected into temporary copies and caught: NaN, Inf, -Inf, complex, vector, empty, text, missing field, missing case, missing file. The five real files are byte for byte unchanged.

**Reproduce**, from the repository root:

```
octave-cli --eval "runTests();"                      # the three suites, full defaults
octave-cli --eval "testSourceForms();"
octave-cli --eval "testInletChecks();"
python3 verification/check_terms.py                  # the two terms, 11 designs
cd verification
octave-cli --eval "inletStudy('identity')"           # section 3
octave-cli --eval "inletStudy('ratios')"             # section 2
octave-cli --eval "inletStudy('refine')"             # section 5, cases C and V; mode 3: 'refine3', 'refine3fixed'
octave-cli --eval "inletStudy('ranking')"            # section 8
python3 independent_inlet.py inlet_reference.json
python3 plot_inlet.py inlet_reference.json fig.png
```

In MATLAB:

```
cd verification
matlabEvidence
```

It writes the logs, the version, the commit, the four counts, the failures by name, the state of ER-18 and a list of all package files with SHA-256 to a fresh folder `verification/results/matlab_<time>`.

**Limits.** No measurement enters anywhere. The independent code shares my reading of the sources. In Python, mode 3 designs were solved at the speed the package found; the search for that speed was not repeated. The mean radius as the station of Eq. (12) is my assumption.
