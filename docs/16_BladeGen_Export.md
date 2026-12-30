# 16 BladeGen export: one camber surface, and a trailing edge at the exit radius

Branch `dev/bladegen-export-geometry`, from `894f464` (head of PR 3). Separate from PR 3, Sprint 2A and the ruled surfaces. 29 December 2026, revised 30 December after two independent reviews, of `73a7626` and of `a30400d`.

Every statement about geometry or ANSYS carries one of these labels:

| Label | Meaning |
|---|---|
| **[P]** | published requirement or statement, compressor literature |
| **[D]** | mathematical derivation, made here |
| **[N]** | number computed here, on generated geometry |
| **[ANSYS]** | instruction or definition in the official ANSYS documentation, with section and page |
| **[CHECK]** | assumption that nobody has verified yet; needs you, the program or a printed page |

A = Aungier (2000), scanned text layer. S = Schiff (2013).

## 1. Results

- **Your reviewer is right about the extension, and I was wrong.** The first version said that BladeEditor's *Blade Extension (%)* serves the trailing edge. It does not. It extends the surfaces towards hub and shroud, in per cent of the average hub-to-shroud distance [ANSYS]. **Do not enter 0.9 % there.** The advice is withdrawn.
- **Required extension, derived again:** the short flank ends 0.61 mm inside $r_2$. It needs **0.694 mm** more camber at constant blade angle, 0.89 % of the camber length [N].
- **Without the cut the exit differs from the design.** On $r_2$ only half the metal is left: 1.46 instead of 2.91 mm per blade, open exit area +5.7 %, blockage 5.1 instead of 10.2 % [N].
- **Yes, build it in MATLAB.** `'TrailingEdge','constantRadius'` writes flanks that both end at **63.500 mm**, all layers, within 5·10⁻⁶ mm [N]. It is optional; the default files and the solver are unchanged. **You approved this edge as the intended CFD geometry, pending the ANSYS check.**
- **The 4.68 µm between the two corners are real,** not rounding. Each flank was cut on its own, and the shroud contour still bends 0.6 mm before the exit. Reproduced twice (section 5.6).
- **Cure: run the sections on surfaces of revolution**, `'Sections','revolution'`. Both corners then share $r$ and $z$ exactly. Flanks, thickness and metal stay the same; only the lines along which they are sampled change. It also puts the hub and shroud section *on* the walls, which they missed by up to 0.42 mm.
- **The meanline file cannot hold it.** `.rtzt` has camber and thickness, no edges. BladeGen needs its own extension and cut, or the flanks go directly to TurboGrid (section 5.7).
- **Return check, second rewrite.** It measures the labelled corners, the metal and blockage on $r_2$, the reach of hub and shroud and the span coverage. It tells a missing label from a wrong one and compares both blades on the same 41 spans. All six faults of the review now give the right verdict (section 8).
- **5, 15 and 21 layers** are all in the workflow, each with its flank table.
- **BladeGen itself: still unverified.** I have no ANSYS here.

![Export before and after](figures/16_bladegen_export.png)

*JetCat mode 1, 80 000 rpm, D1 to D4, 14 blades. **(a)** Distance of the earlier export from the analysed blade; 75 % span nearly equals 25 %. **(b)** Leading-edge metal angle. **(c)** Smallest spacing of adjacent blades.*

## 2. The camber error, corrected in the first version

**The analysed surface** joins matching points of hub and shroud by straight lines in space, $\mathbf X(f,\zeta)=(1-f)\,\mathbf X_h(\zeta)+f\,\mathbf X_s(\zeta)$. Source: A section 7.4, (7-42), p. 145; S (4.40) to (4.43), p. 45-46 [P].

**The old exporter** blended $r$, $\theta$ and $z$ linearly in $f$. With $\Delta=\theta_s-\theta_h$, the straight line has
$$\tan(\theta-\theta_h)=\frac{f\,r_s\sin\Delta}{(1-f)\,r_h+f\,r_s\cos\Delta}\ \ne\ \tan(f\Delta).\qquad\text{[D]}$$
Here $\Delta$ reaches 10.49° [N]. Also, `meanlineSolve` never passed `opts.export.Nlayers` to the BladeGen file: it always had 5 layers.

| Mode 1 [N], `results/83` | 5 layers | 15 layers | 21 layers |
|---|---|---|---|
| Largest distance before | 1.4933 mm | 1.4933 mm | 1.4933 mm |
| after | 7·10⁻⁶ mm | 7·10⁻⁶ mm | 7·10⁻⁶ mm |
| Largest leading-edge angle error before | 5.6998° | 6.0987° | 6.0958° |
| after | 0.0003° | 0.0004° | 0.0004° |

**Your reviewer's audit utility** on the new files gives 6.861, 7.044 and 7.061·10⁻⁶ mm and 3.34, 4.46 and 3.95·10⁻⁴° for 5, 15 and 21 layers: his own table, digit for digit. On the old file it gives 5.6995°. I get 5.6998° from unrounded points; the file is rounded to eight decimals.

**What it did to the throat.** Rebuilt across the span, the old blend has 8.2 % less throat area than the analysed blade: 2187.9 against 2382.3 mm² [N]. Your reviewer finds 8.1 % with another method. A CFD run on that file would *plausibly* have choked earlier. That is an inference: it takes a flow comparison on both blades to show it [CHECK].

## 3. What changed in the code

| File | Change |
|---|---|
| `exportBladeGen.m` | points from `bladeSurface.m`; options `ThicknessAs` and `TrailingEdge`; second output `E` |
| **`bladeTrailingEdge.m`** | new: flanks that end at $r_2$ (section 5). The solver does not call it |
| `readRtzt.m`, `readProfileCurve.m` | new readers; stop on any count or value that does not fit |
| **`bladeFlankAt.m`** | new: the flanks of `bladeSurface.m` at any span fraction, digit for digit the same. The solver does not call it |
| `meanlineSolve.m`, `meanlineConfig.m` | pass `Nlayers`; new `opts.export.trailingEdge`, default `'normal'`, and `opts.export.sections`, default `'spanFraction'` |
| `verification/checkBladeGenReturn.m`, **`profileAgainstBlade.m`**, `rtztAgainstSurface.m`, `projectOnBlade.m` | return check (section 8) |
| `verification/bladeGenEvidence.m`, `exported_blade_check.py`, **`edge_station_check.py`** | the workflow (section 9) and its checks in Python |
| `testBladeGenExport.m` | 106 tests, about 5 minutes |

`bladeSurface.m` and every solver file are untouched. **Do not mix old and new `.rtzt` files.** Hub and shroud layers, wrap, thickness values, `.curve` and angle files are as before; only the inner layers moved.

## 4. Layers and thickness

**You decided:** *Normal to Camber Surface*; compare 5, 15 and 21 layers. The default stays 5 until the import shows what BladeGen does.

If a program interpolates $r,\theta,z$ between neighbouring layers [CHECK], the mode 1 blade changes like this [N], `results/84`:

| Layers | Camber off by, linear | Leading-edge angle, linear | Throat area, linear | Throat area, cubic |
|---|---|---|---|---|
| 5 | 0.20 mm | 1.34° | **-0.28 %** | -0.02 % |
| 15 | 0.02 mm | 0.17° | -0.02 % | 0.00 % |
| 21 | 0.01 mm | 0.09° | reference | reference |

With 5 layers and linear interpolation the error uses up the whole reserve of a sensitive design (section 7). **15 is my candidate**, subject to the import. The areas are taken on the 21 exported spans, so they say nothing about 21 layers.

**Thickness [ANSYS]**, sec. 9.1.5.5.7, p. 245:

| Type in BladeGen | Export with | |
|---|---|---|
| ***Normal to Camber Surface*** (your choice) | default, `'ThicknessAs','camberNormal'` | the package's values, A section 7.5, p. 145-146 [P] |
| *Normal to Meanline on Layer Surface*, the default of BladeGen | `'ThicknessAs','layerNormal'` | values times sec(lean), 1.000 to 1.048 [N] |

- **Correct it once, not twice.** BladeEditor applies the secant of the local lean itself for *Normal to Cambersurface* [ANSYS], p. 606-607. So send unscaled values.
- **[CHECK]** `N` in the file does not tell you which type BladeGen took. Section 9, step 3, shows it.

## 5. The trailing edge

![Trailing edge](figures/16_trailing_edge.png)

*Mode 1, mid span. **(a)** Section in the exit plane, true shape, since the exit is radial. **(b)** Arc of metal per blade over the radius.*

### 5.1 What is published [P]

- **A constant-radius trailing edge is usual practice**, A p. 146. With $\mathbf e_\theta$, (7-47):
$$t_\theta=\frac{t}{\mathbf T\cdot\mathbf e_\theta}\ \text{(7-48)},\qquad \theta_{p,s}=\theta\pm\frac{t_\theta}{2r}\ \text{(7-49)}.$$
- **The exit width counts on it.** S (3.60) takes $Z\,t_2/\cos\beta_2$ off the exit circumference. That is the metal on a cylinder $r=r_2$, not on a slanted end.
- **Nothing published gives an "extension".** It is a means to build the edge, not a design quantity.

### 5.2 Derivation [D]

The package puts $\pm t/2$ normal to the camber at every station, the last one included. The camber ends at $r_2$; the flanks end at
$$r=\sqrt{r_2^2+(t/2)^2\mp r_2\,t\sin|\beta_2|}\ \approx\ r_2\mp\tfrac t2\sin|\beta_2|.$$
To bring the short flank to $r_2$, the camber has to go on beyond $r_2$:

| Continuation | Length | Mode 1 [N] | 54.2°/0°, 13 blades | Mode 3 |
|---|---|---|---|---|
| first order | $\tfrac t2\tan\lvert\beta_2\rvert$ | 0.705 mm | | |
| straight tangent, exact | | 0.687 mm | | |
| **constant blade angle, exact** | along the camber | **0.694 mm** | 0.679 mm | 0.849 mm |
| Uncut corners | | 62.893 and 64.126 mm | 62.904 and 64.116 mm | 73.542 and 75.024 mm |

Mode 1: $t_2=2.54$ mm, $\beta_2=-29.05°$, $r_2=63.5$ mm. Mode 3 has $r_2=74.27$ mm.
**How the blade continues beyond $r_2$ is a choice of mine [CHECK]:** constant blade angle and thickness, meridional direction kept. The part beyond $r_2$ is cut away again. Between the variants the length differs by 0.02 mm.

### 5.3 Why 0.9 % was the wrong number for that control

| | Refers to | 0.9 % is | Needed |
|---|---|---|---|
| my percentage | camber length, 77.7 mm at mid span | 0.70 mm along the blade | 0.69 mm |
| BladeEditor, *Blade Extension (%)* [ANSYS] | average hub-to-shroud distance, 20.1 mm by my measure | 0.18 mm **across** the span | nothing to do with the trailing edge |

The default there is 2 %. It extends the surfaces so that they can be trimmed at the hub and shroud contours (section 6). Leave it at its default unless the trimming fails.

### 5.4 What the edge changes [N]

Mode 1, 14 blades. "Design" is the exit section that S (3.60) and the solver use.

| On $r_2=63.5$ mm | Design | **Cut at $r_2$** | Uncut |
|---|---|---|---|
| Metal per blade, arc | 2.905 mm | **2.906 mm** | 1.460 mm |
| Blockage by metal | 10.19 % | **10.20 %** | 5.12 % |
| Open exit area, metal only | 2002.2 mm² | **2002.2 mm²** | 2115.3 mm² (**+5.65 %**) |
| Largest radius | 63.500 mm | **63.500 mm** | 64.124 mm (+0.98 %) |
| Blade speed there, squared | | 0 | +1.98 % |
| Camber metal angle | -29.05° | -29.05° | -29.05° |
| Metal angle of the two flanks | | -30.04° and -28.04°, mean -29.04° | not defined on $r_2$ |
| Thickness normal to the camber | 2.54 mm | 2.54 mm | 2.54 mm |
| $C_{m2}$ from continuity | 210.2 m/s | 210.2 m/s | 199.0 m/s |
| Work coefficient $\sigma(1+\lambda C_{m2}\tan\beta_2/U_2)$ | 0.6490 | 0.6490 | 0.6598 (**+1.7 %**) |

- **Solver results do not move.** It has always used the design column. The cut makes the CAD agree with it.
- **The +1.7 % is an estimate [CHECK]:** one-dimensional, slip and tip distortion held, density held. It says how much work a CFD on the uncut blade could show for a reason of geometry alone.
- **Upstream nothing moves.** Up to the short corner the flanks are the same points, digit for digit. Throat and leading edge are unaffected.

### 5.5 Both flanks end at 63.5 mm

| Check | Result [N] |
|---|---|
| MATLAB, 21 layers, pressure and suction side | within 10⁻¹³ mm of $r_2$ |
| read back from the written profile file, 15 layers | within 4.7·10⁻⁶ mm |
| ends against (7-48), (7-49) | within 0.010 mm. The difference is second order in $t$: his formula puts both ends equally far from the camber, the true flanks do not |
| built a second time in Python from the camber end alone | within 0.0002 mm |
| the uncut blade | rejected, as it should be |

### 5.6 One axial and radial station for both corners

![Common station](figures/16_edge_station.png)

*Mode 1, 15 sections, cut at $r_2$. **(a)** Axial gap between the two corners of a section. **(b)** Hub and shroud section against the wall: at constant span fraction one flank runs beyond the wall, the other ends short of it.*

**Where the gap comes from** [N]. A cylinder fixes $r$, not $z$. The two flanks reach $r_2$ from different places of the camber. Axial distance from the exit of the shroud contour:

| Shroud section | Camber at | Contour there | Lean of the offset | Sum |
|---|---|---|---|---|
| pressure side, runs past $r_2$, cut back | 62.87 mm | -5.14 µm | +0.26 µm | -4.88 µm |
| suction side, too short, extended | 64.11 mm | -0.09 µm | 0 | -0.09 µm |
| **Gap** | | | | **4.79 µm** |

This is my Python calculation with continuous curves; your reviewer has 4.79 and 4.54 µm with two kinds of interpolation. The exported file has **4.68 µm**, since MATLAB takes tangents from differences of points. **So it is a geometric gap, known to about 0.1 µm. More decimals do not remove it.**

**What is published** [P]
- A p. 146, (7-49): both blade surfaces at *radius r* of the same meridional surface. A common station is part of his construction.
- A p. 144-145, section 7.4: a blade point on a stream surface is found by moving along the line element until it meets the surface. He uses the same procedure for the flanks on intermediate stream surfaces; there his flanks are ruled, ours are not.

**What I built** [D]. Let $\mathbf F(\zeta,a)$ be a finished flank with a free span parameter $a$, and $(r_m,z_m)(s)$ the meridional trace of the camber line of the section. For each station solve
$$r\big(\mathbf F(\zeta,a)\big)=r_m(s),\qquad z\big(\mathbf F(\zeta,a)\big)=z_m(s).$$
Every section then lies on one surface of revolution, and both flanks reach $r_2$ where the trace does. At hub and shroud that trace is the contour itself. $a$ leaves the span fraction by at most 0.0143, so near the walls the straight line elements go on a little past them. Upstream of the leading edge the trace goes on along its tangent, because one blunt corner lies there.

**Four ways compared** [N], shroud section:

| | Axial gap | Corners off the flanks | Metal per blade | Change of direction at the last point, pressure / suction | Hub and shroud section off the walls |
|---|---|---|---|---|---|
| Each flank cut on its own (reference file) | 4.68 µm | 0.03 µm | 2.9058 mm | 0.50° / 0.04° | 0.42 / 0.36 mm |
| Same $z$ written into both corners | 0 | 0.03 µm | 2.9058 mm | 0.32° / 0.08° | 0.42 / 0.36 mm |
| Corners placed by (7-49) | 0 | **6.2 µm** | 2.9056 mm | 1.16° / **4.50°** | 0.42 / 0.36 mm |
| **Sections of revolution** | **0** | 0.03 µm | 2.9058 mm | 0.52° / 0.09° | **below 0.001 mm** |

- **(7-49) alone makes a kink here.** It is exact for a flank whose offset is symmetric about the camber. These flanks end 0.006° of angle beside that.
- **Writing the same $z$ is harmless on this blade,** because its line elements are axial at the exit. With lean at the exit it would leave the surface. It also changes nothing at the walls.
- **Thickness and surface are kept:** every point of the new sections lies on the old flanks within 3·10⁻⁵ mm between 2 and 98 % of the length, and as close as the old sections at the ends. Metal on $r_2$ differs by 10⁻⁶ mm. Throat on 41 spans: 2382.952 mm² both ways.
- **Python finds the same corners** within 0.05 µm from two equations of its own.

**Two more reasons for the new sections**
- **Walls.** TurboGrid does not ask that a profile lies exactly on the wall; between the walls it must be within 8 % of the span [ANSYS], sec. 10.3.6.3.1.2.1. The old sections keep that (at most 1.3 % of the span). The new ones need no such tolerance.
- **Number of points.** Streamwise lofting (method *Flank Milled*) wants the same number in every profile [ANSYS], sec. 10.3.6.3.1.3. The reference file has 209 in some and 210 in others, the new one 209 in all.

**Still open**
- **[CHECK]** TurboGrid's rule for *cut-off* names no tolerance. Only the import shows what it makes of 4.68 µm, or of 0.
- **[CHECK]** The middle of the edge. A straight chord between the corners lies **0.0166 mm** inside $r_2$. Whether the mesh follows the chord or the cylinder is for the program to show.

### 5.7 Should MATLAB build it? Yes, with one limit

| Route | What you send | What ANSYS has to do | State |
|---|---|---|---|
| **A. BladeGen cuts** | `impeller_after_15.rtzt` | extend the blade, then cut at 63.5 mm (section 6) | [CHECK] whether the short flank is lengthened |
| **B. MATLAB extends, ANSYS cuts** | `impeller_te_r2_extended.rtzt`: the camber already runs past $r_2$ | cut at 63.5 mm, nothing else | [CHECK] |
| **C. MATLAB builds the edge** | **`impeller_te_r2_rev_profile.curve`** (section 5.6), or the reference `impeller_te_r2_profile.curve`: closed profiles, corners marked, for TurboGrid | nothing | the files are verified; the import is [CHECK] |

- **B file: never use it without the cut.** Its camber runs on to 65.35 mm.
- **C passes BladeGen by.** It is the only route where the edge does not depend on an ANSYS setting. It suits as the reference that A and B are compared with.
- **C needs longer contours.** TurboGrid wants hub and shroud curves that reach upstream of the leading and downstream of the trailing edge [ANSYS] (sec. 10.3.6.2.1.1). The package's `.curve` files run from edge to edge only. Take them from BladeGen or extend them by inlet and diffuser. **Not solved here.**
- **Mind the axes.** The profile files have the shaft along $z$. The older `_hub.curve` and `_shroud.curve` have it along $x$. Do not load them together. Found now, not changed: the default files stay as they are.

```matlab
exportBladeGen(d.geom, 14, 'Nlayers', 15, 'TrailingEdge', 'constantRadius')                              % reference, as before
exportBladeGen(d.geom, 14, 'Nlayers', 15, 'TrailingEdge', 'constantRadius', 'Sections', 'revolution')   % common station
% through the solver: 'opts.export.trailingEdge','constantRadius', 'opts.export.sections','revolution'
```
The default writes the same files as before. The options add files under names of their own.

## 6. ANSYS controls, checked in the official documentation

**[ANSYS]** *TurboSystem User's Guide*, Release 2025 R1, [PDF][tsg]; *TurboGrid User's Guide*, 2024 R2, [chapter 10.3.6][tg]. Read on 29 and 30 December 2026 through an automatic reader. **Compare section, page and wording with your installed release before you quote them.**

| Control | What it does | Where |
|---|---|---|
| BladeEditor *Blade Extension (%)* | extends the blade surfaces by this share of the average hub-to-shroud distance, then trims them at the hub and shroud contours. Default 2 | sec. 10.4.3.2, Table 10.4, p. 631; property sec. 10.2.3.1, p. 583; note p. 590 |
| BladeEditor *LE/TE Type* | Ellipse, Cut Off or Square, with a contour sketch | sec. 10.2.3.1, p. 588-589 |
| BladeGen *LE/TE Cut-Off* tab | cuts the finished blade along a meridional curve | sec. 9.3.2.3, p. 374-375 |
| BladeGen *LE/TE Extension* tab | extends the finished blade to a meridional curve, one end on hub and one on shroud | same |
| BladeGen *Ellipse* tab | Ellipse, Cut-off or Square | same |
| *Ruled Element* | straight 3D line between hub and shroud; the end layers then govern | sec. 9.1.5.5.5.2, p. 238 |
| `.rtzt` | count, layers, span fraction, flag, then $r$, $\theta$ [rad], $z$, thickness. No unit, no edges | sec. 9.6.2.1, p. 535-536 |
| Direction of $\theta$ | from $x$ towards $y$ about $z$; else `'ThetaSign',-1` | sec. 9.1.11, p. 305 |
| NDF export | not possible with a cut-off or extended main blade | sec. 9.1.7.2.9, p. 290 |
| Fillets at hub and shroud | need a rounded or cut-off edge | p. 599 |
| TurboGrid, cut-off or square | taken as cut-off if both corners have the same $r$ and $z$, else as square; **no tolerance stated**; not with ATM3D | sec. 10.3.6.3.1.4.1 |
| TurboGrid, labels `te1`, `te2` | optional; without them the program looks for the edge itself, which may need correcting by hand | sec. 10.3.6.3.1.4 |

**How *Cut Off* and *Square* differ.** The guide names them but, as far as I could read, does not define them. An ANSYS training slide of 2014 (*BladeModeler Intro 15.0*, lecture 6, slide 17, seen only as a third-party copy) shows cut-off as a surface of revolution and square as a plane normal to the camber. That fits the TurboGrid rule above. **[CHECK]**

**So, for the trailing edge:** *Cut-Off* along a meridional line at $r=63.5$ mm, after an extension that reaches beyond it. Three things only the program can tell:
1. **[CHECK]** Does the cut alone lengthen the short flank, or is the *Extension* needed first? Inspect both corners.
2. **[CHECK]** Which numbers do the Extension and Cut-Off tabs ask for? The guide describes curves, not a percentage of length. I therefore give no value to type in. What must come out: camber beyond $r=64.11$ mm before the cut.
3. **[CHECK]** Does the cut change the exit width of 5.588 mm?

**Leading edge.** The solver uses a blunt edge, 1.27 mm. An ellipse of 1:1 to 4:1 changes the throat by -0.02 to -0.19 % [N]. The shock and incidence losses do depend on the nose, and no source here gives a ratio. Send the untreated blade first, then treat the ellipse as a change of its own.

## 7. Tolerances, set before choosing the layers

**How little is needed to change a conclusion** (throat area, generated contraction ratio) [N]:

| Design | Capacity $K$ | Limit | Area that may be lost |
|---|---|---|---|
| 64°/+14°, 14 blades | 1.10343 | 1.10, no choking loss | **0.31 %** |
| 62°/+8°, 14 blades | 1.01289 | 1.00, flow passes | 1.27 % |

**Tolerances of the return check, assumptions of this project:** throat area 0.1 %, a third of the smallest reserve; coordinates and thickness 5 µm, which is 0.1 % of a gap of 5.5 mm; metal angle 0.05°. They are for finding transfer errors. They are no manufacturing tolerances. 

**Number of spans.** The same blade, mode 1 [N], `results/83`:

| Spans | 5 | 15 | 21 (solver) | 41 (check) | 81 | 161 |
|---|---|---|---|---|---|---|
| Throat area, mm² | 2347.43 | 2378.55 | 2382.43 | 2382.95 | 2382.86 | 2382.73 |
| against 161 | -1.48 % | **-0.18 %** | -0.01 % | +0.01 % | +0.01 % | |

So 15 spans against 21 differ by -0.163 %, as your reviewer says, on one and the same blade. **That is sampling, not CAD.** From 21 spans on the area moves by 0.01 %. Another *method* moved it by up to 0.1 % (document 18). The check therefore uses one method and 41 spans for both blades.

## 8. The new return check

**The fault.** The first comparison asked only how near each returned point lies to the camber surface. Your reviewer kept six points per layer, set 13 blades and 20 % more thickness, and it still passed. I reproduce that.

`checkBladeGenReturn` gives each item *pass*, *fail* or *unverified*:

| From the meanline file | From the profile file |
|---|---|
| main and splitter blades, unit, direction and clocking | number of sections, order, largest gap over the span |
| hub and shroud layer present, number of layers | hub and shroud section present; do they run on the walls |
| camber **in both directions**: file to blade and blade to file | both flanks against half the thickness; stretches without points |
| leading and trailing edge reached | **labels `te1`, `te2`: right, missing or wrong** |
| thickness, with a hint if it is normal on the layer | **corners: radius, same $z$, same $r$, reach of hub and shroud** |
| metal angles at both edges | **metal and blockage on $r_2$**; points between the corners |
| | throat area on 41 common spans; leading-edge shape: always open |

**The first version of the profile check still had a gap.** It took the largest radius of each flank and never looked at the corners. Your reviewer changed the profiles in five ways. I repeated all of it, with his utility and with both versions of the check:

| Change to the 15 sections | Before | Now |
|---|---|---|
| none | all pass, nose open | open: axial gap 4.680 µm, sections off the walls, edge between the corners, nose |
| `te1` of section 8 moved 0.100 mm along the axis | passed | **fails:** same axial station, 0.09856 mm |
| both corners 0.100 mm of arc closer | passed | **fails:** metal 2.7055 to 2.7058 mm, blockage 9.49 % |
| `te1` of section 8 at 0.2 % more radius | failed | **fails:** corner radius, and same radius |
| label `te1` four rows upstream | passed | **fails: the label only.** The shape is measured at the corners found, and passes |
| labels removed (my addition) | passed | open: labels missing. Shape passes |
| sections 1, 8 and 15 only | passed, 2227.40 mm² on both sides | open: 3 of 15 sections. Throat 2382.43 against 2382.95 mm² |

**Rules**
- **A missing label is open, a wrong one fails.** Wrong means: double, both on one flank, on the end face, or with more flank behind it. A corner in the wrong place is a wrong *shape*, not a wrong label.
- **Axial and radial gap of the corners:** up to 0.00002 mm pass (twice the last digit of the file), above 0.005 mm fail, between them *unverified*. Both limits are choices of this project, not of ANSYS. The lower one is your reviewer's.
- **Blockage** is $100\,Z\,w/(2\pi r_2)$, S (3.60). The profile file has no blade count; $Z$ comes from the design. The count is checked in the meanline file.
- **Common grid.** Each returned point keeps its own span fraction. Both flanks are interpolated in $x,y,z$ over it to 41 even spans; the analysed blade is evaluated there exactly. A third calculation puts the analysed blade through the *same* sampling and interpolation. So the report separates "other sections" from "other blade".
- **Test of that** [N]: ten uneven sections of the right blade give -0.0001 %. A blade 2 % thinner gives +0.879 %, the same as calculated directly.

- **Angles** now come from the same Cartesian formula on both sides, with the true spacing of the points. The thinned file gave 0.0116° before, and gives 0.0003° now.
- **Status.** `out.pass` belongs to the package tests alone. A returned blade has `out.returned.status`. **Without a profile file it stays UNVERIFIED,** whatever the camber says. With both files the leading-edge shape is left open, and the edge between the corners if the file has no points there. Those you judge by eye, so the program never reports a full *pass* by itself.
- **It fails when it should.** Tested faults: one blade missing, a splitter, thickness +20 %, tangential thickness, hub, inner or shroud layer missing, chord cut at either end, a gap in the middle, a mirrored blade, wrong unit, wrong edge, and twelve altered profile files: those of the table, a double label, the shroud section missing, sections in the wrong order, the whole blade 0.02 mm along the axis, a stretch of flank without points, the end face along the chord instead of the cylinder. An end face on the cylinder passes.

## 9. Do it in MATLAB and BladeGen

Fresh MATLAB session. **Candidate:** code commit `a7c6745e657631048c5e99c3dd8fc023edc5ff3f`, or the head of this branch, which adds documents and stored results only:

```matlab
cd <package>;  addpath('verification')
root = ['bg_' datestr(now,'yyyymmdd_HHMMSS')];
out  = bladeGenEvidence(root);          % about 6 min: tests, files for 5, 15 and 21 layers, cut blade, evidence.txt
assert(out.pass)                        % the package tests only
```

| File in `root` | Use |
|---|---|
| `impeller_after_5.rtzt`, `_15`, `_21` | the three imports |
| `impeller_after_15_blade_surfaces.csv` and 5, 21 | the analysed flanks; pairs for the reviewer's first audit utility |
| `impeller_te_r2_extended.rtzt` | route B, only with a cut at 63.5 mm |
| `impeller_te_r2_profile.curve` | cut blade, reference with the 4.68 µm |
| **`impeller_te_r2_rev_profile.curve`** | cut blade, common station; route C |

**What to expect from the package's own files:** the reference is *unverified* with the gap of 4.68 µm (the reviewer's `auditMode1Cut` says REVIEW). The revolution file leaves only the edge between the corners and the nose open (`auditMode1Cut`: WITHIN EDGE CHECKS).

1. **Import** the three `after` files, each as its own model: metres, **no edge treatment**. Write down release, layer mode (*Ruled Element* or not) and interpolation.
2. **Look:** 14 blades, no splitters, tip radius 63.5 mm, wrap 78.78°.
3. **Thickness type:** at the hub, $z=13.90$ mm, the file says 2.54 mm. Normal to the camber surface, that is 2.66 mm measured on the layer surface. If BladeGen shows 2.54 mm *on the layer surface*, it uses its default type: change it.
4. **Inspect the meridional view.** See section 11, first point.
5. **Export** from BladeGen: meanline data `returned_5.rtzt`, `_15`, `_21`, and the profiles for TurboGrid.
6. **Check** each one:
```matlab
for n = [5 15 21]
    Q = bladeGenEvidence(root, 'Suite', false, 'Layers', n, 'FromBladeGen', fullfile(root, sprintf('returned_%d.rtzt', n)), ...
                         'Profile', fullfile(root, sprintf('returned_%d_profile.curve', n)), 'ProfileUnits', 'm');
    disp(Q.returned.status)
end
```
7. **Only then** cut the 15-layer model at 63.5 mm as a separate model. Normal flanks, leading edge untouched. Export its profiles and check them:
```matlab
Q = bladeGenEvidence(root, 'Suite', false, 'Layers', 15, 'Profile', fullfile(root, 'returned_cut_profile.curve'), ...
                     'ProfileUnits', 'm', 'Edge', 'constantRadius');
q = Q.returned.P;                       % numbers behind the report
disp([1e3*max(q.pairZ), 1e3*q.metal([1 end]), q.blockage, 1e3*q.reach(:).'])
```
8. **In TurboGrid** write down: edge type it recognised, position of both corners at hub and shroud, a point in the *middle* of the meshed edge, how the mesh meets the walls.

Set `'Units'`, `'ProfileUnits'` or `'ThetaSign'` if BladeGen writes others. A shifted axial datum fails *edge reaches hub and shroud*: undo the shift before you judge the blade. Reports are never overwritten.
Python, independent of the MATLAB code:
```
python3 verification/exported_blade_check.py root/impeller_after_21.rtzt root/impeller_te_r2_surfaces.csv
python3 verification/edge_station_check.py root/impeller_te_r2_extended.rtzt root/impeller_te_r2_profile.curve root/impeller_te_r2_rev_profile.curve
```

## 10. Evidence

Code commit `a7c6745e657631048c5e99c3dd8fc023edc5ff3f`, GNU Octave 8.4.0. **Not run in native MATLAB.**

| Check | Result | File |
|---|---|---|
| `testBladeGenExport` | **106 pass** (75 before; 31 added: sections of revolution in modes 1 and 3, twelve altered profile files, common grid, refusal of another flank form) | `results/85` |
| `runTests` | 162 pass, **2 known failures** (throat), 1 skip (MATLAB only) | `results/86` |
| `testSourceForms` | 49 pass, 1 `MISS` | `results/87` |
| `testInletChecks` | 99 pass, 3 `MISS` | `results/88` |
| The three older suites, line by line against the version before | no test line differs | |
| Exact comparison with `894f464` | **0 of 273 result fields differ** in each of 8 named configurations and in the defaults of modes 1 and 3 | `results/89` |
| Seven baseline files | unchanged in Git | |
| Reference files of the cut blade | byte for byte those of `a30400d` | |
| Blade before and after, layers, edge, station | sections 2, 4, 5 | `results/83`, `84`, `95` |

**One line of `results/89` needs an explanation:** it counts 20 differing *options*. Sixteen are the two new options `opts.export.trailingEdge` and `opts.export.sections` in 8 configurations; the old revision does not have them. Four follow from that: the two default cases of each revision find no partner with an identical option list. The changed files it names are documents, a figure and stored results. No tolerance was loosened.

The evidence script and file list of PR 3 belong to its own candidate `35dfa2d`. They will rightly report the files of section 3 as changed or added.

**No test verifies BladeGen or a flow model.** They verify files.

## 11. Found on the way, not changed

- **The shroud contour dips.** In mode 1 its radius falls from 46.95 to 44.76 mm over the first 37 % of the length before it rises. The run reports it as non-monotonic. Look at it before you mesh.
- **Mode 1 chokes in the solver** ($K=0.849$). It is a test case for geometry, not a design for CFD.
- **Blade flanks.** A p. 146 and S p. 46 make the pressure and suction *surfaces* straight between hub and shroud. The package does not. That form is now a separate option with its own document 18, on `dev/ruled-blade-surfaces`. **Leave it out of the first ANSYS comparison:** one change at a time.
- **Deswirl vanes.** `exportExitSystem.m` writes two layers with $\theta=y/r$. No analysis uses a surface between them.

## 12. The review of `73a7626`, point by point

| Point | Answer |
|---|---|
| *Blade Extension (%)* is another quantity | right. Withdrawn, sections 5.3 and 6 |
| One-sided comparison, count and thickness ignored | right. Rewritten, section 8 |
| Mixed Cartesian and cylindrical derivatives | right. Same formula on both sides now |
| `out.pass` says nothing about the returned blade | right. Separate status |
| 15 layers missing; evidence overwritten | added; reports get new names |
| Tolerances before layers | section 7 |
| "Would have choked earlier" too strong | softened, section 2 |
| Surface CSV and midpoint audit | paired files for all three layer counts; his utility reproduces his table |
| Dip in the shroud contour | confirmed, section 11 |
| Ruled flanks as an option, not now | document 18 |

### The review of `a30400d`

| Point | Answer |
|---|---|
| Axial gap of 4.68 µm at the shroud | reproduced: same value in the file, 4.79 µm with continuous curves. Cause and cure in section 5.6 |
| Sampling both flanks at shared axial positions, with a rule for the walls | done as sections of revolution; walls included |
| Forcing equal coordinates can make a kink | compared, section 5.6. Harmless on this blade, 4.5° with (7-49) |
| Middle of the edge, 0.0166 mm | reproduced; the check asks for it, only the mesh can show it |
| Five changes that the check missed or mixed up | all reproduced, all judged rightly now, section 8 |
| Missing against wrong label | told apart |
| Same reduced sampling on both sides hides missing sections | common grid of 41 spans; the number of sections is an item of its own |
| Nearest uniform span taken for uneven returns | gone: each point keeps its own span |
| -0.163 % between 15 and 21 spans | reproduced; sampling, section 7 |
| `auditMode1Cut.m` | read and run. It agrees with the new check in all six cases. Not added to the package: it is your reviewer's, with the numbers of mode 1 fixed in the code |

## 13. Decisions

| Question | State |
|---|---|
| Thickness type | **decided by you:** Normal to Camber Surface |
| Layers | **decided by you:** compare 5, 15, 21. Default 5 until then; 15 is my candidate |
| Constant-radius edge | **decided by you:** the intended CFD geometry, once ANSYS has confirmed it. The export default stays `'normal'` |
| Flanks | **decided by you:** normal to the camber; ruled ones are a study of their own |
| Sections of the cut blade | **for your review.** I recommend `'revolution'` for TurboGrid. The reference file stays beside it |
| Leading-edge ellipse | open, no source |
| ANSYS settings for the cut | no recommendation beyond the documented controls until the three checks of section 6 are done |

[tsg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/pdf/Ansys_TurboSystem_Users_Guide.pdf
[tg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/tg_user/i016457045820452615547.html
