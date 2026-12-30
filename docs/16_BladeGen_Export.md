# 16 BladeGen export: one camber surface, and a trailing edge at the exit radius

Branch `dev/bladegen-export-geometry`, from `894f464` (head of PR 3). Separate from PR 3, Sprint 2A and the ruled surfaces. 29 December 2026, **revised 30 December after an independent review of `73a7626`**.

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
- **Yes, build it in MATLAB.** `'TrailingEdge','constantRadius'` writes flanks that both end at **63.500 mm**, all layers, within 5·10⁻⁶ mm [N]. It is optional; the default files and the solver are unchanged.
- **The meanline file cannot hold it.** `.rtzt` has camber and thickness, no edges. BladeGen needs its own extension and cut, or the flanks go directly to TurboGrid (section 5.6).
- **Return check rewritten.** It now fails on a wrong count, thickness, missing layers or a cut chord. A returned blade has its own status, apart from the package tests.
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
| `meanlineSolve.m`, `meanlineConfig.m` | pass `Nlayers`; new `opts.export.trailingEdge`, default `'normal'` |
| `verification/checkBladeGenReturn.m`, `rtztAgainstSurface.m`, `projectOnBlade.m` | new return check (section 8) |
| `verification/bladeGenEvidence.m`, `exported_blade_check.py` | the workflow (section 9) and its check in Python |
| `testBladeGenExport.m` | 75 tests, about 4 minutes |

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

### 5.6 Should MATLAB build it? Yes, with one limit

| Route | What you send | What ANSYS has to do | State |
|---|---|---|---|
| **A. BladeGen cuts** | `impeller_after_15.rtzt` | extend the blade, then cut at 63.5 mm (section 6) | [CHECK] whether the short flank is lengthened |
| **B. MATLAB extends, ANSYS cuts** | `impeller_te_r2_extended.rtzt`: the camber already runs past $r_2$ | cut at 63.5 mm, nothing else | [CHECK] |
| **C. MATLAB builds the edge** | `impeller_te_r2_profile.curve`: closed profiles, corners marked, for TurboGrid | nothing | the file is verified; the import is [CHECK] |

- **B file: never use it without the cut.** Its camber runs on to 65.35 mm.
- **C passes BladeGen by.** It is the only route where the edge does not depend on an ANSYS setting. It suits as the reference that A and B are compared with.
- **C needs longer contours.** TurboGrid wants hub and shroud curves that reach upstream of the leading and downstream of the trailing edge [ANSYS] (sec. 10.3.6.2.1.1). The package's `.curve` files run from edge to edge only. Take them from BladeGen or extend them by inlet and diffuser. **Not solved here.**

```matlab
exportBladeGen(d.geom, 14, 'Nlayers', 15, 'TrailingEdge', 'constantRadius')      % or 'opts.export.trailingEdge','constantRadius'
```
The default writes the same files as before; the option adds three.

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
| TurboGrid, cut-off or square | taken as cut-off if both corners have the same $r$ and $z$; not with ATM3D | sec. 10.3.6.3.1.4.1 |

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

**Tolerances of the return check, assumptions of this project:** throat area 0.1 %, a third of the smallest reserve; coordinates and thickness 5 µm, which is 0.1 % of a gap of 5.5 mm; metal angle 0.05°. They are for finding transfer errors. They are no manufacturing tolerances. The area itself is resolved to about 0.1 %: the position of the shortest line is ill-defined where the gap hardly changes. That is why the check compares both blades on the same spans with the same method.

## 8. The new return check

**The fault.** The first comparison asked only how near each returned point lies to the camber surface. Your reviewer kept six points per layer, set 13 blades and 20 % more thickness, and it still passed. I reproduce that.

`checkBladeGenReturn` gives each item *pass*, *fail* or *unverified*:

| From the meanline file | From the profile file |
|---|---|
| main and splitter blades, unit, direction and clocking | both flanks against half the thickness |
| hub and shroud layer present, number of layers | radius where each flank ends |
| camber **in both directions**: file to blade and blade to file | smallest gaps and throat area |
| leading and trailing edge reached | hub and shroud profile present |
| thickness, with a hint if it is normal on the layer | leading-edge shape: always unverified, look at it |
| metal angles at both edges | |

- **Angles** now come from the same Cartesian formula on both sides, with the true spacing of the points. The thinned file gave 0.0116° before, and gives 0.0003° now.
- **Status.** `out.pass` belongs to the package tests alone. A returned blade has `out.returned.status`. **Without a profile file it stays UNVERIFIED,** whatever the camber says. With both files only the leading-edge shape is left open; that one you judge by eye, so the program never reports a full *pass* by itself.
- **It fails when it should.** Tested faults: one blade missing, a splitter, thickness +20 %, tangential thickness, hub, inner or shroud layer missing, chord cut at either end, a gap in the middle, a mirrored blade, wrong unit, wrong edge.

## 9. Do it in MATLAB and BladeGen

```matlab
cd <package>;  addpath('verification')
root = ['bg_' datestr(now,'yyyymmdd_HHMMSS')];
out  = bladeGenEvidence(root);          % about 6 min: tests, files for 5, 15 and 21 layers, cut blade, evidence.txt
assert(out.pass)                        % the package tests only
```

| File in `root` | Use |
|---|---|
| `impeller_after_5.rtzt`, `_15`, `_21` | the three imports |
| `impeller_after_15_blade_surfaces.csv` and 5, 21 | the analysed flanks; pairs for the reviewer's audit utility |
| `impeller_te_r2_extended.rtzt`, `impeller_te_r2_profile.curve`, `impeller_te_r2_surfaces.csv` | routes B and C, section 5.6 |

1. **Import** each of the three files as its own model: metres, **no edge treatment**. Write down release, layer mode (*Ruled Element* or not) and interpolation.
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
7. **Only then** cut the trailing edge at 63.5 mm as a separate model, export its profiles, and repeat with `'Edge','constantRadius'`.

Set `'Units'`, `'ProfileUnits'` or `'ThetaSign'` if BladeGen writes others. Reports are never overwritten.
Python, independent of the MATLAB code: `python3 verification/exported_blade_check.py root/impeller_after_21.rtzt root/impeller_te_r2_surfaces.csv`.

## 10. Evidence

Code commit `9c960e3ea2b87a8b737340f33179844311773e9e`, GNU Octave 8.4.0. **Not run in native MATLAB.**

| Check | Result | File |
|---|---|---|
| `testBladeGenExport` | **75 pass** (42 before; 33 added for the edge, the return check and the profile reader) | `results/85` |
| `runTests` | 162 pass, **2 known failures** (throat), 1 skip (MATLAB only) | `results/86` |
| `testSourceForms` | 49 pass, 1 `MISS` | `results/87` |
| `testInletChecks` | 99 pass, 3 `MISS` | `results/88` |
| The three older suites, line by line against the first version | no test line differs | |
| Exact comparison with `894f464` | **0 of 273 result fields differ** in each of 8 named configurations and in the defaults of modes 1 and 3 | `results/89` |
| Seven baseline files | unchanged in Git | |
| Blade before and after, layers, edge | sections 2, 4, 5 | `results/83`, `84` |

**One line of `results/89` needs an explanation:** it counts 12 differing *options*. Eight are the new option `opts.export.trailingEdge`, which the old revision does not have. Four follow from it: the two default cases of each revision find no partner with an identical option list. The five changed files it names are documents and stored results. No tolerance was changed.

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

## 13. Decisions

| Question | State |
|---|---|
| Thickness type | **decided by you:** Normal to Camber Surface |
| Layers | **decided by you:** compare 5, 15, 21. Default 5 until then; 15 is my candidate |
| Constant-radius edge | **for your review:** ready as an option, not the default. I would use it for every CFD blade, because the exit area of the design counts on it |
| Leading-edge ellipse | open, no source |
| ANSYS settings for the cut | no recommendation beyond the documented controls until the three checks of section 6 are done |

[tsg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/pdf/Ansys_TurboSystem_Users_Guide.pdf
[tg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/tg_user/i016457045820452615547.html
