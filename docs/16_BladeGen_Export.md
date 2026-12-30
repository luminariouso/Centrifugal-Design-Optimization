# 16 BladeGen export: one camber surface for analysis and CAD

Branch `dev/bladegen-export-geometry`, from `894f464` (head of PR 3). Separate from PR 3 and from Sprint 2A. 29 December 2026.

Labels: **[P]** published, **[I]** interpretation of a published text, **[D]** derivation here, **[N]** number computed here.
A = Aungier (2000), S = Schiff (2013). A is read from a scanned text layer.

## 1. Results

- **Your reviewer is right.** I reproduce 1.4933 mm. For the angle I get 5.6998° at 25 % span with 5 layers, against 5.6995° in your message; the difference is the finite-difference formula. Between the layers it is larger: 6.10° at 35 % span [N].
- **It mattered.** The blade in the old file has a throat **8.2 % smaller** than the analysed one: 2187.9 against 2382.3 mm² [N]. A CFD of that file would have choked earlier for a reason that is not in the design.
- **Corrected.** Analysis and export now use the same points. What is left is the rounding of the file, 7·10⁻⁶ mm.
- **Solver unchanged.** Same results in every compared field, same known throat failures, same seven baselines (section 7).
- **Not covered by any file format:** leading and trailing edges. BladeGen's meanline file does not hold them. Section 5 gives settings.
- **Not checked:** I have no BladeGen here. Section 6 has the test for you.

![Export before and after](figures/16_bladegen_export.png)

*JetCat mode 1, 80 000 rpm, D1 to D4, 14 blades. **(a)** Distance of the earlier export from the analysed blade; 75 % span nearly equals 25 %. **(b)** Leading-edge metal angle. **(c)** Smallest spacing of adjacent blades.*

## 2. What was wrong

**The analysed surface** connects matching points of hub and shroud by straight lines in space:
$$\mathbf X(f,\zeta)=(1-f)\,\mathbf X_h(\zeta)+f\,\mathbf X_s(\zeta),\qquad \mathbf X=(x,y,z).$$
Source: A section 7.4 and eq (7-42), p. 145, line element $\mathbf B=(\mathbf X_s-\mathbf X_h)/L$; S (4.40) to (4.43), p. 45-46 [P]. `bladeSurface.m`, `impellerThroat.m`, `leadingEdgeIncidence.m` and `meanStreamline.m` use it.

**The exporter** blended $r$, $\theta$ and $z$ linearly in $f$. Its header called this "not an approximation". It is one unless $\theta_h=\theta_s$ [D]. With $\Delta=\theta_s-\theta_h$, the straight line has
$$\tan(\theta-\theta_h)=\frac{f\,r_s\sin\Delta}{(1-f)\,r_h+f\,r_s\cos\Delta},$$
which is not $f\Delta$: where $r_s>r_h$ the shroud point pulls harder. Here $\Delta$ reaches 10.49° [N].

**Leading edge [D].** All points start at $\theta=0$, so there the position agrees and only the slope is wrong. With $s'=dm/d\zeta$, and hub and shroud running in the same meridional direction, as here:

| | $\tan\beta(f)$ at the leading edge |
|---|---|
| straight lines | $\dfrac{(1-f)\,s'_h\tan\beta_h+f\,s'_s\tan\beta_s}{(1-f)\,s'_h+f\,s'_s}$ |
| old export | $\dfrac{r(f)\left[(1-f)\,s'_h\tan\beta_h/r_h+f\,s'_s\tan\beta_s/r_s\right]}{(1-f)\,s'_h+f\,s'_s}$ |

**A second fault.** `meanlineSolve` passed `opts.export.Nlayers` to the surfaces CSV only. The BladeGen file always had 5 layers.

## 3. What changed in the code

| File | Change |
|---|---|
| `exportBladeGen.m` | takes its points from `bladeSurface.m`; $r=\operatorname{hypot}(x,y)$, $\theta=\operatorname{atan2}(y,x)$; new option `ThicknessAs`; second output `E` |
| `meanlineSolve.m` | one line: passes `Nlayers` |
| `meanlineConfig.m` | one comment |
| `readRtzt.m` | new: reads `.rtzt`, stops on any count or value that does not fit |
| `testBladeGenExport.m` | new: 42 round-trip tests, about 2 minutes |
| `verification/bladeGenEvidence.m`, `rtztAgainstSurface.m`, `exported_blade_check.py` | new: section 6 |

**Angular continuity.** `atan2` returns values between -180° and 180°. The exporter takes the branch nearest to the integrated wrap angle. A blade with 200° of wrap runs through without a jump; if hub and shroud are half a turn apart it stops with an error. Both are tests.

`bladeSurface.m` and every other solver file are untouched.

## 4. Changes to the exported geometry

These files differ from those written before. **Do not mix old and new `.rtzt` files.**

| Quantity | Before | After |
|---|---|---|
| Hub and shroud layers: $r,\theta,z$, wrap, thickness | | unchanged |
| `.curve` files, angle and thickness CSV | | unchanged, byte for byte |
| Blade count, thickness values | | unchanged |
| **Inner layers** | $r,\theta,z$ blended | straight lines in space |
| **Number of layers** | always 5 | `opts.export.Nlayers` (default 5) |

Mode 1, 5 layers [N], `results/83`:

| Span | Largest distance before | after | Metal angle, analysed | before | after |
|---|---|---|---|---|---|
| 0 | 0 | 6·10⁻⁶ mm | -42.178° | -42.178° | -42.178° |
| 25 % | **1.1192 mm** | 6·10⁻⁶ mm | -50.663° | **-56.362°** | -50.662° |
| 50 % | **1.4933 mm** | 7·10⁻⁶ mm | -58.084° | **-63.723°** | -58.084° |
| 75 % | **1.1206 mm** | 7·10⁻⁶ mm | -64.427° | **-67.755°** | -64.428° |
| 100 % | 0 | 7·10⁻⁶ mm | -69.788° | -69.788° | -69.788° |

Largest angle error before: 5.70° with 5 layers, 6.06° with 11, 6.10° with 21. Largest distance at $\zeta=0.14$. Measured to the nearest straight line, not to the point of the same number, it is 0.93 mm.
The program makes the *before* file itself. It is byte-identical to the one the old exporter wrote.

**How many layers?** Between layers BladeGen interpolates by its own rule (guide sec. 9.1.7.2.9, p. 290: in $R\theta$ space). If it blends $r,\theta,z$ between neighbours [I], the blade is off by [N], `results/84`:

| Layers | 5 | 7 | 9 | 11 | 15 | 21 |
|---|---|---|---|---|---|---|
| Distance, mm | 0.199 | 0.101 | 0.061 | 0.041 | 0.022 | 0.011 |
| Leading-edge angle | 1.34° | 0.73° | 0.46° | 0.31° | 0.17° | 0.09° |

**My advice: 15 layers for CFD.** It is also the most that Vista TF reads. I kept your default of 5.

## 5. In BladeGen

Read online on 29 December 2026 through an automatic reader. **Check the wording in your installed version before you quote it.** Page numbers: *TurboSystem User's Guide 2025 R1*, [PDF][tsg].

### 5.1 Import

| Setting | Use | Source |
|---|---|---|
| File | blade count, layers, span fraction, `N`, then $r$, $\theta$ [rad], $z$, thickness | sec. 9.6.2.1, p. 535-536, [page][rtzt] |
| **Length unit** | metres, or export with `'Units','mm'`. The format does not state one: check that the tip radius reads 63.5 mm | same |
| **Direction of $\theta$** | about $z$, from $x$ towards $y$. If the blade leans the wrong way: `'ThetaSign',-1` | sec. 9.1.11, p. 305 |
| **Ruled surface** | *Ruled Element* joins hub and shroud by a straight 3D line, the same surface as here. Then only hub and shroud layers count | sec. 9.1.5.5.5.2, p. 238-239 |

### 5.2 Thickness

The package's thickness is normal to the camber **surface** (A section 7.5, p. 145-146). BladeGen has more than one definition (sec. 9.1.5.5.7, p. 245):

| Type in BladeGen | Export with | |
|---|---|---|
| *Normal to Camber Surface* | default, `'ThicknessAs','camberNormal'` | same values as before |
| *Normal to Meanline on Layer Surface* (its default) | `'ThicknessAs','layerNormal'` | values times $\sec$(lean), 1.000 to 1.048 [N] |

With the wrong pair the blade is up to 4.6 % too thin, at $\zeta\approx0.19$ near the hub. At both edges the factor is 1. That `N` in the file means BladeGen's default type is my reading [I].

### 5.3 Trailing edge: cut off at constant radius

- **[P]** A constant-radius trailing edge is usual practice, A p. 146, (7-47) to (7-49).
- **[N]** The generated blade ends blunt, *normal to the camber*. Its corners lie at $r=62.89$ and $64.13$ mm, not at $r_2=63.50$: $r_2\pm\tfrac12t_2\sin|\beta_2|$, $t_2=2.54$ mm, $\beta_2=-29.05°$.
- **Set *Cut-Off*, not *Square*.** *Square* keeps those corners. BladeGen: LE/TE Cut-Off tab, sec. 9.3.2.3, p. 374-375. BladeEditor: Ellipse, Cut Off or Square, sec. 10.2.3, [page][blade].
- **Extend the blade first.** One corner lies 0.62 mm inside $r_2$. The cut needs $\tfrac12t_2\tan|\beta_2|=0.71$ mm more blade, 0.9 % of the camber length. BladeEditor's *Blade Extension (%)* is for this.
- Hub and shroud fillets need a rounded or cut-off edge, not a square one (same page).

### 5.4 Leading edge: ellipse

- **The solver assumes a blunt edge** of 1.27 mm for the throat. No model here depends on the nose shape.
- **An ellipse does not open the throat.** Cut from the metal with axis ratio 1:1 to 4:1, it changes the area by -0.02 to -0.19 % [N]. The two throat failures stay.
- **It matters for the flow.** The shroud Mach number is 1.29. Shock position and incidence losses depend on the nose. None of our sources gives an ellipse ratio for this case. **That is an open choice for you**; vary it in CFD.
- Ellipse location *Camberline Intersection at Blade Edge* keeps the chord. A perfectly sharp edge is not possible (p. 374-375).

### 5.5 TurboGrid

*Cut-off or square* must be chosen for a trailing edge that is not rounded. It takes the edge as cut off if both corner points have the same $r$ and $z$, otherwise as square. Not available with ATM3D. Units must match the file ([sec. 10.3.6.3.1.4][tg], 2024 R2). Vista TF reads at most 15 layers and 1000 points per layer ([appendix][vtf]).

## 6. Repeat it in MATLAB

```matlab
cd <package>;  addpath('verification')
bladeGenEvidence                       % about 2 min; writes bladegen_evidence/evidence.txt and the .rtzt files
testBladeGenExport                     % the 42 tests alone
runTests; testSourceForms; testInletChecks      % unchanged suites, about 20 min
```

Expected: `ALL BLADEGEN EXPORT TESTS PASS`; in the 5-layer table 1.4933 mm and 5.6998° before, below 1·10⁻⁵ mm and 0.001° after. `runTests` keeps its two known throat failures.

**The step only you can do: through BladeGen and back.**
1. Import `bladegen_evidence/impeller_after_21.rtzt`, metres, no edge treatment.
2. Check 14 blades, tip radius 63.5 mm, wrap 78.78°.
3. **Thickness type:** at the hub, $z=13.90$ mm, the file says 2.54 mm. Normal to the camber surface, that is 2.66 mm on the layer surface. If BladeGen shows 2.54 mm *on the layer surface*, it uses its default type: change the type or export with `layerNormal`.
4. Export it again as meanline data, `fromBladeGen.rtzt`.
5. `bladeGenEvidence('', 'FromBladeGen', 'fromBladeGen.rtzt', 'Suite', false)`

It measures each returned point against the nearest straight line of the analysed blade. The points need not be the same ones. Repeat with 5 and 15 layers and the table in section 4 becomes a measurement. Send me the text file.

Python, independent of the MATLAB code: `python3 verification/exported_blade_check.py bladegen_evidence/impeller_after_21.rtzt`.

## 7. Evidence

Code commit `3bbbcfe83a480002332522d8f963dfd449395bf9`, GNU Octave 8.4.0. **Not run in native MATLAB.** The evidence script and file list of PR 3 belong to its own candidate `35dfa2d` and will rightly report the files of section 3 as changed or added here.

| Check | Result | File |
|---|---|---|
| `testBladeGenExport` | **42 pass** | `results/85` |
| `runTests` | 162 pass, **2 known failures** (throat), 1 skip (MATLAB only) | `results/86` |
| `testSourceForms` | 49 pass, 1 `MISS` | `results/87` |
| `testInletChecks` | 99 pass, 3 `MISS` | `results/88` |
| The three older suites against the evidence of PR 3 | every test line the same | `results/77` to `79` |
| Exact comparison with `894f464`, ten cases | **0 of 273 fields differ** in each case (one changed file then: the README) | `results/89` |
| Seven baseline files | unchanged in Git | |
| Before and after, exported blade | sections 1 and 4 | `results/83`, `84` |

The test counts of the older suites do not change: the new tests are a suite of their own.

What the round trip tests: structure and flags; blade count; every point of every layer against the surface (tolerance 1.1·10⁻⁸ m, from the file's eight decimals); hub and shroud contours; wrap along the whole blade; thickness; straightness of each element; metal angles; mm and reversed $\theta$; 2 to 21 layers; tapered thickness; layer count through `meanlineSolve`; `.curve` files; damaged files. The old blend is a negative control and is rejected. Three designs: mode 1, mode 3, legacy forms.

This is numerical verification of a file. It validates no flow model.

## 8. Found on the way, not changed

- **Blade flanks.** A p. 146 and S p. 46 build the pressure and suction *surfaces* by straight lines too. The package puts the thickness normal to the camber at every span. Then the flanks are not ruled. The published way makes the blade up to 6.7 % thinner at mid span ($\zeta=0.21$) and the throat **1.44 % larger** [N], `results/84`. It would raise $A_{th}/A^*$ of the default design from 0.855 to 0.867. This touches the solver, so it is **your decision**.
- **Deswirl vanes.** `exportExitSystem.m` writes two layers with $\theta=y/r$. The same question arises between them. No analysis here uses a surface between those layers, so nothing contradicts it.

## 9. Decisions for you

1. **Thickness type** in BladeGen: *Normal to Camber Surface* with the present values (my advice), or its default type with `layerNormal`.
2. **Default number of layers:** keep 5 or go to 15.
3. **Flanks** as in section 8: follow A and S, or keep the present form and say so.
4. **Leading-edge ellipse ratio.** I found no source for it.

[tsg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/pdf/Ansys_TurboSystem_Users_Guide.pdf
[rtzt]: https://ansyshelp.ansys.com/public/views/secured/corp/v251/en/wb_bm/i346269909882346230939356.html
[blade]: https://ansyshelp.ansys.com/public/views/secured/corp/v251/en/wb_bm/bm_be_blade.html
[tg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/tg_user/i016457045820452615547.html
[vtf]: https://ansyshelp.ansys.com/public/views/secured/corp/v242/en/wb_bm/bm_vista_tf_refguide_appendices.html
