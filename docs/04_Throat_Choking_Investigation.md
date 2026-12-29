# 04 Impeller throat choking investigation

> **Legacy forms.** The numbers here were made with the defaults before [13](13_Default_Migration_Plan.md), now `sourceOptions('legacy')`. Where the text says "default", it means them.

> **Update, solver verification ([11](11_Solver_Verification.md)).** The corrected-design margins below (-12.0, -5.9, +5.4 % and every other row that follows the sources) came from audit code with errors of mine: a mean blade angle in the mid-passage area, different metal in inlet sizing and blade, the wrong blade length line, and "mode 3" designs that were not re-solved to PR 3.6. Current values for JetCat: **-14.5, -9.0 and +3.2 %** in mode 1, **-8.9, -5.1 and +3.0 %** in mode 3. The Sprint 1 margins, the causes and their order stand. Step-by-step reconciliation: [11 §10](11_Solver_Verification.md). The NASA columns were not recomputed (deferred).

## Answer

**Four fifths of the deficit or more comes from how the tool builds the blade, not from the duty.** The throat *calculation* is right. The *blade passage* it measures is
narrower than the cited method prescribes, through four modelling errors (F1, F2, F3, F6), and it uses a blade thickness that has no source (F5). The errors account for about half of the deficit and the thickness for about a third.

| | JetCat mode 1 | NASA preset mode 1 | JetCat mode 3 |
|---|---|---|---|
| Sprint 1 margin (MATLAB) | -33.6 % | -37.1 % | -23.1 % |
| same, independent code | -33.4 % | -36.9 % | -23.0 % |
| five departures from the sources removed | -12.0 % | -14.4 % | -8.2 % |
| + published thickness example (CR p. 649) | -5.9 % | -6.9 % | -2.7 % |
| + mean incidence +4° | **+2.1 %** | **+1.2 %** | **+3.7 %** |
| + incidence from Aungier's own limit instead (F7) | **+5.4 %** | **+11.0 %** | **+5.3 %** |

No tuning factor is used anywhere in this table. The last row depends on how Aungier's equation is read (section 5, F7, decision D7). What remains after the corrections is physical: the mean relative Mach number at the inlet is close to 1, so the leading edge
itself has almost no spare area. Real designs get their margin from incidence and thin inducer blades.

**Splitters alone do not solve it.** Added to the Sprint 1 impeller they give -17 % to -21 % (JetCat mode 1). They become useful after the corrections.

Values can differ by 0.1 between tables: some were run with 21 span layers, some with 41.

## 1. Definitions

| Term | Definition | JetCat mode 1 |
|---|---|---|
| Geometric throat area $A_{th}$ | minimum blade-to-blade distance on each span section, summed over the span, normal to the flow, all passages | 1852 mm² |
| Leading-edge area $A_{LE}$ | net passage area at the leading edge normal to the blade (CR 11.29) | 2677 mm² |
| Critical area $A^*$ | area at which 0.9 kg/s is just sonic in the relative frame | 2789 mm² |
| Contraction ratio $C_r$ | A 5-31: aerodynamic narrowing after the leading edge | 0.802 |
| Effective area $C_rA_{th}$ | | 1485 mm² |
| Throat margin | $A_{th}/A^*-1$ | -33.6 % |

## 2. Is the calculation right?

**2.1 Exact case.** Straight blades of constant thickness form a flat cascade with a known throat, $s\cos\beta-t$. `throatGeometry.m` reproduces it for 12 combinations (0 to 60°, 0 to 2 mm). Largest error 0.02 %.

**2.2 Independent calculation.** A Python code written from the published equations, with different numerical methods, agrees with the MATLAB within 0.8 % on each of 31 quantities per case, and within 0.3 points of margin.

**2.3 Other definitions of the throat** (same blade, mm² and margin):

| Method | JetCat | NASA | JetCat m3 |
|---|---|---|---|
| 3D minimum spacing | -33.4 % | -36.8 % | -22.9 % |
| A 7-50 to 7-53, stream-surface plane | -32.6 % | -36.1 % | -22.5 % |
| Channel theory, minimum of $\int(2\pi r\cos\beta-Zt)\,dn$ | -36.4 % | -40.3 % | -24.4 % |
| CR 11.29 with the passage thickness | -31.4 % | -34.0 % | -24.5 % |
| Critical flux evaluated at each radius separately | -32.7 % | -35.9 % | -22.4 % |
| With the total-pressure loss of a normal shock where $M'>1$ | -32.8 % | -36.5 % | -22.5 % |

All of them say choked by a similar amount. The result does not depend on the definition.

**2.4 Discretisation.** MATLAB, all resolutions refined together (16 times more inlet slices, 4 times more contour points, twice the span layers): -33.43 % and -36.86 %. The shift is below 0.3 points. The search window has no effect. Numerical error is not the cause.

**2.5 Published machine.** NASA CR-134782 describes a transonic inducer designed for the same flow, 0.907 kg/s, and a tip relative Mach number of 1.2. Its throat is defined exactly as here (Fig 18, p. 46). I rebuilt its inducer from the printed radii, blade angles (Fig 23), thickness (Fig 22) and
19 blades, and applied the same method:

| | $A_{th}$ | $A^*$ | Margin |
|---|---|---|---|
| Published geometry | 2627 mm² | 2625 mm² | **+0.1 %** |
| Blade angle read 1° wrong | 2572 to 2671 | | -2.1 to +1.9 % |
| Thickness read 0.1 mm wrong | 2586 to 2668 | | -1.4 to +1.6 % |
| **Same blade with this package's thickness rule** | 2095 | 2627 | **-20.3 %** |

So the method does not call a competent transonic design choked by tens of percent. It puts it at the limit, within reading accuracy. The same inducer with $0.02r_2\to0.04r_2$ blades
would choke by 20 %. The report has no measured choke flow, so this is a comparison with a design, **not experimental validation**.

## 3. Why the leading edge has no margin to give

The inlet is sized so that the net annulus passes exactly $\dot m$. If blade and flow were aligned at every radius, the area normal to the flow would be $A=\dot m/(\rho_1W_1)$, and

$$\frac{A}{A^*}=\frac{1}{M'}\left[\frac{2}{\gamma+1}\left(1+\frac{\gamma-1}{2}M'^2\right)\right]^{\frac{\gamma+1}{2(\gamma-1)}}$$

At the mean $M'_1=1.026$ this is **1.0006**: 0.06 % of spare area before anything narrows the passage. Everything between leading edge and throat must therefore *open* the passage, or at least not close it. In the code it closes.

Can the duty avoid $M'\approx1$? CR's mass-flow function (11.18, 11.19, p. 347) gives the lowest shroud relative Mach number for a given flow, speed and hub radius:

| | JetCat m1 | NASA preset m1 | JetCat m3 |
|---|---|---|---|
| Lowest possible, no blade metal | 1.18 | 1.30 | 1.11 |
| Lowest possible, with the present metal blockage (about 21 %) | 1.30 | 1.44 | 1.22 |
| This package | 1.31 | 1.46 | 1.20 |

A transonic inducer is unavoidable at this duty, and the package's inlet is already close to the optimum. CR p. 344 accepts 1.2 to 1.3 for high-flow stages; the NASA preset is above that.
Thinner blades also lower the Mach number.

## 4. Where the area goes

**Along the blade** (JetCat mode 1, fixed inlet, independent code):

| Step | Area | Margin | Loss |
|---|---|---|---|
| Leading edge without metal | 3453 mm² | +23.9 % | |
| Leading-edge metal, $Zt_{B1}\ell$ | 2682 | -3.8 % | 27.6 points |
| Camber and passage height up to the throat | 2473 | -11.3 % | 7.6 |
| Thickness ramp from 1.27 to 2.54 mm | 1857 | -33.4 % | 22.0 |

The inlet sizing compensates for the leading-edge metal by enlarging the eye. It cannot compensate for the ramp, which happens after it. **That is the mechanism of the choking:** the blade doubles in thickness within the first 10 % of its length, and that is where the throat lies ($\zeta=0.05$ to $0.10$).

**By cause.** The causes interact, so one-at-a-time effects do not add up. The Shapley value averages each effect over all orders of correction (64 designs per case). Points of margin:

| Cause | Finding | JetCat | NASA | JetCat m3 |
|---|---|---|---|---|
| Shroud stations not at equal meridional fractions | F1 | +7.1 | +7.1 | +4.2 |
| $L_B$ fixed at $r_2$ | F2 | +4.4 | +4.9 | +3.0 |
| Mid-passage area ignores blade metal | F6 | +3.5 | +3.4 | +3.3 |
| $W_2$ taken along the blade | F3 | +1.3 | +1.3 | +1.1 |
| $\lambda$ placed in the exit area | F4 | -0.7 | -0.5 | -0.7 |
| Blade thickness without a source | F5 | +12.0 | +13.8 | +9.3 |
| **Sum** | | -33.4 → -5.9 | -36.9 → -6.9 | -23.0 → -2.7 |

F4 makes the margin slightly worse when corrected. It is listed because it is a departure from the source, whatever its sign.

## 5. The findings

**F1. Shroud stations. Implementation error.** Blade elements must join hub and shroud points at the same fraction of meridional length (S p. 28; equal spacing p. 33-34 and App. B; A p. 131). `clampedSpline3` steps equally in the rotated abscissa. The file header claimed equal fractions. Index 0.10 is at 13.2 %, 13.8 % and 12.2 % of the shroud.
Hub and shroud of the same blade element are therefore displaced against each other.

**F2. Camber length. Published iteration not closed.** S figs 3.5 and 3.6 compute $L_B$ from the geometry inside the blade-count loop. The code keeps 63.5 mm. Generated: 82.2, 81.5 and 78.2 mm. $Z\propto1/L_B$.

**F3. Exit relative velocity. Inconsistent triangle.** See [01 §5](01_Mathematical_Foundation.md). 250.9 against 281.2 m/s.

**F4. Tip distortion.** See [01 §6](01_Mathematical_Foundation.md). S contradicts himself; A does not.

**F5. Thickness. Assumption without a source.** S p. 30 and A p. 118 leave the values to the designer.

| Blade thickness in the passage | at the hub | at the shroud (casing side) | leading edge |
|---|---|---|---|
| This package | $0.040\,r_2$ | $0.040\,r_2$ | $0.020\,r_2$ |
| CR example, p. 649 | $0.030$ | $0.010$ | not given |
| NASA CR-134782, Fig 22 | $0.030$ at 10 %, max. $0.053$ | $0.0075$ | $0.006$ hub, $0.003$ casing |

Most of the throat area is near the casing, where the package's blade is four to five times thicker than both published examples. In the "+ thickness" rows above I used CR's hub and casing values and assumed half of them at the leading edge.

**F6. Mid-passage area.** S (3.61) p. 34 removes blade metal and compares net areas. The code compares gross areas, so the passage is too low at mid length, and the spline carries this forward to the throat. Alone it costs 8 points.

**F7. Incidence limit missing.** A p. 117 warns that without a limit on incidence "designs for higher rotational Mach number" can be choked at the design flow, and gives eq (6-15) for impellers *and* vaned diffusers. The code raises the incidence for the diffuser only, by another criterion ($C_r$, sec. 9.4).
The equation is legible in the 1995 paper (95-GT-78, eq 12, p. 4), angles from tangent:

$$\sin\beta_1\ge1.2\,\frac{W_1}{a_1^{*\prime}},\qquad \sin\beta_3\ge1.2\,\frac{C_3}{a_3^{*}}$$

*As printed it cannot be right for this duty.* $W_1/a_1^{*\prime}$ is 1.023, 1.114 and 0.973, so $\sin\beta_1$ would have to exceed 1. It would also reject his own default inducer (30°, zero incidence) above $M'=0.39$, and his default vaned diffuser above $M_3=0.23$.

*With the meridional velocity it makes sense.* Replace $W_1$ by $W_1\sin\alpha_1'=C_{m1}$ and $C_3$ by $C_{m3}$:

$$\sin\beta_1\ge1.2\,\frac{C_{m1}}{a_1^{*\prime}}$$

It then starts to act at $M'=0.81$ and $M_3=0.78$, where choking begins to matter, and at $M'=1$ it leaves exactly 20 % flow margin at the leading edge. That is what the text says the limit is for.
**This reading is my inference, not a printed statement.** The most likely cause is a subscript $m$ or a $\sin\alpha'$ lost in print, in the paper and in the book. It needs your decision (D7). Section 6 shows what it gives. Output: `verification/results/09_new_sources.txt`.

**F8.** Mixing loss, see [03 item 6](03_Sprint1_Verification.md). No effect on the throat.

**F9. Ruled blade. Limitation of the published method.** S (3.54) sizes the inlet with an angle linear in radius. The straight-line blade does not have that angle at mid span. The real mean incidence is -2.3°, -2.3° and -1.8° instead of 0°.

## 6. Incidence

The tool sets the mean incidence to 0 and the shroud to a quarter of the hub. With the linear angle law this gives **-11.3° at the hub**: the blade there is far more tangential than the flow, which closes the passage. The sources point the other way:

- CR p. 352: hub incidence is often raised to enlarge the hub throat, but stays well below 10°.
- CR p. 386: more choke margin comes from widening the throat over the inner span, by hub incidence or curvature; 5 to 10° at the hub is seen in turbochargers.
- NASA CR-134782, Fig 20: +2° near the hub to about +4.4° at 80 % span, +4° at the tip.

| Mean incidence | 0° | 2° | 4° | 6° | 8° |
|---|---|---|---|---|---|
| Sprint 1, JetCat | -33.4 | -30.1 | -27.0 | -24.1 | -21.1 |
| Sources followed, JetCat | -12.0 | -9.3 | -5.6 | -2.2 | +0.7 |
| Sources + CR thickness, JetCat | -5.9 | -1.9 | **+2.1** | +6.1 | +10.0 |
| same, NASA preset | -6.9 | -2.6 | **+1.2** | +4.8 | +8.7 |
| same, JetCat mode 3 | -2.7 | +0.5 | **+3.7** | +6.5 | +9.5 |

**Incidence set by Aungier's limit, meridional reading.** The value is calculated from the inlet state, nobody chooses it:

| Geometry | JetCat | NASA | JetCat m3 |
|---|---|---|---|
| Sprint 1 | +7.2°: -22.3 % | +10.9°: -20.1 % | +6.8°: -15.2 % |
| Sources followed | +6.8°: -1.0 % | +10.4°: -0.9 % | +6.4°: -1.8 % |
| Sources + CR thickness | **+5.7°: +5.4 %** | **+9.2°: +11.0 %** | **+5.0°: +5.3 %** |
| hub / shroud incidence in the last row | +0.1° / 0.0° | +7.1° / +1.8° | +0.5° / +0.1° |
| $C_rA_{th}/A^*$ in the last row | 1.05 | 1.09 | 1.05 |

Three things follow. The limit does not rescue the Sprint 1 geometry, so F1 to F6 still come first. With the sources followed but the present thickness, all three cases sit just below zero. With thinner blades all three pass, and the hub incidence of the JetCat cases falls from -11.3° to about zero, inside CR's advice. $C_rA_{th}/A^*$ stays below the 1.1 at which A's choking loss disappears (5-32, p. 83).

At +4° the JetCat hub incidence is still -3.1°. **The model charges no loss for incidence**, so this table shows area only. Do not let an optimiser choose the incidence before a loss model exists ([07](07_Optimization_Readiness.md)).

## 7. Splitters (analysis only, nothing implemented)

Effective count $Z=Z_{FB}+Z_{SB}L_{SB}/L_{FB}$ (A 4-11, p. 57). The full blades alone set the first throat and the inlet blockage, and the inlet is re-sized for them. Equal numbers of full and splitter blades, $L_{SB}/L_{FB}=0.7$ (assumed):

| Margin | JetCat | NASA | JetCat m3 |
|---|---|---|---|
| Sprint 1 + splitters | 10+10: -16.6 % | 11+11: -20.3 % | 10+10: -10.6 % |
| Sources + splitters | 8+8: -3.5 % | 9+9: -6.2 % | 8+8: -0.7 % |
| Sources + CR thickness + splitters | 8+8: -1.9 % | 9+9: -3.9 % | 8+8: +0.7 % |
| the same, incidence +2° | 9+9: +1.4 % | 9+9: +0.3 % | 8+8: +4.0 % |
| the same, incidence +4° | 9+9: +5.6 % | 9+9: +4.3 % | 8+8: +7.2 % |

Splitters buy 3 to 4 points once the rest is right. Their leading edge forms a second throat, which CR p. 355 wants 10 to 15 % larger than the first. This estimate does not check it.

## 8. The sixteen questions

| Possible cause | Result |
|---|---|
| Throat definition | Correct, confirmed by the NASA report's own definition |
| Minimum distance algorithm | Correct, exact case within 0.02 % |
| Area integration and projection | Correct. Unprojected area is 8 % larger and is not used |
| Critical area formula | Correct, re-derived; equals a numerical maximum of $\rho W$ |
| Relative or absolute frame | Relative, correct. Rothalpy used, blade speed at throat rms radius |
| Stagnation or static quantities | Correct |
| Mean-line treatment of span | Local evaluation changes the margin by 0.7 points |
| Shock loss | 0.6 points |
| Blade count | **Too high by 3** (F2, F3) |
| Blade thickness | **Largest single cause** (F5) |
| Blade angle and incidence | **Closes the hub** (F7, F9) |
| Shroud and hub contour | **Two errors** (F1, F6) |
| Tip distortion | Small, opposite sign (F4) |
| Discretisation | Below 0.3 points |
| Contraction ratio | Not in the geometric margin. Would lower capacity further |
| Operating point, Mach number | Real: leaves 0.06 % at the leading edge |

## 9. Recommendation

1. **Correct F1, F2, F3 and F6.** They are departures from the cited method, not choices.
2. **Decide F4 and F8 together** (D4, D5).
3. **Replace the thickness assumption** by a sourced, tapered one (D6). A stress check must follow: thin blades at 532 m/s tip speed are not proven here. CR p. 649 gives the root-force formula.
4. **Set the incidence by Aungier's limit, meridional reading** (D7), if you accept that reading.
5. **Then add splitters.** Implemented first, they would be tuned to hide the errors above.

I expect the result to stay marginal: +3 % geometric margin for JetCat with the hypothetical reading of Aungier's limit, before any loss. A usable compressor needs more. The options are more incidence at the hub, splitters, or a lower speed (mode 3: 73 496 rpm instead of 80 000 rpm).
