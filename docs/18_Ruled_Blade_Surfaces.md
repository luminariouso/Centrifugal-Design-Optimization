# 18 Ruled pressure and suction surfaces: a selectable second form

Branch `dev/ruled-blade-surfaces`, from `894f464` (head of PR 3). Separate from PR 3, from the exporter and from Sprint 2A. 30 December 2026.
**Not the default. I propose no change of the default here.** Section 7 has what speaks for and against it.

Labels: **[P]** published, **[I]** interpretation of a published text, **[D]** derivation here, **[N]** number computed here. Nothing here is compared with a measurement.
A = Aungier (2000), scanned text layer. S = Schiff (2013).

## 1. Results

- **The published form is the ruled one.** A p. 146 and S p. 46 build the blade surfaces at hub and shroud and join corresponding points by straight lines. The package puts the full thickness normal to the camber at *every* span. That is a choice of this package.
- **The ruled blade is thinner between hub and shroud**, by up to 6.9 % at mid span near 20 % of the length. At hub, shroud and trailing edge nothing changes.
- **Throat area: +1.35 %** in mode 1, +2.08 % in mode 3, +0.8 to +3.2 % over 400 designs.
- **It does not solve the throat problem.** Mode 1 goes from $K=0.849$ to $0.861$, still choked. At zero requested incidence none of the 400 designs passes.
- **It helps some designs and costs others.** With $BL\le0.90$, 14 blades gain five designs and lose one. The larger throat lowers $W_{th}$, so inducer stall comes sooner. The point 64°/+14° with 14 blades is lost for that reason.
- **Stage results do not change at all.** The present loss model does not see the flanks.

![Ruled flanks](figures/18_ruled_flanks.png)

*(a) Mode 1, 80 000 rpm, 14 blades: thickness normal to the camber over the nominal thickness. (b) 14 blades at 62° inlet flow angle, 73 576 rpm: contracted throat area over the sonic area needed, $K$.*

## 2. What is published, what is derived

**[P] Published**
- Three-dimensional blades: surfaces found on the hub and shroud contours, corresponding points joined by straight lines, A p. 146; the same in S p. 46, after (4.49).
- Thickness normal to the mean blade surface, A section 7.5, (7-40) to (7-46), p. 145-146. Both forms do this at hub and shroud.

**[D] Derived.** With $\mathbf T$ the unit normal of the camber surface and $t$ the thickness:

| | Flank at span fraction $f$ |
|---|---|
| package, `'normal'` | $\mathbf X(f)\pm\tfrac12\,[(1-f)t_h+f\,t_s]\,\mathbf T(f)$ |
| published, `'ruled'` | $(1-f)\left[\mathbf X_h\pm\tfrac12t_h\mathbf T_h\right]+f\left[\mathbf X_s\pm\tfrac12t_s\mathbf T_s\right]$ |

- **Same camber.** The mid point of the ruled flanks is $(1-f)\mathbf X_h+f\mathbf X_s$ too. So blade angles and incidence stay exactly as they were.
- **Thinner blade.** What is left normal to the camber is
$$t(f)=(1-f)\,t_h\,\mathbf T_h\!\cdot\mathbf T(f)+f\,t_s\,\mathbf T_s\!\cdot\mathbf T(f)\ \le\ (1-f)t_h+f\,t_s.$$
- **Leading edge.** The line elements are radial there, and the normals turn with the blade angle:
$$t(f)=(1-f)\,t_h\cos(\beta-\beta_h)+f\,t_s\cos(\beta_s-\beta).$$
- **Trailing edge.** Hub and shroud have the same blade angle, the normals are parallel, nothing changes.

**[I]** Neither text says how much the blade thins between the walls, or that it matters.

## 3. How to select it

```matlab
d = meanlineSolve(meanlineConfig(1,'model','jetcat','opts.geom.flanks','ruled'));     % default: 'normal'
```

| File | Change |
|---|---|
| `meanlineConfig.m`, `geometryArgs.m`, `impellerGeometry.m` | the option; the default leaves no trace in the geometry |
| `bladeSurface.m` | the two forms; `t_layer` holds the thickness that is left |
| `impellerThroat.m` | throat from the chosen flanks, leading-edge area with the thinner metal |
| `leadingEdgeIncidence.m` | net annulus and blade-normal area of the generated blade |
| `ruledThickness.m`, `testRuledSurfaces.m` | new |

**One blade everywhere.** Throat, inlet check, surface table and contraction ratio take the same flanks. The contour design, S (3.61), and the inlet sizing keep the nominal thickness: they come before the blade exists.

## 4. Geometry and throat [N]

| | Mode 1, 80 000 rpm, 14 blades | | Mode 3 as configured, $r_2=74.27$ mm, 15 blades | |
|---|---|---|---|---|
| | package | ruled | package | ruled |
| Least thickness over nominal | 1 | **0.9315** at $\zeta=0.20$, mid span | 1 | **0.9430** at $\zeta=0.18$ |
| Largest shift of a flank | | 0.119 mm | | 0.099 mm |
| Throat area $A_{th}$, mm² | 2382.43 | 2414.66 (**+1.35 %**) | 2717.97 | 2774.58 (**+2.08 %**) |
| $A_{th}/A^*$, geometric | 0.8547 | 0.8658 | 0.8601 | 0.8773 |
| $K=C_rA_{th}/A^*$, generated blade | 0.8489 | 0.8612 | 0.8406 | 0.8618 |
| Net inlet annulus, mm² | 5250.89 | 5274.40 (+0.45 %) | 5142.46 | 5168.43 (+0.51 %) |
| Stall ratio | unavailable | unavailable | unavailable | unavailable |
| Pressure ratio, efficiency, work | | identical | | identical |

**Two independent checks.** Your reviewer found +1.35 %, 6.67 % thinner and 0.855 → 0.866 with his own method. My Python check on the exporter branch gives **+1.44 %**.
- *Thickness:* both measure the distance between corresponding points (6.7 %). The table has the part normal to the camber (6.9 %).
- *Area:* the gaps in MATLAB and Python agree within 7 µm at all 21 spans. The rest comes from *where* the shortest line sits: its minimum is flat near the shroud, and that shifts the area strips. **So a throat area is known to about 0.1 %, no better.**

## 5. Feasibility over fixed blade counts [N]

80 designs per count: inlet flow angle 46 to 64°, requested incidence 0 to 14°, 73 576 rpm, D1 to D4. Same limits as in Sprint 2A (its document 17, on its own branch): $K\ge1$, $D_{eq}\le2$, $W_2/W_1\ge0.65$, stall ratio below 1.75, rake found. $C_{m1}$ for the stall ratio is solved on the net annulus of each blade.

**Unchanged in all 400 designs:** loading, pressure ratio, efficiency, $D_{eq}$, exit state, incidence. Difference exactly zero.

| Blades | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|
| Change of $A_{th}$, % | 0.8 to 1.9 | 0.9 to 2.2 | 1.2 to 2.6 | 1.4 to 2.9 | 1.6 to 3.2 |
| Change of $K$, % | 0.8 to 2.1 | 1.0 to 2.5 | 1.3 to 3.1 | 1.7 to 3.4 | 1.9 to 4.0 |
| Flow passes, $K\ge1$ | 36 → 40 | 24 → 33 | 18 → 23 | 9 → 18 | 5 → 11 |
| **Stalled**, 1.75 or more | 3 → 5 | 1 → 3 | 0 → 1 | 0 → 0 | 0 → 0 |
| **All limits, $BL\le0.90$ (sizing)** | 0 → 0 | 1 → 3 | **18 → 22** | 9 → 18 | 5 → 11 |
| All limits, $BL\le0.80$ | 0 → 0 | 0 → 0 | 0 → 0 | 7 → 12 | 5 → 11 |
| All limits, $BL\le1.00$ | 15 → 15 | 23 → 30 | 18 → 22 | 9 → 18 | 5 → 11 |
| Also $K\ge1.1$, $BL\le0.90$ | 0 → 0 | 0 → 0 | 1 → 2 | 0 → 1 | 0 → 0 |
| **Largest $K$ at zero requested incidence** | 0.926 → 0.933 | 0.911 → 0.920 | 0.894 → 0.906 | 0.876 → 0.890 | 0.855 → 0.873 |

- **More blades gain more:** more metal, and more of it goes.
- **About one blade's worth.** At 62°/+8°, 14 ruled blades have $K=1.0363$, 13 blades of the package 1.0369.
- **Less incidence is needed to pass the flow,** by 1.0 to 1.4° with 14 blades between 60 and 64°. Example: 62° needs +7.3° today and +6.1° ruled.
- **Lost to stall:** 12 blades at 60°/+14° and 62°/+12°, 13 blades at 62°/+14° and 64°/+12°, **14 blades at 64°/+14°** (1.717 → 1.811).
- **Zero requested incidence, your reference, never passes** in either form, whatever the loading ceiling.

| Check points | $K$ | Stall ratio |
|---|---|---|
| 54°/0°, 13 blades (next to the reference design) | 0.9083 → 0.9177 | unavailable |
| 62°/+6°, 13 blades | 0.9979 → 1.0135 | unavailable → 1.371 |
| 62°/+8°, 14 blades | 1.0129 → 1.0363 | 1.370 → 1.481 |
| 64°/+14°, 14 blades | 1.1034 → 1.1372 | 1.717 → **1.811** |

**How sensitive the point 62°/+8° is.** A choking loss with the seventh power reacts strongly between $K=1.01$ and $1.04$. So the flank form will matter once the loss set of Aungier (2000) is in use. Today it changes no efficiency.

## 6. Into CAD

- **Do not export BladeGen files from this branch.** It starts from PR 3 and still has the old exporter with the wrong camber between hub and shroud. The correction is on `dev/bladegen-export-geometry`.
- **Both branches merge without conflict.** I tried it in a scratch copy and pushed nothing. The meanline file then carries the ruled blade by itself: same camber, and the thickness that is left at each layer. Read back, the flanks are within **0.005 mm** of the ruled ones [N].
- **Open before use:** the return check of that branch compares with the *nominal* thickness. It rejects a ruled blade until it reads the thickness from `bladeSurface.m`. That is one line, tested in the scratch copy.
- **In BladeGen: unverified.** Camber layers and thickness *Normal to Camber Surface* should rebuild it. Only a round trip shows it. The safe route is the profile file for TurboGrid, which holds the flanks themselves.

## 7. For and against, no recommendation yet

| For `'ruled'` | Against, or open |
|---|---|
| Both design references describe it | The blade is thinner than the nominal 1.27 to 2.54 mm between the walls. Strength was not checked |
| Straight lines between hub and shroud suit flank milling [I] | Whether your process needs that is not known here |
| One definition for hub and shroud sections | Every throat number of documents 11 to 17 belongs to the present form |
| | Five designs of the maps are lost to stall, the only 14-blade point with $K\ge1.1$ among them |
| | CFD of the present form should come first: one change at a time, as your reviewer advises |

**What would settle it:** the BladeGen round trip, and the thickness that manufacture and strength require.

## 8. Evidence

GNU Octave 8.4.0. **Not run in native MATLAB.** Code commit `f00e2650df25827c71a2b19c76e488b076e170e4`.

| Check | Result | File, `verification/results/` |
|---|---|---|
| `testRuledSurfaces` | **14 pass** | `90` |
| `runTests` | 162 pass, **2 known failures** (throat), 1 skip (MATLAB only) | `91` |
| `testSourceForms` | 49 pass, 1 `MISS` | `92` |
| `testInletChecks` | 99 pass, 3 `MISS` | `93` |
| Exact comparison with `894f464`, default flanks | **0 of 273 result fields differ** in 8 named configurations and in the defaults of modes 1 and 3 | `94` |
| Seven baseline files | unchanged in Git | |

`94` also counts 12 differing *options*: the new entry `opts.geom.flanks`, which the old revision does not have, and four default cases that find no partner for that reason.

`testRuledSurfaces` checks that the flank points lie on straight lines, that hub, shroud, camber and stage do not change, that throat, inlet check and surface table agree, that the closed form of section 2 holds, and that the default form fails the straight-line test.

```
octave-cli --eval "addpath('investigation'); feasibilityMap('m/ruled_Z14.json', {}, 73576.15382, 46:2:64, 0:2:14, 14, {'opts.geom.flanks','ruled'});"    # 12 to 16; without the last argument: map_Z14.json
python3 investigation/ruledFlanks.py normalDir ruledDir ruled_flanks.csv > ruled_flanks.txt
```
Results: `investigation/results/ruled_flanks.txt`, `ruled_flanks.csv` (400 designs, SI units, angles in degrees).

## 9. Decision for you, after your review

Keep `'normal'`, or adopt `'ruled'` for the thesis baseline. If you adopt it: new baselines in their own commit, throat numbers of the earlier documents repeated, and the return check extended.
