# Centrifugal compressor preliminary design package

MATLAB implementation of the Aungier (1995/2000) preliminary design method
as codified in the Schiff/LURC thesis, plus the chapter 6 vaneless diffuser.

> **Audit of Sprint 1, 27 December 2026.** Read [docs/04](docs/04_Throat_Choking_Investigation.md) and
> [docs/08](docs/08_Engineering_Decision_Log.md) before using any geometry. Both presets choke at the
> impeller throat, mostly because the blade passage is built narrower than the cited method prescribes.
> The presets are not validated against experiment ([docs/06](docs/06_Verification_and_Validation.md)).
>
> **Solver verification.** With the published forms D1 to D4 (`cfg.opts.source`) the package reproduces
> Schiff's printed example. JetCat still chokes. Read
> [docs/11](docs/11_Solver_Verification.md) first: it corrects several statements of the audit.
>
> **Inlet checks.** The blade that is built has 1 to 3 deg less incidence at the mean radius than the
> sizing requests. Designs that rest on the D7 hypothesis are *exploratory* and kept out of the ordinary
> ranking. The model has no incidence loss, so efficiencies are **not ranked across incidence settings**
> ([docs/12](docs/12_Inlet_Verification.md)).
>
> **Defaults.** D1 to D4 together are the package defaults ([docs/13](docs/13_Default_Migration_Plan.md):
> before and after, evidence, back out). The former defaults have a name, `sourceOptions('legacy')`.
> **The numbers in this README and in docs 01 and 03 to 07 were made with the legacy forms**, unless a table says otherwise.

## Documentation

| | |
|---|---|
| [01 Mathematical foundation](docs/01_Mathematical_Foundation.md) | derivations, worked JetCat example |
| [02 Equation traceability](docs/02_Equation_Traceability.md) | every equation, its source page and its function |
| [03 Sprint 1 verification](docs/03_Sprint1_Verification.md) | each correction against the 5 December baseline |
| [04 Throat choking](docs/04_Throat_Choking_Investigation.md) | why the impeller chokes |
| [05 Numerical methods](docs/05_Numerical_Methods.md) | iterations, tolerances, grid study |
| [06 Verification and validation](docs/06_Verification_and_Validation.md) | what is and is not proven |
| [07 Optimisation readiness](docs/07_Optimization_Readiness.md) | what the efficiency reacts to |
| [08 Decision log](docs/08_Engineering_Decision_Log.md) | implemented changes, open decisions |
| [09 Model limitations](docs/09_Model_Limitations.md) | |
| [10 Flowchart](docs/10_Code_Flowchart.md) | |
| **[11 Solver verification](docs/11_Solver_Verification.md)** | published forms D1 to D7, Schiff's example, JetCat modes 1 and 3, what was run |
| **[12 Inlet verification](docs/12_Inlet_Verification.md)** | requested against generated incidence, its two terms, separated status, comparison rule, throat ratios, baseline checks |
| **[13 Default migration](docs/13_Default_Migration_Plan.md)** | D1 to D4 as defaults: before and after, evidence, open points, back out |
| **[14 Impeller losses, investigation](docs/14_Impeller_Loss_Investigation.md)** | Sprint 2A: loss accounting, incidence, feasibility, transonic limits, proposed framework. Nothing implemented |
| **[15 Aungier 1995 against 2000](docs/15_Primary_Source_Verification.md)** | Sprint 2A: primary-source check, inlet station, metal, shock, incidence, mixing; corrected throat ratios. Nothing implemented |
| **[17 Inlet, blade count, stations](docs/17_Inlet_Blade_Count_and_Stations.md)** | Sprint 2A: continuity on the generated blade, corrected loading, fixed-count maps for three loading ceilings, averaging, correction factor, station of each loss; answers to two independent reviews |
| **[19 Aungier (2000) on the page](docs/19_Aungier_2000_Printed_Pages.md)** | every equation of the loss model read on the page image, what differed, misprints in the book, one open point |
| **[20 Closed impeller analysis](docs/20_Closed_Impeller_Analysis.md)** | trial of his analysis for a fixed blade, replaced by 21 |
| **[21 Fixed impeller analysis](docs/21_Fixed_Impeller_Analysis.md)** | the optional function `impellerAnalysis.m`: exit state of a finished blade, two readings of (5-25), separate flags, the omitted curvature correction |
| **[22 Impeller to vaneless diffuser](docs/22_Impeller_to_Diffuser_Interface.md)** | the optional function `stageAnalysis.m`: interface behind the fixed impeller, both readings of (5-25) at the vaneless exit, conservation, differences to Aungier's section 5.4 |
| **[23 Radial-to-axial exit](docs/23_Radial_to_Axial_Exit.md)** | the vaned exit system on a fixed geometry: why the vane angle is 33 to 34°, stall, the 175 mm envelope, crossover diffusers, audit of the sizing against the printed book |
| [references.bib](docs/references.bib), [verification/](verification/README.md) | |

## Running it

The defaults are the published forms D1 to D4. Name the formulation when a result must not depend on the defaults,
for example in the thesis:

```matlab
addpath('verification')
s = sourceOptions('thesis');               % or 'legacy', the defaults before docs/13
design = meanlineSolve(meanlineConfig(1, 'model', 'jetcat', s{:}));
formulationOf(design.cfg)                  % read back what was really used
meanlineReport(design, 'Sections', {'checks', 'accept'})
```

Tests: `runTests` protects the defaults and the four frozen older baselines, `testSourceForms` the formulations by name,
`testInletChecks` the inlet checks, the status rules and the baseline comparison itself,
`testImpellerAnalysis` and `testStageAnalysis` the optional analyses below. A comparison run never writes a
baseline, and no command replaces one.

Optional, and never called by the solver: `out = impellerAnalysis(design, 'Verbose', true)` asks which exit state the loss
model of Aungier (2000) allows for the finished blade ([docs/21](docs/21_Fixed_Impeller_Analysis.md)). It changes nothing in the design.
`stageAnalysis(design, 'Verbose', true)` carries that exit state into the vaneless diffuser, and with
`'Exit', exitGeometry(design)` through a fixed radial-to-axial exit system ([docs/22](docs/22_Impeller_to_Diffuser_Interface.md),
[docs/23](docs/23_Radial_to_Axial_Exit.md)).

```matlab
design = runMeanline;              % interactive, all three modes
```

or, without prompts — which is how everything else reaches the pipeline:

```matlab
cfg    = meanlineConfig(1, 'model','jetcat');
design = meanlineSolve(cfg);
meanlineReport(design);
```

```matlab
runTests                           % regression suite, both cases
S = sweep('opts.outer.BLmax', 0.7:0.05:1.0);     % geometry sweep
R = sensitivityStudy('N', 70000, 90000, 2500);   % efficiency/PR sensitivity
```

## Structure

| Layer | Files | Role |
|---|---|---|
| Entry | `runMeanline` | prompts only |
| Config | `meanlineConfig` | builds and validates `cfg`; mode 3 calls `designPoint` |
| Solve | `meanlineSolve` | **pure** — `cfg` in, `design` out, no printing |
| Report | `meanlineReport` | all console output |
| Harness | `runTests`, `sweep`, `sensitivityStudy`, `designStatus` | regression, sensitivity, and what a design may be used for |
| Physics | `thermoCalc`, `aungierHead`, `impellerChain`, `impellerDesign`, `iterateInletSizing`, `endwallIncidence`, `impellerOuterLoop`, `impellerGeometry`, `clampedSpline3`, `impellerTipTransition`, `vanelessDiffuser`, `designPoint`, `exportBladeGen`, `bladeThickness`, `bladeSurface` | — |
| Support | `gasProperties`, `reportConvergence` | single fluid source, uniform loop reporting |

`attic/` holds superseded drafts (`Meanline_V4`, `Meanline`, `Aungier_Main`,
`Meanline_V1.asv`). Nothing on the path references them.

## Why solve is pure

`meanlineSolve` neither prompts nor prints. That is what makes `sweep` and
`runTests` possible: both are loops over `cfg`, not edits to a driver. It is
also why the inlet table is now self-consistent — reporting happens once,
from the final struct, so the pass-1 and pass-2 inlet states can no longer
be mixed in one table.

## Reaching every knob

Parameters that used to be hardcoded `inputParser` defaults inside modules
now live in `cfg.opts` with the same values. Override by dotted path:

```matlab
cfg = meanlineConfig(1, 'model','jetcat', ...
                     'opts.outer.BLmax', 0.85, ...
                     'opts.diffuser.k',  0.015);
```

Groups: `opts.inlet`, `opts.outer`, `opts.geom`, `opts.diffuser`,
`opts.designPoint`, `opts.export`, `opts.vaned`, `opts.exit`, `opts.casing`,
`opts.deswirl`, `opts.loss`, `opts.corr`, `opts.work`, `opts.throat`.
For a one-variable study of efficiency and PR, use `sensitivityStudy`
(below).

## Run modes

1. Built-in validation case (`'model'` = `jetcat` | `nasa`)
2. User input — `r2` and `N` given
3. PR-target — `r2` and `N` solved by `designPoint` at maximum `eta_p`,
   subject to `opts.designPoint` limits

Mode 3 resolves the geometry inside `meanlineConfig`, so by the time `cfg`
reaches `meanlineSolve` all three modes look identical to the solver.

## Static checking without MATLAB

`checkPackage.py` verifies block balance, call arity, option-name validity
and the MATLAB script rule that local functions must come last:

```bash
python3 -I checkPackage.py .
```

It was validated by confirming it flags both defects that were present in
the pre-restructure package.

## Blade thickness laws

`bladeThickness.m` provides three laws, selected by
`opts.geom.ThicknessLaw`:

| Law | Spanwise | Streamwise | Source |
|---|---|---|---|
| `schiff` (default) | uniform | linear LE ramp over 10% | Schiff sec. 3.1; Aungier sec. 7.5 |
| `tapered` (**recommended**) | linear taper, hub thick | elliptical LE blend | Casey & Robinson eq. 19.1, sec. 14.5.2 |
| `naca66` | linear taper | NACA 66-006 fit | Aungier eqs. 9-30/9-31 — **see scope warning** |

`schiff` is the default so existing results reproduce bit-for-bit (a
regression test asserts this). `tapered` is the law to use for new work:
it tapers thickness from hub to shroud, which cuts the centrifugal root
force — about 35% for the default taper ratio of 0.40, worth roughly 24%
extra tip-speed margin at fixed root stress — and reduces shroud blockage
where the relative Mach number is highest.

`naca66` carries a scope warning: Aungier presents eqs. 9-30/9-31 in
chapter 9 for **vaned diffuser vanes**, not impeller blades, and the
profile closes near-knife-thin at the trailing edge. It is implemented for
comparison only.

```matlab
cfg = meanlineConfig(1, 'model','jetcat', ...
                     'opts.geom.ThicknessLaw', 'tapered', ...
                     'opts.geom.TaperRatio',   0.40, ...
                     'opts.geom.tB1', 0.4e-3, 'opts.geom.tB2', 1.2e-3);
```

Thickness feeds the passage blockage, so changing the law moves `b2geo`,
the inlet blocked area and the shroud contour. The span-effective
thickness used for blockage is the exact hub/shroud mean, which is exact
(not an approximation) for a linear spanwise distribution.

The taper is threaded consistently end to end:

- `iterateInletSizing` uses the local spanwise thickness in its eq. (3.56)
  march, so the inlet and the geometry stage size the same leading edge
  from the same metal area. `meanlineSolve` forwards one taper value to
  both — they cannot disagree.
- `exportBladeGen` interpolates thickness across the `.rtzt` spanwise
  layers, so the taper reaches BladeGen rather than being flattened to a
  single column.

## Blade surfaces

`bladeSurface.m` builds the pressure and suction sheets by imposing the
thickness **normal to the blade mean surface**, per Aungier §7.5:
*"The blade thickness must be imposed on the mean line coordinates in a
direction normal to the mean blade surface."*

- **B** (line element) is analytic, Aungier eq. (7-42) — exactly the ruled
  generator `impellerGeometry` already builds.
- **S** (mean-line tangent) is differentiated numerically from the
  generated camber instead of using the closed-form eq. (7-41), whose
  scan is garbled. The cross product `T = S × B`, the normalisation and
  the ±t/2 offset are Aungier's method unchanged.

This matters quantitatively: the true surface normal deviates **10–40°**
from a purely tangential offset along the blade, so offsetting by hand in
CAD understates thickness by up to **24%** near the trailing edge, where
rake is largest. Regression tests assert that the gap between the two
sheets equals the intended thickness and that the normals are unit length,
both to 1e-12.

Output lands in `<name>_blade_surfaces.csv` (layer fraction, ζ, side, xyz,
thickness).

## Source-verified corrections

Every departure from the printed thesis is verified against Aungier's
original text and listed here. Runtime assertions or regression tests
guard each one.

| Item | Thesis | Aungier (primary) | Effect |
|---|---|---|---|
| eq 3.20 / 6-5, ln φ coefficient | `0.22` | **`0.022`** | λ 1.58 → 1.10; tip blockage 37.6% → 9.4%; **b2 −28.6%** |
| eq 3.36 / 6-17, cubic coefficient A | `−4(β2 − β̄h + β1h)` | **`−4(β2 − 2β̄h + β1h)`** | hub cubic now meets its own BCs |
| eq 3.55, incidence ratio | `i1s = 4·i1h` | **`i1s = 0.25·i1h`** (§6.5) | mean incidence −7.4° → 0° |
| eq 3.29/3.31, backsweep sign | implies forward sweep | **eq (4-3)** `1 − λφ2 cot β2,tan` | backswept, not forward |
| eq 6.39, hub constant A | `−z2h − Br2 − Cr2²` | `z2h − Br2 − Cr2²` | hub meets the impeller tip |

## Sprint 1 corrections (2026-12-20)

Correctness fixes from the 20 Dec external review (tracker IDs in
brackets). Every one has an `opts.compat.*` switch; with all of them set
to `'legacy'` the package reproduces the 5 Dec checkpoint to 1e-12
(`runTests`: `all compat legacy == 2026-12-05 package`), and the 24 Nov
and pre-24 Nov fixtures still reproduce with the same switches. That is
the proof that each correction is the only thing that moved its numbers.

| Item | What was wrong | Correction and source | Switch |
|---|---|---|---|
| ER-17 (REQ-008) | Shroud spline: end-slope term of M2 divided by (X3−X2) | (X3−X1), from slope continuity at the interior knot of the clamped spline, Aungier (7-15)-(7-20). Now `clampedSpline3.m`, unit-tested | `shroudSpline` |
| ER-05 (REQ-036) | Outer loop kept a real ZI; inlet re-run at `round(ZI)`, so slip and blockage used a non-integer count and BL could exceed BLmax (JetCat: 16 blades, BL 0.925) | ZI = ceil(free ZI) = smallest count with BL ≤ BLmax (thesis eqs 3.32-3.33); inlet re-sized and β2, σ, λ re-converged at that count (`impellerOuterLoop 'ZFixed'`) | `bladeCount` |
| ER-04 (REQ-036) | Mode-3 selector used zero prewhirl, its own tB1 = 0.02·r2max, default outer options, no size correction; optimised inlet angle never reached cfg | Selector evaluates every candidate with `impellerChain`, the final solve's own code; optimised α′1 carried into cfg | `selector` |
| ER-08 (REQ-033) | Diffuser started from the blocked core (ρ2, Cm2) on the full width 2πr2·b2geo: Q = 1.25 (JetCat), 1.26 (NASA) | Mixed-out transition, `impellerTipTransition.m`: mass, angular momentum, energy and meridional momentum, Johnston & Dean (1966) sudden expansion. Low-Mach limit checked against Borda-Carnot. `'massAngMom'` (P0 held, Aungier sec 9.4) kept as an option | `diffuserInlet` |
| ER-03 (REQ-035) | Inlet convergence read from a field never written, defaulting to true | Read `state.converged` for both inlet passes; outer (free and integer), size-correction residual and diffuser march added to `design.converged` | — |
| ER-10 | Choked vaneless march still labelled as the diffuser exit | `diffuser.complete`; fails convergence and acceptance | — |
| ER-19 | `ex.choked` hard-set false | `ex.choked = C_r·A_th/A* ≤ 1` (Aungier 5-31/5-32); `ex.marchesComplete` | — |
| ER-06, ER-10, ER-19 (REQ-034) | Limits checked on the seed, not the final state; infeasible designs reached CAD export | `design.accept`: every limit on the FINAL state, each with value, limit and source. Failing designs are written only to `<dir>/REJECTED_<name>/` with `REJECTED_reasons.txt` (`opts.accept.onFail`) | — |
| ER-18 | MATLAB string keys ignored by `getOpt` | Strings converted to char at entry (`meanlineConfig`, `sensitivityStudy`) | — |
| ER-12 | Fixtures were Octave text files | All fixtures MATLAB binary; `runTests` saves binary in both environments | — |
| ER-21 (part) | Size-correction loop stopped after 6 passes silently | Residual stored, `corr.converged` | — |

**Decisions recorded (Jay, 2026-12-20).** Diffuser inlet = mixed-out;
acceptance choke criterion = geometric margin > 0 (`opts.accept.choke`,
`'aungier'` available); failing designs export to `REJECTED_<name>/`.

**Acceptance gate** (`opts.accept`, report block `--- ACCEPTANCE GATE ---`):
convergence of every loop; BL ≤ BLmax at the integer count; impeller
throat (geometric, Aungier or off); user-set `opts.designPoint` limits
(r2max, Nmax, M1s_max, deHaller_min) on the final state; stage PR match in
mode 3; diffuser-inlet continuity; vaneless march complete; and for the
vaned exit system: march completion, vane throat not choked and clearing
CrMin, sizing feasible, 2θc/L limits, casing, bend area check, combustor
swirl/Mach (REQ-011) and deswirl DF.

**Effect on the validation cases** (mode 1, vaneless, all corrections on):

| | JetCat 5 Dec → now | NASA 5 Dec → now |
|---|---|---|
| ZI (free → built) | 16.45 → **17** (was 16) | 17.19 → **18** (was 17) |
| BL at built count | 0.925 (over BLmax) → 0.864 | 0.910 (over BLmax) → 0.850 |
| β2 | −32.82° → −33.09° | −33.43° → −33.81° |
| diffuser inlet Q | 1.251 → **1.000** | 1.265 → **1.000** |
| diffuser inlet Mach | 1.017 → 0.946 | 1.096 → 1.022 |
| mixing loss at the tip | — → 0.92 % P0 | — → 1.07 % P0 |
| PR_stage | 4.396 → 4.340 | 5.840 → 5.742 |
| η_p,stage (vs Aungier target) | 0.8411 → 0.8338 (+1.1 pt) | 0.8265 → 0.8186 (−0.6 pt) |
| throat margin_geo | −32.6 % → −33.6 % | −35.6 % → −37.1 % |

The throat gets slightly *worse*: the spline fix gains ~1.5 points, but the
extra blade that BLmax requires adds metal at the throat. Splitter blades
(Sprint 2) reduce the metal at the throat, but the December 2026 audit found
that they do not clear the choking on their own (docs/04, section 7).

**Mode 3** (JetCat duty, r2max 63.5 mm), reproducing the review's figures:
margin −31.25 % (5 Dec) → −25.45 % with the selector fix alone (review:
−25.48 %) → **−23.12 %** with all corrections (review, spline + angle:
−23.01 %). α′1 54.1° instead of 60°. Still not accepted: the throat
chokes. The audit recommends correcting the geometry before Sprint 2
(docs/08, D8). The mixed-out transition is kept (docs/11, section 6).

**Not changed in Sprint 1** (tracked): splitters (REQ-007), choke margin
as a mode-3 search constraint by default, hard vs advisory limit table
(REQ-038), pressure-matched outer search (REQ-032), NASA preset (ER-13/28),
calibration at preset conditions (ER-23).

## Implementation bug fixed (2026-10-17)

`vanelessDiffuser.m`: the nested helper `aCloc` declared its finite-difference
step as `h = 1e-7*r2`. Nested functions share the enclosing workspace, so that
assignment silently overwrote the **RK4 march step** `h = (r5/r2 - 1)/Nstep`
set just above the loop. On the first RHS evaluation the march step collapsed
from 2e-3 to 6.35e-9 and the integration advanced from r/r2 = 1.000000 to
1.000003 over all 401 stations — the diffuser returned its inlet state
unchanged, Cp = 2e-6, and the reported `PR_stage` was really the impeller-only
value. This is NOT an Octave quirk: MATLAB shares nested-function workspaces
the same way. The step is now named `hs`.

Effect on the JetCat case: M 1.0167 -> 0.4446, static p 226.3 -> 342.9 kPa,
Cp 0.000002 -> 0.5539, wrap 0.00 -> 55.13 deg, `PR_stage` 4.6185 -> 4.1515.
No other reference value moved. Baseline regenerated.

## Throat and choke margin (added 2026-11-11)

`impellerThroat.m` runs for every design (`opts.throat.enabled`) and reports
the throat area, choke margin and inducer stall indicator in the report's
`--- IMPELLER THROAT AND CHOKE ---` block and in `design.throat`.

| Piece | Method | Source |
|---|---|---|
| Throat area (primary) | min blade-to-blade distance per stream surface from the 3D surfaces, strips projected onto the passage direction — `throatGeometry.m` | C&R sec. 11.5; Aungier sec. 7.6, eqs (7-50)–(7-53) |
| Throat area (cross-check) | leading-edge estimate, Σ(πD/Z·cos β − t) | C&R eq (11.29) |
| Choke flow | rothalpy → sonic throat state → A ρ\* a\* at the throat rms radius | C&R eqs (11.30)–(11.34) |
| Aerodynamic throat | C_r = √x capped at 1 − (x−1)², x = A_LE/A_th | Aungier eqs (5-31), (5-62) |
| Choke criterion | CrRatio = C_r A_th/A\* ≥ 1.1 (choking-loss onset) | Aungier eq (5-32) |
| Inducer stall | W₁s/W_th ≥ 1.75 | Aungier eq (5-29); p. 153 |

**A₁ in (5-31).** Aungier defines A as "an area inside the blade passage"
and measures β from tangent, so A₁ sin β₁ is the inlet passage area net of
metal, projected normal to the blade — summed over the span, that is exactly
C&R's eq (11.29). Hence x = A_LE/A_th, the leading-edge-to-throat contraction.

**The leading-edge estimate is not conservative.** It assumes the throat is
the leading edge. Here the throat sits at zeta 0.06–0.10, where the `schiff`
ramp has already doubled the blade thickness: the ramp adds ~720 mm² of metal
across the inlet span, and A_LE − 720 ≈ the 3D throat. So `designPoint`
evaluates the throat with a full solve per candidate, not with (11.29).

**Mode 3 constraint.** `opts.designPoint.chokeCheck` = `'off'` (default) |
`'geometric'` (margin_geo > 0) | `'aungier'` (CrRatio ≥ 1.1). Anything but
`'off'` runs a full solve per candidate (about 20 s in Octave).

**Current finding — both validation designs choke.** Geometric margin
−31.8% (jetcat) and −35.1% (nasa); no point on the mode-3 duty locus passes.
This is the generated geometry, not the duties: the inducer is sized near
sonic (M₁s 1.30) and the thickness ramp then closes the throat. The regression
suite keeps `DESIGN: flow passes geometric throat` failing deliberately until
the geometry is fixed. The lever study that motivates splitters:

| Configuration (jetcat duty) | margin_geo | CrRatio |
|---|---|---|
| baseline | −31.8% | 0.569 |
| no thickness ramp | −10.7% | 0.886 |
| splitter est. (8 main) + no ramp | +1.2% | 1.007 |
| mode-3 point + splitter est. + no ramp | **+7.2%** | 1.065 |

Splitter rows evaluate the main-blade throat with half the blades on the same
geometry; the splitter's own throat and the exit-count slip are package B.

**Gas constants.** The package's air (gamma 1.4, R 287, cp 1005) is not
self-consistent: cp/(cp−R) = 1.39972. The throat module takes the sonic speed
as √((γ−1)c_p T\*) so the closed-form choke flow is the true mass-flux
maximum; `runTests` checks that against a numerical maximisation. The
inconsistency itself (5e-4) is package-wide and pre-existing.

**`designPoint` fix.** When the η_p peak failed a constraint other than
r2max, the old code still solved r2(phi) = r2max — undefined for the default
r2max = Inf. It now keeps the best feasible sweep point in that case.

## Shroud construction: `spline` is the default (changed 2026-11-11)

`opts.geom.ShroudMethod` trades contour smoothness against area fidelity.
**The default is `'spline'`**, changed on CAD evidence:

| Method | z-reversals | b/Rc (jetcat) | bulge above r1s | waist | min/median step |
|---|---|---|---|---|---|
| `spline` (default, Aungier literal) | **0** | 0.495 ✓ | none | 2.73 mm | 0.82 |
| `offset` | **2 — folds** | 0.573 ✗ | 3.3 mm | 8.55 mm | 0.17 |

The `offset` construction can drive the shroud station BACKWARDS in z through
the axial-to-radial knee: the meridional curve doubles back on itself and CAD
renders the reversal as a **spike**. This reached BladeGen on 2026-11-11
before being caught. `spline` has zero reversals on all five exported layers
and imports cleanly.

Two regression invariants now guard this (`shroud contour monotonic in z`,
`no collapsed shroud station`). `offset` additionally emits a runtime warning
naming the reversal count.

`offset` still enforces the linear area law at every station, so keep it for
**area verification**: run it, read `passage_area_distribution.csv`, then
export with `spline`.

Switching the default also cleared the standing `b/Rc` failure — 0.495 is
inside Aungier's 0.5 limit (2000, p. 120: "The average passage width-to-radius
of curvature ratio (b/Rc) can not exceed 0.5"). It remains *checked* rather
than *enforced* inside the contour loop; an `AxialLengthFactor` knob on
eq (3.40) is still the way to enforce it when a design needs it.

**What the switch moved.** Only `K` (auto-rake) and `wrap_hub`, on both cases:
K 0.1617 -> 0.1404 and wrap -80.83 -> -88.41 deg on jetcat. Everything
aerodynamic — phi, I_B, Z, beta2, sigma, lambda, b2geo, deHaller, Cp,
PR_stage — is bit-identical, because the shroud construction does not feed
back into the outer loop. The extra ~8 deg of wrap does lengthen the blade,
which sharpens the case for closing the L_B feedback (Z scales as 1/L_B and
L_B = r2 is still assumed).

The backsweep sign correction is now verified *algebraically* against
Aungier eq. (4-3), not only on physical grounds: with
β_mer = β_tan − 90°, `tan β_mer ≡ −cot β_tan`, so
`U2 + Cm2 tan β_mer` and Aungier's `U2 − Cm2 cot β_tan` are the same
expression. The same identity confirms the Wiesner form:
`√(sin β_tan) ≡ √(cos β_mer)`.

Pass `'LambdaLogCoef', 0.22` to `impellerOuterLoop` to reproduce
thesis-faithful numbers for comparison.

## Vaned diffuser and radial-to-axial exit system (added 2026-11-25)

`diffuserType = 'vaned'` now runs the complete exit system of a micro gas
turbine compressor, from the impeller tip to the combustor inlet. Design
beyond station 6 (combustor) is out of scope.

```
2 impeller tip -> vaneless gap -> 3 vane LE -> vaned diffuser -> 4 vane TE
  -> [vaneless extension] -> 90 deg bend -> 5 axial annulus
  -> deswirl row(s) -> 6 combustor inlet
```

```matlab
cfg = meanlineConfig(1,'model','jetcat','diffuserType','vaned', ...
                     'opts.casing.rmax', 0.1016);     % optional envelope
d = meanlineSolve(cfg);  meanlineReport(d)
```

Files: `exitSystem.m` (orchestration), `vanedDiffuser.m`,
`radialAxialBend.m`, `deswirlCascade.m`, `flowState.m` (1D state
solver), `exportExitSystem.m`, `vanedValidation.m`. Every equation is
cited in the module headers; the summary follows.

### Equations and their sources

| Step | Equation / rule | Source |
|---|---|---|
| Impeller exit angle | α2 = 72 − 0.5 ln φ − 585φ² (from meridional) | Schiff (3.23) = Aungier (6-13), already in the package |
| Vane-inlet flow angle target | α3 = 18° + (α2 − 18°)/4 if α2 ≤ 18°, else 18° (from tangent) | Aungier (6-13) |
| Passage width | b3 ≤ b2, set to reach α3 (pinch only if α3 too low) | Aungier (6-14), §9.4 |
| Vane LE radius | r3/r2 = 1 + α3/360 + M2²/15; guideline 1.06-1.12 | Aungier (6-25)\*, §9.4 |
| Vaneless gap | thesis ch. 6 march (Stanitz/Japikse), then LE state from mass + angular momentum on the geometric area | thesis ch. 6; Aungier §9.4 |
| Vane inlet angle | β3 = α3 + i3, i3 = −0.5° preliminary; 16° ≤ β3 ≤ 22° | Aungier §6.3, §9.4 |
| Incidence for choke | raise i3 (≤ 4°) until C_r·A_th/A* ≥ 1.1 | Aungier §6.3, §9.4 (rule), (5-62), (5-32) |
| Vane count | Z_VD = Z_I ± 1 in 10..20, else \|Z_VD − Z_I\| ≥ 8 | Aungier §6.7 |
| Discharge sizing | tan θc = π(r4 sin β4 − r3 sin β3)/(Z L_B); L = 2π(r3Cu3 − r4Cu4)/(Z L_B(C3 − C4)); AR = r4 sin β4/(r3 sin β3); L_B ≈ 2r3(R−1)/(sin β3 + sin β4) | Aungier (6-26)-(6-28), (9-21) |
| Limits / scan | 2θc ≤ 11°, L ≤ 1/3; 2θc 10.5→7°, AR 2.4→1.4 | Aungier (9-11), (9-12), §6.7 |
| Selection | `'aungierFirst'`: first in scan order (literal §6.7); `'maxP0'` (default): best exit total pressure among candidates inside the limits | Aungier §9.5, §9.8 (iterate with analysis); criterion is this implementation's |
| Camberline | θ(η) = A ln η + B(η−1) + C(η²−1) + D(η³−1); cot β = A + Bη + 2Cη² + 3Dη³; constants from β3, β4, K3, K4 | Aungier (9-22)-(9-24)\* |
| Passage width, divergence | W = 2πr sin β/Z; 2θc = 2 atan[(W4 − W3)/(2L_B)]; L_B = ∫dr/sin β | Aungier (9-1)-(9-3) |
| Discharge blockage | B4 = [K1 + K2(D−1)]L_B/W4; D = (PR+1)²/4; K1 = 0.005 + [1 − 1/(C_L C_θ)]/5; K2 = 2θc[1 − 2θc/(22C_θ)]/(125C_θ); C_L = max(1, 3L); C_θ = max(1, 2θc/11) | Aungier (9-9), (9-10), (9-13)-(9-16) |
| Pressure recovery | isentropic core through A4(1 − B4) at the vane angle; Cp = (p4 − p3)/(p03 − p3) | Aungier §9.2, (9-8) |
| Deviation | δ = mθ√(s/c), m = 0.23(2a/c)² + 0.1(α_out/50), 2a/c = 1; σ = Z(r4−r3)/(2πr3 sin β̄) | Saravanamuttoo (5.29); Aungier (5-86) |
| Vane exit | blocked core mixed out to full area at p4 | this implementation's closure |
| Bend geometry | circular mean-line arc; R_c,hub = (b4 + b5)/2, b4 ≤ b5 ≤ 2b4 | Aungier (6-29), (6-30)\* |
| Bend flow | continuity on 2πrb; friction (τ = c_f ρC²/2 per wall, c_f Japikse); curvature loss I_C = κ(p0 − p)C_m/(13ρC); area check (rb)_max = (rb)_1(1 + 0.16m/b_1) | Aungier §5.4, (5-56), (5-54); thesis (6.34)-(6.35) |
| Deswirl solidity | DF = 1 − C2/C1 + ΔCu s/(2C1 c) at DF = 0.45 (max 0.65) | Saravanamuttoo (5.7); C&R (7.35), §7.5.10 |
| de Haller | DH = C2/C1; 0.72 at s/c ≈ 1, lower at high solidity | C&R §7.5.4, §13.8 |
| Deswirl loss | C_L = 2(s/c)cos α_m(tan α1 − tan α2) − C_D tan α_m; C_D = C_Dp + 0.020 s/h + 0.018 C_L²; ω = C_D(c/s)cos²α1/cos³α_m | Saravanamuttoo (5.33)-(5.38) |
| Rows | single row if the DF target is met within σ_max, else two rows (equal DH split) | C&R §13.8 ("a double row of vanes may sometimes be used"); split is this implementation's |
| Combustor inlet | swirl ≤ 20°, M ≤ 0.25; default exit swirl 15° | C&R §1.5.1, §13.8 |
| Envelope | r4,max = (1.55 + φ)r2 if no casing; with `opts.casing.rmax`, vanes + bend must fit, vaneless passage inserted if room remains | Aungier (6-23), §6.7 |

\* Once reconstructed from a poorly legible scan. **Confirmed on the printed pages on 1 January 2027**
([docs/23](docs/23_Radial_to_Axial_Exit.md), section 8): (6-25) with M2²/15; (6-29) bound b4 ≤ b6 ≤ 2b4;
(6-30) R_c = (b6 + b4)/2; (9-24) K = slope of cot β over its mean slope, so the numerical solution equals the
closed form (9-26)-(9-29); (9-7) PR = √[(p03 − p3)/(p04i − p4i)]. Aungier's stall limit (5-63)-(5-66), loss
analysis (5-67)-(5-84) and deviation (5-85)-(5-88) are **not part of this sizing**. They stand in the optional
`vanedAnalysis.m`. With them the vanes sized behind the present wheels are stalled at the design point.

### Results

JetCat duty (mode 1, no casing limit): α2 = 24.8°, α3 = 18.2°, M3 = 0.78;
i3 raised to +2.75° (β3 = 20.95°) for C_r·A_th/A* = 1.10; Z_VD = 19;
2θc = 7.0°, AR = 1.9, L = 0.31, B4 = 0.36, Cp = 0.61; two deswirl rows
61° → 47° → 15°, DH 0.70 each, M6 = 0.13. Stage η_p = 0.845 to the
combustor inlet against Aungier's vaned target 0.8365 (size-corrected).
Aungier's literal first-acceptable rule picks AR = 2.4, which at M3 = 0.78
puts D = 4.8 beyond the Fig. 9-2 data and costs 5 points of stage
efficiency — the reason `'maxP0'` is the default.

With `opts.casing.rmax = 101.6 mm` (1.6 r2) there is not enough radial
room: no candidate meets L ≤ 1/3 and the report says so, as Aungier
prescribes ("the designer will need to modify the impeller tip velocity
triangle").

Mode 3 with `'vaned'` trims N so the PR target is met at station 6.

**Validation against hardware** (`vanedValidation.m`, Czarnecki & Olsen
2018 Tables 1-2; run with each engine's r3/r2, vane count and d4 limit):

| Engine | β3 predicted [deg] | real vane [deg] |
|---|---|---|
| GT60 | 18.3 | 20.5 |
| TK50 | 17.5 | 17.5 |
| MW54 | 23.5 | 19.5 (suction-side datum) |
| KJ66 | 20.4 | 24.0 |

Mean absolute difference 2.5°. This table was made with the legacy forms; with
the defaults since docs/13 it is 2.9° (21.3, 20.6, 27.1, 23.8°,
`verification/results/70`). The impellers are the package's own designs,
not those engines' wheels, and the paper's measuring plane differs between
engines, so a few degrees is the resolution of this check.

## Calibration and correlation validity (added 2026-11-25)

Three additions make the efficiency level credible at micro scale and say
where the correlations are being extrapolated.

**1. Size, Reynolds, roughness and clearance correction** (`sizeCorrection.m`,
`opts.corr`, ON by default). The global correlations describe large
machines (D2 > 250 mm); C&R sec 10.7.1 requires corrections below 200 mm.
The correction is taken between the actual stage and the same duty scaled
to `Dref` = 300 mm with a large-machine clearance `epsRef` = 0.4 mm (C&R
11.3.1), same absolute roughness:

| Part | Equation | Source |
|---|---|---|
| dissipation cd(Re, Ra/c) | laminar/turbulent blend, k1 = 2.656, k2 = 5 | C&R (10.23)-(10.24) |
| Re = W1·c/ν1 | mean inlet relative velocity, camber length, inlet ν | C&R (10.23) |
| Δη_Re = −β_ref·(cd − cd_refMachine)/0.012 | β_ref = 0.05 + 0.002/(φ_t1 + 0.0025) | C&R (10.36), (10.37) |
| Δη_cl = K_cl·[(ε/b2) − (ε/b2)_ref], K_cl = −0.3 | open impellers only | C&R (8.57) |

The sum, plus an optional calibration offset `opts.corr.dEta`, is added to
the impeller polytropic efficiency, so P02 and everything downstream carry
it; the stage target is corrected by the physical part only. The
correction and the outer loop are iterated to a fixed point (exit width ↔
P02). Defaults: Ra 1.6 µm, ε 0.2 mm (micro GT typical 0.15-0.2 mm,
Czarnecki & Olsen 2018). Report block: `--- SIZE / REYNOLDS / CLEARANCE
CORRECTION ---`; data in `design.corr`.

**2. Choice of stage target** (`stageTargetEta.m`,
`opts.loss.stageTarget`). `'aungier'` (default, φ only) or
`'caseyRobinson'` (C&R eq 10.55, φ and Mu2; blends Rodgers' gas-turbine
data with Casey & Marty). Use the latter when Mu2 > 1 or when the pressure
ratio is split with an axial stage: Aungier has no Mach-number loss. The
mode-3 locus uses the selected target.

**3. Validity envelope** (`checkEnvelope.m`, `design.envelope`, report
block `--- VALIDITY ENVELOPE ---`). 15 items, each with value, limit,
status and source: D2, φ, Mu2, stage PR, shroud relative Mach, r1s/r2,
r1h/r1s, b2/r2, de Haller, chord Re, ε/b2, diffuser inlet Mach, throat
margin, b/Rc, rake. Nothing stops the run; it says what is extrapolated.

**Specified work input** (`opts.work.mode = 'specified'`, `opts.work.I_B`).
Aungier's I_B(φ) belongs to his reference designs; a real wheel with a
different backsweep absorbs a different work. With I_B specified, the outer
loop solves the backsweep that delivers it (eq 3.31); I_par stays on the
correlation. Needed for calibration (below) and the first step towards a
specified-backsweep retrofit mode.

### Calibration result (`calibrationStudy.m`)

This section dates from 25 November 2026, before Sprint 1 and D1 to D4. Current
values for both formulations are in `verification/results/70`: the GT60 offset is
−0.041 with either.

Data: JetCat P500 (PR 3.6 at 80,000 RPM, 0.9 kg/s; η_s = 0.831 is derived
by the thesis cycle fit, not measured) and the four engines of Czarnecki &
Olsen (2018), of which only GT60 has a measured map efficiency (0.76; CFD
0.738). ISA sea-level inlet.

| | PR error, corrections off | PR error, corrections on | PR error, + GT60 offset |
|---|---|---|---|
| P500 | +25.3% | +22.1% | +12.7% (Aungier work) |
| GT60 | +7.2% | +3.2% | −1.7% |
| TK50 | +11.0% | +6.9% | +2.7% |
| MW54 | +4.6% | +0.7% | −3.9% |
| KJ66 | +0.2% | −2.3% | −5.8% |

* The physical corrections take 1.6-4.8 points off the stage efficiency
  (larger the smaller the wheel).
* **Efficiency.** GT60 still needs a further **−0.051** (`opts.corr.dEta`)
  to reach its map efficiency (−0.072 for the CFD value). One data point:
  not a default, but the recommended setting for micro designs until more
  data exist.
* **Work.** Where efficiency is data, the implied work is 1.02× Aungier's
  I(φ) for GT60 but 0.81× for the P500. With the GT60 offset, the P500
  reaches PR 3.6 at 80,000 RPM only with I_B = 0.573 (87% of Aungier),
  i.e. a backsweep of −45.6° instead of −33°, and η_s = 0.765.
* **Consequence for the thesis cycle.** η_s = 0.765 against the 0.831 the
  ch. 4.1 cycle fit assigns to the P500 compressor; GT60's map (0.76) and
  the micro-engine evidence side with the lower value. The cycle fit is
  likely attributing compressor loss to other components.
* MW54 (near-radial blades, β2 −5°) and KJ66 are under-predicted once the
  efficiency is calibrated: their wheels absorb more work than Aungier's
  backswept reference. Work input is wheel-specific, which is what the
  specified-backsweep mode will address.

## Loss bookkeeping and the PR target (changed 2026-11-24)

Each loss now belongs to exactly one station, and `cfg.PR` is a **stage
(diffuser-exit)** requirement.

| Station | Work / temperature | Head / pressure | Source |
|---|---|---|---|
| 0₁ → 0₂ impeller | T02 from **all** work, I = I_B + I_par | P02 from η_I·I_B: η_p,imp = η_I·I_B/I | Aungier eq (6-9); Schiff eq (3.18) and sec 3.3.2 |
| 0₂ → 0₅ vaneless diffuser | adiabatic, T05 = T02 | wall-friction march (ch. 6) | Stanitz / Japikse Cf via Schiff ch. 6 |
| 0₁ → 0₅ stage | — | **output**: P05/P01, η_p,stage | compared with Aungier's stage target η_p(φ), eqs (6-1)/(6-2) |

All efficiency ↔ pressure conversions go through `polytropic.m`, which
uses the true perfect-gas polytropic path P0x/P01 = τ^(η_p·γ/(γ−1)) —
the ideal-gas form of Aungier's eq (2-13) and Casey & Robinson's Table
18.2.

**What was wrong before.** (i) The *stage* head μ_p was applied at the
impeller tip, so the vaneless diffuser then charged its friction loss a
second time. (ii) P02 used Schiff's eq (3.17) as printed,
(1 + μ_p U2²/(c_p T01))^(γ/(γ−1)), which treats a polytropic head as an
isentropic one (+5% PR at the JetCat point). (iii) Mode 3 placed its locus
on that same relation, at the impeller tip.

**Mode 3 now.** `designPoint` places the locus with the stage correlation
on the true polytropic relation. `meanlineConfig` then trims N at fixed r2
(the packaging constraint) by secant until the *analysed* stage delivers
PR_target at the diffuser exit (`opts.designPoint.matchStagePR`, default
true; typically 3–4 solves, a 1.5–2.5% speed change).

**Effect on the validation cases (mode 1, fixed r2 and N).**

| | JetCat old → new | NASA old → new |
|---|---|---|
| P02 [kPa] | 436.8 → 478.9 | 614.9 → 672.2 |
| PR impeller | 4.617 → 5.062 | 6.500 → 7.106 |
| PR stage | 4.152 → 4.510 | 5.578 → 6.025 |
| η_p stage (analysis) | 0.809 → 0.856 | 0.805 → 0.841 |
| η_p stage (Aungier target) | 0.839 | 0.841 |
| b2geo [mm] | 6.652 → 6.052 | 5.345 → 4.883 |
| throat margin_geo | −31.8% → −33.0% | −35.0% → −35.9% |

Before, the analysed stage sat about 3–3.5 points *below* Aungier's own
target, because the diffuser loss was counted twice; now NASA lands on it
and JetCat about 1.7 points above. Z, β2, σ and λ did not move.

**Switches.** `opts.loss.impellerHead` = `'etaI'` | `'stage'`,
`opts.loss.headRelation` = `'polytropic'` | `'thesis'`. `'stage'` +
`'thesis'` reproduce the old package; `runTests` proves this against the
frozen `testReference_legacy.mat`, so the bookkeeping change is the only
thing that moved the new baseline.

The new report block is `--- STAGE LOSS BOOKKEEPING ---`; everything is in
`design.stage`.

## Sensitivity study: efficiency and PR (added 2026-12-05)

`sensitivityStudy.m` sweeps one input and reports the stage efficiency and
pressure ratio. It sits beside `runMeanline`: every point is built with
`meanlineConfig` and solved with `meanlineSolve`, so nothing in the
interactive driver is used or changed.

```matlab
R = sensitivityStudy                                 % prompts: case, mode, diffuser, variable, start/stop/interval
sensitivityStudy('list')                             % variable catalogue with units
R = sensitivityStudy('N', 70000, 90000, 2500);       % start, stop, interval
R = sensitivityStudy('clearance', 0.1, 0.5, 0.05);   % mm
R = sensitivityStudy('i3', -0.5, 3.5, 0.5, 'Diffuser', 'vaned');
R = sensitivityStudy('r2max', 55, 65, 2.5, 'Mode', 3);
R = sensitivityStudy('opts.geom.TaperRatio', [0.3 0.4 0.5]);  % any cfg path, SI
```

Options: `'Model'` (`jetcat` | `nasa` | `none`), `'Mode'` (1 | 2 | 3),
`'Diffuser'` (`vaneless` | `vaned`), `'Base'` (further fixed overrides),
`'Throat'` (default on since the audit; off is faster, but then no point
can be classed as feasible), `'Plot'`, `'CSV'` (default
`sensitivity_results/sensitivity_<var>.csv`), `'Quiet'`, `'SI'`.

Catalogue variables take the units shown by `'list'` (r2 in mm, P0_1 in
kPa, clearance in mm, Ra in µm). Any other cfg path is taken in SI.

**Outputs.** All are read from `design.stage` (see the loss bookkeeping
section), so they are the same numbers `meanlineReport` prints:

| field | meaning |
|---|---|
| `PR_imp` | P02/P01, impeller |
| `PR_stage` | P0 at the vaneless-diffuser exit, or at station 6 (combustor inlet) for `vaned`, over P01 |
| `eta_p_imp` | impeller polytropic, eta_I·I_B/I plus the Casey & Robinson corrections |
| `eta_p_stage`, `eta_s_stage` | stage polytropic and total-to-total isentropic, from the analysis chain |
| `eta_p_target` | stage target correlation (Aungier 6-1/6-2 or Casey & Robinson 10.55), size-corrected |
| `PR_target`, `PR_err` | cycle PR and delivered/target − 1 |

Context per point: N, U2, Mu2, phi, shaft power (m·I·U2²), envelope
warnings, ZI, throat margin and status. `R.status` holds one of the
labels of `designStatus.m` (accepted; exploratory, rests on a HYPOTHESIS or
an EXPERIMENT, or the origin of its incidence is NOT DECLARED; feasible, rejected by constraints;
converged, physically infeasible; converged, not fully evaluated; not
converged; numerically failed) and `R.violations` the failed checks. Points
that threw an error are NaN. Solver NOTE messages are in `R.solverNotes`.

**Derived quantities.** Only converged points are used. The reference is
the converged point nearest the base value of the variable, or nearest the
middle of the range if the base value lies outside it. Only accepted
designs are ranked (`R.rank`). Exploratory designs have their own list,
`R.rank_exploratory`, also sorted by stage efficiency. **Both lists are empty
if the incidence setting varies over the study** (`R.comparison`): the model
has no incidence loss, so its efficiency cannot show a best incidence. The raw
values stay. A study at one fixed incidence is ranked as before. Changes are ΔPR_stage in % and Δη_p,stage in points from that
point. The elasticity is the local (x/y)(dy/dx) from a central difference
over the neighbouring points (one-sided if one of them did not converge;
`R.stencil.bladeJump` warns when the blade count differs between them): +2.3 for PR_stage against N means that 1 %
more speed gives about 2.3 % more stage PR.

**Guards.** The tool warns before running when the sweep cannot show
anything:
- `N` or `r2` in mode 3. Both are solved, so the swept value is
  overwritten. Sweep `r2max`, `Nmax` or the duty instead.
- `PR` in modes 1/2. PR is only the cycle target there, so only `PR_err`
  moves.
- A vaned-only variable on a vaneless stage.

After the run it notes two further cases:
- The impeller efficiency stays flat. The correlations are functions of
  φ (and Mu2), so geometry knobs that leave φ unchanged (BLmax,
  thickness law) only act through the diffuser. LBratio acts with the
  legacy forms only; otherwise it is a starting value.
- The vaned sizing scan re-selects 2θc and AR at every point, so the
  response can be stepwise. Freeze the geometry with single-value
  `opts.vaned.twoThetaGrid` / `ARgrid` in `'Base'`.

**Example, JetCat mode 1, vaneless.**

| variable | range | PR_stage | η_p,stage | elasticity PR / η |
|---|---|---|---|---|
| N | 70–90 krpm | 3.28 → 5.84 | 0.856 → 0.826 | +2.32 / −0.14 |
| clearance | 0.1–0.4 mm | 4.43 → 4.32 | 0.846 → 0.832 | −0.017 / −0.012 |
| m_dot | 0.8–1.0 kg/s | 4.41 → 4.36 | 0.832 → 0.850 | −0.06 / +0.09 |

In mode 3 (PR held at 3.6), r2max from 55 to 65 mm moves η_p,stage from
0.865 to 0.849.

**Fix needed by the tool.** In mode 1, `meanlineConfig` used to ignore
explicit `N`, `r2`, `m_dot`, `PR`, `eta`, `r1h` and `alpha1_deg`, because
the built-in model block overwrote them. A mode-1 sweep of those returned
a flat line, and the old `sweep.m` had the same blind spot. The model now
only supplies defaults: an explicit value wins in every mode. Regression
tests are unchanged, because they pass no such overrides. `sweep.m` now
reads `PR_stage` from `design.stage`, so it is also valid for vaned
stages.

## Known limits of the correlation set

These are properties of Aungier's correlations, not of this
implementation, and are reported rather than silently absorbed:

- ~~Aungier eq. (6-9) is not self-consistent with eqs. (6-1)/(6-2).~~
  **Withdrawn 2026-11-24.** η_I (6-9) is the *impeller* head over blade
  work; μ_p (6-1/6-2) is the *stage* head. The 6–12% gap between μ_p/I_B
  and η_I is the loss the stage target leaves for everything downstream of
  the impeller tip — expected, not a defect. It is now reported as
  `outer.dEta_implied` and compared with the diffuser model's own loss.
- **Efficiency is fixed by φ alone** (η_p = μ_p/I, U2 cancels), so the
  method cannot distinguish a good blade from a poor one at the same flow
  coefficient. This is the structural reason CFD validation is required.
  Since 2026-11-25 the level is corrected for size, Reynolds number,
  roughness and clearance, and `'caseyRobinson'` adds the tip-Mach
  dependence -- but blade geometry still does not enter.
- **Japikse is not citeable from this project.** The work Schiff cites is
  *Centrifugal Compressor Design and Performance* (Concepts ETI, 1996). It
  is not in the project, so the friction constant
  range k = 0.0056–0.025 in `vanelessDiffuser` is cited via the Schiff
  thesis (p. 86), not the primary source. Johnston & Dean (1966, p. 59)
  recommend c_f = 0.005-0.01; k = 0.010 gives 0.0095 (docs/08, D10).

## Conventions

- Angles are radians internally, degrees only at input and report
  boundaries.
- `beta` is measured from meridional; **negative is backsweep**.
- Incidence is `i = beta - alpha'` (so `beta = alpha' + i`), matching the
  printed eq 3.55 numerator.
- Efficiencies are fractions, never percent.
- `design.coeff.eta_p_corr` (`mu_p/I`) is mismatch-free and a function of
  `phi` alone; `design.coeff.eta_p` is the eq 3.16 form and is only valid
  when `design.coeff.eta_p_valid` is true.
