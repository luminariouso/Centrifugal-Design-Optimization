# 19 Aungier (2000): what to read on the printed pages, and what depends on it

Sprint 2A, 30 December 2026. **A work sheet, no result.** The loss model rests on a scanned text layer with reading errors. You will supply the printed pages. This sheet says what I compare on each page and what a different reading would move. Until then nothing of it enters the solver.

Points = points of stage polytropic efficiency. The sizes are those of documents [14](14_Impeller_Loss_Investigation.md), [15](15_Primary_Source_Verification.md) and [17](17_Inlet_Blade_Count_and_Stations.md), for the reference design and the two check points. A95 = Aungier (1995), read on the printed page.

## Pages 58, 79, 80, 82 to 85: loss model

| Page | Equation | What the scan leaves open | My present reading | What hangs on it |
|---|---|---|---|---|
| **58** | (4-12) tip blockage | the whole first term | $\bar\omega_{SF}\,\dfrac{p_{v1}}{p_{v2}}\sqrt{\dfrac{W_1d_H}{W_2b_2}}$, velocity pressures $p_v$; the A95 term differs | $\lambda$, so work and distortion loss: blockage 0.13 to 0.15 instead of 0.08 from (6-5). The loss tables still use $\lambda$ of the package |
| **79, 80** | (5-24), (5-25) | the symbols in the factor; *ideal* or *actual* discharge state | $f_c=\rho'_{t2}T'_{t2}/(\rho'_{t1}T'_{t1})$ with the *ideal* state at 2. My derivation. The scan of p. 79 supports it: he forms the ideal discharge state first, then corrects it by the loss. The formula itself shows no "ideal" | **0.7 to 1.0 points** |
| **82** | (5-27) incidence | "0-3" for the coefficient; is the metal term outside the factor 0.8 | $0.8\,[1-C_{m1}/(W_1\sin\beta_1)]^2+[Zt_{b1}/(2\pi r_1\sin\beta_1)]^2$ | the 0.8 is confirmed by A95. Metal term: **0.65 to 1.1 points** |
| **82** | weights | the sentence about averaging | he averages the loss *coefficients* of shock and incidence, hub : mean : shroud = 1 : 10 : 1 | up to 0.13 points against averaging the energies |
| **82, 83** | (5-28) to (5-30) entrance diffusion | the subtraction of the incidence loss; the bound at stall | loss minus incidence loss, not below zero; from the stall criterion on not below $[(W_{1s}-1.75W_{th})/W_1]^2$ minus incidence loss | points near the stall criterion |
| **83** | (5-31), (5-32) contraction, choking | direction of the ratio | $x=11-10\,C_rA_{th}/A^*$ | A95 and Kovář et al. (2021) print the inverse. If that were right, a throat twice too *large* would lose most (document 15, section 6) |
| **84** | (5-37) to (5-39) wake mixing | which velocities enter; the subscripts | meridional parts only: $[(C_{m,wake}-C_{m,mix})/W_1]^2$, $W_{SEP}=W_2$ or $W_2D_{eq}/2$ | 0.11 to 0.13 points; A95 uses the whole velocity |
| **84, 85** | (5-41), (5-42) supercritical | the critical Mach number is unreadable in (5-42); what stands inside the square | $0.4\,[(M'_1-M'_{cr})\,W_{max}/W_1]^2$, $M'_{cr}=M'_1W^*/W_{max}$ | 0.43 to 0.64 points |

**Read in the scan without doubt, please check all the same:** the list of losses and its order (p. 81-82), "normal shock wave loss ... to account for bow shocks", the stall criterion 1.75 (5-29).

## Pages 144 to 146: blade construction

Used for the exporter ([16](https://github.com/luminariouso/Centrifugal-Design-Optimization/blob/dev/bladegen-export-geometry/docs/16_BladeGen_Export.md)) and the ruled flanks ([18](https://github.com/luminariouso/Centrifugal-Design-Optimization/blob/dev/ruled-blade-surfaces/docs/18_Ruled_Blade_Surfaces.md)), not for the loss model.

| Page | What | My present reading |
|---|---|---|
| 144-145 | (7-36) to (7-39) | a blade point on a stream surface is found along the straight line element |
| 145-146 | (7-40) to (7-46) | thickness normal to the mean blade surface; the formulas (7-41) and (7-46) are garbled in the scan. The package differentiates the generated surface instead |
| 146 | text after (7-46) | three-dimensional blades: flanks at hub and shroud, joined by straight lines |
| 146 | (7-47) to (7-49) | trailing edge at constant radius; both flanks at the same radius, $\theta\pm t_\theta/(2r)$ |

## What I do when the pages are here

1. Write each equation from the image next to my reading: same, different, or still unclear.
2. Change the investigation scripts where they differ, one term at a time, with the effect of each alone.
3. Repeat the tables of 14, 15 and 17 that depend on it. No fitting, no new coefficient.
4. Then propose the fixed-geometry analysis solver (step 2B-2) for your review. The production solver stays as it is until you approve it.

**Photos or scans of the pages are enough.** Page 57 would help with the symbols of (4-12), and pages 70 to 71 with the nomenclature and validity range.
