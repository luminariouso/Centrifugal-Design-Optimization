# 14 Impeller losses and feasibility: investigation and proposed framework

> **31 December 2026:** the meridional length $L$ used here belongs to another mean line than $L_B$ and is about 6 % too short. The hub-to-shroud loss is therefore 0.18 to 0.20 points too high and the clearance loss 0.02. Correct numbers of the analysis: [21](21_Fixed_Impeller_Analysis.md), section 6.

| | |
|---|---|
| Status | **for review.** Sprint 2A investigation. Nothing in the package was changed; the performance predictions are those of [13](13_Default_Migration_Plan.md) |
| Branch, base | `dev/sprint2a-investigation`, built on `894f464` (package files of the candidate `35dfa2d`) |
| Code | folder `investigation/`: exports, relations, numbers, figures. It reads the package and is not called by it |
| Numbers | `investigation/results/s2a_numbers.txt`, `map.txt`, `map_D6.txt`. GNU Octave 8.4.0 and Python |
| Corrected | 29 December 2026: generated contraction ratios, inlet station, explicit loss totals, reasons in [15](15_Primary_Source_Verification.md). 31 December: clearance length and wall roughness after reading A on the page, [19](19_Aungier_2000_Printed_Pages.md) |
| Not touched | acceptance thresholds, D7 (off), blade thickness, NASA case; no calibration factor, no splitters, no optimisation |

**Labels.** **[P]** published relation, with source. **[A]** assumption of this project. **[D]** derivation made here. **[N]** number computed here. No number here is compared with a measurement.

**Sources.** **A** Aungier (2000), read on the page images since 31 December 2026, [19](19_Aungier_2000_Printed_Pages.md). **K** [Kovář et al. 2021](https://doi.org/10.3390/en14248545), equations read on the publisher's page. **G** Galvas (1973), NASA TN D-7487, pages 44 to 47 and 57 read as images. **CR** Casey & Robinson (2021). **S** Schiff (2013). Papers marked "(not read in full)" were seen as abstracts only.

**Two inlet states.** S sizes the inlet on the annulus *less blade metal* (S 3.56-3.58, p. 31-33). The package's $C_{m1}$ is therefore the velocity **between** the leading edges. **Ahead** of the blades the whole annulus is open and the velocity is lower. The metal takes 17 to 18 % of the annulus, so the two differ a lot. Most of section 3 turns on this. **[15](15_Primary_Source_Verification.md), section 3, gives the evidence that A's equations use the velocity between the blades.** He does not state it for the impeller inlet.

## 1. Main results

1. **Cases A, B and C are reproduced:** 272.591, 45.131 and 45.197 J/kg against 272.59, 45.13 and 45.20. Nothing was adjusted [N].
2. **They are Aungier's 1995 equation with the velocity between the blades**, the station that the evidence in his texts supports. In 2000 he added a term for the leading-edge metal. With it the losses are 2059, 1634 and 1634 J/kg. With velocities ahead of the blades the order would reverse, so small differences between cases should not be used to rank them.
3. **The present efficiency does not see the inlet.** Five designs from a choked one to one with 13.5 % throat margin all get $\eta_p$ between 0.8421 and 0.8424.
4. **A's explicit loss set must replace $\eta_I$, not join it.** On our designs the explicit set sums to 6.9 to 8.6 points of $\eta_p$, choking loss left out. The $\eta_I$ row alone is 5.3 points. Adding them would count the impeller loss twice.
5. **0.6728 and 0.5442 are different kinds of number.** The first is a design target of A for a good stage. The second is what the JetCat data imply if the derived efficiency of 0.831 is right. Neither is an error.
6. **A feasible region exists without D7 and without a thinner blade**, by the geometric rule and only if the requested mean incidence is raised from 0 to about 6° or more. With the generated contraction ratio 18 of 80 points pass, and one, 64°/+14°, has no choking loss.
7. **The blade metal causes the shortfall.** Without metal the narrowest section would pass 1.12 times the duty; with it, 0.77 times (case A).
8. **The set is outside its proven range at our Mach number.** A gives validation up to a pressure ratio of about 3.5, for industrial compressors (A p. 70). He gives no limit for the relative Mach number.

## 2. Existing loss and work accounting

### 2.1 Every place where the solver changes work or pressure

Vaneless path, reference settings. Points of $\eta_p$: entropy rise over $c_p\ln\tau$, as in `lossTrace.m`. Case A, mode 1, and the mode 3 reference design [N].

| Term | Where | Relation | Acts on | Mode 1 | Mode 3 |
|---|---|---|---|---|---|
| Total work $I$ | `aungierHead` | A (6-2), p. 112 [P] | $T_{02}$ | 0.6662 | |
| Parasitic work $I_{par}=0.002/\phi$ | `aungierHead` | A (6-8), p. 114 [P] | heats, no pressure | 2.58 | 2.41 |
| Blade work $I_B=I-I_{par}$ | `impellerOuterLoop` | A (4-1), (4-2), p. 51 [P] | $C_{u2}$ | | |
| Slip $\sigma$, distortion $\lambda$ | `impellerOuterLoop` | A (4-4) to (4-10), p. 52-56; (6-5), p. 114 [P] | backsweep only | no loss | no loss |
| **Impeller internal loss $\eta_I$** | `impellerOuterLoop` | A (6-9), p. 114 [P] | $p_{02}$ | **5.29** | **5.27** |
| Size, Reynolds, clearance | `sizeCorrection` | CR (10.23), (10.24), (10.36), (10.37), (8.57) [P]; reference machine 300 mm, 0.4 mm [A] | $p_{02}$ | 1.56 | 1.53 |
| Mixing at the tip (D5) | `impellerTipTransition` | mass, momentum and energy balance [D] | $p_{02}$ | 0.14 | 0.14 |
| Vaneless wall friction | `vanelessDiffuser` | S (6.25), (6.29), (6.34); $k=0.010$ | $p_0$ | **7.23** | **6.45** |
| Calibration offset | `opts.corr.dEta` | none, 0 by default | $p_{02}$ | 0 | 0 |

- **Only comparison values:** the stage target A (6-1)/(6-2), and the cycle efficiency in `thermoCalc`. Neither changes a pressure with the reference settings.
- **Vaned path:** the friction row is followed by a vaned diffuser (A ch. 9 blockage correlation, then mixing out), a bend and deswirl vanes (Howell). They do not touch the impeller rows.

### 2.2 Which mechanism is where

The list of mechanisms is A's, p. 81-82.

| Mechanism | In the present solver | Published relation |
|---|---|---|
| Bow shock | **omitted**. Mach number reported only | normal shock, A p. 82; CR p. 200-201 |
| Incidence and leading-edge metal | **omitted** | A (5-27), p. 82 |
| Diffusion to the throat | **omitted**. $W_{1s}/W_{th}$ reported against 1.75 | A (5-28) to (5-30), p. 82-83 |
| Choking | **omitted** from the pressure, decides the status | A (5-31), (5-32), p. 83 |
| Skin friction | implicit in $\eta_I$; size effect explicit | A (5-33), p. 83 |
| Blade loading, hub-to-shroud loading | implicit in $\eta_I$; loading limit 0.9 | A (5-34), (5-35), p. 83 |
| Distortion | $\lambda$ explicit in the work; its loss at best implicit | A (5-36), p. 84 |
| Clearance | leakage work inside $I_{par}$; difference to a large machine explicit | A (5-40), p. 84 |
| Wake mixing | explicit as D5, metal only | A (5-37) to (5-39), p. 84 |
| Supercritical Mach number | **omitted** | A (5-41), (5-42), p. 84-85 |
| Disc friction, leakage, recirculation | one lump, $I_{par}$ | A ch. 4 |

### 2.3 Possible double counting

| Pair | State | At stake |
|---|---|---|
| $\eta_I$ and an explicit impeller set | **not present today; would arise** if losses were added to the solver | 6.9 to 8.6 points |
| Size correction and diffuser friction | **possible today.** CR's correction is for the efficiency of a *stage*. The package charges all of it to the impeller. The diffuser friction also grows with falling Reynolds number, $Re^{-0.2}$ (S 6.34) | about 1.1 points: $1-(127/300)^{0.2}=15.8\,\%$ of 7.23 [D] |
| $\eta_I$ and D5 mixing | open, as in [11](11_Solver_Verification.md): A does not say what $\eta_I$ contains | 0.04 to 0.16 points |
| Blockage and the incidence reference | **would arise** if a blockage term were added to the package's velocities, which already contain the metal | section 3.2 |

The second row is new. I have **not** changed anything for it. It needs a decision when the framework is built (section 6.4).

### 2.4 Why 0.6728 and 0.5442 differ

Both belong to `calibrationStudy.m`, part B: 0.90 kg/s, 80 000 rpm, tip diameter 127 mm, 288.15 K, 101 325 Pa, so $U_2=531.98$ m/s and $\phi=0.1090$ [N].

| | Aungier, 0.6728 | Required, 0.5442 |
|---|---|---|
| Equation | $I=0.68-(\phi/0.37)^3+0.002/\phi$, A (6-2), p. 112 | $I=c_pT_{01}\left(PR^{1/3.5}-1\right)/(\eta_sU_2^2)$ [D] |
| Input | $\phi$ only | PR 3.6, $\eta_s=0.831$, $U_2$, $T_{01}$ |
| Meaning | target of a **reference design** | work the engine data imply |
| Rests on | industrial stages up to PR 3.5; "somewhat subjective" (A p. 111) | a derived efficiency; a tip diameter without a manufacturer's source; a PR without a stated station |
| Work | 190 kJ/kg, 171 kW | 154 kJ/kg, 139 kW |

- **A does not claim that every impeller follows the correlation.** If the task needs another head coefficient, he says to prescribe that value at once (A p. 113).
- **Sensitivity of the required value**, percent per percent: $\eta_s$ -1, $U_2$ -2, $T_{01}$ +1, PR +0.93.
- **One change alone would close the gap** if $\eta_s$ were 0.672, or the speed 71 950 rpm, or the diameter 114.2 mm.
- **Efficiency explains a part.** With the package's own $\eta_s=0.789$ the required value is 0.573, 85 % of A's.
- **A consistent wheel exists.** With $I=0.5442$ prescribed, the package finds 47.8° backsweep, 10 blades, PR 3.55 and $\eta_s$ 0.820. A more backswept wheel than A's reference design would do.

**Conclusion.** The gap measures how far this engine is from a reference design, plus the uncertainty of the data. One PR cannot separate the causes. The value 0.5442 must not become a correction factor.

## 3. Incidence

### 3.1 Definitions

$i=\beta-\alpha'$ (S 2.20, p. 15), angles from meridional, negative against rotation. $\beta$ is the tangent of the generated camber surface at the leading edge.

| Radius, case A | mm | Meaning |
|---|---|---|
| **RMS** | 34.267 | $\sqrt{(r_h^2+r_s^2)/2}$, halves the open annulus; G (B38), p. 46; used by K |
| **Equal area** | 34.548 | halves the annulus *less metal*; the package's mean radius (S 3.59, p. 33) |

They would coincide without blade metal. A's mean surface has equal flow areas on either side (A p. 73).

**Uniform meridional velocity** is kept, as you asked. Its limits: real inlets have streamline curvature. A corrects it with $C_{m1}=\bar C_{m1}(1\pm\kappa_{m1}b_1/2)$ (A 5-26, p. 82; K 15, 16). Our contour starts axially and then turns slightly inwards at the shroud, so the present geometry does not give a reliable $\kappa_{m1}$. Boundary layers at the inlet are ignored too.

### 3.2 Derivations

**Optimum after Stanitz [D].** At the edge of the metal the blades exert no torque on a flow that enters without turning, so $W_u$ stays. The passage is narrower by $B=Zt_u/(2\pi r)$, $t_u=t/\cos\beta$ measured in the tangential direction. For incompressible flow $C_m$ rises to $C_m/(1-B)$. The blade is aligned if
$$\tan\beta=(1-B)\tan\alpha'_{opt}.$$
This is G (B40) to (B42), p. 46: with $B_1=1-B$ his $\beta-\epsilon$ has the tangent $B_1\tan\beta$. K (12) is the same relation solved for the flow angle, printed with $t$ and not $t_u$.

**Loss [P].** The velocity component across the no-loss direction is lost: $\Delta h=\tfrac12\left(W_1\sin|\alpha'_{opt}-\alpha'|\right)^2$, G (B43), (B44), p. 47; K (10), (11).
- **The name is misleading.** Stanitz's NACA TN 2986 (G ref. 4, p. 57) is about blade-thickness taper and the alignment for zero angle of attack. The loss is G's. I have not read TN 2986.
- **G prints (B43) with the flow angle on both sides.** Taken literally, the loss would not depend on the blade. K's form, with the blade angle in (12), makes sense and is used here.
- **Compressible form [D].** The package finds $C_{m1}$ from compressible continuity on the net area. Then the aligned blade is simply $\beta=\alpha'$ with the *package's* flow angle. **So zero incidence in the package is already the optimum including metal.** Another blockage term would count the metal twice.

**Conrad [P].** $\sigma$ times this loss, $\sigma$ from 0.5 to 0.7, commonly 0.6, K (13). An empirical factor; it cannot be derived. Primary source: Conrad, Raif & Wessels (1979), not accessible, **UNVERIFIED**.

**Aungier [D], [P].** The flow at $W_1$ meets a passage that needs $W_b=C_{m1}/\cos\beta$. An abrupt expansion loses $\tfrac12(W_1-W_b)^2$; he keeps 80 %:
$$\Delta h=0.4\left(W_1-\frac{C_{m1}}{\cos\beta}\right)^2,\qquad \text{hub : mean : shroud}=1:10:1.$$
A (5-27), p. 82, writes it as a pressure coefficient $0.8[\ldots]^2$, and adds $\left[Zt/(2\pi r\cos\beta)\right]^2$ for the contraction by the metal. That term is "normally negligible", he says, unless the leading edge is unusually thick.
- The derivation holds for $W_b<W_1$. For negative incidence the flow accelerates; the square still charges a loss there, without a physical basis in the model.
- **Small incidence [D]:** Aungier $0.4W_1^2i^2\tan^2\alpha'$, Stanitz $0.5W_1^2i^2$. The ratio $0.8\tan^2\alpha'$ is 0.29 at the hub, 2.4 at the RMS radius and 4.4 at the shroud of case A.

### 3.3 Cases A, B and C

Mode 1, 80 000 rpm, 14 blades, D1 to D4 without D6.

| Case | Mine | Yours | Difference | With D6 | Equal-area radius | Requested angle |
|---|---|---|---|---|---|---|
| A | **272.591** | 272.59 | +0.001 | 241.80 | 276.44 | 136.27 |
| B | **45.131** | 45.13 | +0.001 | 35.02 | 45.12 | 187.16 |
| C | **45.197** | 45.20 | -0.003 | 35.00 | 45.18 | 190.25 |

**No discrepancy is left to explain:** the differences are rounding. So your diagnostic used the blade without D6, the RMS radius, the generated angle, the package's $C_{m1}$ and no metal term. The numerical tangent of the blade surface adds about 0.2 J/kg of uncertainty (closed form: 272.41, 44.90, 44.99).

![Incidence](figures/14_incidence.png)

*Cases A, B, C, mode 1. **(a)** Blade and flow angles over the leading edge. **(b)** Generated incidence against the flow between the blades (thick) and ahead of them (thin). **(c)** Incidence loss by six readings. Values below 0.1 J/kg are drawn at 0.5.*

| Incidence loss, J/kg [N] | A | B | C |
|---|---|---|---|
| **Aungier (5-27) with the metal term, between the blades** | **2059** | **1634** | **1634** |
| Aungier as K (14)-(17), velocities between the blades | 272.6 | 45.1 | 45.2 |
| the same, velocities ahead | 588.1 | 1013.8 | 1103.7 |
| Aungier (5-27) with the metal term, ahead | 2177 | 2436 | 2521 |
| Stanitz, compressible | 60.3 | < 0.1 | < 0.1 |
| Stanitz, incompressible after G, ahead | 3.2 | 20.9 | 29.8 |
| Conrad, 0.6 of the row above | 1.9 | 12.5 | 17.9 |

- **Which state does A mean?** Between the blades, by inference. The evidence is in [15](15_Primary_Source_Verification.md), section 3. I had argued the opposite here; that was wrong.
- **The order of the cases depends on the reading.** I advise against calling B or C "better" on incidence loss.
- **Size.** 272.6 J/kg is 0.15 points of $\eta_p$. The full (5-27) is 1.2 points, almost nine tenths of it metal.

## 4. Aerodynamic feasibility

### 4.1 Where the passage is too small

![Passage](figures/14_passage.png)

*Mode 1. **(a)** Area normal to the relative flow. **(b)** Largest flow each section can pass over the duty flow. **(c)** Contour of case A.*

| Case A [N] | Smallest section capacity / duty |
|---|---|
| as generated | **0.771**, at 10 % of the blade length |
| thickness kept at its leading-edge value | 0.910, at the leading edge |
| no metal | 1.122, at the leading edge |

- **Metal.** The blade doubles from 1.27 to 2.54 mm over the first 10 % of its length. That costs more than anything else.
- **These sections are an indicator, not the throat.** They cut both walls at the same blade fraction. The package's throat takes the smallest distance between blades and gives 0.855. It stays the criterion.
- **Contour.** The shroud radius falls 2.19 mm below its inlet value, at 37 % of the length. Cause [D]: the middle point of the three-point spline must give the mean of inlet and exit area (S 3.61, p. 34). That puts it at 45.43 mm, below the inlet radius of 46.95 mm. Any smooth curve then dips. The dip lies behind the throat, so it does not set the choking flow. It adds curvature on the casing in the transonic inducer, where CR p. 385 asks for low curvature.
- **The dip grows with the inlet radius**, from 0.03 to 3.4 mm over the map below.

### 4.2 Is there a feasible region?

Map, not an optimisation: inlet flow angle against requested mean incidence. PR is 3.599 to 3.602 at every point, at the speed of the mode 3 design. Blade count from the limit $BL\le0.9$.

![Feasibility](figures/14_feasibility.png)

*Colour: geometric throat margin. Lines: where each ratio reaches its limit. **(a)** Blade thickness of the package; the generated ratio reaches 1.1 only at the corner point 64°/+14°. **(b)** The thinner D6 blade, a sensitivity case only.*

- **Zero requested incidence never passes**, at any flow angle: -8.5 to -15.6 %.
- **28 of 80 points pass the geometric rule.** The lowest incidence that passes is 5.8°, at 62° flow angle (interpolated).
- **18 points also pass with A's contraction ratio of the generated blade**, 13 with the ratio of the inlet sizing. One generated value reaches the 1.1 that makes his choking loss zero: 1.1034 at 64°/+14°.
- **The first version of this section had only the sizing ratio.** The generated one was missing because of an error in `feasibilityMap.m`, found by your independent review ([15](15_Primary_Source_Verification.md), section 2).

| Point: flow angle, requested $i$ | Margin | Contracted ratio, sizing | **generated** | $W_{1s}/W_{th}$, generated | $i$ generated, hub / RMS / shroud | Explicit impeller loss, points | of it incidence | plus choking (5-32) | $\eta_p$ of the package |
|---|---|---|---|---|---|---|---|---|---|
| 54.2°, 0° (reference) | -8.9 % | 0.904 | **0.908** | chokes | -9.3 / -1.2 / -2.3 | 7.6 | 0.8 | chokes | 0.8421 |
| 62°, 6° | +0.5 % | 0.980 | **0.998** | chokes | -0.3 / +3.0 / -0.1 | 7.8 | 0.9 | chokes | 0.8422 |
| 62°, 8° | +2.6 % | 0.989 | **1.013** | 1.37 | +3.5 / +4.8 / +0.9 | 7.8 | 1.1 | 6.9 | 0.8424 |
| 64°, 8° | +4.6 % | 1.011 | **1.037** | 1.50 | +3.0 / +4.4 / +0.7 | 7.9 | 1.1 | 1.2 | 0.8422 |
| 62°, 10° | +6.0 % | 1.014 | **1.041** | 1.49 | +7.4 / +6.6 / +1.8 | 7.9 | 1.3 | 0.9 | 0.8424 |
| 64°, 14° | +13.5 % | 1.062 | **1.103** | 1.71 | +14.6 / +9.8 / +3.6 | 8.6 | 2.0 | none | 0.8424 |

- **The first two designs choke.** Their loss sums use the sonic velocity in the throat and are diagnostics, not losses of an operating point ([17](17_Inlet_Blade_Count_and_Stations.md), section 2).
- **More incidence buys throat area and costs incidence loss.** From 62°/+8° to 64°/+14° the choking loss falls by 6.9 points and the incidence loss rises by 0.8. The present solver does not show this trade.
- **Hub incidence of 5 to 10° is not unusual** in transonic turbocharger impellers (CR p. 386). The tip should stay near the unique-incidence condition.
- **Loading is not the limit here:** $BL\le0.90$, $D_{eq}$ below 1.6 (stall above 2, A p. 67).
- **Inducer stall comes close.** With the generated area $W_{1s}/W_{th}$ reaches 1.71 at 64°/+14° (stall at 1.75). With the D6 blade 9 of 80 points are beyond the limit.
- **This is not a recommended design.** It needs a requested incidence other than zero, which departs from your reference procedure. Zero stays the reference until you decide otherwise.

### 4.3 Local quantities

![Local](figures/14_local.png)

*Case A at 0.680 kg/s, 98 % of what its narrowest section passes; at the duty flow there is no solution over the first third of the blade. Blade angle, relative Mach number, loading.*

The Mach number peaks where the blade reaches full thickness: 0.50 at the hub, 0.82 at the RMS radius, 1.18 at the shroud. Before that point the loading is negative: the thickening blade accelerates the flow like a nozzle. No slip is modelled, so the loading near the exit is too high.

## 5. Transonic applicability

![Transonic](figures/14_transonic.png)

*Mode 1. **(a)** Relative Mach number at the inlet. **(b)** Throat width over the width of the incoming stream, with two limits.*

- **The Mach number 1.29 is the value between the blades.** Ahead of them it is **1.24**. A shock ahead of the blades sees the second. 41 % of the flow is above Mach 1. The mode 3 reference design has 1.19 and 1.13.
- **The shock cannot be swallowed.** At the shroud the width ratio is 0.848. It would need 0.959 to pass the flow and 0.970 to swallow the shock [D]. A detached bow shock is expected (CR p. 204, 516).
- **The shock itself costs little:** 0.14 % of the total pressure on average, 1.15 % at the shroud. CR p. 344 says the same.
- **Separation is a possible risk, not a finding.** Krain et al. (1995) could neither confirm nor exclude it at an inlet Mach number of 1.3 ([15](15_Primary_Source_Verification.md), section 4). The suction side turns 4.35° away from the flow up to the foot of the shock. That gives Mach 1.40 there [D], above the 1.3 at which CR expects shock-induced separation (p. 201, 315, 344).

| Relation | Transonic? | Reason |
|---|---|---|
| Stanitz, G, Conrad | **no** | incompressible optimum. G calls compressibility insignificant except at the hub (p. 46), and leaves rotor shock losses out (p. 3) |
| K's loss set | **no** | Eckardt O and A, subsonic; shock loss excluded (K section 1) |
| A (5-27), incidence | with the shock first | he reduces supersonic entrance velocities by normal-shock relations (p. 82). How $C_{m1}$ changes across the shock is not said |
| A (5-31), (5-32), choking | yes, as a correlation | becomes meaningless beyond choke: coefficient 315 for case A |
| A (5-28), (5-29) | limited | needs a subsonic throat velocity |
| A (5-33) to (5-40) | not stated | mean-line quantities, validated as a set only |
| A (5-41), (5-42), supercritical | **intended for it** | meant for shocks on the blade and the separation they cause (p. 82); he calls it an estimate; 0.4 to 0.8 points here |
| Unique incidence, CR p. 204-206; [Freeman & Cumpsty 1992](https://doi.org/10.2514/3.23461) (not read in full); [Lohmberg et al. 2003](https://doi.org/10.1243/095765003322315423) (not read in full) | **yes** | control volume for thin supersonic blades; CR p. 315 reports that it applies to radial inducers. Our blunt, choked leading edge is outside it |

**Interaction of shock, tip leakage and boundary layer.**
- [Ibaraki et al. 2003](https://doi.org/10.1115/1.1540117) (not read in full) measured an impeller at an inlet Mach number of about 1.3. The abstract reports that the shock interacts with the tip leakage vortex, and that no interaction with the blade boundary layer was observed.
- [Zhang et al. 2022](https://doi.org/10.1115/1.4054065) split the entropy of computed flows into shock, boundary layer, secondary and leakage parts. They call the shock part of their transonic impeller not negligible. The paper gives no one-dimensional correlation.
- **Consequence.** A one-dimensional model can carry the shock (normal shock), and a separation penalty (5-42). It cannot carry the shock and leakage interaction as a separate, sourced term. That stays an error band until data or CFD exist.

## 6. Proposed framework

**Proposal. Nothing of this is in the package.** A trial of steps 1 to 9 for a fixed blade stands in the investigation folder, [20](20_Closed_Impeller_Analysis.md).

### 6.1 Principle

Use **A's complete set** (sections 4.1 to 4.6 and 5.3) for a **fixed geometry**, opt-in, beside the present design procedure. A warns against mixing: the single loss models were never validated one by one, only the set (p. 69-70). Stanitz, Conrad and K's other relations serve as sensitivity checks only.

### 6.2 Equations

Input: generated geometry, $\dot m$, $N$, $p_{01}$, $T_{01}$, $C_{u1}$, gas. No geometry is regenerated.

| Step | Relation | Source |
|---|---|---|
| 1 Inlet | $\dot m=\rho_1C_{m1}A_1$, $A_1$ less blade metal; velocities at hub, mean, shroud | A p. 71, 82; [15](15_Primary_Source_Verification.md), section 3 |
| 2 Shock | normal shock where $M'_1>1$; weights 1:10:1 | A p. 82 |
| 3 Leading edge | $\bar\omega_{inc}$ | A (5-27) |
| 4 Throat | $C_r$ of the generated blade, $A^*$, $W_{th}$ from mass and rothalpy; choke; $\bar\omega_{dif}$, $\bar\omega_{ch}$; stall at 1.75 | A (5-28) to (5-32) |
| 5 Exit, ideal | $h'_{02}=h'_{01}+\tfrac12(U_2^2-U_1^2)$ | A (5-23), p. 79 |
| 6 Passage losses | friction, two loadings, distortion, clearance, wake, supercritical | A (5-33) to (5-42) |
| 7 Entropy | $p'_{02}=p'_{02,id}-f_c\,(p'_{01}-p_1)\sum\bar\omega$, $f_c=\dfrac{\rho'_{02}T'_{02}}{\rho'_{01}T'_{01}}$ | A (5-24), (5-25), p. 80 |
| 8 Work | $C_{u2}=\sigma U_2(1-\lambda\phi_2\cot\beta_2)$, $I_B=C_{u2}/U_2-U_1C_{u1}/U_2^2$ | A (4-2) to (4-10), p. 51-56; $\beta_2$ from tangent |
| 9 Continuity | find $\phi_2$ so that $\rho_2C_{m2}A_2=\dot m$ | A p. 85 |
| 10 Parasitic work | $T_{02}=T_{01}+(I_B+I_{DF}+I_L+I_R)U_2^2/c_p$, no pressure from the last three | A (4-1), p. 51; ch. 4 |

### 6.3 What is conserved, and how it is tested

| Quantity | Test |
|---|---|
| Mass | residual of steps 1, 4 and 9 below $10^{-10}$ |
| Rothalpy in the blades | $h'_{02}-\tfrac12U_2^2=h'_{01}-\tfrac12U_1^2$ |
| Euler work | $h_{02}-h_{01}$ of the blades equals $U_2C_{u2}-U_1C_{u1}$, from the triangle and from the energy balance |
| Entropy | each loss is an entropy step; the steps add up to $-R\ln(p'_{02}/p'_{02,id})$ and are never negative |
| Limit | with all coefficients zero the result is isentropic |
| Independent check | a second solution in Python, as for D1 to D4 |

### 6.4 What replaces what

| Present term | With the explicit set |
|---|---|
| $\eta_I$ (6-9) | **removed.** $\sum\bar\omega$ takes its place |
| Size correction: Reynolds, roughness | removed for the impeller; $c_f(Re,e/d)$ carries it. The diffuser keeps its own friction law |
| Size correction: clearance | removed; A (5-40) and the leakage work carry it |
| $\lambda$ (6-5), $I_{par}$ (6-8) | replaced by A (4-12) and $I_{DF}+I_L+I_R$ |
| D5 mixing | **replaced by (5-37) to (5-39)**, as you decided. The total pressure is then held at the tip. Never both |
| Vaneless diffuser, vaned path, bookkeeping | unchanged. The new function returns the fields the present one does |

### 6.5 Off-design

At fixed $N$, lower $\dot m$ from choke in steps. Stop at A's stall criteria (5-29) or $D_{eq}>2$, or where the diffuser march fails. The speed line then comes from one geometry. What cannot be claimed: surge, and any accuracy outside A p. 70.

## 7. Implementation plan

| Step | Content | Done when |
|---|---|---|
| **2B-1 Sources** | A95 and A read on the page and compared, [15](15_Primary_Source_Verification.md), [19](19_Aungier_2000_Printed_Pages.md) | **done**, except the discharge state in (5-25), which the print leaves open |
| **2B-2 Solver** | `impellerAnalysis.m`, opt-in, defaults untouched | **done** for the impeller, [21](21_Fixed_Impeller_Analysis.md): tests of 6.3 pass, baselines unchanged. Not run in native MATLAB |
| **2B-2b Stage** | interface, vaneless reference, radial-to-axial exit on a fixed geometry: `stageAnalysis.m`, opt-in | **done**, [22](22_Impeller_to_Diffuser_Interface.md), [23](23_Radial_to_Axial_Exit.md). Not run in native MATLAB. Open: architecture of the exit system, your decision |
| **2B-3 Subsonic data** | Eckardt impeller, inside A's range; blade thickness and test map still missing | prediction beside measurement, no constant changed |
| **2B-4 Speed lines** | fixed geometry, impeller and vaneless diffuser | choke, stall and energy balance consistent |
| **2B-5 Transonic data** | an impeller with inlet Mach number near 1.3 and full blades only | error stated; decision on a transonic extension |
| **2B-6 Defaults** | a migration like D1 to D4 | your approval |

## 8. Equation register

Units SI; angles in A's equations from the tangent.

| Relation | Source | Constants | Limits given by the source | Checked against |
|---|---|---|---|---|
| Work target | A (6-2), p. 112 | 0.68, 0.37, 0.002 | $\phi$ 0.009-0.125, PR to 3.5; extended by calculation to $\phi$ 0.003-0.2 (p. 111) | page image |
| Internal efficiency | A (6-9), p. 114 | 0.95, 0.0005 | as above | page image |
| Incidence, metal | A (5-27), p. 82 | 0.8; weights 1:10:1 | set: $\phi$ 0.009-0.16, PR to about 3.5, industrial (p. 70) | page image; first term also 1995 (16) |
| Curvature | A (5-26), p. 82 | 1/2 | gradients of $rC_u$, rothalpy, entropy neglected | 1995 (15), page |
| Entrance diffusion, stall | A (5-28) to (5-30), p. 82-83 | 0.8, 1.75 | set | 1995 (17) to (19), page |
| Contraction, choking | A (5-31), (5-32), p. 83 | 11, 10, 0.05, 7 | set | 1995 (20), (21), page; its ratio is printed upside down |
| Friction | A (5-33), p. 83; (5-1) to (5-5), p. 74 | 4, 1/2 | pipe friction data | page image; (5-33) also 1995 (22) |
| Loadings | A (5-34), (5-35), p. 83; (4-41), (4-42), p. 66-67 | 1/24, 1/6 | set | 1995 (12), (23), page |
| Distortion, wake | A (5-36) to (5-39), p. 84 | $D_{eq}=2$ | constant density in the mixing | page image. Wake differs from 1995 (26) |
| Clearance | A (4-17) to (4-19), p. 59-60; (5-40), p. 84 | 0.816 | constant density; $L$ meridional | page image; 1995 (25), (39) to (41) |
| Supercritical | A (5-41), (5-42), p. 84-85 | 0.4 | an estimate | 1995 (27), (28), page |
| Optimum incidence, loss | G (B38) to (B44), p. 46-47 | 1/2 | incompressible, RMS radius | page images |
| Same, Conrad | K (10) to (13), section 3.1.1 | 0.5-0.7 | subsonic | publisher's page |
| Normal and oblique shock | CR section 6.3, (6.18) to (6.20), p. 200-201 | none | perfect gas | text layer |
| Shock swallowing, sections at equal blade fraction | [D] | none | one-dimensional, radius change neglected | |

"1995" is [Aungier 1995](https://doi.org/10.1115/1.2835669). The rows checked against 1995 only were read on the page of A as well, [19](19_Aungier_2000_Printed_Pages.md).

## 9. Publications I need from you

Received and read: the pages of Aungier (2000) that the model needs, [19](19_Aungier_2000_Printed_Pages.md), Aungier (1995b), Eckardt (1976), Krain, Hoffmann & Pak (1995).

| Paper | What it settles |
|---|---|
| [Eckardt 1975](https://doi.org/10.1115/1.3445999) (not read in full) | test rig and complete map of the impeller of Eckardt (1976), for step 2B-3 |
| Pak, Krain & Hoffmann 1992, AGARD CP-537, paper 17 (not read in full) | transonic impeller with full blades only, for step 2B-5 |
| [Ibaraki et al. 2003](https://doi.org/10.1115/1.1540117) (not read in full) | size of the shock and leakage interaction, geometry |
| [Lohmberg et al. 2003](https://doi.org/10.1243/095765003322315423), [Freeman & Cumpsty 1992](https://doi.org/10.2514/3.23461) (not read in full) | a sourced loss model for the supersonic part of the span |
| Conrad, Raif & Wessels 1979; Stanitz, NACA TN 2986 | primary sources of the factor $\sigma$ and of the optimum incidence |

## 10. Decisions

| # | Question | State |
|---|---|---|
| 1 | One complete published set, or the best relation for each loss? | **decided by you:** A's complete set, subject to the check of the original equations in [15](15_Primary_Source_Verification.md) |
| 2 | Inlet state for the losses | **provisionally accepted by you:** between the blades. Loss by loss: [17](17_Inlet_Blade_Count_and_Stations.md), section 7 |
| 3 | Metal term of (5-27) | **decided by you:** part of Aungier (2000), kept. Shown on its own line: 0.65 to 1.1 points |
| 4 | Mixing at the tip | **decided by you:** A's formulation of 2000, not D5; 1995 for comparison only |
| 5 | Reynolds part of the size correction | open. Leave it until step 2B-2, then remove it with $\eta_I$ |
| 6 | Requested incidence | **decided by you:** zero stays the reference |

## 11. Limits, and how to repeat it

- The explicit set was evaluated on **finished designs**. It is not a converged performance prediction, and at the reference point the throat chokes.
- Sections 4.1 and 5 use one-dimensional relations layer by layer. Boundary layers, leakage and stream-tube height are not included.
- Coverage: K's equations and G's pages 44 to 47 and 57 were read in the original. The rest of K and G and Zhang et al. (2022) came to me as automatic summaries of their full text, so check an exact statement against the paper before you quote it.

```
octave-cli --eval "addpath('investigation'); dumpDesigns('designs1.json', 1);"
octave-cli --eval "addpath('investigation'); dumpDesigns('check.json', [], [54.2304065909 0; 62 6; 62 8; 64 8; 62 10; 64 14], 73576.15382);"
octave-cli --eval "addpath('investigation'); feasibilityMap('map.json', {}, 73576.15382, 46:2:64, 0:2:14);"
octave-cli --eval "addpath('investigation'); feasibilityMap('map_D6.json', {'D6'}, 73576.15382, 46:2:64, 0:2:14);"
python3 investigation/investigate.py designs1.json check.json
python3 investigation/figures.py designs1.json map.json map_D6.json docs/figures
```
