# 02 Equation traceability matrix

**Classes.** A published, implemented as printed. B published, algebraically rearranged. C derived from first principles. D published but adapted or
modified. E engineering assumption. F numerical decision. G original to this project.

**Checked.** *Yes*: I read the equation on the printed page of the project's copy. *Via S* or *via CR*: only the secondary source was read.
*UNVERIFIED*: the source could not be read, and what is needed is stated.

Sources: **A** Aungier (2000), **A95** Aungier (1995), ASME 95-GT-78, **JD** Johnston & Dean (1966), **S** Schiff (2013), **CR** Casey & Robinson (2021), **GTT** Saravanamuttoo et al. (7th ed.). Full entries with DOI or ISBN are in
[references.bib](references.bib). The project's PDFs of A and CR are text layers from scans. Where a minus sign or exponent is garbled there, the form was confirmed by a
second source or by a limit check, and this is stated.

## 1. Impeller

| # | Equation or quantity | Class | Source, page | Checked | MATLAB location | Range or condition |
|---|---|---|---|---|---|---|
| 1 | $\phi=\dot m/(\rho_{01}\pi r_2^2U_2)$ | A | S 3.1, p. 19 | Yes | `impellerChain`, coeff block | definition |
| 2 | $I,\ \mu_p,\ \eta_{p,VLD}$, covered | A | A 6-1, p. 112; CR 10.56, p. 329 | Yes | `aungierHead` | $\phi$ 0.003 to 0.2 (A p. 111) |
| 3 | $I,\ \mu_p,\ \eta_{p,VLD}$, open | A | A 6-2, p. 112; S 3.12-3.13, p. 21; CR 10.57, p. 329 | Yes | `aungierHead` | as above; no Mach loss (CR p. 326) |
| 4 | $I_{par}=0.002/\phi$ (open), $0.0014/\phi$ (covered) | A | A 6-8, 6-6, p. 114 | Yes | `aungierHead` | as above |
| 5 | $\eta_I=0.95-0.0005/\phi$ | A | A 6-9, p. 114; S 3.18, p. 21 | Yes | `aungierHead`, `impellerOuterLoop` | as above |
| 6 | $T_{02}=T_{01}+IU_2^2/c_p$ | C | energy equation; S 3.3, p. 20 | Yes | `impellerOuterLoop` | adiabatic |
| 7 | $p_{02}/p_{01}=\tau^{\eta_p\gamma/(\gamma-1)}$ | A | GTT 2.15-2.19, p. 58-60 | Yes | `polytropic` | perfect gas. Replaces S 3.17, which mixes a polytropic head with an isentropic law |
| 8 | $\eta_{p,imp}=\eta_II_B/I+\Delta\eta$ | C | from 5 and 6 | derived in [01 §4](01_Mathematical_Foundation.md) | `impellerOuterLoop` | |
| 9 | $C_{\theta2}=I_BU_2$ | A | A 6-18, p. 121; S 3.52, p. 30 | Yes | `impellerOuterLoop` | zero prewhirl |
| 10 | $\tan\alpha_2=0.26+3\phi$ (tangent), vaneless | A | A 6-10, p. 115; S 3.22, p. 22 | Yes | `impellerOuterLoop` | first estimate (A) |
| 11 | $\alpha_2=18°+0.5\ln\phi+585\phi^2$, vaned | A | A 6-13, p. 116; S 3.23, p. 22 | Yes | `impellerOuterLoop` | first estimate. A95 (11), p. 4 prints $200\phi^2$, see §7 |
| 12 | $\Delta W=4\pi r_2U_2I_B/(ZL_B)$ | A | A 4-42, p. 67; S 3.33, p. 24 | Yes | `impellerOuterLoop` | irrotational, triangular loading |
| 13 | $BL=2\Delta W/(W_1+W_2)\le0.9$ | A | A 6-22, p. 121; S 3.32, p. 24; CR 7.38, p. 245 | Yes | `impellerOuterLoop` | design rule |
| 14 | $L_B$ of the generated blade, App. C, `meanStreamline` (default). Legacy: $L_B=r_2$ | A; legacy **D** (F2) | sources use the generated camber length: A p. 53, 67; S p. 29, 35. CR p. 245: "typically close to" $0.5D_2$ | Yes | `opts.outer.LBratio` | generated blades are 77 to 82 mm, not 63.5 |
| 15 | $W_2$ from the tip velocity triangle (default). Legacy: $W_2=C_{m2}/\cos\beta_2$ | A; legacy **D** (F3) | S fig 3.5, p. 29 takes $W_2$ from the triangle | Yes | `impellerOuterLoop` | the legacy form equals the source only without slip |
| 16 | round $Z$ up | A | S p. 106: blades are added until the loading is at or below the limit | Yes | `impellerChain` | keeps 13 satisfied. *Corrected: the audit listed no source* |
| 17 | $\sigma=1-\sqrt{\sin\beta_{2t}\sin\alpha_{C2}}/Z^{0.7}$ | A | Wiesner (1967), via A 4-7, p. 55; S 3.25, p. 23 | via A, S | `impellerOuterLoop` | radial exit assumed ($\sin\alpha_{C2}=1$) |
| 18 | $\varepsilon_{lim}$, corrected $\sigma$ | A | A 4-9, 4-10, p. 56 | Yes | `impellerOuterLoop` | acts when $\bar r_1/r_2>\varepsilon_{lim}$ |
| 19 | $\lambda$ with $0.022\ln\phi$; factor 1.02 | A | A 6-5 and text, p. 114. S 3.20, p. 22 prints 0.22 | Yes | `impellerOuterLoop` | as 2 |
| 20 | $K_\lambda$ | A | S 3.21, p. 22; A 6-4, p. 114 | Yes: A95 (4), p. 3 prints it legibly and agrees with S | `impellerOuterLoop` | |
| 21 | $A_2=\dot m/(\rho_2C_{m2})$ (default). Legacy: $\lambda\dot m/(\rho_2C_{m2})$ | A; legacy **D** (F4) | S 3.28, p. 23 supports the legacy form. S 3.53, p. 31 and A 4-3, 4-5, 6-20 (p. 52, 121) use $\dot m/(\rho_2C_{m2})$; A95 (17), p. 5 confirms A | Yes | `impellerOuterLoop` | |
| 22 | $I_B=\sigma(1+\lambda C_{m2}\tan\beta_2/U_2)$ (default). Legacy: without $\lambda$ | A; legacy **D** (F4) | A 6-20, p. 121 and A95 (17), p. 5 have $\lambda C_{m2}$ | Yes | `impellerOuterLoop` | follows from 21 |
| 23 | sign of $\tan\beta_2$ | B | A 4-5 (tangent angles) converted; S 3.29 prints the opposite sign | Yes | `impellerOuterLoop` | see header |

## 2. Inlet

| # | Equation or quantity | Class | Source, page | Checked | MATLAB location | Range or condition |
|---|---|---|---|---|---|---|
| 24 | $C_{m1}=U_1\tan\alpha_1'$ (tangent) | A | A 6-21, p. 121 | Yes | `iterateInletSizing` | uniform $C_m$ |
| 25 | $\beta_1$ linear in $r$ | A | A p. 119; A95 p. 4 ("for modest rake angles"); S 3.54, p. 31 | Yes | `iterateInletSizing` | an assumption of the sources; the straight-line blade departs from it (F9, [12](12_Inlet_Verification.md)) |
| 26 | $i_h$ formula, endwall and flow-angle term | B | S 3.55, p. 31, from S 2.20, p. 15 and 3.54 | Yes, re-derived | `endwallIncidence`, `incidenceTerms` | flow angle not linear in $r$ |
| 27 | $i_s=0.25i_h$ | A | A p. 119; A95 p. 4; S (3.55), p. 31 and p. 108. S's text on p. 28 and 31 states the reverse | Yes | `endwallIncidence` | |
| 28 | annulus march | A | S 3.56-3.59, p. 31-33 | Yes | `iterateInletSizing` | |
| 29 | $\bar\alpha_1'=60°$ from meridional | A | A p. 115 (30° from tangent); S p. 28 | Yes | `opts.inlet` | estimate for minimum $W_1$ |
| 30 | $\bar i_1=0$ | A | A p. 117 | Yes | `opts.inlet` | "first estimate" only |
| 31 | incidence limit for choke, impeller | **missing** (F7) | A95 (12), p. 4 = A 6-15, p. 117: $\sin\beta_1\ge1.2\,W_1/a_1^{*\prime}$ | Yes, as printed. **The printed form cannot be met here**; the reading with $W_{m1}$ is my inference, see [04 §5](04_Throat_Choking_Investigation.md) | `incidenceLimit`: printed form evaluated and flagged unattainable; the $C_{m1}$ reading is a HYPOTHESIS, off by default (D7) | applied by A to impeller *and* vaned diffuser |

## 3. Size corrections

| # | Equation or quantity | Class | Source, page | Checked | MATLAB location | Range or condition |
|---|---|---|---|---|---|---|
| 32 | $c_{d,lam},\ c_{d,turb}$ | A | CR 10.23, p. 307 (Dietmann et al. 2020) | via CR; gives 0.0120 at $Re=10^7$, smooth, CR's reference | `sizeCorrection` | |
| 33 | blending $P$, $k_1=2.656$, $k_2=5$ | A | CR 10.24, p. 307 | via CR | `sizeCorrection` | |
| 34 | $\Delta\eta=-\beta_{ref}\Delta c_d/c_{d,ref}$ | A | CR 10.36, p. 311 | via CR | `sizeCorrection` | |
| 35 | $\beta_{ref}=0.05+0.002/(\phi_{t1}+0.0025)$ | A | CR 10.37, p. 313 | via CR | `sizeCorrection` | agreement "generally within 25 %" (CR) |
| 36 | $\Delta\eta_{cl}$, $K_{cl}=-0.3$ | A | CR 8.57, p. 279 (Pampreen 1973) | via CR | `sizeCorrection` | |
| 37 | reference machine: 300 mm, 0.4 mm | E | inside CR p. 326 (> 250 mm) and p. 340 (0.3 to 0.5 mm) | Yes | `opts.corr` | |
| 38 | clearance 0.2 mm | E | Czarnecki & Olsen (2018): 0.15 to 0.2 mm in micro engines | Yes | `opts.corr` | |
| 39 | $Ra=1.6$ µm | E | none | n/a | `opts.corr` | |
| 40 | Casey-Robinson target | A | CR 10.55, p. 328 | Yes | `stageTargetEta` | optional |

## 4. Geometry

| # | Equation or quantity | Class | Source, page | Checked | MATLAB location | Range or condition |
|---|---|---|---|---|---|---|
| 41 | axial length | A | A 6-3, p. 113; S 3.40, p. 25 | Yes | `impellerGeometry` | |
| 42 | hub arc and straight piece | A | S 3.41-3.45, p. 26 | Yes | `impellerGeometry` | |
| 43 | three-point spline; divisor $X_3-X_1$ | A | A 7-15 to 7-20, p. 137. S 3.48, p. 27 prints $X_3-X_2$ | Yes, re-derived | `clampedSpline3` | |
| 44 | stations at equal arc length (default). Legacy: uniform in rotated $X$ | A; legacy **D** (F1) | S p. 28, 33-34, App. B p. 131-133; A p. 131 need equal meridional fractions | Yes | `clampedSpline3` | hub is correct |
| 45 | quasi-normal obliquity | A | A 7-34, p. 142 | Yes | `impellerGeometry` | |
| 46 | mid area: mean of the net end areas, net passage by S 3.61 (default). Legacy: $\tfrac12(A_{1,gross}+A_{2,net})$, gross passage | A; legacy **D** (F6) | S 3.61, p. 34: net areas | Yes | `impellerGeometry` | |
| 47 | exit width | A | S 3.60, p. 34 | Yes | `impellerGeometry` | |
| 48 | blade angle laws; $A=-4(\beta_2-2\bar\beta_h+\beta_{1h})$ | A | A 6-17, p. 119. S 3.36, p. 24 omits the 2 | Yes, re-derived | `impellerGeometry` | |
| 49 | rake balance through $K\le1$, 15° guide | A | A p. 119 | Yes | `impellerGeometry` | |
| 50 | thickness shape, 10 % ramp | A | S p. 25 | Yes | `bladeThickness` | |
| 51 | $t_{B1}=0.02r_2$, $t_{B2}=2t_{B1}$ | **E** (F5) | none. S p. 30 and A p. 118 leave the value to the designer | n/a | `impellerDesign`, `impellerGeometry` | thicker than the published examples found |
| 52 | taper law (option) | A | CR 19.1, p. 649, example 0.03 to 0.01 of $r_2$ | Yes | `bladeThickness` | |
| 53 | blade surfaces normal to camber | A | A sec. 7.5; S 4.47-4.49, p. 46 | Yes | `bladeSurface` | |

## 5. Throat, choke, tip transition

| # | Equation or quantity | Class | Source, page | Checked | MATLAB location | Range or condition |
|---|---|---|---|---|---|---|
| 54 | throat = minimum blade spacing | A | CR p. 355; A 7-50 to 7-53, p. 147-148 | Yes | `throatGeometry` | |
| 55 | flow-normal strip area | C | vector area of a quadrilateral | derived | `throatGeometry` | |
| 56 | leading-edge estimate $A_{LE}$ | A | CR 11.29, p. 355 | Yes | `impellerThroat` | assumes the throat is at the leading edge |
| 57 | $T^*,\rho^*$, choke flow | A | CR 11.30-11.34, p. 356; rms radius p. 357. Origin: Lown & Wiesner (1959) | via CR; re-derived | `impellerThroat` | isentropic, one stream tube |
| 58 | $a^*=\sqrt{(\gamma-1)c_pT^*}$ | F | maximum of $\rho W$ for the package's gas constants | derived | `impellerThroat` | |
| 59 | $C_r$, choking loss onset 1.1 | A | A 5-31, 5-32, p. 83; 5-62, p. 90 | Yes | `impellerThroat` | |
| 60 | $x=A_{LE}/A_{th}$ | B | A's $A_1\sin\beta_1$ equals CR 11.29's sum | Yes | `impellerThroat` | |
| 61 | inducer stall $W_{1s}/W_{th}\ge1.75$ | A | A 5-29, p. 82 | Yes | `impellerThroat` | not evaluable when choked |
| 62 | acceptance: margin > 0 | E | user decision, Sprint 1 | n/a | `acceptanceGate` | necessary, not sufficient |
| 63 | mixed-out transition | D | Johnston & Dean (1966), momentum balance | Yes: JD (25), (26), p. 55, incompressible. The code's compressible form is an extension with the same low-Mach limit | `impellerTipTransition` | F8: possibly a second count, not proven |
| 64 | $p_0$ held transition | A | A sec. 9.4, p. 177 | Yes | `impellerTipTransition` (option) | |

## 6. Diffusers and exit system

| # | Equation or quantity | Class | Source, page | Checked | MATLAB location |
|---|---|---|---|---|---|
| 65 | march for $M^2$, $\tan\alpha$ | A | S 6.25, 6.29, p. 81 (after Stanitz 1952) | Yes; independent solution agrees | `vanelessDiffuser` |
| 66 | static pressure, wrap | A | S 6.31, p. 82; S 6.33 | Yes | `vanelessDiffuser` |
| 67 | $C_f=k(1.8\times10^5/Re)^{0.2}$ | A | S 6.34, p. 82 | via S. Original Japikse (1996) **UNVERIFIED**: the project PDF has no readable text | `vanelessDiffuser` |
| 68 | $k=0.010$ | E | inside 0.0056 to 0.025 (Japikse via S p. 86). At design $Re$ it gives $C_f=0.0095$, inside the 0.005 to 0.01 of JD p. 59 | range yes, value is a choice (D10) | `opts.diffuser.k` |
| 69 | wall shapes | A | S 6.36-6.44, p. 84-85; sign of A in 6.39 corrected | Yes | `vanelessDiffuser` |
| 70 | $r_3/r_2=1.1$, pinch 0.9, $r_5/r_2=1.8$ | E | A 6-23, p. 121 gives $1.55+\phi$ for $r_4/r_2$ | Yes | `opts.diffuser` |
| 71 | viscosity | A | S 2.11, p. 12 | Yes | `gasProperties` |
| 72 | vaned diffuser sizing | A | A 6-25 to 6-28, p. 122; 9-1 to 9-16, p. 170-174; 9-19 to 9-29, p. 178-181 | read on the page, [23](23_Radial_to_Axial_Exit.md) section 8 | `exitSystem`, `vanedDiffuser` |
| 73 | bend | A | A 6-29 to 6-31, p. 123; 5-44 to 5-46, p. 86; 5-54, 5-56, p. 87 | read on the page; entropy form re-derived | `radialAxialBend` |
| 73a | vaned diffuser analysis, optional | A | A 5-62 to 5-88, p. 90-95; the form of the blockage loss is an interpretation | read on the page; independent solution agrees | `vanedAnalysis` |
| 73b | axial rows, optional | A | A 5-9 to 5-21, p. 76-78 | read on the page; independent solution agrees | `cascadeAnalysis` |
| 73c | handover between components, optional | A | A p. 90, p. 102; 5-43, p. 85 | Yes | `stageAnalysis`, `exitAnalysis` |
| 74 | deviation, solidity | A | GTT 5.29, p. 236; A 5-86, p. 94 | Yes | `vanedDiffuser`, `deswirlCascade` |
| 75 | diffusion factor, profile loss | A | GTT 5.7, p. 194; 5.38, p. 242 | Yes | `deswirlCascade` |

## 7. Differences between secondary and original sources

| Item | Schiff (2013) | Aungier (2000) | Resolution |
|---|---|---|---|
| $\lambda$ log coefficient | 0.22 (3.20) | 0.022 (6-5) | A. With 0.22 the tip blockage would be 38 % |
| hub cubic coefficient | factor 2 missing (3.36) | present (6-17) | A; S's form fails its own end condition |
| spline divisor | $X_3-X_2$ (3.48) | $X_3-X_1$ (7-17) | A; S's form leaves a slope jump |
| incidence split | text: hub is a quarter of shroud | shroud is 25 % of hub (p. 119) | A; S's equation (3.55) agrees with A |
| tip area | (3.28) with $\lambda$, (3.53) without | without; $\lambda$ in the work equation | **A** for the option `tipDistortion='work'`; S's printed example (fig 8.9) follows it too. Default unchanged, decision D4 |
| total pressure | isentropic law with polytropic head (3.17) | polytropic | GTT 2.15 |

**Aungier's 1995 paper against his 2000 book.** The code follows the book, which is later and says so for the axial length.

| Item | A95 | A (2000) | Effect |
|---|---|---|---|
| axial length | $\Delta z/d_2=0.08+1.58\phi$ (3), p. 3 | $0.014+0.023\,d_2/d_{0h}+1.58\phi$ (6-3) | JetCat 33.5 mm against 40.6 mm |
| vaned $\alpha_2$ | $200\phi^2$ (11), p. 4 | $585\phi^2$ (6-13), also S 3.23 | 19.6° against 24.8° at $\phi=0.116$. Vaned mode only |
| $b/R_c$ limit | 1 | 0.5 (p. 120) | JetCat 0.493 meets both |
| $\Delta W$ | (19) prints without $L_B$ and with half the factor | 4-42 and 6-22 agree with CR 7.38 | A95 is dimensionally incomplete as printed. Not used |

Blade thickness: A95 also gives no value and says that it differs between organisations. F5 therefore stays without a source.

## 8. Citation errors found in the project's notes

- ASME **95-GT-078** is "Centrifugal Compressor Stage Preliminary Aerodynamic Design and Component Sizing". The project notes had attached it to "Mean Streamline Aerodynamic
  Performance Analysis of Centrifugal Compressors", which is J. Turbomach. 117(3):360-366, doi 10.1115/1.2835669.
- The "NASA 8:1" case is **not** the machine of NASA CR-134782. See [06](06_Verification_and_Validation.md).

## 9. What I could not verify, and what is needed

Received and read on 27 December 2026: Aungier 95-GT-78, Johnston & Dean (1966).

| Item | Needed from you |
|---|---|
| Friction law $C_f=k(1.8\times10^5/Re)^{0.2}$ and its range of $k$ | D. Japikse, *Centrifugal Compressor Design and Performance*, Concepts ETI, 1996. **Not** *Introduction to Turbomachinery* (Japikse & Baines), which is the PDF in the project |
| Whether A95 (12) means the meridional velocity | your decision (D7). A worked example or a later edition of A would settle it |
| Ordinate of JD Fig 14 | a second source for that test, see [06 §5](06_Verification_and_Validation.md) |
| Micro-compressor choke data | Rodgers, ASME 98-GT-032 (library access) |
