# 22 Fixed impeller and vaneless diffuser

Sprint 2B, 1 January 2027. **Opt-in function `stageAnalysis.m`. No production file, option, default or baseline changed.** Nothing is compared with a measurement.

The vaneless diffuser is a **verification reference** here. The engine needs the radial-to-axial system of [23](23_Radial_to_Axial_Exit.md).

**[P]** printed, **[I]** interpretation, **[D]** derived here, **[N]** computed here. Page numbers without a name: Aungier (2000). Points: inlet flow angle / requested incidence, 73 576 rpm, 0.90 kg/s, 127 mm.

## 1. Result

| Total pressure ratio [N] | 62°/+8° | 64°/+8° | 62°/+10° | 64°/+14° |
|---|---|---|---|---|
| Impeller exit, entropy preserved (primary) | no exit state | 3.6444 | 3.6780 | 3.7074 |
| **Station 5, primary** | **not evaluated** | **3.3250** | **3.3573** | **3.3826** |
| Impeller exit, actual state (sensitivity) | 3.2915 | 3.7660 | 3.7931 | 3.8163 |
| **Station 5, sensitivity** | **3.0186** | **3.4311** | **3.4574** | **3.4772** |
| Loss in the diffuser, primary / sensitivity | – / 8.29 % | 8.76 / 8.89 % | 8.72 / 8.85 % | 8.76 / 8.89 % |

- **All seven ratios of the independent assessment are confirmed in every printed digit**, with no constant fitted: by its own script on a clean copy of `8907c81`, through the new function, and by an own solution in Python ($4\cdot10^{-9}$ with equal gas data).
- **No wheel reaches 3.6.** With the primary reading the diffuser may lose 1.2 to 2.9 % for that. It loses 8.7 to 8.8 %.
- The sizing says 3.60. That number stays apart, in `st.design`.
- Station 5 lies at $r_5=1.8\,r_2$. That is 228.6 mm in diameter, more than the whole engine (175 mm).
- "Station 5" means the vaneless exit here. In document 23 and in `exitSystem.m` station 5 is the axial annulus.

## 2. The interface

The impeller analysis returns numbers of two different states. 64°/+8°, primary [N]:

| | Between the blades | Behind the wheel, full annulus |
|---|---|---|
| Area | $(2\pi r_2-Zt_{B2}/\cos\beta_2)\,b_2$ | $2\pi r_2b_2$, 10.4 % larger |
| $C_m$, $C_u$ in m/s | 212.6, 300.1 | 188.3, 300.1 |
| Static pressure, temperature | 192.0 kPa, 365.8 K | 200.9 kPa, 374.4 K |
| Mach number | 0.959 | 0.913 |
| Total temperature | 433.07 K, without parasitic work | 436.84 K, with it |
| Total pressure | – | 344.7 kPa |

The left column closes the mass flow. The totals of (5-43) belong to the right one. Used as one state they give 10.4 to 11.4 % too much mass flow and an energy error of 3.768 K.

**Step 1, totals behind the blades** [P] (5-43) and the sentence below it, p. 85; perfect gas [D]:
$$T_{02}=T_{01}+\frac{I\,U_2^2}{c_p},\qquad p_{02}=p_2\left(\frac{T_{02}}{T_{02}-C_2^2/2c_p}\right)^{\gamma/(\gamma-1)}.$$

**Step 2, full annulus** $A=2\pi r_2b_2$, with $\dot m$, $T_{02}$, $p_{02}$ and $r_2C_{u2}$ kept [D], root with the lower $C_m$:
$$T=T_{02}-\frac{C_m^2+C_{u2}^2}{2c_p},\qquad p=p_{02}\left(\frac{T}{T_{02}}\right)^{\gamma/(\gamma-1)},\qquad \dot m=\frac{p}{RT}\,C_m\,A .$$

This is the existing mode `massAngMom` of `impellerTipTransition.m`.

**Does it follow the book?**

| Question | Answer |
|---|---|
| Which data go from one component to the next? | Total state, mass flow, angular momentum: p. 102. For the vanes p. 90 says the same and lets the mass balance supply the rest [P] |
| Is mixing missing? | No. (5-36) charges the distortion, (5-37) to (5-39) the wake. (5-38) mixes the wake down to $C_{m2}A_2/(\pi d_2b_2)$, which is the full annulus [P, p. 84] |
| What would `mixedOut` do? | Charge that step again: -0.007 to -0.010 in pressure ratio [N]. It stays selectable as a control |
| Why is $C_u$ unchanged? | No blade force acts behind the blades, p. 84 [P] |
| Where does the book stop? | He takes the density as constant in (5-38), which gives 192.6 m/s. Here the density is solved for, 188.3 m/s. He prints no static state on the annulus [I] |
| How is parasitic work counted? | Once, as heat at the static pressure between the blades. It raises $T_{02}$ by $I_{par}U_2^2/c_p$ = 3.768 K and leaves the velocity unchanged |
| A misprint? | (5-43) carries primes, which mark relative quantities elsewhere. The text says absolute, and so it is read [I] |

**Conservation**, right before and right behind the transition [N]:

| | Before | Behind |
|---|---|---|
| Mass flow, kg/s | 0.900000 | 0.900000 |
| Total temperature, K | 436.8391 | 436.8391 |
| Angular momentum $rC_u$, m²/s | 19.05312 | 19.05312 |
| Total pressure, kPa | 344.7497 | 344.7497 |

Largest relative residual over all solutions: $2\cdot10^{-14}$. The values are in `interface.balance` of every result.

## 3. The vaneless diffuser as it is

`vanelessDiffuser.m` is unchanged and called with the design's own values: $r_3/r_2=1.10$, $b_3/b_2=0.90$, $r_5/r_2=1.80$, $b_5=b_3$, $k=0.010$, 400 steps. It integrates thesis equations (6.25), (6.29), (6.33). They are equivalent to [D]
$$\frac{d(rC_u)}{dm}=-\frac{c_f\,r\,C\,C_u}{b\,C_m},\qquad \frac{d\ln p_0}{dm}=-\frac{c_f\,C^3}{b\,C_m\,R\,T},\qquad c_f=k\left(\frac{1.8\cdot10^5}{Re}\right)^{0.2}.$$
The Python check integrates this second form.

So the chain is an impeller analysis after Aungier coupled to the package's diffuser. It is not Aungier's stage model.

## 4. Checks

Code commit `9d82dec60536f83377d10672099cd957a64de369`, GNU Octave 8.4.0. Counts of all suites: [23](23_Radial_to_Axial_Exit.md), section 10.

| Check | Result |
|---|---|
| Friction zero, consistent gas | total pressure and $rC_u$ constant to $10^{-8}$ |
| 400 → 800 steps | $2\cdot10^{-9}$ in pressure ratio. The error falls at least 15 times when the steps are halved |
| Gas data | $c_p=1005$ does not fit $\gamma R/(\gamma-1)=1004.5$ J/(kg K). Casey and Robinson (10.60), p. 332, require equality. Effect: +0.026 % in pressure ratio, and a rise of total pressure by 0.025 % at the first node. `'ConsistentGas', true` removes both |
| Angular momentum | wall shear, integrated on its own, closes it to $10^{-6}$ |
| Failed closures | a status and NaN, never a number, see below |

| Status | Case in the tests |
|---|---|
| impeller `throat screen failed` | reference inlet 54.2°/0° |
| impeller `no exit state` | 62°/+8°, primary |
| diffuser `inlet choked` | half the exit width |
| diffuser `march incomplete` | pinch to 45 % |
| diffuser `numerical failure` | impossible wall distance; the message is kept |
| `not evaluated` | everything behind a failed component |

`testImpellerAnalysis` keeps its 34 checks. One of them, that no other file mentions the analysis, now exempts the new optional files. No tolerance changed.

## 5. What Aungier's section 5.4 has and the existing diffuser does not

| Equation, page | His model [P] | Existing diffuser | Size, 64°/+8° [N] |
|---|---|---|---|
| (5-44), p. 86 | continuity with blockage $B$ | $B=0$ | see (5-58) |
| (5-45), p. 86 | angular momentum with wall friction | the same | – |
| (5-46), p. 86 | meridional momentum with friction, diffusion term $dI_D/dm$, curvature term $I_C$ | entropy form, identical without the last two terms [D] | – |
| (5-47), p. 86 | energy | the same | – |
| (5-48) to (5-53), p. 86 | diffusion loss. $D=-(b/C)\,dC/dm$, limit $D_m=0.4(b_1/L)^{0.35}\sin\alpha$; $E=1-0.2(D/D_m)^2$ below the limit, $0.8\sqrt{D_m/D}$ above; $dI_D/dm=-2(p_t-p)(1-E)\,dC/dm/(\rho C)$ | **missing** | $D/D_m$ 0.62 to 1.04. Loss coefficient about 0.15. The friction of the march has 0.21 |
| (5-54), (5-55), p. 87 | extra loss where $rb$ grows faster than $1+0.16\,m/b_1$ | missing | never reached |
| (5-56), p. 87 | curvature loss $I_C=\kappa_m(p_t-p)C_m/(13\rho C)$ | missing | he calls it negligible for vaneless diffusers |
| (5-57) to (5-61), p. 87–88 | 1/7-power boundary layers, $B=2\delta/8b$, $rC_u=rC_{ue}(1-2\delta/4.5b)$, start $2\delta/b=1-(b/r)^{0.15}$ | missing | $B$ 0.036 at the start, at most 0.125 |
| $c_f$, p. 74–75, 88 | pipe friction with $2\delta$ as diameter | $k(1.8\cdot10^5/Re)^{0.2}$ | 0.0044 to 0.0061 against 0.0098 to 0.0114 |

- **Together about 2 to 3.5 % less pressure ratio at station 5** [N]. This is an estimate on the existing solution and not a solution of his model: his friction is about half, his diffusion loss comes on top.
- So $k=0.010$ may partly stand for the missing diffusion loss. That is my reading, no source says it.
- His blockage of the impeller exit (behind (5-36)) and his blockage of the diffuser (5-58) are different quantities. Neither may be handed to the other.
- Evidence for his model: more than 35 stage tests, p. 86–88, Figs. 5-7 to 5-9. The existing one: measured losses of Johnston and Dean, [11](11_Solver_Verification.md).
- **Not implemented, your decision.** If the vaneless diffuser stays a reference, it can wait. The axial system has only a short gap in front of the vanes and the bend. The bend already contains (5-56).

## 6. Assumptions and uncertainties

- Everything of [21](21_Fixed_Impeller_Analysis.md), section 6, above all the reading of (5-25). It is worth 2.8 to 3.2 % at station 5.
- Uniform flow behind the wheel. Wake and distortion are mixed out at once, without a length.
- The friction constant is a choice. Japikse reports 0.0056 to 0.025 for $k$ (through Schiff, p. 86).
- Same geometry evaluation and same reading of the pages in MATLAB and Python. Agreement shows a correct implementation and says nothing about the accuracy of the model.
- **Not run in native MATLAB.**

## 7. Reproduce

```matlab
design = meanlineSolve(cfg);
st = stageAnalysis(design, 'Verbose', true);          % both readings, station 5
st.entropy.vaneless.status, st.entropy.interface.balance
testStageAnalysis                                     % solves five designs
```

    octave-cli --eval "addpath('verification'); dumpStageAnalysis('stage.csv')"
    python3 verification/stage_analysis_check.py stage.csv
    python3 investigation/exit_system.py stage.csv vaneless

Results: `verification/results/110` (the assessment's scripts), `111` (all stations), `112` (Python), `116` (tests), `117` (deliberate errors).
