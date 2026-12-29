# 01 Mathematical foundation

> **Legacy forms.** The numbers here were made with the defaults before [13](13_Default_Migration_Plan.md), now `sourceOptions('legacy')`. The equations marked F1 to F4 and F6 describe those forms; the published ones, now the defaults, are in [11](11_Solver_Verification.md).

Reviewed code: commit `91bec64` (branch `sprint1-correctness`). The numbers in the worked example come from
`verification/matlab_reference.json`, JetCat P500 preset, mode 1.

Each section gives purpose, published equation, derivation, MATLAB form, assumptions, meaning, what happens when an
assumption fails, and the JetCat numbers. Sources are abbreviated **A** = Aungier (2000), **S** = Schiff (2013),
**CR** = Casey & Robinson (2021), **GTT** = Saravanamuttoo et al. (7th ed.). Page numbers are printed pages. Equation
status and class (A to G) are in [02](02_Equation_Traceability.md). "F1" to "F9" are the audit findings, defined in
[04](04_Throat_Choking_Investigation.md) and decided in [08](08_Engineering_Decision_Log.md).

## 0. Conventions

**Frames.** $C$ is velocity in the absolute (stationary) frame, $W$ in the relative (rotating) frame, $U=\omega r$ the
blade speed. They are linked by $C_\theta = W_\theta + U$ and $C_m = W_m$.

**States.** $T, p, \rho$ are static. $T_0, p_0$ are stagnation in the absolute frame. $T_0'$ is stagnation in the
relative frame. For a perfect gas

$$T_0 = T + \frac{C^2}{2c_p},\qquad \frac{p_0}{p}=\left(\frac{T_0}{T}\right)^{\gamma/(\gamma-1)},\qquad \rho=\frac{p}{RT}.$$

(S 2.1, 2.5, 2.6, p. 11-12.) $T_0$ is constant through a stationary adiabatic part, but **not** through the rotor. There the conserved quantity is rothalpy:

$$I_{roth} = h_{0} - U C_\theta = h + \tfrac12 W^2 - \tfrac12 U^2 .$$

*Derivation.* Euler's equation for a steady adiabatic streamline gives $h_{02}-h_{01}=U_2C_{\theta2}-U_1C_{\theta1}$, so
$h_0-UC_\theta$ is constant. Substitute $C^2 = C_m^2 + (W_\theta+U)^2 = W^2 + 2UW_\theta + U^2$ and
$UC_\theta = UW_\theta+U^2$. Then $h+\tfrac12C^2-UC_\theta = h+\tfrac12W^2-\tfrac12U^2$ (S 2.21-2.26, p. 15-17).

**Angles.** The code and S measure from the **meridional** direction, negative against rotation. A measures from the
**tangent**. Conversion: $\beta_{tangent}=90^\circ+\beta_{meridional}$, so $\sin\beta_t=\cos\beta_m$ and
$\cot\beta_t=-\tan\beta_m$. Flow angles are written $\alpha'$ (relative) and $\alpha$ (absolute), blade angles $\beta$.

**Incidence.** $i=\beta-\alpha'$ in the meridional convention. Positive $i$ means the blade is *less* tangential than the
flow, which opens the passage.

**Geometric and aerodynamic areas.** *Geometric* area is measured on metal. *Net* area is geometric area minus blade
metal. *Effective* area is net area reduced by boundary-layer blockage or contraction. *Critical* area $A^*$ is not
metal at all: it is the area at which the design flow would just be sonic.

**Gas.** Air with $\gamma=1.4$, $R=287$ J/(kg K), $c_p=1005$ J/(kg K). These are not exactly consistent:
$c_p/(c_p-R)=1.39972$. The effect is below 0.03 %, but it is why the choke flux uses $a^*=\sqrt{(\gamma-1)c_pT^*}$ (section 10).

**Inputs of the example.** $\dot m=0.9$ kg/s, $N=80\,000$ rpm, $r_2=63.5$ mm, $r_{1h}=12$ mm, $T_{01}=287$ K,
$p_{01}=94\,598$ Pa, $\bar\alpha_1'=-60^\circ$, $\bar i_1=0$, vaneless diffuser, open impeller.

---

## 1. Flow coefficient

**Purpose.** One number that fixes the duty. Every correlation in the method is a function of it.

$$\phi=\frac{\dot m}{\rho_{01}\,\pi r_2^2\,U_2}\qquad\text{(S 3.1, p. 19)},\qquad U_2=\frac{2\pi N}{60}\,r_2 .$$

| Symbol | Meaning | Unit |
|---|---|---|
| $\dot m$ | mass flow | kg/s |
| $\rho_{01}$ | inlet **stagnation** density $p_{01}/(RT_{01})$ | kg/m³ |
| $r_2,\ U_2$ | tip radius, tip speed | m, m/s |

**Derivation.** Divide the inlet volume flow at stagnation density by a reference flow, disc area times tip speed. CR use
$\phi_{t1}=\dot V_{t1}/(U_2D_2^2)=\tfrac{\pi}{4}\phi$, because $\pi r_2^2=\tfrac{\pi}{4}D_2^2$ (CR 10.56, p. 329).

**MATLAB.** `impellerChain.m`: `phi = cfg.m_dot/(cfg.rho_1*pi*cfg.r2^2*U2)`.

**Meaning.** Small $\phi$: narrow passages, friction dominates. Large $\phi$: wide passages, high inlet Mach number.

**Limits.** A's reference stages cover $0.009\le\phi\le0.125$ and stage PR up to 3.5, extended by analysis to
$0.003\le\phi\le0.2$ (A p. 111). The JetCat preset is inside for $\phi$ and outside for PR.

**JetCat.** $\rho_{01}=1.14847$ kg/m³, $\omega=8377.58$ rad/s, $U_2=531.98$ m/s, $\phi=0.11629$, $M_{u2}=U_2/a_{01}=1.567$.

---

## 2. Work and efficiency targets

**Purpose.** Turn $\phi$ into the work the wheel absorbs and the head it is expected to deliver.

Open impeller (A 6-2, 6-8, 6-9, p. 112-114; S 3.8-3.13, 3.18, p. 20-21):

$$I=0.68-\left(\frac{\phi}{0.37}\right)^3+\frac{0.002}{\phi},\qquad I_{par}=\frac{0.002}{\phi},\qquad I_B=I-I_{par}$$

$$\mu_{p,VD}=0.59+0.7\phi-7.5\phi^2-\frac{0.00025}{\phi},\qquad \eta_{p,VD}=\frac{\mu_{p,VD}}{I}$$

$$\eta_{p,VLD}=\eta_{p,VD}-\frac{0.017}{0.04+5\phi+\eta_{p,VD}^3},\qquad \eta_I=0.95-\frac{0.0005}{\phi}$$

$I$ total work coefficient, $I_{par}$ parasitic work (leakage, disc friction), $I_B$ blade work, $\mu_p$ polytropic head
coefficient, all divided by $U_2^2$. $VD$/$VLD$: vaned/vaneless diffuser. $\eta_I$ is the impeller *internal* efficiency.

**Derivation.** None: these are curve fits (A p. 111-114).

**MATLAB.** `aungierHead.m`. All constants match the printed pages.

**Meaning and limits.**
- They are **design targets** for well-made industrial stages, not a loss model. They see $\phi$ and nothing else.
- They describe large machines. CR p. 326 asks for size corrections below 200 mm diameter (section 7).
- They contain no Mach number loss (CR p. 326). At $M_{u2}=1.57$ this is an extrapolation.
- If violated, efficiency is too high and nothing in the calculation will show it.

**JetCat.** $I=0.66615$, $I_{par}=0.01720$, $I_B=0.64895$, $\mu_{p,VD}=0.56783$, $\eta_{p,VD}=0.85240$, vaneless
penalty $0.01370$, $\eta_{p,VLD}=0.83870$, $\eta_I=0.94570$. Shaft power $\dot mIU_2^2=169.7$ kW.

---

## 3. Inlet sizing and incidence

**Purpose.** Find the eye radius that passes the design flow, and the blade angles at the leading edge.

**Governing equations.**

1. Velocity triangle, no prewhirl (A 6-21, p. 121): $C_{m1}=\omega \bar r_1/\tan|\bar\alpha_1'|$.
2. Static state: $T_1=T_{01}-C_1^2/2c_p$, $p_1=p_{01}(T_1/T_{01})^{\gamma/(\gamma-1)}$, $\rho_1=p_1/RT_1$.
3. Continuity on the net annulus (S 3.56-3.58, p. 31-33):

$$\frac{\dot m}{\rho_1C_{m1}}=\int_{r_{1h}}^{r_{1s}}\left(2\pi r-\frac{Z\,t_{B1}}{\cos\beta_1(r)}\right)dr$$

4. $\bar r_1$ divides the net area into equal halves (S 3.59, p. 33).
5. Blade angle linear in radius (S 3.54, p. 31): $\beta_1(r)=\beta_{1h}+f(\beta_{1s}-\beta_{1h})$, $f=\dfrac{r-r_{1h}}{r_{1s}-r_{1h}}$.
6. Shroud incidence is 25 % of hub incidence (A p. 119).

**Derivation of the hub incidence.** Let $\alpha'_h,\alpha'_s,\bar\alpha'$ be the flow angles at hub, shroud and mean radius, and
$\bar f=f(\bar r_1)$. The mean blade angle must be $\bar\alpha'+\bar i$. Insert $\beta_{1h}=\alpha'_h+i_h$ and
$\beta_{1s}=\alpha'_s+\tfrac14i_h$ into the linear law at $\bar f$:

$$\bar\alpha'+\bar i=\alpha'_h+i_h+\bar f\left(\alpha'_s+\tfrac14i_h-\alpha'_h-i_h\right)$$

Collect $i_h$:

$$i_h=\frac{(\bar\alpha'+\bar i-\alpha'_h)-\bar f(\alpha'_s-\alpha'_h)}{1-\tfrac34\bar f}\qquad\text{(S 3.55, p. 31)}$$

The denominator $1-\tfrac34\bar f$ only follows from a shroud incidence of 25 % of the hub value. S's sentence (p. 28, 31)
says the reverse; his equation agrees with A.

**Between the walls** the blade angle is linear in radius, but the flow angle is not, so the requested incidence is not linear either:
$i(f)=i_h[1+f(k-1)]+(1-f)\alpha'_h+f\alpha'_s-\alpha'(f)$, $k=i_s/i_h$. The numerator of (S 3.55) contains the second part at the mean radius ([12](12_Inlet_Verification.md), section 3).

**Derivation of the marching step.** For a slice of net area $\Delta A$ between $r_i$ and $r_{i+1}$ with
$k=Zt_{B1}/\cos\beta_{1,i}$: $\pi(r_{i+1}^2-r_i^2)-k(r_{i+1}-r_i)=\Delta A$, a quadratic whose positive root is

$$r_{i+1}=\frac{k}{2\pi}+\sqrt{\left(\frac{k}{2\pi}\right)^2-\frac{k\,r_i}{\pi}+\frac{\Delta A}{\pi}+r_i^2}\qquad\text{(S 3.57, p. 33)}$$

**MATLAB.** `iterateInletSizing.m`, `endwallIncidence.m`. Numerics in [05](05_Numerical_Methods.md).

**Assumptions.** Uniform axial velocity, no curvature, zero prewhirl, uniform thickness across the span. CR p. 352 warns that
$C_m$ is really lower at the hub, which makes the hub flow angle more tangential.

**Meaning.** The flow angle varies as $\tan\alpha'\propto r$, but the blade angle is forced to be linear in $r$. The two agree at
one radius only, so the hub and shroud carry incidence even when the mean incidence is zero.

**If violated.** A wrong $C_m$ profile shifts the hub incidence, and the throat with it.

**JetCat.** $C_{m1}=169.83$ m/s, $T_1=272.65$ K, $\rho_1=1.01025$ kg/m³, $r_{1s}=47.66$ mm, $\bar r_1=35.11$ mm, $\bar f=0.6481$.
Gross annulus 6684 mm², blade metal 1439 mm² (21.5 %), net 5246 mm².
Flow angles hub/shroud $-30.62^\circ/-66.96^\circ$. Hub incidence $=(-5.828^\circ)/0.5139=-11.34^\circ$, shroud $-2.84^\circ$.
Blade angles $-41.96^\circ/-69.79^\circ$. $M'_{1}$ mean 1.026, shroud 1.311.

> The hub blade is 11.3° **more** tangential than the flow. CR p. 352 asks for hub incidence well below 10°, and p. 386
> recommends incidence of the *opposite* sign at the hub to open the throat. See [04](04_Throat_Choking_Investigation.md).

---

## 4. Impeller tip state

**Purpose.** Velocity triangle and thermodynamic state leaving the wheel.

$$C_{\theta2}=I_BU_2\ \ (\text{S 3.52, p. 30; A 6-18}),\qquad \tan\alpha_{2,t}=0.26+3\phi\ \ (\text{A 6-10, p. 115}),\qquad C_{m2}=C_{\theta2}(0.26+3\phi)$$

$$T_{02}=T_{01}+\frac{IU_2^2}{c_p},\qquad T_2=T_{02}-\frac{C_2^2}{2c_p}$$

**Impeller total pressure, derivation.** The isentropic law $p_{02}/p_{01}=\tau^{\gamma/(\gamma-1)}$ holds for infinitesimal
steps. Define polytropic efficiency by $\eta_p=dh_{0,is}/dh_0$. With $dh_{0,is}=RT_0\,dp_0/p_0$ and $dh_0=c_pdT_0$:

$$\frac{dp_0}{p_0}=\eta_p\frac{\gamma}{\gamma-1}\frac{dT_0}{T_0}\ \Rightarrow\ \frac{p_{02}}{p_{01}}=\tau^{\,\eta_{p,imp}\gamma/(\gamma-1)},\quad \tau=\frac{T_{02}}{T_{01}}\qquad\text{(GTT 2.15-2.19, p. 58-60)}$$

$\eta_I$ is head per unit **blade** work. Parasitic work heats the gas but adds no head, so on total work

$$\eta_{p,imp}=\eta_I\frac{I_B}{I}+\Delta\eta_{size}.$$

$p_2=p_{02}(T_2/T_{02})^{\gamma/(\gamma-1)}$, $\rho_2=p_2/RT_2$.

**MATLAB.** `impellerOuterLoop.m`, `polytropic.m`. S (3.17), p. 21 uses an isentropic formula with a polytropic head. The code
corrects this (option `headRelation='thesis'` restores it).

**Assumptions.** Zero prewhirl in $C_{\theta2}=I_BU_2$. Correlated $\alpha_2$.

**JetCat.** $C_{\theta2}=345.23$, $C_{m2}=210.20$, $C_2=404.18$ m/s, $\alpha_2=58.66^\circ$. $\tau=1.65360$.
$\eta_{p,imp}=0.92128-0.01619=0.90509$. $p_{02}/p_{01}=4.9198$, $T_2=393.31$ K, $p_2=241.16$ kPa, $\rho_2=2.1364$ kg/m³.

---

## 5. Blade loading and blade count

**Purpose.** Choose the number of blades so that no blade carries too much.

**Derivation** (A 4-41, 4-42, p. 66-67; S 3.32-3.33, p. 24). Torque on the wheel equals the pressure difference on all blades. For
irrotational flow the circulation round one blade is the integral of the velocity difference along it:

$$\oint W\,ds=\int_0^{L_B}(W_s-W_p)\,ds=\frac{2\pi(r_2C_{\theta2}-r_1C_{\theta1})}{Z}=\frac{2\pi r_2U_2I_B}{Z}$$

A assumes a triangular loading, zero at both ends with its peak $\Delta W$ at mid length: $W_s-W_p=\Delta W\,[1-|2s/L_B-1|]$ (A Fig 4-10, p. 66-67).
Its integral is $\tfrac12\Delta W L_B$, so

$$\Delta W=\frac{4\pi r_2U_2I_B}{Z\,L_B},\qquad BL=\frac{2\Delta W}{W_1+W_2}\le0.9\quad\text{(A 6-22, p. 121)}$$

(A writes the same as $\Delta W=2\pi d_2U_2I_B/(ZL_B)$.) Solve for $Z$ at $BL=0.9$ and round **up**, because 0.9 is an upper limit.

| Symbol | Source meaning | Code |
|---|---|---|
| $L_B$ | length of the blade mean camberline, from the geometry | `LBratio*r2` = 63.5 mm (**F2**) |
| $W_2$ | relative velocity of the tip triangle | `Cm2/cos(beta2)`, flow along the blade (**F3**) |

**The two $W_2$ values.** With slip the flow leaves at $W_{\theta2}=C_{\theta2}-U_2=-186.7$ m/s, so
$W_2=\sqrt{C_{m2}^2+W_{\theta2}^2}=281.2$ m/s at $-41.6^\circ$. The code's $C_{m2}/\cos\beta_2=250.9$ m/s assumes no deviation.

**Limits.** An average loading limit. It says nothing about where along the blade the peak occurs.

**If violated.** Too few blades: large slip and separation. Too many: metal closes the inducer.

**JetCat.** $4\pi r_2U_2I_B=275.48$ m²/s. Free $Z=16.448$, integer 17, $BL=0.864$. With the source definitions of $L_B$ and
$W_2$ the count is 13.

---

## 6. Slip, tip distortion and backsweep

**Purpose.** Find the blade angle that delivers $C_{\theta2}$ with a finite number of blades.

**Slip** (Wiesner 1967 as given in A 4-7, p. 55), radial exit, meridional angle:

$$\sigma=1-\frac{\sqrt{\cos\beta_2}}{Z^{0.7}}$$

Valid up to a limiting radius ratio (A 4-9, 4-10, p. 56): $\sigma^*=\sin(19^\circ+0.2\beta_{2,t})$,
$\varepsilon_{lim}=(\sigma-\sigma^*)/(1-\sigma^*)$. JetCat: $\bar r_1/r_2=0.553<\varepsilon_{lim}=0.745$, no correction.

**Tip distortion** (A 6-4, 6-5, p. 114), $\lambda=1/(1-B_2)$ with $B_2$ the tip blockage:

$$K_\lambda=1+\left[0.3+\frac{b_2^2}{L_B^2}\right]\frac{b_2A_2^2\cos^2\beta_2}{L_BA_1^2\cos^2\beta_1},\qquad
\lambda=1.02\left[K_\lambda+\left(\frac{0.00175}{\phi}\right)^2+\frac{0.0015}{\phi}-0.022\ln\phi\right]$$

The 1.02 is for open impellers. S (3.20), p. 22 prints 0.22 for the last constant; A prints 0.022.

**Work equation.** In A the mean tip velocity is $C_{m2}=\dot m/(\rho_2A_2)$ and the core flow is faster by $\lambda$. Only the core follows the blade:

$$I_B=\sigma\left(1+\lambda\frac{C_{m2}}{U_2}\tan\beta_2\right)-\frac{U_1C_{\theta1}}{U_2^2}\qquad\text{(A 4-5, p. 52; 6-20, p. 121; Aungier 1995 eq 17, p. 5; S 3.31, p. 23)}$$

*Derivation.* For infinitely many blades $W_{\theta2}=\lambda C_{m2}\tan\beta_2$, so $C_{\theta2,\infty}/U_2=1+\lambda C_{m2}\tan\beta_2/U_2$. Slip
multiplies this by $\sigma$. Euler's equation subtracts the inlet term. Backsweep is negative, so it lowers the work. S (3.29) prints
the sign for the opposite convention; the code header explains the correction.

**What the code does (F4).** It treats the correlated $C_{m2}$ as the *core* velocity: $A_2=\lambda\dot m/(\rho_2C_{m2})$ and
$I_B=\sigma(1+C_{m2}\tan\beta_2/U_2)$. S (3.28) supports this form; S (3.53) and A do not. Solving for the angle:

$$\tan\beta_2=\frac{U_2}{C_{m2}}\left(\frac{I_B}{\sigma}-1\right)$$

**JetCat.** $\sigma=0.87404$, $\tan\beta_2=-0.65174$, $\beta_2=-33.09^\circ$. $\lambda=1.02(1.00794+0.00023+0.01290+0.04734)=1.08977$.
$A_2=2184$ mm² in the code; the source reading gives 2004 mm² and $\beta_2=-30.8^\circ$.

---

## 7. Size, Reynolds number and clearance

**Purpose.** The targets describe large machines. This wheel is 127 mm.

$$c_{d,lam}=\frac{4k_1}{\sqrt{Re}},\quad c_{d,turb}=\frac{0.544}{\left[-\log_{10}\!\left(0.2\frac{Ra}{c}+\frac{12.5}{Re}\right)\right]^{2.15}},\quad Re=\frac{W_1c}{\nu_1}\qquad\text{(CR 10.23, p. 307)}$$

$$P=\frac1{1+e^{-t}},\ t=k_2\!\left(\frac{c_{d,lam}}{c_{d,turb}}-1\right),\ c_d=Pc_{d,lam}+(1-P)c_{d,turb}\quad\text{(CR 10.24)}$$

$$\Delta\eta_{Re}=-\beta_{ref}\frac{c_{d,2}-c_{d,1}}{c_{d,ref}}\ \text{(CR 10.36, p. 311)},\quad \beta_{ref}=0.05+\frac{0.002}{\phi_{t1}+0.0025}\ \text{(CR 10.37, p. 313)}$$

$$\Delta\eta_{cl}=K_{cl}\left[\frac{\varepsilon}{b_2}-\left(\frac{\varepsilon}{b_2}\right)_{ref}\right],\quad K_{cl}=-0.3\qquad\text{(CR 8.57, p. 279)}$$

State 1 is the same stage scaled to $D_{ref}=300$ mm; state 2 is the actual stage. Efficiency must fall when $c_d$ rises, hence the minus
sign. (Minus signs are lost in the text layer of the project's PDF, so check the sign on the printed p. 311.)

**Assumptions.** $c=L_B$ (inherits F2). $D_{ref}$, $\varepsilon_{ref}=0.4$ mm, $\varepsilon=0.2$ mm and $Ra=1.6$ µm are engineering
assumptions inside published ranges. CR p. 313 quotes agreement within 25 % of the measured change.

**JetCat.** $Re=1.27\times10^6$, $\beta_{ref}=0.0713$, $\Delta\eta_{Re}=-0.01451$, $\varepsilon/b_2=0.0365$ against 0.0309,
$\Delta\eta_{cl}=-0.00168$, total $-0.01619$.

---

## 8. Meridional shape

**Axial length** (A 6-3, p. 113; S 3.40, p. 25): $\Delta z=d_2\left(0.014+0.023\dfrac{d_2}{d_{0h}}+1.58\phi\right)$ = 40.57 mm.

**Hub.** Largest circular arc that fits, plus a straight piece (S 3.41-3.45, p. 26). With slope 0 at the eye and 90° at the tip:
$R_C=\Delta z$ and $L_2=(r_2-r_{1h})-\Delta z=10.93$ mm. If $L_2<0$ the exit slope drops until $L_2=0$: $\cot(\alpha_{C2}/2)=\Delta z/(r_2-r_{1h})$.

**Exit width** (S 3.60, p. 34). Net area equals circumference minus metal, times width:

$$b_2=\frac{A_2}{2\pi r_2-Zt_B/\cos\beta_2}=\frac{2184}{398.98-51.54}=6.286\ \text{mm}$$

**Shroud.** Cubic spline through eye, one interior point, tip (A 7-15 to 7-20, p. 137), in axes rotated 45° so that no slope is infinite.
*Derivation of the interior second derivative.* On an interval of length $h$ with end curvatures $M_a,M_b$ and chord slope $s$:
$y'_a=s-\tfrac h6(2M_a+M_b)$, $y'_b=s+\tfrac h6(M_a+2M_b)$. Clamp both ends and equate slopes at the knot:

$$2h_1M_1+h_1M_2=6(s_1-Y_1'),\quad h_2M_2+2h_2M_3=6(Y_3'-s_2),\quad h_1M_1+2(h_1+h_2)M_2+h_2M_3=6(s_2-s_1)$$

Take half of the first two from the third:

$$M_2=\frac{6(s_2-s_1)+2(Y_1'-Y_3')}{X_3-X_1}$$

The divisor of the slope term is $X_3-X_1$ (A 7-17). S (3.48), p. 27 prints $X_3-X_2$, and the 5 December code followed him.

**Mid-passage area.** The interior point moves until the area on the mid quasi-normal has the required value:
$A_{qn}=\pi(r_h+r_s)\,\ell\cos\varepsilon$, with $\varepsilon$ the angle between the quasi-normal and the true normal (A 7-34, p. 142). The source compares
**net** areas: $\tfrac12(A_{1,net}+A_2)$ with metal removed at mid passage (S 3.61, p. 34). The code compares gross area with
$\tfrac12(A_{1,gross}+A_2)$ (**F6**), which builds the passage too low.

**Station spacing (F1).** The source joins hub and shroud points at the **same fraction of meridional length** (S p. 28, 33-34; A p. 131). The code
takes equal steps in the rotated abscissa. Station "$\zeta=0.10$" lies at 13.2 % of the shroud length.

---

## 9. Blade shape

**Angles** (A 6-17, p. 119; S 3.34-3.39, p. 24):

$$\beta_s=\beta_{1s}+(\beta_2-\beta_{1s})(3\zeta^2-2\zeta^3),\qquad \beta_h=\beta_{1h}+A\zeta+B\zeta^2+C\zeta^3$$

*Derivation of A, B, C.* Four conditions: $\beta_h(0)=\beta_{1h}$, $\beta_h(\tfrac12)=\bar\beta_h$, $\beta_h(1)=\beta_2$, $\beta_h'(1)=0$. The last three read
$\tfrac A2+\tfrac B4+\tfrac C8=\bar\beta_h-\beta_{1h}$, $A+B+C=\beta_2-\beta_{1h}$, $A+2B+3C=0$. Solution:

$$A=-4(\beta_2-2\bar\beta_h+\beta_{1h}),\quad B=11\beta_2-16\bar\beta_h+5\beta_{1h},\quad C=-6\beta_2+8\bar\beta_h-2\beta_{1h}$$

S (3.36) prints $A$ without the factor 2; it then fails $\beta_h(1)=\beta_2$. A has it.

**Wrap.** A blade element of angle $\beta$ gives $\tan\beta=r\,d\theta/dm$, so $\theta(\zeta)=\int_0^m\frac{\tan\beta}{r}dm$ (trapezoidal rule). $\bar\beta_h$ is
chosen so that hub and shroud wrap are equal, i.e. zero rake at the trailing edge.

**Thickness** (S p. 25): linear from $t_{B1}$ to $t_B$ over the first 10 %, then constant. The **values** $0.02r_2$ and $0.04r_2$ are
assumptions without a source (**F5**).

**Surface.** Pressure and suction points sit half a thickness either side of the camber surface along
$\mathbf n=\mathbf S\times\mathbf B/|\mathbf S\times\mathbf B|$, with $\mathbf S$ along the camber line and $\mathbf B$ along the straight hub-to-shroud line (A sec. 7.5; S 4.47-4.49, p. 46).

**Consequence of ruled blades (F9).** Section 3 assumes $\beta$ linear in $r$ at the leading edge. A straight-line blade through the hub and shroud curves does not
have that angle at mid span. Its area-mean incidence is $-2.3^\circ$, not the $0^\circ$ asked for.

**JetCat.** $\bar\beta_h=-19.9^\circ$, wrap $-89.3^\circ$.

---

## 10. Throat and choking

**Purpose.** Check that the blade passage can pass the design flow.

**Throat width.** The minimum distance between adjacent blades on each span section (CR p. 355; A sec. 7.6, p. 147; the same definition in
Osborne et al. 1974, Fig 18, p. 46).

**Throat area.** Strips between neighbouring sections. For throat ends $P_k,Q_k$ and $P_{k+1},Q_{k+1}$ the vector area of the quadrilateral is
$\tfrac12(Q_{k+1}-P_k)\times(P_{k+1}-Q_k)$. Only its component along the local passage direction carries flow.

**Critical area, derivation.** Relative frame, isentropic from the inlet total state.
Rothalpy with zero prewhirl: $c_pT+\tfrac12W^2-\tfrac12u^2=c_pT_{01}$. Mass flux $G=\rho W$ with $\rho=\rho_{01}(T/T_{01})^{1/(\gamma-1)}$. Differentiate at fixed $u$, using $c_pdT=-W\,dW$:

$$\frac{dG}{dW}=0\ \Rightarrow\ \rho-\frac{\rho W^2}{(\gamma-1)c_pT}=0\ \Rightarrow\ W^2=(\gamma-1)c_pT=a^2 .$$

The flux is largest at relative Mach 1. Insert $W^2=(\gamma-1)c_pT^*$ into the energy equation:

$$T^*=\frac{2}{\gamma+1}\left(T_{01}+\frac{u^2}{2c_p}\right)\ \text{(CR 11.31)},\quad \rho^*=\rho_{01}\left(\frac{T^*}{T_{01}}\right)^{1/(\gamma-1)}\ \text{(CR 11.32)},\quad A^*=\frac{\dot m}{\rho^*a^*}$$

$$\text{margin}=\frac{A_{th}\,\rho^*a^*}{\dot m}-1=\frac{A_{th}}{A^*}-1$$

$u$ is taken at the throat's rms radius (CR p. 357).

**Contraction and choking loss** (A 5-31, 5-32, p. 83), with $x=A_1\sin\beta_1/A_{th}$:

$$C_r=\min\left(\sqrt x,\ 1-(x-1)^2\right),\qquad \text{choking loss starts when } C_rA_{th}/A^*<1.1 .$$

**Assumptions.** One stream tube, isentropic to the throat, no throat boundary layer (CR p. 357: usually small near choke).

**If violated.** Losses and boundary layers reduce the capacity further. A positive geometric margin is necessary, not sufficient.

**JetCat.** $r_{rms}=32.24$ mm, $u=270.1$ m/s, $T^*=269.41$ K, $\rho^*=0.98049$ kg/m³, $a^*=329.09$ m/s, flux $322.67$ kg/(s m²).
$A^*=2789$ mm², $A_{th}=1852$ mm², choke flow 0.598 kg/s, margin $-33.6\,\%$. $x=1.445$, $C_r=0.802$, $C_rA_{th}/A^*=0.532$.

---

## 11. From impeller tip to diffuser

**Purpose.** The impeller tip area is net of blade metal. The diffuser starts on the full annulus $A=2\pi r_2b_2$.

Handing over $(\rho_2,C_{m2})$ unchanged gives $Q=\rho_2C_{m2}A/\dot m\neq1$. In the code $Q=\lambda\times\dfrac{2\pi r_2}{2\pi r_2-Zt_B/\cos\beta_2}=1.0898\times1.1483=1.2514$.

**Conditions.** Mass; angular momentum (no torque outside the wheel, so $C_\theta$ is unchanged at $r_2$); $T_0$ constant; and one more:

*(a) Mixed out* (after Johnston & Dean 1966, eq 24 to 26, p. 54-55; they treat incompressible flow, the compressible form below is this project's extension). Meridional momentum on the full area with $p_2$ acting on the wake:
$p_2A+\dot mC_{m2}=p_mA+\dot mC_{m}$. With $p_m=\dot mRT_m/(AC_m)$ and $T_m=T_\theta-C_m^2/2c_p$, $T_\theta=T_{02}-C_{\theta2}^2/2c_p$:

$$\left(1-\frac{R}{2c_p}\right)C_m^2-\left(\frac{p_2A}{\dot m}+C_{m2}\right)C_m+RT_\theta=0$$

The smaller root is the subsonic state. Low-Mach limit: $\Delta p_0=\tfrac12\rho(C_{m2}-C_m)^2$.

*(b) $p_0$ held* (A sec. 9.4, p. 177): $C_m$ from continuity at constant $p_{02}$.

**Status.** Sprint 1 uses (a), and it stays the default. A's impeller *analysis* charges a distortion loss (5-36) and a wake mixing loss (5-39), p. 84, to the impeller. Whether $\eta_I$ contains them is **not stated**: p. 114 says only that it "has been correlated". Method (a) may count a loss twice (**F8**); there is no proof either way.
*Corrected: an earlier version said that p. 114 ties $\eta_I$ to that analysis. It does so for $\lambda$, the parasitic work and the leakage only.*

**JetCat.** (a): $C_m=159.96$ m/s, $\Delta p_0=0.92\,\%$ of $p_{02}$, $M=0.946$. (b): $\Delta p_0=0$.

---

## 12. Vaneless diffuser

**Purpose.** March the flow from $r_2$ to $r_5=1.8r_2$ with wall friction.

From continuity, radial and tangential momentum with wall shear $\tau_w=C_f\rho C^2/2$ and constant $T_0$ (Stanitz 1952; S sec. 6.1, p. 77-82), with $R_D=r/r_2$, $B_D=b/b_2$, $\alpha$ from meridional:

$$\frac1{M^2}\frac{dM^2}{dR_D}=-\frac{2\left(1+\frac{\gamma-1}2M^2\right)}{M^2-\sec^2\alpha}\left[(\gamma M^2-\tan^2\alpha)F-\frac1{B_D}\frac{dB_D}{dR_D}-\frac{\sec^2\alpha}{R_D}\right]\ \text{(S 6.25, p. 81)}$$

$$\frac1{\tan\alpha}\frac{d\tan\alpha}{dR_D}=\frac{\sec^2\alpha}{M^2-\sec^2\alpha}\left[\left(1+(\gamma-1)M^2\right)F-\frac1{B_D}\frac{dB_D}{dR_D}-\frac{M^2}{R_D}\right]\ \text{(S 6.29, p. 81)}$$

$$F=\frac{C_f\sec\alpha}{B_D\sin\alpha_C}\frac{r_2}{b_2},\qquad C_f=k\left(\frac{1.8\times10^5}{Re}\right)^{0.2},\quad Re=\frac{\rho Cb}{\mu}\ \text{(S 6.34, 6.35, p. 82-83)}$$

Static pressure follows algebraically from continuity (S 6.31, p. 82). The derivation from the four conservation laws is in S p. 78-81 and Appendix E.

**Check without friction.** Set $F=0$ and $b$ constant. Then $rC_\theta$ is constant, the free vortex.

**Assumptions.** Axisymmetric, one-dimensional, steady. $k=0.010$ is chosen inside the range 0.0056 to 0.025 that S p. 86 reports from Japikse (1996). At the design Reynolds number it gives $C_f=0.0095$; Johnston & Dean (p. 59) recommend 0.005 to 0.01.

**Low-Mach check.** Johnston & Dean's incompressible equations (13), (14), p. 52, are the limit of this march for $M\to0$. The code reaches it: loss coefficient 0.31067 at $M=0.05$ against 0.31076.

**If violated.** The equation is singular where $M\cos\alpha=1$, the choking of the annulus. The code stops and flags the design.

**JetCat.** $C_p=0.531$, $M_5=0.407$, $\alpha_5=62.8^\circ$, $p_{05}=410.5$ kPa. The largest single uncertainty in the stage efficiency is the friction: over
Johnston & Dean's range it moves by +2.8 to -0.3 points, over the wider range quoted from Japikse by +2.5 to -7.1 (mode 3, [07](07_Optimization_Readiness.md)).

---

## 13. Stage results

$$PR=\frac{p_{05}}{p_{01}},\qquad \eta_p=\frac{\ln PR}{\frac{\gamma}{\gamma-1}\ln\tau},\qquad \eta_s=\frac{PR^{(\gamma-1)/\gamma}-1}{\tau-1}$$

Both efficiencies are total-to-total, because $T_{05}=T_{02}$. The exit velocity is not counted as lost.

**JetCat.** $PR=4.340$ (target 3.6, not enforced in mode 1), $\eta_p=0.8338$, $\eta_s=0.7972$; size-corrected target $\eta_p=0.8225$.

---

## 14. Mode 3: speed and radius from the pressure ratio

$PR_{target}$ and the stage target efficiency give $\tau=PR^{(\gamma-1)/(\gamma\eta_p)}$, then $U_2=\sqrt{c_pT_{01}(\tau-1)/I(\phi)}$, then
$r_2=\sqrt{\dot m/(\pi\rho_{01}\phi U_2)}$ and $N$. A scan over $\phi$ picks the best target efficiency that respects the limits. The analysed stage delivers a slightly different PR, so $N$ is then adjusted at
fixed $r_2$ until $|PR/PR_{target}-1|<10^{-4}$. JetCat duty with $r_2\le63.5$ mm: $N=73\,496$ rpm, inlet flow angle $-54.14^\circ$, $\eta_p=0.8437$, margin $-23.1\,\%$.

## 15. Vaned diffuser, bend and deswirl vanes

These run with `diffuserType='vaned'`. The equations are listed in [02](02_Equation_Traceability.md) and were checked against the printed pages by number and form. They were **not** re-derived independently in this audit, and
neither baseline case uses them.
