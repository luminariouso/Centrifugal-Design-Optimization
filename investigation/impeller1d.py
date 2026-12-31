"""Sprint 2A investigation: incidence, throat and passage relations for a generated impeller.

READ ONLY. The designs come from dumpDesigns.m. Nothing here is used by the MATLAB package and no constant is fitted.
Written from the sources, not translated from the MATLAB functions, except where a comment says so.

ANGLES     from the meridional direction, radians, negative against rotation (as in the package). Aungier measures from the
           tangent: his sin(beta) is cos(beta) here.
INCIDENCE  i = beta_blade - alpha'_flow, Schiff (2013) eq (2.20), p. 15. Positive: blade less tangential than the flow.
SOURCES    A  Aungier (2000), ASME Press, page images  CR Casey & Robinson (2021), Cambridge
           K  Kovar et al. (2021), Energies 14, 8545   G  Galvas (1973), NASA TN D-7487
[P] published relation, [A] assumption of this project, [D] derivation of this project.
"""
import json
import math
import numpy as np
from scipy import integrate, optimize

DEG = math.pi/180


def load(*files):
    d = {}
    for f in files:
        d.update(json.load(open(f)))
    return d


class Impeller:
    """One generated impeller with its duty. arr() turns the JSON lists into arrays."""

    def __init__(self, d):
        self.d, D, G = d, d['duty'], d['gas']
        self.g, self.cp, self.R = G['gamma'], G['cp'], G['R']
        self.k = self.g/(self.g - 1)
        self.m, self.N, self.r2, self.T01, self.P01 = D['m_dot'], D['N'], D['r2'], D['T01'], D['P01']
        self.om = 2*math.pi*self.N/60
        self.U2 = self.om*self.r2
        i, s = d['inlet'], d['inlet']['state']
        self.rh, self.rs, self.rm = i['r1h'], i['r1s'], i['r1m']
        self.rrms = math.sqrt((self.rh**2 + self.rs**2)/2)
        self.Cm1, self.Cu1, self.T1, self.rho1 = s['Cm1'], s['Cu1'], s['T1'], s['rho1']
        self.b1h, self.b1s = i['beta1h'], i['beta1s']
        self.a1 = math.sqrt(self.g*self.R*self.T1)
        self.p1 = self.rho1*self.R*self.T1
        self.Z = int(round(d['outer']['ZI_round']))
        g = d['geom']
        self.zeta = np.ravel(g['zeta'])
        self.XH, self.XS = np.array(g['camber3D_hub']), np.array(g['camber3D_shr'])
        self.tH, self.tS = np.ravel(g['thick_hub']), np.ravel(g['thick_shr'])
        # derivative along zeta: central inside, three-point one-sided at the ends (second order)
        self.dH = np.gradient(self.XH, self.zeta, axis=0, edge_order=2)
        self.dS = np.gradient(self.XS, self.zeta, axis=0, edge_order=2)
        self.Irot = self.cp*self.T01 - self.om*self.rm*self.Cu1

    # ---------------------------------------------------------------- the generated camber surface
    def span(self, r):
        return (r - self.rh)/(self.rs - self.rh)

    def surface(self, f, j=None):
        """Point and derivative of X(f, zeta) = (1-f) X_h + f X_s, the ruled blade; Schiff p. 28."""
        f = np.asarray(f, float)[..., None]
        if j is None:                                                       # the whole line, (nf, nz, 3) for an array f
            f = f[..., None]
            return (1 - f)*self.XH + f*self.XS, (1 - f)*self.dH + f*self.dS
        return (1 - f)*self.XH[j] + f*self.XS[j], (1 - f)*self.dH[j] + f*self.dS[j]

    @staticmethod
    def angle(X, dX):
        """Tangential over meridional component of the camber tangent, as an angle from meridional."""
        r = np.hypot(X[..., 0], X[..., 1])
        dr = (X[..., 0]*dX[..., 0] + X[..., 1]*dX[..., 1])/r
        dt = (X[..., 0]*dX[..., 1] - X[..., 1]*dX[..., 0])/r
        return np.arctan(dt/np.hypot(dr, dX[..., 2])), r

    def beta_le(self, r):
        X, dX = self.surface(self.span(r), 0)
        return self.angle(X, dX)[0]

    def beta_req(self, r):
        """Linear in radius, Schiff (3.54), p. 31: what the inlet is sized with."""
        return self.b1h + self.span(r)*(self.b1s - self.b1h)

    # ---------------------------------------------------------------- flow at the leading edge
    def flow(self, r, Cm=None):
        Cm = self.Cm1 if Cm is None else Cm
        w = self.om*np.asarray(r) - self.Cu1
        W = np.hypot(Cm, w)
        return dict(alpha=-np.arctan(w/Cm), W=W, M=W/self.a1, U=self.om*np.asarray(r))

    def upstream(self):
        """[D] The state just AHEAD of the leading edge. The package sizes the inlet on the annulus less blade metal, Schiff
        (3.56) to (3.58), p. 31-33, so its Cm1 is the velocity between the leading edges. Ahead of them the whole annulus is
        open: same flow, stagnation state and swirl, uniform Cm. Returns a copy of this impeller with that inlet state."""
        import copy
        A = math.pi*(self.rs**2 - self.rh**2)
        rho = lambda c: self.P01/(self.R*self.T01)*(1 - (c*c + self.Cu1**2)/(2*self.cp*self.T01))**(1/(self.g - 1))
        q = copy.copy(self)
        q.Cm1 = optimize.brentq(lambda c: rho(c)*c*A - self.m, 1, self.Cm1)
        q.rho1, q.T1 = rho(q.Cm1), self.T01 - (q.Cm1**2 + self.Cu1**2)/(2*self.cp)
        q.a1, q.p1 = math.sqrt(self.g*self.R*q.T1), rho(q.Cm1)*self.R*q.T1
        return q

    # ---------------------------------------------------------------- incidence losses, J/kg
    def aungier(self, r, beta, Cm=None, metal=False):
        """[P] 0.4 (W1 - Cm1/cos beta)^2, K (14), section 3.1.1; A (5-27), p. 82 as a pressure coefficient 0.8 [...]^2, times W^2/2.
        metal=True adds the second term of A (5-27), [Z t/(2 pi r cos beta)]^2 W^2/2, which K leaves out."""
        F = self.flow(r, Cm)
        Cm = self.Cm1 if Cm is None else Cm
        h = 0.4*(F['W'] - Cm/np.cos(beta))**2
        if metal:
            t = self.tH[0] + self.span(r)*(self.tS[0] - self.tH[0])
            h = h + (self.Z*t/(2*math.pi*r*np.cos(beta)))**2*F['W']**2/2
        return h

    def optimum(self, r, beta, metal='normal'):
        """[P] flow angle ahead of the blade that needs no turning at the leading edge: tan a_opt = tan(beta)/(1-B), incompressible.
        'tangential'  B = Z t_u/(2 pi r), t_u = t/cos(beta): G (B40) to (B42), p. 46, rearranged; t_u carries the index u, tangential
        'normal'      B = Z t/(2 pi r):   K (12), section 3.1.1, which prints t without saying in which direction it is measured
        'none'        B = 0: for velocities that already contain the metal, as in the package"""
        t = self.tH[0] + self.span(r)*(self.tS[0] - self.tH[0])
        B = self.Z*t/(2*math.pi*r)
        if metal == 'tangential':
            B = B/np.cos(beta)
        elif metal == 'none':
            B = 0*B
        return np.arctan(np.tan(beta)/(1 - B))

    def stanitz(self, r, beta, metal='normal'):
        """[P] (W1 sin|a_opt - a_flow|)^2/2, K (10) to (12), section 3.1.1; G (B40) to (B44), p. 46-47, after Stanitz, NACA TN 2986."""
        F = self.flow(r)
        return 0.5*(F['W']*np.sin(self.optimum(r, beta, metal) - F['alpha']))**2

    def conrad(self, r, beta, sigma=0.6, metal='normal'):
        """[P] sigma times the Stanitz loss, sigma 0.5 to 0.7, 0.6 common: K (13), section 3.1.1."""
        return sigma*self.stanitz(r, beta, metal)

    @staticmethod
    def weigh(h, m, s):
        """[P] hub, mean, shroud weighted 1:10:1. K (17), section 3.1.1; A p. 82."""
        return (h + 10*m + s)/12

    def aungier_total(self, mean='rms', law='generated', **kw):
        rm = {'rms': self.rrms, 'area': self.rm}[mean]
        b = {'generated': self.beta_le, 'requested': self.beta_req}[law]
        v = [float(self.aungier(r, b(r), **kw)) for r in (self.rh, rm, self.rs)]
        return self.weigh(*v), v

    def massAverage(self, fun, n=400, lo=None, hi=None):
        """[D] mean over the leading edge with the annulus area as weight: uniform Cm1 and rho1 make this the mass average."""
        lo, hi = lo or self.rh, hi or self.rs
        x, w = np.polynomial.legendre.leggauss(n)
        r = .5*(hi - lo)*x + .5*(hi + lo)
        return float(np.sum(w*r*fun(r))/np.sum(w*r))

    # ---------------------------------------------------------------- normal shock, perfect gas
    def shock(self, M):
        """[P] normal shock relations, CR section 6.3.1, p. 199-201; A p. 82 imposes them at hub, mean and shroud.
        Returns M2, p02/p01, entropy step/R, W2/W1. M <= 1: no shock."""
        g, M = self.g, np.asarray(M, float)
        M_ = np.maximum(M, 1.0)
        rho = (g + 1)*M_**2/((g - 1)*M_**2 + 2)
        p = 1 + 2*g/(g + 1)*(M_**2 - 1)
        pt = rho**(g/(g - 1))*p**(-1/(g - 1))
        M2 = np.sqrt((1 + (g - 1)/2*M_**2)/(g*M_**2 - (g - 1)/2))
        return np.where(M > 1, M2, M), pt, -np.log(pt), 1/rho

    # ---------------------------------------------------------------- one-dimensional relative flow
    def sonic(self, r):
        """Critical density and speed in the relative frame at blade speed om r, isentropic from the inlet; CR (11.31), (11.32), p. 356."""
        T = (self.Irot + 0.5*(self.om*r)**2)/(self.cp*(self.g + 1)/2)
        rho0 = self.P01/(self.R*self.T01)
        return rho0*(T/self.T01)**(1/(self.g - 1)), np.sqrt((self.g - 1)*self.cp*T)

    def mach_from_area(self, A, r, p0loss=1.0, branch='sub'):
        """Relative Mach number for the duty flow through area A at radius r. NaN: no solution, the area is too small."""
        rs, as_ = self.sonic(r)
        q = self.m/(A*rs*as_*p0loss)
        if q > 1:
            return float('nan'), q
        g = self.g
        F = lambda M: M*((2 + (g - 1)*M*M)/(g + 1))**(-(g + 1)/(2*(g - 1))) - q
        return (optimize.brentq(F, 1e-6, 1) if branch == 'sub' else optimize.brentq(F, 1, 6)), q


# =================================================================== throat, independent of impellerThroat.m
class Throat:
    """[D] The throat of the generated blade, written from the definitions and not translated: smallest spacing of adjacent
    blades, CR p. 355-356. Surfaces are the camber surface +- t/2 along its normal (A section 7.5); the distance is minimised on
    splines instead of polylines. The leading-edge area is integrated by Gauss points instead of strips."""

    def __init__(self, p, zmax=0.6):
        from scipy.interpolate import CubicSpline
        self.p, th = p, p.d['throat']
        nl = int(th['Nlayers']); F = np.linspace(0, 1, nl); B = p.XS - p.XH; B = B/np.linalg.norm(B, axis=1)[:, None]
        dz = 2*math.pi/p.Z; Rz = np.array([[math.cos(dz), -math.sin(dz), 0], [math.sin(dz), math.cos(dz), 0], [0, 0, 1]])
        z = p.zeta; P, Q, e, w = [], [], [], []; self.F, self.contact, self.flank = F, [], []
        for f in F:
            X = (1 - f)*p.XH + f*p.XS; S = np.gradient(X, z, axis=0, edge_order=2)
            T = np.cross(S, B); T = T/np.linalg.norm(T, axis=1)[:, None]; t = ((1 - f)*p.tH + f*p.tS)[:, None]
            a, b, tan = CubicSpline(z, X + t/2*T), CubicSpline(z, X - t/2*T), CubicSpline(z, S)
            le = lambda u: (1 - u)*a(0.) + u*b(0.)                                     # the blunt leading edge
            best = None; u = np.linspace(0, zmax, 241); v = np.linspace(0, 1, 41)
            curves = {'a': (a, zmax, u), 'b': (b, zmax, u), 'le': (le, 1.0, v)}
            for i, (c0, m0, g0) in curves.items():
                for j, (c1, m1, g1) in curves.items():
                    A0 = np.array([c0(x) for x in g0]); A1 = np.array([c1(x) for x in g1])@Rz.T
                    D = np.linalg.norm(A0[:, None] - A1[None], axis=2); k = np.unravel_index(D.argmin(), D.shape)
                    r = optimize.minimize(lambda q: float(np.sum((c0(q[0]) - Rz@c1(q[1]))**2)), [g0[k[0]], g1[k[1]]], bounds=[(0, m0), (0, m1)], method='L-BFGS-B', options=dict(ftol=1e-18, gtol=1e-14))
                    q = r.x if r.fun <= D[k]**2 else np.array([g0[k[0]], g1[k[1]]]); d = math.sqrt(float(np.sum((c0(q[0]) - Rz@c1(q[1]))**2)))
                    if best is None or d < best[0] - 1e-12:
                        best = (d, c0(q[0]), Rz@c1(q[1]), 0. if i == 'le' else q[0], 0. if j == 'le' else q[1], i, j)
            t0, t1 = tan(best[3]), Rz@tan(best[4]); n = t0/np.linalg.norm(t0) + t1/np.linalg.norm(t1)
            self.contact.append(((best[5], best[3]), (best[6], best[4]))); self.flank.append(dict(a=a, b=b, mean=tan))
            w.append(best[0]); P.append(best[1]); Q.append(best[2]); e.append(n/np.linalg.norm(n))
        P, Q, e = map(np.array, (P, Q, e)); self.width = np.array(w)
        V = 0.5*np.cross(Q[1:] - P[:-1], P[1:] - Q[:-1]); m = e[1:] + e[:-1]; m = m/np.linalg.norm(m, axis=1)[:, None]
        strip = np.abs(np.sum(V*m, axis=1)); C = 0.25*(P[1:] + Q[1:] + P[:-1] + Q[:-1])
        self.A = p.Z*strip.sum(); self.r = math.sqrt(np.sum(strip*(C[:, 0]**2 + C[:, 1]**2))/strip.sum())
        self.rs, self.as_ = map(float, p.sonic(self.r)); self.Astar = p.m/(self.rs*self.as_)

    def throatAngle(self, f, surface='suction'):
        """[P] A (4-13), p. 58: beta_th is the angle of the blade SUCTION SURFACE at the throat; A95 (8), p. 361 says the same.
        The throat line runs from the leading edge of one blade to the suction side of the next, so the suction side is the
        contact point further down the blade. 'camber': the mean surface at the same place, my reading until 31 December 2026.
        Angle of the surface line at constant span fraction, from meridional; linear between the layers."""
        out = []
        for c, g in zip(self.contact, self.flank):
            k, u = max(c, key=lambda q: q[1])
            if u == 0:                                                       # both ends on a leading edge: no surface downstream of it
                raise ValueError('throat between two leading edges')
            d = g['mean'](u) if surface == 'camber' else g[k](u, 1); X = g[k](u)
            out.append(float(Impeller.angle(X, d)[0]))
        return float(np.interp(f, self.F, out))

    def edgeArea(self, law='generated', metal=True):
        """[P] CR (11.29), p. 355: the leading-edge area normal to the blade, 2 pi r cos(beta) - Z t over the span. A writes it A1 sin(beta1)."""
        p = self.p; x, w = np.polynomial.legendre.leggauss(60); r = 0.5*(p.rs - p.rh)*x + 0.5*(p.rs + p.rh); f = p.span(r)
        b = np.array([float(p.beta_le(q)) for q in r]) if law == 'generated' else p.beta_req(r)
        t = p.tH[0] + f*(p.tS[0] - p.tH[0])
        return float(0.5*(p.rs - p.rh)*np.sum(w*np.maximum(2*math.pi*r*np.cos(b) - (p.Z*t if metal else 0), 0)))

    def capacity(self, area='generated'):
        """Capacity over need and the throat velocity for one area definition.
        'geometric' A_th                     CR (11.30) to (11.34), no blockage
        'sizing'    Cr A_th, A (5-31), (1995b) eq (20): leading-edge area with the requested, linear blade angle
        'generated' the same with the angle of the generated surface
        'open'      the same without subtracting blade metal from A1: a sensitivity case
        Wth: subsonic root of mass and rothalpy at the mass-averaged throat radius, A p. 82. NaN: the area chokes."""
        p = self.p
        x = float('nan') if area == 'geometric' else self.edgeArea('sizing' if area == 'sizing' else 'generated', area != 'open')/self.A
        Cr = 1.0 if area == 'geometric' else max(min(math.sqrt(x), 1 - (x - 1)**2), 0)
        q = self.Astar/(Cr*self.A); W = float('nan')
        if q < 1:
            u = p.om*self.r; T = lambda W: (p.Irot + 0.5*u*u - 0.5*W*W)/p.cp
            W = optimize.brentq(lambda W: p.P01/(p.R*p.T01)*(T(W)/p.T01)**(1/(p.g - 1))*W*Cr*self.A/p.m - 1, 1e-3*self.as_, self.as_)
        return dict(x=x, Cr=Cr, ratio=1/q, Wth=W, a_star=self.as_, stall=float(p.flow(p.rs)['W'])/W)


# =================================================================== passage sections along the blade
class Passage:
    """[D] Sections at constant zeta: the straight blade line from hub to shroud, swept around the axis.
    Flow follows the camber surface; meridional velocity uniform over each section (assumption kept from the package).
    dA = 2 pi r dn - Z t dn/cos(beta), dn: line element normal to the local meridional direction."""

    def __init__(self, p, nf=81):
        self.p, self.f = p, np.linspace(0, 1, nf)
        X, dX = p.surface(self.f)                                           # (nf, nz, 3)
        self.beta, self.r = p.angle(X, dX)
        self.z = X[..., 2]
        dr = (X[..., 0]*dX[..., 0] + X[..., 1]*dX[..., 1])/self.r
        s = np.hypot(dr, dX[..., 2])
        self.er, self.ez = dr/s, dX[..., 2]/s                               # local meridional direction
        self.dmdz = s                                                       # dm/dzeta
        rf = np.gradient(self.r, self.f, axis=0, edge_order=2)
        zf = np.gradient(self.z, self.f, axis=0, edge_order=2)
        self.dn = np.abs(rf*self.ez - zf*self.er)                           # dn/df
        self.t = (1 - self.f[:, None])*p.tH[None, :] + self.f[:, None]*p.tS[None, :]
        self.m = np.concatenate([np.zeros((nf, 1)), np.cumsum(0.5*(s[:, 1:] + s[:, :-1])*np.diff(p.zeta), axis=1)], axis=1)

    def int(self, y):
        return np.trapezoid(y, self.f, axis=0)

    def areas(self):
        """Annulus, annulus less metal, and area normal to the relative flow, for every zeta [m^2]."""
        p, w = self.p, 2*math.pi*self.r*self.dn
        metal = p.Z*self.t*self.dn
        return self.int(w), self.int(w - metal/np.cos(self.beta)), self.int(w*np.cos(self.beta) - metal)

    def flux(self, j, Cm):
        """Mass flow at section j for a uniform Cm, isentropic, flow along the blade."""
        p, b, r = self.p, self.beta[:, j], self.r[:, j]
        T = (p.Irot + 0.5*(p.om*r)**2 - 0.5*(Cm/np.cos(b))**2)/p.cp
        rho = p.P01/(p.R*p.T01)*np.maximum(T/p.T01, 0)**(1/(p.g - 1))
        return np.trapezoid(rho*Cm*(2*math.pi*r - p.Z*self.t[:, j]/np.cos(b))*self.dn[:, j], self.f)

    def capacity(self):
        """Largest mass flow of each section and the Cm at which it occurs."""
        out = np.zeros((len(self.p.zeta), 2))
        for j in range(len(self.p.zeta)):
            s = optimize.minimize_scalar(lambda c: -self.flux(j, c), bounds=(1, 600), method='bounded', options=dict(xatol=1e-6))
            out[j] = -s.fun, s.x
        return out

    def solve(self, m, cap=None):
        """Subsonic-branch solution for mass flow m: relative velocity, Mach number and swirl; NaN where the section chokes."""
        p, cap = self.p, self.capacity() if cap is None else cap
        W = np.full(self.r.shape, np.nan)
        for j in range(W.shape[1]):
            if m < cap[j, 0]:
                c = optimize.brentq(lambda c: self.flux(j, c) - m, 1e-3, cap[j, 1])
                W[:, j] = c/np.cos(self.beta[:, j])
        T = (p.Irot + 0.5*(p.om*self.r)**2 - 0.5*W**2)/p.cp
        rCu = self.r*(p.om*self.r + W*np.sin(self.beta))
        # [P] irrotational blade-to-blade velocity difference: (Ws - Wp) dL = (2 pi/Z) d(r Cu), A (4-42), p. 67, in local form
        dW = 2*math.pi/p.Z*np.cos(self.beta)*np.gradient(rCu, p.zeta, axis=1, edge_order=2)/self.dmdz
        a = np.sqrt(p.g*p.R*T)
        return dict(W=W, M=W/a, rCu=rCu, dW=dW, T=T, a=a)


# =================================================================== explicit impeller losses, one consistent published set
def viscosity(T):
    """Sutherland, the constants of the package (vanelessDiffuser.m)."""
    return 1.716e-5*((273.15 + 110.4)/(T + 110.4))*(T/273.15)**1.5


def skinFriction(Re, ed):
    """[P] A (5-1) to (5-6), p. 74-75: pipe friction, laminar, smooth, rough and the two transitions. ed: peak-to-valley roughness over d."""
    lam = 16/Re
    if Re <= 2000:
        return lam
    x = optimize.brentq(lambda x: x + 2*math.log10(2.51*x/Re), 1, 60); cf = 1/x**2/4                              # (5-2)
    Ree = (Re - 2000)*ed                                                                                         # (5-4)
    if Ree >= 60:
        cf = cf + (1/(2*math.log10(ed/3.71))**2/4 - cf)*(1 - 60/Ree)                                             # (5-3), (5-5)
    return cf if Re >= 4000 else lam + (cf - lam)*(Re/2000 - 1)                                                  # (5-6)


def lossBudget(p, incidence='aungier2000', ahead=False, area='generated', mixing='aungier2000', gapLength='meridional', fcState='ideal', wall='rough'):
    """[P] Aungier (2000) section 5.3, p. 79-85, evaluated on the velocity triangles of a FINISHED design. Not a performance
    prediction: tip state, blockage and flow are those of the design, nothing is iterated. The choking loss (5-32) is left out
    of the total and returned apart: it grows with the seventh power and has no meaning once the throat chokes.
    ahead=False (A's definition, docs/15 section 2): velocities between the leading edges, as the package sizes the inlet.
    ahead=True: velocities ahead of the leading edge, upstream(); a sensitivity case.
    area: throat area used for Wth and the choking argument, 'geometric', 'sizing' or 'generated' (class Throat).
    mixing: 'aungier2000' (5-37) to (5-39), meridional component only; 'aungier1995' eq (26), whole relative velocity.
    Coefficients refer to p01' - p1 at the inlet mean radius. Every equation was read on the page image on 31 December 2026 (docs/19).
    gapLength: 'meridional' L in (4-18) and (4-19), as printed there and in A95 (40), (41); 'camber' L_B, my error until that day.
    wall: 'rough' (5-1) to (5-6) with e = pi Ra, his sine wave (5-8) written for the arithmetic mean roughness Ra [D]; 'smooth' as before.
    fcState: discharge state in (5-25). 'ideal' keeps the entropy rise exactly, as p. 30 and p. 80 require [D]; 'actual' is the symbol
    as printed, which carries no index id [P]. Different by second order in the loss.
    Returns coefficients and, for each, ds/R of the sum split in proportion.
    CHOKED DESIGNS (choked=True, no subsonic throat velocity exists): Wth and W1sWth are NaN. Friction (5-33) and entrance
    diffusion (5-28) still need a number; they get the sonic velocity a*. Such a budget is a DIAGNOSTIC, not a loss of an
    operating point, and does not belong in a comparison. W1sAstar = W1s/a* is reported apart: it is not the stall ratio (5-29)."""
    d, o, th, c = p.d, p.d['outer'], p.d['throat'], p.d['coeff']
    if '_throat' not in p.__dict__:
        p._throat = Throat(p)
    T = p._throat.capacity(area)                                            # W1s and W1 below follow the chosen inlet state
    p = p.upstream() if ahead else p
    W1, W2, Cm2, lam, Z = float(p.flow(p.rm)['W']), o['W2'], o['Cm2'], o['lambda'], p.Z
    IB, LB = c['I_B'], o['LB']
    b2, b1 = d['geom']['b2geo'], p.rs - p.rh
    w = {}
    st = (p.rh, p.rm, p.rs)
    Mach = [float(p.flow(r)['M']) for r in st]
    def shockCoef(M):                                                       # total pressure loss over p01' - p1
        q = (1 + (p.g - 1)/2*M*M)**p.k
        return (1 - float(p.shock(np.array(M))[1]))*q/(q - 1)
    w['normal shock'] = p.weigh(*[shockCoef(M) for M in Mach])
    bl = [float(p.beta_le(r)) for r in st]
    if incidence == 'aungier2000':
        f = [float(p.aungier(r, b, metal=True)/(p.flow(r)['W']**2/2)) for r, b in zip(st, bl)]
    elif incidence == 'kovar14':
        f = [float(p.aungier(r, b)/(p.flow(r)['W']**2/2)) for r, b in zip(st, bl)]
    elif incidence == 'stanitz':
        f = [float(p.stanitz(p.rrms, float(p.beta_le(p.rrms)), 'tangential' if ahead else 'none')/(p.flow(p.rrms)['W']**2/2))]*3
    w['incidence'] = p.weigh(*f)
    Wth = T['Wth'] if T['Wth'] == T['Wth'] else T['a_star']                  # choked: sonic
    w['entrance diffusion'] = max(0.8*(1 - Wth/W1)**2 - w['incidence'], 0)  # (5-28)
    W1s = float(p.flow(p.rs)['W'])
    if W1s/Wth >= 1.75:                                                     # (5-29): stalled, lower bound (5-30)
        w['entrance diffusion'] = max(w['entrance diffusion'], ((W1s - 1.75*Wth)/W1)**2 - w['incidence'])
    # friction (5-33) with the pipe correlation
    h = b1; o_ = th['A_th']/Z/h; dth = 4*th['A_th']/Z/(2*(o_ + h))
    w2 = 2*math.pi*p.r2*math.cos(o['beta2'])/Z - d['geom']['tB2']; dt = 2*w2*b2/(w2 + b2)
    dH = 0.5*(dth + dt); Wb = math.sqrt(max(W1**2, Wth**2)/2 + W2**2/2)   # (5-33); squares as printed in Aungier (1995b) eq (22)
    Tm = 0.5*(p.T1 + o['T2']); rho = 0.5*(p.rho1 + o['rho2']); Re = rho*Wb*dH/viscosity(Tm)
    ed = math.pi*d['duty']['Ra']/dH if wall == 'rough' else 0.; cf = skinFriction(Re, ed)
    w['skin friction'] = 4*cf*(Wb/W1)**2*LB/dH
    dW = 2*math.pi*2*p.r2*p.U2*IB/(Z*LB)                                     # (4-42), p. 67
    w['blade loading'] = (dW/W1)**2/24                                      # (5-34)
    q = Passage(p); jm = int(np.argmin(abs(q.f - float(p.span(p.rm)))))
    L = q.m[jm, -1]; kap = (math.pi/2)/L                                    # axial to radial over the mean meridional length
    w['hub to shroud'] = (kap*(b1 + b2)/2*(W1 + W2)/2/W1)**2/6               # (5-35)
    w['distortion'] = ((lam - 1)*Cm2/W1)**2                                 # (5-36)
    Wmax = (W1 + W2 + dW)/2; Deq = Wmax/W2                                  # (4-41), p. 66
    Wsep = W2 if Deq <= 2 else W2*Deq/2; Wu2 = p.U2 - o['Cu2']
    mix = Cm2*o['A2']/(2*math.pi*p.r2*b2)
    w['wake mixing'] = (((math.sqrt(max(Wsep**2 - Wu2**2, 0)) - mix)/W1)**2 if mixing == 'aungier2000'   # (5-37) to (5-39)
                        else ((Wsep - math.hypot(mix, Wu2))/W1)**2)         # Aungier (1995b) eq (26), p. 363
    Lg = L if gapLength == 'meridional' else LB                             # L: nomenclature p. 53
    s = d['duty']['clearance']; dp = p.m*(p.r2*o['Cu2'] - p.rm*p.Cu1)/(Z*(p.rm + p.r2)/2*(b1 + b2)/2*Lg)   # (4-18)
    Ucl = 0.816*math.sqrt(2*dp/o['rho2']); mcl = o['rho2']*Z*s*Lg*Ucl        # (4-17), (4-19)
    w['clearance'] = 2*mcl*dp/(p.m*p.rho1*W1**2)                            # (5-40)
    T01r = p.T1 + W1**2/(2*p.cp); U1, U2 = p.om*p.rm, p.U2
    a_ = math.sqrt(2*(p.g - 1)/(p.g + 1)*p.cp*(T01r + (((U1 + U2)/2)**2 - U1**2)/(2*p.cp)))
    M1 = W1/p.a1; Mcr = M1*a_/Wmax
    w['supercritical Mach'] = 0.4*((M1 - Mcr)*Wmax/W1)**2 if M1 > Mcr else 0.0   # (5-41), (5-42)
    p01r = p.p1*(T01r/p.T1)**p.k; T02r = T01r + (U2**2 - U1**2)/(2*p.cp); p02i = p01r*(T02r/T01r)**p.k
    fc = p02i/p01r                                                          # (5-25): (rho02' T02')/(rho01' T01') = p02'/p01' for a perfect gas
    # (5-24). ideal: p02' = p02id' - fc_id dp1. actual: fc = p02'/p01' itself, so p02' = p02id'/(1 + dp1/p01')
    step = lambda c: -math.log(max(1 - fc*(p01r - p.p1)*c/p02i, 1e-300)) if fcState == 'ideal' else math.log(1 + (p01r - p.p1)*c/p01r)
    tot = sum(w.values()); ds = step(tot)
    X = 11 - 10*T['ratio']; chi = 0.5*(0.05*X + X**7) if X > 0 else 0.0   # (5-32)
    return dict(w=w, ds={a: ds*b/tot for a, b in w.items()}, total=ds, choking=chi, X=X, Deq=Deq, dW=dW, cf=cf, Re=Re, dH=dH, Wmax=Wmax, Mcr=Mcr,
                IL=mcl*Ucl/(2*U2*p.m), W1sWth=float(p.flow(p.rs)['W'])/T['Wth'], W1sAstar=float(p.flow(p.rs)['W'])/T['a_star'], Wth=T['Wth'], WthUsed=Wth, fc=fc, L=L, choked=T['Wth'] != T['Wth'],
                Ree=(Re - 2000)*ed, dsChoking=step(tot + chi) - ds, mcl=mcl, dpcl=dp, W1=W1, W2=W2, Cm2=Cm2, mix=mix, Wu2=Wu2, Wsep=Wsep, LB=LB,
                T01r=T01r, T02r=T02r, p01r=p01r, p02i=p02i, state=p)
