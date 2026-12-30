"""The D-instanton puncture. Stationarity cancellation, with psi_1 from data/psi1.tsv and beta from data/beta.tsv:
    Theta_8[dpsi_0] + varpi_2(dpsi_0, psi_1) = d(flux of beta through |w| = Lambda),   Lambda -> infinity.
Also: I_8 is not a boundary term if V does not satisfy the Laplace equation.

    python checks/puncture.py [--hilw-dir DIR] [--seed N]

In units 27 omega^4 = 1 the potential near the puncture is V = z(rho^2-z^2)/18 + e v, e -> 0. At leading order the metric
g_E is flat R^7 x R^3 with radii rho and z, tau and C_2 are fixed, and Y = e^Phi, B_2 and the metric perturbation h are of
order e and linear in v. Then I_8 = -(zeta(3)/pi^4) NORM int drho dz rho^6 z^2 J, where J consists of the HILW terms with
2 #R + 2 #Pb + #G + #Gb = 4. With C_0 = -i(tau-1/Y), C_2 = i c, K = dc the two-derivative Lagrangian becomes
    -R - (dY, dtau) + (dB_2, K) - Y (K, K)/2,
and psi_1 = lambda chi, where chi solves (linearized two-derivative equations)[chi] = E_8 = dJ/dpsi (see proofs.pdf).
"""
import argparse
import random
from fractions import Fraction
from math import comb, factorial, prod

from hilw import NORM, REPO, Frame, Series, Tensor, Trace, action, background, check, one_form

HALF = Fraction(1, 2)
TEN = range(10)
WEIGHT = dict(P=0, Pb=2, G=1, Gb=1, R=2)
ORDER = dict(P=3, Pb=1, G=3, Gb=0, R=1)                            # derivatives needed; D Gb = D D Pb = 0


def plus(f, g):
    """f + e g"""
    return f+Series(g.n, {(i, j, 1): c for (i, j, _), c in g.c.items()}) if g else f


class Flat:
    """flat R^7 x R^3 at the point with radii rho, z; letters are expanded to order n"""

    def __init__(self, n, rho, z):
        self.n, self.point = n, (rho, z)
        self.rho = Series(n+6, {(0, 0, 0): rho, (1, 0, 0): Fraction(1)})
        self.z = Series(n+6, {(0, 0, 0): z, (0, 1, 0): Fraction(1)})
        self.D = Frame(Series(n+4, {(0, 0, 0): Fraction(1)}), *((r*r).cut(n+4) for r in (self.z, self.rho))).D

    def two_form(self, f):                                         # f vol(S^2)
        return Tensor(2, lambda ix: f/(self.z*self.z), odd=1)

    def three_form(self, f):                                       # d(f vol(S^2))
        g = [f.d(a)/(self.z*self.z) for a in (0, 1)]
        return Tensor(3, lambda ix: g[min(ix)]*(-1 if ix[1] < 2 else 1), odd=1)

    def symmetric(self, h00, h11, h22, h66, h01=0):
        return Tensor(2, lambda ix: {(0, 0): h00, (1, 1): h11, (2, 2): h22, (4, 4): h66}.get(ix, h01))

    def curvature(self, h):                                        # linearized R_abcd of delta + h
        H = self.D(self.D(h))
        return Tensor(4, lambda ix: (H[ix[1], ix[2], ix[0], ix[3]]+H[ix[0], ix[3], ix[1], ix[2]]
                                     - H[ix[0], ix[2], ix[1], ix[3]]-H[ix[1], ix[3], ix[0], ix[2]])*HALF)

    def div(self, t):
        D = self.D(t)
        return Tensor(t.rank-1, lambda ix: sum(D[(c, c)+ix] for c in TEN), t.odd)

    def fields(self, v):
        """the polarized IKKT backgrounds for V = z(rho^2-z^2)/18 + e v: the terms (Y, b, h) of order e, linear in v; the terms
        (tau, c) of order 1; and the terms of order 1 of g_00 = g_11, g_22, g_66 (relative to flat space), Y, b"""
        r, s, (rho, z) = self.rho, self.z, self.point
        bg = background(plus(s*(r*r-s*s)/18, v), r, s, rho*rho*z/27)
        q = bg['q2'].power(HALF)*(rho/3)
        both = [q*bg['S2'], q*bg['r2']/(s*s), q*bg['r6']/(r*r), bg['Y'], bg['b'], bg['tau'], bg['c']]
        zero, one = ([f.part(e) for f in both] for e in (0, 1))
        return (one[3], one[4], self.symmetric(one[0], *one[:3])), zero[5:], zero[:5]

    def letters(self, Y, b, h, tau, c):
        """leading P, Pb, G, Gb, R, a letter of charge q being multiplied by (-Y)^(q/2)"""
        H, K = self.three_form(b), self.three_form(c)
        seeds = dict(P=Tensor(1, lambda ix: -Y.d(ix[0])), Pb=Tensor(1, lambda ix: tau.d(ix[0])/2),
                     G=Tensor(3, lambda ix: 2*H[ix]-Y*K[ix], odd=1), Gb=K, R=self.curvature(h))
        out = {}
        for name, t in seeds.items():
            for k in range(ORDER[name]+1):
                out[name, k], t = t, self.D(t)
        return out


def dot(S, T, *head):
    """S_{head i j ...} T_{i j ...}, summed over all values of i, j, ..."""
    total = 0
    for p in S.patterns(head):
        if S[p] and T[p[len(head):]]:
            total = total+S[p]*T[p[len(head):]]*sum(1 for _ in S.copies(p))
    return total


class Leading:
    """J = Y^(-3/2) L_8 at leading order as a functional of Y, b, h: its value J, its Euler-Lagrange derivative E_8, and the
    boundary term Theta_8 of its variation. The value of sqrt(Y) at the point is dropped, here and in chi()."""

    def __init__(self, trace, flat, Y, b, h, tau, c):
        self.flat, self.vary = flat, lambda dY, db, dh: flat.letters(dY, db, dh, tau, c)
        letters, Y = self.vary(Y, b, h), Y.cut(flat.n)
        v = trace.values([f.cut(flat.n) if f else 0 for f in (letters[key][p] for key, p in trace.leaves[1:])])
        weight = {Q: Y.power(-2-Q//2)*Y.power(HALF)*(-1)**(Q//2) for Q in {Q for _, Q, _ in trace.terms}}
        S, slope = dict.fromkeys(weight, 0), [0]*len(v)            # slope: derivatives with respect to all expressions
        for coefficient, Q, i in trace.terms:
            sign = coefficient if i > 0 else -coefficient
            S[Q] = S[Q]+v[abs(i)]*sign
            slope[abs(i)] = slope[abs(i)]+weight[Q]*sign
        self.J = sum(weight[Q]*S[Q] for Q in S)
        self.dY = sum(weight[Q]*S[Q]*Fraction(-3-Q, 2) for Q in S)/Y
        for k in reversed(range(len(trace.ops))):
            (op, i, j), g = trace.ops[k], slope[k+len(trace.leaves)]
            for m, change in ((i, g*v[j]), (j, g*v[i])) if op == '*' else ((i, g), (abs(j), g if j > 0 else -g)):
                slope[m] = slope[m]+change
        self.F = {}                                                # derivatives with respect to the letters, integrated
        for (name, k), where in reversed(trace.where.items()):     # by parts: F_k = dJ/d(D^k letter) - div F_(k+1)
            def component(ix, where=where, outer=flat.div(self.F[name, k+1]) if (name, k+1) in self.F else None):
                i = where.get(ix, 0)
                total = slope[abs(i)]*Fraction(1 if i > 0 else -1, trace.size[abs(i)]) if i else 0
                return total-outer[ix] if outer else total
            self.F[name, k] = Tensor(letters[name, k].rank, component, letters[name, k].odd)
        self.K, R = letters['Gb', 0], self.F['R', 0]
        self.R = Tensor(4, lambda ix: R[ix[0], ix[2], ix[1], ix[3]]*-2)

    def equations(self):
        """E_8 as (E^Y, E^bc, E^bd): dJ = E^Y dY + E^bc dB_bc + E^bd dh_bd + total derivative"""
        dG = self.flat.div(self.F['G', 0])
        return (self.dY+self.flat.div(self.F['P', 0])[()]-dot(self.F['G', 0], self.K),
                Tensor(2, lambda ix: dG[ix]*-6, odd=1), self.flat.div(self.flat.div(self.R)))

    def theta(self, a, dY, db, dh):
        """component a of the current in this total derivative"""
        total = dot(self.F['P', 0], Tensor(0, lambda ix: -dY), a)+6*dot(self.F['G', 0], self.flat.two_form(db), a)
        total = total+dot(self.R, self.flat.D(dh), a)-dot(self.flat.div(self.R), dh, a)
        letters = self.vary(dY, db, dh)
        for (name, k), F in self.F.items():
            if k and name in 'PGR':
                total = total+dot(F, letters[name, k-1], a)
        return total


def chi(flat, Y):
    """chi = psi_1/lambda from data/psi1.tsv: metric perturbation, c, tau"""
    X, Z, w, jet, S = flat.rho*flat.rho, flat.z*flat.z, Y.power(-1)*Y.power(HALF), {(0, 0): Y}, {}
    for a in range(4):
        for b in range(4-a):
            if a or b:
                jet[a, b] = jet[a-1, b].d(0)/(2*flat.rho) if a else jet[a, b-1].d(1)/(2*flat.z)
    for line in open(REPO/'data/psi1.tsv'):
        if not line.startswith('#'):
            label, i, j, jets, coefficient = line.split()
            term = X.power(i)*Z.power(j)*Fraction(coefficient)
            for y in jets.split('*'):
                term = term*jet[int(y[1]), int(y[2])]/Y
            S[label] = S.get(label, 0)+term
    S = {label: w*f for label, f in S.items()}
    h = flat.symmetric(S['S1']+S['S3']*X, S['S2']+S['S4']*Z, S['S2'], S['S1'], S['S5']*flat.rho*flat.z)
    return h, flat.z*Z*S['S6'], S['S7']


def momenta(flat, tau_bg, c_bg, h, c, tau):
    """variation of sqrt(g) dtau and sqrt(g) K under chi"""
    K, k, trace = flat.three_form(c_bg), flat.three_form(c), sum(h[a, a] for a in TEN)
    return (Tensor(1, lambda ix: tau.d(ix[0])+trace*tau_bg.d(ix[0])*HALF-sum(h[ix[0], a]*tau_bg.d(a) for a in (0, 1))),
            Tensor(3, lambda ix: k[ix]+trace*K[ix]*HALF-sum(h[ix[s], a]*K[ix[:s]+(a,)+ix[s+1:]]
                                                            for s in range(3) for a in TEN if h[ix[s], a]), odd=1))


def linearized(flat, tau_bg, c_bg, h, c, tau):
    """variation under chi of the two-derivative equations of Y, B_2 and the metric"""
    K, R, trace = flat.three_form(c_bg), flat.curvature(h), sum(h[a, a] for a in TEN)
    dtau, form = momenta(flat, tau_bg, c_bg, h, c, tau)
    KK = Tensor(2, lambda ix: sum(K[ix[0], a, b]*K[ix[1], a, b] for a in TEN for b in TEN
                                  if K[ix[0], a, b] and K[ix[1], a, b]))
    ricci, dform = Tensor(2, lambda ix: sum(R[a, ix[0], a, ix[1]] for a in TEN)), flat.div(form)
    scalar = sum(ricci[a, a] for a in TEN)
    return (flat.div(dtau)[()]-trace*dot(K, K)/24+dot(h, KK)/4-dot(K, flat.three_form(c))/6,
            Tensor(2, lambda ix: dform[ix]*-HALF, odd=1),
            Tensor(2, lambda ix: ricci[ix]-scalar*HALF if ix[0] == ix[1] else ricci[ix]))


def varpi(a, flat, tau_bg, c_bg, h, c, tau, dY, db):
    """component a of the current varpi_2(dpsi_0, chi) where the metric part h of chi vanishes"""
    (dtau, form), C = momenta(flat, tau_bg, c_bg, h, c, tau), flat.two_form(c)
    return dtau[(a,)]*dY-tau*dY.d(a)+(dot(flat.three_form(db), C, a)-dot(flat.three_form(c_bg), C, a)*dY
                                      - dot(form, flat.two_form(db), a))*HALF


def off_shell(J):
    """Euler-Lagrange derivative of int drho dz rho^6 z^2 J with respect to v, the fields being those of the polarized IKKT
    backgrounds for arbitrary v"""
    flat, (EY, Eb, Eh), found, total = J.flat, J.equations(), {}, 0

    def power(i, j):
        return Series(flat.n+6, {(i, j, 0): Fraction(1, factorial(i)*factorial(j))})
    for i, j in ((0, 0), (0, 1), (1, 0), (0, 2), (1, 1), (2, 0)):  # E_8 . fields(v) = sum of found[i, j] d_rho^i d_z^j v
        Y, b, h = flat.fields(power(i, j))[0]
        f = (EY*Y+dot(Eb, flat.two_form(b))+dot(Eh, h))*flat.rho.power(6)*flat.z.power(2)
        found[i, j] = f = f-sum(g*power(i-a, j-b) for (a, b), g in found.items() if a <= i and b <= j)
        for a in [0]*i+[1]*j:
            f = f.d(a)*-1
        total = total+f
    return total.value()


def beta_on_circle(rho, z):
    """Re(S w) eps^(9/2) at w = rho + i z, |w| = 1, as a series in eps and e, for the potential
    W/(27 omega^4) = -i w^4/72 + eps i/(1296 w^2) (1 + e/(2 w^2))"""
    def series(c):
        return Series(6, {k: Fraction(v) for k, v in c.items()})

    def term(m, q, k):                                             # m-th derivative of i q w^k
        f = series({(0, 0, 2): q*prod(k-j for j in range(m))})
        for _ in range(abs(k-m)):
            f = f*w if k > m else f*wbar
        return f
    w, wbar = series({(0, 0, 0): rho, (0, 0, 2): z}), series({(0, 0, 0): rho, (0, 0, 2): -z})
    W = [term(m, Fraction(-1, 72), 4)+(term(m, Fraction(1, 1296), -2)+term(m, Fraction(1, 2592), -4)*series({(0, 0, 1): 1}))
         * series({(1, 0, 0): 1}) for m in range(6)]
    re, im = [f.part(0, 1) for f in W], [f.part(2, 3) for f in W]
    S = one_form(rho, re[1]/rho-re[0]/rho**2, im[1]/rho**2-im[2]/rho, -re[2]/rho, W[3:], small=True)
    return (S*w).part(0, 1)*(3/rho)                                # x/(x-3) = 9/(rho^2 eps) + ...


def arc(points, values, m=0, n=0):
    """(1/pi) int_0^(pi/2) p(z^2) z^(2m) rho^(2n) dtheta, rho + i z = e^(i theta), for the polynomial p with these values"""
    total = 0
    for (_, z), value in zip(points, values):
        p = [Fraction(1)]
        for _, y in points:
            if y != z:
                p = [(a-y*y*b)/(z*z-y*y) for a, b in zip([0, *p], [*p, 0])]
        total += value*sum(q*Fraction(factorial(2*(k+m))*factorial(2*n), 2*4**(k+m+n)*factorial(k+m)*factorial(n)
                                      * factorial(k+m+n)) for k, q in enumerate(p))
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--seed', type=int, default=1, help='seed of the random points')
    terms, options = action(parser)
    rng = random.Random(options.seed)
    weight = [sum(WEIGHT[f] for f, _, _ in factors) for _, factors in terms]
    leading = [(q, factors) for (q, factors), w in zip(terms, weight)
               if w == 4 and all(len(d) <= ORDER[f] for f, d, _ in factors if f in ('Pb', 'Gb'))]
    check(min(weight) == 4, f'2 #R + 2 #Pb + #G + #Gb >= 4 in every term; {len(leading)} terms contribute at leading order')

    def harmonic(flat):                                            # rho v = Re f(rho + i z) with a random f
        c = {}
        for k in range(flat.n+7):
            re, im = (rng.randrange(-10**6, 10**6) for _ in range(2))
            c.update({(k-j, j, 0): Fraction(comb(k, j)*(re, -im, -re, im)[j % 4], factorial(k)) for j in range(k+1)})
        return Series(flat.n+6, c)/flat.rho

    def multipole(flat, k):                                        # v of the D-instantons (k = 0) or of an octupole (k = 1)
        X, Z = flat.rho*flat.rho, flat.z*flat.z
        return flat.z*(X-Z).power(k)*(X+Z).power(-2-2*k)/648

    def components(Y, B, h):
        return [f.value() if f else 0 for f in (Y, B[2, 3], h[0, 0], h[0, 1], h[1, 1], h[2, 2], h[4, 4])]

    def generic():
        return Series(6, {(i, j, 0): Fraction(rng.randrange(1, 10**6)) for i in range(7) for j in range(7-i)})
    flat = Flat(0, Fraction(3, 7), Fraction(5, 11))
    h = flat.symmetric(*(generic() for _ in range(5)))
    trace = Trace(leading, flat.letters(generic(), generic(), h, generic(), generic()))

    # psi_1, at a random point of a random solution v of the Laplace equation
    point = [Fraction(rng.randrange(100, 1000), rng.randrange(100, 1000)) for _ in range(2)]
    flat = Flat(6, *point)
    psi, fixed, zero = flat.fields(harmonic(flat))
    check([{k: q for k, q in f.c.items() if q} for f in zero] == [{(0, 0, 0): 1}]*3+[{}]*2,
          'at leading order the polarized IKKT background is flat space with Y = B_2 = 0')
    J = Leading(trace, flat, *psi, *fixed)
    source = components(*J.equations())
    check(source == components(*linearized(flat, *fixed, *chi(flat, psi[0]))) and all(source),
          'psi_1 solves the linearized two-derivative equations of Y, B_2 and the metric with source E_8[psi_0]')
    check(off_shell(J) != 0, 'the Euler-Lagrange derivative of I_8 with respect to V does not vanish: '
          'I_8 is not a boundary term when V does not satisfy the Laplace equation')

    def currents(flat, dv):                                        # on the D-instanton background
        psi, fixed, _ = flat.fields(multipole(flat, 0))
        dpsi, (h, c, tau) = flat.fields(dv)[0], chi(flat, psi[0])
        if any(any(h[ix].c.values()) for ix in ((0, 0), (0, 1), (1, 1), (2, 2), (4, 4))):
            check(False, 'the metric part of psi_1 vanishes on the D-instanton background')
        J = Leading(trace, flat, *psi, *fixed)
        return ([J.theta(a, *dpsi) for a in (0, 1)], [varpi(a, flat, *fixed, h, c, tau, *dpsi[:2]) for a in (0, 1)],
                [plus(f, g) for f, g in zip(psi[:2], dpsi)]+[Tensor(2, lambda ix: plus(psi[2][ix], dpsi[2][ix])), *fixed])
    flat = Flat(4, *point)
    theta, pairing, nearby = currents(flat, harmonic(flat))
    j = [f+g for f, g in zip(theta, pairing)]
    divergence = j[0].d(0)+j[1].d(1)+j[0]*6/flat.rho+j[1]*2/flat.z
    check(divergence.value() == Leading(trace, Flat(0, *point), *nearby).J.value(0, 0, 1) != 0,
          'div(Theta_8 + varpi_2) is the variation of the integrand, for a random dpsi_0: the cutoff surface does not matter')

    # Fluxes. With W = -(3i/8) omega^4 w^4 + i N/w^2 + 2i O_3/w^4 + ... and |w| = Lambda, a rescaling of w gives
    # eps = 48 N/(omega^4 Lambda^6), e = 4 O_3/(N Lambda^2) and the overall factor (27 omega^4)^2 Lambda^5. The integrands
    # are polynomials in z^2 of degree <= 8 (proofs.pdf), known from 9 points; higher multipoles do not contribute.
    points = [(Fraction(p*p-q*q, p*p+q*q), Fraction(2*p*q, p*p+q*q))
              for p, q in ((2, 1), (3, 1), (3, 2), (4, 1), (4, 3), (5, 1), (5, 2), (5, 3), (5, 4))]
    radial, beta = [], [beta_on_circle(*point) for point in points]
    for rho, z in points:
        flat = Flat(3, rho, z)
        radial.append([(j[0]*rho+j[1]*z).value() for j in currents(flat, multipole(flat, 1))[:2]])
    unit = -27**2*12                                               # -(27 omega^4)^2 sqrt(eps) = unit omega^6 sqrt(N/3)
    flux = [[unit*arc(points, [f.value(m, 0, k) for f in beta])/3**6 for k in (0, 1)] for m in range(6)]
    theta, pairing = (4*unit*NORM*arc(points, [row[i] for row in radial], 1, 3) for i in (0, 1))
    check(flux[:5] == [[0, 0]]*5, 'the flux of beta has no terms of order Lambda^8 or higher')
    print(f'flux of beta = zeta(3) omega^6 sqrt(N)/(sqrt(3) pi^3) * ({flux[5][0]} Lambda^2 + {4*flux[5][1]} O_3/N + ...)')
    print(f'in units of zeta(3) omega^6/(sqrt(3 N) pi^3) dO_3: Theta_8 = {theta}, varpi_2 = {pairing}')
    check(theta+pairing == 4*flux[5][1] != 0,
          f'puncture stationarity cancellation: Theta_8 + varpi_2 = {theta+pairing} = d(flux of beta)')


if __name__ == '__main__':
    main()
