"""Exact tools shared by total_derivative.py and puncture.py.

action()      terms of the type IIB action at order alpha'^3 of Herderschee, Ivo, Lin and Wang (HILW), read with
              the unmodified tools/iibj/repo_action.py of their repository
Trace         symbolic contraction of those terms with their unmodified tools/iibj/contract.py
Series        truncated Taylor series with exact (complex) rational coefficients
table()       rows of a file in data/; one_form() evaluates beta.tsv
background()  the fields of the polarized IKKT backgrounds
Tensor        SO(3) x SO(7) invariant tensors on (two dimensions) x S^2 x S^6, and
Frame         their covariant derivatives in an orthonormal frame
letters()     the tensors P, Pb, G, Gb, R of HILW and their covariant derivatives

Frame directions: 0, 1 along rho, z; 2, 3 on S^2; 4, ..., 9 on S^6.
"""
import os
import sys
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import lcm
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True                                     # leave the HILW checkout untouched
REPO = Path(__file__).resolve().parents[1]
CHARGE = dict(P=2, Pb=-2, G=1, Gb=-1, R=0)
# Prefactor of I_8: 1/(3 2^11 (2 pi)^7), times 4 pi and 16 pi^3/15 for the unit spheres, times 2 pi/(54 pi)^2 from the
# constants dropped in background(): NORM/pi^4
NORM = Fraction(4*16*2, 3*2**11*2**7*15*54**2)


def check(ok, text):
    if not ok:
        sys.exit(f'FAIL: {text}')
    print(f'PASS: {text}', flush=True)


def action(parser):
    """[(coefficient, factors)] for the parity-even terms without F5; factor = (letter, derivative labels, indices)"""
    global contract
    parser.add_argument('--hilw-dir', default=os.environ.get('HILW_DIR', REPO/'external/alpha3-bosonic-action'),
                        help='checkout of alpha3-bosonic-action (default: $HILW_DIR or the submodule)')
    options = parser.parse_args()
    root = Path(options.hilw_dir).resolve()
    if not (root/'tools/iibj/contract.py').is_file():
        sys.exit(f'{root} is not a checkout of alpha3-bosonic-action: use --hilw-dir or HILW_DIR')
    os.environ.pop('IIBJ_ACTION_DIR', None)
    sys.path.insert(0, str(root/'tools'))
    from iibj import contract, repo_action
    contract.LORENTZIAN, contract.ZERO_TOL = False, -1             # Euclidean signature, no rounding to zero
    terms = [term for _, _, rows in repo_action.sources() for term in rows]
    no_f5 = [t for t in terms if all(letter != 'F5' for letter, _, _ in t[1])]
    check(all(im == 0 for (_, im), _, eps in no_f5 if eps is None), 'parity-even terms without F5 have real coefficients')
    even = [(re, factors) for (re, im), factors, eps in no_f5 if eps is None and im == 0]
    print(f'HILW terms: {len(terms)}; without F5: {len(no_f5)}; of these parity even: {len(even)}', flush=True)
    return even, options


class Series:
    """truncated Taylor series, the sum of c[i, j, k] u_k (rho-rho0)^i (z-z0)^j over i+j <= n, with rational c and
    u = (1, e, i, i e), where i is the imaginary unit and e^2 = 0"""
    __slots__ = 'n', 'c', 'integers'

    def __init__(self, n, c):
        self.n, self.c, self.integers = n, c, None

    def __add__(self, other):
        if not isinstance(other, Series):
            if not other:
                return self
            other = Series(self.n, {(0, 0, 0): other})
        n = min(self.n, other.n)
        c = {k: v for k, v in self.c.items() if k[0]+k[1] <= n}
        for k, v in other.c.items():
            if k[0]+k[1] <= n:
                c[k] = c[k]+v if k in c else v
        return Series(n, c)

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series(self.n, {k: v*other for k, v in self.c.items()}) if other else 0
        for f in (self, other):
            if not f.integers:                                     # coefficients times their common denominator
                m = lcm(*(v.denominator for v in f.c.values()))
                f.integers = m, [(k, v.numerator*(m//v.denominator)) for k, v in f.c.items() if v]
        n, (p, f), (q, g), c = min(self.n, other.n), self.integers, other.integers, {}
        for (i, j, k), v in f:
            for (a, b, l), w in g:
                if i+j+a+b <= n and not k & l & 1:
                    key = i+a, j+b, k ^ l
                    c[key] = c.get(key, 0)+(-v*w if k & l & 2 else v*w)
        return Series(n, {k: Fraction(v, p*q) for k, v in c.items()})

    __radd__, __rmul__ = __add__, __mul__

    def __neg__(self):
        return self*-1

    def __sub__(self, other):
        return self+other*-1

    def __rsub__(self, other):
        return self*-1+other

    def power(self, q):
        """self^q for a real series; for fractional q divided by the q-th power of the value at the point"""
        head, q, layers = self.c[0, 0, 0], Fraction(q), [{(0, 0, 0): Fraction(1)}]
        f = [(a, sum(a), v/head) for a, v in self.c.items() if any(a)]
        for m in range(1, self.n+2):                               # part g_m of degree m of the result g, with f = self:
            g = {}                                                 # m f_0 g_m = sum over |a|+|b| = m of (q|a|-|b|) f_a g_b
            for (i, j, k), d, v in f:
                for (a, b, l), w in layers[m-d].items() if d <= m else ():
                    if i+j+a+b <= self.n and k+l <= 1:
                        g[i+a, j+b, k+l] = g.get((i+a, j+b, k+l), 0)+v*w*(q*d-(m-d))/m
            layers.append(g)
        scale = head**int(q) if q.denominator == 1 else 1
        return Series(self.n, {k: v*scale for g in layers for k, v in g.items()})

    def __truediv__(self, other):
        return self*(other.power(-1) if isinstance(other, Series) else Fraction(1)/other)

    def d(self, a):
        """derivative along rho (a = 0) or z (a = 1)"""
        return Series(self.n-1, {(i-(a == 0), j-(a == 1), k): (j if a else i)*v
                                 for (i, j, k), v in self.c.items() if (j if a else i)})

    def cut(self, n):
        return Series(n, {k: v for k, v in self.c.items() if k[0]+k[1] <= n}) if n < self.n else self

    def part(self, *units):
        """the terms with u_k, k in units, without the factor u_k"""
        return Series(self.n, {(i, j, k-units[0]): v for (i, j, k), v in self.c.items() if k in units})

    def value(self, i=0, j=0, k=0):
        return self.c.get((i, j, k), Fraction(0))


def table(name):
    """rows of data/name as tuples (integers, ..., exact coefficient)"""
    rows = (line.split() for line in open(REPO/'data'/name) if not line.startswith('#'))
    return [(*map(int, row[:-1]), Fraction(row[-1])) for row in rows]


def one_form(rho, Vr, Vrz, Vzz, W, small=False):
    """S of beta.tsv for series rho, V_rho, V_rhoz, V_zz and W = [W^(3), W^(4), W^(5)], divided by the value of
    sqrt(x/(x-3)) at the point. For small = True the series are in a parameter eps (the first variable), x-3 = eps t^ is
    small, and the result is S eps^(9/2) divided by the value of sqrt(x/t^)."""
    x, eta, scale, a, b = -1*rho*Vzz/Vr, rho*Vrz/Vr, (2*Vr).power(-1), [], []
    for f in W:
        scale = scale*rho
        a.append(scale*f)
        b.append(scale*Series(f.n, {k: -v if k[2] > 1 else v for k, v in f.c.items()}))
    t, d = x-3, x*(x-3)+eta*eta
    if small:
        t = Series(t.n-1, {(i-1, j, k): v for (i, j, k), v in t.c.items() if v})
    symbols = [*a, *b, x, eta*Series(eta.n, {(0, 0, 2): Fraction(-1)}), t, d]
    inverse = {k: symbols[k].power(-1) for k in (6, 8, 9)}

    @cache
    def monomial(e):
        for k, n in enumerate(e):
            if n:
                rest = monomial((*e[:k], n-1 if n > 0 else n+1, *e[k+1:]))
                return rest*(symbols[k] if n > 0 else inverse[k])
        return 1
    groups = {}
    for *e, coefficient in table('beta.tsv'):                      # sum over powers of x and h first
        key = (*e[:6], 0, 0, *e[8:])
        groups[key] = groups.get(key, 0)+monomial((0,)*6+(e[6], e[7], 0, 0))*coefficient
    if small:
        groups = {e: f*Series(t.n, {(4+e[8], 0, 0): Fraction(1)}) for e, f in groups.items()}
    return Vr*Vr*(x/t).power(Fraction(1, 2))*sum(f*monomial(e) for e, f in groups.items())


def background(V, rho, z, root):
    """polarized IKKT backgrounds with V as a series, root = sqrt(-3 Delta_V V_rho V_zz) at the point. The result
    (S2, r2, r6, q2, Y, tau, b, c) stands for g_E = q (S2 (drho^2+dz^2) + r2 dOmega_2^2 + r6 dOmega_6^2), q = sqrt(q2),
    e^Phi = Y, C_0 = -i(tau-1/Y), B_2 = b vol, C_2 = i c vol. Constants that a rescaling of the fields removes are
    dropped: g_E is divided by 2 pi alpha'/sqrt(54 pi), e^Phi by 54 pi, B_2 by 2 pi alpha' and C_2 by alpha'/27."""
    Vr, Vz, Vrz, Vzz = V.d(0), V.d(1), V.d(0).d(1), V.d(1).d(1)
    s, Delta, square = 3*Vr+rho*Vzz, 3*Vr*Vzz+rho*(Vrz*Vrz+Vzz*Vzz), Vrz*Vrz+Vzz*Vzz
    root = (-3*Delta*Vr*Vzz).power(Fraction(1, 2))*root
    return dict(S2=-Vzz/Vr, r2=-rho*Vr*Vzz/Delta, r6=3*rho, q2=-root/Vzz, Y=-s/(rho*root),
                tau=Vz+3*rho*Vr*square/(3*Vr*Vrz+root),            # the pole at s = 0 cancels between C_0 and 1/Y
                b=rho*Vr*Vrz/Delta-z, c=V-rho*Vr*(Vz*Vrz-3*Vr*Vzz)/Delta)


class Tensor:
    """Invariant tensor given by a function of the frame indices. A component depends on its sphere directions only
    through their pattern of coincidences; the three-forms (odd = 1) change sign under a reflection of S^2."""

    def __init__(self, rank, component, odd=0):
        self.rank, self.odd, self.component = rank, odd, cache(component)

    def allowed(self, ix):
        return not any((ix.count(a)-self.odd*(a < 4)) % 2 for a in range(2, 10))

    def __getitem__(self, ix):
        if not self.allowed(ix):
            return 0
        name, new = {0: 0, 1: 1}, [4, 2]
        for a in ix:
            if a not in name:
                name[a] = new[a < 4]
                new[a < 4] += 1
        value = self.component(tuple(name[a] for a in ix))
        return -value if self.odd and name[3] == 2 else value

    def patterns(self, ix=()):
        """one index tuple, starting with ix, for each pattern of coincidences"""
        if len(ix) == self.rank:
            return [ix] if self.allowed(ix) else []
        two, six = (len({a for a in ix if low <= a < high}) for low, high in ((2, 4), (4, 10)))
        return [p for a in (0, 1, *range(2, min(3+two, 4)), *range(4, min(5+six, 10))) for p in self.patterns(ix+(a,))]

    def copies(self, p):
        """all index tuples with the pattern p, with the sign relative to p"""
        two, six = ([a for a in range(low, high) if a in p] for low, high in ((2, 4), (4, 10)))
        for u in permutations((2, 3), len(two)):
            for w in permutations(range(4, 10), len(six)):
                name = dict(zip([0, 1, *two, *six], [0, 1, *u, *w]))
                yield tuple(name[a] for a in p), -1 if self.odd and u == (3, 2) else 1


class Frame:
    """Orthonormal frame of S2 (drho^2+dz^2) + r2 dOmega_2^2 + r6 dOmega_6^2, with S2 = 1 at the point; D is the
    covariant derivative nabla + charge A, its index comes first"""

    def __init__(self, S2, r2, r6, A=(0, 0)):
        self.inv, self.r, self.A = S2.power(Fraction(-1, 2)), {2: r2, 6: r6}, A
        self.ds = [S2.d(a)/S2/2 for a in (0, 1)]
        self.dr = {k: [r.d(a)/r/2 for a in (0, 1)] for k, r in self.r.items()}

    def D(self, t, charge=0):
        def component(ix):
            c, ix = ix[0], ix[1:]
            slot = [lambda a, s=s: t[ix[:s]+(a,)+ix[s+1:]] for s in range(len(ix))]
            total = 0
            if c < 2:
                if t[ix]:
                    total = t[ix].d(c)+t[ix]*self.A[c]*charge
                for b, T in zip(ix, slot):
                    if b < 2:
                        total = total-T(c)*self.ds[b]
                        if b == c:
                            total = total+T(0)*self.ds[0]+T(1)*self.ds[1]
            else:
                dr = self.dr[2 if c < 4 else 6]
                for b, T in zip(ix, slot):
                    if b == c:
                        total = total+T(0)*dr[0]+T(1)*dr[1]
                    elif b < 2:
                        total = total-T(c)*dr[b]
            return total*self.inv
        return Tensor(t.rank+1, component, t.odd)

    def riemann(self):
        """R_abcd with R_abab > 0 on spheres"""
        ds, inv2 = self.ds, self.inv*self.inv

        def hessian(k, a, b):                                      # (nabla_a nabla_b r)/r
            l = self.dr[k]
            h = l[a].d(b)+l[a]*l[b]-ds[a]*l[b]-ds[b]*l[a]
            return (h+ds[0]*l[0]+ds[1]*l[1] if a == b else h)*inv2

        def component(ix):
            sign = (1 if ix[0] > ix[1] else -1)*(1 if ix[2] > ix[3] else -1)
            (b, a), (d, c) = sorted(ix[:2]), sorted(ix[2:])
            if a == b or c == d or a != c:
                return 0
            k, m = (2 if i < 4 else 6 for i in (a, b))
            if a < 2:
                return -(ds[0].d(0)+ds[1].d(1))*inv2*sign
            if b < 2:
                return -hessian(k, b, d)*sign
            cross = -(self.dr[k][0]*self.dr[m][0]+self.dr[k][1]*self.dr[m][1])*inv2
            return (cross+self.r[k].power(-1) if k == m else cross)*sign
        return Tensor(4, component)


def letters(S2, r2, r6, q2, Y, tau, b, c, orders=(3, 3, 3, 3, 2)):
    """HILW's P, Pb, G, Gb, R for the fields of background(), as {(letter, number of derivatives): tensor}, and the
    factor of a term of total charge Q. With K = dc + tau db the definitions
      P = (dPhi + i e^Phi dC_0)/2,  G = e^(Phi/2) (dC_2 - C_0 dB_2) - i e^(-Phi/2) dB_2,  D = nabla + i q e^Phi dC_0/2
    become Y P = dY + Y^2 dtau/2,  sqrt(Y) G = i (Y K - 2 db),  Pb/Y = -dtau/2,  Gb/sqrt(Y) = i K.
    To stay within the rational numbers, lengths are measured in units of sqrt(q S2) at the point and a letter of charge q
    is multiplied by (m Y)^(q/2), m = -1/q2; in the end a term of charge Q is multiplied by (m Y)^(-Q/2)."""
    unit, m, q = S2.value(), -1/q2.value(), q2.power(Fraction(1, 2))
    S2, r2, r6, b, c = S2*q/unit, r2*q/unit, r6*q/unit, b/unit, c/unit
    dY, dtau, db, dc = ([f.d(0), f.d(1)] for f in (Y, tau, b, c))
    frame = Frame(S2, r2, r6, [Y*t/2 for t in dtau])
    K = [p+tau*h for p, h in zip(dc, db)]
    seeds = dict(P=[(p+Y*Y*t/2)*frame.inv*m for p, t in zip(dY, dtau)], Pb=[t*frame.inv/(-2*m) for t in dtau],
                 G=[(Y*k-2*h)*frame.inv/r2*m for k, h in zip(K, db)], Gb=[k*frame.inv/r2 for k in K])
    out = {}
    for name, order in zip(CHARGE, orders):
        if name == 'R':
            t = frame.riemann()
        elif name[0] == 'P':
            t = Tensor(1, lambda ix, f=seeds[name]: f[ix[0]])
        else:                                                      # f_a e^a ^ e^2 ^ e^3
            t = Tensor(3, lambda ix, f=seeds[name]: f[min(ix)]*(-1 if ix[1] < 2 else 1), odd=1)
        for k in range(order+1):
            out[name, k] = t
            t = frame.D(t, CHARGE[name])
    return out, lambda Q: (m*Y.value())**(-Q//2)


class Node:
    """signed reference to an expression of a Trace, with the arithmetic that contract.py needs"""
    __slots__ = 'i', 'trace'

    def __init__(self, i, trace):
        self.i, self.trace = i, trace

    def __abs__(self):
        return 1

    def __add__(self, other):
        return self.trace.add(self, other) if other else self

    def __mul__(self, other):
        if isinstance(other, Node):
            return self.trace.mul(self, other)
        return self if other == 1 else Node(-self.i, self.trace) if other == -1 else 0

    __radd__, __rmul__ = __add__, __mul__


class Trace:
    """The contracted terms as one graph of sums and products of independent letter components ("leaves"). Components that
    agree up to a sign for the generic letters given here share a leaf."""

    def __init__(self, terms, generic):
        self.ops, self.memo, self.leaves, self.size, self.where = [], {}, [None], [0], {}
        tensors = {}
        for key, t in generic.items():
            seen, index, value, self.where[key] = {}, [], [], {}
            for p in t.patterns():
                v = t[p].value() if t[p] else 0
                if not v:
                    continue
                if abs(v) not in seen:
                    seen[abs(v)] = len(self.leaves)*(1 if v > 0 else -1)
                    self.leaves.append((key, p))
                    self.size.append(0)
                i = self.where[key][p] = seen[abs(v)]*(1 if v > 0 else -1)
                for ix, sign in t.copies(p):
                    index.append(ix)
                    value.append(Node(i*sign, self))
                    self.size[abs(i)] += 1
            tensors[key] = contract.T(np.array(index).reshape(len(index), t.rank), np.array(value, dtype=object))
        self.terms = []
        for coefficient, factors in terms:
            value = contract.contract([(tensors[f, len(d)], d+ix) for f, d, ix in factors])
            node = value[0].i if isinstance(value, np.ndarray) and value[0] else 0
            self.terms.append((coefficient, sum(CHARGE[f] for f, _, _ in factors), node))

    def emit(self, *op):
        if op not in self.memo:
            self.ops.append(op)
            self.memo[op] = len(self.leaves)+len(self.ops)-1
        return self.memo[op]

    def add(self, x, y):
        a, b = sorted((x.i, y.i), key=abs)
        if a == -b:
            return 0
        return Node(self.emit('+', a, b) if a > 0 else -self.emit('+', -a, -b), self)

    def mul(self, x, y):
        a, b = sorted((abs(x.i), abs(y.i)))
        return Node(self.emit('*', a, b)*(1 if (x.i > 0) == (y.i > 0) else -1), self)

    def values(self, leaves):
        """values of all expressions, given those of the leaves"""
        v = [0, *leaves]
        for op, a, b in self.ops:
            v.append(v[a]*v[b] if op == '*' else v[a]+v[b] if b > 0 else v[a]-v[-b])
        return v
