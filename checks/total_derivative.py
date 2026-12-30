"""I_8 is a boundary term: its integrand, integrated over S^2 x S^6, equals d(beta) with beta from data/beta.tsv.

    python checks/total_derivative.py [--hilw-dir DIR] [--seed N]

The potential is rho V = Re W with an arbitrary holomorphic W, so at a point both sides are rational functions of the
Taylor coefficients of W, up to the common factor zeta(3) sqrt(x/(x-3))/pi^4, where
    x = -rho V_zz/V_rho,  h = -i rho V_rhoz/V_rho,  a_j = rho^(j-2) W^(j)/(2 V_rho).
The two rational functions are compared exactly, at one point with small numbers and at random points.
"""
import argparse
import random
import time
from decimal import Context, ROUND_CEILING
from fractions import Fraction
from math import comb, factorial, gcd

import numpy as np

from hilw import NORM, Series, Trace, action, background, check, letters, one_form


def potential(rho, V, Vr, Vz, x, eta, jets):
    """V, rho, z as series about the point (rho, 0), and [W, W', ..., W^(6)]; h = -i eta, jets = W^(3), ..., W^(6)"""
    W = [(rho*V, 0), (rho*Vr+V, -rho*Vz), (x*Vr, -Vz-eta*Vr), *jets]
    c = {}
    for k, (re, im) in enumerate(W):                               # Re[W^(k) (dr + i dz)^k]/k!
        for j in range(k+1):
            c[k-j, j, 0] = Fraction(comb(k, j), factorial(k))*(re, -im, -re, im)[j % 4]
    r = Series(6, {(0, 0, 0): rho, (1, 0, 0): Fraction(1)})
    return Series(6, c)/r, r, Series(6, {(0, 1, 0): Fraction(1)}), W


def field_equations(t):
    """residuals of the two-derivative field equations of HILW (see their CONVENTIONS.md) with F5 = 0"""
    ten = range(10)

    def at(name, order, *ix):
        s = t[name, order][ix]
        return s.value() if s else 0

    def dot(A, B, m=None, n=None):                                 # A_abc B_abc, or A_mbc B_nbc
        return sum(at(A, 0, a if m is None else m, b, c)*at(B, 0, a if m is None else n, b, c)
                   for a in (ten if m is None else [0]) for b in ten for c in ten)
    for P, G, Gb in (('P', 'G', 'Gb'), ('Pb', 'Gb', 'G')):
        yield sum(at(P, 1, a, a) for a in ten)-dot(G, G)/24
        yield sum(at(G, 1, a, a, 2, 3)+at(P, 0, a)*at(Gb, 0, a, 2, 3) for a in ten)
    for m, n in ((0, 0), (0, 1), (1, 1), (2, 2), (4, 4)):
        yield (sum(at('R', 0, a, m, a, n) for a in ten)-at('P', 0, m)*at('Pb', 0, n)-at('Pb', 0, m)*at('P', 0, n)
               - (dot('G', 'Gb', m, n)+dot('Gb', 'G', m, n))/8+(m == n)*dot('G', 'Gb')/48)


def integrand(trace, bg):
    """integrand of I_8 over drho dz, divided by -zeta(3) sqrt(x/(x-3))/pi^4; the number of nonzero terms"""
    t, factor = letters(**bg)
    if any(field_equations(t)):
        check(False, 'the polarized IKKT background solves the two-derivative field equations')
    leaves = [t[key][p] for key, p in trace.leaves[1:]]
    leaves = [s.value() if s else Fraction(0) for s in leaves]
    weight = [k+(2 if letter == 'R' else 1) for (letter, k), _ in trace.leaves[1:]]
    scale = 1                                                      # integers: a component of weight w times scale^w
    for w, v in sorted(zip(weight, leaves)):
        scale *= (v*scale**w).denominator
    v = trace.values([int(v*scale**w) for w, v in zip(weight, leaves)])
    sums = {}
    for coefficient, Q, i in trace.terms:
        sums[Q] = sums.get(Q, 0)+coefficient*(v[i] if i > 0 else -v[-i])
    total = sum(s*factor(Q) for Q, s in sums.items())/Fraction(scale)**8
    S2, r2, r6, q2, Y = (bg[name].value() for name in ('S2', 'r2', 'r6', 'q2', 'Y'))
    return NORM*q2/Y*r2*r6**3/S2**3*total, sum(v[abs(i)] != 0 for _, _, i in trace.terms)


def d_beta(V, rho, W):
    """d(beta)/(drho dz), divided by the same factor: beta = -zeta(3)/(3^6 pi^4) Im(S dw), d(beta) = ... 2 Re(d_wbar S)"""
    jets = [Series(1, {(0, 0, 0): re, (0, 0, 2): im, (1, 0, 0): re1, (1, 0, 2): im1, (0, 1, 0): -im1, (0, 1, 2): re1})
            for (re, im), (re1, im1) in zip(W[3:6], W[4:])]
    S = one_form(*(f.cut(1) for f in (rho, V.d(0), V.d(0).d(1), V.d(1).d(1))), jets)
    return (S.value(1, 0)-S.value(0, 1, 2))/3**6


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--seed', type=int, default=1, help='seed of the random points')
    terms, options = action(parser)
    rng, start = random.Random(options.seed), time.time()

    def generic():
        c = {(i, j, 0): Fraction(rng.randint(-99, 99), rng.randint(1, 99)) for i in range(5) for j in range(5-i)}
        return Series(4, c | {(0, 0, 0): Fraction(rng.randint(1, 99), rng.randint(1, 99))})
    trace = Trace(terms, letters(*(generic() for _ in range(8)))[0])
    print(f'contracted for generic SO(3) x SO(7) symmetric fields in {time.time()-start:.0f} s', flush=True)

    def compare(rho, V, Vr, Vz, x, eta, U, jets):
        """U = sqrt(3 x d) with d = x(x-3) + eta^2"""
        V, rho, z, W = potential(rho, V, Vr, Vz, x, eta, jets)
        value, nonzero = integrand(trace, background(V, rho, z, Vr*Vr*U/rho.value()))
        return value, d_beta(V, rho, W), nonzero

    jets = [(4, 6), (-2, 8), (10, -4), (-6, -10)]
    left, right, nonzero = compare(*map(Fraction, (1, 0, 1, 0, 6, 12, 54)), [tuple(map(Fraction, j)) for j in jets])
    print(f'terms that do not vanish on the polarized IKKT backgrounds: {nonzero}')
    print("at x = 6, h = -12i, rho = V_rho = 1, V = V_z = 0 and W''', ..., W^(6) = 4+6i, -2+8i, 10-4i, -6-10i:")
    print(f'integrand of I_8 = -zeta(3) sqrt(2)/pi^4 * {left}')
    check(left == right != 0, 'd(beta) equals the integrand of I_8 at this point')

    def rational():                                                # uniform over reduced fractions of 6-digit integers
        while True:
            p, q = rng.randrange(10**5, 10**6), rng.randrange(10**5, 10**6)
            if gcd(p, q) == 1:
                return Fraction(p, q)
    for n in range(1, 4):
        k, q = rational(), rational()                              # x = 3 k^2, eta = (x(x-3)/q - q)/2 make U rational
        x = 3*k*k
        xt = x*(x-3)
        jets = [(rational(), rational()) for _ in range(4)]
        left, right, count = compare(rational(), rational(), rational(), rational(), x, (xt/q-q)/2, 3*k*(xt/q+q)/2, jets)
        check(left == right != 0 and count == nonzero, f'd(beta) equals the integrand of I_8 at random point {n}, '
              f'k = {k}, q = {q} (value with {len(str(left.numerator))}-digit numerator)')
    # Times x^10 (x-3)^9 d^8 both sides are polynomials of degree <= 40 in x, 24 in h and 8 in the jets (proofs.pdf);
    # with x = 3 k^2 and h = -i (x(x-3)/q-q)/2, and times q^24, the degree in k, q and the jets is <= 80+96+8.
    mobius = np.zeros(10**6, dtype=np.int64)
    mobius[1] = 1
    for i in range(1, 5*10**5):
        if mobius[i]:
            mobius[2*i::i] -= mobius[i]
    size = sum(int(mu)*((10**6-1)//d-(10**5-1)//d)**2 for d, mu in enumerate(mobius) if mu)
    bound = Context(prec=2, rounding=ROUND_CEILING).divide(184**3, size**3)      # two digits, rounded up
    check(bound < 1e-25, f'an identity of degree <= 184 that failed would pass three points drawn from {size} fractions '
          f'with probability < {bound:.1e}')


if __name__ == '__main__':
    main()
