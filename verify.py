#!/usr/bin/env python3
"""Isolated rational regressions for the accompanying manuscript. No network or auxiliary files.

These are finite algebraic tests, not a certificate for PDE estimates, capacity,
existence of transport, differentiability, ground states or all angular modes.
"""

from fractions import Fraction as Q
from itertools import combinations, product


def check(condition, *case):
    if not condition:
        raise AssertionError(case)


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(c, a):
    return tuple(c * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[(i + 1) % 3] * b[(i + 2) % 3] -
                 a[(i + 2) % 3] * b[(i + 1) % 3] for i in range(3))


def mv(matrix, a):
    return tuple(dot(row, a) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix))


def matrix_of(f):
    return transpose(tuple(f(e) for e in BASIS))


def curl(matrix):
    return tuple(matrix[(i + 2) % 3][(i + 1) % 3] -
                 matrix[(i + 1) % 3][(i + 2) % 3] for i in range(3))


def rank(rows):
    rows = [list(map(Q, row)) for row in rows]
    k = 0
    for j in range(len(rows[0])):
        pivot = next((p for p in range(k, len(rows)) if rows[p][j]), None)
        if pivot is None:
            continue
        rows[pivot], rows[k] = rows[k], rows[pivot]
        for i in range(k + 1, len(rows)):
            if rows[i][j]:
                c = rows[i][j] / rows[k][j]
                rows[i] = [x - c * y for x, y in zip(rows[i], rows[k])]
        k += 1
    return k


ZERO = (0, 0, 0)
BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def spectral_and_cusp():
    symbols = terms = 0
    # Squared Fourier multiplier and the two factors before the gap bound.
    for n, j, j0, z in product(range(2, 9), range(20), range(3, 13),
                                (0, Q(1, 7), Q(-9, 4), 17, 67)):
        g = Q(3*n - 2, 2)
        k, t = g + j, g + j0 + Q(1, 2)
        sq = (z*z + k*k - t*t)**2 + 4*t*t*z*z
        check(sq == ((k-t)**2 + z*z) * ((k+t)**2 + z*z), n, j, j0, z)
        check(4*sq >= t*t, n, j, j0, z)
        bound = abs(k*k - t*t) + t*abs(z) + z*z
        check(bound**2 <= 9*sq <= 36*bound**2, n, j, j0, z)
        symbols += 1
    # Evaluate the normal Laplacian by the radial harmonic formula,
    # independently of the triangular operator in (15).
    for j, a in product(range(101), range(50)):
        d = j + 2*a
        direct = 2*((d+1)*(d+2)-j*(j+1))
        triangular = 2*(d*(d+1)-j*(j+1)) + 4*d + 4
        check(direct == triangular == 2*(2*a+1)*(2*a+2*j+2) > 0, a, j)
        if a == 0:
            check(2*Q(2, direct) == Q(1, j+1), j)
        terms += 1
    # Sample reflected squared distances and numerator signs only.
    for u, b in product(range(1, 20), range(1, 16)):
        for tangential_sq in (1, 7, 29):
            near = tangential_sq + (u-b)**2
            far = tangential_sq + (u+b)**2
            check(near < far and u+b > 0 and (u-b) == -(b-u), u, b)
    print("PASS  cylinder symbols", symbols, "normal harmonic factors", terms)


def masked_rank():
    # A one-dimensional projection of the nonanalytic sections in (25).
    # Point evaluations of |x-y|^(2j+1) have large rank. Polynomial terms
    # stay low rank after independent substitutions, masks and division by s.
    singular = smooth = 0
    for n in (4, 6, 9, 12, 15):
        for j in range(5):
            xs = [i*i + 3*i for i in range(n)]
            rows = [[abs(x-y)**(2*j+1) for x in xs] for y in xs]
            check(rank(rows) == n, "cusp", n, j)
            singular += 1
    grid = list(range(-10, 11))
    for h in (1, 4, 11, 25):
        s = Q(1, 2**h)
        for degree in (0, 1, 2, 4, 6):
            def term(x, y):
                if x in (-4, 7) or y in (0, 6, 9):
                    return Q(0)
                bx, by = x + s*x*x, y - 2*s*y**3
                jac = (1 + s*x**2)*(1 + s*y**2)
                return (jac*(bx-by)**degree - (x-y)**degree)/s
            rows = [[term(x, y) for x in grid] for y in grid]
            check(rank(rows) <= 2*(degree+1), "mask", h, degree)
            smooth += 1
    print("PASS  singular section matrices", singular, "masked polynomial matrices", smooth)


def endpoint_and_gauge():
    # Scalar collinear model of (22). Divide G only at positive inputs.
    ratios = comparisons = 0
    vals = (Q(1, 1024), Q(1, 7), Q(1), Q(7, 3), Q(9))
    for u, v, a, b, weight in product(vals, vals, range(-3, 4), range(-3, 4), vals):
        if u < v:
            continue
        h = abs(u*u*a - v*v*b)
        gx, gy = abs(u-v)*weight/(1+weight), abs(u-v)/(1+weight)
        bound = h/(u*u) + gx*gx/(u*u) + gy*gy/(v*v) + 2*b*b
        check(abs(a-b) <= bound, u, v, a, b)
        ratios += 1
    vs = (ZERO, (1, -2, 4), (-2, 0, 1), (Q(1, 4), Q(-2, 3), 2))
    for p, A0, A1, g, rho in product(vs, vs, vs, vs, vals):
        J0 = mul(rho, plus(p, A0))
        J1 = mul(rho, plus(plus(p, g), A1))
        a = plus(minus(A1, A0), g)
        check(minus(J1, J0) == mul(rho, a), p, A0, A1, g)
        forward = dot(J0, a) + rho*dot(a, a)/2
        backward = -dot(J1, a) + rho*dot(a, a)/2
        check(forward + backward == 0, p, A0, A1, g)
        comparisons += 1
    print("PASS  weighted quotient cases", ratios, "crossed current identities", comparisons)


def rotations():
    # If A = d cross r + grad h and psi = exp(-ih) phi, the rotated
    # phase adds grad h - grad(h after S), with this exact sign.
    sym = ((2, 4, -1), (4, 1, 5), (-1, 5, 0))
    counts = axes = 0
    for s in (Q(0), Q(1, 4), Q(-2, 3), Q(1), Q(3, 2), Q(-5)):
        c, w = (1-s*s)/(1+s*s), 2*s/(1+s*s)
        S = ((c, -w, 0), (w, c, 0), (0, 0, 1))
        T = transpose(S)
        check(matrix_of(lambda x: mv(T, mv(S, x))) == BASIS, s)
        for d in product(range(-2, 3), repeat=3):
            def A(x):
                return plus(cross(d, x), mv(sym, x))
            def Ar(x):
                return mv(T, A(mv(S, x)))
            def g(x):
                return minus(mv(sym, x), mv(T, mv(sym, mv(S, x))))
            def difference(x):
                return minus(plus(Ar(x), g(x)), A(x))
            delta = minus(mv(T, d), d)
            check(curl(matrix_of(g)) == ZERO, "lift", s, d)
            check(curl(matrix_of(A)) == mul(2, d), s, d)
            check(matrix_of(difference) == matrix_of(lambda x: cross(delta, x)), s, d)
            check(curl(matrix_of(difference)) == mul(2, delta), s, d)
            check(delta[2] == 0, s, d)
            if s and d[:2] != (0, 0):
                check(rank((BASIS[2], delta, mv(S, delta))) == 3, s, d)
                axes += 1
            counts += 1
    # Four-anchor reconstruction rejects an affine shear.
    anchors = [ZERO, *BASIS]
    def secant_test(M):
        return all(dot(minus(x, y), mv(M, minus(x, y))) == 0
                   for x, y in combinations(anchors, 2))
    for d in product(range(-1, 2), repeat=3):
        check(secant_test(matrix_of(lambda x: cross(d, x))), d)
        check(not secant_test(matrix_of(lambda x: plus(cross(d, x), mv(sym, x)))), d)
    print("PASS  rotated gauges", counts, "transverse-axis triples", axes)


def sectors():
    # Independent pointwise minima versus (5), with ties and both signs of m.
    rows = 0
    for m in range(-2, 3):
        for gaps in product((Q(0), Q(1, 3), Q(1), Q(7, 2)), repeat=4):
            energies = dict(zip((m-3, m-1, m+1, m+4), gaps))
            energies[m] = Q(0)
            lo = -min(g/(k-m) for k, g in energies.items() if k > m)
            hi = min(g/(m-k) for k, g in energies.items() if k < m)
            for t in (lo, hi, (lo+hi)/2, 0, lo-Q(1, 99), hi+Q(1, 99)):
                check((lo <= t <= hi) == (min(g + k*t for k, g in energies.items()) == m*t),
                      "sector", m, gaps, t)
                rows += 1
    # An endpoint allowed by all modes with no finite minimizing crossing.
    slope = Q(5, 7)
    for k in range(1, 751):
        gap = slope*k+1
        check(gap - slope*k == 1 and gap/k > slope, k)
        check(gap - (slope+Q(2, k))*k < 0, k)
        check(min(gap+slope*k, gap-slope*k) > 0, k)
    print("PASS  sector/endpoint comparisons", rows, "asymptotic crossing samples 750")


def traps():
    # Use only pi < 4 for the length-10 radial interval.
    upper = Q(16, 200) - Q(1, 8) + Q(1, 32)
    check(upper == -Q(11, 800) and 4*upper < -Q(1, 20), "radial well")
    for n in range(2, 2049):
        # delta cancels from the product lambda times the Hardy pair bound.
        cost = Q(1, 40*n*(n-1)) * (n*(n-1)//2) * 2
        check(cost == Q(1, 40) and Q(1, 20)-cost == Q(1, 40), n)
    for ell in range(1, 1001):
        check(ell*(ell+1) - 1 >= ell**2, ell)
        check(2*(ell*(ell+1)-1)-Q(ell, 4) >= 2*ell**2-Q(ell, 4) >= ell, ell)
    # Hooke state: coefficients of the extracted radial action in
    # powers -1, 0, 1. No regularity or boundary-flux test.
    om = Q(1, 4)
    for k in (1, 2):
        action = (1-4*om, om*(3+k)+om, om*om*(4+k))
        energy = (4+k)*om
        check(action == (0, energy, energy*om), "Hooke", k)
    # Finite occupation models of the lower bound including open shells.
    count = 0
    for spin in (1, 2, 3):
        orbitals = [(Q(-j), 0, 0) for j in (4, 2, 1) for _ in range(spin)]
        orbitals += [(Q(l), l, m) for l in (1, 2) for m in range(-l, l+1)]
        for n in range(2, min(3*spin, 6)+1):
            Ef = sum(r[0] for r in orbitals[:n])
            for occ in combinations(orbitals, n):
                k = sum(r[2] for r in occ)
                lsum = sum(r[1] for r in occ)
                energy = sum(r[0] for r in occ)
                check(energy >= Ef + lsum, n, occ)
                if k:
                    check(energy - Ef - Q(1, 40) >= abs(k) + Q(1, 40), n, occ)
                count += 1
    for lam in (Q(1, 2), Q(1, 11), Q(7, 113)):
        check(lam**2*(1/lam**2) == 1 and lam**2*(1/lam) == lam, "scaling", lam)
    print("PASS  radial and axial occupation samples", count, "extracted Hooke coefficient triples 2")


def translations_and_splittings():
    # Centered second differences remove the affine terms in the translated
    # harmonic scalar. The extra attractive potential is bounded uniformly.
    shifts = 0
    for t, R, x in product((Q(-7, 5), Q(-1), Q(1), Q(101, 100), Q(3)),
                           (1, 5, 79), product(range(-2, 3), repeat=3)):
        b = (0, 0, t)
        y = (R, 0, 0)
        check(minus(cross(b, plus(x, y)), cross(b, y)) == cross(b, x), t, R, x)
        def twice_scalar(z):
            return dot(z, z) - dot(cross(b, z), cross(b, z))
        sec = twice_scalar(plus(x, y)) + twice_scalar(minus(x, y)) - 2*twice_scalar(x)
        check(sec == 2*R*R*(1-t*t) and ((sec < 0) == (abs(t) > 1)), t, R, x)
        shifts += 1
    # Formula (35) must also hold for extrapolations outside [0,1].
    splits = 0
    for C, l, t, s in product(((1, -2, 3), (3, 0, -1), ZERO),
                               ((2, 3, 0), (-1, 0, 3), (0, 1, -2)),
                               (Q(-3, 5), Q(1, 7), Q(5, 4)), (Q(-2), Q(0), Q(1, 3), Q(1), Q(4))):
        def scalar(r):
            A = plus(C, mul(r, l))
            return 7 - Q(1, 2)*dot(A, A)
        alt = (1-s)*scalar(0) + s*scalar(t) + s*(1-s)*t*t*dot(l, l)/2
        check(alt == scalar(s*t), C, l, t, s)
        splits += 1
    print("PASS  translated trials", shifts, "distributional interpolation identities", splits)


def torque():
    sites = ((1, 0, 0), (0, 2, 0), (1, -1, 1), (2, 1, 3))
    weights = (Q(3, 5), Q(2), Q(1, 9), Q(1, 4))
    def response(b):
        result = ZERO
        for x, w in zip(sites, weights):
            result = plus(result, mul(w, cross(x, cross(b, x))))
        return result
    M = matrix_of(response)
    check(rank(M) == 3 and M == transpose(M), "moment matrix")
    for b in product(range(-3, 4), repeat=3):
        value = sum(w*(dot(x, x)*dot(b, b)-dot(x, b)**2) for w, x in zip(weights, sites))
        check(value == dot(b, response(b)), b)
        check((value > 0) == (b != ZERO), b)
    for row1, row2 in combinations(M, 2):
        kernel = cross(row1, row2)
        check(kernel != ZERO and dot(row1, kernel) == dot(row2, kernel) == 0,
              "two measurements")
    print("PASS  torque vectors 343, rank-three response and two-row kernels")


def main():
    spectral_and_cusp()
    masked_rank()
    endpoint_and_gauge()
    rotations()
    sectors()
    traps()
    translations_and_splittings()
    torque()
    print("PASS  finite regression checks only. The all-order arguments are analytic.")


if __name__ == "__main__":
    main()

