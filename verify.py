#!/usr/bin/env python3
"""Isolated rational regressions for the accompanying manuscript. No network or auxiliary files.

These are finite algebraic tests, not a certificate for PDE estimates, capacity,
existence of transport, differentiability, ground states or all angular modes.
"""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, gcd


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
    # independently of the triangular operator in (16).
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
    # A one-dimensional projection of the nonanalytic sections in (26).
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
    # Scalar collinear model of (23). Divide G only at positive inputs.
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
    # Independent pointwise minima versus (6), with ties and both signs of the occupied mode.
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
    # The scalar interpolation formula must also hold for extrapolations outside [0,1].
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


def norm2(u):
    return dot(u, u)


def det(a, b, c):
    return dot(a, cross(b, c))


axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
vectors = list(product(range(-1, 2), repeat=3))
Z, ONE, I = (0, 0), (1, 0), (0, 1)  # Gaussian rationals as pairs


def conj(x):
    return (x[0], -x[1])


def cm(x, y):
    return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def mm(A, B):
    return tuple(tuple(plus(cm(A[j][0], B[0][k]), cm(A[j][1], B[1][k]))
                       for k in range(2)) for j in range(2))


def sigma(v):
    x, y, z = v
    return (((z, 0), (x, -y)), ((x, y), (-z, 0)))


def rotate(z, v):
    return cm(z, v[:2]) + (v[2],)


def pauli():
    tests = 0
    for b in product(range(-2, 3), repeat=3):
        c = (norm2(b), 0)
        check(mm(sigma(b), sigma(b)) == ((c, Z), (Z, c)), b)
    # e^(it sigma_z) acts by angle -2t on a conjugated field.
    for j in range(-5, 6):
        u = Q(j, 3)
        z = (Q(1-u*u, 1+u*u), Q(2*u, 1+u*u))
        check(norm2(z) == 1)
        W = ((z, Z), (Z, conj(z)))
        Wi = ((conj(z), Z), (Z, z))
        for Bc, d in product(vectors, ((1, -2, 0), (0, 0, 0), (-3, 1, 0))):
            original = plus(rotate(z, Bc), mul(2, d))
            pulled = mm(mm(W, sigma(original)), Wi)
            expected = plus(rotate(conj(z), Bc), mul(2, rotate(cm(conj(z), conj(z)), d)))
            check(pulled == sigma(expected), Bc, d, z)
            harmonic = plus(cm(z, conj(Bc[:2])), mul(2, cm(cm(z, z), conj(d[:2]))))
            check(pulled[0][1] == harmonic, pulled, harmonic)
            tests += 1
    rotations = {tuple(mul(s, v) for s, v in zip(signs, perm))
                 for perm in permutations(axes) for signs in product((-1, 1), repeat=3)
                 if det(*perm) * signs[0] * signs[1] * signs[2] == 1}
    check(len(rotations) == 24)
    # The four diagonal rotations average to zero. Pair sums give 2 E_ab.
    diag = [r for r in rotations if all(abs(r[i][i]) == 1 for i in range(3))]
    check(len(diag) == 4 and all(sum(r[i][j] for r in diag) == 0
                                  for i, j in product(range(3), repeat=2)))
    pair_sums = {tuple(plus(u, v) for u, v in zip(a, b))
                 for a, b in combinations(rotations, 2)}
    for i, j in product(range(3), repeat=2):
        unit = tuple(mul(2 if i == k else 0, axes[j]) for k in range(3))
        check(unit in pair_sums, i, j)
    print("PASS field squares 125, conjugations and harmonics", tests,
          "rotation matrix units 9")


# A spin string is a bit mask. Set bits refer to down spins.
def ladder(v, h, up):
    out = {}
    for state, c in v.items():
        for i, coeff in enumerate(h):
            bit = 1 << i
            if bool(state & bit) == up:
                a = coeff if up else conj(coeff)
                key = state ^ bit
                out[key] = plus(out.get(key, Z), cm(c, a))
    return {k: val for k, val in out.items() if val != Z}


def signed_weight(state, weights):
    return sum(x * (-1 if (state >> i) & 1 else 1) for i, x in enumerate(weights))


def integer_rank(rows):
    """Fraction-free row operations over the rationals."""
    pivots = {}
    for row in rows:
        r = list(row)
        for i, x in enumerate(r):
            if x == 0:
                continue
            if i not in pivots:
                pivots[i] = r
                break
            p = pivots[i]
            y = p[i]
            g = gcd(x, y)
            for j in range(i, len(r)):
                r[j] = (y // g)*r[j] - (x // g)*p[j]
    return len(pivots)


def spin_tests():
    comm = nil = kernels = twists = isolations = 0
    for n in range(2, 8):
        phase = (ONE, I, (-1, 0), (0, -1))
        for h in [tuple(mul(i % 3, phase[i % 4]) for i in range(n)),
                  tuple(phase[i % 4] for i in range(n)),
                  tuple((i+1, 1-i) for i in range(n))]:
            power = list(map(norm2, h))
            for s in range(1 << n):
                e = {s: ONE}
                x = e
                for _ in range(n+1):
                    x = ladder(x, h, True)
                check(not x, n, s)
                nil += 1
                for q in (1, 2, 3):
                    a = [mul(w**(q-1), z) for w, z in zip(power, h)]
                    left = ladder(ladder(e, h, False), a, True)
                    right = ladder(ladder(e, a, True), h, False)
                    value = signed_weight(s, [w**q for w in power])
                    for k in set(left) | set(right) | {s}:
                        check(minus(left.get(k, Z), right.get(k, Z)) ==
                              ((value, 0) if s == k else Z), h, s, k, q)
                    comm += 1
            # Explicit interpolation with zero constant term at each distinct H_i.
            for target in set(power) - {0}:
                def selector(x):
                    out = Q(x, target)
                    for w in set(power) - {0, target}:
                        out *= Q(x-w, target-w)
                    return out
                check(selector(0) == 0)
                check([selector(w) for w in power] == [int(w == target) for w in power])
                isolations += 1
        # Stack the real raising/lowering matrices. Their common nullity
        # for block weights 0,1,2 is 2^n0 times the two singlet dimensions.
        # This checks repeated, absent and singleton nonzero weights.
        for n0 in range(n+1):
            for n1 in range(n-n0+1):
                n2 = n - n0 - n1
                h = [Z]*n0 + [ONE]*n1 + [(2, 0)]*n2
                d = 1 << n
                rows = [[0]*d for _ in range(2*d)]
                for t in range(d):
                    for up in (True, False):
                        for r, z in ladder({t: ONE}, h, up).items():
                            rows[r + d*int(up)][t] = z[0]
                nullity = d - integer_rank(rows)

                def singlets(k):
                    return 0 if k % 2 else comb(k, k//2)//(1+k//2)

                check(nullity == (1 << n0)*singlets(n1)*singlets(n2), h, nullity)
                kernels += 1
    # A complex phase-twisted pair survives both ladders, but has zero
    # one-site Pauli expectations. Its survival forbids a bare kernel argument.
    for h0, h1 in product((ONE, I, (-1, 0), (0, -1), (Q(3, 5), Q(4, 5))), repeat=2):
        ket = {1: h1, 2: mul(-1, h0)}
        for up in (True, False):
            check(not ladder(ket, [h0, h1], up), h0, h1)
        for i in (0, 1):
            z = sum(norm2(c)*(-1 if k & (1 << i) else 1) for k, c in ket.items())
            check(z == 0 and all((k ^ (1 << i)) not in ket for k in ket))
        twists += 1
    print("PASS nilpotence columns", nil, "weighted commutators", comm,
          "interpolations", isolations, "joint nullities", kernels, "twisted pairs", twists)


def axes_and_energy():
    pairs = 0
    for u, v in product(vectors, repeat=2):
        w = cross(u, v)
        if not norm2(w):
            continue
        a, b = cross(u, w), cross(v, w)
        check(a == minus(mul(dot(u, v), u), mul(norm2(u), v)))
        check(b == minus(mul(norm2(v), u), mul(dot(u, v), v)))
        check(norm2(cross(mul(8-2, a), mul(8-2, b))) > 0)
        # [D_u,D_v] on each coordinate, and ordinary cross-product bracket.
        for x in axes:
            check(minus(cross(v, cross(u, x)), cross(u, cross(v, x))) == cross(x, w))
        pairs += 1
    trials = interpolation = 0
    for b, x, rho in product(vectors, vectors, (1, 3, 7)):
        a = cross(b, x)
        A = (2, 0, -1)
        jp = (1, -3, 4)
        m = (Q(1, 3), Q(-1, 4), Q(1, 8))
        dv = Q(norm2(A)-norm2(plus(A, a)), 2)
        j0 = plus(jp, mul(rho, A))
        j1 = plus(jp, mul(rho, plus(A, a)))
        e0 = rho*dv + dot(mul(2, b), m) + dot(a, j0) + Q(rho*norm2(a), 2)
        e1 = -rho*dv - dot(mul(2, b), m) - dot(a, j1) + Q(rho*norm2(a), 2)
        check(e0 + e1 == 0 and e0 == dot(b, plus(cross(x, jp), mul(2, m))))
        trials += 1
        if rho == 1:
            for s in (Q(-3, 2), Q(1, 5), Q(7, 3)):
                check(s*dv + s*(1-s)*norm2(a)/2 ==
                      Q(norm2(A)-norm2(plus(A, mul(s, a))), 2))
                interpolation += 1
    print("PASS doubled-axis bracket pairs", pairs, "crossed Zeeman energies", trials,
          "scalar splitting", interpolation)


def spin_curl_record():
    """Spin-curl identity on a periodic mode, without a ground-state claim.

    A is a cosine mode, chi and both magnetizations are sine modes.
    The velocities and transport currents are cosines. All terms have a
    common integral factor 1/2 that is omitted from both sides.
    """
    count = nonzero = 0
    rho = 4
    for k, A, m0 in product(vectors, vectors, axes):
        if not norm2(k):
            continue
        m1 = minus((1, 1, -1), m0)
        if norm2(m1) > 4:
            m1 = mul(-1, m0)
        grad = mul(-Q(dot(k, A), norm2(k)), k)
        a = plus(A, grad)
        B = mul(-1, cross(k, A))
        c0, c1 = cross(k, m0), cross(k, m1)
        j0 = cross(k, (2, -1, 1))
        j1 = plus(j0, plus(mul(rho, a), minus(c0, c1)))
        check(dot(k, j0) == dot(k, j1) == dot(k, a) == 0)
        check(dot(a, c0) == dot(B, m0) and dot(a, c1) == dot(B, m1))
        check(minus(plus(j1, c1), plus(j0, c0)) == mul(rho, a))
        without_spin = dot(a, minus(j0, j1)) + rho*norm2(a)
        check(without_spin + dot(B, minus(m0, m1)) == 0)
        count += 1
        nonzero += int(without_spin != 0)
    check(nonzero > 0)
    print("PASS Pauli curl mode comparisons", count, "nonzero spin corrections", nonzero)


def trap_constants():
    # pi/4 = atan(1/2) + atan(1/3), via the tangent addition formula.
    def pi_sum(k):
        return 4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                     for j in range(k) for d in (2, 3))
    check(Q(31, 10) < pi_sum(6) < pi_sum(7) and pi_sum(7)**2 < 10)
    check((10/Q(19, 5)**2 - Q(3, 4) + Q(1, 100))/2 < -Q(1, 50))
    ext = Q(3, 2)
    check(Q(31, 10)**2/(2+ext)**2 > Q(3, 4))
    extension_cost = 1/ext - Q(3, 4)*ext/3
    # Integral of (1-s/2)^2 on [0,2] and of 4*(1/2)^2 on [0,2].
    trace_dual = 2-2+Q(2, 3)+2
    check(extension_cost == Q(7, 24) < 1/trace_dual == Q(3, 8))
    check(Q(1, 50)-Q(1, 2*2**12) > Q(1, 64))
    check(4**3 > 4*2+10 and 4*(4*2+10) > 4*3+10)
    check(Q(1, 2**(4*(2+4))) < Q(1, 100))
    cases = 0
    for n in range(2, 201):
        M = (n+1)//2
        centers = [-n-6-10*(M-j) for j in range(1, M+1)]
        check(centers[-1]+2 == -n-4)
        for u, v in zip(centers, centers[1:]):
            check(v-2 == u+8 and u+4 < v-4)
        check(2**(-2*(centers[-1]+2))//64 > 4*n+10)
        check(Q(comb(n, 2)*2, 100*n*(n-1)) == Q(1, 100))
        check(4*n+10-1-Q(1, 100)-n > 1+Q(2, 100))
        for q in range(2, 81):
            eps = Q(1, 100*n)
            check(q*q-1-2*eps*q >= (q-1)**2)
            cases += 1
    # Cylindrical gauge C = epsilon*(-y,x,0)/(1+x^2+y^2).
    # Cross derivatives computed separately for its curl.
    for x, y in product(range(-6, 7), repeat=2):
        D = 1+x*x+y*y
        dxCy = Q(1, D) - Q(2*x*x, D*D)
        dyCx = -Q(1, D) + Q(2*y*y, D*D)
        check(dxCy-dyCx == Q(2, D*D))
    print("PASS trap inequalities, buffers and tail constants, angular costs", cases,
          "cylindrical curls 169")


def determinant_dp(n, cutoff):
    """Least determinant cost by joint sector in a finite worst-cost comparison.

    This uses the extremal allowed gap and costs, not numerical spectra.
    """
    M = (n+1)//2
    gap = 4*n + 10
    orbitals = [(0, -gap*j) for j in range(M, 0, -1)]
    orbitals += [(0, 0), (0, 1)]
    orbitals += [(k, abs(k)-1) for k in range(-cutoff, cutoff+1) if k]
    levels = [(q, z, e) for q, e in orbitals for z in (-1, 1)]
    E = sum(sorted(e for q, z, e in levels)[:n])
    dp = [{} for _ in range(n+1)]
    dp[0] = {(0, 0): 0}
    for q, z, energy in levels:
        for size in range(n, 0, -1):
            dest = dp[size]
            for (L, Zs), cost in dp[size-1].items():
                sector = (L+q, Zs+z)
                cand = cost+energy
                if sector not in dest or dest[sector] > cand:
                    dest[sector] = cand
    if n <= 4:
        brute = {}
        for det_states in combinations(levels, n):
            L, Zs, cost = map(sum, zip(*det_states))
            brute[L, Zs] = min(brute.get((L, Zs), cost), cost)
        check(brute == dp[n], n)
    p = n % 2
    check({key for key, value in dp[n].items() if value == E} == {(0, p), (0, -p)})
    count = 0
    for (L, Zs), cost in dp[n].items():
        if L == 0 and abs(Zs) == p:
            continue
        check(cost >= E+gap-1+abs(L), n, L, Zs, cost-E)
        for t in (-1, 1):
            check(cost-Q(1, 100)+t*(L+Zs) > E+Q(2, 100)+1)
        count += 1
    return count


def interval(bottom, ell):
    E = bottom[ell]
    lo = max(Q(E-e, k-ell) for k, e in bottom.items() if k > ell)
    hi = min(Q(E-e, k-ell) for k, e in bottom.items() if k < ell)
    return lo, hi


def endpoints():
    count = sum(determinant_dp(n, 5) for n in range(2, 17))
    tests = slopes = 0
    for n in range(2, 12):
        for ell in range(-3, 4):
            # Synthetic asymmetric mode arrays including ties.
            a = {k: Q((k-ell)**2*(1+((n+k) % 5)), n) for k in range(-9, 10)}
            if n % 2:
                a[ell+(1 if n % 4 == 1 else -1)] = 0
            lo, hi = interval(a, ell)
            for t in [lo, hi, lo-Q(1, 100), hi+Q(1, 100), (lo+hi)/2] + [
                    Q(j, 5) for j in range(-12, 13)]:
                check((lo <= t <= hi) ==
                      (min(v+t*k for k, v in a.items()) == a[ell]+t*ell))
                tests += 1
    for a, b in product(range(-10, 21), repeat=2):
        energy_minus, energy_plus = Q(a, 1000), Q(b, 1000)
        tc = (energy_minus-energy_plus)/2
        check(abs(tc) <= Q(3, 200))
        for t in [tc, -1, 1, tc-Q(1, 100), tc+Q(1, 100)]:
            check((energy_minus-t <= energy_plus+t) == (tc <= t))
            check((energy_minus-t == energy_plus+t) == (tc == t))
    # An endpoint invisible in every fixed finite list of sectors.
    for H in range(1, 201):
        lo, hi = interval({k: abs(k)+int(k != 0) for k in range(-H, H+1)}, 0)
        check(hi == 1+Q(1, H) and lo == -hi)
        slopes += 1
    # Galilean translation cancels the constant vector potential.
    translations = 0
    for b, x, p in product(vectors, vectors, axes):
        if norm2(b) < 2:
            continue
        y = cross(b, p)
        if not norm2(y):
            continue
        check(norm2(cross(b, y)) == norm2(y)*norm2(b))
        check(plus(minus(p, cross(b, y)), cross(b, plus(x, y))) == plus(p, cross(b, x)))
        check(norm2(y)-norm2(cross(b, y)) < 0)
        translations += 1
    print("PASS signed determinant sectors", count, "interval comparisons", tests,
          "spin crossings 961, tail arrays", slopes, "translations", translations)


def measurements():
    # Parametrize x=2v/(1-|v|^2), so G(x)=2v/(1+|v|^2) exactly.
    def point(v):
        x = mul(Q(2, 1-norm2(v)), v)
        G = mul(Q(2, 1+norm2(v)), v)
        check(mul(Q(1+norm2(v), 1-norm2(v)), G) == x)
        check((1+norm2(x))*norm2(G) == norm2(x))
        return x, G
    pts = [point(mul(Q(1, 4), v)) for v in vectors]
    monotone = 0
    for (x, gx), (y, gy) in combinations(pts, 2):
        delta = minus(x, y)
        for a in axes:
            b = cross(a, delta)
            if not norm2(b):
                continue
            # The two points lie opposite each other on a shifted circle.
            o = plus(mul(Q(1, 2), plus(x, y)), mul(3, b))
            jx, jy = cross(b, minus(x, o)), cross(b, minus(y, o))
            check(plus(jx, jy) == (0, 0, 0))
            response = plus(cross(gx, jx), cross(gy, jy))
            expected = Q(norm2(b), 2)*dot(delta, minus(gx, gy))
            check(dot(b, response) == expected > 0)
            monotone += 1

    # Four equal probes on a nonplanar support, tested about varied centers.
    support = [(0, 0, 0), (2, 1, 3), (1, -1, -3), (-2, 0, 1)]
    check(det(*support[1:]) != 0)
    kernels = 0
    for o in vectors:
        def flux(b):
            ans = (0, 0, 0)
            for x in support:
                r = minus(x, o)
                ans = plus(ans, cross(r, cross(b, r)))
            return ans
        rows = [flux(u) for u in axes]
        check(det(*rows) > 0)
        for u, v in combinations(vectors, 2):
            if norm2(cross(u, v)) == 0:
                continue
            b = cross(flux(u), flux(v))
            Fb = flux(b)
            check(dot(u, Fb) == dot(v, Fb) == 0 and dot(b, Fb) > 0)
            kernels += 1
    print("PASS bounded-weight half-turn tests", monotone,
          "localized matrices 27, two-probe kernels", kernels)


def main():
    spectral_and_cusp()
    masked_rank()
    endpoint_and_gauge()
    rotations()
    sectors()
    traps()
    translations_and_splittings()
    torque()
    pauli()
    spin_tests()
    axes_and_energy()
    spin_curl_record()
    trap_constants()
    endpoints()
    measurements()
    print("PASS exact finite checks only. Continuation, transport and all-mode bounds are analytic.")


if __name__ == "__main__":
    main()
