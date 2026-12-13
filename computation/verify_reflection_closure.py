"""Exact certificates for the Hankel obstruction and its two elliptic curves.

Run with assertions enabled. No number field or elliptic rank oracle is used.
See geometry/reflection_closure.md for the descent and all boundary cases.
"""
from itertools import product
from math import gcd
import sympy as s


def verify_determinants():
    a, b, C, E, t, z, u = s.symbols("a b C E t z u")
    poly = s.Poly(z - 2*sum(s.binomial(6, 2*i)*(a+b*t)**(6-2*i)*(C-E*t*t)**i
                            for i in range(4)), t)
    H = s.Matrix(4, 4, lambda i, j: poly.nth(i+j)/s.binomial(6, i+j))
    L = H[1:, 1:].det(method="berkowitz")
    cubic = 70*u**3 + 85*u**2 + 20*u + 1
    D = -(10*u+1)*cubic
    assert s.Poly(cubic, u, modulus=3).is_irreducible
    expected = z*L - 256*(C*E)**6 * D.subs(u, a*a/C-b*b/E)/625
    assert s.cancel(H.det(method="berkowitz") - expected) == 0
    L0 = s.cancel(L.subs(a**2, C*(b**2/E-s.Rational(1, 10))))
    assert s.expand(125*L0 - 352*C**3*E**3*b**2*(E-11*b**2)**2) == 0
    assert s.expand(H[3, 3].subs(E, 11*b*b) + 640*b**6) == 0
    assert H.subs({C: -10*a*a, b: 0}) == s.Matrix([
        [z-702*a**6, 0, 2*E*a**4, 0], [0, 2*E*a**4, 0, 2*E**2*a*a],
        [2*E*a**4, 0, 2*E**2*a*a, 0], [0, 2*E**2*a*a, 0, 2*E**3]])
    # Full rank and singular directions, including a constant and a zero intercept.
    for pairs in (((0, 1), (1, 2), (3, -2)), ((1, 0), (1, 1), (1, -1))):
        V = s.Matrix([[r**(3-i)*v**i for r, v in pairs] for i in (1, 2, 3)])
        h = s.Matrix(3, 3, lambda i, j: sum(r**(4-i-j)*v**(2+i+j) for r, v in pairs))
        assert h.det() == V.det()**2
        assert (h.det() != 0) == (pairs[0][0] == 0)
    X = 22/(10*u+1)-17
    assert s.cancel(220**2*D/(10*u+1)**4 - (X**3-2275*X-37150)) == 0
    assert D.subs(u, -s.Rational(1, 10)) == 0
    assert D.subs(u, -s.Rational(1, 4)) == s.Rational(21, 64)
    print("Hankel expansion, both degenerate cases and quartic map verified")


# O = Z + Z*r + Z*w, w=(r^2-15)/2. Triples are in that order.
ONE = (1, 0, 0)
R = (0, 1, 0)
W = (0, 0, 1)
THETA = (1, 4, -7)
EPS = (-14, -3, -2)
ETA = (138, 41, 18)
PI = (54, 1, -10)


def mul(u, v):
    a, b, c = u
    d, e, f = v
    return (a*d+15*b*e+4*(b*f+c*e)+32*c*f,
            a*e+b*d+4*(b*f+c*e+c*f),
            a*f+c*d+2*b*e+b*f+c*e-3*c*f)


def matrix(u):
    return s.Matrix([mul(u, v) for v in (ONE, R, W)])


def norm(u):
    return int(matrix(u).det())


def reduce_at(u, x, y, p):
    return (u[0]+x*u[1]+y*u[2]) % p


def places(p):
    # All ring maps O -> F_p.
    return {(x, y) for x, y in product(range(p), repeat=2)
            if (x*x-15-2*y) % p == (x*y-4-4*x-y) % p == (y*y-32-4*x+3*y) % p == 0}


def verify_field():
    x = s.Symbol("x")
    g = x**3-x**2-23*x+7
    f = x**3-2275*x-37150
    assert s.Poly(g, x, modulus=3).is_irreducible
    ends = [s.Rational(j, 100) for j in (-449, -448, 30, 31, 517, 518)]
    assert [s.sign(g.subs(x, k)) for k in ends] == [-1, 1, 1, -1, -1, 1]
    assert all((107+8*k-7*k*k)/2 < -34 for k in ends[:2])
    assert all((107+8*k-7*k*k)/2 > -20 for k in ends[2:])
    basis = [1, x, (x*x-15)/2]
    for i, j in product(range(3), repeat=2):
        w = mul(tuple(s.eye(3).row(i)), tuple(s.eye(3).row(j)))
        assert s.rem(basis[i]*basis[j]-sum(v*c for v, c in zip(basis, w)), g, x) == 0
    assert matrix(THETA).charpoly(x).as_expr() == f
    assert s.discriminant(g, x) == 4*12700
    assert s.discriminant(f, x) == 880**2*12700
    assert s.factorint(12700) == {2: 2, 5: 2, 127: 1}
    # Exclude integral elements in p^{-1}O outside O.
    for p in (2, 5):
        for v in product(range(p), repeat=3):
            if any(v):
                coeffs = matrix(v).charpoly().all_coeffs()[1:]
                assert any(c % p**i for i, c in enumerate(coeffs, 1))
    # Minkowski's bound 2 sqrt(12700)/9 is between 25 and 26.
    assert 25**2*81 < 4*12700 < 26**2*81
    generators = {2: [(75, 23, 11), (-7, -2, -1)], 5: [(-13, -4, -2)],
                  7: [(14, -5, 2), (0, -1, 0), (9, 2, 0)],
                  11: [(82, 25, 12)], 19: [(4, 1, 0)]}
    for p in s.primerange(2, 26):
        roots = places(p)
        gens = generators.get(p, [])
        assert len(gens) == len(roots)
        for gen in gens:
            assert abs(norm(gen)) == p
        for r, w in roots:
            assert sum(reduce_at(gen, r, w, p) == 0 for gen in gens) == 1
    assert {reduce_at(THETA, r, w, 2) for r, w in places(2)} == {0, 1}
    assert places(11) == {(3, 8)}
    assert reduce_at(THETA, 3, 8, 11) == 1
    assert norm(PI) == 121 and reduce_at(PI, 3, 8, 11) != 0
    assert norm(EPS) == norm(ETA) == 1
    print("Maximal order, class number one and descent representatives verified")


def residues(delta, q):
    """Project delta*(a+b*r+c*w)^2=m-n^2*theta, with primitive (m,n)."""
    squares = {n*n % q for n in range(q)}
    out = set()
    for v in product(range(q), repeat=3):
        k, l, h = mul(delta, mul(v, v))
        n2 = ((l+h)*pow(3, -1, q)) % q
        m = (k+n2) % q
        if ((l+4*n2) % q == (h-7*n2) % q == 0 and n2 in squares
                and gcd(m, n2, q) == 1):
            out.add((m, n2))
    return out


def card(a, b, p):
    return 1+sum((y*y-x**3-a*x-b) % p == 0 for x, y in product(range(p), repeat=2))


def verify_local():
    counts = []
    for i in range(8):
        delta = ONE
        for bit, factor in enumerate((EPS, ETA, PI)):
            if i & (1 << bit):
                delta = mul(delta, factor)
        counts.append([len(residues(delta, q)) for q in (8, 11)])
    assert counts == [[2, 35], [0, 35], [0, 35], [2, 35],
                      [0, 0], [2, 0], [2, 0], [0, 0]]
    # infinity, and a non-unit denominator at 2
    assert residues(ONE, 8) == {(1, 0), (2, 1)}
    assert (1, 4) in residues(mul(ETA, PI), 8)
    assert card(-2275, -37150, 3) == 1
    assert card(-2275, -37150, 7) == 4
    assert card(-2275, -37150, 17) == 23
    assert [(p+1)**2-(p+1-card(-2275, -37150, p))**2
            for p in (3, 7, 17)] == [7, 48, 299]
    assert [card(0, -52272, p) for p in (5, 7)] == [6, 3]
    assert -27*44**2 == -52272 == -3*132**2
    assert 59**3 < 4*52272 < 60**3
    assert all((x*x+3) % 11 for x in range(11)) and 120 % 9 != 0
    r, t = s.symbols("r t")
    assert s.expand(396**2*(r-t)**2*(r+t)-132**3+52272*(r+t)**3
                    - 4*52272*(r**3+t**3-11)) == 0
    print("Local counts mod 8 and 11:", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    verify_determinants()
    verify_field()
    verify_local()
