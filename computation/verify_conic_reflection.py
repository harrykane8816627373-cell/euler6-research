"""Finite and Taylor certificates for geometry/conic_reflection.md (exact)."""
from itertools import combinations_with_replacement, product
from math import comb
from sympy import I, Integer, Matrix, expand, hessian, symbols, zeros


def harmonics(a, b, c):
    # Positive coefficients of (a + bz + c/z)^6, divided by small integers.
    return [expand(sum(comb(6, n+2*k)*comb(n+2*k, k)*a**(6-n-2*k)
                       * b**(n+k)*c**k for k in range((6-n)//2+1)) / Integer(divisor))
            for n, divisor in enumerate((6, 15, 1, 3, 6, 1), 1)]


def mod3(z):
    return tuple(int(q % 3) for q in z.as_real_imag())


def check_leading_terms():
    # S: normalize the leading b up to sign. D: normalize the leading a to 1.
    shallow = [(a, b) for a in (0, 1, -1) for b in (1, I, 1+I, 1-I)]
    deep = [(1, x+I*y) for x, y in product(range(-1, 2), repeat=2) if x or y]
    for kind, terms in (("D", deep), ("S", shallow)):
        rows = [harmonics(a, b, b.conjugate() if kind == "S" else 0)
                for a, b in terms]

        def solutions(k, ns):
            return [tuple(terms[j] for j in t)
                    for t in combinations_with_replacement(range(len(rows)), k)
                    if all(mod3(sum(rows[j][n-1] for j in t)) == (0, 0) for n in ns)]

        assert not solutions(2, (4, 5, 6))
        if kind == "D":
            assert not solutions(2, (2, 3))
            assert [solutions(k, (2, 3, 4, 5)) for k in range(1, 5)] == [
                [], [], [(t, t, t) for t in deep], []]
        else:
            good = solutions(4, (2, 3, 4, 5, 6))
            assert good == [((1, 1+I), (1, 1-I), (-1, 1+I), (-1, 1-I))]
            print("Shallow solution up to signs and permutations:", good[0])

    # Check the Teichmuller sixth powers independently modulo 9.
    assert {tuple(int(u % 9) for u in expand((x+I*y)**6).as_real_imag())
            for x, y in product(range(9), repeat=2) if x % 3 or y % 3} == {
                (1, 0), (8, 0), (0, 1), (0, 8)}


def check_taylor():
    a, x, y = variables = symbols("a x y", real=True)
    e = 1+I
    b = e*(x+I*y)
    hs = harmonics(a, b, b.conjugate())
    polys = Matrix([q for n, h in enumerate(hs, 1)
                    for q in expand(h/e**n/(3 if n in (3, 6) else 1)).as_real_imag()])
    # Check that all first derivatives have integral coefficients.
    jac = polys.jacobian(variables)
    assert all(t.as_poly(*variables, domain='ZZ') is not None for t in jac)
    points = [{a: 1, x: u, y: v} for u, v in [(1, 0), (-1, 0), (0, 1), (0, -1)]]
    linear = Matrix.hstack(*(jac.subs(p) for p in points))
    # Columns are (pair 0 or 1, variable 0..2, relative sign).
    def columns(*specs):
        out = zeros(12, len(specs))
        for j, (pair, var, sign) in enumerate(specs):
            k = 6*pair + var
            out[k, j], out[k+3, j] = 1, sign
        return out

    bx = columns((0, 0, -1), (0, 1, 1), (1, 1, 1))
    by = columns((0, 2, 1), (1, 0, -1), (1, 2, 1))
    bw = columns((1, 1, -1))
    mx = (linear*bx)[[0, 4, 8], :] % 3
    my = (linear*by)[[1, 5, 9], :] % 3
    mw = (linear*bw)[[3, 7, 11], :] % 3
    assert mx == Matrix([[0, 0, 2], [2, 0, 2], [2, 1, 1]])
    assert my == Matrix([[2, 0, 0], [1, 1, 0], [1, 2, 1]])
    assert mw == Matrix([1, 0, 1])
    vx, vy = Matrix([2, 1, 1]), Matrix([1, 2, 1])
    for mat, v in ((mx, vx), (my, vy)):
        assert (mat*v) % 3 == Matrix([2, 0, 0]) and mat[1:, :2].det() % 3
    mixed_matrix = zeros(3, 3)
    for j, point in enumerate(points):
        sl = slice(3*j, 3*j+3)
        h = hessian(polys[11]-polys[3], variables).subs(point)
        mixed_matrix += bx[sl, :].T * h * by[sl, :]
    assert mixed_matrix % 3 == Matrix([[1, 0, 0], [2, 0, 0], [0, 1, 2]])
    mixed = (vx.T * mixed_matrix * vy)[0]
    assert mixed % 3 == 2
    print("X, Y, XY matrices:", mx, my, mw)
    print("Mixed coefficient (Im H6/3 - Im H2) mod 3:", mixed % 3)


if __name__ == "__main__":
    assert __debug__
    check_leading_terms()
    check_taylor()
