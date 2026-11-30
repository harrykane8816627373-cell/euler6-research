#!/usr/bin/env python3
"""Close the three leftover linked 2:1 fibres at all coordinate heights."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import prod
from time import perf_counter

from sympy import factorint

from audit_elliptic_residuals import pari
from search_conic_pencil import add_points
from search_seven_specializations import certify_primes
from verify_gaussian_six_linear import (RAMIFIED, certify_progression, eisenstein_seeds,
                                        linear_allocations, positive_controls)
from verify_k3_cubic_rank import cubic_rows


LAMBDAS = (Fraction(7, 8), Fraction(7, 2), Fraction(7))
K0 = 195
Q = Fraction(3, 4)
M = 4*6**4/Q**2
G = Fraction(256, 2401)
SUPPORT = (2, 3, 5, 7, 13)


def split_integer(n, p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v, n


def split(value, p):
    value = Fraction(value)
    v, n = split_integer(value.numerator, p)
    w, d = split_integer(value.denominator, p)
    return v-w, Fraction(n, d)


def residue(x, modulus):
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def cubic_label(unit, p):
    if p == 3:
        return unit**2 % 9
    if p % 3 == 1:
        return pow(unit, (p-1)//3, p)
    return 1


def t_local_classes(abc, p, depth):
    """Conservative cube classes of t admitting a local sixth power."""
    modulus = p**depth
    data = [split(c, p) for c in abc]
    crossings = [(data[j][0]-data[i][0])//(4*(j-i))
                 for i in range(3) for j in range(i+1, 3)]
    # The outer three m's on each side already have dominant margin >= depth.
    margin = (depth+3)//4+3
    lo, hi = min(crossings)-margin, max(crossings)+margin
    units = [(pow(u, 4, modulus), pow(pow(u, 4, modulus), -1, modulus), cubic_label(u, p))
             for u in range(1, modulus) if u % p]
    sixths = [{pow(u, 6, p**r) for u in range(1, p**r) if u % p} for r in range(depth+1)]
    keep = set()
    for m in range(lo, hi+1):
        es = [e+(4-4*j)*m for j, (e, _) in enumerate(data)]
        floor = min(es)
        a, b, c = [p**(e-floor)*residue(u, modulus) if e-floor < depth else 0
                   for e, (_, u) in zip(es, data)]
        for fourth, inverse, label in units:
            value = (a*fourth+b+c*inverse) % modulus
            if not value:
                keep.add((m % 3, label))
                continue
            e, u = split_integer(value, p)
            if (e+floor) % 6 == 0 and u in sixths[depth-e]:
                keep.add((m % 3, label))
    return keep


def allowed_t_classes(c):
    abc = (Q**2, c-2*Q**2*K0*K0, Q**2*K0**4)
    classes = [prod(p**e for p, e in zip(SUPPORT, es)) for es in product(range(3), repeat=len(SUPPORT))]
    counts = [len(classes)]
    for p, depth in ((2, 8), (3, 6), (5, 3), (7, 3)):
        allowed = t_local_classes(abc, p, depth)
        next_classes = []
        for a in classes:
            e, u = split(a, p)
            if (e % 3, cubic_label(residue(u, p**depth), p)) in allowed:
                next_classes.append(a)
        classes = next_classes
        counts.append(len(classes))
    return counts, sorted(classes)


def good_local_labels(c, H, D, p):
    """The rational 3-descent class of y-4D, including both pole charts."""
    assert p % 3 == 1 and (6*K0*D*c.denominator) % p
    q, c_p, H_p, m = [residue(v, p) for v in (Q, c, H, M)]
    k = K0 % p
    def char(value):
        assert value % p
        return pow(value, (p-1)//3, p)

    # v_p(h)<0: the image reduces to one of the two 3-torsion points.
    keep = {char(D), pow(char(D), -1, p)}
    # v_p(h)>0: W^3 reduces to one of two nonzero constants.
    small = 96**3*q*k*k*pow(36, -1, p) % p
    keep.update(char(D*(m*H_p+sign*small)) for sign in (-1, 1))
    z_cubes = {}
    for z in range(p):
        z_cubes.setdefault(pow(z, 6, p), set()).add(pow(z, 3, p))
    for h6 in {pow(h, 6, p) for h in range(1, p)}:
        t2 = 36*h6 % p
        rhs = (c_p+q*q*(t2-k*k*pow(t2, -1, p))**2) % p
        Y = m*(2*t2*t2+H_p)
        for z3 in z_cubes.get(rhs, ()):
            keep.add(char(D*(Y-96**3*z3*h6)))
    return keep


def cubic_classes(gp, lam, factors, D, c, H):
    certify_primes(factors, gp)
    M3, _, n, _ = cubic_rows(factors)
    primes = sorted(factors)
    values = [prod(p**e for p, e in zip(primes, es)) for es in product((1, 2), repeat=n)
              if all(sum(a*b for a, b in zip(es, row)) % 3 == 0 for row in M3)]
    counts = [len(values)]
    for p in {LAMBDAS[0]: (43,), LAMBDAS[1]: (), LAMBDAS[2]: (61,)}[lam]:
        labels = good_local_labels(c, H, D, p)
        values = [v for v in values if pow(v, (p-1)//3, p) in labels]
        counts.append(len(values))
    assert set(values) == {D, D*D}
    return counts


def certify_twist(gp, D):
    body = f"""default(factor_proven,1);
n={D}; E=ellinit([0,-3*n,0,3*n*n,0]); r=ellrank(E,0); T=elltors(E);
print([r[1],r[2],T[1],T[3]]);quit(0);
"""
    assert json.loads(pari(gp, body, stack=128000000)) == [0, 0, 2, [[0, 0]]]


def controls():
    positive_controls()
    h, z = Fraction(1, 5), Fraction(2, 3)
    t = 6*h**3
    c = z**6-Q**2*(t*t-K0*K0/(t*t))**2
    H = c/Q**2-2*K0*K0
    Y, W = M*(2*t**4+H), 96*z*h*h
    assert Y*Y-W**6 == M*M*(H*H-4*K0**4)
    abc = (Q**2, c-2*Q**2*K0*K0, Q**2*K0**4)
    for p, depth in ((2, 8), (3, 6), (5, 3), (7, 3)):
        e, u = split(t, p)
        assert (e % 3, cubic_label(residue(u, p**depth), p)) in t_local_classes(abc, p, depth)
    # X=3, w=2 on the final genus-four model D=37.
    u, v, D, W = -8, -6, 37, Fraction(3, 2)
    S = (Fraction(u*v), Fraction(u**3+v**3, 2))
    P = add_points((0, 0, 16*D*D), S, (Fraction(0), Fraction(4*D)))
    assert v**3-u**3 == 8*D and P[0] == 4*D/W**2
    w, X = abs(v/(2*W)), Fraction(-v, 2)
    assert (X, w) == (3, 2) and X**3 == w**6-D
    xi, eta = D*(1-X/w**2), Fraction(D*D)/w**3
    assert eta**2 == xi*(xi**2-3*D*xi+3*D**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    args = parser.parse_args()
    start = perf_counter()
    controls()
    for lam in LAMBDAS:
        c = 27*65**2-Fraction(9986)/lam**6
        counts, shapes = allowed_t_classes(c)
        assert shapes == [6, 260] and K0*Fraction(1, 6)/260 == Fraction(1, 2)**3
        H = c/Q**2-2*K0*K0
        D = M*M*(H*H-4*K0**4)/(4*G**3)
        assert D > 1 and D.denominator == 1 and D.numerator % 6 in (1, 5)
        D = D.numerator
        factors = {int(p): int(e) for p, e in factorint(D).items()}
        assert all(e == 1 for e in factors.values()) and prod(factors) == D
        assert G == Fraction(16, 49)**2
        classes = cubic_classes(args.gp, lam, factors, D, c, H)
        print(f"lambda={lam}: t classes {counts} -> {shapes}; D={D}; 3-descent counts={classes}")
        if lam != 7:
            certify_twist(args.gp, D)
            print("  Genus-four elliptic twist rank zero with torsion order two.")
        else:
            seed_counts, seeds = eisenstein_seeds(D, factors)
            support_counts, linear = linear_allocations(D, factors)
            assert seeds == [RAMIFIED] and linear == {(1, 864*D, 1, 1, 2, 1)}
            assert (support_counts, linear) == linear_allocations(D, factors, fast=False)
            certify_progression(args.gp)
            print(f"  Eisenstein seeds={seed_counts}, linear allocations={support_counts}; rank-zero progression.")
    print(f"All three fibres excluded; {perf_counter()-start:.3f} s.")


if __name__ == "__main__":
    main()
