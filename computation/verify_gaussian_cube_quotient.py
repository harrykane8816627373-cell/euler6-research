#!/usr/bin/env python3
"""Certify the genus-three cube quotient of the Gaussian linked-ratio curves."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from subprocess import CalledProcessError, TimeoutExpired
from time import perf_counter

from sympy import factorint, integer_nthroot

from audit_elliptic_residuals import pari
from search_conic_pencil import square_root
from search_elliptic_quadruples import certify_candidate
from search_gaussian_linked_norm import model
from search_seven_specializations import certify_primes
from verify_gaussian_right_formal import unit_data


PREVIOUSLY_UNDECIDED = ((2,1),(4,1),(5,1),(7,2),(7,4),(7,5),(8,1),(8,5),(9,1),(10,1),(10,9))


def quotient_models(k, C, G):
    return [[-k,9*C],[k,9*C],[-4*C-G,4*C*G]]


def quotient_point(T, w, k, C, G):
    f,a = (T+k/T)/2,(T-k/T)/2
    y,U = f*a/3,(f*f+a*a)/3
    assert w*w == C+y*y and U*U == 4*w*w-G
    points = [(f*f,3*f*w),(a*a,3*a*w),(4*w*w,4*w*y*U)]
    for (x,z),(A,B) in zip(points,quotient_models(k,C,G)):
        assert z*z == x*(x*x+A*x+B)
    return points


def joint_inverse(P, k, C, G):
    x,y = P
    if not y:
        return None
    w = square_root(x/4)
    v = square_root((x-4*C)/4)
    U = square_root(x-G)
    if None in (w,v,U):
        return None
    T = square_root(3*U+6*v)
    if T is None:
        return None
    assert quotient_point(T,w,k,C,G)[2][0] == x
    return T,w


def rank_rows(gp, pairs):
    models = [quotient_models(*model(i,j)) for i,j in pairs]
    program = """default(factor_proven,1);setrand(1);
rankpair(v)={my(E=ellinit([0,v[1],0,v[2],0]),r=ellrank(E,1),t=elltors(E));[r[1],r[2],r[3],t[1]]};
dualrank(A,B)={my(r=rankpair([-2*A,A^2-4*B]));r[1..2]};
probe(V)={my(C4=4*V[1][2]/9,G=-V[3][1]-C4,R=[0,C4,G],Q=apply(rankpair,V));
 [Q,vector(3,i,my(r=R[i]);dualrank(3*r-C4-G,prod(j=1,3,if(i==j,1,r-R[j]))))]};
"""
    program += f"foreach({models},v,iferr(print(probe(v)),err,print(err);quit(1)));\nquit(0);\n"
    rows = [json.loads(line) for line in pari(gp,program).splitlines()]
    assert len(rows) == len(pairs)
    return rows


def cube_classes_from_k(gp, i, j):
    d = i**6+j**6
    factors = {int(p):e for p,e in factorint(d).items()}
    assert prod(p**e for p,e in factors.items()) == d
    certify_primes(factors,gp)
    # Fix the chart v_2(T) < v_2(k)/2 by T -> k/T, which only changes the sign of a.
    rows = []
    for p,e in sorted(factors.items()):
        if p<=3:
            continue
        interior = pow(-24,(p-1)//gcd(6,p-1),p) == 1
        allowed = {0,e%3}
        if interior and e>1:
            allowed.update(t%3 for t in range(1,e))
        rows.append((p,e,sorted(allowed)))
    classes = [2*3**e3*prod(p**e for (p,_,_),e in zip(rows,exponents))
               for e3 in (1,2) for exponents in product(*(opts for _,_,opts in rows))]
    return classes,rows


def local_cube(value, p):
    e,unit = unit_data(Fraction(value),p,9 if p==3 else p)
    if e%3:
        return False
    return unit in (1,8) if p==3 else pow(unit,(p-1)//gcd(3,p-1),p)==1


def possible_cube_class(delta, k, C, p):
    inverse = Fraction(k,delta)
    if local_cube(Fraction(delta*delta,12),p) or local_cube(inverse*inverse/12,p):
        return True
    if p==3:
        return False  # The valuation argument has already forced one leading chart.

    e,_ = unit_data(Fraction(delta),p,p)
    m,_ = unit_data(Fraction(k),p,p)
    sixths = {pow(t,6,p) for t in range(p)}
    if (-24)%p in sixths and any((e-l)%3 == 0 for l in range(1,m)):
        return True

    cubes = {pow(t,3,p) for t in range(1,p)}
    inv144 = pow(144,-1,p)
    for chart in (Fraction(delta),inverse):
        v,u = unit_data(chart,p,p)
        if v%3:
            continue
        for scale in cubes:
            T2 = (u*scale)**2%p
            res = (C+(T2-k*k*pow(T2,-1,p))**2*inv144)%p
            if res in sixths:
                return True
    return False


def bounded_points(gp, pairs, height):
    params = [[model(i,j)[0],model(i,j)[1]] for i,j in pairs]
    program = """x='x;
pack(q)=[numerator(q),denominator(q)];
points(K,C,h)=apply(P->apply(pack,P),hyperellratpoints(x^8+(144*C-2*K^2)*x^4+K^4,h));
"""
    program += f"foreach({params},v,iferr(print(points(v[1],v[2],{height})),err,print(err);quit(1)));\nquit(0);\n"
    rows = [json.loads(line) for line in pari(gp,program).splitlines()]
    assert len(rows) == len(pairs)
    return [[tuple(Fraction(*coord) for coord in point) for point in row] for row in rows]


def mordell_images(T, z, t, k, C, G):
    assert T == 18*t**3 and k%27 == 0
    d = k//27
    B = 144*C-2*k*k
    models = (4*C*G,1296*d*d*C*G)
    images = ((36*z*z*t**4,(2*T**4+B)/36),
              (9*d*d*z*z/t**4,d*(2*k**4/T**4+B)/2))
    for (x,y),b in zip(images,models):
        assert y*y == x**3+b
    # Multiply the two descent images in the basis (1, sqrt(C G)).
    _,v_plus = images[0]
    _,v_minus = images[1]
    assert (v_plus*v_minus+72*d*C*G,-36*d*v_plus-2*v_minus) == (
        4*d*z**6*B,-288*d*z**6)
    return images


def mordell_ranks(gp, pair, timeout):
    i,j = pair
    k,C,G = model(i,j)
    d = k//27
    for b in (4*C*G,1296*d*d*C*G):
        program = ("default(factor_proven,1);setrand(1);\n"
                   f"E=ellinit([0,0,0,0,{b}]);r=ellrank(E,0);"
                   "print([r[1],r[2],elltors(E)[1]]);quit(0);\n")
        try:
            print(f"  Mordell coefficient {b}: {json.loads(pari(gp,program,stack=512000000,timeout=timeout))}")
        except TimeoutExpired:
            print(f"  Mordell coefficient {b}: unknown (timeout)")
        except (ArithmeticError, CalledProcessError) as exc:
            print(f"  Mordell coefficient {b}: unknown ({str(exc).splitlines()[0].strip()})")


def verify_cubic_support(i, j, factors):
    k,C,G = model(i,j)
    d = k//27
    B = 144*C-2*k*k
    assert B*B-72**2*C*G == 4*k**4
    I = (i*j)**6
    for p,e,_ in factors:
        assert e==1
        root = 48*I%p
        assert root and (root*root-C*G)%p == 0
        assert (B+72*root)%p == 0 and (B-72*root)%p != 0
    # The nontrivial local image cannot come from rational 3-torsion on the second curve.
    assert C*G<0 or isqrt(C*G)**2 != C*G
    assert C*G>0 or isqrt(-3*C*G)**2 != -3*C*G
    return [(p,(5,1)) for p,_,_ in factors]


def control():
    T,k = map(Fraction,(7,21))  # f=5, a=2.
    w = Fraction(27)
    C = w*w-Fraction(100,9)
    G = 4*C-k*k/9
    P = quotient_point(T,w,k,C,G)[2]
    assert joint_inverse(P,k,C,G) == (T,w)

    # Plant a point independently on the new cube chart and verify both projections.
    t,z = Fraction(2),Fraction(7)
    T,k = 18*t**3,27
    C = z**6-(T*T-k*k/T**2)**2/144
    mordell_images(T,z,t,k,C,4*C-k*k/Fraction(9))

    for i,j in ((2,1),(5,1),(10,9)):
        k,C,G = model(i,j)
        assert 4*C-G == k*k//9 and C>0 and G
        assert isqrt(k)**2 != k and k%81 != 0 and k%27 == 0
        assert all(B and A*A-4*B for A,B in quotient_models(k,C,G))
        t = Fraction(7,11)
        delta = Fraction(i**6+j**6,12)/t**6
        T = 18*t**3
        lhs = (C+(T*T-k*k/T**2)**2/144)/(3*t*t)**6
        assert lhs == 1+Fraction(144*C-2*k*k,k*k)*delta**2+delta**4
    # The only potentially integral 2-adic T chart with opposite parity is impossible.
    for i in range(16):
        for j in range(16):
            if (i-j)%2:
                k,C,_ = model(i,j)
                assert k*k%16 == 9 and C%8 == 1
    for i in range(7):
        for j in range(7):
            if not (i or j):
                continue
            k,C,_ = model(i,j)
            for T in range(1,7):
                assert (C+(T*T-k*k*pow(T*T,-1,7))**2*pow(144,-1,7))%7 not in {0,1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--height",type=int,default=100000)
    parser.add_argument("--mordell-timeout",type=int,default=0,help="enable two extra rank probes, seconds per model")
    args = parser.parse_args()
    if args.height < 1:
        parser.error("height must be positive")
    start = perf_counter()
    control()
    report = rank_rows(args.gp,PREVIOUSLY_UNDECIDED)
    remaining = []
    for pair,(rows,dual) in zip(PREVIOUSLY_UNDECIDED,report):
        print(f"{pair}: (rank bounds, Cassels pairing rank, torsion) {rows}; J0 dual ranks {dual}")
        exclude = [label for label,(lo,hi,_,torsion),expected in zip(("Ff","Fa","J0"),rows,(2,2,4))
                   if lo==hi==0 and torsion==expected]
        if exclude:
            print(f"  only the four boundary points, by {', '.join(exclude)}")
        else:
            remaining.append(pair)

    found = 0
    for (i,j),points in zip(remaining,bounded_points(args.gp,remaining,args.height)):
        k,C,G = model(i,j)
        assert (0,k*k) in points and (0,-k*k) in points
        interior = 0
        for T,W in points:
            assert W*W == T**8+(144*C-2*k*k)*T**4+k**4
            if not T:
                continue
            interior += 1
            w = abs(W/(12*T*T))
            P = quotient_point(T,w,k,C,G)[2]
            assert joint_inverse(P,k,C,G) is not None
            a,an = integer_nthroot(w.numerator,3)
            b,bn = integer_nthroot(w.denominator,3)
            if an and bn:
                z = Fraction(int(a),int(b))
                f,a = abs((T+k/T)/2),abs((T-k/T)/2)
                r,s = 3*(i**3+j**3),3*(i**3-j**3)
                exact = certify_candidate((f,a,Fraction(r),Fraction(s)),(3*i*z,3*j*z))
                print(f"EXACT INTEGER COUNTEREXAMPLE: {exact}")
                found += 1
        classes,factors = cube_classes_from_k(args.gp,i,j)
        local_primes = (3,7,13,19,73)
        rejected = {d:p for d in classes if (p:=next((p for p in local_primes
                                                       if not possible_cube_class(d,k,C,p)),None))}
        survivors = [d for d in classes if d not in rejected]
        assert survivors == [18]
        print(f"{(i,j)}: {interior} interior points in quotient height search; k support {factors}")
        print(f"  cube classes rejected (class: prime) {rejected}; remaining {survivors}")
        print(f"  required support on the second Mordell image: {verify_cubic_support(i,j,factors)} (mod 3)")
        if args.mordell_timeout:
            mordell_ranks(args.gp,(i,j),args.mordell_timeout)
    print(f"{len(PREVIOUSLY_UNDECIDED)-len(remaining)} newly excluded; {len(remaining)} unresolved; "
          f"{found} integer counterexamples in this search; seconds={perf_counter()-start:.3f}")


if __name__ == "__main__":
    main()
