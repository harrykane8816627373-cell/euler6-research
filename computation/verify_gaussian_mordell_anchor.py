#!/usr/bin/env python3
"""Verify the explicit Gaussian Mordell point and sieve its cyclic subgroup."""

import argparse
from fractions import Fraction
from math import isqrt, prod
from time import perf_counter

from sympy import factorint, integer_nthroot, primerange

from search_conic_pencil import square_root
from search_elliptic_quadruples import add_mod, certify_candidate
from search_gaussian_linked_norm import model
from search_seven_specializations import certify_primes
from sieve_double_square_mw import point_mod
from verify_gaussian_right_formal import ec_multiple


RATIOS = ((4,1),(5,1),(7,2),(9,1),(10,9))


def anchor(k, C, G):
    d = k//27
    B = 144*C-2*k*k
    b = 1296*d*d*C*G
    P = (81*d*d,d*(72*C-k*k))
    scale = d*Fraction(k,18)**4
    assert k==27*d and 4*C-G==k*k//9
    assert P[1]>0 and P[1]**2==P[0]**3+b
    return b,P,scale


def lift(P, k, C, G):
    if P is None:
        return None
    X,Y = map(Fraction,P)
    b,P0,scale = anchor(k,C,G)
    assert Y*Y==X**3+b
    x = square_root(X)
    delta = (Y-P0[1])/scale
    if x is None or delta<=0:
        return None
    m,good_m = integer_nthroot(delta.numerator,12)
    n,good_n = integer_nthroot(delta.denominator,12)
    if not good_m or not good_n:
        return None
    t = Fraction(int(n),int(m))
    T = 18*t**3
    z = t*t*x/(3*(k//27))
    assert z**6==C+(T*T-k*k/T**2)**2/144
    return T,z


def beta_support(gp, i, j, k, C, G):
    d = k//27
    N = C*G
    B = 144*C-2*k*k
    D = (-1 if N<0 else 1)
    factors = {int(p):e for p,e in factorint(abs(N)).items()}
    d_factors = {int(p):e for p,e in factorint(d).items()}
    assert prod(p**e for p,e in factors.items())==abs(N)
    assert prod(p**e for p,e in d_factors.items())==d
    certify_primes(set(factors)|set(d_factors),gp)
    D *= prod(p for p,e in factors.items() if e%2)
    assert D not in (1,-3) and D%3==1

    assert abs(N)//abs(D) == prod(p**(e-e%2) for p,e in factors.items())
    assert {p for p,e in factors.items() if p>2 and e>1} <= {5}
    if factors.get(5,0)>1:
        assert C%5==0 and k*k%5==4 and (B//2+1)%5!=0

    assert B*B-72**2*N==4*k**4
    oriented = []
    for p,e in d_factors.items():
        if p==2:
            continue
        I = (i*j)**6
        q = -48*I%p
        assert e==1 and p>3 and q and (q*q-N)%p==0
        assert (B-72*q)%p==0 and (B+72*q)%p
        oriented.append((p,q))
    assert len(oriented)==2

    assert N<0 or isqrt(N)**2!=N
    assert N>0 or isqrt(-3*N)**2!=-3*N
    return D,oriented,factors


def allowed_indices(p, b, P, scale):
    start = tuple(c%p for c in P)
    assert b%p and (start[1]**2-start[0]**3-b)%p==0
    squares = {x*x%p for x in range(p)}
    powers = {pow(x,12,p) for x in range(p)}
    inverse = scale.denominator*pow(scale.numerator,-1,p)%p
    point = None
    allowed = {0}
    for order in range(1,p+3+2*isqrt(p)):
        point = add_mod(point,start,0,0,p)
        if point is None:
            assert 1%order in allowed
            return order,allowed
        x,y = point
        if x in squares and (y-P[1])*inverse%p in powers:
            allowed.add(order)
    raise ArithmeticError(f"orbit order exceeds Hasse bound at {p}")


def check_row(p, order, allowed, b, P, scale):
    base = tuple(map(Fraction,P))
    inverse = scale.denominator*pow(scale.numerator,-1,p)%p
    squares = {x*x%p for x in range(p)}
    powers = {pow(x,12,p) for x in range(p)}
    for n in (-2,0,1,4):
        multiple = ec_multiple(base,n,(0,0,b))
        Q = point_mod(multiple,p) if multiple is not None else None
        assert ((n%order in allowed) ==
                (Q is None or (Q[0] in squares and (Q[1]-P[1])*inverse%p in powers)))


def search(gp, i, j, bound, prime_limit):
    k,C,G = model(i,j)
    b,P,scale = anchor(k,C,G)
    D,oriented,_ = beta_support(gp,i,j,k,C,G)
    print(f"{i}:{j}: P={P}, squarefree D={D}, (p, root of CG)={oriented}")
    assert lift(P,k,C,G) is None
    possible = [n for n in range(-bound,bound+1) if n%3==1 and n!=1]
    initial = len(possible)
    rows = []
    for p in primerange(5,prime_limit+1):
        p = int(p)
        if b%p==0 or scale.numerator%p==0 or scale.denominator%p==0:
            continue
        order,allowed = allowed_indices(p,b,P,scale)
        if len(rows)<3:
            check_row(p,order,allowed,b,P,scale)
        possible = [n for n in possible if n%order in allowed]
        rows.append((p,order,len(allowed),len(possible)))
        if not possible:
            break
    print(f"  {initial} eligible indices, {len(possible)} after {len(rows)} good primes; last rows {rows[-3:]}")
    if possible:
        print(f"  remaining indices (first 20): {possible[:20]}")
    for n in possible:
        if abs(n)>20:
            continue  # State the unused exact range explicitly rather than materializing huge points.
        recovered = lift(ec_multiple(tuple(map(Fraction,P)),n,(0,0,b)),k,C,G)
        if recovered is not None:
            T,z = recovered
            f,a = (T+k/T)/2,abs((T-k/T)/2)
            r,s = 3*(i**3+j**3),3*(i**3-j**3)
            result = certify_candidate((f,a,Fraction(r),Fraction(s)),(3*i*z,3*j*z))
            print(f"EXACT INTEGER COUNTEREXAMPLE: {result}")
    return initial,rows,possible


def positive_control():
    t,z = Fraction(2),Fraction(31)
    T,k = 18*t**3,27
    C = z**6-(T*T-k*k/T**2)**2/144
    G = 4*C-k*k/Fraction(9)
    B = 144*C-2*k*k
    point = (9*z*z/t**4,(2*k**4/T**4+B)/2)
    assert lift(point,k,C,G)==(T,z)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--bound",type=int,default=1000000)
    parser.add_argument("--prime-limit",type=int,default=500)
    args = parser.parse_args()
    if args.bound<1 or args.prime_limit<5:
        parser.error("require a positive bound and a prime limit of at least 5")
    start = perf_counter()
    positive_control()
    for i,j in RATIOS:
        search(args.gp,i,j,args.bound,args.prime_limit)
    print(f"seconds={perf_counter()-start:.3f}")


if __name__ == "__main__":
    main()
