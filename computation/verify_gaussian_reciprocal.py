#!/usr/bin/env python3
"""Certify reciprocal Mordell exclusions and the remaining rational cube classes."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, prod

from sympy import integer_nthroot

from audit_elliptic_residuals import pari
from search_elliptic_quadruples import certify_candidate
from search_gaussian_linked_norm import model
from verify_gaussian_mordell_anchor import RATIOS, beta_support
from verify_k3_cubic_rank import cubic_rows, rank_mod3


def reciprocal_classes(factors):
    reduced = {p:e%3 for p,e in factors.items() if e%3}
    d0 = prod(p**e for p,e in reduced.items())
    cube = prod(p**(e//3) for p,e in factors.items())
    M,N,m,n = cubic_rows(reduced)
    eisenstein_dim = n-rank_mod3(N,n)
    rational_dim = m-rank_mod3(M,m)
    # The parity constraints apply to each surviving nonzero abscissa in the prescribed square class.
    required = [i for i,(p,e) in enumerate(sorted(reduced.items())) if p==2 or e==1]
    classes = []
    for vec in product(range(3),repeat=m):
        if not all(vec[i] for i in required):
            continue
        if all(sum(a*b for a,b in zip(vec,row))%3==0 for row in M):
            classes.append(prod(p**e for p,e in zip(sorted(reduced),vec)))
    return d0,cube,rational_dim,eisenstein_dim,classes


def torsion_prime_filter(classes, D, p, modulus):
    cubes = {pow(t,3,modulus) for t in range(modulus) if t%p}
    return [u for u in classes if any(u*pow(D,e,modulus)%modulus in cubes for e in (-1,1))]


def cubic_residues(p, k, C, G, D):
    """Local image of beta up to a safe superset, retaining all denominator charts."""
    assert p%3==1 and (6*k*C*G)%p
    exponent = (p-1)//3
    eps = 1 if C*G>0 else -1
    B = 144*C-2*k*k
    inv36,inv144 = pow(36,-1,p),pow(144,-1,p)
    # v_p(T) < 0 sends the reciprocal point to one of the two torsion disks.
    keep = {pow(D,exponent,p),pow(D,-exponent,p)}
    # v_p(T) > 0 is possible only if the inverse slope has the required cubic class.
    if pow(k*k*pow(18*18*12,-1,p),exponent,p)==1:
        Y = B*inv36%p
        for W3 in (k*k*pow(18,-1,p),-k*k*pow(18,-1,p)):
            value = 4*D*(eps*Y-W3)%p
            assert value
            keep.add(pow(value,exponent,p))
    sixths = {}
    for z in range(p):
        sixths.setdefault(pow(z,6,p),set()).add(pow(z,3,p))
    for t in range(1,p):
        T2 = (18*pow(t,3,p))**2%p
        rhs = (C+(T2-k*k*pow(T2,-1,p))**2*inv144)%p
        Y = (2*T2*T2+B)*inv36%p
        for z3 in sixths.get(rhs,()):
            W3 = 216*z3*pow(t,6,p)%p
            value = 4*D*(eps*Y-W3)%p
            assert value
            keep.add(pow(value,exponent,p))
    return keep


def verify_rank_zero(gp, D, use_full_rank):
    program = ("default(factor_proven,1);\n"
               f"E=ellinit([0,0,0,0,{16*D*D}]);\n"
               "print(elltors(E)[1]);\n")
    if use_full_rank:
        program += "r=ellrank(E,0);print([r[1],r[2]]);\n"
    rows = pari(gp,program+"quit(0);\n",stack=512000000,timeout=90).splitlines()
    assert json.loads(rows[0])==3
    if use_full_rank:
        assert json.loads(rows[1])==[0,0]


def prove_virtual_unit_support():
    # For v_2(T)=0 with opposite parity the original equation is inconsistent.
    for i in range(16):
        for j in range(16):
            if (i-j)%2:
                k,C,_ = model(i,j)
                assert k*k%16==9 and C%8==1
    # For v_3(T)=1 or 2 the residual remains a unit, but not a sixth-power unit.
    for i in range(3):
        for j in range(3):
            if i or j:
                k,C,_ = model(i,j)
                assert k%27==0 and k%81 and C%9 in (4,7)


def recover_first_image(V, Z, D, cube, sign):
    assert V**3+sign*cube**3*Z**6==D and V*Z
    X = (V/Z)**2
    Y = D/Z**3+sign*cube**3*Z**3
    assert Y*Y==X**3+4*sign*D*cube**3
    return X,Y


def search_cubic_square(i, j, k, C, G, D, cube, bound):
    sign = 1 if C*G>0 else -1
    B = 144*C-2*k*k
    tested = affine = hits = 0
    powers = [n**6 for n in range(bound+1)]
    for a in range(1,bound+1):
        for b in range(1,bound+1):
            if gcd(a,b)!=1:
                continue
            tested += 1
            value = D*powers[b]-sign*cube**3*powers[a]
            root,exact = integer_nthroot(abs(value),3)
            if not exact or not root:
                continue
            V,Z = Fraction(int(root)*(1 if value>0 else -1),b*b),Fraction(a,b)
            X,Y = recover_first_image(V,Z,D,cube,sign)
            affine += 1
            delta = (abs(Y)-Fraction(B,36))/18**3
            if delta<=0:
                continue
            r,r_ok = integer_nthroot(delta.numerator,12)
            s,s_ok = integer_nthroot(delta.denominator,12)
            if not r_ok or not s_ok:
                continue
            t = Fraction(int(r),int(s))
            T = 18*t**3
            z = abs(V/Z)/(6*t*t)
            f,a0 = (T+k/T)/2,abs((T-k/T)/2)
            r0,s0 = 3*(i**3+j**3),3*(i**3-j**3)
            exact = certify_candidate((f,a0,Fraction(r0),Fraction(s0)),(3*i*z,3*j*z))
            print(f"EXACT INTEGER COUNTEREXAMPLE: {exact}")
            hits += 1
    return tested,affine,hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--genus-four-bound",type=int,default=500)
    args = parser.parse_args()
    if args.genus_four_bound<1:
        parser.error("require a positive genus-four bound")
    prove_virtual_unit_support()
    assert recover_first_image(Fraction(1),Fraction(1),9,2,1)==(1,17)
    for i,j in RATIOS:
        k,C,G = model(i,j)
        _,_,factors = beta_support(args.gp,i,j,k,C,G)
        D,cube,r,e,classes = reciprocal_classes(factors)
        assert D*cube**3==abs(C*G) and e==0
        print(f"{i}:{j}: cubefree D={D}, descent bounds ({r},{e}), {len(classes)} classes after square support")
        if (i,j) in ((4,1),(5,1)):
            assert (i,j)==(4,1) or r+e-1==0
            verify_rank_zero(args.gp,D,(i,j)==(4,1))
            print("  strictly excluded by reciprocal rank zero and torsion of order 3")
            continue
        classes = torsion_prime_filter(classes,D,3,9)
        if i%7==0 or j%7==0:
            assert (k*C*G)%7
            assert pow(k*k*pow(18*18*12,-1,7),2,7)!=1
            assert all((C+(x*x-k*k*pow(x*x,-1,7))**2*pow(144,-1,7))%7 not in (0,1) for x in range(1,7))
            classes = torsion_prime_filter(classes,D,7,7)
        print(f"  {len(classes)} classes after the small-prime rows")
        if (i,j)==(9,1):
            for p in (13,349):
                keep = cubic_residues(p,k,C,G,D)
                classes = [u for u in classes if pow(u,(p-1)//3,p) in keep]
                print(f"  {len(classes)} classes after p={p}")
        inverse_class = prod(p**((-e)%3) for p,e in factors.items())
        assert set(classes)=={D,inverse_class}
        print(f"  only the two nontrivial torsion cosets of 3E(Q): {sorted(classes)}")
        tested,affine,hits = search_cubic_square(i,j,k,C,G,D,cube,args.genus_four_bound)
        print(f"  V^3 + sign*cube^3*Z^6 = D: {tested} inputs, {affine} cubical lifts, {hits} integer hits")


if __name__ == "__main__":
    main()
