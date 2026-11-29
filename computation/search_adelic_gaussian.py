#!/usr/bin/env python3
"""Construct Gaussian pencils with certified nonzero points at every place."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path
from subprocess import TimeoutExpired
from time import perf_counter

from sympy import factorint, primerange
from sympy.ntheory.modular import crt

from audit_elliptic_residuals import pari


# q/p^v is the indicated residue mod p^digits, after optionally replacing q by 1/(6q).
CRITICAL = ((2, 6, 3, 3), (3, 3, 2, 1), (7, 6, 1, 3))


def is_congruent(q, residue, modulus):
    difference = q - residue
    return difference.numerator % modulus == 0 and gcd(difference.denominator, modulus) == 1


def is_critical(q):
    return all(any(is_congruent(v, r*p**e, p**(e+d)) for v in (q,1/(6*q)))
               for p,e,d,r in CRITICAL)


def reciprocal_parameters(bound, specs, scale):
    """Enumerate numbers with congruences on either local reciprocal chart."""
    moduli = [p**digits for p,_,digits,_ in specs]
    scale_parts = {}
    for p,_,_,_ in specs:
        part = 1
        while scale%(part*p)==0:
            part *= p
        scale_parts[p] = part
    unit_at = prod(p for p,_,_,_ in specs)
    parameters = set()
    for inverted in product((False,True),repeat=len(specs)):
        num = prod(p**e for (p,e,_,_),flip in zip(specs,inverted) if not flip)
        den = prod(p**e*scale_parts[p] for (p,e,_,_),flip in zip(specs,inverted) if flip)
        rows = []
        for (p,e,d,r),flip in zip(specs,inverted):
            m = p**d
            if flip:
                extra = scale_parts[p]
                rows.append((den//(extra*p**e))*pow((r*(scale//extra)*num)%m,-1,m)%m)
            else:
                rows.append((r*den)*pow((num//p**e)%m,-1,m)%m)
        k, period = map(int,crt(moduli,rows))
        for v in range(1,bound+1):
            if gcd(v,unit_at)!=1:
                continue
            for u in range(k*v%period or period,bound+1,period):
                if gcd(u,v)==1:
                    q = Fraction(num*u,den*v)
                    inv = 1/(scale*q)
                    assert all(any(is_congruent(w,r*p**e,p**(e+d)) for w in (q,inv)) for p,e,d,r in specs)
                    parameters.add(min(q,inv))
    return sorted(parameters,key=lambda q:(max(q.numerator,q.denominator),q))


def candidate_parameters(bound):
    return reciprocal_parameters(bound,CRITICAL,6)


def invariants(q):
    n,d = q.numerator,q.denominator
    G = d*d+6*n*n
    H = G*G+81*n*n*d*d
    return n,d,G,H


def verify_critical_witness(q):
    """Replay the residues used in the three Hensel constructions."""
    assert is_critical(q)
    n,d,G,_ = invariants(q)
    lam = Fraction(6*n*d,G)
    for p,precision,s_power,right_modulus,r_power,r_modulus in (
        (2,11,10,8,8,8),(3,10,5,27,4,9),(7,8,5,7,6,7)):
        modulus = p**precision
        l = lam.numerator*pow(lam.denominator,-1,modulus)%modulus
        s2 = pow(p,2*s_power,modulus)
        roots = [1]
        for exponent in range(1,precision):
            step = p**exponent
            roots = [x+step*j for x in roots for j in range(p)
                     if ((x+step*j)**2+3*l*(x+step*j)+3*s2-1)%(step*p)==0]
        assert roots
        for a in roots:
            if p==2 and a%4!=1:
                continue
            r2 = (2*l*a+s2)%modulus
            assert r2%p**r_power==0
            assert (r2//p**r_power)%r_modulus=={2:1,3:4,7:1}[p]
            D = (1-a**6-r2**3-s2**3)%modulus
            assert D%p**6==0
            # Use a nonzero second term in Q_p, allowing zero in its reduction.
            fixed = int(p!=7)
            assert any((D//p**6-x**6-fixed)%right_modulus==0
                       for x in range(right_modulus) if x%p)
        assert p!=2 or any(a%4==1 for a in roots)


@cache
def field_tables(p):
    squares = {x*x % p for x in range(p)}
    sixths = {x**3 % p for x in squares}
    sums = {(x+y)%p for x,y in product(sixths,repeat=2)}-{0}
    return squares,sums


def finite_witness(q,p):
    """Return the reduction chart and witness, or None for no certificate."""
    n,d,G,H = invariants(q)
    squares,sums = field_tables(p)
    # At split primes a full right lift follows from -1 being a sixth power.
    def right(D):
        return p%4==1 or D%p in sums
    inv3 = pow(3,-1,p)
    if G%p==0:
        for r in squares:
            s = (2*inv3-r)%p
            if s in squares and right(1-r**3-s**3):
                return "denominator",(1,0,r,s)
        return None
    if H%p==0:
        if 3%p not in squares:
            return None
        return "singular disjoint sections",()
    lam = 6*n*d*pow(G,-1,p)%p
    for f,a in [(f,1) for f in range(p)]+[(1,0)]:
        middle = (f*f-a*a)*inv3
        r,s = (middle+lam*f*a)%p,(middle-lam*f*a)%p
        if not lam and r==s==0:
            continue  # intersection of the two reduction components
        if r in squares and s in squares and right(f**6-a**6-r**3-s**3):
            return ("smooth" if lam else "zero lambda"),(f,a,r,s)
    return None


def certify_big(q,gp):
    H = invariants(q)[3]
    factors = {int(p):e for p,e in factorint(H).items()}
    assert prod(p**e for p,e in factors.items())==H
    # Certify the support for either verdict.
    vector = str(sorted(factors))
    assert pari(gp,f"v={vector}; print(vecprod(apply(isprime,v))); quit(0);\n").strip()=="1"
    if any(p>3 and pow(3,(p-1)//2,p)!=1 for p in factors):
        return None
    return factors


def verify_small(q):
    out = {}
    for p in primerange(5,421):
        p = int(p)
        if p==7:
            continue
        witness = finite_witness(q,p)
        if witness is None:
            return None,p
        out[p] = witness
    return out,None


def rank_probe(q,gp,effort,seconds):
    n,d,G,H = invariants(q)
    K = 9*n*d
    program = (
        "default(factor_proven,1);\n"
        f"probe()={{my(K={K},g={G},H={H},E=ellinit([0,2*K^2+g^2,0,K^2*H,0]),"
        "fac=factor(K*g*H),r);"
        f"addprimes(fac[,1]);r=ellrank(E,{effort});"
        "print([r[1],r[2],#r[4],elltors(E)[1]]);};\n"
        "iferr(probe(),e,print(e);quit(1));quit(0);\n"
    )
    try:
        return json.loads(pari(gp,program,stack=512000000,timeout=seconds))
    except TimeoutExpired:
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound",type=int,default=140)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--max-hits",type=int,default=3)
    parser.add_argument("--ranks",action="store_true")
    parser.add_argument("--rank-effort",type=int,default=3)
    parser.add_argument("--rank-seconds",type=int,default=35)
    parser.add_argument("--report",type=Path)
    args = parser.parse_args()
    if min(args.bound,args.max_hits,args.rank_seconds)<1 or args.rank_effort<0:
        parser.error("positive bounds required")
    start = perf_counter()
    parameters = candidate_parameters(args.bound)
    counts = Counter()
    rows = []
    print("Critical-place parameters:",len(parameters),flush=True)
    for q in parameters:
        small,bad = verify_small(q)
        if small is None:
            counts[f"no certificate at {bad}"] += 1
            continue
        counts["small certificates"] += 1
        factors = certify_big(q,args.gp)
        if factors is None:
            counts["bad discriminant factor"] += 1
            continue
        counts["everywhere soluble"] += 1
        verify_critical_witness(q)
        print(q,"H factors:",dict(sorted(factors.items())),
              "small charts:",dict(Counter(w[0] for w in small.values())),flush=True)
        rank = rank_probe(q,args.gp,args.rank_effort,args.rank_seconds) if args.ranks else None
        if args.ranks:
            print("    rank bounds, points, torsion:",rank if rank else "timeout")
            if rank is None:
                counts["rank timeout"] += 1
            elif rank[1]==0 and rank[3]==4:
                counts["first layer excluded"] += 1
        rows.append((q.numerator,q.denominator,
                     " ".join(f"{p}:{e}" for p,e in sorted(factors.items())),
                     *(rank if rank else ("","","",""))))
        if counts["everywhere soluble"]==args.max_hits:
            break
    print(dict(counts),f"seconds={perf_counter()-start:.3f}")
    if args.report:
        with args.report.open("w",encoding="utf-8",newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("q_num","q_den","H_factors","rank_lower","rank_upper","displayed_basis_size","torsion_order"))
            writer.writerows(rows)


if __name__=="__main__":
    main()
