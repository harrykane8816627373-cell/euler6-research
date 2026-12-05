"""Construct true double sixths with an everywhere locally soluble triangle-square curve."""

import argparse
import json
import subprocess
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path

from sympy import integer_nthroot, primerange

from audit_elliptic_residuals import pari
from audit_split_norm_classes import load, quartic
from certify_target_norm_cover import root_directions
from search_tangent_covers import multiply
from search_ternary_cubic_lattices import refine
from search_triangle_gaussian_single_square import power
from sieve_gaussian_ratio_lattices import gauss_reduce
from steer_split_norm_lattices import lift_from

ANCHOR=(1,1)


def materialize(r,s,q=1):
    h=r*r+s*s
    u,v=sorted(map(abs,multiply(ANCHOR,power((r,s),6))))
    if not u or gcd(u,v)!=1 or gcd(42,u*v*h)>1:
        return None
    assert u*u+v*v==2*h**6
    V=quartic(u,v)
    assert V%q**6==0
    M=2*(V//q**6)
    den=h*q
    assert u**6+v**6==M*den**6
    return {"H":[r,s],"numerators":[str(u),str(v)],"norm_denominator":str(h),"quartic_denominator":q,
            "denominator":str(den),"M":str(M)}


def q_allowed(q):
    return q%12==1 and pow(3,(q-1)//12,q)==1


def small_bank(bound,keep):
    rows={}
    for r in range(1,bound+1):
        for s in range(r):
            if gcd(r,s)!=1:
                continue
            x=materialize(r,s)
            if x:
                rows[x["M"]]=x
    return sorted(rows.values(),key=lambda x:int(x["M"]))[:keep]


def with_two_divisors(p,q,bound,keep):
    roots=[t for t in range(p) if (t*t+1)%p==0]
    q_roots=root_directions(ANCHOR,q)
    assert len(q_roots)==24
    seen={}
    for t,s in product(roots,q_roots):
        i,j,x=lift_from(ANCHOR,s if s<q else 0,s==q,q,6)
        p_rows=[(p,0),(t,1)]
        a,b=gauss_reduce(*refine(p_rows,q**6,i,j,x))
        for j,k in product(range(-bound,bound+1),repeat=2):
            R,S=j*a[0]+k*b[0],j*a[1]+k*b[1]
            if gcd(R,S)!=1:
                continue
            row=materialize(R,S,q)
            if not row:
                continue
            assert int(row["norm_denominator"])%p==0
            seen[tuple(row["numerators"])]=row
    return sorted(seen.values(),key=lambda x:int(x["M"]))[:keep]


def recover(row,t,y):
    d=int(row["denominator"])
    a,b=(Fraction(int(x),d) for x in row["numerators"])
    triples=t,a,b
    m=lcm(*(x.denominator for x in triples))
    nums=[int(x*m) for x in triples]
    G=gcd(*nums)
    nums=tuple(sorted(x//G for x in nums))
    W=y*Fraction(m,G)**3/3
    assert W.denominator==1 and min(nums)>0 and sum(x**6 for x in nums)==3*W**2
    return {"primitive_bases":nums,"W":str(W)}


def hyperelliptic_window(gp,rows,height,timeout):
    result=[]
    for row in rows:
        M=int(row["M"])
        command=(f"V=hyperellratpoints(3*x^6+{3*M},{height});"
                 "print(apply(z->[Str(z[1]),Str(z[2])],V));quit(0);\n")
        try:
            found=json.loads(pari(gp,command,stack=180_000_000,timeout=timeout))
        except subprocess.TimeoutExpired:
            result.append({"M":row["M"],"status":"timeout"})
            continue
        except (ArithmeticError,subprocess.CalledProcessError):
            result.append({"M":row["M"],"status":"gp_error"})
            continue
        simples=sorted({(abs(Fraction(a)),abs(Fraction(b))) for a,b in found})
        assert all(y*y==3*(t**6+M) and max(abs(t.numerator),t.denominator)<=height for t,y in simples)
        seeds=[recover(row,t,y) for t,y in simples if t and y]
        result.append({"M":row["M"],"points":[[str(t),str(y)] for t,y in simples],"seeds":seeds})
    return result


def controls():
    assert q_allowed(193) and not any(q_allowed(q) for q in primerange(5,193))
    assert recover(materialize(1,0),Fraction(1),Fraction(3))=={"primitive_bases":(1,1,1),"W":"1"}
    # Independent direct slope enumeration of the first nonempty and an empty modulus.
    for q in (13,37,193):
        roots=[]
        for t in range(q+1):
            h=(t,1) if t<q else (1,0)
            u,v=multiply(ANCHOR,power(h,6))
            if (u%q or v%q) and (u*u+v*v)%q and not quartic(u,v)%q:
                roots.append(t)
        assert tuple(roots)==root_directions(ANCHOR,q)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime-cap",type=int,default=1100)
    parser.add_argument("--index-bound",type=int,default=3)
    parser.add_argument("--keep-per-shape",type=int,default=2)
    parser.add_argument("--small-bound",type=int,default=26)
    parser.add_argument("--small-count",type=int,default=12)
    parser.add_argument("--height",type=int,default=20000)
    parser.add_argument("--timeout",type=float,default=8)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.index_bound,args.keep_per_shape,args.small_bound,args.small_count,args.height,args.timeout)<1:
        parser.error("use positive bounds")
    controls()
    bank=small_bank(args.small_bound,args.small_count)
    large=[]
    for q in primerange(13,args.prime_cap+1):
        if not q_allowed(q):
            continue
        for p in (5,17,29):
            seeds=with_two_divisors(p,q,args.index_bound,args.keep_per_shape)
            large.append({"linear_prime":p,"quartic_prime":q,"seeds":seeds})
    targets=hyperelliptic_window(args.gp,bank,args.height,args.timeout)
    classes=set()
    for f in ("constructive_attachment_inputs.json","triangle_crt_pool.json"):
        classes.update(x["K"] for x in load(f)["triangle_pool"])
    for row in targets:
        for s in row.get("seeds",[]):
            w=int(s["W"])
            s["Pythagorean_cube_class_matches"]=sum(
                rational_cube(Fraction(w,k)) for k in classes)
    report={"prime_cap":args.prime_cap,"index_bound":args.index_bound,"keep_per_shape":args.keep_per_shape,
            "small_bound":args.small_bound,"small_count":args.small_count,"height":args.height,
            "small_bank":bank,"two_divisor_bank":large,"quartic_search":targets}
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(len(bank),sum(len(j["seeds"]) for j in large),sum(len(j.get("seeds",[])) for j in targets),flush=True)


def rational_cube(r):
    return all(integer_nthroot(t,3)[1] for t in (r.numerator,r.denominator))


if __name__=="__main__":
    main()
