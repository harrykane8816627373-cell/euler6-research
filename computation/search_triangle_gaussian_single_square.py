"""Construct true single-square seeds from Pythagorean mixed remainder data."""
import argparse
import json
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from pathlib import Path

import numpy as np
from sympy import integer_nthroot, primerange, sqrt_mod

from reverse_projective_blocks import certified_prime
from search_elliptic_quadruples import certify_candidate
from search_tangent_covers import gaussian_prime, multiply
from sieve_shared_reciprocal_classes import DATA


def power(z,n):
    result=(1,0)
    while n:
        if n&1:
            result=multiply(result,z)
        z=multiply(z,z)
        n//=2
    return result


def gaussian_charts(N,support):
    rows=[power((1,1),support.get(2,0))]
    assert support.get(2,0) in (0,1)
    assert all(certified_prime(p) and (p==2 or p%4==1) for p in support)
    assert prod(p**e for p,e in support.items())==N
    for p,e in sorted(support.items()):
        if p==2:
            continue
        a,b=gaussian_prime(p)
        ways=[multiply(power((a,b),i),power((a,-b),e-i)) for i in range(e+1)]
        rows=[multiply(z,w) for z in rows for w in ways]
    return sorted({(abs(z[i]),abs(z[1-i])) for z in rows for i in (0,1)})


def direction_vectors(cap):
    rr,ss=[],[]
    for r in range(1,isqrt(cap)+1):
        radius=isqrt(cap-r*r)
        for s in range(-radius,radius+1):
            if (r+s)%2 and gcd(r,s)==1:
                rr.append(r)
                ss.append(s)
    return np.asarray(rr,dtype=np.int32),np.asarray(ss,dtype=np.int32)


def cube_tables(r,s,limit):
    tables=[]
    for p in primerange(7,limit+1):
        if p%3!=1:
            continue
        a=(r*r-s*s)%p
        b=(2*r*s)%p
        re=(a*a*a-3*a*b*b)%p
        im=(3*a*a*b-b*b*b)%p
        residues=np.zeros(p,dtype=bool)
        residues[[pow(v,3,p) for v in range(p)]]=True
        tables.append((p,re,im,residues))
    return tables


def support_failure(A,B,support):
    for p in sorted(support):
        if p==2:
            continue
        a,b=A,B
        e=0
        while a%p==b%p==0:
            a//=p
            b//=p
            e+=1
        if e%3:
            i=int(sqrt_mod(-1,p))
            left,right=(a+i*b)%p,(a-i*b)%p
            # The norm of h is prime to p if both anchor coordinates vanish.
            # A real cube then requires cancellation after dividing the content.
            if not left*right or pow(-right*pow(left,-1,p),(p-1)//gcd(6,p-1),p)!=1:
                return {"p":p,"reason":"content_requires_cancellation","content_valuation":e}
        if not e and p%12==1 and A%p and pow(A,(p-1)//3,p)!=1:
            return {"p":p,"reason":"split_support_non_cube"}
    return None


def joint_failure(A,B,support,limit):
    p=next((p for p,e in sorted(support.items()) if e<6 and A%p==B%p==0),None)
    if p is not None:
        return {"p":p,"reason":"common_factor_in_both_cubes"}
    for p,m in ((2,8),(3,27)):
        cubes={pow(v,3,m) for v in range(m)}
        directions=[(t,1) for t in range(m)]+[(1,t) for t in range(0,m,p)]
        if p==2:
            directions=[(a,b) for a,b in directions if (a+b)%2]
        if not any(all(v%m in cubes for v in multiply((A,B),power(h,6))) for h in directions):
            return {"p":p,"modulus":m,"reason":"empty_joint_projective_image"}
    for p in primerange(7,limit+1):
        if p%3!=1:
            continue
        cubes={pow(v,3,p) for v in range(p)}
        if not any(all(v%p in cubes for v in multiply((A,B),power(h,6)))
                   for h in [(t,1) for t in range(p)]+[(1,0)]):
            return {"p":p,"reason":"empty_joint_projective_image"}
    return None


def audit_chart(A,B,support,r,s,tables):
    bad=support_failure(A,B,support)
    if bad is not None:
        return bad,0,[]
    idx=np.arange(len(r))
    for p,re,im,cubes in tables:
        idx=idx[cubes[((A%p)*re[idx]-(B%p)*im[idx])%p]]
        if not len(idx):
            break
    hits=[]
    for i in idx:
        a,b=int(r[i]),int(s[i])
        v=a*a+b*b
        real,imag=multiply((A,B),power((a,b),6))
        u,exact=integer_nthroot(abs(real),3)
        if exact and u and imag and gcd(u,v)==1:
            hits.append((Fraction(u,v),Fraction(abs(imag),v**3)))
    return None,len(idx),hits


def recover(row,point):
    b,W=point
    A,B,F,G,c=(row[k] for k in ("A","B","F","G","c"))
    assert b**6+W**2==row["q"]
    legs=[Fraction(A),Fraction(B),Fraction(G*c),G*b]
    missing=G**3*W
    den=lcm(*(x.denominator for x in legs),b.denominator)
    assert (missing*den**3).denominator==1
    whole=[int(den*x) for x in legs]
    last=int(missing*den**3)
    rhs=F*den
    g=gcd(*whole,rhs)
    rhs//=g
    whole=[x//g for x in whole]
    assert last%g**3==0
    last//=g**3
    assert min(*whole,last,rhs)>0 and sum(x**6 for x in whole)+last**2==rhs**6
    z,cube=integer_nthroot(last,3)
    exact=certify_candidate(tuple(map(Fraction,(rhs,*whole[:3]))),tuple(map(Fraction,(whole[3],z)))) if cube else None
    if exact:
        assert tuple(sorted(exact[:-1]))==tuple(sorted([*whole,z]))
    return {"four_bases":whole,"square_base":last,"right_base":rhs,"counterexample":exact}


def controls():
    r,s=direction_vectors(70)
    tabs=cube_tables(r,s,79)
    # 17=1^6+4^2 and 65=2^6+1^2. The second has a nontrivial support.
    for N,fs,expected in ((17,{17:1},(1,4)),(65,{5:1,13:1},(2,1))):
        obtained={p for A,B in gaussian_charts(N,fs) for p in audit_chart(A,B,fs,r,s,tabs)[2]}
        assert tuple(map(Fraction,expected)) in obtained


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=DATA/"constructive_attachment_inputs.json")
    parser.add_argument("--denominator-cap",type=int,default=1_000_000)
    parser.add_argument("--prime-limit",type=int,default=229)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if not 1<=args.denominator_cap<=10_000_000 or args.prime_limit<7 or args.prime_limit>900:
        parser.error("use denominator cap 1..10000000 and prime limit 7..900")
    controls()
    source=json.loads(args.input.read_text(encoding="utf-8"))
    r,s=direction_vectors(args.denominator_cap)
    tables=cube_tables(r,s,args.prime_limit)
    rows=[]
    for item in source["triangle_seeds"]:
        tag=[item[k] for k in ("m","n","c")]
        N=item["q"]
        assert 3*item["K"]**2==item["c"]**6+N
        support={int(p):e for p,e in item["factors"].items()}
        all_charts=[]
        all_hits=set()
        tests=0
        for a,b in gaussian_charts(N,support):
            bad,count,hits=audit_chart(a,b,support,r,s,tables)
            tests+=count
            all_hits.update(hits)
            joint=None if bad else joint_failure(a,b,support,args.prime_limit)
            all_charts.append({"anchor":[a,b],"one_cube_obstruction":bad,
                               "two_cube_obstruction":joint,"checked":count})
        rows.append({"triangle":tag,"remainder":N,"charts":all_charts,"exact_cubes_tested":tests,
                     "hits":[{"b":str(b),"W":str(w),"seed":recover(item,(b,w))} for b,w in sorted(all_hits)]})
        print(tag,len(all_charts),sum(a["one_cube_obstruction"] is not None for a in all_charts),tests,len(all_hits),flush=True)
    pairs=[]
    for item in source.get("pair_fibers",()):
        N=item["N"]
        f={int(p):e for p,e in item["factors"].items()}
        charts=[{"anchor":[a,b],"obstruction":support_failure(a,b,f) or joint_failure(a,b,f,args.prime_limit)}
                for a,b in gaussian_charts(N,f)]
        pairs.append({"F":item["F"],"remainder":N,"charts":charts,
                      "all_height_closed":all(x["obstruction"] for x in charts)})
    out={"pair_fibers":pairs,"denominator_cap":args.denominator_cap,"direction_count":len(r),
         "prime_limit":args.prime_limit,"rows":rows}
    args.out.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
