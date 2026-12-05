"""Construct positive rational cube scales on the geometric 3+2 fibers."""
import argparse
import json
from fractions import Fraction
from math import gcd,lcm
from pathlib import Path

from sympy import primerange

from audit_three_two_product_quotient import forward, inverse
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import certify_candidate
from sieve_shared_reciprocal_classes import DATA


def signed_multiples(n,point,bound):
    result={0:None}
    for i in range(1,bound+1):
        x,y=add_points((0,0,n),result[i-1],point)
        result[i]=(x,y)
        result[-i]=(x,-y)
    return result


def square_witness(a,p):
    n,d=a.numerator,a.denominator
    v=0
    while n%p==0:
        n//=p
        v+=1
    while d%p==0:
        d//=p
        v-=1
    m=8 if p==2 else p
    unit=n*pow(d,-1,m)%m
    if v%2 or (unit!=1 if p==2 else pow(unit,(p-1)//2,p)!=1):
        return {"p":p,"valuation":v,"unit":unit}


def positive_tangent(x,y):
    t=Fraction(y,x)**6
    denom=1+2*t+2*t*t
    return ((1-t-t*t)/(x**4*denom),
            Fraction(y*y,x**4)*(2+t+t*t)/denom)


def controls():
    P,Q=244,9
    t,s=Fraction(2,5),Fraction(1,5)
    assert inverse(P,Q,forward(P,Q,t*t,s*s,1),1)==(t*t,s*s)
    assert square_witness(t*t,2) is None
    assert square_witness(Fraction(2),2)=={"p":2,"valuation":1,"unit":1}


def make_row(source,bound,primes):
    x,y,P,Q,k=(source[a] for a in ("x","y","P","Q","scale"))
    n=int(source["constant"])
    G,H=[tuple(map(Fraction,pt)) for pt in source["points"]]
    left,right=(signed_multiples(n,g,bound) for g in (G,H))
    test=0
    hits=[]
    seen=set()
    for i in range(-bound,bound+1):
        for j in range(-bound,bound+1):
            if (i+j-1)%3:
                continue
            test+=1
            pt=add_points((0,0,n),left[i],right[j])
            u,v=inverse(P,Q,pt,k)
            if min(u,v)<=0:
                continue
            w=lcm(u.denominator,v.denominator)
            a,b=int(w*u),int(w*v)
            assert gcd(a,b,w)==1 and P*a**3+Q*b**3==w**3
            assert (a,b,w) not in seen
            seen.add((a,b,w))
            t,s=map(square_root,(u,v))
            roots=[t,s]
            cert=None
            if all(roots):
                cert=certify_candidate((Fraction(1),x*x*t,x*y*t,y*y*t),(x*s,y*s))
            witnesses=[next((r for p in primes if (r:=square_witness(z,p))),None) for z in (u,v)]
            assert all(r is None or root is None for r,root in zip(witnesses,roots))
            hits.append({"indices":[i,j],"primitive_cubic_coordinates":list(map(str,(a,b,w))),
                         "square_roots":[str(q) if q is not None else None for q in roots],
                         "square_obstructions":witnesses,"counterexample":cert})
    u,v=positive_tangent(x,y)
    assert P*u**3+Q*v**3==1
    if u>0:
        assert bound<2 or inverse(P,Q,negative(left[2]),k)==(u,v)
        tangent=[str(u),str(v)]
    else:
        tangent=None
    return {"parameters":[x,y],"indices_in_cubic_class":test,"positive_cube_scales":hits,
            "positive_tangent_scales":tangent}


def negative(point):
    assert point is not None
    return point[0],-point[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index-cap",type=int,default=7)
    p.add_argument("--square-prime-limit",type=int,default=2000)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.index_cap<1 or a.square_prime_limit<2:
        p.error("bounds must be positive and include prime 2")
    controls()
    source=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))["rows"]
    fields=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))["known_classes_and_frobenius"]
    members={tuple(r["parameters"]) for r in fields}
    primes=tuple(primerange(2,a.square_prime_limit+1))
    rows=[]
    for r in source:
        if (r["x"],r["y"]) not in members:
            continue
        answer=make_row(r,a.index_cap,primes)
        rows.append(answer)
        hits=answer["positive_cube_scales"]
        print(answer["parameters"],len(hits),sum(sum(r is not None for r in h["square_roots"]) for h in hits),
              max((len(v) for hit in hits for v in hit["primitive_cubic_coordinates"]),default=0),flush=True)
    data={"index_cap":a.index_cap,"square_prime_limit":a.square_prime_limit,"rows":rows}
    a.out.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
