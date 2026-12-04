"""Sieve rank-one 3+2 charts, certifying exactly the saturation primes used."""
import argparse
import json
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from sympy import factorint, primerange

from search_conic_pencil import add_points

DATA=Path(__file__).with_name("data")


def add(g,h,p):
    if g is None or h is None:
        return g if h is None else h
    x,y=g
    z,w=h
    if x==z:
        if (y+w)%p==0:
            return None
        slope=3*x*x*pow(2*y,-1,p)%p
    else:
        slope=(w-y)*pow(z-x,-1,p)%p
    u=(slope*slope-x-z)%p
    return u,(slope*(x-u)-y)%p


def mul(n,g,p):
    h=None
    while n:
        if n&1:
            h=add(h,g,p)
        g=add(g,g,p)
        n//=2
    return h


def reduction(pt,p):
    x,y=pt
    if x.denominator%p==0:
        assert y.denominator%p==0
        return None
    return tuple(t.numerator*pow(t.denominator,-1,p)%p for t in pt)


def order_of_curve(n,p):
    return 1+p+sum(0 if t==0 else 1 if pow(t,(p-1)//2,p)==1 else -1
                   for x in range(p) for t in [(x*x*x+n)%p])


def directions(P,Q,p,five):
    sixths={pow(f,6,p) for f in range(1,p)}
    allow_infty=Q%p in sixths and not (five and p==31)
    possible={None} if allow_infty else set()
    for f in range(p):
        for s in range(p):
            if five and p==31 and f*s%p==0:
                continue
            if (f**6-P-Q*s**6)%p==0:
                possible.add((Q*s*s%p,Q*f**3%p))
    return possible


def indices(P,Q,pt,p,five):
    possible=directions(P,Q,p,five)
    g=reduction(pt,p)
    value=None
    allowed=[]
    i=0
    while True:
        if value in possible:
            allowed.append(i)
        value=add(value,g,p)
        i+=1
        if value is None:
            return i,allowed


def saturation(n,pt,needed):
    remaining=set(needed)
    proofs={}
    for q in primerange(5,3000):
        if 6*n%q==0:
            continue
        g=reduction(pt,q)
        order=order_of_curve(n,q)
        assert mul(order,g,q) is None
        for ell in sorted(remaining):
            if order%ell:
                continue
            multiple=mul(order//ell,g,q)
            if multiple is not None:
                proofs[ell]={"q":q,"group_order":order,"multiple":multiple}
                remaining.remove(ell)
        if not remaining:
            break
    return proofs


def combine(m,indices,k,values):
    g=gcd(m,k)
    new=lcm(m,k)
    inv=pow(m//g,-1,k//g)
    return new,sorted({i+m*((j-i)//g*inv%(k//g)) for i in indices for j in values if (j-i)%g==0})


def sift(P,Q,pt,places,five,proofs):
    trials=[]
    for p,group_order in places:
        if any(l not in proofs for l in factorint(group_order)):
            continue
        k,allowed=indices(P,Q,pt,p,five)
        assert group_order%k==0
        trials.append((Fraction(len(allowed),k),p,k,allowed,group_order))
    m,rows=1,[0]
    used=[]
    for _,p,k,vals,ambient_order in sorted(trials):
        if len(rows)*len(vals)>250000:
            continue
        new,candidates=combine(m,rows,k,vals)
        if len(candidates)*m>=len(rows)*new:
            continue
        used.append({"p":p,"group_order":ambient_order,"point_order":k,"indices":vals,
                     "combined_modulus":new,"surviving_classes":len(candidates)})
        m,rows=new,candidates
        if not rows:
            break
    return {"closed":not rows,"modulus":m,"surviving_classes":len(rows),"places":used}


def controls():
    P,Q=1,9**6-7**6
    pt=(Fraction(Q,49),Fraction(Q*9**3,7**3))
    n=P*Q**2
    assert pt[1]**2==pt[0]**3+n and reduction(pt,7) is None
    for p in primerange(5,60):
        if 6*n%p:
            k,vals=indices(P,Q,pt,p,False)
            assert 1%k in vals
            assert reduction(add_points((0,0,n),pt,pt),p)==mul(2,reduction(pt,p),p)
    assert combine(4,[1,3],6,[2,4])==(12,[])


def run(source):
    cases=[]
    for r in source["fibers"]:
        for chart in r.get("elliptic",{}).get("models",[]):
            if (chart.get("rank")!=[1,1] or chart["torsion_order"]!=1 or
                chart["order"]!=[2,1,0] or chart["scale"]!=1 or not chart["known_free_points"]):
                continue
            P,Q=r["P"],r["Q"]
            n=P*Q**2
            point=tuple(map(Fraction,chart["known_free_points"][0]))
            assert point[1]**2==point[0]**3+n==point[0]**3+int(chart["constant"])
            places=[(p,order_of_curve(n,p)) for p in primerange(5,128) if 6*n%p]
            needed={l for _,order in places for l in factorint(order)}
            proofs=saturation(n,point,needed)
            cases.append({"triple":r["triple"],"pair":r["pair"],"P":P,"Q":Q,"point":list(map(str,point)),
                          "saturation_witnesses":proofs,"uncertified_primes":sorted(needed-set(proofs)),
                          "all_projective_points":sift(P,Q,point,places,False,proofs),
                          "five_units_at_31":sift(P,Q,point,places,True,proofs)})
    return cases


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DATA/"three_two_blocks.json")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    controls()
    cases=run(json.loads(a.input.read_text(encoding="utf-8")))
    a.out.write_text(json.dumps(cases,indent=2)+"\n",encoding="utf-8",newline="\n")
    for r in cases:
        print(r["triple"],r["pair"],r["all_projective_points"]["closed"],r["five_units_at_31"]["closed"])
