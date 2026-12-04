"""Use the product quotient and a three-isogeny bound to close rank-two fibers."""
import argparse
import json
from fractions import Fraction
from functools import cache
from math import gcd
from pathlib import Path

from sympy import factorint, primerange

from audit_three_two_product_quotient import forward, model
from close_geometric_complementary_quotient import summarize_table
from construct_geometric_three_two import independence, orbit
from extend_geometric_three_two import compatible, compatible_reduced
from sieve_three_two_rank_one import add, mul, order_of_curve, reduction

DATA=Path(__file__).with_name("data")


def finite_image(P,Q,k,p):
    groups={}
    for t in range(p):
        groups.setdefault(pow(t,6,p),set()).add(t*t%p)
    target={None} if -P*pow(Q,-1,p)%p in groups else set()
    d=4*P*Q
    x_factor=-d*pow(k,-2,p)%p
    y_factor=d*pow(k,-3,p)%p
    for a,squares in groups.items():
        b=(1-P*a)*pow(Q,-1,p)%p
        if b in groups:
            y=y_factor*(P*a-Q*b)%p
            target.update((x_factor*u*v%p,y) for u in squares for v in groups[b])
    return target


def tables(row,n,d,k,points,limit):
    by_torsion=[[] for _ in range(3)]
    torsion_order_witness={}
    for p in primerange(5,limit+1):
        if not 6*n%p:
            continue
        if gcd(*torsion_order_witness.values())!=3:
            torsion_order_witness[p]=order_of_curve(n,p)
        allowed=finite_image(row["P"],row["Q"],k,p)
        g,h=(orbit(reduction(v,p),p) for v in points)
        for shift,off in enumerate((None,(0,d%p),(0,-d%p))):
            translated=[add(x,off,p) for x in g]
            labels=[(i,j) for i,a in enumerate(translated) for j,b in enumerate(h)
                    if add(a,b,p) in allowed]
            by_torsion[shift].append((p,len(g),len(h),labels))
    return torsion_order_witness,by_torsion


def eliminate(tables):
    if compatible_reduced(tables,100_000)["status"]!="incompatible_tables":
        return None
    chosen=tables
    for p,_,_,_ in reversed(tables):
        fewer=[v for v in chosen if v[0]!=p]
        if fewer and compatible_reduced(fewer,100_000)["status"]=="incompatible_tables":
            chosen=fewer
    replay=compatible(chosen,1_000_000)
    assert replay["status"]=="entire_subgroup_excluded"
    return chosen,replay


@cache
def multiples_mod(n_mod,p,ell):
    squares={}
    for y in range(p):
        squares.setdefault(y*y%p,[]).append(y)
    return {None}|{mul(ell,(x,y),p) for x in range(p)
                   for y in squares.get((x*x*x+n_mod)%p,())}


def saturation(n,d,points,ell):
    # Projective lines test nonzero free coefficients, plus all torsion
    # offsets when ell is 3. The torsion is already included in the subgroup.
    labels={(a,b,t) for a,b in [(1,j) for j in range(ell)]+[(0,1)]
            for t in range(3 if ell==3 else 1)}
    seen=[]
    for p in primerange(5,1500):
        if not 6*n%p:
            continue
        size=order_of_curve(n,p)
        if size%ell:
            continue
        g,h=(reduction(v,p) for v in points)
        image=multiples_mod(n%p,p,ell)
        removed=set()
        for a,b,t in labels:
            v=add(mul(a,g,p),mul(b,h,p),p)
            v=add(v,mul(t,(0,d%p),p),p)
            if v not in image:
                removed.add((a,b,t))
        if removed:
            seen.append({"p":p,"group_order":size,"removed":sorted(removed)})
            labels.difference_update(removed)
        if not labels:
            break
    return {"witnesses":seen,"remaining":sorted(labels)}


def analyze(row,limit):
    x,y,P,Q=(row[v] for v in ("x","y","P","Q"))
    d,k,dims=model(P,Q)
    n=d*d
    rank_upper=sum(dims)-1
    points=[forward(P,Q,Fraction(1,b**4),Fraction(-a*a,b**4),k)
            for b,a in ((x,y),(y,x))]
    ind=independence(n,points)
    log={"x":x,"y":y,"P":P,"Q":Q,"scale":k,"constant":str(n),"dimensions":dims,
         "rank_upper":rank_upper,"points":[list(map(str,pt)) for pt in points],
         "independence":ind,"global_closure":False}
    if rank_upper!=2 and (x,y)!=(798,761):
        return log
    torsion,rows=tables(row,n,d,k,points,limit)
    log["torsion_order_witness"]=torsion
    proofs=[eliminate(group) for group in rows]
    if not all(proofs):
        log["unresolved_torsion_shifts"]=[i for i,r in enumerate(proofs) if r is None]
        return log
    primes=sorted({ell for result,_ in proofs for p,_,_,_ in result
                   for ell in factorint(order_of_curve(n,p))})
    sat={ell:saturation(n,d,points,ell) for ell in primes}
    log["modular"]=[{"torsion_shift":i,"tables":[summarize_table(t) for t in group],"replay":cert}
                    for i,(group,cert) in enumerate(proofs)]
    log["saturation"]=sat
    log["global_closure"]=rank_upper==2 and bool(ind) and gcd(*torsion.values())==3 and all(
        not proof["remaining"] for proof in sat.values())
    return log


def controls():
    P,Q=244,9
    t,s=Fraction(2,5),Fraction(1,5)
    point=forward(P,Q,t*t,s*s,1)
    for p in primerange(5,80):
        if 6*P*Q%p:
            assert reduction(point,p) in finite_image(P,Q,1,p)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DATA/"geometric_complementary_quotient.json")
    p.add_argument("--limit",type=int,default=191)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.limit<5:
        p.error("the good-prime limit must be at least five")
    controls()
    source=json.loads(a.input.read_text(encoding="utf-8"))
    rows=[]
    for row in source["rows"]:
        if row["all_height_closed"]:
            continue
        result=analyze(row,a.limit)
        rows.append(result)
        if "torsion_order_witness" in result:
            print(result["x"],result["y"],result["rank_upper"],result["global_closure"],
                  result.get("unresolved_torsion_shifts"),
                  [k for k,v in result.get("saturation",{}).items() if v["remaining"]],flush=True)
    a.out.write_text(json.dumps({"limit":a.limit,"rows":rows},indent=2)+"\n",encoding="utf-8",newline="\n")
