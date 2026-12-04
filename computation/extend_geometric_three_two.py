"""Construct a common pair of Mordell indices in all selected finite reductions."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from sympy import primerange

from construct_geometric_three_two import (START, UNITS31, add, certified_prime, directions, factors,
    global_filter, independence, local_signature, orbit, parity_sieve, reduction, signature)


def join(i,m,j,k):
    g=gcd(m,k)
    assert (j-i)%g==0
    return i+m*((j-i)//g*pow(m//g,-1,k//g)%(k//g))


def compatible(tables,limit):
    seen=0
    def visit(i,j,m,n,rest):
        nonlocal seen
        seen+=1
        if seen>limit:
            raise OverflowError
        active=[]
        for p,a,b,vals in rest:
            d,e=gcd(m,a),gcd(n,b)
            eligible=[(v,w) for v,w in vals if (v-i)%d==0 and (w-j)%e==0]
            if not eligible:
                return None
            if d<a or e<b:
                active.append((len(eligible),p,a,b,eligible))
        if not active:
            return i,j,m,n
        _,p,a,b,choices=min(active)
        todo=[(q,u,v,rows) for _,q,u,v,rows in active if q!=p]
        for v,w in choices:
            hit=visit(join(i,m,v,a),join(j,n,w,b),lcm(m,a),lcm(n,b),todo)
            if hit:
                return hit
        return None
    try:
        hit=visit(0,0,1,1,tables)
    except OverflowError:
        return {"status":"node_limit","visited":seen}
    if hit:
        i,j,m,n=hit
        assert all((i%a,j%b) in vals and m%a==0 and n%b==0 for _,a,b,vals in tables)
        return {"status":"compatible","indices":[i,j],"periods":[m,n],"visited":seen,
                "residue_witnesses":[[p,i%a,j%b] for p,a,b,_ in tables]}
    return {"status":"entire_subgroup_excluded","visited":seen}


def compatible_reduced(tables,limit):
    # Pairwise projections remove impossible rows without fixing either integer.
    reduced=[(p,a,b,list(vals)) for p,a,b,vals in tables]
    while True:
        changed=False
        for i,(p,a,b,vs) in enumerate(reduced):
            for q,c,d,ws in reduced:
                if p==q:
                    continue
                u,v=gcd(a,c),gcd(b,d)
                if u*v==1:
                    continue
                supported={(x%u,y%v) for x,y in ws}
                if len(supported)<u*v:
                    keep=[(x,y) for x,y in vs if (x%u,y%v) in supported]
                    changed |= len(keep)!=len(vs)
                    vs=keep
            reduced[i]=(p,a,b,vs)
            if not vs:
                return {"status":"incompatible_tables","empty_place":p}
        if not changed:
            break
    # A residue invisible to every other table can be restored from its representative.
    compact=[]
    original={}
    for p,a,b,vs in reduced:
        u=gcd(a,lcm(*(c for q,c,_,_ in reduced if q!=p)))
        v=gcd(b,lcm(*(d for q,_,d,_ in reduced if q!=p)))
        representatives={}
        for x,y in vs:
            representatives.setdefault((x%u,y%v),(x,y))
        original[p]=(a,b,u,v,representatives)
        compact.append((p,u,v,list(representatives)))
    result=compatible(compact,limit)
    if result["status"]!="compatible":
        return {**result,"status":"incompatible_tables" if result["status"]=="entire_subgroup_excluded" else result["status"]}
    x,y=result["indices"]
    m,n=result["periods"]
    for p,(a,b,u,v,values) in original.items():
        i,j=values[x%u,y%v]
        x,y=join(x,m,i,a),join(y,n,j,b)
        m,n=lcm(m,a),lcm(n,b)
    assert all((x%a,y%b) in vs for _,a,b,vs in tables)
    return {**result,"indices":[x,y],"periods":[m,n],
            "residue_witnesses":[[p,x%a,y%b] for p,a,b,_ in tables]}


def solve(x,y,bound,prime_limit=200,compact=False):
    Q=x**6+y**6
    P=Q*Q-(x*y)**6
    points=[(Fraction(-Q*u*u),Fraction(Q*v**6)) for u,v in ((x,y),(y,x))]
    pars=parity_sieve(P,Q,points,True)
    if not pars["surviving"]:
        return None,"parity"
    if global_filter(P,Q,1,{}) is not None:
        return None,"support_or_good_place"
    assert all(certified_prime(p) for v in (P,Q) for p in factors(v))
    tables=[]
    for p in primerange(5,prime_limit):
        if 6*P*Q%p==0:
            continue
        target=directions(P,Q,p,True)
        g,h=(orbit(reduction(pt,p),p) for pt in points)
        allowed=[(i,j) for i,a in enumerate(g) for j,b in enumerate(h) if add(a,b,p) in target]
        tables.append((p,len(g),len(h),allowed))
    result=compatible_reduced(tables,bound) if compact else compatible(tables,bound)
    if result["status"]=="incompatible_tables":
        result["status"]="entire_subgroup_excluded"
    return {"x":x,"y":y,"P":P,"Q":Q,"points":[list(map(str,pt)) for pt in points],"parity":pars,
            "independence":independence(P*Q**2,points),"compatible_indices":result},result["status"]


def controls():
    from itertools import product
    for vary in range(5):
        rows=[(p,a,b,[(i,j) for i in range(a) for j in range(b) if (i*j+i+2*j+vary)%p<2])
              for p,a,b in ((3,4,2),(5,6,3),(7,3,4))]
        brute=any(all((u%a,v%b) in vals for _,a,b,vals in rows) for u,v in product(range(12),repeat=2))
        assert (compatible(rows,10000)["status"]=="compatible")==brute
        assert (compatible_reduced(rows,10000)["status"]=="compatible")==brute
    assert compatible([(7,2,2,[(0,0)]),(19,4,4,[(1,2)])],100)["status"]=="entire_subgroup_excluded"


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--height",type=int,default=500)
    p.add_argument("--nodes",type=int,default=20000)
    p.add_argument("--prime-limit",type=int,default=200)
    p.add_argument("--compact",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.prime_limit<32 or min(a.height,a.nodes)<1:
        p.error("positive bounds required")
    controls()
    stats=Counter()
    rows=[]
    for x in range(2,a.height+1):
        for y in range(1,x):
            if gcd(x,y)!=1 or x*y%42 or x*y%31==0:
                continue
            stats["inputs"]+=1
            Q=x**6+y**6
            P=Q*Q-(x*y)**6
            if not any((P*i+Q*j)%31==1 for i in UNITS31 for j in UNITS31):
                continue
            stats["five_units_at_31"]+=1
            if not all(local_signature(l,(signature(l,P),signature(l,Q),signature(l,-1))) for l in START):
                continue
            stats["small_places"]+=1
            row,status=solve(x,y,a.nodes,a.prime_limit,a.compact)
            stats[status]+=1
            if row:
                rows.append(row)
    a.out.write_text(json.dumps({"height":a.height,"nodes":a.nodes,"prime_limit":a.prime_limit,"compact":a.compact,"stats":dict(stats),"seeds":rows},
                                indent=2)+"\n",encoding="utf-8",newline="\n")
    print(dict(stats))
