"""Search for new product-quotient points using diagonal three-isogeny covers."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path

from sympy import integer_nthroot,nthroot_mod,primerange

from audit_geometric_third_direction import primitive_vectors
from audit_linked_sixth_product import factors
from audit_three_two_product_quotient import model
from reverse_unit_owners import merge
from verify_k3_cubic_rank import cubic_rows

DATA=Path(__file__).with_name("data")


def coefficients(primes,exponents,norm_class):
    raw=[(2*t,0,t+n) for t,n in zip(exponents,norm_class)]
    multipliers=[]
    for col in raw:
        repeat=next(r for r,c in Counter(v%3 for v in col).items() if c>=2)
        multipliers.append(-repeat%3)
    normalized=[prod(p**((e[i]+s)%3) for p,e,s in zip(primes,raw,multipliers)) for i in range(3)]
    scales=[prod(p**((e[i]+s)//3) for p,e,s in zip(primes,raw,multipliers)) for i in range(3)]
    assert all(gcd(normalized[i],normalized[j])==1 for i,j in ((0,1),(0,2),(1,2)))
    return tuple(normalized),scales


def class_specs(P,Q):
    p_factors,q_factors=factors(P),factors(Q)
    support=Counter(p_factors)+Counter(q_factors)
    reduced={p:v%3 for p,v in support.items() if v%3}
    primes=sorted(reduced)
    norm=tuple(reduced[p] for p in primes)
    fixed=tuple((2*p_factors.get(p,0)+q_factors.get(p,0))%3 for p in primes)
    known={tuple((i*a+j*b)%3 for a,b in zip(norm,fixed)) for i,j in product(range(3),repeat=2)}
    equations,_,_,_=cubic_rows(reduced)
    specs=[]
    for vs in product(range(3),repeat=len(primes)):
        if vs in known or any(sum(a*b for a,b in zip(vs,rule))%3 for rule in equations):
            continue
        coeffs,scales=coefficients(primes,vs,norm)
        alpha=prod(p**e for p,e in zip(primes,vs))
        specs.append({"class":vs,"alpha":str(alpha),"coefficients":coeffs,"scales":scales})
    return primes,known,specs


def crt_chart(a,b,c,cap):
    layout=(1,[0])
    atoms=[]
    for p,e in sorted(factors(c).items()):
        modulus=p**e
        target=-b*pow(a,-1,modulus)%modulus
        roots=list(map(int,nthroot_mod(target,3,modulus,all_roots=True)))
        if not roots:
            return layout,atoms,p
        layout=merge(layout,modulus,roots)
        atoms.append([p,e,len(roots)])
    candidates=[]
    for p in primerange(7,420):
        if a*b*c%p==0 or p%3!=1:
            continue
        cubes={pow(t,3,p) for t in range(p)}
        if c*pow(a,-1,p)%p in cubes:
            continue
        vals={c*t%p for t in cubes}
        roots=[t for t in range(p) if (a*t**3+b)%p in vals]
        candidates.append((Fraction(len(roots),p),p,roots))
    for _,p,roots in sorted(candidates):
        if len(layout[1])*len(roots)>cap:
            continue
        layout=merge(layout,p,roots)
        atoms.append([p,1,len(roots)])
    return layout,atoms,None


def scan(abc,cap,budget,bound):
    (modulus,roots),places,bad=crt_chart(*abc,cap)
    report={"coefficients":abc,"modulus":str(modulus),"lattice_count":len(roots),"places":places}
    if bad:
        return {**report,"local_obstruction":bad}
    h=min(bound,max(1024,isqrt(budget*modulus//len(roots))))
    tested=0
    points=[]
    a,b,c=abc
    for sign in (-1,1):
        for root in roots:
            for x,y in primitive_vectors(modulus,sign*root%modulus,h):
                x*=sign
                value,remainder=divmod(a*x**3+b*y**3,c)
                assert remainder==0
                tested+=1
                z,exact=integer_nthroot(abs(value),3)
                if exact:
                    points.append((x,y,int(z if value>=0 else -z)))
    return {**report,"height":h,"tested":tested,"points":points}


def to_point(target,spec,values):
    sorted_abc=tuple(sorted(spec["coefficients"]))
    by_coeff={}
    for i,(coeff,raw) in enumerate(zip(sorted_abc,values)):
        by_coeff.setdefault(coeff,[]).append(raw if i<2 else -raw)
    coords=[by_coeff[c].pop()*(1 if i<2 else -1) for i,c in enumerate(spec["coefficients"])]
    u,v,w=(Fraction(z,s) for z,s in zip(coords,spec["scales"]))
    d,_,_=model(target["P"],target["Q"])
    alpha=int(spec["alpha"])
    assert alpha*u**3+v**3/alpha==Fraction(d,4)*w**3
    if not w:
        return None
    Y=alpha*(2*u/w)**3-d
    X=-4*u*v/(w*w)
    assert Y*Y==X**3+d*d
    return [str(X),str(Y)]


def controls():
    a=(2,5,7)
    result=scan(a,600,200,14)
    assert (1,1,1) in result["points"]
    assert all(2*x**3+5*y**3==7*z**3 for x,y,z in result["points"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--class-cap",type=int,default=16000)
    p.add_argument("--budget",type=int,default=300000)
    p.add_argument("--bound",type=int,default=10**21)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.class_cap,a.budget,a.bound)<1:
        p.error("positive class, budget and height bounds are required")
    controls()
    data=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))
    target=next(row for row in data["rows"] if (row["x"],row["y"])==(798,761))
    assert target["rank_upper"]==3 and not target["saturation"]["3"]["remaining"]
    primes,known,specs=class_specs(target["P"],target["Q"])
    charts={}
    for spec in sorted(specs,key=lambda s:(max(s["coefficients"]),s["coefficients"])):
        opts=tuple(sorted(spec["coefficients"]))
        if opts not in charts:
            out=scan(opts,a.class_cap,a.budget,a.bound)
            charts[opts]=out
            print(opts,out.get("height"),out.get("tested"),len(out.get("points",[])),flush=True)
        spec["mordell_points"]=[q for v in charts[opts].get("points",[]) if (q:=to_point(target,spec,v))]
    result={"class_cap":a.class_cap,"budget":a.budget,"bound":a.bound,"parameters":[798,761],
            "primes":primes,"known_classes":sorted(known),"classes":specs,"charts":list(charts.values())}
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
