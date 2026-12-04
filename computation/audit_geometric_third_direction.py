"""Certify a necessary third Mordell direction and search its signed sextic chart."""
import argparse
import json
import subprocess
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, primerange, sqrt_mod

from audit_elliptic_residuals import pari
from audit_linked_sixth_product import factors, sixth_root
from construct_geometric_three_two import add, mul, order_of_curve, reduction
from reverse_unit_owners import merge
from search_cube_ratio_lattices import append_good_places
from search_transposed_sextic import rectangle_lines
from sieve_gaussian_ratio_lattices import reduce_basis

DATA=Path(__file__).with_name("data")


def saturation_at(ell,n,points):
    lines={(1,b) for b in range(ell)}|{(0,1)}
    witnesses=[]
    for p in primerange(5,1000):
        if p==ell or 6*n%p==0:
            continue
        size=order_of_curve(n,p)
        if size%ell:
            continue
        g,h=(mul(size//ell,reduction(pt,p),p) for pt in points)
        removed=sorted((a,b) for a,b in lines if add(mul(a,g,p),mul(b,h,p),p) is not None)
        if removed:
            witnesses.append({"p":p,"group_order":size,"removed_lines":removed})
            lines.difference_update(removed)
        if not lines:
            break
    return {"witnesses":witnesses,"remaining_lines":sorted(lines)}


def unit_roots_of_one(p,e):
    roots={1,p-1}
    if p%3==1:
        s=int(sqrt_mod(-3,p))
        w=(-1+s)*pow(2,-1,p)%p
        roots.update(t%p for t in (w,-w,w*w,-w*w))
    assert len(roots)==gcd(6,p-1)
    modulus=p**e
    lifted=[]
    for t in roots:
        for _ in range(e-1):
            t=(t-(t**6-1)*pow(6*t**5,-1,modulus))%modulus
        assert pow(t,6,modulus)==1
        lifted.append(t)
    return lifted


def primitive_vectors(modulus,root,height):
    for a,b,da,db,count in rectangle_lines(*reduce_basis(modulus,root),height,height):
        if a*db==b*da:
            # A whole ray through the origin contains at most one primitive point.
            divisor=gcd(a,b)
            x,y=a//divisor,b//divisor
            if (x-root*y)%modulus==0:
                yield x,y
            continue
        for i in range(count):
            x,y=a+i*da,b+i*db
            if gcd(x,y)==1:
                yield x,y


def signed_chart(row):
    x,y,P,Q=(row[k] for k in ("x","y","P","Q"))
    lattice=1,[0]
    active=[]
    for p,e in sorted(factors(P).items()):
        e%=6
        if not e:
            continue
        assert p>=5 and Q*x*y%p
        m=p**e
        anchor=x*x*pow(y,-1,m)%m
        roots=[anchor*u%m for u in unit_roots_of_one(p,e)]
        assert all((r**6+Q)%m==0 for r in roots)
        lattice=merge(lattice,m,roots)
        active.append([p,e])
    (m,roots,_),extra=append_good_places(1,Q,P,6,(*lattice,active))
    height=min(10**18,max(1024,isqrt(m*4000//max(1,len(roots)))))
    tested=0
    hits=[]
    for root in roots:
        for a,b in primitive_vectors(m,root,height):
            tested+=1
            scale=sixth_root(Fraction(P,a**6+Q*b**6))
            if scale:
                hits.append([str(a*scale),str(b*scale)])
    wanted={(str(x*x),str(y)),(str(y*y),str(x))}
    assert wanted<=set(map(tuple,hits))
    return {"x":x,"y":y,"height":height,"modulus":str(m),"lattices":len(roots),
            "support":active,"extra_places":extra,"primitive_ratios":tested,
            "signed_points":hits,"additional_points":[r for r in hits if tuple(r) not in wanted]}


def rank_probe(row,gp):
    p,q=row["P"],row["Q"]
    support=sorted(set(factors(p))|set(factors(q))|{2,3})
    points=[[int(v) for v in pt] for pt in row["points"]]
    code=(f"setrand(1);addprimes({support});e=ellinit([0,{p*q**2}]);"
          f"iferr(r=ellrank(e,0,{points});print([r[1],r[2],#r[4]]),err,print(errname(err)));quit(0);\n")
    attempts=[]
    for stack in (384000000,768000000):
        try:
            out=pari(gp,code,stack=stack,timeout=40).strip()
            result={"rank":json.loads(out)[:2]} if out.startswith("[") else {"error":out}
        except subprocess.TimeoutExpired:
            result={"status":"timeout"}
        attempts.append({"stack_bytes":stack,"seconds":40,**result})
        if "rank" in result:
            break
    return attempts


def controls():
    for m in range(2,14):
        for t in range(m):
            direct={(a,b) for a in range(1,26) for b in range(1,26) if gcd(a,b)==1 and (a-t*b)%m==0}
            points=list(primitive_vectors(m,t,25))
            assert len(points)==len(set(points)) and set(points)==direct
    for p in (5,7,13,19):
        for e in (1,2):
            assert set(unit_roots_of_one(p,e))=={r for r in range(p**e) if pow(r,6,p**e)==1}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    controls()
    frontier=json.loads((DATA/"geometric_three_two_frontier.json").read_text())["seeds"]
    row=next(r for r in frontier if (r["x"],r["y"])==(294,95))
    obstruction=json.loads((DATA/"geometric_three_two_lift.json").read_text())["unbounded_subgroup"]["all_projective"]
    assert obstruction["uncompressed"]["status"]=="entire_subgroup_excluded"
    n=row["P"]*row["Q"]**2
    points=[tuple(map(Fraction,p)) for p in row["points"]]
    orders={p:order_of_curve(n,p) for p in obstruction["places"]}
    primes=sorted({l for s in orders.values() for l in factorint(s)})
    certificates={l:saturation_at(l,n,points) for l in primes}
    torsion={p:order_of_curve(n,p) for p in (5,31,43)}
    assert gcd(*torsion.values())==1 and all(not c["remaining_lines"] for c in certificates.values())
    charts=[signed_chart(r) for r in frontier]
    result={"parameters":[294,95],"obstruction_group_orders":orders,"torsion":torsion,
            "saturation":certificates,"rank_necessary_if_positive_solution":3,"signed_charts":charts}
    if a.gp:
        result["rank_probes"]=rank_probe(row,a.gp.resolve())
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(len(charts),sum(len(c["additional_points"]) for c in charts))
