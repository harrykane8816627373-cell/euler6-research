"""Use the reciprocal elliptic quotient with denominator T*F on the open geometric fibers."""
import argparse
import json
from fractions import Fraction
from math import prod
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

from sympy import primerange

from audit_linked_sixth_product import factors
from close_geometric_complementary_quotient import obstruction, rank_interval
from construct_geometric_three_two import independence
from sieve_three_two_rank_one import order_of_curve, reduction

DATA=Path(__file__).with_name("data")


def finite_image(P,Q,k,p):
    powers={}
    for t in range(p):
        powers.setdefault(pow(t,6,p),set()).add((t*t%p,pow(t,3,p)))
    possible=set()
    # F=0 and T=0 are distinct projective charts that both map to infinity.
    if Q%p in powers or -P*pow(Q,-1,p)%p in powers:
        possible.add(None)
    factor_x=Q**2*pow(k,-2,p)
    factor_y=Q**2*pow(k,-3,p)
    inverse_Q=pow(Q,-1,p)
    for t6,roots in powers.items():
        if t6==0:
            continue
        s6=(1-P*t6)*inverse_Q%p
        for s2,_ in powers.get(s6,()):
            for t2,t3 in roots:
                xx=factor_x*s2*s2*pow(t2,-1,p)%p
                yy=factor_y*(P*t6+1)*pow(t3,-1,p)%p
                possible.add((xx,yy))
    return possible


def distinguish_at_good_prime(models):
    witnesses=[]
    for i,(name,n) in enumerate(models):
        for other,m in models[i+1:]:
            for p in primerange(5,300):
                if 6*n*m%p==0:
                    continue
                counts=[order_of_curve(n,p),order_of_curve(m,p)]
                if counts[0]!=counts[1]:
                    witnesses.append({"models":[name,other],"p":p,"group_orders":counts})
                    break
    return witnesses


def study(row,gp,limit):
    x,y,P,Q=(row[v] for v in ("x","y","P","Q"))
    n=4*P*Q**4
    scale=prod(p**(e//6) for p,e in factors(n).items())
    n//=scale**6
    points=[(Fraction(Q**2*a**4,scale**2*b**4),Fraction(Q**2*(P+b**12),scale**3*b**6))
            for a,b in ((x,y),(y,x))]
    assert all(y*y==x**3+n for x,y in points)
    proof=obstruction(P,Q,n,scale,points,limit,finite_image)
    independent=independence(n,points)
    result={"parameters":[x,y],"constant":str(n),"scale":scale,"points":[list(map(str,pt)) for pt in points],
            "independence":independent,"obstruction":proof}
    if proof.get("saturated_at_required_primes") and independent:
        result["necessary_rank_if_positive"]=3
    if gp:
        result["rank_probe"]=rank_interval(n,points,gp,18)
    result["closed"]=result.get("necessary_rank_if_positive")==3 and result.get("rank_probe",{}).get("interval")==[2,2]
    return result


def controls():
    P,Q=244,9
    t,s,f=2,1,5
    assert P*t**6+Q*s**6==f**6
    point=(Fraction(Q**2*s**4,(t*f)**2),Fraction(Q**2*(P*t**6+f**6),(t*f)**3))
    n=4*P*Q**4
    assert point[1]**2==point[0]**3+n
    for p in primerange(5,95):
        if n%p:
            got=finite_image(P,Q,1,p)
            want={None} if any((P+Q*pow(s,6,p))%p==0 or (Q*pow(s,6,p)-1)%p==0
                                for s in range(p)) else set()
            for t in range(1,p):
                for s in range(p):
                    if (P*t**6+Q*s**6-1)%p==0:
                        want.add((Q*Q*s**4*pow(t,-2,p)%p,Q*Q*(P*t**6+1)*pow(t,-3,p)%p))
            assert got==want and reduction(point,p) in got


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--limit",type=int,default=211)
    p.add_argument("--gp",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.limit<5:
        p.error("the good-prime limit must be at least five")
    controls()
    data=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))
    rows=[row for row in data["rows"] if not row["global_closure"]]
    gp=a.gp.resolve() if a.gp else None
    with ThreadPoolExecutor(4) as pool:
        results=list(pool.map(lambda r:study(r,gp,a.limit),rows))
    for r in results:
        print(r["parameters"],r.get("necessary_rank_if_positive"),r.get("rank_probe"),r["closed"])
    anchor=next(row for row in results if row["parameters"]==[798,761])
    product_row=next(r for r in rows if (r["x"],r["y"])==(798,761))
    complementary=json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))
    old=next(r for r in complementary["rows"] if (r["x"],r["y"])==(798,761))
    models=[(label,int(row["constant"])) for label,row in
            (("product",product_row),("complementary",old),("reciprocal",anchor))]
    distinct=distinguish_at_good_prime(models)
    assert len(distinct)==3
    report={"limit":a.limit,"rows":results,"anchor_nonisogenous":distinct}
    if gp:
        report["rank_probes_seconds"]=18
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
