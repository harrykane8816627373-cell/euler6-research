"""Use homogeneous cube-residue lattices to search one coordinate of z0*h^6."""
import argparse
import json
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange

from audit_gaussian_sixth_factor_transfer import norm, powmod, projective_directions
from search_joint_reciprocal_cover import choose_places, lattice_pairs
from search_tangent_covers import multiply
from search_triangle_gaussian_single_square import gaussian_charts, power, recover, support_failure
from sieve_shared_reciprocal_classes import DATA


def signature_table(a,b,p):
    cubes={pow(v,3,p) for v in range(p)}
    directions=set()
    for u,v in projective_directions(p,p):
        r,s=powmod((u,v),6,p)
        if (a*r-b*s)%p in cubes:
            directions.add(u if v else p)
    return directions


def cube_ratio(a,b,p,m):
    cubes={pow(v,3,m) for v in range(m)}
    return any(multiply((a,b),powmod(h,6,m))[0]%m in cubes
               for h in projective_directions(p,m) if norm(h)%p)


def check(a,b,h):
    u,v=multiply((a,b),power(h,6))
    root,exact=integer_nthroot(abs(u),3)
    k=norm(h)
    if exact and root and v and gcd(root,k)==1:
        return Fraction(root,k),Fraction(abs(v),k**3)


def search_chart(a,b,primes,support,budget,lattice_cap,height_cap):
    bad=support_failure(a,b,support)
    if bad:
        return {"anchor":[a,b],"support_obstruction":bad,"hits":[]}
    for p,m in ((2,64),(3,81)):
        if not cube_ratio(a,b,p,m):
            return {"anchor":[a,b],"local_obstruction":{"p":p,"m":m},"hits":[]}
    tables=[]
    forced=[]
    for p in primes:
        directions=signature_table(a,b,p)
        if not directions:
            return {"anchor":[a,b],"local_obstruction":{"p":p,"m":p},"hits":[]}
        if p%4==1 and p not in support and all(z!=p and (z*z+1)%p==0 for z in directions):
            forced.append([p,sorted(directions)])
        tables.append((p,directions))
    modulus,cost,selected=choose_places(tables,lattice_cap)
    chosen=[(p,opts) for p,opts in tables if p in selected]
    rest=sorted(((p,opts) for p,opts in tables if p not in selected),
                key=lambda t:Fraction(len(t[1]),t[0]+1))
    H=min(height_cap,isqrt(budget*modulus//cost))
    cube81={pow(x,3,81) for x in range(81)}
    visited=0
    exact_tests=0
    hits=set()

    def test(u,v):
        nonlocal exact_tests,visited
        if u*u+v*v>H*H or not (u+v)%2:
            return
        visited+=1
        for p,opts in rest:
            z=u*pow(v,-1,p)%p if v%p else p
            if z not in opts:
                return
        if multiply((a,b),powmod((u,v),6,81))[0]%81 not in cube81:
            return
        exact_tests+=1
        pt=check(a,b,(u,v))
        if pt:
            hits.add(pt)

    for u,v in lattice_pairs(chosen,H,modulus):
        test(u,v)
    for u,v in ((1,0),(0,1)):
        if H and all((u if v else p) in opts for p,opts in chosen):
            test(u,v)

    return {"anchor":[a,b],"forced_denominator_primes":forced,"gaussian_height":H,
            "denominator_bound":H*H,"chosen_places":[[p,len(v),p in v] for p,v in chosen],
            "lattice_count":cost,"modulus":str(modulus),
            "primitive_vectors_in_disk":visited,"exact_cube_checks":exact_tests,
            "hits":sorted(hits)}


def controls():
    primes=(7,13,19,31,37)
    for N,answer in ((65,(2,1)),(164634913,
                             (Fraction(44,5),Fraction(117,5)**3))):
        support={int(p):int(e) for p,e in factorint(N).items()}
        found={pt for a,b in gaussian_charts(N,support)
               for pt in search_chart(a,b,primes,support,200,450,25)["hits"]}
        assert answer in found


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=DATA/"screened_triangle_remainders.json")
    parser.add_argument("--prime-limit",type=int,default=400)
    parser.add_argument("--budget",type=int,default=500_000)
    parser.add_argument("--lattice-cap",type=int,default=42_000)
    parser.add_argument("--height-cap",type=int,default=10**8)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.budget,args.lattice_cap,args.height_cap)<1 or args.prime_limit<13:
        parser.error("include prime 13 and use positive bounds")
    controls()
    primes=tuple(p for p in primerange(7,args.prime_limit+1) if p%3==1)
    rows=[]
    for item in json.loads(args.input.read_text(encoding="utf-8"))["triangle_seeds"]:
        N=item["q"]
        support={int(p):e for p,e in item["factors"].items()}
        charts=[]
        for a,b in gaussian_charts(N,support):
            cert=search_chart(a,b,primes,support,args.budget,args.lattice_cap,args.height_cap)
            cert["hits"]=[{"b":str(b),"W":str(w),"seed":recover(item,(b,w))} for b,w in cert["hits"]]
            charts.append(cert)
        counts=[(r["denominator_bound"],r["primitive_vectors_in_disk"],r["exact_cube_checks"],len(r["hits"]))
                for r in charts if "denominator_bound" in r]
        print(item["F"],counts,flush=True)
        rows.append({"F":item["F"],"N":N,"charts":charts})
    args.out.write_text(json.dumps({"prime_limit":args.prime_limit,"budget":args.budget,
                                   "lattice_cap":args.lattice_cap,"height_cap":args.height_cap,"rows":rows},
                                  indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
