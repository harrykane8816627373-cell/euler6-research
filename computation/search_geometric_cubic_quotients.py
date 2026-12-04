"""Search the cubic quotient of the geometric 3+2 family by exact ratio lattices."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, isqrt
from pathlib import Path

from sympy import integer_nthroot, primerange

from audit_geometric_third_direction import primitive_vectors, unit_roots_of_one
from audit_linked_sixth_product import factors
from audit_single_cube_seeds import cube_root
from reverse_unit_owners import merge
from search_conic_pencil import square_root
from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import reduce_basis

DATA=Path(__file__).with_name("data")


def support_lattice(P,Q,x,y):
    chart=(1,[0])
    places=[]
    for p,e in sorted(factors(P).items()):
        # The geometric support can contain primes to powers higher than one.
        # A nonzero exponent modulo three enforces a unit ratio at this prime.
        e%=3
        if not e:
            continue
        assert p>=5 and gcd(p,Q*x*y)==1
        m=p**e
        known=-x**4*pow(y,-2,m)%m
        roots=sorted({known*r*r%m for r in unit_roots_of_one(p,e)})
        assert all((r**3-Q)%m==0 for r in roots)
        chart=merge(chart,m,roots)
        places.append([p,e,len(roots)])
    return chart,places


@cache
def finite_cubes(p):
    return {x**3%p for x in range(p)}


def good_places(P,Q,chart,cap):
    probes=[]
    for p in primerange(7,300):
        if P*Q%p==0 or p%3!=1 or pow(P,(p-1)//3,p)==1:
            # Keep the legitimate V=0 chart if P is a cube.
            continue
        cubes=finite_cubes(p)
        u={P*x%p for x in cubes}
        allowed=[r for r in range(p) if (r**3-Q)%p in u]
        probes.append((Fraction(len(allowed),p),p,allowed))
    used=[]
    for _,p,roots in sorted(probes):
        if len(chart[1])*len(roots)>cap:
            continue
        chart=merge(chart,p,roots)
        used.append([p,len(roots)])
    return chart,used


def check_hits(P,Q,x,y,hit):
    w,u,v=hit
    assert P*u**3+Q*v**3==w**3
    t,s=square_root(Fraction(u,w)),square_root(Fraction(v,w))
    if t is not None and s is not None:
        legs=(x*x*t,x*y*t,y*y*t,x*s,y*s)
        return certify_candidate((Fraction(1),*legs[:3]),legs[3:])
    return None


def scan(row,cap,budget,height_cap):
    P,Q,x,y=(row[k] for k in ("P","Q","x","y"))
    # A primitive cubic solution has gcd(W,V) supported only on
    # primes with exponent at least 3 in P. Dividing out the coefficient
    # cubes first makes the two enumerated coordinates coprime.
    cube_scale=1
    for p,e in factors(P).items():
        cube_scale*=p**(e//3)
    reduced=P//cube_scale**3
    chart,support=support_lattice(P,Q,x,y)
    (m,roots),places=good_places(reduced,Q,chart,cap)
    height=min(height_cap,max(1024,isqrt(m*budget//max(1,len(roots)))))
    counts=Counter()
    hits=[]
    certificates=[]
    for sign in (1,-1):
        for root in roots:
            for a,v in primitive_vectors(m,sign*root % m,height):
                w=sign*a
                counts["ratios"]+=1
                c,r=divmod(w**3-Q*v**3,reduced)
                assert r==0
                if not c:
                    continue
                u,exact=integer_nthroot(abs(c),3)
                if exact:
                    u=Fraction(int(u if c>0 else -u),cube_scale)
                    assert P*u**3+Q*v**3==w**3
                    hits.append([w,str(u),v])
                    proof=check_hits(P,Q,x,y,(w,u,v))
                    if proof:
                        certificates.append(proof)
    return {"x":x,"y":y,"reduced_weight":str(reduced),"cube_scale":cube_scale,
            "ratio_height":height,"modulus":str(m),"lattices":len(roots),"support":support,
            "good_places":places,"counts":dict(counts),"cubic_points":hits,"counterexamples":certificates}


def controls():
    x,y=14,3
    Q=x**6+y**6
    P=x**12+x**6*y**6+y**12
    (m,roots),_=support_lattice(P,Q,x,y)
    assert all(pow(z,3,m)==Q%m for z in roots) and m>1
    # One exact nonzero lift with a denominator in the first scale.
    P,Q=244,9
    w,u,v=25,4,1
    assert P*u**3+Q*v**3==w**3
    assert square_root(Fraction(u,w))==Fraction(2,5)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DATA/"geometric_three_two_frontier.json")
    p.add_argument("--class-cap",type=int,default=24000)
    p.add_argument("--ratio-budget",type=int,default=16000)
    p.add_argument("--height-cap",type=int,default=10**22)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.class_cap,a.ratio_budget,a.height_cap)<1:
        p.error("bounds must be positive")
    controls()
    rows=[]
    for row in json.loads(a.input.read_text(encoding="utf-8"))["seeds"]:
        result=scan(row,a.class_cap,a.ratio_budget,a.height_cap)
        rows.append(result)
        print(row["x"],row["y"],result["ratio_height"],len(result["cubic_points"]),flush=True)
    report={"class_cap":a.class_cap,"ratio_budget":a.ratio_budget,"height_cap":a.height_cap,"rows":rows}
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
