"""Audit the product Mordell quotient of weighted sextic fibers."""
import argparse
import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations
from math import gcd, prod
from pathlib import Path

from audit_linked_sixth_product import factors
from audit_single_cube_seeds import cube_root
from construct_three_two_blocks import read_group
from reverse_projective_blocks import certified_prime
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import certify_candidate
from verify_k3_cubic_rank import cubic_image_dimensions

DATA=Path(__file__).with_name("data")


def model(P,Q):
    assert P>0 and Q>0
    support=Counter(factors(P))
    support.update(factors(Q))
    assert all(certified_prime(p) for p in support)
    scale=prod(p**(e//3) for p,e in support.items())
    reduced={p:e%3 for p,e in support.items() if e%3}
    d=4*P*Q//scale**3
    assert d==4*prod(p**e for p,e in reduced.items())
    dimensions=cubic_image_dimensions(reduced) if reduced and 3 not in reduced else None
    return d,scale,dimensions


def forward(P,Q,u,v,scale):
    assert P*u**3+Q*v**3==1
    raw=4*P*Q
    return Fraction(-raw,scale**2)*u*v,Fraction(raw,scale**3)*(P*u**3-Q*v**3)


def inverse(P,Q,point,scale):
    if point is None:
        return None
    _,y=point
    d=4*P*Q
    y=y*scale**3
    u=cube_root((d+y)/Fraction(2*d*P))
    v=cube_root((d-y)/Fraction(2*d*Q))
    if u is None or v is None:
        return None
    assert point==forward(P,Q,u,v,scale)
    return u,v


def points_to_check(group,d,bound):
    torsion=[None,*[tuple(map(Fraction,pt)) for pt in group.get("torsion",[])]]
    basis=[tuple(map(Fraction,pt)) for pt in group.get("known_free_points",[])]
    coeff=(0,0,d*d)
    free={None}
    for pt in basis:
        cur=None
        for _ in range(bound):
            cur=add_points(coeff,cur,pt)
            free.update((cur,(cur[0],-cur[1])))
    for a,b in combinations(basis,2):
        free.add(add_points(coeff,a,b))
        free.add(add_points(coeff,a,(b[0],-b[1])))
    return {add_points(coeff,t,g) for t in torsion for g in free}


def examine(row,gp,seconds,bound):
    P,Q=row["P"],row["Q"]
    d,scale,dimensions=model(P,Q)
    group=read_group(gp,d*d,seconds)
    if dimensions and group.get("rank"):
        assert sum(dimensions)-1>=group["rank"][0]
    points=points_to_check(group,d,bound)
    cubics=set()
    squares=set()
    witnesses=set()
    for pt in points:
        result=inverse(P,Q,pt,scale)
        if result is None or not all(result):
            continue
        cubics.add(result)
        u,v=result
        if u>0 and v>0:
            squares.add((u,v,bool(square_root(u)),bool(square_root(v))))
            t,s=square_root(u),square_root(v)
            if t and s:
                legs=(*(i*t for i in row["triple"]),*(i*s for i in row["pair"]))
                witnesses.add(certify_candidate((Fraction(1),*legs[:3]),legs[3:]))
    return {"triple":row["triple"],"pair":row["pair"],"P":P,"Q":Q,"scale":scale,
            "mordell_constant":str(d*d),"image_upper_dimensions":dimensions,
            "rank_upper_from_three_isogeny":sum(dimensions)-1 if dimensions else None,
            "group":group,"points_checked":len(points),
            "all_height_closed":group.get("rank")==[0,0] and not witnesses,
            "signed_cubics":[list(map(str,pt)) for pt in sorted(cubics)],
            "positive_cubics":[[str(u),str(v),a,b] for u,v,a,b in sorted(squares)],
            "counterexamples":sorted(witnesses)}


def controls():
    examples=((244,9,Fraction(4,25),Fraction(1,25)),(1952,9,Fraction(2,25),Fraction(1,25)),
              (1,2,Fraction(-1),Fraction(1)))
    for P,Q,u,v in examples:
        d,scale,_=model(P,Q)
        pt=forward(P,Q,u,v,scale)
        X,Y=pt
        assert Y**2==X**3+d*d
        assert inverse(P,Q,pt,scale)==(u,v)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DATA/"three_two_blocks.json")
    p.add_argument("--seconds",type=int,default=6)
    p.add_argument("--multiples",type=int,default=12)
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.seconds,a.multiples)<1:
        p.error("positive bounds are required")
    controls()
    rows=json.loads(a.input.read_text(encoding="utf-8"))["fibers"]
    groups=[]
    gp=a.gp.resolve()
    with ThreadPoolExecutor(6) as pool:
        for i,value in enumerate(pool.map(lambda r:examine(r,gp,a.seconds,a.multiples),rows),1):
            groups.append(value)
            if value["all_height_closed"] or value["positive_cubics"]:
                print(i,value["triple"],value["pair"],value["all_height_closed"],
                      len(value["positive_cubics"]),flush=True)
    report={"seconds":a.seconds,"multiples":a.multiples,"curves":groups}
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
