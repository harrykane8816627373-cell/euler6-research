"""Look for points realizing the negative reciprocal dyadic Selmer line."""
import argparse
import json
from math import gcd
from pathlib import Path

from sympy import factorint, integer_nthroot, legendre_symbol

from audit_elliptic_residuals import pari
from sieve_shared_reciprocal_classes import DATA


def eligible(D,support,cap):
    """Necessary conditions for a^2-2m(mb^3)^2=-D when b is odd."""
    output=[]
    for m in range(1,cap+1,4):
        if gcd(m,6*D)>1:
            continue
        if any(e>1 or legendre_symbol(-D,p)!=1 for p,e in factorint(m).items()):
            continue
        if any(e%2 and legendre_symbol(2*m,p)!=1 for p,e in support.items()):
            continue
        output.append(m)
    return output


def norm_packets(gp,D,shapes):
    if not shapes:
        return {}
    # The radicand is 2 modulo 4, so 1,sqrt(2m) is an integral basis.
    pairs="[{}]".format(",".join(map(str,shapes)))
    code=f"""default(factor_proven,1);setrand(1);
pair(u)={{u=lift(u);[polcoef(u,0),polcoef(u,1)]}};
packet(m)={{my(B,U);
 B=bnfinit(x^2-2*m,1);
 if(bnfcertify(B)!=1,error("uncertified quadratic field"));
 U=B.fu[1];if(norm(U)==-1,U=U^2);
 [m,apply(abs,pair(U)),apply(pair,bnfisintnorm(B,-{D}))]
}};
foreach({pairs},m,print(packet(m)));quit(0);
"""
    rows=[json.loads(line) for line in pari(gp,code,stack=192_000_000,timeout=100).splitlines()]
    assert [r[0] for r in rows]==shapes
    return {m:(unit,seeds) for m,unit,seeds in rows}


def step(point,unit,d):
    a,b=point
    c,e=unit
    return a*c+d*b*e,a*e+b*c


def minimum(point,unit,reverse,d):
    # For negative norm, |b| is proportional to |alpha| + D/|alpha|.
    # This quantity is strictly convex in the exponent of the positive unit.
    while True:
        neighbor=min((step(point,unit,d),step(point,reverse,d)),key=lambda p:abs(p[1]))
        if abs(neighbor[1])>=abs(point[1]):
            return point
        point=neighbor


def search_packet(D,m,unit,seeds,cap):
    d=2*m
    assert unit[0]>1 and unit[1]>0 and unit[0]**2-d*unit[1]**2==1
    inverse=(unit[0],-unit[1])
    maximum=m*cap**3
    hits=set()
    tried=0

    def check(point):
        nonlocal tried
        a,b=map(abs,point)
        tried+=1
        if b%m or (b//m)%2==0:
            return
        q,exact=integer_nthroot(b//m,3)
        if exact:
            X,Y=2*m*int(q)**2,2*a
            assert X**3-Y**2==4*D
            hits.add((str(X),str(Y)))

    for seed in seeds:
        assert seed[0]**2-d*seed[1]**2==-D
        base=minimum(seed,unit,inverse,d)
        if abs(base[1])>maximum:
            continue
        check(base)
        for direction in (unit,inverse):
            pt=step(base,direction,d)
            while abs(pt[1])<=maximum:
                check(pt)
                pt=step(pt,direction,d)
    return {"m":m,"unit":list(map(str,unit)),"norm_orbit_representatives":len(seeds),
            "checked_orbit_elements":tried,"elliptic_points":sorted(hits)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--shape-cap",type=int,default=50_000)
    parser.add_argument("--cube-base-cap",type=int,default=10**60)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.shape_cap,args.cube_base_cap)<1:
        parser.error("bounds must be positive")
    gp=args.gp.resolve()
    unit,seeds=norm_packets(gp,1,[1])[1]
    assert ("2","2") in search_packet(1,1,unit,seeds,27)["elliptic_points"]
    source=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))
    rows=[]
    for row in source["known_classes_and_frobenius"]:
        D=int(row["radicand"])//4
        support={int(p):e for p,e in row["support"]}
        shapes=eligible(D,support,args.shape_cap)
        packets=norm_packets(gp,D,shapes)
        searches=[search_packet(D,m,*packets[m],args.cube_base_cap) for m in shapes]
        rows.append({"parameters":row["parameters"],"searched_shapes":searches})
        print(row["parameters"],len(shapes),sum(r["checked_orbit_elements"] for r in searches),
              [pt for r in searches for pt in r["elliptic_points"]],flush=True)
    output={"shape_cap":args.shape_cap,"cube_base_cap":str(args.cube_base_cap),"rows":rows}
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
