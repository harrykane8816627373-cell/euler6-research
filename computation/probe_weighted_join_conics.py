"""Find rational conic anchors and check three exact one-cube lifts."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import gcd
from pathlib import Path

from sympy import integer_nthroot

from audit_elliptic_residuals import pari
from audit_split_norm_classes import load
from search_elliptic_quadruples import certify_candidate


def positive_cube(value):
    value=Fraction(value)
    if value<=0:
        return None
    a,ok=integer_nthroot(value.numerator,3)
    b,exact=integer_nthroot(value.denominator,3)
    return Fraction(a,b) if ok and exact else None


def projections(M,K):
    R=3*K*K
    return ((3,3*M),(-M,M*R),(-M,R))


def inverse(M,K,t,y,index):
    if t<=0 or y<=0:
        return None
    if index==0:
        s=positive_cube(Fraction(3*K,y))
        if s is None:
            return None
        c=t*s
    elif index==1:
        s=positive_cube(y/M)
        if s is None:
            return None
        c=t
    else:
        c=positive_cube(y)
        if c is None:
            return None
        s=t
    assert c**6+M*s**6==3*K*K
    return c,s


def point_window(gp,coef,height):
    lead,constant=coef
    code=(f"setrand(1);v=hyperellratpoints(({lead})*x^6+({constant}),{height});"
          "print(apply(row->apply(Str,row),v));quit(0);\n")
    try:
        out=json.loads(pari(gp,code,stack=230_000_000,timeout=35))
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError):
        return {"status":"pari_error"}
    pts=sorted({tuple(map(abs,map(Fraction,row))) for row in out})
    assert all(y*y==lead*t**6+constant and max(t.numerator,t.denominator)<=height for t,y in pts)
    return {"status":"complete","affine_points":[list(map(str,row)) for row in pts]}


def conic(gp,M,K):
    code=f"setrand(1);print(Vec(qfsolve(matdiagonal([1,{M},-{3*K*K}]))));quit(0);\n"
    C,S,Z=map(abs,json.loads(pari(gp,code,stack=160_000_000,timeout=12)))
    assert C*S*Z and C*C+M*S*S==3*K*K*Z*Z
    g=gcd(C,S,Z)
    return C//g,S//g,Z//g


def genuine_solution(row,c,s):
    seed=row["seed"]
    target=row["target"]
    if "numerators" in seed:
        u,v=map(int,seed["numerators"])
        d=int(seed["denominator"])
    else:
        u,v,d=(int(seed[k]) for k in ("u0","v0","d"))
    F,A,B,G,K=(int(target[k]) for k in ("F","A","B","G","K"))
    assert F*F==A*A+B*B and A*B*F==G**3*K
    assert u**6+v**6==int(seed["M"])*d**6
    coords=(Fraction(F),Fraction(A),Fraction(B),G*c)
    return certify_candidate(coords,(Fraction(G*u,d)*s,Fraction(G*v,d)*s))


def controls(gp):
    c,s,z,K,M=1,1,7,85,2550042074
    assert c**6+M*s**6==3*K*K*z**6
    assert conic(gp,M,K)
    pts=((Fraction(c,s),Fraction(3*K*z**3,s**3)),
         (Fraction(c,z),Fraction(M*s**3,z**3)),
         (Fraction(s,z),Fraction(c**3,z**3)))
    for i,((t,y),(a,b)) in enumerate(zip(pts,projections(M,K))):
        assert y*y==a*t**6+b and inverse(M,K,t,y,i)==(Fraction(c,z),Fraction(s,z))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--height",type=int,default=2000000)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.height<1:
        parser.error("use a positive height")
    controls(args.gp)
    rows=[r for f in ("compact_sqrt3_joins.json","unobstructed_sqrt3_joins.json")
          for r in load(f)["unobstructed_joins"]]
    results=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs=[]
        for row in rows:
            M=int(row["seed"]["M"])
            K=int(row["target"]["K"])
            base=pool.submit(conic,args.gp,M,K)
            checks=[pool.submit(point_window,args.gp,p,args.height) for p in projections(M,K)]
            jobs.append((row,base,checks))
        for row,base,checks in jobs:
            M=int(row["seed"]["M"])
            target=row["target"]
            K=int(target["K"])
            tag=[target["m"],target["n"]]
            anchor=base.result()
            windows=[job.result() for job in checks]
            hits=[]
            for i,w in enumerate(windows):
                for point in w.get("affine_points",[]):
                    fitted=inverse(M,K,*map(Fraction,point),i)
                    if fitted:
                        hits.append(genuine_solution(row,*fitted))
            results.append({"tag":tag,"M":str(M),"K":str(K),"conic_anchor":list(map(str,anchor)),
                            "windows":windows,"five_term_hits":hits})
            print(tag,[len(w.get("affine_points",[])) if w["status"]=="complete" else w["status"]
                       for w in windows],flush=True)
    args.out.write_text(json.dumps({"height":args.height,"projection_order":["c/s","c/z","s/z"],
                                    "rows":results},indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
