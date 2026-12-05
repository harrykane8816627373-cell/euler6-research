"""Probe the fully local joins via their common triangle-square curve and elliptic quotients."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import permutations
from pathlib import Path

from sympy import integer_nthroot

from audit_elliptic_residuals import pari
from audit_split_norm_classes import load
from audit_ternary_sixth_frontier import rank_and_torsion, reduced_mordell_constant
from search_elliptic_quadruples import certify_candidate


def scale_from_point(K,y):
    value=Fraction(3*K)/y
    a,r=integer_nthroot(value.numerator,3)
    b,s=integer_nthroot(value.denominator,3)
    return Fraction(a,b) if r and s else None


def curve_window(gp,M,height,timeout):
    try:
        data=json.loads(pari(gp,f"v=hyperellratpoints(3*x^6+3*{M},{height});"
                                "print(apply(z->[Str(z[1]),Str(z[2])],v));quit(0);\n",
                             stack=200_000_000,timeout=timeout))
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError):
        return {"status":"pari_error"}
    pairs=sorted({(abs(Fraction(t)),abs(Fraction(y))) for t,y in data})
    assert all(y*y==3*(t**6+M) and max(abs(t.numerator),t.denominator)<=height for t,y in pairs)
    return {"status":"complete","points":[list(map(str,row)) for row in pairs]}


def model_jobs(M,links):
    common=[("common",D) for D in (27*M,27*M**2)]
    distinct={D for _,D in common}
    for t in links:
        R=int(t["R"])
        for order in permutations((1,M,-R)):
            D=reduced_mordell_constant(*order)
            if D in distinct:
                continue
            distinct.add(D)
            yield {"target":t["tag"],"coefficients":list(map(str,order)),"constant":str(D)}
    for label,D in common:
        yield {"target":label,"constant":str(D)}


def rank_one_coordinates(gp,D):
    code=(f"default(factor_proven,1);setrand(1);E=ellinit([0,{D}]);r=ellrank(E,1);"
          "print([r[1..3],apply(p->apply(Str,p),r[4])]);quit(0);\n")
    try:
        bound,points=json.loads(pari(gp,code,stack=350_000_000,timeout=12))
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError):
        return {"status":"pari_error"}
    assert all(y*y==x**3+D for x,y in (map(Fraction,point) for point in points))
    return {"status":"complete","rank_reading":bound,"coordinates":points}


def recover(row,seed,point):
    t,y=map(Fraction,point)
    if t<=0 or y<=0:
        return None
    F,A,B,G,K=(row[k] for k in ("F","A","B","G","K"))
    s=scale_from_point(K,y)
    if s is None:
        return None
    d=int(seed["denominator"])
    u,v=map(int,seed["numerators"])
    c=t*s
    assert c**6+int(seed["M"])*s**6==3*K*K
    coords=(Fraction(F),Fraction(A),Fraction(B),G*c)
    return certify_candidate(coords,(G*s*u/d,G*s*v/d))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bank",type=Path,required=True)
    parser.add_argument("--match",type=Path,required=True)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--height",type=int,default=1000000)
    parser.add_argument("--time-bound",type=float,default=6)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.height,args.time_bound)<1:
        parser.error("use positive bounds")
    assert scale_from_point(1,Fraction(3))==1
    bank=json.loads(args.bank.read_text(encoding="utf-8"))
    joins=json.loads(args.match.read_text(encoding="utf-8"))
    known={tuple((x["m"],x["n"])):x for f in ("constructive_attachment_inputs.json","triangle_crt_pool.json")
           for x in load(f)["triangle_pool"]}
    allseeds=bank["small_bank"]+[s for group in bank["two_divisor_bank"] for s in group["seeds"]]
    seeds={s["M"]:s for s in allseeds}
    output=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for candidate in joins["current_seeds"]:
            links=[t for t in candidate["matches"] if t["fully_locally_soluble"] and t["source"]=="triangle"]
            if not links:
                continue
            M=int(candidate["M"])
            assert all(3*known[tuple(t["tag"])]["K"]**2==int(t["R"]) for t in links)
            jobs=list(model_jobs(M,links))
            future=[pool.submit(rank_and_torsion,args.gp,int(j["constant"]),args.time_bound) for j in jobs]
            pts=curve_window(args.gp,M,args.height,45)
            for j,res in zip(jobs,future):
                j["result"]=res.result()
            extra=[(j,pool.submit(rank_one_coordinates,args.gp,int(j["constant"])))
                   for j in jobs if isinstance(j["result"],list) and j["result"][:2]==[1,1]]
            for j,res in extra:
                j["rank_one_coordinate_probe"]=res.result()
            exact=[]
            for t in links:
                row=known[tuple(t["tag"])]
                exact.extend(sol for point in pts.get("points",[]) if (sol:=recover(row,seeds[str(M)],point)))
            output.append({"M":str(M),"known_triangle_targets":links,"common_square_curve_window":pts,
                           "elliptic_trials":jobs,"five_term_hits":exact})
    report={"height":args.height,"rank_timeout":args.time_bound,"reports":output}
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print([(row["M"],row["common_square_curve_window"],len(row["five_term_hits"])) for row in output],flush=True)


if __name__=="__main__":
    main()
