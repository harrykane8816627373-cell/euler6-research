"""Check the six j=0 elliptic quotients of the remaining large weighted joins."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from math import gcd
from pathlib import Path

from sympy import primerange

from audit_elliptic_residuals import pari
from audit_imaginary_weighted_joins import DATA
from probe_weighted_join_conics import projections


QUOTIENTS = ((1,"reciprocal"),(0,"direct"),(0,"reciprocal"),(1,"direct"),(2,"direct"),(2,"reciprocal"))


def model(M,K,kf,chart,direction):
    a,b = projections(M,K)[chart]
    if direction=="reciprocal":
        a,b = b,a
    constant = a*a*b
    scale = 1
    for p in sorted({2,3,M//2,*kf}):
        while constant%p**6==0:
            scale *= p
            constant //= p**6
    return a,b,scale,constant


def torsion_control(B):
    """Two good reductions with coprime group orders certify trivial torsion."""
    orders=[]
    for p in primerange(5,150):
        if B%p==0:
            continue
        count=1+p+sum((0 if rhs%p==0 else 1 if pow(rhs%p,(p-1)//2,p)==1 else -1)
                      for x in range(p) for rhs in (x**3+B,))
        orders.append((p,count))
    return next(([list(a),list(b)] for i,a in enumerate(orders)
                 for b in orders[:i] if gcd(a[1],b[1])==1 and a[1]%b[0] and b[1]%a[0]),[])


def audit_model(gp,M,K,kf,chart,direction,timeout,stack):
    a,b,d,B=model(M,K,kf,chart,direction)
    ps=sorted({2,3,M//2,*kf})
    result={"chart":chart+1,"direction":direction,"a":str(a),"b":str(b),"scale":str(d),"B":str(B)}
    command=(f"default(factor_proven,1); S={ps};"
             'for(i=1,#S,if(!isprime(S[i]),error("invalid supporting prime")));'
             "addprimes(S); setrand(1);"
             f"E=ellinit([0,{B}]); L=ellrank(E); T=elltors(E);"
             "print([L[1],L[2],L[3],#L[4],T[1]]); quit(0);\n")
    try:
        low,high,sha,points,torsion=json.loads(pari(gp,command,stack=stack,timeout=timeout))
    except subprocess.TimeoutExpired:
        result["status"]="timeout"
        return result
    except ArithmeticError as e:
        result["status"]="pari_error"
        result["message"]=" ".join(str(e).split())[:320]
        return result
    result.update({"status":"rank_bounds","rank":[low,high],"cassels_rank":sha,
                   "independent_points":points,"torsion_order":torsion})
    if high==0 and torsion==1:
        result["good_reduction_orders"]=torsion_control(B)
        result["status"]="excluded_all_heights"
        selmer=(f"default(factor_proven,1); addprimes({ps}); "
                f"E=ellinit([0,{B}]); print(#ell2cover(E)); quit(0);\n")
        try:
            result["selmer_two_dimension"]=int(pari(gp,selmer,stack=stack,timeout=timeout))
        except (subprocess.TimeoutExpired,ArithmeticError):
            result["selmer_two_dimension"]=None
    return result


def run(row,gp,timeout,stack):
    target=row["target"]
    tag=target["m"],target["n"]
    M,K=int(row["seed"]["M"]),int(target["K"])
    kf={int(p):e for p,e in target["kfac"].items()}
    output=[]
    for chart,direction in QUOTIENTS:
        result=audit_model(gp,M,K,kf,chart,direction,timeout,stack)
        output.append(result)
        print(tag,chart+1,direction,result["status"],result.get("rank",""),flush=True)
        if result["status"]=="excluded_all_heights":
            break
    return {"tag":tag,"M":str(M),"K":str(K),"quotients":output,
            "excluded_all_heights":output[-1]["status"]=="excluded_all_heights"}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--timeout",type=float,default=40)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--stack-mb",type=int,default=1200)
    parser.add_argument("--tag",nargs=2,type=int)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    if args.timeout<=0 or args.workers<1 or args.stack_mb<64:
        parser.error("use a positive timeout and worker count")
    rows=json.loads((DATA/"unobstructed_sqrt3_joins.json").read_text(encoding="utf-8"))["unobstructed_joins"]
    rows=[r for r in rows if [r["target"]["m"],r["target"]["n"]]==args.tag] if args.tag else rows[1:]
    if not rows:
        parser.error("unknown tag")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results=list(pool.map(lambda row:run(row,args.gp,args.timeout,args.stack_mb*1_000_000),rows))
    args.out.write_text(json.dumps({"timeout":args.timeout,"stack_mb":args.stack_mb,"rows":results},indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
