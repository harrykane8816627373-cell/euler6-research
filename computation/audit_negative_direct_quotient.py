"""Check the missing negative direct quotient of the geometric sextic."""
import argparse
import json
from fractions import Fraction
from math import gcd, prod
from pathlib import Path
import subprocess

from sympy import expand, primerange, symbols

from audit_elliptic_residuals import pari
from reverse_projective_blocks import certified_prime
from sieve_shared_reciprocal_classes import DATA
from sieve_three_two_rank_one import order_of_curve


def quotient_constant(row,support):
    P,Q=row["P"],row["Q"]
    assert gcd(P,Q)==1
    assert prod(p**e for p,e in support.items())==P*Q
    assert all(certified_prime(p) and e in (1,2) for p,e in support.items())
    scale=prod(p**((3*e if P%p==0 else e)//6) for p,e in support.items())
    return -(P**3*Q)//scale**6,scale


def torsion_witness(n):
    witnesses=[]
    common=0
    for p in primerange(5,500):
        if 6*n%p==0:
            continue
        size=order_of_curve(n,p)
        new=gcd(size,common)
        if common!=new:
            witnesses.append([p,size])
            common=new
        if new==1:
            break
    return witnesses


def rank_probe(n,gp,seconds,stack):
    code=(f"default(factor_proven,1);setrand(1);e=ellinit([0,{n}]);"
          "iferr(R=ellrank(e,0);print([R[1],R[2],R[3],apply(p->apply(Str,p),R[4]),ellrootno(e)]),"
          "E,print(errname(E)));quit(0);\n")
    try:
        result=pari(gp,code,stack=stack,timeout=seconds).strip()
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError):
        return {"status":"pari_error"}
    if not result.startswith("["):
        return {"status":result}
    lower,upper,sha,points,sign=json.loads(result)
    for pt in points:
        x,y=map(Fraction,pt)
        assert y*y==x**3+n
    return {"rank_interval":[lower,upper],"sha_2rank_lower_from_pairing":sha,"points":points,
            "global_root_number":sign}


def controls():
    P,Q,t,s,f=symbols("P Q t s f")
    X=P*(f/s)**2
    Y=P**2*(t/s)**3
    assert expand(s**6*(Y**2-X**3+P**3*Q)-P**3*(P*t**6+Q*s**6-f**6))==0
    P,Q,t,s,f=244,9,2,1,5
    assert P*t**6+Q*s**6==f**6
    assert (P**2*t**3)**2==(P*f*f)**3-P**3*Q


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--seconds",type=int,default=35)
    parser.add_argument("--pair",type=int,nargs=2,help="Optional x y for a single fiber")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.seconds<1:
        parser.error("use a positive timeout")
    controls()
    saved=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))
    products=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))["rows"]
    source={(r["x"],r["y"]):r for r in products}
    stack=900_000_000
    report=[]
    for row in saved["known_classes_and_frobenius"]:
        pair=row["parameters"]
        if args.pair is not None and args.pair!=pair:
            continue
        support={int(p):e for p,e in row["support"]}
        n,k=quotient_constant(source[tuple(pair)],support)
        tors=torsion_witness(n)
        moved=rank_probe(n,args.gp.resolve(),args.seconds,stack)
        closed=gcd(*(m for p,m in tors))==1 and moved.get("rank_interval")==[0,0]
        report.append({"parameters":pair,"constant":str(n),"scale":str(k),
                       "torsion_reduction_orders":tors,"all_height_closed":closed,**moved})
        print(pair,moved.get("rank_interval",moved.get("status")),closed,flush=True)
    if not report:
        parser.error("the pair is outside the nine input fibers")
    output={"seconds":args.seconds,"stack_bytes":stack,"rows":report}
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
