"""Sieve global two-cover classes by the full weighted-sextic finite images."""

import argparse
import json
import subprocess
from fractions import Fraction
from functools import reduce
from operator import xor
from pathlib import Path

from sympy import Poly, primerange, symbols

from audit_elliptic_residuals import pari
from audit_imaginary_weighted_joins import DATA
from sieve_rank_three_two_covers import finite_labels, controls


def evaluate(poly,x,p):
    result=0
    for value in poly:
        result=(result*x+value.numerator*pow(value.denominator,-1,p))%p
    return result


def image_labels(a,b,d,mult,p,labels):
    """Use both charts of the line and keep the projective pole in the image."""
    e=mult%p
    y_by_square={(e*t**3)**2%p:e*t**3%p for t in range(p)}
    result={0} if a%p in y_by_square else set()
    u=a*pow(d,-2,p)%p
    v=a*pow(d,-3,p)%p
    for t in range(p):
        y=y_by_square.get((a*t**6+b)%p)
        if y is not None:
            result.add(labels((u*t*t%p,v*y%p)))
    return result


def cover_basis(gp,B,primes,stack,timeout):
    command=(f"default(factor_proven,1);S={primes};"
             'for(i=1,#S,if(!isprime(S[i]),error("invalid supporting prime")));'
             "addprimes(S);setrand(1);"
             f"V=ell2cover(ellinit([0,{B}]));"
             "print(apply(c->[apply(t->Str(t),Vec(c[1])),apply(t->Str(t),Vec(simplify(c[2][1]*y^2))),"
             "apply(t->Str(t),Vec(simplify(c[2][2]*y^3)))],V));quit(0);\n")
    output=json.loads(pari(gp,command,stack=stack,timeout=timeout))
    return verify_basis(output,B)


def verify_basis(output,B):
    polys=[[list(map(Fraction,v)) for v in row] for row in output]
    x=symbols("x")
    for f,h,g in polys:
        F,H,G=[Poly.from_list(v,x) for v in (f,h,g)]
        assert G**2==H**3+B*F**3 and F.degree()<=4 and G.degree()<=6
    return polys


def local_cover_samples(basis,p,label):
    samples=[]
    square={i*i%p:i for i in range(1,p)}
    for f,h,g in basis:
        if any(v.denominator%p==0 for poly in (f,h,g) for v in poly):
            return None
        for t in range(p):
            y=square.get(evaluate(f,t,p))
            if y:
                X=evaluate(h,t,p)*pow(y,-2,p)%p
                Y=evaluate(g,t,p)*pow(y,-3,p)%p
                samples.append([t,y,X,Y,label((X,Y))])
                break
        else:
            return None
    return samples


def sieve(row,quotient,basis,limit):
    M,K=map(int,(row["M"],row["K"]))
    a,b,d,B=map(int,(quotient["a"],quotient["b"],quotient["scale"],quotient["B"]))
    mult=(3*K,M,1)[quotient["chart"]-1]
    candidates=set(range(1<<len(basis))) if basis is not None else None
    record=[]
    for p in primerange(5,limit+1):
        if not M*K%p:
            continue
        roots,label=finite_labels(B,p)
        if not roots:
            continue
        allowed=image_labels(a,b,d,mult,p,label)
        if candidates is None:
            if 0 not in allowed:
                record.append({"p":p,"roots":roots,"image_labels":sorted(allowed)})
            continue
        samples=local_cover_samples(basis,p,label)
        if samples is None:
            continue
        new={mask for mask in candidates if
             reduce(xor,(v[-1] for j,v in enumerate(samples) if mask&(1<<j)),0) in allowed}
        if new!=candidates:
            record.append({"p":p,"roots":roots,"image_labels":sorted(allowed),
                           "basis_samples":samples,"surviving_classes":sorted(new)})
        candidates=new
        if not candidates:
            break
    return record,sorted(candidates) if candidates is not None else None


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp")
    p.add_argument("--tag",nargs=2,type=int)
    p.add_argument("--chart",type=int,choices=(1,2,3),default=2)
    p.add_argument("--direction",choices=("direct","reciprocal"),default="reciprocal")
    p.add_argument("--prime-limit",type=int,default=1400)
    p.add_argument("--stack-mb",type=int,default=2700)
    p.add_argument("--timeout",type=float,default=110)
    destinations=p.add_mutually_exclusive_group(required=True)
    destinations.add_argument("--out",type=Path)
    destinations.add_argument("--verify",type=Path)
    args=p.parse_args()
    controls()
    old=json.loads((DATA/"large_join_elliptic_quotients.json").read_text(encoding="utf-8"))["rows"]
    if args.verify:
        data=json.loads(args.verify.read_text(encoding="utf-8"))
        for saved in data["rows"]:
            row=next(row for row in old if row["tag"]==saved["tag"])
            q=next(q for q in row["quotients"] if (q["chart"],q["direction"])==(saved["chart"],saved["direction"]))
            basis=verify_basis(saved["basis"],int(q["B"])) if "basis" in saved else None
            checks,classes=sieve(row,q,basis,data["prime_limit"])
            assert checks==saved["checks"] and classes==saved["surviving_classes"]
            assert saved["excluded_all_heights"]==(classes==[])
        print("verified",len(data["rows"]),"weighted image certificates")
        return
    targets=json.loads((DATA/"unobstructed_sqrt3_joins.json").read_text(encoding="utf-8"))["unobstructed_joins"]
    factors={(t["target"]["m"],t["target"]["n"]):list(map(int,t["target"]["kfac"])) for t in targets}
    report=[]
    for row in old:
        if row["excluded_all_heights"] or args.tag and row["tag"]!=args.tag:
            continue
        for q in row["quotients"]:
            if args.gp and (q["chart"],q["direction"])!=(args.chart,args.direction):
                continue
            base=None
            item={"tag":row["tag"],"chart":q["chart"],"direction":q["direction"]}
            if args.gp:
                support=sorted({2,3,int(row["M"])//2,*factors[tuple(row["tag"])]})
                try:
                    base=cover_basis(args.gp,int(q["B"]),support,args.stack_mb*1_000_000,args.timeout)
                    item["basis"]=[[[str(x) for x in f] for f in cover] for cover in base]
                    item["basis_status"]="computed"
                except subprocess.TimeoutExpired:
                    item["basis_status"]="timeout"
                except ArithmeticError as e:
                    item["basis_status"]="pari_error"
                    item["message"]=" ".join(str(e).split())[:400]
            item["checks"],item["surviving_classes"]=sieve(row,q,base,args.prime_limit)
            item["excluded_all_heights"]=item["surviving_classes"]==[]
            report.append(item)
            print(item["tag"],item["chart"],item["direction"],item.get("basis_status",""),len(item["checks"]),
                  item["surviving_classes"],flush=True)
    args.out.write_text(json.dumps({"prime_limit":args.prime_limit,"rows":report},indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
