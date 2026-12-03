"""Audit true square and cube seeds while a retained pair changes scale."""
import argparse
import json
import subprocess
from fractions import Fraction
from math import gcd
from pathlib import Path

from sympy import integer_nthroot

from audit_shared_square_cube_charts import factor, projections, verify_seed
from search_elliptic_quadruples import certify_candidate
from verify_joint_residuals import local_failure, valuation_unit

DATA=Path(__file__).with_name("data")


def search(exe,chart,bound):
    f,a,b,c=chart
    text=subprocess.run([str(exe)],input=f"{f} {a} {b} {c} {bound}\n",
                        capture_output=True,text=True,check=True).stdout
    lines=text.splitlines()
    last=lines.pop().split()
    if last[0]!="counts":
        raise ArithmeticError("missing search counts")
    work={2:list(map(int,last[1:3])),3:list(map(int,last[3:5]))}
    hits=[tuple(map(int,line.split())) for line in lines]
    assert {d:sum(hit[0]==d for hit in hits) for d in (2,3)}=={d:n[1] for d,n in work.items()}
    return work,hits


def control(exe):
    chart=(4,1,1,3)
    f,a,b,c=chart
    points=[]
    for h in range(1,6):
        for i in range(1,f*h//c+1):
            for d in range(1,f*h):
                if gcd(h,i,d)>1:
                    continue
                k=(f*h)**6-(a*h)**6-(b*i)**6-(c*i)**6-d**6
                if k<=0:
                    continue
                for degree in (2,3):
                    x,exact=integer_nthroot(k,degree)
                    if exact:
                        points.append((degree,h,i,d,int(x)))
    assert points and set(search(exe,chart,5)[1])==set(points)
    assert (3,1,7,279,101517) in search(exe,(353,75,17,39),1)[1]


def audit(exe,bound,source):
    reports=[]
    global_seeds={2:set(),3:set()}
    counterexamples=set()
    exact_left={}
    for entry in source["ratios"]:
        f,a=entry["ratio"]
        for arm in entry["arms"]:
            b,c=arm["shape"]
            work,hits=search(exe,(f,a,b,c),bound)
            for deg,h,i,d,root in hits:
                kept=(f*h,*sorted((a*h,b*i,c*i)))
                legs=tuple(sorted((*kept[1:],d)))
                seed=(kept[0],*legs,root)
                hit=verify_seed(seed,deg)
                if hit:
                    counterexamples.add(hit)
                global_seeds[deg].add(seed)
                scale=gcd(*kept)
                key=tuple(v//scale for v in kept)
                exact_left.setdefault(key,{2:set(),3:set()})[deg].add((Fraction(d,scale),Fraction(root,scale**(6//deg))))
            reports.append({"chart":[f,a,b,c],"counts":work,"hits":sorted(hits)})
    shared=[]
    for left,rows in sorted(exact_left.items()):
        if rows[2] and rows[3]:
            right={d:sorted([(str(t),str(u)) for t,u in hits]) for d,hits in rows.items()}
            shared.append({"left":left,"representations":right})
            for d,w in rows[2]:
                for e,u in rows[3]:
                    if e==d:
                        counterexamples.add(certify_candidate(left,(d,w/u)))
    return {"height":bound,"charts":reports,"left_residuals":len(exact_left),
            "square_seeds":sorted(global_seeds[2]),"cube_seeds":sorted(global_seeds[3]),
            "shared_three_fixed_legs":shared,"counterexamples":sorted(counterexamples)}


def square_projection_audit(rows):
    """Check the three legs retained after a true square seed moves one leg out."""
    values={}
    for seed_index,seed in enumerate(rows):
        for left in projections(seed,3):
            values.setdefault(left,[]).append(seed_index)
    report=[]
    for left,ids in sorted(values.items()):
        f,*legs=left
        k=f**6-sum(t**6 for t in legs)
        v,u=valuation_unit(k,2)
        p=2
        if (v%6==0 and u%8==1) or (v%6==1 and u%4==1):
            v,u=valuation_unit(k,3)
            p=local_failure(k,factor(k)) if v%6==0 and u%9 in (1,2) else 3
        report.append({"left":left,"residual":k,"source_indices":ids,"bad_prime":p})
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=96)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--cube-windows",type=Path,nargs="*")
    parser.add_argument("--mixed",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if not 1<=args.height<=512:
        parser.error("height must be in 1..512")
    exe=args.exe.resolve()
    control(exe)
    source=json.loads((DATA/"retained_pair_shapes.json").read_text(encoding="utf-8"))
    result=audit(exe,args.height,source)
    if args.mixed:
        mixed=json.loads(args.mixed.read_text(encoding="utf-8"))
        for seed in mixed["square_seeds"]:
            if (point:=verify_seed(seed,2)):
                result["counterexamples"].append(point)
        result["mixed_square_projection_audit"]=square_projection_audit(mixed["square_seeds"])
    if args.cube_windows:
        windows=sorted((json.loads(p.read_text(encoding="utf-8-sig")) for p in args.cube_windows),
                       key=lambda r:r["first_f"])
        intervals=[(r["first_f"],r["last_f"]) for r in windows]
        if intervals[0][0]!=1251 or intervals[-1][1]!=1625 or any(
                a[1]+1!=b[0] for a,b in zip(intervals,intervals[1:])) or any(
                r["mode"]!="unrestricted" or r["last_f"]-r["first_f"]+1!=r["rhs_tested"] for r in windows):
            raise ValueError("complete cube window 1251..1625 required")
        for r in windows:
            for seed in r["seeds"]:
                if (point:=verify_seed(seed,3)):
                    result["counterexamples"].append(point)
        result["extended_cube_windows"]=windows
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
