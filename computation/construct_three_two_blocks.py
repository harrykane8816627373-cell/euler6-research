"""Generate 3+2 binary weights with free right side, then invert their Mordell quotients."""
import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import permutations
from math import prod
from pathlib import Path

from audit_elliptic_residuals import pari
from audit_linked_sixth_product import arms, factors
from audit_single_cube_seeds import cube_root
from construct_direct_weighted_sextics import START, global_filter, local_signature, signature
from reverse_phase_blocks import UNITS31, shapes
from search_conic_pencil import multiples, square_root
from search_elliptic_quadruples import certify_candidate


def models(p,q):
    coeff=(p,q,-1)
    for order in permutations(range(3)):
        a,b,c=(coeff[i] for i in order)
        constant=-a**3*b**2*c
        powers=Counter()
        for k,e in ((abs(a),3),(abs(b),2),(abs(c),1)):
            powers.update({l:v*e for l,v in factors(k).items()})
        scale=prod(l**(v//6) for l,v in powers.items())
        yield abs(constant)//scale**6,order,constant//scale**6,scale


def lift(point,coeff,order,scale):
    a,b,_=(coeff[i] for i in order)
    x,y=point
    r=square_root(x*scale**2/(-a*b))
    t=cube_root(abs(y)*scale**3/(a*a*abs(b))) if y else None
    coords=[None]*3
    if r and t:
        for i,value in zip(order,(t,r,Fraction(1))):
            coords[i]=value
        assert sum(c*w**6 for c,w in zip(coeff,coords))==0
    return bool(r),bool(t),coords if r and t else None


def read_group(gp,n,seconds):
    program=(f"setrand(1);e=ellinit([0,{n}]);t=elltors(e);r=ellrank(e,0);"
             "if(#t[3]>1,quit(2));v=if(t[1]==1,[],vector(t[1]-1,i,ellmul(e,t[3][1],i)));"
             "fmt(z)=vector(#z,i,[Str(z[i][1]),Str(z[i][2])]);\n"
             "print([r[1],r[2],t[1],fmt(v),fmt(r[4])]);quit(0);\n")
    try:
        lo,hi,order,torsion,points=json.loads(pari(gp,program,stack=256000000,timeout=seconds))
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError,json.JSONDecodeError):
        return {"status":"pari_error"}
    assert len({tuple(v) for v in torsion})==order-1
    for point in torsion+points:
        x,y=map(Fraction,point)
        assert y*y==x**3+n
    return {"status":"completed","rank":[lo,hi],"torsion_order":order,
            "torsion":torsion,"known_free_points":points}


def probe(row,gp,seconds,model_count,bound,offset=0):
    p,q=row["P"],row["Q"]
    coeff=(p,q,-1)
    out=[]
    proofs=[]
    for _,order,n,scale in sorted(models(p,q))[offset:model_count]:
        group=read_group(gp,n,seconds)
        counts=Counter()
        lifts=[]
        def test(point):
            square,cube,coords=lift(point,coeff,order,scale)
            counts["tested"]+=1
            counts["square"]+=square
            counts["cube"]+=cube
            if coords:
                t,s,f=coords
                legs=[*(u*t for u in row["triple"]),*(u*s for u in row["pair"])]
                proofs.append(certify_candidate((f,*legs[:3]),legs[3:]))
                lifts.append([str(v) for v in coords])
        for pt in group.get("torsion",[]):
            test(tuple(map(Fraction,pt)))
        closed=group.get("rank")==[0,0] and not lifts
        for pt in group.get("known_free_points",[]):
            for _,point in multiples((0,0,n),tuple(map(Fraction,pt)),bound):
                test(point)
        out.append({"order":order,"constant":str(n),"scale":scale,**group,
                    "inverse_tests":dict(counts),"closed":closed,"lifts":lifts})
        if closed:
            break
    return {"models":out,"closed":any(m["closed"] for m in out),"counterexamples":proofs}


def check_next_model(row,gp,model_count,seconds,bound):
    result=row["elliptic"]
    if result["closed"] or not any(m.get("rank")==[2,2] for m in result["models"]):
        return
    extra=probe(row,gp,max(seconds,20),model_count+1,bound,offset=model_count)
    result["models"].extend(extra["models"])
    result["counterexamples"].extend(extra["counterexamples"])
    result["closed"]=extra["closed"]


def grid(height):
    counts=Counter()
    rows=[]
    pair_shapes=list(arms(height))
    for triple in shapes(3,height):
        p=sum(x**6 for x in triple)
        for b,c,q in pair_shapes:
            if b*c%31==0:
                continue
            counts["shape_pairs"]+=1
            if not any((p*x+q*y)%31==1 for x in UNITS31 for y in UNITS31):
                continue
            counts["five_units_at_31"]+=1
            if not all(local_signature(l,(signature(l,p),signature(l,q),signature(l,-1))) for l in START):
                continue
            counts["small_places"]+=1
            if global_filter(p,q,1,{}) is None:
                rows.append({"triple":triple,"pair":[b,c],"P":p,"Q":q})
    rows.sort(key=lambda row:(min(models(row["P"],row["Q"]))[0],row["triple"],row["pair"]))
    return dict(counts),rows


def controls(gp):
    coeff=(244,9,-1)
    legs=(Fraction(2),Fraction(1),Fraction(5))
    for _,order,n,scale in models(*coeff[:2]):
        i,j,k=order
        a,b=coeff[i],coeff[j]
        t,r=legs[i]/legs[k],legs[j]/legs[k]
        pt=(-a*b*r*r/scale**2,a*a*b*t**3/scale**3)
        assert pt[1]**2==pt[0]**3+n
        assert lift(pt,coeff,order,scale)[2]==[v/legs[k] for v in legs]
    check=read_group(gp,1,15)
    assert check.get("rank")==[0,0] and check["torsion_order"]==6


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--height",type=int,default=64)
    p.add_argument("--probe-count",type=int,default=32)
    p.add_argument("--models",type=int,default=2)
    p.add_argument("--seconds",type=int,default=8)
    p.add_argument("--multiples",type=int,default=8)
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.height,a.models,a.seconds,a.multiples)<1 or a.probe_count<0:
        p.error("invalid height, chart count, timeout or probe window")
    gp=a.gp.resolve()
    controls(gp)
    counts,rows=grid(a.height)
    with ThreadPoolExecutor(4) as pool:
        results=pool.map(lambda r:probe(r,gp,a.seconds,a.models,a.multiples),rows[:a.probe_count])
        for row,result in zip(rows,results):
            row["elliptic"]=result
            check_next_model(row,gp,a.models,a.seconds,a.multiples)
    print(len(rows),sum(r.get("elliptic",{}).get("closed",False) for r in rows))
    report={"height":a.height,"counts":counts,"fibers":rows,"probe_count":a.probe_count,
            "model_count":a.models,"rank_two_followup_seconds":max(a.seconds,20),"seconds_per_model":a.seconds,"individual_multiples":a.multiples,
            "pari_version":pari(gp,"print(version());quit(0);\n").strip()}
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
