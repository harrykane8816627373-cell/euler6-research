"""Read two-cover classes of the known rank-three Mordell quotient."""
import argparse
import json
from functools import reduce
from operator import xor
from pathlib import Path
from fractions import Fraction

from audit_elliptic_residuals import pari
from close_geometric_complementary_quotient import finite_image
from sieve_three_two_rank_one import add, reduction

DATA=Path(__file__).with_name("data")


def finite_labels(n,p):
    roots=[a for a in range(p) if (a**3+n)%p==0]
    def label(point):
        if point is None:
            return 0
        x,y=point
        assert (y*y-x**3-n)%p==0
        return sum(1<<i for i,r in enumerate(roots)
                   if pow((x-r)%p or 3*r*r%p,(p-1)//2,p)==p-1)
    return roots,label


def basis_samples(row,gp,prime_limit):
    constant=int(row["constant"])
    bad=6*row["P"]*row["Q"]
    code=f"""default(factor_proven,1);setrand(1);E=ellinit([0,{constant}]);rk=ellrankinit(E);B=ell2cover(rk);
print(vector(#B,j,Vec(B[j][1])));
sample(c,p)={{my(f=c[1],M=c[2],u,v,Q);
for(t=0,min(80,p-1),u=Mod(t,p);v=subst(f,x,u);if(v==0 || !issquare(v),next());
v=sqrt(v);iferr(Q=substvec(M,[x,y],[u,v]);return([t,lift(v),lift(Q)]),err,););return([]);}};
forprime(p=5,{prime_limit},if({bad}%p,print([p,vector(#B,j,sample(B[j],p))])));
quit(0);
"""
    lines=pari(gp,code,stack=800_000_000,timeout=55).splitlines()
    covers=json.loads(lines[0])
    return covers,[json.loads(line) for line in lines[1:]]


def check_samples(row,covers,samples):
    n=int(row["constant"])
    candidates=set(range(1<<len(covers)))
    known=[tuple(map(Fraction,z)) for z in row["points"]]
    labels_of_known=[candidates.copy() for _ in known]
    checks=[]
    inspected=0
    for p,local in samples:
        roots,label=finite_labels(n,p)
        if not roots or not all(local):
            continue
        inspected+=1
        for polynomial,(u,v,_) in zip(covers,local):
            value=0
            for c in polynomial:
                value=(value*u+c)%p
            assert v%p and v*v%p==value
        generators=[label(t[2]) for t in local]
        tagged={code:reduce(xor,(v for i,v in enumerate(generators) if code>>i&1),0)
                for code in range(1<<len(covers))}
        initial=[set(x) for x in labels_of_known]
        for opts,point in zip(labels_of_known,known):
            part=label(reduction(point,p))
            opts.intersection_update(i for i,t in tagged.items() if t==part)
        allowed={label(t) for t in finite_image(row["P"],row["Q"],row["scale"],p)}
        new={i for i in candidates if tagged[i] in allowed}
        if new!=candidates or initial!=labels_of_known:
            checks.append({"p":p,"roots":roots,"cover_samples":local,"basis_labels":generators,
                           "image_labels":sorted(allowed),"candidates":sorted(new),
                           "known_class_options":[sorted(z) for z in labels_of_known]})
        candidates=new
    assert all(len(t)==1 for t in labels_of_known)
    g,h=(next(iter(t)) for t in labels_of_known)
    base={0,g,h,g^h}
    assert len(base)==4 and len(covers)==3 and row["rank"]["interval"]==[3,3]
    return {"places_with_usable_samples":inspected,
            "basis_cover_coefficients":[list(map(str,c)) for c in covers],
            "checks":checks,"G_and_H_classes":[g,h],"known_span":sorted(base),
            "surviving_classes":sorted(candidates),"outside_known_span":sorted(candidates-base)}


def quartic_search(row,gp,bounds):
    n=int(row["constant"])
    code=f"""default(factor_proven,1);setrand(1);E=ellinit([0,{n}]);dual=ellinit([0,-27*{n}]);rk=ellrankinit(E);
seek(K,mode)={{my(C=ell2cover(K),R,M,W,A);print([mode,#C]);
for(i=1,#C,R=C[i][1];M=C[i][2];W=hyperellratpoints(R,{bounds});
A=vector(#W,j,apply(t->Str(t),substvec(M,[x,y],W[j])));print([Vec(R),A]));}};
seek(rk,0);seek(dual,1);quit(0);
"""
    result=[]
    lines=iter(pari(gp,code,stack=900_000_000,timeout=120).splitlines())
    for line in lines:
        model,count=json.loads(line)
        assert count>0
        curves=[]
        for _ in range(count):
            polynomial,images=json.loads(next(lines))
            raw=[tuple(map(Fraction,v)) for v in images]
            target=n if model==0 else -27*n
            assert all(y*y==x**3+target for x,y in raw)
            mapped=[]
            for x,y in raw:
                if model==1:
                    assert x
                    x,y=(x**3-108*n)/(9*x*x),y*(x**3+216*n)/(27*x**3)
                    assert y*y==x**3+n
                mapped.append([str(x),str(y)])
            curves.append({"coefficients":[str(x) for x in polynomial],
                           "images_on_original_mordell_curve":mapped})
        result.append({"model":"original" if model==0 else "three_isogenous","covers":curves})
    return {"bounds":bounds,"results":result}


def controls():
    n,p=1,7
    roots,label=finite_labels(n,p)
    assert roots==[3,5,6]
    pts=[None]+[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-n)%p==0]
    assert all(label(add(a,b,p))==label(a)^label(b) for a in pts for b in pts)
    assert len({label(a) for a in pts})==4


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prime-limit",type=int,default=5500)
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.prime_limit<61:
        p.error("the prime limit must include 61")
    controls()
    rows=json.loads((DATA/"geometric_complementary_quotient.json").read_text(encoding="utf-8"))["rows"]
    row=next(r for r in rows if (r["x"],r["y"])==(798,761))
    gp=a.gp.resolve()
    covers,samples=basis_samples(row,gp,a.prime_limit)
    report={"parameters":[798,761],"prime_limit":a.prime_limit,**check_samples(row,covers,samples)}
    report["quartic_search"]=quartic_search(row,gp,[50_000_000,5000])
    print(report["surviving_classes"],report["outside_known_span"])
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
