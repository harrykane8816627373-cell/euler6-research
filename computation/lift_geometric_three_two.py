"""Lift a compatible Mordell-index seed through affine zero coordinates and bad primes."""
import argparse
import json
from fractions import Fraction
from math import gcd, lcm, prod
from functools import cache
from pathlib import Path

from sympy import primerange
from sieve_three_two_rank_one import order_of_curve

from audit_elliptic_residuals import pari
from extend_geometric_three_two import compatible_reduced, directions, factors, orbit, reduction, add

DATA=Path(__file__).with_name("data")


def gp_setup(row,precision):
    g,h=row["points"]
    P,Q=row["P"],row["Q"]
    return (f"o=O(p^{precision});E=ellinit([0,{P*Q**2}+o]);"
            f"G=[{g[0]}+o,{g[1]}+o];H=[{h[0]}+o,{h[1]}+o];Q={Q};")


@cache
def formal_multiple(P,Q,points,p,gp):
    row={"P":P,"Q":Q,"points":points}
    n=P*Q**2
    if 6*n%p:
        candidates=[order_of_curve(n,p)]
    else:
        candidates=[12*p,12*p*(p-1)*(p+1),12*p*(p-1)*(p+1)*7]
    for m in candidates:
        code=(f"p={p};"+gp_setup(row,360)+
              f"v=[ellmul(E,G,{m}),ellmul(E,H,{m})];"
              "print(vector(2,i,if(#v[i]<2,0,-valuation(v[i][1],p))));quit(0);\n")
        orders=json.loads(pari(gp,code,timeout=30))
        if all(v>=2 and v%2==0 for v in orders):
            return m,orders
    raise ArithmeticError(f"formal multiplier not certified at {p}")


def local_period(row,p,gp,depth):
    pts=tuple(tuple(pt) for pt in row["points"])
    m,orders=formal_multiple(row["P"],row["Q"],pts,p,gp)
    return m*p**depth,m,orders


def padic_rows(row,indices,places,gp,precision=220,depth=10):
    certified=[local_period(row,p,gp,depth) for p in places]
    inputs=[[p,indices[0]%period,indices[1]%period] for p,(period,_,_) in zip(places,certified)]
    code=("readp(p,i,j)={my(o,E,G,H,Q,z,u,v,a,b);"+gp_setup(row,precision)+
          "z=elladd(E,ellmul(E,G,i),ellmul(E,H,j));"
          "if(#z<2,error(\"identity\"));u=z[1]/Q;v=z[2]/Q;a=valuation(u,p);b=valuation(v,p);"
          "print([p,a,lift(u/p^a)%p^if(p==2,3,1),b,lift(v/p^b)%p^if(p==3,2,1),"
          "padicprec(u,p)-a,padicprec(v,p)-b]);};\n"
          f"cases={inputs};for(k=1,#cases,readp(cases[k][1],cases[k][2],cases[k][3]));quit(0);\n")
    result=[]
    for line in pari(gp,code,timeout=180).splitlines():
        p,a,u,b,v,prec1,prec2=json.loads(line)
        if prec1<3 or prec2<2:
            if precision>=7040:
                raise ArithmeticError(f"insufficient precision at {p}")
            result.extend(padic_rows(row,indices,[p],gp,precision*2,depth))
            continue
        shift=0
        q=row["Q"]
        while q%p==0:
            q//=p
            shift+=1
        assert max(a+shift,b+shift,-(a+shift)//2)+3<depth+1
        _,mult,orders=certified[places.index(p)]
        square=a%2==0 and (u==1 if p==2 else pow(u,(p-1)//2,p)==1)
        cube=b%3==0 and (v in (1,8) if p==3 else p%3!=1 or pow(v,(p-1)//3,p)==1)
        result.append({"p":p,"square_order":a,"square_unit":u,"cube_order":b,"cube_unit":v,
                       "relative_precision":[prec1,prec2],"formal_multiple":mult,"formal_x_pole_orders":orders,
                       "formal_depth":depth,"both":square and cube})
    assert [r["p"] for r in result]==places
    return result


def index_table(row,p,a,b,gp,good):
    # Filter out order one at a finite zero. Higher order zeros may need a later lift.
    test=("A=valuation(u,p);B=valuation(v,p);"
          "if((A<=0 && !issquare(u)) || A==1 || (B<=0 && !ispower(v,3)) || B==1,next());"
          if good else "if(!issquare(u) || !ispower(v,3),next());")
    code=(f"p={p};"+gp_setup(row,120)+f"gs=vector({a},i,ellmul(E,G,i-1));hs=vector({b},j,ellmul(E,H,j-1));\n"
          "{for(i=1,#gs,for(j=1,#hs,z=elladd(E,gs[i],hs[j]);"
          "if(#z<2,next());u=z[1]/Q;v=z[2]/Q;"+test+"print([i-1,j-1])));}\nquit(0);\n")
    values=[tuple(json.loads(line)) for line in pari(gp,code,timeout=120).splitlines()]
    # The identity residue class at a good prime with Q sixth admits formal points.
    if good and pow(row["Q"]%p,(p-1)//gcd(p-1,6),p)==1:
        values.append((0,0))
    return p,a,b,sorted(set(values))


def tables_for(row,strict_axis,prime_limit=200,five=True):
    P,Q=row["P"],row["Q"]
    pts=[tuple(map(Fraction,pt)) for pt in row["points"]]
    result=[]
    for p in primerange(5,prime_limit):
        if 6*P*Q%p==0:
            continue
        g,h=(orbit(reduction(pt,p),p) for pt in pts)
        target=directions(P,Q,p,five)
        if p in strict_axis:
            target={v for v in target if v is None or all(v)}
        vals=[(i,j) for i,a in enumerate(g) for j,b in enumerate(h) if add(a,b,p) in target]
        result.append((p,len(g),len(h),vals))
    return result


def adjust(row,indices,periods,step,p,gp,limit):
    m,n=indices
    period,_,_=local_period(row,p,gp,10)
    for side,(di,dj) in enumerate(((periods[0]*step,0),(0,periods[1]*step))):
        code=(f"p={p};"+gp_setup(row,250)+f"z=elladd(E,ellmul(E,G,{m%period}),ellmul(E,H,{n%period}));"
              f"d=elladd(E,ellmul(E,G,{di%period}),ellmul(E,H,{dj%period}));\n"
              f"for(i=0,{limit},if(#z==2 && z[1] && z[2] && issquare(z[1]/Q) && ispower(z[2]/Q,3),print(i);break());z=elladd(E,z,d));quit(0);\n")
        msg=pari(gp,code,timeout=120).strip()
        if msg:
            k=int(msg)
            return (m+k*di,n+k*dj),[p,side,k]
    return indices,[p,None,None]


def repair_primary(row,indices,audit,p,gp):
    # Vary only the p-primary part of the two indices. All unrelated places
    # keep the same local index residues through the certified formal depth.
    modulus=lcm(*(v["formal_multiple"]*v["p"]**v["formal_depth"] for v in audit))
    step=modulus
    while step%p==0:
        step//=p
    m,n=indices
    allowed={(a,b) for a in range(p) for b in range(p)}
    affected=[]
    for v in audit:
        q=v["p"]
        if q==p or v["formal_multiple"]%p:
            continue
        if 6*row["P"]*row["Q"]%q==0 or v["formal_multiple"]%(p*p)==0:
            raise ArithmeticError("primary repair expects good auxiliary places with one p factor")
        g,h=(orbit(reduction(tuple(map(Fraction,t)),q),q) for t in row["points"])
        target={z for z in directions(row["P"],row["Q"],q,True) if z is None or all(z)}
        allowed={(a,b) for a,b in allowed if add(g[(m+a*step)%len(g)],h[(n+b*step)%len(h)],q) in target}
        affected.append(q)
    period,_,_=local_period(row,p,gp,10)
    # Test first-order classes and then alter the next p-adic digit of either index.
    code=(f"p={p};"+gp_setup(row,250)+
          f"z=elladd(E,ellmul(E,G,{m%period}),ellmul(E,H,{n%period}));"
          f"d=ellmul(E,G,{step%period});e=ellmul(E,H,{step%period});"
          "dp=ellmul(E,d,p);ep=ellmul(E,e,p);gs=vector(p,i,ellmul(E,d,i-1));"
          "hs=vector(p,i,ellmul(E,e,i-1));\n"
          "pick(a,b)={my(v=elladd(E,z,elladd(E,gs[a+1],hs[b+1])),w,D,X,Y);"
          "if(#v<2,return(0));X=v[1]/Q;Y=v[2]/Q;"
          "if(valuation(X,p)==1||valuation(Y,p)==1,return(0));"
          "for(j=0,1,D=if(j,ep,dp);w=v;for(k=0,p,"
          "if(#w==2 && w[1] && w[2] && issquare(w[1]/Q) && ispower(w[2]/Q,3),"
          "print([a+if(j,0,k*p),b+if(j,k*p,0)]);return(1));w=elladd(E,w,D)));0};\n")
    # Separate short GP statements keep large residue sets off a single input line.
    code+="".join(f"if(pick({a},{b}),quit(0));\n" for a,b in sorted(allowed))+"quit(0);\n"
    msg=pari(gp,code,timeout=100).strip()
    log={"p":p,"affected_places":affected,"admissible_first_digit_pairs":len(allowed)}
    if not msg:
        return indices,log
    a,b=json.loads(msg)
    trial=(m+a*step,n+b*step)
    changed=padic_rows(row,trial,[p,*affected],gp)
    if not all(v["both"] for v in changed):
        raise ArithmeticError("primary adjustment did not replay")
    return trial,{**log,"digits":[a,b]}


def extend_places(row,indices,audit,gp):
    P,Q=row["P"],row["Q"]
    step=1
    for r in audit:
        p=r["p"]
        a,b=r["square_order"],r["cube_order"]
        smooth=6*P*Q%p!=0 and (a==b==0 or a<0 and b<0)
        step=lcm(step,r["formal_multiple"]*(1 if smooth else p**r["formal_depth"]))
    tables=[]
    m,n=indices
    first_fixed=None
    for p in primerange(200,242):
        g,h=(orbit(reduction(tuple(map(Fraction,t)),p),p) for t in row["points"])
        a,b=len(g)//gcd(len(g),step),len(h)//gcd(len(h),step)
        target=directions(P,Q,p,True)
        regular={z for z in target if z is None or all(z)}
        vals=[(i,j) for i in range(a) for j in range(b)
              if add(g[(m+step*i)%len(g)],h[(n+step*j)%len(h)],p) in regular]
        if not vals:
            z=add(g[m%len(g)],h[n%len(h)],p)
            first_fixed={"p":p,"periods":[a,b],"reduced_point":z,"in_projective_image":z in target}
            break
        tables.append((p,a,b,vals))
    result=compatible_reduced(tables,20000)
    assert result["status"]=="compatible"
    a,b=result["indices"]
    point=(m+a*step,n+b*step)
    places=sorted([v["p"] for v in audit]+[p for p,_,_,_ in tables])
    final=padic_rows(row,point,places,gp)
    assert all(r["both"] for r in final)
    replay=padic_rows(row,point,places,gp,precision=420,depth=14)
    keys=("p","square_order","square_unit","cube_order","cube_unit","both")
    assert all(all(u[k]==v[k] for k in keys) for u,v in zip(final,replay))
    for r in final:
        p=r["p"]
        if 6*P*Q%p==0:
            continue
        g,h=(orbit(reduction(tuple(map(Fraction,t)),p),p) for t in row["points"])
        actual=add(g[point[0]%len(g)],h[point[1]%len(h)],p)
        a,b=r["square_order"],r["cube_order"]
        expected=None if a<0 else (Q*r["square_unit"]*pow(p,a,p)%p,Q*r["cube_unit"]*pow(p,b,p)%p)
        assert actual==expected
    return {"independent_formal_depth":14,"checked_finite_reductions":True,"indices":point,"new_places":[p for p,_,_,_ in tables],"first_fixed_failure":first_fixed,
            "audit":final}


def minimize_obstruction(tables):
    if compatible_reduced(tables,200000)["status"]!="incompatible_tables":
        return None
    minimal=tables
    for row in reversed(tables):
        smaller=[r for r in minimal if r[0]!=row[0]]
        if smaller and compatible_reduced(smaller,200000)["status"]=="incompatible_tables":
            minimal=smaller
    # Replay with the full uncompressed residue lists as an independent check.
    from extend_geometric_three_two import compatible
    check=compatible(minimal,1000000)
    return {"places":[r[0] for r in minimal],"compact":compatible_reduced(minimal,200000),
            "uncompressed":check}


def run(row,gp):
    places=sorted(set(primerange(2,200))|set(factors(row["P"]))|set(factors(row["Q"])))
    original=row["compatible_indices"]["indices"]
    start=padic_rows(row,original,places,gp)
    base=tables_for(row,())
    deep=[]
    for p,a,b in ((11,132,44),(23,138,92),(13,39,39)):
        deep.append(index_table(row,p,a,b,gp,p!=13))
    # Replace the good-prime table with a refined subset; bad prime 13 is extra.
    tables=[r for r in base if r[0] not in (11,23)]+deep
    result=compatible_reduced(tables,200000)
    log={"parameters":[row["x"],row["y"]],"original_indices":original,"initial_audit":start,
         "refined_table_sizes":[[p,a,b,len(v)] for p,a,b,v in deep],"refined_CRT":result}
    if result["status"]!="compatible":
        return log
    indices=result["indices"]
    steps=[]
    initial=padic_rows(row,indices,places,gp)
    # Use the product only as a trial step; the final p-adic replay verifies every place.
    step=12*prod(r["p"]**5 for r in initial if r["both"])
    for r in initial:
        if not r["both"]:
            indices,change=adjust(row,indices,result["periods"],step,r["p"],gp,4000)
            steps.append(change)
            if change[1] is not None:
                step*=r["p"]**4
    first_audit=padic_rows(row,indices,places,gp)
    primary=[]
    for v in first_audit:
        if not v["both"]:
            indices,record=repair_primary(row,indices,first_audit,v["p"],gp)
            primary.append(record)
    log.update({"before_shifts":initial,"shifts":steps,"after_shifts":first_audit,
                "primary_repairs":primary,"final_indices":indices,"final_audit":padic_rows(row,indices,places,gp)})
    if all(r["both"] for r in log["final_audit"]):
        log["extended"]=extend_places(row,indices,log["final_audit"],gp)
    log["unbounded_subgroup"]={label:minimize_obstruction(tables_for(row,(),242,five))
                               for label,five in (("all_projective",False),("five_units",True))}
    return log


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DATA/"geometric_three_two_extended.json")
    p.add_argument("--gp",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    row=next(r for r in json.loads(a.input.read_text(encoding="utf-8"))["seeds"] if (r["x"],r["y"])==(294,95))
    gp=a.gp.resolve()
    # Known rational scales S/T=1/2 and F/T=5/2 also test bad and denominator primes.
    pt=(Fraction(9,4),Fraction(1125,8))
    test={"P":244,"Q":9,"points":[list(map(str,pt))]*2}
    positive=padic_rows(test,(1,0),[2,3,5,7,31],gp)
    assert all(r["both"] for r in positive)
    result=run(row,gp)
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(result["refined_CRT"]["status"],[(r["p"],r["both"]) for r in result.get("final_audit",[]) if not r["both"]])
