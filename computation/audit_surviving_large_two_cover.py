"""Test the remaining weighted join on its unique surviving two-cover."""

import argparse
import json
from fractions import Fraction
from itertools import chain
from math import gcd, lcm
from pathlib import Path

from audit_imaginary_weighted_joins import DATA
from audit_single_cube_seeds import cube_root
from probe_weighted_join_conics import genuine_solution
from search_conic_pencil import square_root
from search_joint_reciprocal_cover import homogeneous, search
from sieve_large_join_two_cover_labels import verify_basis
from sympy import primerange


def strip(n,p):
    v=0
    while n%p==0:
        n//=p
        v+=1
    return n,v


def integral_forms(cover,a,mult):
    output=[]
    for poly,degree,divisor,power in zip(cover,(4,4,6),(1,a,a*mult),(2,2,3),strict=True):
        values=[Fraction(0)]*(degree+1-len(poly))+list(poly)
        den=lcm(*(v.denominator for v in values))
        output.append((tuple(int(v*den) for v in values),den*divisor,power))
    return output


def place_forms(forms,p):
    output=[]
    for poly,den,e in forms:
        a=min(strip(v,p)[1] for v in poly if v)
        u,b=strip(den,p)
        unit_precision=(3 if e==2 else 1) if p==2 else (2 if e==3 else 1) if p==3 else 1
        output.append((tuple(v//p**a for v in poly),u,a-b,e,unit_precision))
    return output


def test_coordinate(forms,x,y,p,k):
    """Decide the ratio conditions whenever their unit residues are determined."""
    modulus=p**k
    known=True
    for poly,den,shift,e,precision in forms:
        value=homogeneous(poly,x,y)%modulus
        if value==0:
            known=False
            continue
        unit,order=strip(value,p)
        if (order+shift)%e:
            return False,True
        if k-order<precision:
            known=False
            continue
        if p==2:
            passes=e==3 or (unit*pow(den,-1,8))%8==1
        elif p==3 and e==3:
            passes=(unit*pow(den,-1,9))%9 in (1,8)
        else:
            passes=pow(unit*pow(den,-1,p)%p,(p-1)//gcd(e,p-1),p)==1
        if not passes:
            return False,True
    return True,known


def place_test(forms,p,max_depth,max_work):
    local=place_forms(forms,p)
    k=1
    # The second chart covers the pole, and is lifted with numerator fixed at one.
    directions=((branch,t) for branch,count in ((0,p),(1,1)) for t in range(count))
    inspected=0
    while True:
        remaining=[]
        for branch,t in directions:
            inspected+=1
            if inspected>max_work:
                return {"status":"work_bound","checked":inspected-1}
            x,y=(t,1) if branch==0 else (1,t)
            allowed,certain=test_coordinate(local,x,y,p,k)
            if allowed and certain:
                return {"status":"local_ratios_satisfied","checked":inspected,
                        "modulus_exponent":k,"direction":[x,y]}
            if allowed:
                remaining.append((branch,t))
        if not remaining:
            return {"status":"excluded","checked":inspected,"modulus_exponent":k}
        if k==max_depth:
            return {"status":"depth_bound","checked":inspected,"modulus_exponent":k,"remaining":len(remaining)}
        modulus=p**k
        directions=((branch,t+j*modulus) for branch,t in remaining for j in range(p))
        k+=1


def joint_directions(forms,p,k,digits,reverse):
    local=place_forms(forms,p)
    f,fd,_=forms[0]
    h,hd,_=forms[1]
    polynomials=[tuple(fd*v for v in h),tuple(hd*v for v in f)]
    common=min(strip(v,p)[1] for poly in polynomials for v in poly if v)
    polynomials=[tuple(v//p**common for v in poly) for poly in polynomials]
    if reverse:
        polynomials.reverse()
    modulus=p**k
    trunc=p**digits
    known=set()
    unresolved=0
    dirs=((t,1) for t in range(modulus))
    poles=((1,t) for t in range(0,modulus,p))
    for x,y in chain(dirs,poles):
        if not test_coordinate(local,x,y,p,k)[0]:
            continue
        a,b=(homogeneous(poly,x,y)%modulus for poly in polynomials)
        if not (a or b):
            unresolved+=1
            continue
        va=strip(a,p)[1] if a else k
        vb=strip(b,p)[1] if b else k
        v=min(va,vb)
        if k-v<digits:
            unresolved+=1
            continue
        a,b=a//p**v,b//p**v
        value=(a*pow(b,-1,trunc)%trunc,1) if b%p else (1,b*pow(a,-1,trunc)%trunc)
        known.add(value)
    return known,unresolved


def joint_chart_test(direct,reciprocal):
    result={}
    for p,k in ((2,8),(3,7),(5,5),(7,4),(11,4),(17,4),(53,3)):
        a,u=joint_directions(direct,p,k,min(k-2,3),False)
        b,v=joint_directions(reciprocal,p,k,min(k-2,3),True)
        count=len(a&b)
        result[str(p)]={"depth":k,"ratio_digits":min(k-2,3),"image_sizes":[len(a),len(b)],
                        "undetermined":[u,v],"common_known_ratios":count,
                        "excluded":count==0 and u==0 and v==0}
    return result


def bounded_search(cover,forms,row,budget,height):
    tables=[]
    M,K=int(row["seed"]["M"]),int(row["target"]["K"])
    for p in primerange(5,240):
        if M*K%p==0:
            continue
        local=place_forms(forms,p)
        choices=[t for t in range(p+1) if test_coordinate(
            local, 1 if t==p else t, 0 if t==p else 1, p,1)[0]]
        tables.append((p,choices))
    den=lcm(*(v.denominator for v in cover[0]))
    # Use y' = den*y when testing integrality on a rational quartic.
    integral_f=[int(den*den*v) for v in cover[0]]
    assert len(integral_f)==5
    report=search((integral_f,[],[]),tables,height,budget)
    report["counterexamples"]=[]
    for u,v,w in report.get("quartic_points",[]):
        X=homogeneous(forms[1][0],u,v)/Fraction(forms[1][1])
        Y=homogeneous(forms[2][0],u,v)/Fraction(forms[2][1])
        F=homogeneous(forms[0][0],u,v)/Fraction(forms[0][1])
        assert F==(Fraction(w,den))**2
        t=square_root(X/F)
        s=cube_root(abs(Y)/(Fraction(w,den)**3))
        if t and s:
            report["counterexamples"].append(genuine_solution(row,1/t,s/t))
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--max-depth",type=int,default=7)
    p.add_argument("--max-work",type=int,default=350000)
    p.add_argument("--budget",type=int,default=300000)
    p.add_argument("--height",type=int,default=100000000)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    assert min(args.max_depth,args.max_work,args.budget,args.height)>0
    saved=json.loads((DATA/"weighted_4192_two_cover.json").read_text())["rows"][0]
    assert saved["surviving_classes"]==[1]
    joint=json.loads((DATA/"weighted_4192_joint_labels.json").read_text())
    assert joint["tag"]==saved["tag"] and joint["surviving_pairs"]==[[1,1]]
    j=json.loads((DATA/"large_join_elliptic_quotients.json").read_text())["rows"]
    row=next(r for r in j if r["tag"]==saved["tag"])
    quotient=next(q for q in row["quotients"] if (q["chart"],q["direction"])==(2,"reciprocal"))
    direct=next(q for q in row["quotients"] if (q["chart"],q["direction"])==(2,"direct"))
    M,K=int(row["M"]),int(row["K"])
    a,B=int(quotient["a"]),int(quotient["B"])
    cover=verify_basis(saved["basis"],B)[0]
    forms=integral_forms(cover,a,M)
    first=json.loads((DATA/"weighted_4192_direct_two_cover.json").read_text())["rows"][0]
    direct_basis=verify_basis(first["basis"],int(direct["B"]))
    direct_forms=integral_forms(direct_basis[0],int(direct["a"]),M)
    source=json.loads((DATA/"unobstructed_sqrt3_joins.json").read_text())["unobstructed_joins"]
    target=next(r for r in source if (r["target"]["m"],r["target"]["n"])==tuple(row["tag"]))
    primes=sorted({2,3,7,13,19,31,43,109,271,331,349,M//2,*map(int,target["target"]["kfac"])})
    report={"tag":saved["tag"],"limits":[args.max_depth,args.max_work],"local":{}}
    for q in primes:
        result=place_test(forms,q,args.max_depth,args.max_work)
        report["local"][str(q)]=result
        print(q,result,flush=True)
    report["joint_classes"]=[1,1]
    report["joint_chart_places"]=joint_chart_test(direct_forms,forms)
    report["excluded_all_heights"]=any(r["status"]=="excluded" for r in report["local"].values()) or any(
        r["excluded"] for r in report["joint_chart_places"].values())
    if not report["excluded_all_heights"]:
        report["bounded_search"]=bounded_search(cover,forms,target,args.budget,args.height)
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
