#!/usr/bin/env python3
"""Build and search the nonzero dual-isogeny class for the 706860/731341 fibre."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
from warnings import catch_warnings, simplefilter

from sympy import Poly, integer_nthroot, primerange, symbols
from sympy.utilities.exceptions import SymPyDeprecationWarning

from search_kq_second_direction import component_interval, scan
from sieve_gaussian_ratio_lattices import ceil_div, determinant, dot, gauss_reduce
from verify_eisenstein_lifts import conjugate, multiply, norm, power, split_factor
from verify_kq_three_cosets import (
    add, cube_log, cube_logs, descent_classes, known_cube_classes, kummer_log,
    mod_torsion, nullspace, points_on_curve, prepare_prime, sieve_dual,
)


def binary_cubic(pair):
    a,b=pair
    return b,3*(a-b),-3*a,b


def value(coefficients,u,v):
    a,b,c,d=coefficients
    return ((a*u+b*v)*u+c*v*v)*u+d*v**3


def projective_roots(coefficients,p):
    x=symbols("x")
    poly=Poly.from_list(coefficients,x,modulus=p)
    assert not poly.is_zero
    with catch_warnings():
        simplefilter("ignore",SymPyDeprecationWarning)
        factors=poly.factor_list()[1]
    roots=[(-int(f.nth(0))*pow(int(f.nth(1)), -1,p))%p
           for f,_ in factors if f.degree()==1]
    if coefficients[0]%p==0:
        roots.append(None)
    assert all(value(coefficients,1,0)%p==0 if r is None else value(coefficients,r,1)%p==0 for r in roots)
    return roots


def bases(coefficients,primes):
    root_lists=[projective_roots(coefficients,p) for p in primes]
    for roots in product(*root_lists):
        finite,infinite,a=1,1,0
        for p,r in zip(primes,roots):
            if r is None:
                infinite*=p
            else:
                a+=finite*((r-a)*pow(finite,-1,p)%p)
                finite*=p
        left,right=gauss_reduce((finite,0),(a*infinite%finite,infinite))
        assert determinant(left,right)==prod(primes)
        assert all((v if r is None else u-r*v)%p==0
                   for p,r in zip(primes,roots) for u,v in (left,right))
        yield roots,left,right


def pairs(left,right,H):
    # Put the longer basis vector on the outside, retaining positive orientation.
    a,b=right,(-left[0],-left[1])
    D=determinant(a,b)
    corners=[x*b[1]-y*b[0] for x in (-H,H) for y in (0,H)]
    for m in range(ceil_div(min(corners),D),max(corners)//D+1):
        ix=component_interval(m*a[0],b[0],-H,H)
        iy=component_interval(m*a[1],b[1],0,H)
        if ix==() or iy==():
            continue
        limits=[r for r in (ix,iy) if r is not None]
        for n in range(max(lo for lo,_ in limits),min(hi for _,hi in limits)+1):
            u,v=m*a[0]+n*b[0],m*a[1]+n*b[1]
            if (v or u>0):
                yield u,v


def run(row,H):
    U,V,W=(row[k] for k in "UVW")
    N=U*V*W
    primes,_,dual,dims=descent_classes(U,V,W)
    assert dims==(2,1) and prod(primes)==N
    split=[p for p in primes if p%3==1]
    classes=nullspace(dual,1+len(split))
    assert len(classes)==3
    exponents=next(v for v in classes if any(v))
    eta0=power((0,1),2*exponents[0]%3)
    for p,e in zip(split,exponents[1:]):
        if e:
            pi,_=split_factor(p)
            eta0=multiply(eta0,pi if e==1 else conjugate(pi))
    M=norm(eta0)
    assert gcd(M,N//M)==1 and N%M==0
    target=3*N//M
    coefficients=binary_cubic(conjugate(eta0))
    common=gcd(*coefficients,target)
    target//=common
    coefficients=tuple(v//common for v in coefficients)
    assert common==3 and prod(p for p in primes if M%p)==target
    support=tuple(p for p in primes if M%p)
    tables=[]
    visited=primitive=exact_tests=0
    hits=[]
    for roots,a,b in bases(coefficients,support):
        length=dot(a,a)
        h2=(length+1)//2
        h=isqrt(h2)
        tables.append({"roots":roots,"basis":[a,b],"height_lower":h+(h*h<h2)})
        for u,v in pairs(a,b,H):
            visited+=1
            if not all(u%p or v%p for p in support):
                continue
            primitive+=1
            q,rem=divmod(value(coefficients,u,v),target)
            assert rem==0
            if not q or abs(q)>H**3:
                continue
            exact_tests+=1
            z,exact=integer_nthroot(abs(q),3)
            if not exact or gcd(u,v,int(z))!=1:
                continue
            z=int(z if q>0 else -z)
            a0,a1=multiply(conjugate(eta0),power((u,v),3))
            assert M*a1==3*N*z**3
            X=Fraction(M*norm((u,v)),z*z)
            Y=Fraction(M*a0,z**3)-Fraction(3*N,2)
            assert Y*Y==X**3-27*(N//2)**2
            hits.append({"coordinates":[u,v,z],"point_on_dual":[str(X),str(Y)]})
    return {"a":row["a"],"b":row["b"],"dual_class_exponents":exponents,"split_primes":split,
            "eta0":eta0,"norm":M,"coefficients":coefficients,"right_coefficient":target,
            "search_height":H,"height_lower":min(t["height_lower"] for t in tables),
            "lattices":tables,"visited":visited,"primitive_at_support":primitive,
            "exact_cube_tests":exact_tests,"independent_point_witnesses":hits}


def target_thirds(row):
    U,V,W=(row[k] for k in "UVW")
    N=U*V*W
    primes,rows,dual,dims=descent_classes(U,V,W)
    dual_certificate=sieve_dual(U,V,W,primes,dual,dims[1],400,{})
    dual_classes=dual_certificate["dual_class_candidates"]
    assert len(dual_classes)==1 and not any(dual_classes[0])
    classes=nullspace(rows,len(primes))
    _,torsion=known_cube_classes(U,V,W,primes)
    steps=[]
    for p in map(int,primerange(19,4000)):
        if p%9!=1 or N%p==0 or pow(N,(p-1)//3,p)!=1:
            continue
        B,_,diff,_=prepare_prime(U,V,W,p)
        logs=cube_logs(p)
        admissible={kummer_log(Q,B,p,logs) for Q in points_on_curve(B*B,p)
                    if add(add(Q,Q,p),Q,p) in diff}
        if len(admissible)==3:
            continue
        entries=[cube_log(q,p,logs) for q in primes]
        kept=[c for c in classes if sum(a*b for a,b in zip(c,entries))%3 in admissible]
        if len(kept)<len(classes):
            steps.append([p,sorted(admissible),len(kept)])
        classes=kept
    return {"a":row["a"],"b":row["b"],"primes":primes,
            "dual_steps":dual_certificate["dual_steps"],"third_steps":steps,
            "classes_mod_torsion":mod_torsion(classes,torsion)}


def search_target_third(row,cert,H):
    classes=cert["classes_mod_torsion"]
    assert len(classes)==1
    primes,exponents=cert["primes"],classes[0]
    N=row["U"]*row["V"]*row["W"]
    assert prod(primes)==N
    eta=prod(p**e for p,e in zip(primes,exponents))
    scale=prod(p for p,e in zip(primes,exponents) if e==1)
    coefficients=[prod(p for p,e in zip(primes,exponents) if e==j) for j in (2,1,0)]
    scales=[]
    for raw,c in zip((eta*eta,1,eta*N),coefficients):
        number,remainder=divmod(scale*raw,c)
        root,exact=integer_nthroot(number,3)
        assert not remainder and exact
        scales.append(int(root))
    pivot=max(range(3),key=coefficients.__getitem__)
    order=[i for i in range(3) if i!=pivot]+[pivot]
    root_count,visited,hits=scan([coefficients[i] for i in order],H)
    records=[]
    sign=(1,1,-1)
    for xyz in hits:
        Q=[0]*3
        for i,j in enumerate(order):
            Q[j]=sign[i]*sign[j]*xyz[i]
        u,v,z=(Fraction(x,c) for x,c in zip(Q,scales))
        X=-u*v/z**2
        Y=eta*(u/z)**3-N//2
        assert Y*Y==X**3+(N//2)**2
        records.append({"coordinates":Q,"third_point":[str(X),str(Y)]})
    return {"a":row["a"],"b":row["b"],"height":H,"coefficients":coefficients,"crt_roots":root_count,
            "exact_cube_tests":visited,"points":records}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fibres",type=Path)
    parser.add_argument("--height",type=int,default=10**15)
    parser.add_argument("--third-height",type=int,default=300000000000000)
    parser.add_argument("--json",type=Path,required=True)
    args=parser.parse_args()
    rows=json.loads(args.fibres.read_text(encoding="utf-8"))
    row=next(r for r in rows if (r["a"],r["b"])==(706860,731341))
    result=run(row,args.height)
    targets=[r for r in rows if r["a"] in (134904,706860,184044)]
    conditional=[target_thirds(r) for r in targets]
    selected=next(i for i,r in enumerate(targets) if r["a"]==134904)
    result["conditional_thirds"]=conditional
    result["target_third_search"]=search_target_third(targets[selected],conditional[selected],args.third_height)
    args.json.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print({k:result[k] for k in ("coefficients","right_coefficient","height_lower","visited",
                                  "exact_cube_tests","independent_point_witnesses")})
    print(result["target_third_search"])
if __name__=="__main__":
    main()
