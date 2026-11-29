#!/usr/bin/env python3
"""Filter signed polynomial sections jointly with the first elliptic covering."""

import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt
from pathlib import Path
from time import perf_counter

from audit_elliptic_residuals import pari


PLACES = ((2,64), (3,27), (7,49), (5,5), (11,11), (13,13), (19,19), (31,31))


@cache
def residue_tables(p, modulus):
    squares, roots = set(), {}
    for x in range(modulus):
        value = pow(x,2,modulus)
        squares.add((value,x%p != 0))
        roots.setdefault(value,[]).append(x)
    rhs = {((r+s)%modulus,(r-s)%modulus,u or v)
           for (r,u),(s,v) in product(squares,repeat=2)}
    lhs = {((f*f-a*a)%modulus,f*a%modulus,f%p != 0 or a%p != 0)
           for f,a in product(range(modulus),repeat=2)}
    return roots,lhs,rhs


@cache
def compatible(p, modulus, n, z, radicand):
    roots,lhs,rhs = residue_tables(p,modulus)
    if radicand not in roots:
        return False
    side = {(z*b%modulus,n*z*d%modulus,unit) for b,d,unit in rhs}
    return any((2*n*A%modulus,R*fa%modulus,True) in side
                or (unit and (2*n*A%modulus,R*fa%modulus,False) in side)
                for R in roots[radicand] for A,fa,unit in lhs)


def finite_rows(n,z,radicand):
    return next((p for p,m in PLACES if not compatible(p,m,n%m,z%m,radicand%m)),None)


def rank_and_class(n,z,R,gp,timeout):
    k = Fraction(R,4*n*n)
    mu = Fraction(z,2*n)
    K,d = k.numerator,k.denominator
    script = (
        "default(factor_proven,1);\n"
        "cl(P,b,d)={if(#P==1,return(1));if(P[1]==-b,return(-b*d^2));P[1]+b};\n"
        "verify()={"+
        f"my(e=ellinit([0,{2*K*K+d*d},0,{K*K*(K*K+d*d)},0]),b={K*K},"
        f"m={mu},top={z},bottom={n},d={d});"
        "my(r=ellrank(e),tors=elltors(e),free=r[4],matched=0);"
        "if(r[1]!=r[2] || #free!=r[1],print([\"rank interval\",r[1],r[2],#free]);return());"
        "if(#free,free=ellsaturation(e,free,3)); my(g=concat(free,tors[3]));"
        "my(box=concat(vector(#free,i,[0,1]),apply(o->[0,o-1],tors[2])));"
        "forvec(k=box,my(P=[0]);for(i=1,#g,if(k[i],P=elladd(e,P,ellmul(e,g[i],k[i]))));"
        "if(!issquare(cl(P,b,d)*top/bottom),next);matched=1;"
        "for(j=0,if(#free,12,0),my(Q=if(j,elladd(e,P,ellmul(e,free[1],2*j)),P));"
        "if(#Q<2 || Q[1]<=0,next);"
        "my(t=abs(Q[2]/(d*Q[1])),sp);"
        "if(!ispower(2*(Q[1]+b)/(d^2*m),2,&sp),error(\"class mismatch\"));"
        "my(sm=2*(("+str(k)+")/m)*t/sp,r1=abs(sp+sm)/2,s1=abs(sp-sm)/2);"
        "if(r1*s1,print([\"lift\",r[1],Str(t),Str(r1),Str(s1)]);return());"
        "));print([if(!matched,\"missing square class\",if(!#free,\"rank zero, no nonzero lift\","
        "\"class present, finite probe empty\")),r[1]]);};\n"
        "iferr(verify(),e,print(e);quit(1));quit(0);\n"
    )
    try:
        result = json.loads(pari(gp,script,stack=128000000,timeout=timeout))
    except subprocess.TimeoutExpired:
        return ["timeout"]
    if result[0] == "lift":
        t,r,s = (Fraction(x) for x in result[2:])
        assert mu*(r*r+s*s)==t*t-1 and (r*r-s*s)**2==(2*k*t/mu)**2
    return result


def run(path,gp,timeout):
    start = perf_counter()
    data = path.read_bytes()
    encoding = "utf-16" if data.startswith((b"\xff\xfe",b"\xfe\xff")) else "utf-8-sig"
    counts = Counter()
    for line in data.decode(encoding).splitlines():
        i,j,n,z = map(int,line.split())
        assert 0 < i+j and i**3+j**3+2*n**3==z**3
        counts["positive residual cubic relations"] += 1
        radicand = 2*n*(2*n**3+i*j*(i+j))
        if radicand <= 0:
            counts["nonpositive radicand"] += 1
            continue
        obstruction = finite_rows(n,z,radicand)
        if obstruction:
            counts[f"joint congruence obstruction {obstruction}"] += 1
            continue
        counts["passes joint congruences"] += 1
        R = isqrt(radicand)
        if R*R != radicand:
            continue
        counts["exact sections"] += 1
        result = rank_and_class(n,z,R,gp,timeout)
        counts[result[0]] += 1
        print((i,j,n,z,R),result,flush=True)
    print(dict(counts),f"seconds={perf_counter()-start:.3f}")


def verify_controls(gp,timeout):
    # (f,a,r,s)=(4,1,1,3) gives mu=3/2, lambda=-1, represented by
    # (n,z,R)=(1,3,-6) in the first-layer homogeneous equations.
    assert finite_rows(1,3,36) is None
    assert (1**2+3**2)*3==2*(4**2-1) and 3*(1**2-3**2)==-6*4
    assert finite_rows(4,7,28**2)==5
    positive = rank_and_class(1,3,6,gp,timeout)
    assert positive[0]=="lift" and Fraction(positive[2])==4
    assert {Fraction(x) for x in positive[3:]}=={1,3}
    assert rank_and_class(4,7,28,gp,timeout)==["missing square class",1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--timeout",type=int,default=45)
    args = parser.parse_args()
    if args.timeout < 1:
        parser.error("positive timeout required")
    verify_controls(args.gp,args.timeout)
    run(args.input,args.gp,args.timeout)
