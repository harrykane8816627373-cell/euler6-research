"""Use a formal-group congruence to prescribe a quartic denominator on actual elliptic points."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path

from sympy import primerange

from audit_elliptic_residuals import pari
from cayley_sixth_pairs import multiply
from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod


Q=2353
COEFFICIENTS=(-Q,Q**2,0)
P=(Fraction(Q,49),Fraction(5536609,343))
T=(Fraction(18100),Fraction(2293270))


def signed_multiple(point,n):
    if n<0:
        point=point[0],-point[1]
    return multiply(COEFFICIENTS,point,abs(n))


def cyclic_reduction(point,q):
    finite=tuple(t.numerator*pow(t.denominator,-1,q)%q for t in point)
    cycle=[None]
    current=finite
    while current is not None:
        cycle.append(current)
        current=add_mod(current,finite,*COEFFICIENTS[:2],q)
    return cycle


def formal_readout(point,q):
    x,y=point
    z=-x/y
    assert z.numerator%q==0 and z.denominator%q
    return (z.numerator//q)*pow(z.denominator,-1,q*q)%(q*q)


def ceil_div(a,b):
    return -((-a)//b)


def lift_indices(base,period,residue,step,height):
    low=ceil_div(-height-base,period)
    top=(height-base)//period
    start=residue+ceil_div(low-residue,step)*step
    return range(start,top+1,step)


def congruence_rows(q,height):
    cp,ct=cyclic_reduction(P,q),cyclic_reduction(T,q)
    A,B=lcm(2,len(cp)),lcm(2,len(ct))
    M=q*q
    g,h=formal_readout(signed_multiple(P,2*A),q),formal_readout(signed_multiple(T,2*B),q)
    divisor=gcd(h,M)
    step=M//divisor
    pinv=pow(h//divisor,-1,step)
    entries=[]
    hits=[]
    for a0 in range(-A//2,A//2):
        if a0%2==0:
            continue
        for b0 in range(-B//2,B//2):
            if b0%2:
                continue
            residue=add_mod(cp[a0%len(cp)],ct[b0%len(ct)],*COEFFICIENTS[:2],q)
            if residue is None or residue[0]==0 or residue[1]!=0:
                continue
            base=add_points(COEFFICIENTS,signed_multiple(P,a0),signed_multiple(T,b0))
            f=formal_readout(add_points(COEFFICIENTS,base,base),q)
            entries.append({"base":[a0,b0],"two_torsion_reduction":residue,"offset":f})
            for j in lift_indices(a0,A,0,1,height):
                rhs=-(f+j*g)
                if rhs%divisor:
                    continue
                for k in lift_indices(b0,B,(rhs//divisor)*pinv%step,step,height):
                    a,b=a0+A*j,b0+B*k
                    assert abs(a)<=height and abs(b)<=height and (f+j*g+k*h)%M==0
                    hits.append((a,b,j,k,a0,b0))
    hits.sort(key=lambda r:(max(abs(r[0]),abs(r[1])),abs(r[0])+abs(r[1]),-r[0],r[1]))
    return {"prime":q,"periods":[A,B],"linear_coefficients":[g,h],"modulus":M,
            "initial_charts":entries,"indices":hits}


def exact_seed(gp,q,a,b):
    # Take a known sixth power out of the quartic, then reverse both elliptic maps.
    code=("default(factor_proven,1);"
          f"c={Q};q={q};E=ellinit([0,-c,0,c^2,0]);P=[c/49,5536609/343];T=[18100,2293270];"
          f"Z=elladd(E,ellmul(E,P,{a}),ellmul(E,T,{b}));\n"
          "if(!issquare(Z[1]/c,&t),error(\"missing Kummer square\"));\n"
          "u=abs(numerator(t));v=denominator(t);if(u>v,my(s=u);u=v;v=s);"
          "L=u^2+v^2;B=u^4-u^2*v^2+v^4;\n"
          "if(gcd(u,v)!=1 || !issquare(B/c) || B%q^6,error(\"quartic check failed\"));\n"
          "Q=B/q^6;N=L*Q;w=q;r=u*v;"
          "if(3*r^2+Q*w^6!=L^2 || N*q^6!=u^6+v^6,error(\"norm check failed\"));\n"
          "x=-3*Q*w^2;y=9*Q*r;X=3*L^2/w^2;Y=9*L^2*r/w^3;"
          "if(y^2!=x^3+27*N^2 || Y^2!=X^3-27*L^4*Q,error(\"elliptic map check failed\"));\n"
          "if(!issquare(L+2*r,&s1) || !issquare(L-2*r,&s2),error(\"square inverse failed\"));"
          "if((s1-s2)/2!=u || (s1+s2)/2!=v,error(\"inverse lost the bases\"));\n"
          "print([valuation(B,q),valuation(L,q)]);"
          "print([Str(u),Str(v),Str(N),Str(L),Str(Q)]);quit(0);\n")
    lines=pari(gp,code,stack=650_000_000,timeout=120).splitlines()
    val_q,val_l=json.loads(lines[0])
    u,v,N,L,Q0=json.loads(lines[1])
    assert val_q>=6 and val_l==0
    summary={"indices":[a,b],"denominator":q,"quartic_valuation":val_q,
             "numerator_digits":[len(u),len(v)],"sum_digits":len(N),
             "numerator_hashes":[sha256(t.encode("ascii")).hexdigest() for t in (u,v)],
             "sum_hash":sha256(N.encode("ascii")).hexdigest()}
    coordinates={"denominator":q,"indices":[a,b],"numerators":[u,v],"N":N,"L":L,"Q":Q0}
    return summary,coordinates


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--bound",type=int,default=320)
    parser.add_argument("--prime-cap",type=int,default=97)
    parser.add_argument("--coordinates",type=Path,help="optionally export the full large integers")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if min(args.bound,args.prime_cap)<1:
        parser.error("use positive bounds")
    assert all(y*y==x*(x*x-Q*x+Q*Q) for x,y in (P,T))
    results=[]
    bank=[]
    for q in primerange(13,args.prime_cap+1):
        if q%12!=1 or Q%q==0:
            continue
        row=congruence_rows(q,args.bound)
        if row["indices"]:
            best=row["indices"][0]
            summary,coords=exact_seed(args.gp,q,*best[:2])
            bank.append(coords)
            row["constructed_seed"]=summary
            print(q,summary["indices"],summary["numerator_digits"],summary["quartic_valuation"],flush=True)
        results.append(row)
    result={"twist":Q,"points":[list(map(str,p)) for p in (P,T)],"coefficient_bound":args.bound,
            "prime_cap":args.prime_cap,"denominator_trials":results}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    if args.coordinates:
        args.coordinates.write_text(json.dumps({"seeds":bank},indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
