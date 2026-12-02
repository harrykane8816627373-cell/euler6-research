#!/usr/bin/env python3
"""Certify the local four-sixth-sum conditions on quadratic-product orbits."""

import argparse
import json
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from audit_elliptic_residuals import pari
from descend_four_block_difference import sixth_sum_local_exceptions


SCALE = 1 << 72
D1 = 9792133
D2 = 1027513
P1 = (D1*Fraction(43,42)**2,Fraction(D1**2*43,42**3))
P2 = (Fraction(1333014192673,112896),Fraction(1610196771621510449,37933056))
Q2 = (Fraction(100759101223149978154677553,86174851990024881216),
      Fraction(1646780303443523383699120661567360108471,799964692465118354390646452736))


def on_curve(d, point):
    x,y = point
    return y*y==x*(x*x+d*x+d*d)


def square_root(value):
    n,m = value.as_integer_ratio()
    f,a = isqrt(n),isqrt(m)
    if f*f!=n or a*a!=m:
        raise ArithmeticError(f"{value} is not a rational square")
    return Fraction(f,a)


def reduce_point(point,p):
    if point[0].denominator%p==0:
        return None
    return tuple(z.numerator*pow(z.denominator,-1,p)%p for z in point)


def add(d,p,left,right):
    if left is None:
        return right
    if right is None:
        return left
    x,y = left
    u,v = right
    if x==u and (y+v)%p==0:
        return None
    if x==u:
        slope = (3*x*x+2*d*x+d*d)*pow(2*y,-1,p)%p
    else:
        slope = (v-y)*pow(u-x,-1,p)%p
    X = (slope*slope-d-x-u)%p
    return X,(slope*(x-X)-y)%p


def cycle(d,p,point):
    values = [None]
    current = point
    while current is not None:
        values.append(current)
        current = add(d,p,current,point)
    return values


def zero_difference(d,p,point):
    return point is not None and pow(point[0]*pow(d,-1,p)%p,3,p)==1


def integrate_bounds(limit, degree):
    """Bounds for the integral of sqrt(3)/sqrt(1+x^2+x^4) from 0 to limit."""
    moments = [limit**(2*j+1)/(2*j+1) for j in range(2*degree+1)]
    coefficients = [1]
    weight,lower = Fraction(1),Fraction(0)
    for k in range(degree+1):
        lower += weight*sum(c*m for c,m in zip(coefficients,moments))
        if k==degree:
            break
        next_coefficients = [0]*(len(coefficients)+2)
        for j,c in enumerate(coefficients):
            next_coefficients[j] += 2*c
            next_coefficients[j+1] -= c
            next_coefficients[j+2] -= c
        coefficients = next_coefficients
        weight *= Fraction(2*k+1,6*(k+1))
    return lower,lower+3*limit*Fraction(2,3)**(degree+1)


def outward_phase(ratio, degree=144):
    base_low,base_high = integrate_bounds(Fraction(1),degree)
    low,high = integrate_bounds(1/ratio,degree)
    left = SCALE*low/(4*base_high)
    right = SCALE*high/(4*base_low)
    return left.numerator//left.denominator,-(-right.numerator//right.denominator)


def phase_sum(i,j,p,q=(0,0)):
    return (min(i*p[0],i*p[1])+min(j*q[0],j*q[1]),
            max(i*p[0],i*p[1])+max(j*q[0],j*q[1]))


def positive_phase(bounds):
    low,high = (4*x for x in bounds)
    left,right = low//SCALE,high//SCALE
    if left!=right or low%SCALE==0 or high%SCALE==0:
        return None
    return left%4 in (0,3)


def reduction_certificate():
    cyclic = cycle(D1,31,reduce_point(P1,31))
    p = cycle(D2,31,reduce_point(P2,31))
    q = cycle(D2,31,reduce_point(Q2,31))
    assert len(cyclic)==len(p)==5 and len(q)==10
    assert not any(zero_difference(D1,31,point) for point in cyclic)
    assert p[1]==q[2]
    assert [j for j,point in enumerate(q) if zero_difference(D2,31,point)]==[5]

    p379 = cycle(D2,379,reduce_point(P2,379))
    q379 = cycle(D2,379,reduce_point(Q2,379))
    assert (len(p379),len(q379))==(60,30)
    a,b = p379[20],q379[20]
    subgroup = cycle(D2,379,a)
    assert len(subgroup)==len(cycle(D2,379,b))==3 and b not in subgroup
    count5 = 1+sum((y*y-x*(x*x+D2*x+D2*D2))%5==0 for x in range(5) for y in range(5))
    assert D2%5 and count5==4
    return {"cyclic_mod_31":cyclic,"rank_two_mod_31Q":q,"rank_two_P_equals":2,
            "rank_two_forbidden_index_mod_10":5,"independence_prime":379,
            "reduction_orders":[len(p379),len(q379)],"projected_order_3":[a,b],
            "good_count_mod_5":count5}


def cyclic_scan(bound, phase):
    counts = dict(odd=0, locally_soluble=0, wrong_real_branch=0, undecided=0)
    first = []
    for i in range(1,bound+1,2):
        counts["odd"] += 1
        keep = positive_phase((i*phase[0],i*phase[1]))
        if keep is None:
            counts["undecided"] += 1
        elif keep:
            counts["locally_soluble"] += 1
            if len(first)<12:
                first.append(i)
        else:
            counts["wrong_real_branch"] += 1
    return {"index_bound":bound,"first_indices":first,**counts}


def rank_two_scan(bound, p, q):
    counts = dict(odd_sum=0, locally_soluble=0, wrong_real_branch=0, obstruction_at_31=0,undecided=0)
    for j in range(bound+1):
        for i in range(-bound if j else 1,bound+1):
            if (i+j)%2==0:
                continue
            counts["odd_sum"] += 1
            if (2*i+j)%10==5:
                counts["obstruction_at_31"] += 1
                continue
            keep = positive_phase(phase_sum(i,j,p,q))
            if keep is None:
                counts["undecided"] += 1
            elif keep:
                counts["locally_soluble"] += 1
            else:
                counts["wrong_real_branch"] += 1
    return {"coefficient_bound":bound,**counts}


def gp_point(point):
    return "["+",".join(str(x) for x in point)+"]"


def exact_crosscheck(gp,d,p,q,indices,p_phase,q_phase,exceptions):
    program = (f"d={d};E=ellinit([0,d,0,d^2,0]);P={gp_point(p)};Q={gp_point(q) if q else '[0]'};"
               f"idx={list(map(list,indices))};"
               "foreach(idx,v,R=elladd(E,ellmul(E,P,v[1]),ellmul(E,Q,v[2]));"
               "if(!issquare(R[1]/d,&t),error(\"square class lost\"));"
               "print([numerator(t),denominator(t)]));quit(0);\n")
    rows = list(map(json.loads,pari(gp,program,timeout=60).splitlines()))
    assert len(rows)==len(indices)
    verified = []
    for (i,j),(f,a) in zip(indices,rows):
        assert gcd(f,a)==1 and a%42==0 and f!=a
        phase_ok = positive_phase(phase_sum(i,j,p_phase,q_phase))
        assert phase_ok==(f>a)
        f,a = max(f,a),min(f,a)
        numerator = f**4+f*f*a*a+a**4
        root,r = divmod(numerator,d)
        assert not r and isqrt(root)**2==root
        residues = {p:(pow(f,6,p)-pow(a,6,p))%p for p in (8,9,*exceptions)}
        exact_ok = (residues[8]==residues[9]==1
                    and all(residues[p] not in excluded for p,excluded in exceptions.items()))
        assert exact_ok==(phase_ok and (q is None or (2*i+j)%10!=5))
        verified.append({"indices":[i,j],"phase_positive":phase_ok,
                         "F":str(f),"A":str(a),"residues":residues,"local_match":exact_ok})
    return verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--odd-bound",type=int,default=1000001)
    parser.add_argument("--box",type=int,default=1000)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    if min(args.odd_bound,args.box)<1:
        parser.error("positive search bounds are required")
    for d,R in ((D1,P1),(D2,P2),(D2,Q2)):
        assert on_curve(d,R) and R[1]>0
        assert square_root(R[0]/d).denominator%42==0
    cert = reduction_certificate()
    phases = [outward_phase(square_root(R[0]/d)) for d,R in ((D1,P1),(D2,P2),(D2,Q2))]
    exceptions = sixth_sum_local_exceptions()
    assert exceptions=={7:[0,5,6],13:[5,6,7,8],31:[0]}
    cyclic = exact_crosscheck(args.gp,D1,P1,None,[(i,0) for i in range(1,16,2)],
                              phases[0],(0,0),exceptions)
    two_dimensional = exact_crosscheck(args.gp,D2,P2,Q2,
                                      [(i,j) for j in range(5) for i in range(-4 if j else 1,5)
                                       if (i+j)%2],phases[1],phases[2],exceptions)
    result = {"finite_reductions":cert,"phase_interval_scale":str(SCALE),
              "phase_interval_endpoints":[list(map(str,p)) for p in phases],
              "cyclic_scan":cyclic_scan(args.odd_bound,phases[0]),
              "rank_two_scan":rank_two_scan(args.box,phases[1],phases[2]),
              "exact_cyclic_checks":cyclic,"exact_rank_two_checks":two_dimensional}
    output = json.dumps(result,indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
