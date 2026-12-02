#!/usr/bin/env python3
"""Construct right-first exact Gaussian anchors and lift them to cubic seeds."""

import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, isprime, primerange, sqrt_mod
from sympy.ntheory.modular import crt

from audit_elliptic_residuals import pari
from kq_local_points import Ball, InsufficientPrecision, rational_multiple
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod, certify_candidate, reduce
from verify_gaussian_right_formal import ec_multiple, unit_data
from verify_k3_exact import valuation


RIGHT_GENERATOR = (Fraction(2496), Fraction(112320))
RIGHT_COEFFS = (-627, 624**2, 0)
BRIDGE_TERMS = (7, 9, 12, 21)
BRIDGE_K = sum(t**6 for t in BRIDGE_TERMS)
BRIDGE_BASIS = (
    (Fraction(4048356), Fraction(7930729404)),
    (Fraction(2586038651823557300916, 929525644063129),
     Fraction(120504571707515061607987872875436, 28339492167850896716867)),
)
BRIDGE_COEFFS = (0, 0, -432*BRIDGE_K**2)
SMALL_TERMS = (1, 1, 1, 2)
SMALL_K = sum(t**6 for t in SMALL_TERMS)
SMALL_BRIDGE = (Fraction(13132, 81), Fraction(1110860, 729))
SMALL_PLUS = (Fraction(49, 36), Fraction(1801, 216))
SMALL_MINUS = ((Fraction(23), Fraction(110)), (Fraction(17, 4), Fraction(25, 8)))
LARGE_PLUS = (Fraction(-154671, 1225), Fraction(400802858, 42875))
LARGE_DUAL = (Fraction(-12119538753039, 11525310736),
              Fraction(43763837243613641289, 1237311259374016))



def rational_pair(n):
    x,y = ec_multiple(RIGHT_GENERATOR,n,RIGHT_COEFFS)
    ratio = square_root(x/624)
    if ratio is None or not ratio:
        raise ArithmeticError("the right anchor left its squareclass")
    u,v = ratio.numerator,ratio.denominator
    W = abs(y/(624*ratio))*v*v
    assert W*W==624*(u**4+v**4)-627*u*u*v*v
    D = u**6+v**6
    X = 25*(u**4-u*u*v*v+v**4)
    Y = X*W/5
    assert Y*Y==X**3-25*D*D
    return (u,v), D, (Fraction(X),Y)


def multiply(left, right):
    a,b = left
    c,d = right
    return a*c-b*d, a*d+b*c


def power(base, n):
    answer = 1,0
    while n:
        if n%2:
            answer = multiply(answer,base)
        n //= 2
        if n:
            base = multiply(base,base)
    return answer


def norm(z):
    a,b = z
    return a*a+b*b


def split_gaussian_prime(p):
    root = int(sqrt_mod(-1,p))
    u,v = p,root
    while v*v>p:
        u,v = v,u%v
    w = isqrt(p-v*v)
    if v*v+w*w!=p:
        raise ArithmeticError(f"Cornacchia failed for {p}")
    return v,w


@cache
def integer_norms(N):
    factors = {int(p):int(e) for p,e in factorint(N).items()}
    if prod(p**e for p,e in factors.items())!=N or any(p>=2**64 or not isprime(p) for p in factors):
        raise ArithmeticError("incomplete certified norm factorization")
    choices = [(1,0)]
    for p,e in factors.items():
        if p==2:
            options = [power((1,1),e)]
        elif p%4==3:
            assert e%2==0
            options = [(p**(e//2),0)]
        else:
            a,b = split_gaussian_prime(p)
            options = [multiply(power((a,b),k),power((a,-b),e-k)) for k in range(e+1)]
        choices = [multiply(x,y) for x in choices for y in options]
    assert all(norm(z)==N for z in choices)
    return sorted({tuple(sorted(map(abs,z))) for z in choices})


def minimal_norm(R):
    factorization = factorint(R.denominator)
    assert prod(p**e for p,e in factorization.items())==R.denominator
    assert all(p<2**64 and isprime(p) for p in factorization)
    divisor = int(prod(p**((e+1)//2) for p,e in factorization.items()))
    N = R*divisor**2
    assert N.denominator==1
    return divisor,integer_norms(N.numerator)


def gaussian_anchor(right, D, point):
    u,v = right
    X,Y = point
    delta, Z = 3*D/X, Y/(3*X)
    beta = u**3+v**3,u**3-v**3
    r,s = multiply(beta,(Y/X**2,5*D/X**2))
    R = 2*D/X
    assert r*r+s*s==R and delta==3*R/2
    assert delta*(Fraction(25,27)*delta*delta+3*Z*Z)==D
    return R,delta,Z,(r,s)


def anchor_rows(max_index):
    rows = []
    for n in range(1,max_index+1,2):
        right,D,point = rational_pair(n)
        R,delta,Z,explicit = gaussian_anchor(right,D,point)
        scale, phases = minimal_norm(R)
        assert R==Fraction(2,25)*sum(t*t for t in right)
        rows.append({"index":n,"right":right,"D":D,
                     "mordell_point":[str(z) for z in point],
                     "explicit_norm_pair":[str(z) for z in explicit],
                     "minimum_denominator":scale,"minimal_phases":phases})
    return rows


def bridge_bases(point, K):
    x,y = point
    assert x>0 and y*y==x*x*x-432*K*K
    F,A = (y+36*K)/(6*x),(y-36*K)/(6*x)
    assert F**3-A**3==K
    return F,A


def is_local_square(value, p):
    e,u = unit_data(value,p,8 if p==2 else p)
    return e%2==0 and (u==1 if p==2 else pow(u,(p-1)//2,p)==1)


def integer_bridges(bound):
    """Match four distinct sixth terms to exact positive cubic differences."""
    wings = {}
    for terms in combinations(range(1,bound+1),4):
        if gcd(*terms)==1:
            wings.setdefault(sum(x**6 for x in terms),[]).append(terms)
    maximum = sum((bound-i)**6 for i in range(4))
    hits = []
    cubic_differences = 0
    for F in range(2,isqrt(maximum//3)+3):
        F3 = F**3
        A = F-1
        K = F3-A**3
        if K>maximum:
            break
        while A>0 and K<=maximum:
            cubic_differences += 1
            for terms in wings.get(K,()):
                hits.append({"terms":terms,"F":F,"A":A,"K":K})
            K += 3*A*A-3*A+1
            A -= 1
    return {"four_term_height":bound,"distinct_sums":len(wings),
            "cubic_differences":cubic_differences,"hits":sorted(hits,key=lambda row:(row["K"],row["F"]))}


def quotient_constants(K):
    return -K**3,K**3,-K,K,16*K*K,-432*K*K


def rank_report(gp, cases):
    received = []
    for terms in cases:
        K = sum(t**6 for t in terms)
        values = quotient_constants(K)
        program = (f"B={list(values)};for(i=1,6,E=ellinit([0,B[i]]);r=ellrank(E,1);"
                   "print([i,r[1],r[2],r[3],elltors(E)[1]]);if(!r[2],break));quit(0);\n")
        bounds = []
        for i,lo,hi,cassels,order in map(json.loads,pari(gp,program,stack=176000000,timeout=45).splitlines()):
            bounds.append({"constant":str(values[i-1]),"rank_bounds":[lo,hi],
                           "cassels_pairing_dimension":cassels,"torsion_order":order})
        received.append({"terms":terms,"K":K,"quotients":bounds,
                         "all_ranks_positive":len(bounds)==6 and all(r["rank_bounds"][0]>0 for r in bounds)})
    return received


def padic_multiples(point, p, count, prec):
    base = tuple(Ball.rational(p,x,prec) for x in point)
    values = [None]
    for n in range(1,count+1):
        try:
            values.append(rational_multiple(BRIDGE_COEFFS,base,n))
        except InsufficientPrecision:
            values.append(())
    return values


def combine(left, right, sign):
    if right is not None and sign<0:
        right = right[0],-right[1]
    if left is None:
        return right
    if right is None:
        return left
    x,y = left
    u,v = right
    slope = (v-y)/(u-x)
    X = slope*slope-x-u
    return X,slope*(x-X)-y


def padic_square(value):
    e = value.valuation()
    if e%2:
        return False
    if value.prime==2:
        if value.cutoff-e<3:
            raise InsufficientPrecision
        return value.unit%8==1
    return pow(value.unit,(value.prime-1)//2,value.prime)==1


def index_search(bound):
    indices = [(m,n,e) for m in range(bound+1) for n in range(-bound,bound+1)
               if m or n>0 for e in (1,-1)]
    count = len(indices)
    phases = []
    for p in (7,3,2):
        remaining = []
        unresolved = indices
        for prec in (96,192,384):
            retry = []
            left,right = (padic_multiples(P,p,bound,prec) for P in BRIDGE_BASIS)
            for m,n,e in unresolved:
                try:
                    if left[m]==() or right[abs(n)]==():
                        raise InsufficientPrecision
                    x,y = combine(left[m],right[abs(n)],n)
                    F,A = (e*y+36*BRIDGE_K)/(6*x),(e*y-36*BRIDGE_K)/(6*x)
                    if padic_square(F) and padic_square(A):
                        remaining.append((m,n,e))
                except InsufficientPrecision:
                    retry.append((m,n,e))
            unresolved = retry
            if not unresolved:
                break
        phases.append({"prime":p,"passed":len(remaining),"unresolved":unresolved})
        indices = remaining
    indices.sort(key=lambda z:(2*z[0]**2+3*z[1]**2,z))
    checked_signs = []
    for m,n,e in indices:
        x,y = add_points(BRIDGE_COEFFS,ec_multiple(BRIDGE_BASIS[0],m,BRIDGE_COEFFS),
                         ec_multiple(BRIDGE_BASIS[1],n,BRIDGE_COEFFS))
        F,A = bridge_bases((x,e*y),BRIDGE_K)
        checked_signs.append([m,n,e,A>0])
        if A<=0:
            continue
        assert all(is_local_square(F,p) and is_local_square(A,p) for p in (2,3,7))
        roots = [square_root(F),square_root(A)]
        candidate = None
        if all(roots):
            candidate = certify_candidate((roots[0],roots[1],*BRIDGE_TERMS[:2]),BRIDGE_TERMS[2:])
        return {"bound":bound,"tested_signed_indices":count,"phases":phases,
                "checked_signs":checked_signs,"positive_seed":{
                    "indices":[m,n,e],"numerator_bits":[F.numerator.bit_length(),A.numerator.bit_length()],
                    "denominator_bits":[F.denominator.bit_length(),A.denominator.bit_length()],
                    "rational_squares":[r is not None for r in roots],
                    "product_square":square_root(F*A) is not None,"counterexample":candidate}}
    return {"bound":bound,"tested_signed_indices":count,"phases":phases,
            "checked_signs":checked_signs,"positive_seed":None}


def formal_progression(primes):
    local = []
    P = BRIDGE_BASIS[0]
    for p in primes:
        mod = 8 if p==2 else p
        m = None
        for n in range(1,4*p+20):
            point = ec_multiple(P,n,BRIDGE_COEFFS)
            if point is not None and point[1]:
                e,u = unit_data(-point[0]/point[1],p,mod)
                if e>0:
                    m = n
                    break
        if m is None:
            raise ArithmeticError(f"formal subgroup not reached at {p}")
        if p==2 and e<4:
            m *= 2**(4-e)
            x,y = ec_multiple(P,m,BRIDGE_COEFFS)
            e,u = unit_data(-x/y,p,mod)
            assert e>=4
        local.append((p,m,e,u,mod))
    M = lcm(*(m for _,m,_,_,_ in local))
    M *= prod(p**((e+valuation(M//m,p)+valuation(6,p))%2)
              for p,m,e,_,_ in local)
    units = []
    for p,m,e,u,mod in local:
        q = M//m
        v = valuation(q,p)
        assert (e+v+valuation(6,p))%2==0
        units.append((-pow((6//p**valuation(6,p))*u*(q//p**v),-1,mod))%mod)
    moduli = [row[-1] for row in local]
    residue,period = map(int,crt(moduli,units))
    assert all(residue%mod==unit for mod,unit in zip(moduli,units,strict=True))
    return {"indices":[M*residue,M*period],"prime_bases":local}


def large_minus_point():
    x,y = LARGE_DUAL
    B = 27*BRIDGE_K
    assert y*y==x**3+B
    X = (x**3+4*B)/(9*x*x)
    Y = y*(x**3-8*B)/(27*x**3)
    assert X>0 and Y*Y==X**3-BRIDGE_K and X.denominator>1
    return X,Y


def finite_cycle(point, p):
    generator = tuple(reduce(x,p) for x in point)
    values = [None]
    current = generator
    while current is not None:
        values.append(current)
        if len(values)>p+1+2*(isqrt(p)+1):
            raise ArithmeticError("finite orbit exceeded the Hasse bound")
        current = add_mod(current,generator,0,0,p)
    return values


def independence_certificate():
    counts = {}
    for p in (7,19):
        assert (6*BRIDGE_K)%p
        counts[p] = 1+sum(1 if y2==0 else 2 if pow(y2,(p-1)//2,p)==1 else 0
                          for x in range(p) for y2 in [(x**3+BRIDGE_COEFFS[2])%p])
    assert gcd(*counts.values())==3 and cube_root(Fraction(BRIDGE_K)) is None
    cycles = [finite_cycle(P,31) for P in BRIDGE_BASIS]
    orders = [len(cycle) for cycle in cycles]
    two_torsion = [cycle[3] for cycle in cycles]
    assert orders==[6,6] and two_torsion==[(22,0),(23,0)]
    return {"torsion_point_counts":counts,"no_rational_3_torsion":True,
            "independence_prime":31,"orders":orders,"distinct_2_torsion":two_torsion}


def cube_root(value):
    """The nonnegative rational cube root, when it exists."""
    a,success_a = integer_nthroot(abs(value.numerator),3)
    b,success_b = integer_nthroot(value.denominator,3)
    return Fraction(a,b) if success_a and success_b else None


def single_square(K, sign, points, bound, terms):
    if len(points)==1:
        indices = [(n,) for n in range(1,bound+1)]
    else:
        indices = [(m,n) for m in range(bound+1) for n in range(-bound,bound+1) if m or n>0]
    count = len(indices)
    C = (0,0,sign*K)
    steps = []
    for p in map(int,primerange(7,1200)):
        if p%3!=1 or (6*K)%p==0 or any(x.denominator%p==0 for point in points for x in point):
            continue
        cycles = [finite_cycle(point,p) for point in points]
        residues = {pow(x,3,p) for x in range(p)}
        surviving = []
        for index in indices:
            x = cycles[0][index[0]%len(cycles[0])]
            if len(cycles)==2:
                y = cycles[1][index[1]%len(cycles[1])]
                x = add_mod(x,y,0,0,p)
            if x is None or x[1] in residues:
                surviving.append(index)
        steps.append([p,len(surviving)])
        indices = surviving
        if not indices:
            break
    exact = []
    for index in indices:
        Q = None
        for P,n in zip(points,index,strict=True):
            Q = add_points(C,Q,ec_multiple(P,n,C))
        if Q is None:
            continue
        x,y = Q
        root = cube_root(y)
        if x<=0 or not root:
            continue
        full = square_root(x)
        solution = None
        if full:
            f,a = (root,full) if sign>0 else (full,root)
            solution = certify_candidate((f,a,*terms[:2]),terms[2:])
        exact.append({"indices":index,"sixth_root":str(root),"remaining_square":str(x),
                      "counterexample":solution})
    return {"K":K,"sign":sign,"coefficient_bound":bound,"coefficient_tuples":count,
            "modular_steps":steps,"exact_trials":len(indices),"one_square_missing":exact}


def controls():
    triple = ec_multiple(RIGHT_GENERATOR,3,RIGHT_COEFFS)
    assert triple==(Fraction(9984,49),Fraction(2695680,343))
    assert anchor_rows(3)[0]["minimal_phases"]==[(1,3)]
    assert anchor_rows(3)[1]["minimal_phases"]==[(3,11),(7,9)]
    for p in (5,13,17,29,37,41,97,101):
        b = split_gaussian_prime(p)
        assert norm(b)==p
    # Denominator-minimal norm representations agree with bounded exhaustive lookup.
    for N in range(1,141):
        expected = [(a,b) for b in range(isqrt(N)+1) for a in range(b+1) if a*a+b*b==N]
        if expected:
            assert integer_norms(N)==sorted(expected)
    F,A = bridge_bases(BRIDGE_BASIS[0],BRIDGE_K)
    assert (F,A)==(459,194)
    assert bridge_bases((Fraction(252),Fraction(3780)),63)==(4,1)
    assert cube_root(Fraction(8))==2 and cube_root(Fraction(1))==1
    assert cube_root(Fraction(67)) is None
    large_minus_point()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--right-index",type=int,default=9)
    parser.add_argument("--coefficients",type=int,default=80)
    parser.add_argument("--integer-height",type=int,default=55)
    parser.add_argument("--single-square",type=int,default=500)
    parser.add_argument("--gp")
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    if args.right_index<3 or args.coefficients<0 or args.integer_height<4 or args.single_square<0:
        parser.error("right index >=3, integer height >=4 and nonnegative coefficient bounds required")
    controls()
    F,A=bridge_bases(BRIDGE_BASIS[0],BRIDGE_K)
    integer=integer_bridges(args.integer_height)
    x,y=ec_multiple(SMALL_BRIDGE,2,(0,0,-432*SMALL_K**2))
    backup=bridge_bases((x,abs(y)),SMALL_K)
    assert min(backup)>0
    report={"anchors":anchor_rows(args.right_index),"bridge_terms":BRIDGE_TERMS,"K":BRIDGE_K,
            "bridge_generators":[[str(x) for x in point] for point in BRIDGE_BASIS],
            "independence":independence_certificate(),
            "small_positive_cubic_seed":[str(F),str(A)],
            "backup_cubic_seed":{"terms":SMALL_TERMS,"K":SMALL_K,"bases":[str(z) for z in backup]},
            "formal_progression":formal_progression((2,3,7)),"integer_bridges":integer}
    if args.gp:
        cases=[(3,11,20,35),(7,9,20,35),SMALL_TERMS]
        cases.extend(row["terms"] for row in integer["hits"] if row["terms"] not in cases)
        report["rank_filter"]=rank_report(args.gp,cases)
    if args.coefficients:
        report["search"]=index_search(args.coefficients)
    if args.single_square:
        report["single_square"]=[
            single_square(SMALL_K,1,(SMALL_PLUS,),args.single_square,SMALL_TERMS),
            single_square(SMALL_K,-1,SMALL_MINUS,args.single_square,SMALL_TERMS),
            single_square(BRIDGE_K,1,(LARGE_PLUS,),args.single_square,BRIDGE_TERMS),
            single_square(BRIDGE_K,-1,(large_minus_point(),),args.single_square,BRIDGE_TERMS),
        ]
    document=json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__=="__main__":
    main()
