#!/usr/bin/env python3
"""Local-first construction of unweighted paired cubic identities."""

import argparse
import json
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt, lcm
from pathlib import Path

from sympy import Poly, QQ, expand

from power_lift_cover import analyze, t


def unit_at(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e, n


@cache
def norm_compatible(a, c):
    """Necessary for two nonzero sums of squares to have quotient a/c."""
    if unit_at(a, 2)[1] % 4 != unit_at(c, 2)[1] % 4:
        return False
    return all((unit_at(a, p)[0]-unit_at(c, p)[0]) % 2 == 0 for p in (3, 7))


def root(n, d):
    common = gcd(n, d)
    n, d = n//common, d//common
    a, b = isqrt(n), isqrt(d)
    return Q(a, b) if a*a == n and b*b == d else None


def coefficients(a, c):
    mass = a**3+c**3
    return (1-2*mass)/6, (8*mass-1)/6


def model(a, c, b, d, e, f):
    X, Y = t*t-1, t*t+1
    p, q = b*Y+d*t, e*Y+f*t
    functions = a*X+p, a*X-p, c*X+q, c*X-q
    if expand(sum(g**3 for g in functions)-t**6+1) != 0:
        raise ArithmeticError("coefficient construction failed")
    return [Poly(g, t, domain=QQ) for g in functions]


def square_p(value, p):
    if not value:
        return False
    return square_parts(value.numerator,value.denominator,p)


def square_parts(n,d,p):
    alpha,u = unit_at(n,p)
    beta,v = unit_at(d,p)
    if (alpha-beta)%2:
        return False
    modulus = 8 if p == 2 else p
    unit = u*pow(v, -1, modulus) % modulus
    return unit == 1 if p == 2 else pow(unit, (p-1)//2, p) == 1


@cache
def squares_mod(modulus):
    return {x*x % modulus for x in range(modulus)}


def local_cover(forms, p, depth):
    values = [Q(form.nth(i)) for form in forms for i in (0, 1, 2)]
    valuations = [unit_at(x.numerator, p)[0]-unit_at(x.denominator, p)[0] for x in values if x]
    vmin = min(valuations)
    scale = p**max(0, 2*((1-vmin)//2))
    local = [[Q(form.nth(i))*scale for i in (0, 1, 2)] for form in forms]
    survivors = 0
    for reverse in (False, True):
        rows = [row[::-1] if reverse else row for row in local]
        candidates = [0] if reverse else list(range(p))
        modulus = p
        for stage in range(1, depth+1):
            default = squares_mod(modulus)
            reduced = [[v.numerator*pow(v.denominator, -1, modulus) % modulus for v in row] for row in rows]
            candidates = [x for x in candidates if all((a+b*x+c*x*x) % modulus in default for a,b,c in reduced)]
            if not candidates or stage == depth:
                break
            candidates = [r+modulus*j for r in candidates for j in range(p)]
            modulus *= p
        survivors += len(candidates)
        for r in candidates:
            x = (r or modulus) if reverse else r
            if all(square_p(a+b*x+c*x*x, p) for a,b,c in rows):
                return {"status": "witness", "t": str(Q(1, x) if reverse else Q(x))}
    return {"status": "unresolved" if survivors else "excluded", "depth": depth}


def conic_seed(a, c, M, height):
    den = lcm(a.denominator, c.denominator, M.denominator)
    A, C, R = (int(x*den) for x in (a,c,M))
    for g in range(1,height+1):
        for d in range(isqrt(R*g*g//A)+1):
            bound = R*g*g-A*d*d
            if bound%C:
                continue
            f = isqrt(bound//C)
            if C*f*f == bound and gcd(gcd(d,f),g) == 1:
                return Q(d,g), Q(f,g)
    return None


def conic_critical(a,c,M):
    common = lcm(a.denominator,c.denominator,M.denominator)
    coeffs = [int(v*common) for v in (a,c,-M)]
    divisor = gcd(*coeffs)
    coeffs = [v//divisor for v in coeffs]
    for p,modulus in ((2,16),(3,27),(7,49)):
        values = squares_mod(modulus)
        units = [x for x in values if x%p]
        for i in range(3):
            A,B,C = coeffs[i:]+coeffs[:i]
            sought = {-A*x%modulus for x in units}
            if any((B*y+C*z)%modulus in sought for y in values for z in values):
                break
        else:
            return False
    return True


def integral_coefficient_obstructions(a,c):
    result = []
    for p in (2,3):
        exponents = sorted(unit_at(q.numerator,p)[0]-unit_at(q.denominator,p)[0] for q in (a,c))
        if exponents[0]<0:
            continue
        if p==2 or not (exponents[0]==0 and exponents[1]>=2 and exponents[1]%2==0):
            result.append({'prime':p,'valuations':exponents})
    return result


def paired_templates(height, seed_height):
    counts = Counter()
    templates = []
    cases = []
    for n in range(1,height+1):
        N = n**3
        for i in range(1,n):
            I = i**3
            if 4*I >= N:
                break
            for j in range(i,n):
                S = I+j**3
                if 2*S >= N:
                    break
                if 8*S <= N or gcd(gcd(i,j),n) != 1:
                    continue
                counts['positive_parameter_triples'] += 1
                if not norm_compatible(i,j):
                    continue
                counts['passed_norm_at_2_3_7'] += 1
                H,K = n*n*(N-2*S),i*j*(8*S-N)
                if not all(square_parts(H,K,p) for p in (2,3,7)):
                    continue
                counts['h_local_square'] += 1
                a,c = Q(i,n), Q(j,n)
                _, M = coefficients(a,c)
                if not conic_critical(a,c,M):
                    continue
                counts['conic_local_survivors'] += 1
                obstructions = integral_coefficient_obstructions(a,c)
                if not obstructions:
                    counts['coefficient_unit_survivors'] += 1
                h = root(H,K)
                if h is None:
                    continue
                counts['h_square'] += 1
                seed = conic_seed(a,c,M,seed_height)
                method = 'bounded_denominator'
                if seed is None and (a,c)==(Q(1,86),Q(25,43)):
                    # 129=1^2+2*8^2; divide 23 sqrt(-2) by 1+8 sqrt(-2).
                    seed = Q(368,129),Q(23,645)
                    if a*seed[0]**2+c*seed[1]**2!=M:
                        raise ArithmeticError('norm solution failed')
                    method = 'quadratic_norm'
                cases.append({'a':str(a),'c':str(c),'h':str(h),
                              'conic_seed':list(map(str,seed)) if seed else None,
                              'seed_method':method if seed else None,'coefficient_obstructions':obstructions})
                if seed is None:
                    continue
                counts['conic_seed'] += 1
                d,f = seed
                points = {(d,f),(d,-f)}
                for v in range(1,9):
                    for u in range(-8,9):
                        if gcd(u,v) != 1:
                            continue
                        slope = Q(u,v)
                        delta = -2*(a*d+c*slope*f)/(a+c*slope*slope)
                        points.add((d+delta,f+slope*delta))
                for d,f in sorted(points):
                    forms = model(a,c,h*c*f,d,-h*a*d,f)
                    results = {str(p): local_cover(forms,p,k) for p,k in ((2,12),(3,6),(7,4))}
                    counts['tested_identities'] += 1
                    for p,result in results.items():
                        counts[f'{p}_{result["status"]}'] += 1
                    if all(row['status'] != 'excluded' for row in results.values()):
                        templates.append({'parameters': list(map(str,(a,c,h,d,f))), 'local':results})
    return {'counts':dict(counts), 'parameter_cases':cases, 'survivors':templates}


def partial_templates(height, square_height):
    counts = Counter()
    survivors = []
    legal = {n: [i for i in range(1,n) if gcd(i,n)==1 and norm_compatible(2*i,n)] for n in range(1,height+1)}
    for v in range(1,square_height+1):
        for u in range(1,min(square_height,2*v)+1):
            if gcd(u,v) != 1:
                break
            V,U = 8*v**6,u**6
            if 2*U >= V:
                continue
            c = Q(u*u,2*v*v)
            for n, eligible in legal.items():
                base, denominator = U*n**3,V*n**3
                for i in eligible:
                    S = V*i**3+base
                    if 2*S >= denominator:
                        break
                    if 8*S <= denominator:
                        continue
                    counts['passed_norm_at_2_3_7'] += 1
                    b = root((denominator-2*S)*(8*S-denominator)*n,18*denominator**2*i)
                    if b is None:
                        continue
                    a,q = Q(i,n),Q(u,v)
                    L,M = coefficients(a,c)
                    forms = model(a,c,b,-2*b,4*L/q,2*M/q)
                    profiles = {str(p):local_cover(forms,p,k) for p,k in ((2,12),(3,6),(7,4))}
                    survivors.append({'parameters':list(map(str,(a,c,b,q))), 'local':profiles})
    return {'counts':dict(counts),'identities':survivors}


def partial_control():
    a,c,b = Q(23,32),Q(1,2),Q(253,6144)
    L,M = coefficients(a,c)
    forms = model(a,c,b,-2*b,4*L,2*M)
    data = analyze([(name,2,form,Poly(1,t,domain=QQ)) for name,form in zip('RSUV',forms)])
    if forms[0].gcd(forms[1]).as_expr()!=t-1 or (data['geometric_degree'],data['genus_per_geometric_component'])!=(16,13):
        raise ArithmeticError('unexpected partial branch profile')
    if norm_compatible(23,16):
        raise ArithmeticError('norm condition lost the negative control')
    square_forms = [Poly((t+i)**2,t,domain=QQ) for i in range(1,5)]
    if not conic_critical(Q(1),Q(1),Q(2)) or any(local_cover(square_forms,p,4)['status']!='witness' for p in (2,3,7)):
        raise ArithmeticError('local square controls failed')
    return {'parameters':list(map(str,(a,c,b))), 'genus':13, 'common_factor':'t-1', 'norm_at_2':False,
            'polynomials':[str(form.as_expr()) for form in forms]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--height',type=int,default=320)
    parser.add_argument('--square-height',type=int,default=42)
    parser.add_argument('--seed-height',type=int,default=300)
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    if min(args.height,args.square_height,args.seed_height)<1:
        parser.error('heights must be positive')
    data={'height':args.height,'square_height':args.square_height,'seed_height':args.seed_height,
          'partial_control':partial_control()}
    runs = {
        'paired': lambda: paired_templates(args.height,args.seed_height),
        'partial': lambda: partial_templates(args.height,args.square_height),
    }
    for case,run in runs.items():
        row = data[case] = run()
        print(case,json.dumps(row['counts']),len(row.get('survivors',row.get('identities',[]))),flush=True)
    if args.report:
        args.report.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
