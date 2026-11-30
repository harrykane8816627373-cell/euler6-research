#!/usr/bin/env python3
"""Construct and sieve moving-q points on Gaussian genus-one multisections."""

import argparse
import json
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm, prod
from pathlib import Path
from time import perf_counter

from sympy import factorint

from audit_elliptic_residuals import pari
from search_adelic_gaussian import candidate_parameters, reciprocal_parameters
from search_conic_pencil import add_points, square_root
from search_seven_specializations import certify_primes, local_tables, passes_small_primes
from verify_gaussian_multisection_modular import residual_status, residue_w
from verify_k3_exact import valuation


CRITICAL_C = ((2, 2, 1, 1), (3, 2, 2, 5), (7, 3, 1, 2))
TABLES = list(local_tables())
CRITICAL_TABLES = [row for row in TABLES if row[0] in (2, 3, 7)]
CONTROLS = ((10, 5, 7, 1), (50, 11, 35, 19))
GP_SOURCE = Path(__file__).with_name("gaussian_multisection.gp")
CERTIFIED_INDICES = (71442, 150822, 219618, 237258, 256662, 298998)


@dataclass(frozen=True)
class Curve:
    sigma: int
    h: Fraction
    M: Fraction
    A0: Fraction
    scale: Fraction
    a: Fraction
    b: Fraction

    @classmethod
    def plane(cls, sigma, h, square_m=None):
        h = Fraction(h)
        A0 = Fraction(3*sigma, 4)
        B0 = A0-h*h/6
        M = 1+A0*h*h
        if square_m is None:
            scale, a, b = M*M, M*A0, M*B0
        else:
            assert M==square_m*square_m
            L = 6*h.denominator
            scale, a, b = M*L*L, L*L*A0, L*L*B0
        assert h*M*A0*B0 and a!=b
        return cls(sigma,h,M,A0,scale,a,b)

    @classmethod
    def from_c(cls, sigma, c):
        d = 1-3*sigma*c*c
        h, m = 4*c/d, (1+3*sigma*c*c)/d
        return cls.plane(sigma,h,m)

    def seed(self, w, F, B):
        assert self.scale==self.M*self.M
        x, y = self.scale/w**2, self.scale*F*B/w**3
        assert y*y==x*(x+self.a)*(x+self.b)
        return x,y

    def coordinates(self, point):
        x,y = point
        assert y*y==x*(x+self.a)*(x+self.b) and x
        w2 = self.scale/x
        w = square_root(w2)
        F = square_root(self.M+self.A0*w2)
        B = square_root(self.M+(self.A0-self.h*self.h/6)*w2)
        if None in (w,F,B):
            raise ArithmeticError("point failed the three square classes")
        f,a = (F,1) if self.sigma==1 else (1,F)
        r,s = (w+self.h)/2,(w-self.h)/2
        if not f*a*r*s or f<=a:
            return None
        lam = self.h*w/(2*F)
        q = lam/(3*(1+B/F))
        assert q and 6*q/(1+6*q*q)==lam
        assert 3*(r*r+s*s)==2*(f*f-a*a)
        assert r*r-s*s==2*lam*f*a
        delta = f*f-a*a
        D = f**6-a**6-r**6-s**6
        assert D==delta*(Fraction(25,27)*delta**2+3*F**2-self.h**2*w2/2)>0
        return tuple(abs(z) for z in (f,a,r,s)), abs(q), D


def exact_multiple(curve, point, n):
    coeffs = (curve.a+curve.b, curve.a*curve.b, 0)
    answer = None
    while n:
        if n%2:
            answer = add_points(coeffs,answer,point)
        n //= 2
        if n:
            point = add_points(coeffs,point,point)
    return answer


def fixed_controls():
    for f,a,r,s in CONTROLS:
        for sigma,F,base in ((1,Fraction(f,a),a),(-1,Fraction(a,f),f)):
            for sign in (1,-1):
                h,w = Fraction(r-sign*s,base), Fraction(r+sign*s,base)
                curve = Curve.plane(sigma,h)
                B = square_root(F*F-h*h*w*w/6)
                assert B is not None
                P = curve.seed(w,F,B)
                coords,_,_ = curve.coordinates(P)
                assert coords==tuple(Fraction(z,base) for z in (f,a,r,s))
                yield curve,P


def gp_vector(items):
    return "["+",".join(gp_vector(x) if isinstance(x,(list,tuple)) else str(x) for x in items)+"]"


def gp_rows(gp, arguments, function):
    program = GP_SOURCE.read_text(encoding="ascii")
    program += '\ndefault(factor_proven,1); setrand(1);\n'
    for args in arguments:
        call = ",".join(gp_vector(x) if isinstance(x,(list,tuple)) else str(x) for x in args)
        program += f"iferr(print({function}({call})),err,print(err);quit(1));\n"
    rows = [json.loads(line) for line in pari(gp,program+"quit(0);\n",stack=128000000).splitlines()]
    if len(rows)!=len(arguments):
        raise ArithmeticError("incorrect GP row count")
    return rows


def rational_reduction(D, p, modulus, allowed):
    v = valuation(D.numerator,p)-valuation(D.denominator,p)
    z = D / Fraction(p)**(6*(v//6))
    return int(z.numerator*pow(z.denominator,-1,modulus)%modulus in allowed)


def auxiliary_tables(factors):
    rows = [(p,m,sorted(allowed)) for p,m,allowed in TABLES
            if p not in (2,3,7) and (p in factors or len(allowed-{0})<p-1)]
    rows.extend((p,p,[]) for p in factors if p>=421 and p%4==3)
    return rows


def parameter_factors(h, gp):
    factors = factorint(abs(h.numerator))
    assert abs(h.numerator)==prod(p**e for p,e in factors.items())
    certify_primes(factors,gp)
    return factors


def local_checks(coords, h, gp):
    """Decide two-sixth-power Q_p solubility at every place of a real point."""
    denominator = lcm(*(Fraction(z).denominator for z in coords))
    integral = tuple(int(z*denominator) for z in coords)
    common = gcd(*integral)
    f,a,r,s = (x//common for x in integral)
    D = f**6-a**6-r**6-s**6
    if not passes_small_primes(D,TABLES):
        return "small-prime rejection"
    factors = parameter_factors(h,gp)
    delta = f*f-a*a
    if any(p>=421 and p%4==3 and valuation(delta,p)%6 for p in factors):
        return "large-prime rejection"
    return "everywhere locally soluble"


def check_local_lemma(curve):
    """Evaluate the rational radicands at w=h, then use local openness."""
    h = curve.h
    F2 = curve.M+curve.A0*h*h
    B2 = F2-h**4/6
    delta = 3*h*h/2
    D = delta*(Fraction(25,27)*delta**2+3*F2-h**4/2)
    for p,modulus,allowed in CRITICAL_TABLES:
        square_modulus = 8 if p==2 else p
        for z in (F2,B2):
            assert (z.numerator-z.denominator)%square_modulus==0 and z.denominator%p
        assert rational_reduction(D,p,modulus,allowed)


def witness_seed():
    curve = Curve.from_c(-1,Fraction(423,1372))
    point = (Fraction(70043560575362113275,337561),
             Fraction(82301628894176097791550996480,196122941))
    return curve,point


def verify_certificates():
    curve,point = witness_seed()
    x,y = point
    assert y*y==x*(x+curve.a)*(x+curve.b)
    assert (9*x+3*(curve.a+curve.b)).denominator>1  # Nagell–Lutz on the short integral model.
    assert curve.M>0 and 1-3*curve.h**2/2<0  # No real lift can have w^2=h^2.
    assert curve.h.numerator==2**4*3**2*7**3*47
    tables = CRITICAL_TABLES+auxiliary_tables({2,3,7,47})
    assert [p for p,_,_ in tables]==[2,3,7,19,31,43,47,67,79,139,223]
    known_sum = Fraction(44,5)**6+Fraction(117,5)**6
    assert all(rational_reduction(known_sum,*table) for table in TABLES)

    for n in (2,4):
        _,_,D = curve.coordinates(exact_multiple(curve,point,n))
        for table in tables:
            result = residual_status(curve,point,n,table,256)
            assert result is not None and result[2]==rational_reduction(D,*table)
    for n in (5,7,8,10):
        modulus = 101**16
        X,_ = exact_multiple(curve,point,n)
        w2 = curve.scale/X
        u,v = residue_w(curve,point,n,modulus)
        assert v and (u*w2.denominator-v*w2.numerator)%modulus==0

    # Preconditioning at bad reduction avoids the common p-adic factors in psi_n.
    base = exact_multiple(curve,point,18)
    _,_,D = curve.coordinates(base)
    for table in tables:
        result = residual_status(curve,base,1,table,128)
        assert result is not None and result[2]==rational_reduction(D,*table)
    for n in CERTIFIED_INDICES:
        assert n%18==0
        results = [residual_status(curve,base,n//18,t,128) for t in tables]
        assert all(row is not None and row[2]==1 for row in results)
        print(f"n={n}: {[row[1] for row in results]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--bound",type=int,default=100)
    parser.add_argument("--effort",type=int,default=1)
    parser.add_argument("--local-count",type=int,default=120)
    parser.add_argument("--exact-count",type=int,default=12)
    parser.add_argument("--precision",type=int,default=32)
    parser.add_argument("--progressive-count",type=int,default=0)
    parser.add_argument("--certificates-only",action="store_true")
    args = parser.parse_args()
    if args.certificates_only:
        verify_certificates()
        return
    if not 2<=args.exact_count<=args.local_count:
        parser.error("require 2 <= exact-count <= local-count")
    start = perf_counter()
    assert len(candidate_parameters(360))==281
    controls = list(fixed_controls())
    control_new = set()
    for curve,P in controls:
        coords,q,_ = curve.coordinates(exact_multiple(curve,P,3))
        assert coords
        control_new.add(min(q,1/(6*q)))
    original_q = {Fraction(1,12),Fraction(4,27)}
    assert control_new.isdisjoint(original_q)
    print(f"First-layer controls: {len(controls)} recovered, {len(control_new)} new q from triples.")
    verify_certificates()

    charts = [(c,sigma,Curve.from_c(sigma,c)) for c in reciprocal_parameters(args.bound,CRITICAL_C,3)
              for sigma in (-1,1)]
    for _,_,curve in charts:
        check_local_lemma(curve)
    ranks = gp_rows(args.gp,[(curve.a,curve.b,args.effort) for _,_,curve in charts],"rank_probe")
    frequencies = Counter((lo,hi,len(points)) for lo,hi,torsion,points in ranks)
    print(f"Torsion orders: {dict(Counter(torsion for _,_,torsion,_ in ranks))}")
    print(f"Critical planes: {len(charts)}. (rank lower, upper, points returned): {sorted(frequencies.items())}")
    trials = [("control",curve,P,1) for curve,P in controls]
    for (c,sigma,curve),(lo,hi,_,points) in zip(charts,ranks):
        for xy in points:
            P = tuple(Fraction(*pair) for pair in xy)
            trials.append(("critical",curve,P,2))
            print(f"Critical non-torsion seed: c={c}, sigma={sigma}, rank=[{lo},{hi}], P={P}")

    tables = [(p,m,sorted(allowed)) for p,m,allowed in CRITICAL_TABLES]
    rows = gp_rows(args.gp,[(curve.h,curve.M,curve.A0,curve.scale,(curve.a,curve.b),P,first,
                             2,args.local_count,args.precision,tables) for _,curve,P,first in trials],"scan")
    for (kind,curve,P,first),rows_for_curve in zip(trials,rows):
        # Replay the first two finite rows with independent rational arithmetic even after rejection.
        for i in range(2):
            result = curve.coordinates(exact_multiple(curve,P,first+2*i))
            assert result is not None
            _,_,D = result
            assert all(expected==-1 or rational_reduction(D,*table)==expected
                       for table,expected in zip(CRITICAL_TABLES,rows_for_curve[i]))
        possible = [i for i,row in enumerate(rows_for_curve) if 0 not in row]
        checked = Counter()
        for i in possible:
            if i>=args.exact_count:
                continue
            n = first+2*i
            result = curve.coordinates(exact_multiple(curve,P,n))
            if result is None:
                checked["coordinate boundary"] += 1
                continue
            coords,q,D = result
            status = local_checks(coords,curve.h,args.gp)
            checked[status] += 1
            if status=="everywhere locally soluble":
                print(f"Certified candidate: n={n}, q={q}, coords={coords}, D={D}")
        counts = [sum(row[j]==1 for row in rows_for_curve) for j in range(3)]
        unknown = sum(-1 in row for row in rows_for_curve)
        print(f"{kind}, sigma={curve.sigma}, h={curve.h}: pass per prime={counts}, unknown={unknown}, "
              f"joint-survivors={[first+2*i for i in possible]}, exact={dict(checked)}")
        if kind=="critical" and args.progressive_count:
            factors = parameter_factors(curve.h,args.gp)
            deep_tables = [tables[2],tables[1],*auxiliary_tables(factors),tables[0]]
            base = (curve.h,curve.M,curve.A0,curve.scale,(curve.a,curve.b),P)
            stats,survivors = gp_rows(args.gp,[(*base,first,2,args.progressive_count,
                                                args.precision,deep_tables)],"progressive")[0]
            verified = gp_rows(args.gp,[(*base,n,2,1,2*args.precision,deep_tables)
                                         for n in survivors],"scan")
            print(f"Progressive sieve (prime, kept, unknown): {stats}")
            print(f"Surviving n: {survivors}; certified at every place: "
                  f"{[n for n,row in zip(survivors,verified) if all(x==1 for x in row[0])]}")
    print(f"seconds={perf_counter()-start:.3f}")


if __name__=="__main__":
    main()
