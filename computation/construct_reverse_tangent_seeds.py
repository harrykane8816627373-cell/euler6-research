#!/usr/bin/env python3
"""Fix a sixth-power term and construct positive cubic points by tangency."""

import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path
from random import Random

from sympy import Poly, Symbol, primerange
from sympy.ntheory.modular import crt

from descend_four_block_difference import factored, sixth_sum_local_exceptions
from search_elliptic_quadruples import certify_candidate
from verify_joint_residuals import descend, local_failure


INDEX_PAIRS = ((1,0),(0,1),(-2,1))
SELECTED_TERMS = (126,84,42)
SMALL_PRECISIONS = ((2,9),(3,5),(7,3))


def linear_tangent(point, m, n):
    x,y,z = point
    return -(y*y*m+z*z*n),x*x*m,x*x*n


def tangent_projection(point, m, n):
    """Return the common denominator and numerators of the third point."""
    direction = linear_tangent(point,m,n)
    square_term = 3*sum(x*v*v for x,v in zip(point,direction))
    denominator = sum(v**3 for v in direction)
    return denominator,tuple(x*denominator-v*square_term for x,v in zip(point,direction))


@cache
def squares_modulo(m):
    return {i*i%m for i in range(m)}


def modular_tangent_count(point, p, precision, forbid_poles):
    modulus = p**precision
    residues = squares_modulo(modulus)
    point = tuple(c%modulus for c in point)
    directions = ((1,n) for n in range(modulus))
    other_directions = ((m,1) for m in range(0,modulus,p))
    count = 0
    for chart in (directions,other_directions):
        for m,n in chart:
            D,N = tangent_projection(point,m,n)
            if forbid_poles and D%p==0 and any(x%p for x in N):
                continue
            if all(D*x%modulus in residues for x in N):
                count += 1
    return count


def scan_slopes(point, bound):
    tested = positive = 0
    first = None
    lifts = []
    for m in range(1,bound+1):
        for n in range(1,bound+1):
            if gcd(m,n)!=1:
                continue
            tested += 1
            D,N = tangent_projection(point,m,n)
            products = tuple(D*x for x in N)
            if min(products)<=0:
                continue
            positive += 1
            if first is None or (max(m,n),m,n)<first[0]:
                first = (max(m,n),m,n),tuple(Fraction(x,D) for x in N)
            lifted = [i+1 for i,z in enumerate(products) if isqrt(z)**2==z]
            if lifted:
                lifts.append({"slope":[m,n],"square_coordinates":lifted,
                              "coordinates":list(map(str,(Fraction(x,D) for x in N)))})
    if first is None:
        return {"tested":tested,"positive":positive,"first_seed":None,"lifts":lifts}
    (_,m,n),coordinates = first
    assert sum(x**3 for x in coordinates)==sum(x**3 for x in point)
    assert sum(x*x*y for x,y in zip(point,coordinates))==sum(x**3 for x in point)
    return {"tested":tested,"positive":positive,"lifts":lifts,
            "first_seed":{"slope":[m,n],"coordinates":list(map(str,coordinates))}}


def square_covers(point):
    s = Symbol("s")
    D,N = tangent_projection(point,1,s)
    result = []
    for i,n in enumerate(N,1):
        H = Poly(D*n,s)
        assert H.degree()==6 and H.gcd(H.diff()).degree()==0
        result.append({"coordinate":i,"genus":2,
                       "coefficients_high_to_low":list(map(str,H.all_coeffs()))})
    return result


def tangent_obstruction_mod_9():
    rows = []
    for a,b,y,z in product((0,1),repeat=4):
        if not (a or b or y or z):
            continue
        left = 3*(a+b+a*y+b*z)%9
        right = a+b+y+z
        assert left!=right
        rows.append([[a,b,y,z],left,right])
    return rows


def secant_projection(point, left, right, permutation=(0,2,1)):
    """Use the secant to the first tangent point and a permutation of the second."""
    d,n = tangent_projection(point,*left)
    e,m = tangent_projection(point,*right)
    if not d or not e:
        return 0,()
    a = tuple(x*e for x in n)
    b = tuple(m[i]*d for i in permutation)
    direction = tuple(v-u for u,v in zip(a,b))
    L = sum(x**3 for x in direction)
    if not L:
        return 0,()
    step = -3*sum(x*y*y for x,y in zip(a,direction))-L
    return d*e*L,tuple(x*L+y*step for x,y in zip(a,direction))


def valuation_unit(value,p):
    depth = 0
    while value%p==0:
        depth += 1
        value //= p
    return depth,value


def local_square_data(denominator, numerators, p):
    if not denominator or not all(numerators):
        return None
    data = []
    for n in numerators:
        v,u = valuation_unit(denominator*n,p)
        if v%2 or (u%8!=1 if p==2 else pow(u,(p-1)//2,p)!=1):
            return None
        data.append((v,u%(8 if p==2 else p)))
    return data


def secant_witness_at(point,p):
    rng = Random(877+p)
    for trial in range(1,7001):
        x,y = rng.randrange(p**4),rng.randrange(p**4)
        left = (1,x) if rng.randrange(p+1)<p else (p*x,1)
        right = (1,y) if rng.randrange(p+1)<p else (p*y,1)
        D,N = secant_projection(point,left,right)
        data = local_square_data(D,N,p)
        if data:
            depth = max(valuation_unit(D,p)[0],*(v for v,_ in data))+(3 if p==2 else 1)
            return {"p":p,"left":left,"right":right,"trials":trial,"precision":depth,"square_data":data}
    raise ArithmeticError(f"No joint secant witness found at {p}")


def assemble_positive_secant(F,A,B):
    point = (F**2,-A**2,-B**2)
    rows = [secant_witness_at(point,int(p)) for p in primerange(2,450)]
    moduli = [r["p"]**r["precision"] for r in rows]
    directions = [r["left"]+r["right"] for r in rows]
    assembled = [crt(moduli,component) for component in zip(*directions)]
    modulus = int(assembled[0][1])
    residues = [(int(r)+modulus//2)%modulus-modulus//2 for r,_ in assembled]
    target = (1,-3,7,10)
    D,N = secant_projection(point,target[:2],target[2:])
    assert D and all(D*n>0 for n in N)
    t = 1
    while True:
        slopes = tuple(r+t*modulus*u for r,u in zip(residues,target))
        D,N = secant_projection(point,slopes[:2],slopes[2:])
        if D and all(D*n>0 for n in N):
            break
        t *= 2
    assert sum(n**3 for n in N)==sum(x**3 for x in point)*D**3
    for r in rows:
        assert local_square_data(D,N,r["p"])==list(r["square_data"])
    coordinates = tuple(Fraction(n,D) for n in N)
    lifted = [i+1 for i,n in enumerate(N) if isqrt(D*n)**2==D*n]
    result = {"local_witnesses":rows,"modulus":str(modulus),"archimedean_multiplier":t,
              "left":list(map(str,slopes[:2])),"right":list(map(str,slopes[2:])),
              "cubic_coordinate_bit_lengths":[[x.numerator.bit_length(),x.denominator.bit_length()]
                                              for x in coordinates],
              "rational_square_coordinates":lifted}
    if len(lifted)==3:
        roots = tuple(Fraction(isqrt(x.numerator),isqrt(x.denominator)) for x in coordinates)
        result["integer_counterexample"] = certify_candidate(tuple(map(Fraction,(F,A,B)))+roots[:1],roots[1:])
    return result


def fix_two_integer_terms(F,A):
    """Enumerate all positive integer B,C for this ratio, with 42 dividing at least one."""
    K = F**6-A**6
    powers = [n**6 for n in range(F)]
    tested = screened = 0
    survivors = []
    for B in range(42,F,42):
        for C in range(1,F):
            if C%42==0 and C<B:
                continue
            R = K-powers[B]-powers[C]
            if R<=0:
                continue
            tested += 1
            if local_failure(R,{}):
                continue
            screened += 1
            factors = dict(factored(R))
            if local_failure(R,factors):
                continue
            status,classes = descend(factors)
            survivors.append({"B":B,"C":C,"residual":R,"factors":factors,
                              "status":status,"remaining_classes":classes})
    return {"F":F,"A":A,"tested":tested,"after_initial_local_checks":screened,
            "fully_local_remaining":survivors}


def main():
    argp = argparse.ArgumentParser(description=__doc__)
    argp.add_argument("--orbits",type=Path,default=Path("computation/data/quadratic_product_orbits.json"))
    argp.add_argument("--slopes",type=int,default=360)
    argp.add_argument("--json",type=Path)
    args = argp.parse_args()
    if args.slopes<1:
        argp.error("require a positive slope bound")
    witnesses = json.loads(args.orbits.read_text(encoding="utf-8"))["exact_rank_two_checks"]
    lookup = {tuple(row["indices"]):row for row in witnesses}
    exceptions = sixth_sum_local_exceptions(3)
    forbid_poles = {p for p,missing in exceptions.items() if 0 in missing}
    small_primes = tuple(map(int,primerange(5,450)))
    outcomes = []
    for indices,selected in zip(INDEX_PAIRS,SELECTED_TERMS):
        witness = lookup[indices]
        F,A = int(witness["F"]),int(witness["A"])
        assert witness["local_match"] and F>A>0 and gcd(F,A)==1 and A%42==0
        candidate_rows = []
        for B in range(42,421,42):
            point = (F**2,-A**2,-B**2)
            K = sum(x**3 for x in point)
            if K<=0 or K%72!=1 or any(K%p in missing for p,missing in exceptions.items()):
                continue
            low_depths = [modular_tangent_count(point,p,k,p in forbid_poles)
                          for p,k in SMALL_PRECISIONS]
            obstructions = [p for p in small_primes
                            if not modular_tangent_count(point,p,1,p in forbid_poles)]
            assert all(low_depths)
            candidate_rows.append({"B":B,"small_projection_counts":low_depths,
                                   "joint_tangent_obstructions":obstructions})
        assert any(row["B"]==selected and not row["joint_tangent_obstructions"] for row in candidate_rows)
        point = (F**2,-A**2,-selected**2)
        outcomes.append({"indices":indices,"F":str(F),"A":str(A),"selected_B":selected,
                         "locally_soluble_residuals":candidate_rows,
                         "residual":str(sum(x**3 for x in point)),"slope_scan":scan_slopes(point,args.slopes),
                         "single_square_covers":square_covers(point)})
    assert any(r["B"]==42 and 43 in r["joint_tangent_obstructions"]
               for r in outcomes[1]["locally_soluble_residuals"])
    mixed = outcomes[-1]
    secant = assemble_positive_secant(int(mixed["F"]),int(mixed["A"]),mixed["selected_B"])
    two_fixed = fix_two_integer_terms(int(outcomes[0]["F"]),int(outcomes[0]["A"]))
    output = json.dumps({"triple_local_exceptions":exceptions,"nonunit_denominator_exclusions":sorted(forbid_poles),
                         "small_prime_precisions":SMALL_PRECISIONS,"slope_bound":args.slopes,
                         "seeds":outcomes,"signed_tangent_obstruction_mod_9":tangent_obstruction_mod_9(),
                         "mixed_seed_secant":secant,"two_fixed_integer_terms":two_fixed},indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
