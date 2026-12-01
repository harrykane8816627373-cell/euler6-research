#!/usr/bin/env python3
"""Search right-side ratios in CRT lattices from split-prime valuations."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import isprime, nthroot_mod, primerange

from kq_local_points import InsufficientPrecision
from search_gaussian_multisection import witness_seed
from search_gaussian_switched_slopes import local_data, refined_cancellation_roots
from sieve_gaussian_ratio_lattices import (
    SPLIT_GAPS, dot, integer_signature, lattice_pairs, reduce_basis, unit_class,
)
from verify_gaussian_split_denominators import sixth_sums


def lifted_roots(p, exponent):
    """All roots of x^6 = -1 modulo p^exponent for an odd split prime."""
    roots = list(map(int, nthroot_mod(-1, 6, p, all_roots=True)))
    assert len(roots) == gcd(p-1, 6)
    modulus = p
    for _ in range(1, exponent):
        roots = [r-modulus*((r**6+1)//modulus*pow(6*r**5, -1, p) % p) for r in roots]
        modulus *= p
        roots = [r % modulus for r in roots]
    assert len(set(roots)) == gcd(p-1, 6)
    assert all((r**6+1) % modulus == 0 for r in roots)
    return modulus, roots


def signature(old, P, j, k, p, opposite):
    digits = 3 if p==2 else 2 if p==3 else 1
    v, u, _, _ = local_data(old, P, j, k, p, p**(digits+5), opposite=opposite)
    return v, u//p**(v % 6) % p**digits


def row_signature(old, P, row, p):
    indices = row["indices"]
    opposite = row["opposite"]
    if len(indices)==2:
        return signature(old,P,*indices,p,opposite)
    from search_gaussian_iterated_charts import local_values
    digits = 3 if p==2 else 2 if p==3 else 1
    v,u,*_ = local_values(old,P,*indices,opposite,p,p**(digits+5))
    return v,u//p**(v%6)%p**digits


def refined_valuation_roots(p, exponent, unit):
    """Keep the next digit of the unit class and every deeper branch."""
    modulus, roots = lifted_roots(p,exponent)
    allowed = {unit*pow(z,6,p)%p for z in range(p)}
    branches = []
    for r in roots:
        base = (r**6+1)//modulus
        inverse = pow(6*r**5,-1,p)
        branches.extend(r+modulus*((a-base)*inverse%p) for a in sorted(allowed))
    return modulus*p,branches


def constraints(row, max_lattices, refine_small=False):
    old, P = witness_seed()
    candidates = {}
    targets = {}
    all_exponents = {}
    for p, v, u in row["nonzero_valuation_mod_6"]:
        if p % 4 != 1 or not isprime(p) or not v % 6:
            raise ValueError(f"invalid split-prime record for {p}")
        actual = row_signature(old,P,row,p)
        if actual != (v, u):
            raise ArithmeticError(f"valuation certificate disagreed at {p}")
        all_exponents[p] = v % 6
        targets[p] = (v % 6, unit_class(u,p))
        candidates[p] = (refined_valuation_roots(p,v%6,u) if refine_small and p<100
                         else lifted_roots(p,v%6))

    for p in SPLIT_GAPS:
        if p in candidates:
            continue
        v, u = row_signature(old,P,row,p)
        if v % 6:
            all_exponents[p] = v % 6
            candidates[p] = lifted_roots(p, v % 6)
        elif u not in sixth_sums(p):
            all_exponents[p] = 0
            candidates[p] = refined_cancellation_roots(p, u)

    # Prefer higher reduction in lattice density within the cardinality budget.
    selected = {}
    total = 1
    keys = sorted(candidates, key=lambda p: Fraction(candidates[p][0], len(candidates[p][1])),
                  reverse=True)
    for p in keys:
        q, roots = candidates[p]
        if total*len(roots) <= max_lattices:
            total *= len(roots)
            selected[p] = (q,roots)
    return selected, targets, all_exponents


def combined_roots(selected):
    modulus = prod(q for q, _ in selected.values())
    scaled = []
    for q, roots in selected.values():
        complement = modulus//q
        weight = complement*pow(complement, -1, q)
        scaled.append([weight*r % modulus for r in roots])
    return modulus, (sum(roots) % modulus for roots in product(*scaled))


def search(row, max_lattices, budget, explicit_height, refine_small=False):
    old, P = witness_seed()
    chosen, split_targets, all_exponents = constraints(row,max_lattices,refine_small)
    count = prod(len(roots) for _, roots in chosen.values())
    modulus, roots = combined_roots(chosen)
    height = explicit_height or isqrt(modulus*budget//count)
    targets = {}
    small = (7, 3, 2, 19, 31, 43, 67, 79, 139, 223)
    excluded = [p for p in split_targets if p not in chosen]
    for p in dict.fromkeys((*excluded, *small, *split_targets, *map(int, primerange(5,400)))):
        if p in split_targets:
            targets[p] = split_targets[p]
            continue
        try:
            v, u = row_signature(old,P,row,p)
        except InsufficientPrecision:
            continue
        targets[p] = (v % 6, unit_class(u,p))

    threshold = 2*height*height
    shortest = modulus*modulus
    active = tested = leaves = 0
    survivors = []
    if height and not all_exponents and all(integer_signature(2,p)==key for p,key in targets.items()):
        survivors.append([1, 1])
    for root in roots:
        basis = reduce_basis(modulus, root)
        length = dot(basis[0],basis[0])
        shortest = min(shortest,length)
        leaves += 1
        if length > threshold:
            continue
        active += 1
        for u, v in lattice_pairs(*basis, height):
            tested += 1
            S = u**6+v**6
            if all(integer_signature(S,p) == key for p,key in targets.items()):
                survivors.append([u,v])
    assert leaves == count
    return {"indices": row["indices"], "opposite": row["opposite"], "all_cancellation_exponents": all_exponents,
            "lattice_primes": {p: [q,len(rs)] for p,(q,rs) in chosen.items()},
            "lattices": leaves, "modulus": modulus, "minimum_squared_length": shortest,
            "height_floor": isqrt((shortest-1)//2)+1, "height": height, "active_lattices": active,
            "tested_ratios": tested, "checked_signature_primes": list(targets),
            "modular_survivors": survivors}


def controls():
    for p, e in ((5, 1), (13, 2), (17, 2), (29, 2), (37, 1)):
        modulus, roots = lifted_roots(p,e)
        assert set(roots) == {r for r in range(modulus) if (r**6+1) % modulus == 0}
    # The known nonintegral right-side lift must survive the valuation lattice.
    r, s = 117, 44
    S = r**6+s**6
    p = 5
    assert S % p**6 == 0 and S % p**7 != 0
    q, rs = lifted_roots(p, 6)
    assert r*pow(s,-1,q) % q in rs
    assert integer_signature(S,5) == integer_signature(S//5**6,5)
    for p,e,unit in ((5,2,3),(13,3,11),(61,1,39)):
        modulus,roots=refined_valuation_roots(p,e,unit)
        coarse,_=lifted_roots(p,e)
        allowed={unit*pow(z,6,p)%p for z in range(p)}
        expected={r for r in range(modulus) if (r**6+1)%coarse==0 and (r**6+1)//coarse%p in allowed}
        assert len(roots)==len(expected) and set(roots)==expected
    chosen = {p: lifted_roots(p,1) for p in (5,13)}
    modulus, roots = combined_roots(chosen)
    roots = list(roots)
    assert set(roots) == {x for x in range(modulus) if (x**6+1) % modulus == 0}
    pairs = [pair for root in roots for pair in lattice_pairs(*reduce_basis(modulus,root),150)]
    expected = {(u,v) for u in range(1,151) for v in range(1,u)
                if gcd(u,v) == 1 and (u**6+v**6) % modulus == 0}
    assert len(pairs) == len(expected) and set(pairs) == expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("valuations", type=Path)
    parser.add_argument("--max-lattices", type=int, default=750_000)
    parser.add_argument("--ratio-budget", type=int, default=8_000_000,
                        help="set height to sqrt(budget * determinant / number of lattices)")
    parser.add_argument("--refine-small",action="store_true",help="use one extra digit for nonzero valuations at p<100")
    parser.add_argument("--height", type=int, default=0, help="override height for every witness")
    parser.add_argument("--workers", type=int, default=7)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if min(args.max_lattices,args.ratio_budget,args.workers) <= 0 or args.height < 0:
        parser.error("require positive budgets and workers, and nonnegative height")
    controls()
    source = json.loads(args.valuations.read_text(encoding="utf-8"))
    rows = source["witnesses"]
    with ProcessPoolExecutor(max_workers=min(args.workers,len(rows))) as pool:
        jobs = [pool.submit(search, row, args.max_lattices, args.ratio_budget, args.height,args.refine_small)
                for row in rows]
        result = [job.result() for job in jobs]
    report = {"split_prime_bound": source["prime_bound"], "max_lattices": args.max_lattices,
              "ratio_budget": args.ratio_budget, "height_override": args.height, "witnesses": result}
    if args.refine_small:
        report["refined_small_valuations"]=True
    document = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__ == "__main__":
    main()
