#!/usr/bin/env python3
"""Certify local and descent obstructions without assuming large cofactors prime."""

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from math import gcd, prod
from pathlib import Path

from search_conic_pencil import square_root
from search_elliptic_quadruples import Candidate, pencil, residual_candidates
from search_seven_specializations import has_two_isogeny_class, local_tables, passes_small_primes
from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes
from verify_k3_cubic_rank import cubic_image_dimensions


def split_support(blocks, witness):
    """Separate all prime powers supported on witness without factoring it."""
    out = []
    for block in blocks:
        rest = block
        while (common := gcd(rest, witness)) > 1:
            rest //= common
        out.extend(piece for piece in (rest, block // rest) if piece > 1)
    return out


def algebraic_blocks(candidate):
    f, a, r, s = candidate.coordinates
    mu, lam, _, _ = pencil(*candidate.seed)
    alpha = 1 - 1 / (4 * mu**3)
    kappa = 3 * (1 - lam**2 / mu)
    quadratic = alpha * (f*f-a*a)**2 + kappa*f*f*a*a
    assert Fraction(candidate.residual, f*f-a*a) == quadratic
    blocks = [candidate.residual]
    for witness in (2, f-a, f+a, quadratic.numerator, r*r+s*s,
                    alpha.numerator*alpha.denominator, kappa.numerator*kappa.denominator):
        blocks = split_support(blocks, witness)
    assert prod(blocks) == candidate.residual
    assert all(gcd(left, right) == 1 for i,left in enumerate(blocks) for right in blocks[:i])
    return blocks


def rationally_split_quartic(candidate):
    mu, lam, _, _ = pencil(*candidate.seed)
    ratio = 3*(1-lam**2/mu)/(1-1/(4*mu**3))
    return any(value == 0 or square_root(value) is not None
               for value in (ratio*(ratio-4), -ratio, 4-ratio))


def pari(gp, program, *, stack=64000000, timeout=None):
    result = subprocess.run([gp, "-s", str(stack), "-f", "-q"], input=program,
                            text=True, capture_output=True, check=True, timeout=timeout)
    if result.stderr.strip():
        raise ArithmeticError(result.stderr)
    return result.stdout


def partial_factors(blocks, gp, bound, full_bits, norm_bits):
    values = sorted(set(blocks))
    program = (
        "rootminus(q)={if(q%4!=1 || logint(q,2)>="+str(norm_bits)+",return(0));"
        "my(s=valuation(q-1,2),t=(q-1)/2^s);"
        "for(a=2,7,my(w=Mod(a,q)^t);for(j=1,s-1,my(z=w^2);"
        "if(z==-1,return(lift(w)));if(z==1,break);w=z));0};\n"
        "split(v)={my(f=factor(v,"+str(bound)+"),ans=List());"
        "for(i=1,matsize(f)[1],my(q=f[i,1],e=f[i,2]);"
        "if(logint(q,2)<"+str(full_bits)+","
        "my(g=factor(q));for(j=1,matsize(g)[1],listput(ans,[g[j,1],e*g[j,2],isprime(g[j,1]),0]))"
        ",listput(ans,[q,e,0,if(e%6,rootminus(q),0)])));Vec(ans)};\n"
        "iferr(foreach([" + ",".join(map(str,values)) + "],v,print(split(v))),E,print(E);quit(1));\nquit(0);\n"
    )
    rows = [json.loads(line) for line in pari(gp,program).splitlines() if line]
    if len(rows) != len(values):
        raise ArithmeticError("PARI did not return every requested block")
    outcomes = {}
    for value, factors in zip(values,rows):
        if prod(q**e for q,e,_,_ in factors) != value:
            raise ArithmeticError("invalid factorization product")
        assert all(gcd(q,r) == 1 for i,(q,_,_,_) in enumerate(factors) for r,_,_,_ in factors[:i])
        assert all(not root or (root*root+1)%q == 0 for q,_,_,root in factors)
        outcomes[value] = [(q,e,bool(proved or q<bound),root) for q,e,proved,root in factors]
    return outcomes


def inspect(candidate, tables, split, factors):
    D = candidate.residual
    if not passes_small_primes(D,tables):
        return "local small prime", []
    rows = [row for block in split for row in factors[block]]
    for q,e,proved,_ in rows:
        if q % 4 == 3 and (e % 6 if proved else e % 2):
            return ("local inert prime" if proved else "local inert parity"), [q,e]
    unknown = [(q,root) for q,e,proved,root in rows if not proved and e % 6]
    if unknown:
        if all(root for _,root in unknown):
            return "locally soluble, incomplete descent support", [z for pair in unknown for z in pair]
        return "unresolved factorization", []
    reduced = {q:e%6 for q,e,proved,_ in rows if proved and e%6}
    d = prod(q**e for q,e in reduced.items())
    if d == 2:
        return "equal terms", [d]
    if d == 1:
        return "Fermat cube obstruction", [d]
    cubic_support = {p:e%3 for p,e in reduced.items() if e%3}
    rank_upper = sum(cubic_image_dimensions(cubic_support))-1 if cubic_support else 0
    if not has_two_isogeny_class(d,factorization=reduced):
        return "two-isogeny", [d,rank_upper]
    classes = [(ell,k) for ell,_,k in lifting_classes(reduced)
               if first_extra_obstruction(reduced,ell,k) is None]
    if not classes:
        return "Eisenstein", [d,rank_upper]
    return "locally soluble, descent survives", [d,rank_upper,len(classes)]


def run(candidates, gp, bound, full_bits, norm_bits, prime_seconds=0):
    splits = [algebraic_blocks(candidate) for candidate in candidates]
    tables = list(local_tables())
    factors = partial_factors((block for blocks in splits for block in blocks),gp,bound,full_bits,norm_bits)
    if prime_seconds:
        prime_pool = set()
        for candidate,blocks in zip(candidates,splits):
            status,proof = inspect(candidate,tables,blocks,factors)
            if status == "locally soluble, incomplete descent support":
                prime_pool.update(proof[::2])
        certified = set()
        for q in sorted(prime_pool):
            try:
                answer = pari(gp,f"print(isprime({q})); quit(0);\n",stack=256000000,
                              timeout=prime_seconds)
            except subprocess.TimeoutExpired:
                continue
            if answer.strip() == "1":
                certified.add(q)
        for block,rows in factors.items():
            factors[block] = [(q,e,proved or q in certified,root) for q,e,proved,root in rows]
    return [(candidate,*inspect(candidate,tables,blocks,factors))
            for candidate,blocks in zip(candidates,splits)]


def cached_candidates(path):
    for seed,index,coords,residual in json.loads(path.read_text(encoding="utf-8")):
        assert len(seed)==len(coords)==4
        f,a,r,s = coords
        assert min(coords)>0 and residual==f**6-a**6-r**6-s**6 and residual>0
        yield Candidate(tuple(seed),index,tuple(coords),residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--trial-bound",type=int,default=100000)
    parser.add_argument("--full-bits",type=int,default=125)
    parser.add_argument("--norm-bits",type=int,default=1600)
    parser.add_argument("--prime-seconds",type=int,default=60,
                        help="seconds per certified-local unknown cofactor to prove primality")
    parser.add_argument("--cache",type=Path,help="optional generated candidate JSON")
    parser.add_argument("--report",type=Path)
    args = parser.parse_args()
    if min(args.trial_bound,args.full_bits,args.norm_bits)<2 or args.prime_seconds<0:
        parser.error("factorization limits must be at least 2")
    sys.set_int_max_str_digits(0)
    root = Path(__file__).with_name("data")
    if args.cache and args.cache.exists():
        candidates = list(cached_candidates(args.cache))
    else:
        candidates = list(residual_candidates(root/"seven_term_seeds.csv",7,Counter()))
        if args.cache:
            args.cache.write_text(json.dumps(candidates),encoding="utf-8")
    assert len(candidates)==573
    print("Rationally reducible residual quartics:",sum(map(rationally_split_quartic,candidates)),flush=True)
    outcomes = run(candidates,args.gp,args.trial_bound,args.full_bits,args.norm_bits,args.prime_seconds)
    print(dict(Counter(status for _,status,_ in outcomes)))
    if args.report:
        with args.report.open("w",encoding="utf-8",newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("seed_f","seed_a","seed_r","seed_s","multiple","residual_bits","status","certificate"))
            for candidate,status,proof in outcomes:
                writer.writerow((*candidate.seed,candidate.multiple,candidate.residual.bit_length(),
                                 status,":".join(map(str,proof))))


if __name__ == "__main__":
    main()
