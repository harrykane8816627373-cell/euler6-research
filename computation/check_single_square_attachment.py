#!/usr/bin/env python3
"""Check exact fixed-constant seed data in the single-square follow-up archive."""

import argparse
import csv
import json
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from zipfile import ZipFile

from sympy import integer_nthroot, isprime

from verify_eisenstein_lifts import multiply, norm, power


DATA = Path(__file__).with_name("data")


def check(path):
    with ZipFile(path) as archive:
        def member(name):
            return archive.read("euler6_single_square_followup/"+name)

        first = json.loads(member("single_square_descent.json"))["seeds"]
        ramified = json.loads(member("ramified_six_blocks.json"))
        support = json.loads(member("support_prime_sieve.json"))
        search = json.loads(member("single_square_search.json"))
        reference = json.loads(member("verified_bounds.json"))
        hits = [tuple(map(int,row)) for row in csv.reader(member("single_square_hits.csv").decode().splitlines())]
        phases = {tuple(map(int,line.split())) for line in member("unramified_phases.tsv").decode().splitlines()}

    assert len(first)==len(ramified)==len(support)==6
    expected,covered = set(),set()
    bounds = []
    T = search["norm_bound"]+1
    for row,ram,sp in zip(first,ramified,support):
        a,b,D = (row[key] for key in ("a","b","D"))
        factors = row["factors"]
        assert a**6+b**6==D==prod(factors) and len(set(factors))==len(factors)
        assert all(p<2**64 and isprime(p) for p in factors)
        assert [ram[key] for key in ("a","b","D")]==[sp[key] for key in ("a","b","D")]==[a,b,D]
        assert ram["initial"]==18*6**len(factors) and ram["survivors"]==[[1,864*D,1,1,1,2]]
        natural = {(a*a+b*b,a*a,b*b,0),(a*a+b*b,b*b,a*a,0)}
        assert set(map(tuple,sp["survivors"]))==natural==set(map(tuple,row["known_controls"]))
        assert {tuple(r) for r in row["survivors"] if not r[-1]}==natural|set(map(tuple,sp["excluded"]))
        assert [r for r in row["survivors"] if r[-1]]==[[243*D,1,-1,1]]
        covered.update((a,b,L,e,f) for L,e,f,_ in natural)
        expected.update(((a,b,a,b*b,1),(a,b,b,a*a,1)))
        L = a*a+b*b
        Q = D//L
        W = int(integer_nthroot(Q*T**18//L**2,12)[0])+1
        F = int(integer_nthroot(D*W**6,6)[0])+1
        assert L**2*(W-1)**12<=Q*T**18<L**2*W**12
        assert (F-1)**6<=D*W**6<F**6
        bounds.append(dict(a=a,b=b,D=D,denominator_lower_bound=W,conditional_F_lower_bound=F))

    actual = set()
    assert phases==covered=={tuple(r[:5]) for r in search["phases"]}
    for a,b,L,e,f,u,v,t,s,X,Y,W in hits:
        delta = u,v
        assert (a,b,L,e,f) in phases and norm(delta)==t<T and W==s*t
        assert multiply((e,f),power(delta,6))==(X*X,Y) and X*X+Y==L*s**6
        assert X>0 and Y>0 and W>0 and gcd(X,Y)==gcd(X,W)==1
        assert X**6+Y**3==(a**6+b**6)*W**6
        actual.add((a,b,X,Y,W))
    assert len(hits)==len(actual)==search["exact"] and actual==expected
    report = {"initial_phases":sum(r["initial"] for r in first),
              "local_survivors":sum(len(r["survivors"]) for r in first),
              "ramified_excluded":len(ramified),"split_support_excluded":sum(len(r["excluded"]) for r in support),
              "remaining_phases":len(phases),"norm_bound":search["norm_bound"],
              "verified_exact_hits":len(actual),"bounds":bounds}
    assert report==reference
    return {"archive_sha256":sha256(path.read_bytes()).hexdigest(),
            "ramified_allocations":sum(r["initial"] for r in ramified),
            "primitive_norm_parameters":search["primitive"],**report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--output",type=Path,default=DATA/"single_square_attachment_check.json")
    args = parser.parse_args()
    result = check(args.archive)
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result))


if __name__=="__main__":
    main()
