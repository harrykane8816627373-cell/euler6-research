"""Construct and verify a mirror Kummer character from exact norm relations."""

import argparse
import json
from collections import Counter
from math import prod
from pathlib import Path

from sympy import factorint, isprime, primerange, sqrt_mod
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import gf_mul, gf_pow_mod, gf_rem

from audit_imaginary_weighted_joins import DATA, multiply
from audit_weighted_join_support import ring_power
from reverse_projective_blocks import certified_prime


MIRROR_PRIMES = (31, 5419, 55131337)


def input_data():
    previous = json.loads((DATA / "minimum_large_join_cubic_lifts.json").read_text(encoding="utf-8"))
    m = int(previous["M"])
    assert previous["reflection"]["unit_images_mod_9"] == [4, 7]
    a, b, d = map(int, previous["known_order_three_ideals"][1])
    assert d == 1 and (b*b+m) % a == 0
    factors = factorint(a)
    assert prod(p**e for p, e in factors.items()) == a
    for p in factors:
        assert isprime(p) and p % 3 == 2 and (b*b + m) % p == 0
    return m, [(int(p), int(e), -b % int(p)) for p,e in sorted(factors.items())]


def write_factor_base(path, D, bound, extra):
    with path.open("w", encoding="ascii", newline="\n") as fp:
        fp.write(f"{D}\n")
        for p in sorted(set(primerange(2, bound+1)) | set(extra)):
            if D % p == 0:
                fp.write(f"{p} 0\n")
            elif pow(D, (p-1)//2, p) == 1:
                fp.write(f"{p} {sqrt_mod(D,p)}\n")


def field_character(x, D, p, imaginary_root):
    """Artin exponent over an imaginary split prime with p == 2 mod 3."""
    assert pow(D % p, (p-1)//2, p) == p-1
    zeta = ((-pow(2, -1, p)) % p, pow(2*imaginary_root, -1, p))
    value = ring_power((x % p, 1), (p*p-1)//3, D, p)
    powers = ((1, 0), zeta, multiply(zeta, zeta, D, p))
    # The Artin action over the biquadratic field is the square of that over F.
    return 2*powers.index(value) % 3


def cubic_frobenius(rows, witness, D, p, imaginary_root):
    """Independently label the Frobenius via the three roots of the cubic."""
    a,b = (1,0)
    for i,e in witness:
        value = (rows[i][0] % p,1)
        a,b = multiply((a,b),value,D,p)
        if e == 2:
            a,b = multiply((a,b),value,D,p)
    if not b:
        return 0  # The radical is rational in this residue field and p == 2 mod 3.
    n = pow((a*a-D*b*b) % p, pow(3,-1,p-1), p)
    polynomial = [1,0,-3*n % p,-2*a % p]
    y_p = gf_pow_mod([1,0],p,polynomial,p,ZZ)
    if y_p == [1,0]:
        return 0
    # With delta = zeta - zeta^2 and r = j*delta, the oriented Vandermonde
    # (y0-y1)(y0-y2)(y1-y2) is 3*delta*(u-u_bar) = -18*b*j.
    padded = [0]*(3-len(y_p))+y_p
    difference = [(2*v + (1 if i==1 else 0)) % p for i,v in enumerate(padded)]
    derivative = [3,0,-3*n % p]
    oriented = gf_rem(gf_mul(derivative,difference,p,ZZ),polynomial,p,ZZ)
    assert len(oriented) == 1 and oriented[0] in ((-18*b*imaginary_root)%p,(18*b*imaginary_root)%p)
    return 1 if oriented[0] == (-18*b*imaginary_root)%p else 2


def signs_and_norm(x, factors, D, roots):
    norm = x*x - D
    assert norm and abs(norm) == prod(p**e for p,e in factors.items())
    plus, minus = {}, {}
    for p, e in factors.items():
        r = roots[p]
        assert (x+r)*(x-r) % p == 0 and (r*r-D) % p == 0
        if (x+r) % p == 0:
            plus[p] = e
        else:
            assert r and (x-r) % p == 0
            minus[p] = e
    return plus, minus


def add3(a, b, c, d):
    """Add packed vectors in F3 with separate masks for ones and twos."""
    empty_a, empty_c = ~(a | b), ~(c | d)
    return (a & empty_c) | (empty_a & c) | (b & d), (b & empty_c) | (empty_a & d) | (a & c)


def unpack(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask ^= low


def coefficients(ones, twos):
    return sorted([(i,1) for i in unpack(ones)] + [(i,2) for i in unpack(twos)])


def reduce_row(a, b, c, d, char, basis):
    while a | b:
        pivot = (a | b).bit_length()-1
        if basis[pivot] is None:
            break
        pa, pb, pc, pd, value = basis[pivot]
        if (a >> pivot) & 1:
            pa,pb,pc,pd,value = pb,pa,pd,pc,-value
        a,b = add3(a,b,pa,pb)
        c,d = add3(c,d,pc,pd)
        char = (char+value) % 3
    return a,b,c,d,char


def derive(paths, D, torsion_factors):
    relations = {}
    for path in paths:
        for line in path.read_text(encoding="ascii").splitlines():
            x, *values = line.split()
            x = int(x)
            factors = Counter()
            for value in values:
                p, e = map(int, value.split(":"))
                factors[p] += e
            if x not in relations:
                relations[x] = factors
    primes = sorted({p for factors in relations.values() for p in factors})
    assert all(isprime(p) for p in primes)
    roots = {p: int(sqrt_mod(D,p)) for p in primes}
    index = {p:i for i,p in enumerate(primes)}
    basis = [None]*len(primes)
    values = sorted(relations.items())
    witness = None
    rank = 0
    for i,(x,factors) in enumerate(values):
        plus,minus = signs_and_norm(x,factors,D,roots)
        a = sum(1 << index[p] for p in factors if (plus.get(p,0)-minus.get(p,0))%3 == 1)
        b = sum(1 << index[p] for p in factors if (plus.get(p,0)-minus.get(p,0))%3 == 2)
        raw_char = sum(e*field_character(x,D,p,r) for p,e,r in torsion_factors)%3
        a,b,c,d,char = reduce_row(a,b,1<<i,0,raw_char,basis)
        if a|b:
            j = (a|b).bit_length()-1
            basis[j] = (a,b,c,d,char) if (a>>j)&1 else (b,a,d,c,-char%3)
            rank += 1
        elif char and witness is None:
            witness = coefficients(c,d)
            print("Artin witness", i, len(witness), char, flush=True)
        if i and i % 4000 == 0:
            print("relations", i, "rank", rank, flush=True)
    assert witness is not None
    certificates = {}
    for p in MIRROR_PRIMES:
        a,b,c,d,_ = reduce_row(1<<index[p],0,0,0,0,basis)
        if not (a|b):
            # The reduction gives e_p + sum r_i = 0.
            certificates[p] = coefficients(d,c)
        print("mirror prime",p,"in triple classes",p in certificates,flush=True)
    used = sorted({i for i,_ in witness} | {i for w in certificates.values() for i,_ in w})
    remap = {i:j for j,i in enumerate(used)}
    return {
        "relations": [[str(values[i][0]), sorted(values[i][1].items())] for i in used],
        "real_virtual_unit": [[remap[i],e] for i,e in witness],
        "mirror_triples": {str(p):[[remap[i],e] for i,e in w] for p,w in certificates.items()},
        "sieve_statistics": {"distinct_relations": len(values), "appearing_primes": len(primes), "relation_rank": rank},
    }


def check(report, D, torsion_factors):
    rows = [(int(x),dict(f)) for x,f in report["relations"]]
    assert len({x for x,_ in rows}) == len(rows)
    primes = {p for _,f in rows for p in f}
    assert all(isprime(p) for p in primes) and all(e>0 for _,f in rows for e in f.values())
    roots = {p:int(sqrt_mod(D,p)) for p in primes}
    factored = [signs_and_norm(x, f, D, roots) for x,f in rows]
    assert all(p not in primes for p,_,_ in torsion_factors)

    def sum_valuations(witness):
        plus,minus = Counter(),Counter()
        for i,e in witness:
            assert 0 <= i < len(rows) and e in (1,2)
            for p,v in factored[i][0].items():
                plus[p] += e*v
            for p,v in factored[i][1].items():
                minus[p] += e*v
        return plus,minus

    used = report["real_virtual_unit"]
    plus,minus = sum_valuations(used)
    assert all((plus[p]-minus[p]) % 3 == 0 for p in primes)
    # Dividing by p^v for v = minus[p] mod 3 removes both valuations modulo three.
    # At ramified primes minus[p] is zero. The rational correction is a cube locally
    # at every torsion reading, because those readings use p == 2 mod 3.
    component_chars = []
    for p,exponent,root in torsion_factors:
        value = sum(e*field_character(rows[i][0],D,p,root) for i,e in used)%3
        assert value == cubic_frobenius(rows,used,D,p,root)
        component_chars.append([p,exponent,root,value])
    T_value = sum(e*v for _,e,_,v in component_chars)%3
    assert T_value
    for key,witness in report["mirror_triples"].items():
        q = int(key)
        assert q in MIRROR_PRIMES and roots[q]
        plus,minus = sum_valuations(witness)
        assert all((plus[p]-minus[p])%3 == (p==q) for p in primes)
    return {"torsion_prime_readings": component_chars, "torsion_artin_exponent": T_value,
            "certified_mirror_triples": sorted(map(int,report["mirror_triples"]))}


def close_join(m, checks):
    """Match the new Artin and ideal relations to the prior exclusion witnesses."""
    previous = json.loads((DATA / "minimum_large_join_cubic_lifts.json").read_text(encoding="utf-8"))
    assert checks["torsion_artin_exponent"] != 0
    assert m % 2 == 0 and certified_prime(m//2)
    h0 = int(previous["verified_cyclic_subgroup_order"])
    assert h0 % 3 == 0 and h0 % 9 != 0
    residues = Counter(row["projection_to_known_order_three"] for row in previous["orientation_classes"])
    assert residues == {0:24,1:20,2:20}
    assert previous["verified_lifts"] == 6*residues[0] and previous["signed_survivors"] == 0
    assert sum(previous["exclusions"].values()) == 8*len(previous["real_classes"])*previous["verified_lifts"]
    mirror_triples = set(checks["certified_mirror_triples"])
    for modulus in map(int,previous["exclusions"]):
        if modulus in (81,m//2) or modulus in mirror_triples:
            continue
        assert modulus > 3 and modulus % 3 == 2 and isprime(modulus)
        assert pow(-m % modulus,(modulus-1)//2,modulus) == 1
    orientation_artin = {checks["torsion_artin_exponent"] * j * pow(h0//3,-1,3) % 3: count
                         for j,count in sorted(residues.items())}
    return {"tag": previous["tag"], "artin_obstructed_orientations": residues[1]+residues[2],
            "orientation_artin_histogram": {str(v):count for v,count in sorted(orientation_artin.items())},
            "locally_obstructed_orientations": residues[0],
            "excluded_all_coordinate_heights": True, "full_three_primary_part_certified": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--base", type=Path)
    group.add_argument("--relations", type=Path, nargs="+")
    group.add_argument("--verify", type=Path)
    parser.add_argument("--bound", type=int, default=120000)
    parser.add_argument("--extra-prime", action="append", type=int, default=[])
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    m,factors = input_data()
    D = 3*m
    if args.base:
        assert all(isprime(p) for p in args.extra_prime)
        write_factor_base(args.base,D,args.bound,args.extra_prime)
    elif args.verify:
        report = json.loads(args.verify.read_text(encoding="utf-8"))
        checks = check(report,D,factors)
        assert checks == report["checks"]
        assert close_join(m, checks) == report["closure"]
        print(json.dumps({"checks":checks,"closure":report["closure"]},ensure_ascii=False))
    else:
        if args.out is None:
            parser.error("--relations requires --out")
        report = derive(args.relations,D,factors)
        report["checks"] = check(report,D,factors)
        report["closure"] = close_join(m,report["checks"])
        args.out.write_text(json.dumps(report,separators=(",",":"))+"\n",encoding="utf-8",newline="\n")
        print(json.dumps({"checks":report["checks"],"closure":report["closure"]},ensure_ascii=False))


if __name__ == "__main__":
    main()
