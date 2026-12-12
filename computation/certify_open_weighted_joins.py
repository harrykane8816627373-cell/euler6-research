"""Certify the remaining weighted joins using quadratic class bounds and norm descents."""

import argparse
import json
import subprocess
from fractions import Fraction
from hashlib import sha256
from math import factorial, gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import factorint, isprime, sqrt_mod

from audit_elliptic_residuals import pari
from audit_imaginary_weighted_joins import DATA
from audit_inverse_weighted_joins import weighted_points
from audit_large_join_cubic_lifts import control, lift_orientations, local_checks
from audit_weighted_join_support import SIGNS
from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join


CASES = {
    (18719, 37044): (929275783912, 100_000_000, 56, Fraction(7, 4)),
    (28640, 49221): (1650959888691896, 1_000_000_000, 72, Fraction(199, 100)),
}
CLASS_PROGRAM = r"""
redpow(Q,I,n)={
  my(A=idealhnf(Q,1));
  while(n,if(n%2,A=idealred(Q,idealmul(Q,A,I)));n=n\2;
        if(n,I=idealred(Q,idealmul(Q,I,I))));
  A
};
grouporder(M,h,S,G)={
  my(Q=nfinit(x^2+M),A,U=idealhnf(Q,1));
  if(!isprime(M/2),error("M/2 is not prime"));
  if(#G,A=idealadd(Q,G[1],x+G[2]),A=bnfinit(x^2+M,1).gen[1]);
  if(redpow(Q,A,h)!=U,error("order did not annihilate the ideal"));
  print(Vec(A[1,]));
  for(i=1,#S,my(p=S[i],W=redpow(Q,A,h/p),n=idealnorm(Q,W));
    if(!isprime(p)||n<=1||n>=M||denominator(W)!=1||content(W)!=1,
      error("invalid nonprincipal reduced-ideal witness"));
    print([p,W[1,1],W[1,2],W[2,2]]);
  );
};
"""
MIRROR_GENERATE = r"""
compact(B,U)={
  my(V=List());
  for(i=1,matsize(U)[1],my(z=lift(nfbasistoalg(B,U[i,1])),e=U[i,2]%3);
    if(e,listput(V,[Str(polcoef(z,0)),Str(polcoef(z,1)),e])));
  Vec(V)
};
mirror(D,S)={
  my(B=bnfinit(x^2-D,1),E=bnfunits(B)[1][1]);
  print(compact(B,E));
  for(i=1,#S,my(p=S[i],P=idealprimedec(B,p)[1],T=bnfisprincipal(B,idealpow(B,P,8),5));
    if(T[1]!=[0]~,error("no supplied principal ideal"));
    print([p,idealhnf(B,P)[1,2],compact(B,T[2])]);
  );
};
"""
MIRROR_VERIFY = r"""
factorsmod(Q,V)={
  my(A=Map(),R);
  for(i=1,#V,my(z=V[i][1]+x*V[i][2],J=idealfactor(Q,z),e=V[i][3]);
    for(j=1,matsize(J)[1],my(P=idealhnf(Q,J[j,1]),key=[P[1,1],P[1,2],P[2,2]],v);
      v=if(mapisdefined(A,key),mapget(A,key),0);
      mapput(A,key,(v+e*J[j,2])%3);
    );
  );
  R=Mat(A);
  select(z->z[2]!=0,vector(matsize(R)[1],j,[R[j,1],R[j,2]]))
};
mirrorcheck(D,V)={
  my(Q=nfinit(x^2-D));
  for(i=1,#V,print(factorsmod(Q,V[i])));
};
"""


def gp_lines(gp, program):
    command = "default(factor_proven,1);setrand(1);\n" + program + "\nquit(0);\n"
    return list(map(json.loads, pari(gp, command, stack=800_000_000, timeout=90).splitlines()))


def quadratic_index_bound(exe, M, order, prime_limit, log_bound, exponential_bound=None):
    D = 4 * M
    raw = subprocess.run([str(exe.resolve()), str(-D), str(prime_limit)],
                         text=True, capture_output=True, check=True, timeout=120)
    report = json.loads(raw.stdout)
    assert int(report["discriminant"]) == -D and report["prime_bound"] == prime_limit
    assert Fraction(1359, 500) < sum(Fraction(1, factorial(i)) for i in range(7))
    assert Fraction(1359, 500)**log_bound > D
    assert sum(Fraction(5, 4)**i / factorial(i) for i in range(4)) > Fraction(22, 7)
    exponent = (Fraction(5, 18) * log_bound + Fraction(11, 6)) / 32
    terms = 10
    tail = exponent**terms / factorial(terms) / (1 - exponent / (terms + 1))
    exp_upper = sum(exponent**i / factorial(i) for i in range(terms)) + tail
    if exponential_bound is None:
        exponential_bound = Fraction((10000 * exp_upper).__floor__() + 1, 10000)
    assert exp_upper < exponential_bound
    upper_L = 33 * exponential_bound * Fraction(int(report["upper_numerator"]), int(report["upper_denominator"]))
    index_upper = upper_L * (isqrt(D) + 1) / (Fraction(157, 50) * order)
    return {**report, "log_discriminant_upper": log_bound, "exponential_upper": str(exponential_bound),
            "L_upper": str(upper_L), "class_group_index_upper": str(index_upper),
            "possible_class_numbers": [i * order for i in (1, 2) if i < index_upper]}


def euler_bound(exe, M, order, prime_limit, log_bound, exponential_bound):
    report = quadratic_index_bound(exe, M, order, prime_limit, log_bound, exponential_bound)
    assert gcd(3, order) == 1 and Fraction(report["class_group_index_upper"]) < 3
    return report


def certify_order(gp, M, order, previous=None):
    factors = {int(p): e for p, e in factorint(order).items()}
    assert prod(p**e for p, e in factors.items()) == order and all(isprime(p) for p in factors)
    generator = [] if previous is None else previous["generator"]
    g, *witnesses = gp_lines(gp, CLASS_PROGRAM + f"\ngrouporder({M},{order},{list(factors)},{generator});")
    assert len(witnesses) == len(factors)
    assert (g[1] * g[1] + M) % g[0] == 0
    return {"order": order, "generator": g, "factors": list(factors.items()), "order_witnesses": witnesses}


def mirror_products(gp, D, previous=None):
    if previous is None:
        virtual_unit, *relations = gp_lines(gp, MIRROR_GENERATE + f"\nmirror({D},[31,43,109,733]);")
    else:
        virtual_unit, relations = previous["virtual_unit"], previous["prime_power_relations"]
    products = [virtual_unit, *(r[2] for r in relations)]

    def gp_vector(factors):
        assert all(e in (1, 2) for _, _, e in factors)
        return "[" + ",".join(f"[{Fraction(a)},{Fraction(b)},{e}]" for a, b, e in factors) + "]"

    vectors = "[" + ",".join(map(gp_vector, products)) + "]"
    checked = gp_lines(gp, MIRROR_VERIFY + f"\nmirrorcheck({D},{vectors});")
    assert [p for p, _, _ in relations] == [31, 43, 109, 733]
    assert all(isprime(p) and (r*r-D) % p == 0 for p, r, _ in relations)
    assert checked == [[]] + [
        [[[p, r, 1], 2]] for p, r, _ in relations]
    return virtual_unit, relations


def remove_powers(a, p):
    valuation = 0
    while a % p == 0:
        a //= p
        valuation += 1
    return a, valuation


def split_unit_residue(factors, D, root, p, precision=1):
    unit, valuation = 1, 0
    modulus = p**precision
    for a, b, e in factors:
        a, b = Fraction(a), Fraction(b)
        denominator = lcm(a.denominator, b.denominator)
        A, B = int(a * denominator), int(b * denominator)
        assert A or B
        denominator, down = remove_powers(denominator, p)
        q, lift, up = p, root, 0
        while (A + B * lift) % q == 0:
            lift += ((D - lift*lift) // q) * pow(2 * lift, -1, p) % p * q
            q *= p
            up += 1
        target = p**up * modulus
        while q < target:
            lift += ((D - lift*lift) // q) * pow(2 * lift, -1, p) % p * q
            q *= p
        numerator = (A + B * lift) // p**up
        unit = unit * pow(numerator * pow(denominator, -1, modulus) % modulus, e, modulus) % modulus
        valuation += e * (up - down)
    assert valuation % 3 == 0
    return unit


def scalar_character(factors, D, root, p):
    return pow(split_unit_residue(factors, D, root, p), (p - 1) // 3, p)


def projective_character(c, s, z, K, root, p):
    a = 9 * K * pow(z, 3, p)
    b = 3 * root * pow(s, 3, p)
    if (a + b) % p:
        return pow((a + b) % p, (p - 1) // 3, p)
    assert (a - b) % p and c % p == 0
    return pow((a - b) % p, -((p - 1) // 3), p)


def mirror_join(gp, M, K, positive, previous=None):
    D = 3 * M
    factors, relations = mirror_products(gp, D, previous)
    rows = []
    possible = set(range(3))
    for p in (31, 79):
        assert p % 3 == 1 and M * K % p and isprime(p)
        r = int(sqrt_mod(D, p))
        epsilon = scalar_character(factors, D, r, p)
        assert epsilon != 1
        assert epsilon * scalar_character(factors, D, -r % p, p) % p == 1
        points = list(weighted_points(M, K, p))
        seen = {projective_character(c, s, z, K, r, p) for c, s, z in points}
        cubes = {pow(x, 6, p): [] for x in range(p)}
        for x in range(p):
            cubes[pow(x, 6, p)].append(x)
        reverse = [(c, s, 1) for c in range(p) for s in cubes.get((3*K*K-pow(c, 6, p))*pow(M,-1,p)%p, ())]
        reverse.extend((1, s, 0) for s in cubes.get(-pow(M, -1, p) % p, ()))
        assert len(points) == len(reverse)
        assert seen == {projective_character(c, s, z, K, r, p) for c, s, z in reverse}
        allowed = {e for e in range(3) if pow(epsilon, e, p) in seen}
        rows.append({"p": p, "mirror_root": r, "projective_points": len(points), "virtual_unit_character": epsilon,
                     "image_characters": sorted(seen), "allowed_exponents": sorted(allowed)})
        possible &= allowed
    pc, ps, pz = positive["sextic_point"]
    PM, PK = int(positive["M"]), positive["K"]
    assert (9*PK*pz**3)**2 - 3*PM*(3*ps**3)**2 == (3*pc*pc)**3
    assert not possible
    return {"virtual_unit": factors, "prime_power_relations": relations,
            "finite_images": rows, "surviving_exponents": sorted(possible)}


def hash_records(records):
    return sha256(json.dumps(records, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def audit(gp, exe, lifted_seed, real_seed, positive, previous=None):
    tag = tuple(lifted_seed["tag"])
    M, K = map(int, (lifted_seed["M"], lifted_seed["K"]))
    assert (M, K) == (real_seed["seed"]["M"], real_seed["target"]["K"])
    order, limit, logs, exp = CASES[tag]
    subgroup = certify_order(gp, M, order, previous["class_subgroup"] if previous else None)
    estimate = euler_bound(exe, M, order, limit, logs, exp)
    primes, roots = lifted_seed["support_primes"], lifted_seed["roots"]
    seeds = lifted_seed["representatives"]
    assert len(seeds) == lifted_seed["orientations"] == 2**len(primes)
    assert len({tuple(s["orientation"]) for s in seeds}) == len(seeds)
    kf = {int(q): e for q, e in real_seed["target"]["kfac"].items()}
    assert M % 8 == M % 9 == 2 and gcd(M, K) == 1
    assert K == prod(p**e for p, e in kf.items()) and all(isprime(p) and e in (1, 2) for p, e in kf.items())
    assert primes == [3, *sorted(kf)]
    for seed in seeds:
        bits = seed["orientation"]
        c, s, z = map(int, seed["conic_point"])
        assert gcd(c, s, z) == 1 and c*c + M*s*s == 3*K*K*z*z
        assert all(bit in (0,1) and c*s*z % q and (c+s*(1-2*bit)*r) % q == 0
                   for q, r, bit in zip(primes, roots, bits, strict=True))

    lifts, orientations, _, _ = lift_orientations(gp, M, K, primes, roots, seeds, 2*order)
    assert len(lifts) == 2*len(seeds)
    assert all(not r["projection_to_known_order_three"] for r in orientations)
    descent = sieve_sqrt3_multiprime_join(M, {M//2: 1}, K, kf, GOOD_DESCENT_PRIMES)
    real = real_seed["sqrt3"]["survivors"]
    assert hash_records(descent["survivors"]) == hash_records(real)
    checks, excluded, direct_checks = local_checks(lifts, real, M, K, kf, 997)
    surviving = [{"lift": a, "signed_pairs": b["survivors"]} for a, b in zip(lifts, checks, strict=True)
                 if b["survivors"]]
    signed_count = len(lifts) * len(real) * len(SIGNS)
    survivors = sum(len(r["signed_pairs"]) for r in surviving)
    assert sum(excluded.values()) + survivors == signed_count
    print(tag, "exact cubic lifts", len(lifts), "signed survivors", survivors, flush=True)
    report = {"tag": tag, "M": str(M), "K": str(K), "class_subgroup": subgroup,
              "class_bound": estimate, "imaginary_three_rank": 0, "mirror_three_rank": 0,
              "unramified_cyclic_cubic_extensions": 0, "orientations": len(seeds),
              "cubic_lifts": len(lifts), "lifts_sha256": hash_records(lifts),
              "signed_pairs": signed_count, "excluded_by_modulus": excluded,
              "direct_small_prime_checks": direct_checks, "local_checks_sha256": hash_records(checks),
              "surviving_before_mirror": surviving}
    if surviving:
        report["mirror"] = mirror_join(gp, M, K, positive, previous.get("mirror") if previous else None)
        report["closure"] = "mirror_virtual_unit_image"
    else:
        report["closure"] = "complete_real_imaginary_norm_sieve"
    report["excluded_all_heights"] = True
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--euler-exe", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path)
    group.add_argument("--verify", type=Path)
    args = parser.parse_args()
    seed_bank = json.loads((DATA / "inverse_weighted_open_norm_seeds.json").read_text(encoding="utf-8"))
    source = json.loads((DATA / "inverse_weighted_seeds.json").read_text(encoding="utf-8"))
    real = {(r["target"]["m"], r["target"]["n"]): r for r in source["new_joins"]}
    old = json.loads(args.verify.read_text(encoding="utf-8")) if args.verify else None
    known = {tuple(r["tag"]): r for r in old["rows"]} if old else {}
    positive = control(args.gp)
    rows = [audit(args.gp, args.euler_exe, row, real[tuple(row["tag"])], positive, known.get(tuple(row["tag"])))
            for row in seed_bank["rows"]]
    report = {"positive_control": positive, "rows": rows, "five_term_counterexamples": []}
    serial = json.dumps(report, indent=2) + "\n"
    if old is not None:
        assert json.loads(serial) == old
        print("Reproduced both all-height certificates.", flush=True)
    else:
        args.out.write_text(serial, encoding="utf-8")


if __name__ == "__main__":
    main()
