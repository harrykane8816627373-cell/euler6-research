"""Verify cubic ideal roots of the smallest large weighted join."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from pathlib import Path

from sympy import primerange, sqrt_mod

from audit_elliptic_residuals import pari
from audit_imaginary_weighted_joins import DATA
from audit_weighted_join_support import SIGNS, at_support, refine
from construct_oriented_norm_seeds import construct
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join


TAG = (5076, 5419)
TRIAL_ORDER = 27791761449065249043349512
TRIAL_GENERATOR = (12228654191792905595657966, -1993428960822018430591832)
TRIAL_PRIMES = (2, 3, 983, 1880831107, 626327549423)

IDEALS = r"""
redpow(Q,I,n)={
  my(A=idealhnf(Q,1));
  while(n,
    if(n%2,A=idealred(Q,idealmul(Q,A,I)));
    n=n\2;
    if(n,I=idealred(Q,idealmul(Q,I,I)));
  );
  A
};
coords(Q,t)={
  my(f=lift(nfbasistoalg(Q,t)));
  [Str(polcoef(f,0)),Str(polcoef(f,1))]
};
hnfdata(A)=[Str(A[1,1]),Str(A[1,2]),Str(A[2,2])];
lifts(M,K,ann,generator,divisors,places,roots,V)={
  my(Q=nfinit(x^2+M),two=idealprimedec(Q,2)[1],unit=idealhnf(Q,1));
  my(size=if(#generator,3,1), H=ann/size, step=lift(1/Mod(3,H)), T=vector(size,i,unit));
  my(tor=List());
  my(exps=vector(#places,i,if(places[i]==3,1,2*valuation(K,places[i]))));
  my(split=vector(#places,i,idealprimedec(Q,places[i])));
  my(plus=vector(#places,i,idealadd(Q,places[i],x-roots[i])));
  if(#generator,
    my(G=idealadd(Q,generator[1],x-generator[2]/2));
    if(redpow(Q,G,ann)!=unit,error("cyclic relation failed"));
    if(prod(j=1,#divisors,divisors[j]^valuation(ann,divisors[j]))!=ann,error("incomplete subgroup factors"));
    for(j=1,#divisors,
      my(W=redpow(Q,G,ann/divisors[j]), n=idealnorm(Q,W));
      if(!isprime(divisors[j]),error("subgroup factor is not prime"));
      if(n<=1 || n>=M || denominator(W)!=1 || content(W)!=1,error("order witness failed"));
      listput(tor,[divisors[j],hnfdata(W)]);
    );
    T[2]=redpow(Q,G,H);T[3]=redpow(Q,T[2],2);
    if(redpow(Q,T[2],3)!=unit || T[2]==unit || T[3]==unit,error("torsion check failed"));
  );
  print([apply(hnfdata,T),Vec(tor)]);
  for(i=1,#places,
    if(#split[i]!=2,error("support does not split"));
    if(idealhnf(Q,split[i][1])!=plus[i],split[i]=[split[i][2],split[i][1]]);
    if(idealhnf(Q,split[i][1])!=plus[i],error("wrong embedding"));
  );
  for(i=1,#V,
    my(bits=V[i][1],C=V[i][2],S=V[i][3],h=V[i][4],I0,A=idealhnf(Q,1));
    I0=idealadd(Q,h,C+S*x);
    if(idealnorm(Q,I0)!=h,error("root norm did not verify"));
    for(j=1,#places,A=idealmul(Q,A,idealpow(Q,split[j][1+bits[j]],exps[j])));
    if(idealmul(Q,A,idealpow(Q,I0,2))!=idealhnf(Q,C+S*x),error("square ideal identity failed"));
    my(J=redpow(Q,I0,H), obstruction=-1);
    for(j=1,#T,
      if(idealred(Q,idealmul(Q,J,idealinv(Q,T[j])))==unit,obstruction=j-1;break)
    );
    if(obstruction<0,error("orientation outside tested subgroup"));
    print([bits,obstruction]);
    if(obstruction,next);
    for(twist=0,1,
      my(I=if(twist,idealmul(Q,I0,two),I0),B0=redpow(Q,I,step));
      for(j=1,#T,
        my(B=idealred(Q,idealmul(Q,B0,T[j])),L,gen,R,lam,g);
        L=idealmul(Q,idealpow(Q,B,3),idealinv(Q,I));
        R=idealred(Q,[L,1]);
        if(idealnorm(Q,R[1])!=1,error("cubic inverse failed exact reduction"));
        gen=R[2];
        if(idealhnf(Q,gen)!=L,error("cubic ideal identity failed"));
        lam=lift(nfbasistoalg(Q,gen));
        g=lift(Mod((1+twist)*(C+S*x)*lam^2,x^2+M));
        if(idealhnf(Q,g)!=idealmul(Q,A,idealpow(Q,B,6)),error("sixth ideal identity failed"));
        print([bits,twist,j-1,hnfdata(I),hnfdata(B),coords(Q,gen),
               [Str(polcoef(g,0)),Str(polcoef(g,1))],Str(idealnorm(Q,B))]);
      );
    );
  );
};
"""


def lift_orientations(gp, M, K, places, roots, seeds, trial_order, generator=(), divisors=()):
    assert gcd(3, trial_order // (3 if generator else 1)) == 1
    values = [[list(item["orientation"]), *map(int, item["conic_point"])] for item in seeds]
    command = IDEALS + (f"\nlifts({M},{K},{trial_order},{list(generator)},"
                        f"{list(divisors)},{places},{roots},{values});quit(0);\n")
    output = iter(map(json.loads, pari(gp, command, stack=160_000_000, timeout=60).splitlines()))
    torsion, order_witnesses = next(output)
    records = []
    orientations = []
    for row in output:
        if len(row) == 2:
            bits, residue = row
            orientations.append({"orientation": bits, "projection_to_known_order_three": residue})
            continue
        bits, twist, index, ideal_i, ideal_b, lam, gamma, norm = row
        a, b = map(int, gamma)
        assert a*a + M*b*b == 3*K*K*int(norm)**6
        records.append({"orientation": bits, "twist": twist, "torsion_index": index, "square_root_ideal": ideal_i,
                        "cubic_root_ideal": ideal_b, "cubic_identity_generator": lam,
                        "sixth_generator": gamma, "cubic_root_norm": norm})
    assert [r["orientation"] for r in orientations] == [list(s["orientation"]) for s in seeds]
    assert [(r["orientation"], r["twist"], r["torsion_index"]) for r in records] == [
        (item["orientation"], t, i) for item in orientations if not item["projection_to_known_order_three"]
        for t in (0, 1) for i in range(len(torsion))
    ]
    return records, orientations, torsion, order_witnesses


def local_checks(lifts, real, M, K, kf, prime_limit):
    good = [(2, 32), (3, 81)]
    good.extend((p, p) for p in primerange(5, prime_limit+1) if M*K % p)
    good.extend((p, p**power) for p, power in ((5,3),(7,3),(13,2),(19,2),(31,2),(37,2))
                if p <= prime_limit and M*K % p)
    rows = []
    for r in lifts:
        bits = tuple(r["orientation"])
        label = (bits, (r["twist"], r["torsion_index"]))
        gamma = tuple(map(Fraction, r["sixth_generator"]))
        h = Fraction(r["cubic_root_norm"])
        rows.append(((label, gamma, h), {"orientation": bits, "ideal_root": label[1],
                                          "surviving_real_classes": list(range(len(real)))}))
    return refine(rows, real, M, K, sorted([M//2, *kf]), good)


def control(gp):
    M, K, P, h = 2550042074, 85, 1275021037, 82222
    support, kf = [3, 5, 17], {5: 1, 17: 1}
    roots, seeds = construct((1, 1, 343), M, K, support)
    lifts, _, _, _ = lift_orientations(gp, M, K, support, roots, seeds, h)
    real = sieve_sqrt3_multiprime_join(M, {P: 1}, K, kf)["survivors"]
    records, _, _ = local_checks(lifts, real, M, K, kf, 97)
    count = sum(len(record["survivors"]) for record in records)
    assert count
    return {"M": str(M), "K": K, "sextic_point": [1, 1, 7], "lifts": len(lifts), "signed_survivors": count}


def reflection_witness(gp, M, torsion):
    """Construct the ramified mirror cubic from a verified ideal of order three."""
    a, b, d = map(int, torsion)
    command = IDEALS + f"""
    Q=nfinit(x^2+{M});T=[{a},{b};0,{d}];W=idealpow(Q,T,3);
    R=idealred(Q,[W,1]);
    if(idealnorm(Q,R[1])!=1 || idealhnf(Q,R[2])!=W,error("principal cube failed"));
    u=R[2];F=x^3-3*{a*d}*x-2*u[1];
    print([coords(Q,u),polisirreducible(F),Str(nfdisc(F))]);quit(0);
    """
    coords, irreducible, disc = json.loads(pari(gp, command, timeout=30))
    x, y = map(int, coords)
    assert x*x + M*y*y == (a*d)**3 and irreducible == 1 and int(disc) == 108*M
    roots = sqrt_mod(-M, 9, all_roots=True)
    images = sorted((x + y*r) % 9 for r in roots)
    assert len(images) == 2 and all(gcd(v, 3) == 1 and v not in (1, 8) for v in images)
    return {"principal_cube_generator": coords, "unit_images_mod_9": images,
            "cubic_coefficients_descending": [str(n) for n in (1, 0, -3*a*d, -2*x)],
            "field_discriminant": disc}


def square_support(seeds, real, M, K, kf):
    """Retain support signatures with a square root, regardless of hidden 3-torsion."""
    primes = sorted([M//2, *kf])
    counts = Counter()
    survivors = []
    for seed in seeds:
        c, s, h = map(int, seed["conic_point"])
        possible = {(i, t, j) for i in range(len(real)) for t in (1, 2) for j in range(len(SIGNS))}
        for p in primes:
            keep = {(i, t, j) for i, t, j in possible
                    if at_support(real[i]["g"], (t*c,t*s), Fraction(t*h), M, K, p, SIGNS[j], 2)}
            counts[p] += len(possible) - len(keep)
            possible = keep
        survivors.append({"orientation": seed["orientation"], "survivors": sorted(possible)})
    assert len(seeds)*len(real)*2*len(SIGNS) == sum(counts.values()) + sum(
        len(r["survivors"]) for r in survivors
    )
    return {"excluded": {p: n for p, n in counts.items() if n}, "orientations": survivors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--prime-limit", type=int, default=997)
    parser.add_argument("--full", action="store_true", help="include every local pairing obstruction")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.prime_limit < 5:
        parser.error("use a prime bound of at least 5")
    positive = control(args.gp)
    seed_src = json.loads((DATA / "oriented_weighted_norm_seeds.json").read_text(encoding="utf-8"))
    seed = next(r for r in seed_src["rows"] if tuple(r["tag"]) == TAG)
    old_src = json.loads((DATA / "unobstructed_sqrt3_joins.json").read_text(encoding="utf-8"))
    target = next(r["target"] for r in old_src["unobstructed_joins"]
                  if (r["target"]["m"],r["target"]["n"]) == TAG)
    conics = json.loads((DATA / "weighted_join_conic_probes.json").read_text(encoding="utf-8"))
    anchor = next(r["conic_anchor"] for r in conics["rows"] if tuple(r["tag"]) == TAG)
    M, K = map(int, (seed["M"], seed["K"]))
    kf = {int(p): e for p, e in target["kfac"].items()}
    assert prod(p**e for p, e in kf.items()) == K and all(e <= 2 for e in kf.values())
    roots, seeds = construct(tuple(map(int, anchor)), M, K, seed["support_primes"])
    assert roots == seed["roots"] and seeds[:2] == [
        {**r, "orientation": tuple(r["orientation"])} for r in seed["representatives"]
    ]
    assert sha256(json.dumps(seeds, sort_keys=True, separators=(",", ":")).encode()).hexdigest() == (
        seed["representatives_sha256"]
    )
    lifts, orientations, torsion, order_witnesses = lift_orientations(
        args.gp, M, K, seed["support_primes"], roots, seeds, TRIAL_ORDER, TRIAL_GENERATOR, TRIAL_PRIMES)
    real = sieve_sqrt3_multiprime_join(M, {M//2: 1}, K, kf,
                                     tuple(p for p in primerange(5, 200) if p % 3 == 1))["survivors"]
    records, exclusions, checked = local_checks(lifts, real, M, K, kf, args.prime_limit)
    total = sum(len(r["survivors"]) for r in records)
    assert total + sum(exclusions.values()) == len(real)*len(lifts)*8
    reflection = reflection_witness(args.gp, M, torsion[1])
    square = square_support(seeds, real, M, K, kf)
    local_digest = sha256(json.dumps(records, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    result = {"tag": TAG, "M": str(M), "K": str(K), "discriminant": str(-4*M),
              "verified_cyclic_subgroup_order": str(TRIAL_ORDER),
              "full_three_primary_part_certified": False,
              "cyclic_subgroup_generator": list(map(str, TRIAL_GENERATOR)),
              "subgroup_order_witnesses": order_witnesses, "known_order_three_ideals": torsion,
              "orientation_classes": orientations, "positive_control": positive, "prime_limit": args.prime_limit,
              "real_classes": real, "verified_orientations": len(seeds), "verified_lifts": len(lifts),
              "signed_survivors": total, "exclusions": exclusions, "direct_small_prime_checks": checked,
              "reflection": reflection, "square_support_checks": square,
              "lifts": lifts, "local_checks_sha256": local_digest}
    if args.full:
        result["local_checks"] = records
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(TAG, len(real), len(lifts), total, exclusions, flush=True)


if __name__ == "__main__":
    main()
