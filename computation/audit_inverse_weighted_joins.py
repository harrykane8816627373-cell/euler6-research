"""Frontload certified reflection and elliptic two-cover filters on new weighted joins."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
from math import gcd, prod
from operator import xor
from pathlib import Path

from sympy import primerange

from audit_elliptic_residuals import pari
from audit_imaginary_weighted_joins import imaginary_anchors
from audit_large_join_elliptic_quotients import model
from audit_weighted_join_support import refine, SIGNS
from probe_weighted_join_conics import genuine_solution, inverse, point_window, projections
from sieve_large_join_two_cover_labels import cover_basis, local_cover_samples, sieve, verify_basis
from sieve_rank_three_two_covers import finite_labels
from sieve_surviving_join_pair import possible_pairs


CLASS_PROGRAM = r"""
classdata(D,S) = {
  my(B=bnfinit(x^2-D,1), I=vector(#S), V=vector(#S));
  for(i=1,#S,my(P=idealprimedec(B,S[i]));
    if(#P!=2,error("support prime is not split"));
    I[i]=P[1];V[i]=Vec(bnfisprincipal(B,I[i],0));
  );
  print([B.cyc,V,vector(#I,i,idealhnf(B,I[i])[1,2])]);
  print(bnfcertify(B));
};
"""

CHARTS = ((0, "direct"), (0, "reciprocal"), (1, "direct"), (1, "reciprocal"),
          (2, "direct"), (2, "reciprocal"))


def gp_job(gp, code, stack, timeout):
    try:
        return {"status": "complete", "stdout": pari(gp, code, stack=stack, timeout=timeout)}
    except subprocess.TimeoutExpired as error:
        output = error.stdout or ""
        if isinstance(output, bytes):
            output = output.decode("utf-8", errors="replace")
        return {"status": "timeout", "stdout": output}
    except (ArithmeticError, subprocess.CalledProcessError):
        return {"status": "pari_error", "stdout": ""}


def parse_job(report):
    output = report.pop("stdout")
    if report["status"] == "timeout":
        output = output.rpartition("\n")[0]
    return [json.loads(line) for line in output.splitlines() if line.strip()]


def mirror_group(gp, M, timeout):
    code = ("default(factor_proven,1);setrand(1);"
            f"B=bnfinit(x^2-{3*M},1);print(B.cyc);print(bnfcertify(B,1));quit(0);\n")
    report = gp_job(gp, code, 600_000_000, timeout)
    data = parse_job(report)
    if data:
        report["candidate_invariants"] = data[0]
    if len(data) == 2 and data[1] == 1:
        upper = sum(d % 3 == 0 for d in data[0])
        report.update(status="certified_quotient", mirror_three_rank_upper=upper,
                      imaginary_three_rank_upper=upper + 1)
    return report


def ideal_orientations(gp, M, factors, timeout):
    primes = [3, *sorted(factors)]
    orders = [1, *(2 * factors[p] for p in primes[1:])]
    code = ("default(factor_proven,1);setrand(1);\n" + CLASS_PROGRAM
            + f"\nclassdata({-M},{primes});quit(0);\n")
    report = gp_job(gp, code, 600_000_000, timeout)
    data = parse_job(report)
    if not data:
        return report
    invariants, vectors, prime_offsets = data[0]
    assert len(vectors) == len(primes) == len(prime_offsets)
    # The second HNF column is (offset,1) in the integral basis (1,sqrt(-M)).
    roots = [(-int(a)) % p for a, p in zip(prime_offsets, primes, strict=True)]
    assert all((r*r + M) % p == 0 for p, r in zip(primes, roots, strict=True))
    assert all(len(v) == len(invariants) for v in vectors)
    certified = len(data) == 2 and data[1] == 1
    status = "uncertified" if report["status"] == "complete" else report["status"]
    report.update(status="certified" if certified else status,
                  candidate_invariants=invariants, primes=primes, roots=roots,
                  exponents=orders, candidate_prime_classes=vectors)
    if certified:
        report.update(three_rank=sum(d % 3 == 0 for d in invariants),
                      order_nine_exists=any(d % 9 == 0 for d in invariants))
    for degree in (2, 3, 6):
        surviving = []
        for tail in product((1, -1), repeat=len(primes) - 1):
            signs = (1, *tail)  # complex conjugation covers the opposite orientation
            if all(sum(s * e * v[j] for s, e, v in zip(signs, orders, vectors, strict=True))
                   % gcd(degree, d) == 0 for j, d in enumerate(invariants)):
                surviving.append(list(signs))
        report[f"candidate_orientations_in_{degree}Cl"] = surviving
    return report


def label_of(mask, samples):
    return reduce(xor, (a[-1] for j, a in enumerate(samples) if mask & (1 << j)), 0)


def weighted_points(M, K, p):
    sixths = {}
    for t in range(p):
        sixths.setdefault(pow(t, 6, p), []).append(t)
    R, unit = 3 * K * K, pow(M, -1, p)
    for z in range(p):
        for s in sixths.get((R * pow(z, 6, p) - 1) * unit % p, ()):
            yield 1, s, z
    for s in sixths.get(R * unit % p, ()):
        yield 0, s, 1


def projection_label(triple, quotient, label, M, K, p):
    chart = quotient["chart"] - 1
    numerator, denominator, other = ((0, 1, 2), (0, 2, 1), (1, 2, 0))[chart]
    if quotient["direction"] == "reciprocal":
        numerator, denominator = denominator, numerator
    u, v, w = (triple[i] for i in (numerator, denominator, other))
    if not v:
        assert u
        return 0
    a = quotient["a"]
    inv = pow(v * quotient["scale"] % p, -1, p)
    return label((a * pow(u * inv, 2, p) % p,
                  a * (3 * K, M, 1)[chart] * pow(w * inv, 3, p) % p))


def joint_image(M, K, p, pair, labels):
    return {tuple(projection_label(triple, q, label, M, K, p)
                  for q, label in zip(pair, labels, strict=True))
            for triple in weighted_points(M, K, p)}


def joint_sieve(M, K, pair, bases, limit):
    masks = set(product(*(q["surviving_classes"] for q in pair)))
    changes = []
    checked = 0
    for p in primerange(5, limit + 1):
        if M * K % p == 0:
            continue
        roots0, label0 = finite_labels(pair[0]["B"], p)
        roots1, label1 = finite_labels(pair[1]["B"], p)
        if not roots0 or not roots1:
            continue
        samples0 = local_cover_samples(bases[0], p, label0)
        samples1 = local_cover_samples(bases[1], p, label1)
        if samples0 is None or samples1 is None:
            continue
        checked += 1
        possible = joint_image(M, K, p, pair, (label0, label1))
        survivors = {(i, j) for i, j in masks
                     if (label_of(i, samples0), label_of(j, samples1)) in possible}
        if survivors != masks:
            changes.append({"p": p, "allowed_labels": sorted(possible),
                            "samples": [samples0, samples1], "remaining": sorted(survivors)})
        masks = survivors
        if not masks:
            break
    return {"charts": [[q["chart"], q["direction"]] for q in pair],
            "places": checked, "changes": changes, "surviving_pairs": sorted(masks)}


def covers(gp, row, limit, timeout, stack):
    M = int(row["seed"]["M"])
    K = int(row["target"]["K"])
    factors = {int(p): int(e) for p, e in row["target"]["kfac"].items()}
    primes = sorted({2, 3, *factors, *map(int, row["seed"]["fac"])})
    rows = []
    completed = []
    for index, direction in CHARTS:
        a, b, d, B = model(M, K, factors, index, direction)
        q = {"chart": index + 1, "direction": direction, "a": a, "b": b, "scale": d, "B": B}
        rows.append(q)
        try:
            basis = cover_basis(gp, B, primes, stack, timeout)
        except subprocess.TimeoutExpired:
            q["status"] = "timeout"
            continue
        except (ArithmeticError, subprocess.CalledProcessError) as error:
            q.update(status="pari_error", message=" ".join(str(error).split())[:400])
            continue
        limits, masks = sieve({"M": M, "K": K}, q, basis, limit)
        q.update(status="sieved", basis=[[[str(v) for v in poly] for poly in triple] for triple in basis],
                 changes=limits, surviving_classes=masks)
        if not masks:
            return {"status": "excluded_all_heights", "quotients": rows}
        completed.append((q, basis))
    return sieve_available_pairs(M, K, rows, completed, limit)


def sieve_available_pairs(M, K, rows, completed, limit):
    joint = []
    for a, b in combinations(completed, 2):
        pair, bases = zip(a, b, strict=True)
        result = joint_sieve(M, K, pair, bases, limit)
        joint.append(result)
        if not result["surviving_pairs"]:
            return {"status": "excluded_all_heights", "quotients": rows, "joint": joint}
    status = "survives_joint_two_cover" if joint else "incomplete"
    return {"status": status, "quotients": rows, "joint": joint}


def norm_support_certificate(gp, row, certified):
    M, K = int(row["seed"]["M"]), int(row["target"]["K"])
    mf = {int(p): e for p, e in row["seed"]["fac"].items()}
    kf = {int(p): e for p, e in row["target"]["kfac"].items()}
    inv, witnesses, primes, orientations, anchors = imaginary_anchors(gp, M, kf, mf)
    assert inv == certified["candidate_invariants"]
    real = row["sqrt3"]["survivors"]
    records = [(anchor, {"orientation": anchor[0][0], "ideal_root": anchor[0][1],
                         "surviving_real_classes": list(range(len(real)))}) for anchor in anchors]
    assert M % 8 == M % 9 == 2 and gcd(M, K) == 1
    good = [(2, 32), (3, 81), *((p, m) for p, m in ((7, 343), (13, 169)) if M * K % p),
            *((p, p) for p in primerange(5, 997) if M * K % p)]
    details, excluded, checks = refine(records, real, M, K, sorted(mf.keys() | kf.keys()), good)
    survivors = sum(len(r["survivors"]) for r in details)
    total = len(anchors) * len(real) * len(SIGNS)
    assert survivors + sum(excluded.values()) == total
    digest = sha256(json.dumps(details, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    return {"class_group": inv, "prime_support": primes, "orientations": orientations,
            "anchors": len(anchors), "reduced_order_witnesses": witnesses, "signed_pairs": total,
            "excluded_by_modulus": excluded, "surviving_signed_pairs": survivors,
            "direct_small_prime_checks": checks, "details_sha256": digest}

def exact_windows(gp, row, height):
    M, K = int(row["seed"]["M"]), int(row["target"]["K"])
    result = []
    for i, coef in enumerate(projections(M, K)):
        report = point_window(gp, coef, height)
        report["counterexamples"] = []
        for point in report.get("affine_points", []):
            check = inverse(M, K, *map(Fraction, point), i)
            if check:
                report["counterexamples"].append(genuine_solution(row, *check))
        result.append(report)
    return result


def cover_control(gp):
    M, K, point = 2550042074, 85, (1, 1, 7)
    c, s, z = point
    assert c**6 + M * s**6 == 3 * K * K * z**6
    row = {"seed": {"M": M, "fac": {1275021037: 1}}, "target": {"K": K, "kfac": {5: 1, 17: 1}}}
    result = covers(gp, row, 300, 30, 650_000_000)
    assert result["status"] == "survives_joint_two_cover"
    pair = [q for q in result["quotients"] if q["chart"] == 2]
    assert len(pair) == 2 and all(q["status"] == "sieved" for q in pair)
    for p in primerange(5, 120):
        if M * K % p:
            labels = tuple(finite_labels(q["B"], p)[1] for q in pair)
            assert joint_image(M, K, p, pair, labels) == possible_pairs(
                M, 3 * K * K, p, pair[0]["scale"], pair[1]["scale"], *labels)
    return {"M": M, "K": K, "positive_weighted_point": point,
            "paired_places": [{"charts": j["charts"], "places": j["places"],
                               "surviving_pairs": len(j["surviving_pairs"])} for j in result["joint"]]}


def replay_covers(row, prior, limit):
    M, K = int(row["seed"]["M"]), int(row["target"]["K"])
    factors = {int(p): e for p, e in row["target"]["kfac"].items()}
    quotients = prior["quotients"]
    completed = []
    for q in quotients:
        assert model(M, K, factors, q["chart"] - 1, q["direction"]) == tuple(
            q[k] for k in ("a", "b", "scale", "B"))
        if q["status"] != "sieved":
            continue
        basis = verify_basis(q["basis"], q["B"])
        changes, masks = sieve({"M": M, "K": K}, q, basis, limit)
        q.update(changes=changes, surviving_classes=masks)
        if not masks:
            return {"status": "excluded_all_heights", "quotients": quotients}
        completed.append((q, basis))
    return sieve_available_pairs(M, K, quotients, completed, limit)


def count_norm_support(gp, seed, prior, count_file):
    M = int(seed["seed"]["M"])
    exact = json.loads(count_file.read_text(encoding="utf-8-sig"))
    assert M == exact["M"]
    ideal = prior["imaginary"]
    assert prod(ideal["candidate_invariants"]) == exact["class_number"]
    norm_support = norm_support_certificate(gp, seed, ideal)
    # imaginary_anchors checks every generator order and independent p-torsion line.
    ideal.update(status="certified_by_reduced_forms", reduced_form_count=exact,
                 three_rank=sum(d % 3 == 0 for d in ideal["candidate_invariants"]),
                 order_nine_exists=any(d % 9 == 0 for d in ideal["candidate_invariants"]))
    prior["norm_support"] = norm_support
    if not norm_support["surviving_signed_pairs"]:
        prior["status"] = "excluded_all_heights"
    return prior


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp")
    parser.add_argument("--in", dest="source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tag", type=int, nargs=2)
    parser.add_argument("--prime-limit", type=int, default=2000)
    parser.add_argument("--class-timeout", type=float, default=45)
    parser.add_argument("--cover-timeout", type=float, default=42)
    parser.add_argument("--stack-mb", type=int, default=1300)
    parser.add_argument("--height", type=int, default=1000000)
    parser.add_argument("--workers", type=int, default=4)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--windows-only", action="store_true")
    modes.add_argument("--replay-covers", type=Path, help="replay and couple saved covering bases")
    parser.add_argument("--reduced-class-count", type=Path,
                        help="certified reduced-form count for a selected row in --replay-covers")
    parser.add_argument("--norm-support", action="store_true",
                        help="also reconstruct the exact norm anchors for certified imaginary groups")
    args = parser.parse_args()
    if min(args.prime_limit, args.class_timeout, args.cover_timeout, args.height, args.workers) <= 0 or args.stack_mb < 64:
        parser.error("invalid resource limits")
    if args.reduced_class_count and not (args.gp and args.replay_covers and args.tag):
        parser.error("--reduced-class-count requires --gp, --replay-covers and --tag")
    if not args.gp and not args.replay_covers:
        parser.error("--gp is required to compute new covers or rational points")
    joins = json.loads(args.source.read_text(encoding="utf-8"))["new_joins"]
    if args.tag is not None:
        joins = [row for row in joins if [row["target"]["m"], row["target"]["n"]] == args.tag]
    if not joins:
        parser.error("no joins selected")
    if args.replay_covers:
        saved = json.loads(args.replay_covers.read_text(encoding="utf-8"))
        by_tag = {tuple(row["tag"]): row for row in saved["rows"]}
        reports = []
        for row in joins:
            tag = row["target"]["m"], row["target"]["n"]
            if tag not in by_tag:
                continue
            old = by_tag[tag]
            if "two_covers" in old:
                report = replay_covers(row, old["two_covers"], args.prime_limit)
                old.update(status=report["status"], two_covers=report)
            if not old.get("norm_support", {}).get("surviving_signed_pairs", 1):
                old["status"] = "excluded_all_heights"
            if args.reduced_class_count:
                old = count_norm_support(args.gp, row, old, args.reduced_class_count)
            reports.append(old)
            print(tag, old["status"], flush=True)
        saved.update(rows=reports, replay_prime_limit=args.prime_limit)
        args.out.write_text(json.dumps(saved, indent=2) + "\n", encoding="utf-8")
        return
    if args.windows_only:
        with ThreadPoolExecutor(args.workers) as pool:
            results = pool.map(lambda row: exact_windows(args.gp, row, args.height), joins)
            rows = [{"tag": [row["target"]["m"], row["target"]["n"]], "charts": result}
                    for row, result in zip(joins, results, strict=True)]
        args.out.write_text(json.dumps({"height": args.height, "rows": rows}, indent=2) + "\n", encoding="utf-8")
        return
    control = cover_control(args.gp)
    mirror = {}
    rows = []
    settings = {"prime_limit": args.prime_limit, "class_timeout": args.class_timeout,
                "cover_timeout": args.cover_timeout, "stack_mb": args.stack_mb, "height": args.height}
    with ThreadPoolExecutor(args.workers) as pool:
        for row in joins:
            seed, target = row["seed"], row["target"]
            M, K = int(seed["M"]), int(target["K"])
            tag = [target["m"], target["n"]]
            factors = {int(p): int(e) for p, e in target["kfac"].items()}
            if M not in mirror:
                mirror[M] = pool.submit(mirror_group, args.gp, M, args.class_timeout)
            mirror_job = mirror[M]
            imaginary_job = pool.submit(ideal_orientations, args.gp, M, factors, args.class_timeout)
            rows.append((row, tag, mirror_job, imaginary_job))
        for row, tag, mirror_job, ideal_job in rows:
            real = mirror_job.result()
            ideal = ideal_job.result()
            if "imaginary_three_rank_upper" in real and "three_rank" in ideal:
                assert ideal["three_rank"] <= real["imaginary_three_rank_upper"]
            print(tag, "mirror", real["status"], "imaginary", ideal["status"],
                  "6Cl orientations", len(ideal.get("candidate_orientations_in_6Cl", [])), flush=True)
        tasks = []
        for row, tag, mirror_job, ideal_job in rows:
            ideal = ideal_job.result()
            coverage = None
            if ideal["status"] != "certified" or ideal["candidate_orientations_in_6Cl"]:
                coverage = pool.submit(covers, args.gp, row, args.prime_limit, args.cover_timeout,
                                       args.stack_mb * 1_000_000)
            tasks.append((row, tag, mirror_job.result(), ideal, coverage))
        reports = []
        for row, tag, real, ideal, coverage in tasks:
            entry = {"tag": tag, "mirror": real, "imaginary": ideal}
            if coverage is None:
                entry["status"] = "excluded_all_heights_by_ideal_class"
            else:
                entry["two_covers"] = coverage.result()
                entry["status"] = entry["two_covers"]["status"]
                if entry["status"] == "survives_joint_two_cover":
                    entry["exact_windows"] = exact_windows(args.gp, row, args.height)
            if args.norm_support and ideal["status"] == "certified" and ideal["candidate_orientations_in_6Cl"]:
                try:
                    entry["norm_support"] = norm_support_certificate(args.gp, row, ideal)
                except subprocess.TimeoutExpired:
                    entry["norm_support"] = {"status": "timeout"}
                except (ArithmeticError, subprocess.CalledProcessError):
                    entry["norm_support"] = {"status": "pari_error"}
                else:
                    if not entry["norm_support"]["surviving_signed_pairs"]:
                        entry["status"] = "excluded_all_heights"
            reports.append(entry)
            args.out.write_text(json.dumps({"settings": settings, "control": control, "rows": reports}, indent=2) + "\n", encoding="utf-8")
            print(tag, entry["status"], flush=True)


if __name__ == "__main__":
    main()
