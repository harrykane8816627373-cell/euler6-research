#!/usr/bin/env python3
"""Push the sole remaining 965:504 Cayley pairing (3, 42) to high odd-index bounds via C++17 OpenMP."""

import argparse
import hashlib
import json
import subprocess
from collections import Counter
from math import gcd, lcm
from pathlib import Path
from time import perf_counter

from sympy import primerange

from audit_moving_sixth_pairs import local_signature
from cayley_sixth_pairs import (
    coefficient_cycle,
    compatibility,
    family,
    reduction_cycle,
    unit_class,
    valuation_unit,
)
from refine_cayley_support import (
    DEEP_PRIMES,
    K,
    RAMIFIED_EXTRA_PRIMES,
    deep_period,
    direct_phase,
    division_polynomial_readout,
    finish_sparse_candidates,
    local_phase_match,
    phase_at_odd_multiple,
    residue_rows_at_19,
    sparse_window,
    torsion_phase,
)
from verify_k3_exact import checked_factorization

DATA = Path(__file__).with_name("data")
RAMIFIED_4621_MIN = 1167 * 4621 * 4621  # 24,919,701,387


def build_base_left_residues(row1):
    """Exact residues mod L_base = lcm(6, 80, 2334) = 93360 from p=19, 673, 4621 (unit branch)."""
    # p = 19 forces 3 | i (odd => i == 3 mod 6).
    L673 = lcm(2, len(reduction_cycle(row1, 673)))
    t673 = (0, unit_class(673, K))
    ok673 = {i for i in range(1, L673, 2) if phase_at_odd_multiple(row1, 673, 3, i) == t673}

    L4621 = lcm(2, len(reduction_cycle(row1, 4621)))
    t4621 = (0, unit_class(4621, K))
    assert torsion_phase(row1, 4621)[:2] == (1167, 2)
    # Note: i == 1167 mod 2334 only works if 4621^2 | (i // 1167), i.e., i >= RAMIFIED_4621_MIN.
    ok4621 = {i for i in range(1, L4621, 2) if i != 1167 and phase_at_odd_multiple(row1, 4621, 3, i) == t4621}

    L_base = lcm(6, L673, L4621)
    assert gcd(13, L_base) == 1
    res = [i for i in range(3, L_base, 6) if (i % L673) in ok673 and (i % L4621) in ok4621]
    return L_base, res


def build_allowed_ratio13(row1, row2):
    """Exact allowed residues of (i_u * j_u^{-1}) mod 13 from p=13 formal-group torsion phases."""
    j1, v1, u1 = torsion_phase(row1, 13)
    j2, v2, u2 = torsion_phase(row2, 13)
    assert j1 == 3 and j2 == 3 and v1 == 2 and v2 == 4
    # v_13(H1) = 2 + 2*e_i, v_13(H2) = 4 + 2*e_j, v_13(K) = 1 (odd), so e_i - e_j == 1 mod 3
    # and unit ratio u1 * i_u^2 vs u2 * j_u^2 must pass local_phase_match(13, (0, ...), (0, ...))!
    # Wait: both v_13(H1) and v_13(H2) are equal mod 6 (say both 4 mod 6 when e_i=1, e_j=0).
    allowed = []
    for r in range(1, 13):
        p_left = (4, unit_class(13, u1 * r * r))
        p_right = (4, unit_class(13, u2))
        if local_phase_match(13, p_left, p_right):
            allowed.append(r)
    assert allowed
    return allowed


def build_filters(row1, row2):
    """Build exact periodic C++ filter tables, conservatively retaining None (deep zeros)."""
    support = set(checked_factorization(K))
    deep_specs = ((5, 3), (29, 2), (31, 2), (37, 2), (41, 2), (43, 2), (53, 2), (61, 2), (101, 2), (109, 2), (137, 2), (157, 2), (241, 2))
    deep_primes_set = {p for p, _ in deep_specs}
    primes = sorted((set(primerange(5, 422)) | support) - {7, 13, 73, 673, 4621} - deep_primes_set)
    filters = []

    # 1) Higher-depth exact phase tables (using torsion_phase + Montgomery ladder mod p^depth)
    for p, depth in deep_specs:
        L1 = lcm(2, deep_period(row1, p, depth))
        L2 = lcm(2, deep_period(row2, p, depth))
        if L1 > 40000 or L2 > 40000:
            depth = 1
            L1 = lcm(2, deep_period(row1, p, 1))
            L2 = lcm(2, deep_period(row2, p, 1))
        raw1 = [phase_at_odd_multiple(row1, p, depth, i) if i % 2 else None for i in range(L1)]
        raw2 = [phase_at_odd_multiple(row2, p, depth, j) if j % 2 else None for j in range(L2)]
        vals1 = sorted({v for v in raw1 if v is not None}, key=str) + [None]
        vals2 = sorted({v for v in raw2 if v is not None}, key=str) + [None]
        idx1 = {v: k for k, v in enumerate(vals1)}
        idx2 = {v: k for k, v in enumerate(vals2)}
        seq1 = [idx1[v] for v in raw1]
        seq2 = [idx2[v] for v in raw2]
        compat = [1 if local_phase_match(p, a, b) else 0 for b in vals2 for a in vals1]
        odd1 = [raw1[i] for i in range(1, L1, 2)]
        odd2 = [raw2[j] for j in range(1, L2, 2)]
        cnt1 = {v: odd1.count(v) for v in vals1}
        cnt2 = {v: odd2.count(v) for v in vals2}
        ok_weight = sum(cnt1[a] * cnt2[b] for a in vals1 for b in vals2 if local_phase_match(p, a, b))
        density = ok_weight / (len(odd1) * len(odd2))
        if density < 1.0:
            filters.append((density, f"p={p}(d={depth})", L1, L2, len(vals1), len(vals2), seq1, seq2, compat))

    # 2) Coefficient-cycle tables for all remaining primes <= 421 and all prime factors of K (incl. 907, 5503!)
    for p in primes:
        a = coefficient_cycle(row1, p)
        b = coefficient_cycle(row2, p)
        L1, L2 = len(a), len(b)
        check = compatibility(row1, row2, K, p)
        vals1 = sorted(set(a))
        vals2 = sorted(set(b))
        idx1 = {v: k for k, v in enumerate(vals1)}
        idx2 = {v: k for k, v in enumerate(vals2)}
        seq1 = [idx1[v] for v in a]
        seq2 = [idx2[v] for v in b]
        compat = [1 if check(av, bv) else 0 for bv in vals2 for av in vals1]
        odd_a = [a[i % L1] for i in range(1, lcm(2, L1), 2)]
        odd_b = [b[j % L2] for j in range(1, lcm(2, L2), 2)]
        cnt1 = {v: odd_a.count(v) for v in vals1}
        cnt2 = {v: odd_b.count(v) for v in vals2}
        ok_weight = sum(cnt1[av] * cnt2[bv] for av in vals1 for bv in vals2 if check(av, bv))
        density = ok_weight / (len(odd_a) * len(odd_b))
        if density < 1.0:
            filters.append((density, f"p={p}(d=1)", L1, L2, len(vals1), len(vals2), seq1, seq2, compat))

    filters.sort(key=lambda item: item[0])
    return filters


def run_cpp_window(exe, bound, row1, row2, L_base, base_res, allowed_r13, filters):
    assert bound < RAMIFIED_4621_MIN, "Bound enters the 1167*4621^2 ramified branch; handle explicitly!"
    step = 3 * 73 * 73
    phase73 = (0, unit_class(73, K))
    rights = []
    for j in range(step, bound + 1, 2 * step):
        if phase_at_odd_multiple(row2, 73, 3, j) == phase73:
            ej, ju = valuation_unit(j, 13)
            rights.append((j, ej, ju % 13))

    lines = [
        f"{bound} {L_base} {len(base_res)}",
        " ".join(map(str, base_res)),
        str(len(allowed_r13)),
        " ".join(map(str, allowed_r13)),
        str(len(rights)),
    ]
    for j, ej, ju in rights:
        lines.append(f"{j} {ej} {ju}")
    lines.append(str(len(filters)))
    for _, _, L1, L2, nv1, nv2, seq1, seq2, compat in filters:
        lines.append(f"{L1} {L2} {nv1} {nv2}")
        lines.append(" ".join(map(str, seq1)))
        lines.append(" ".join(map(str, seq2)))
        lines.append(" ".join(map(str, compat)))

    payload = "\n".join(lines) + "\n"
    proc = subprocess.run([str(exe)], input=payload, text=True, capture_output=True, check=True)

    pairs = []
    stats = {}
    for line in proc.stdout.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "STATS":
            stats = {
                "right_indices_after_73": int(parts[1]),
                "pairs_after_base_and_13": int(parts[2]),
                "pairs_after_cpp_filters": int(parts[3]),
            }
        elif parts[0] == "PAIR":
            pairs.append([int(parts[1]), int(parts[2])])

    # Apply DEEP_PRIMES depth-3 exact verification on all C++ survivors
    after_deep = []
    for i_val, j_val in pairs:
        if all(
            local_phase_match(
                p,
                phase_at_odd_multiple(row1, p, 3, i_val),
                phase_at_odd_multiple(row2, p, 3, j_val),
            )
            for p in DEEP_PRIMES
        ):
            after_deep.append([i_val, j_val])
    stats["pairs_after_deep_primes"] = len(after_deep)
    return stats, after_deep


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--bound", type=int, default=300_000_000)
    parser.add_argument("--finish-primes", type=int, default=100_000)
    parser.add_argument("--out", type=Path, default=DATA / "cayley_3_42_extended.json")
    args = parser.parse_args()

    t0 = perf_counter()
    row1, row2 = family(3), family(42)
    assert residue_rows_at_19(row1, row2) == [0]
    L_base, base_res = build_base_left_residues(row1)
    allowed_r13 = build_allowed_ratio13(row1, row2)
    filters = build_filters(row1, row2)
    print(
        f"Built L_base={L_base} ({len(base_res)} residues), allowed_r13={allowed_r13}, "
        f"{len(filters)} C++ periodic filters in {perf_counter()-t0:.2f}s",
        flush=True,
    )

    # 1. Exact cross-check against refine_cayley_support.sparse_window(3_000_000, 3)!
    # Notice our C++ filters ALSO include p=5(d=3) (which already kills 5-adic failures among the 9),
    # so every pair in our C++ output at bound=3_000_000 MUST be a subset of the 9 old pairs,
    # and every pair dropped from the 9 MUST fail p=5(d=3)!
    old_3m = sparse_window(3_000_000, 3)
    stats_3m, surv_3m = run_cpp_window(args.exe, 3_000_000, row1, row2, L_base, base_res, allowed_r13, filters)
    assert stats_3m["right_indices_after_73"] == old_3m["right_indices_after_73"]
    old_set = {tuple(x) for x in old_3m["surviving_index_pairs"]}
    new_set = {tuple(x) for x in surv_3m}
    assert new_set.issubset(old_set), f"Unexpected pair outside old_3m: {new_set - old_set}"
    for i_val, j_val in old_set - new_set:
        # Verify the dropped pair genuinely fails one of the added exact filters!
        failed_p = next(
            (
                p
                for p in (5, 29, 31, 37, 41, 43, 61, 101, 241, *primerange(101, 422))
                if p not in (7, 13, 73, 673, 4621)
                and not local_phase_match(
                    int(p),
                    phase_at_odd_multiple(row1, int(p), 3 if p == 5 else 2, i_val),
                    phase_at_odd_multiple(row2, int(p), 3 if p == 5 else 2, j_val),
                )
            ),
            None,
        )
        assert failed_p is not None, f"Unexplained drop of {(i_val, j_val)}"
    print(
        f"3M cross-check PASSED: old={len(old_set)} pairs, after expanded filters={len(new_set)} pairs "
        f"(all {len(old_set - new_set)} dropped pairs independently verified obstructed)!",
        flush=True,
    )

    # 2. Run extended window up to args.bound!
    t1 = perf_counter()
    stats_ext, surv_ext = run_cpp_window(args.exe, args.bound, row1, row2, L_base, base_res, allowed_r13, filters)
    dt_cpp = perf_counter() - t1
    print(
        f"Extended window B={args.bound:,} finished in {dt_cpp:.2f}s: {stats_ext}",
        flush=True,
    )

    # 3. Finish all surviving pairs with exact direct_phase + independent division polynomial readout!
    t2 = perf_counter()
    finishing = finish_sparse_candidates(surv_ext, args.finish_primes, 3)
    dt_fin = perf_counter() - t2
    print(
        f"Finishing {len(surv_ext)} survivors (prime_cap={args.finish_primes}) in {dt_fin:.2f}s: "
        f"undecided={finishing['undecided']}",
        flush=True,
    )

    prime_hist = Counter(
        row["first_obstruction"]["prime"] if row["first_obstruction"] else None
        for row in finishing["pairs"]
    )
    digest = hashlib.sha256()
    for row in finishing["pairs"]:
        p_obs = row["first_obstruction"]["prime"] if row["first_obstruction"] else 0
        digest.update(f"{row['indices'][0]},{row['indices'][1]},{p_obs}\n".encode("ascii"))
    max_prime_row = max(
        finishing["pairs"],
        key=lambda r: r["first_obstruction"]["prime"] if r["first_obstruction"] else -1,
        default=None,
    )

    report = {
        "ratio": [965, 504],
        "seeds": [3, 42],
        "L_base": L_base,
        "base_residue_count": len(base_res),
        "ramified_4621_threshold": RAMIFIED_4621_MIN,
        "allowed_ratio_mod_13": allowed_r13,
        "filter_names": [f[1] for f in filters],
        "cross_check_3m": {
            "old_sparse_survivors": len(old_set),
            "cpp_survivors_with_expanded_filters": len(new_set),
            "dropped_verified": sorted(list(x) for x in (old_set - new_set)),
            "retained": sorted(list(x) for x in new_set),
        },
        "extended_window": {
            "maximum_odd_index": args.bound,
            "cpp_seconds": round(dt_cpp, 3),
            **stats_ext,
            "lexicographic_first": surv_ext[0] if surv_ext else None,
            "lexicographic_last": surv_ext[-1] if surv_ext else None,
        },
        "finishing_summary": {
            "prime_cap": args.finish_primes,
            "precision": 3,
            "finishing_seconds": round(dt_fin, 3),
            "total_finished": len(finishing["pairs"]),
            "undecided": finishing["undecided"],
            "witness_sha256": digest.hexdigest(),
            "max_witness_prime_record": max_prime_row,
            "witness_prime_counts": {str(k): v for k, v in sorted(prime_hist.items(), key=lambda kv: (-kv[1], kv[0] or 0))},
            "sample_first_10": finishing["pairs"][:10],
            "sample_last_5": finishing["pairs"][-5:] if len(finishing["pairs"]) > 10 else [],
            "undecided_records": [r for r in finishing["pairs"] if r["first_obstruction"] is None],
        },
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote compact certificate ({args.out.stat().st_size} bytes) -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
