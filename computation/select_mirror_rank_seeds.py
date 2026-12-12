"""Select repeatable sixth-pair seeds using real mirror rank and a certified modulo-27 image."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from certify_open_weighted_joins import gp_lines
from screen_weighted_mirror import class_space, mirror_mod27
from search_compact_sqrt3_joins import collect_compact_seeds


def possible_ranks(gp, seeds, workers):
    groups = [seeds[i : i + 100] for i in range(0, len(seeds), 100)]

    def run(group):
        values = [s["M"] for s in group]
        code = f"foreach({values},M,my(B=quadclassunit(12*M));print([M,sum(i=1,#B[2],B[2][i]%3==0)]));"
        return gp_lines(gp, code)

    with ThreadPoolExecutor(workers) as pool:
        lines = [r for batch in pool.map(run, groups) for r in batch]
    assert len(lines) == len(seeds)
    return {M: rank for M, rank in lines}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gp", required=True)
    p.add_argument("--euler-exe", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--audit-out", required=True, type=Path)
    p.add_argument("--sample", type=int, default=350)
    p.add_argument("--keep", type=int, default=18)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    seeds = [row for row in collect_compact_seeds(450, 26) if all(e == 1 for e in row["fac"].values())][
        : args.sample
    ]
    ranks = possible_ranks(args.gp, seeds, args.workers)
    chosen = sorted((r for r in seeds if ranks[r["M"]]), key=lambda r: (-ranks[r["M"]], r["M"]))[
        : args.keep
    ]
    print(
        "selected by candidate real rank",
        len(chosen),
        [(r["M"], ranks[r["M"]]) for r in chosen],
        flush=True,
    )

    def certify(row):
        M = row["M"]
        try:
            return class_space(args.gp, args.euler_exe, M)
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ArithmeticError) as e:
            return {"status": "certificate_unavailable", "detail": " ".join(str(e).split())[:250]}

    selected = []
    fields = {}
    with ThreadPoolExecutor(args.workers) as pool:
        for row, space in zip(chosen, pool.map(certify, chosen), strict=True):
            M = row["M"]
            fields[M] = space
            if space["status"] == "certified" and any(
                mirror_mod27(M, k, space["virtual_units"])["remaining"] for k in range(1, 27) if k % 3
            ):
                selected.append({"seed": row})
            print(M, space["status"], M in {r["seed"]["M"] for r in selected}, flush=True)
    parameters = {
        "seed_sample": len(seeds),
        "rank_candidates": sum(r > 0 for r in ranks.values()),
        "selected_for_certification": len(chosen),
        "selected_for_generation": len(selected),
    }
    args.out.write_text(
        json.dumps({"parameters": parameters, "new_joins": selected}, indent=2) + "\n", encoding="utf-8"
    )
    args.audit_out.write_text(
        json.dumps({"parameters": parameters, "mirror_fields": fields}, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
