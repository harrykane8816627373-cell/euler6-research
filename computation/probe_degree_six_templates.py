#!/usr/bin/env python3
"""Probe custom rational degree-six multisection templates using exact arithmetic."""

import argparse
import json
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from subprocess import CalledProcessError, TimeoutExpired
from time import perf_counter

from audit_elliptic_residuals import pari
from search_elliptic_quadruples import certify_candidate


LIBRARY = Path(__file__).with_name("search_lambda_degree_six.gp")
STATUSES = {
    -3: "excluded_cubic_endpoints", -2: "invalid_template", -1: "excluded_modular",
    0: "excluded_number_field", 1: "excluded_norm_lift", 2: "integer_counterexample",
}


def coefficients(values, label, max_degree):
    if not isinstance(values, list) or not 1 <= len(values) <= max_degree+1:
        raise ValueError(f"{label} must list at most {max_degree+1} coefficients, constant term first")
    if any(type(v) not in (str, int) for v in values):
        raise ValueError(f"{label} coefficients must be integers or rational strings")
    numbers = [Fraction(v) for v in values]
    if not any(numbers):
        raise ValueError(f"{label} must be nonzero")
    return numbers


def read_templates(path):
    entries = json.loads(path.read_text(encoding="utf-8-sig"))
    fields = {"name", "numerator", "denominator", "numerator_cube", "denominator_cube"}
    if not isinstance(entries, list) or not entries:
        raise ValueError("the input must be a nonempty JSON array")
    templates = []
    for index, entry in enumerate(entries, start=1):
        if not isinstance(entry, dict) or not {"numerator", "denominator"} <= entry.keys() <= fields:
            raise ValueError(f"template {index} must supply numerator and denominator with supported fields only")
        name = entry.get("name", str(index))
        if not isinstance(name, str) or not name.strip():
            raise ValueError(f"template {index} needs a nonempty name")
        p, q = (coefficients(entry[key], f"{name}.{key}", 6) for key in ("numerator", "denominator"))
        denominator = lcm(*(v.denominator for v in p+q))
        p, q = [v*denominator for v in p], [v*denominator for v in q]
        roots = [coefficients(entry[key], f"{name}.{key}", 2) if entry.get(key) is not None else None
                 for key in ("numerator_cube", "denominator_cube")]
        templates.append((name, p, q, *roots))
    return templates


def gp_polynomial(values):
    if values is None:
        return "0"
    return "+".join(f"({value})*x^{degree}" for degree, value in enumerate(values) if value)


def probe(gp, setup, template, timeout):
    name, p, q, p0, q0 = template
    parts = (p, q, p0, q0)
    row = {"name": name, **{key: [str(v) for v in part] if part is not None else None
                          for key, part in zip(("numerator", "denominator", "numerator_cube", "denominator_cube"), parts)}}
    params = ",".join(map(gp_polynomial, parts))
    start = perf_counter()
    try:
        result = pari(gp, setup+f"\niferr(print(probe({params},checks)),e,print(e);quit(1));quit(0);\n",
                      stack=128000000, timeout=timeout)
        code, prime, factor, witness = json.loads(result)
        row["status"] = STATUSES[code]
        if code == -1:
            row.update(prime=prime, quartic=factor)
        if code == 2:
            a, b, c, d, e, f = map(Fraction, witness)
            row["primitive_solution"] = certify_candidate((f, a, b, c), (d, e))
    except TimeoutExpired:
        row["status"] = "timeout"
    except CalledProcessError as error:
        row.update(status="error", detail=(error.stderr or error.stdout or str(error)).strip())
    except (OSError, ArithmeticError, ValueError, KeyError) as error:
        row.update(status="error", detail=str(error))
    row["seconds"] = round(perf_counter()-start, 4)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("templates", type=Path)
    parser.add_argument("--ratio", type=int, nargs=2, required=True, metavar=("I", "J"))
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--max-prime", type=int, default=101)
    parser.add_argument("--skip-modular", action="store_true")
    parser.add_argument("--timeout", type=float, default=30, help="seconds per template")
    parser.add_argument("--report", type=Path, help="save the report as JSON as well as printing it")
    args = parser.parse_args()
    i, j = args.ratio
    if not (i > j > 0 and gcd(i, j) == 1):
        parser.error("--ratio must satisfy I > J > 0 and gcd(I,J) = 1")
    if args.max_prime < 5 or not (0 < args.timeout < float("inf")):
        parser.error("--max-prime must be at least 5 and --timeout must be finite and positive")
    try:
        templates = read_templates(args.templates)
    except (OSError, ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    primes = "[]" if args.skip_modular else f"degree_one_primes({args.max_prime})"
    setup = ("lambda_degree_six_library=1;\n"+LIBRARY.read_text(encoding="utf-8")+
             f"\nconfigure_ratio({i},{j});checks={primes};\n")
    rows = [probe(args.gp, setup, t, args.timeout) for t in templates]
    report = {"schema_version": 1, "linked_ratio": args.ratio,
              "modular_prime_bound": None if args.skip_modular else args.max_prime, "templates": rows}
    output = json.dumps(report, ensure_ascii=False, indent=2)+"\n"
    print(output, end="")
    if args.report:
        args.report.write_text(output, encoding="utf-8")
    return int(any(r["status"] in ("invalid_template", "timeout", "error") for r in rows))


if __name__ == "__main__":
    raise SystemExit(main())
