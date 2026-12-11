"""Turn selected two-cover masks into conic pencils of two squares and one cube."""

import argparse
import json
import subprocess
from fractions import Fraction
from math import lcm
from pathlib import Path

from sympy import Poly, primerange, symbols

from audit_elliptic_residuals import pari
from audit_single_cube_seeds import cube_root
from audit_surviving_large_two_cover import place_forms, place_test, test_coordinate
from probe_weighted_join_conics import genuine_solution
from search_conic_pencil import square_root
from search_joint_reciprocal_cover import homogeneous, search


PROGRAM = r"""
textvec(v)=apply(c->Str(c),v);
pencil(M,K,F,H,rev) = {
    my(T=Mod(y,y^3+M), D=Mod(1,y^3+M), choices=List(),
       Q=vector(3,k,matrix(3,3,i,j,0)), A, V, Z, B, U, E, L,
       rho=if(rev,-3*T^2,3*T), index=if(rev,2,3), den=if(rev,M,1), C0, C1);
    for(i=1,#F,
      my(W=H[i]-rho*F[i], C=factor(W), u=0, value=0, R);
      if(sum(j=1,matsize(C)[1],C[j,2]%2),error("Kummer polynomial not square times a constant"));
      while(value==0,value=subst(W,x,u);if(value==0,u++));
      R=prod(j=1,matsize(C)[1],C[j,1]^(C[j,2]/2));
      if(W!=value*(R/subst(R,x,u))^2,error("bad square identity"));
      listput(choices,[u,textvec(vector(3,j,polcoef(lift(value),j-1,y)))]);
      D*=value;
    );
    E=sqrtint(numerator(norm(D)));L=sqrtint(denominator(norm(D)));
    if((E/L)^2!=norm(D),error("Kummer norm not a square"));
    for(k=1,3, Q[k]=matrix(3,3,i,j,polcoef(lift(D*T^(i+j-2)),k-1,y)));
    print([Vec(choices),textvec(vector(3,j,polcoef(lift(D),j-1,y))),Str(E/L),
           vector(3,k,vector(3,i,textvec(Vec(Q[k][i,]))))]);
    A=Q[index]*denominator(Q[index]);
    if(!matdet(A),error("singular Kummer conic"));
    V=qfsolve(A);
    if(type(V)=="t_INT",print(V);return());
    if(V~*A*V!=0,error("bad conic anchor"));
    Z=qfparam(A,V);
    B=Z*[x^2,x,1]~;
    U=D*(B[1]+B[2]*T+B[3]*T^2)^2;
    if(polcoef(lift(U),index-1,y)!=0,error("bad conic parameterization"));
    if(rev,C0=polcoef(lift(U),2,y)/3;C1=polcoef(lift(U),0,y)/(3*M),
           C0=polcoef(lift(U),0,y)/3;C1=-polcoef(lift(U),1,y)/3);
    print([textvec(Vec(V)),vector(3,i,textvec(Vec(Z[i,]))),
           apply(P->textvec(Vec(P)),[C0,C1,(E/L)*polresultant(y^3+M,B[1]+B[2]*y+B[3]*y^2,y)/(9*K*den)])]);
};
"""


def gp_polys(rows):
    return "[" + ",".join("Pol([" + ",".join(str(Fraction(v)) for v in poly) + "])" for poly in rows) + "]"


def padded_forms(forms):
    result = []
    for row, degree, power in zip(forms, (4, 4, 6), (2, 2, 3), strict=True):
        values = [Fraction(0)] * (degree + 1 - len(row)) + list(map(Fraction, row))
        assert len(values) == degree + 1
        denom = lcm(*(v.denominator for v in values))
        result.append((tuple(int(v * denom) for v in values), denom, power))
    return result


def check_exclusion(forms, p, exponent):
    """Independently exhaust primitive projective directions for compact local certificates."""
    modulus = p**exponent
    if modulus > 200_000:
        return False
    tables = []
    for terms, den, shift, power, precision in place_forms(forms, p):
        ring = p**precision
        powers = {pow(v, power, ring) for v in range(ring) if v % p}
        tables.append((terms, den, shift, power, precision, ring, powers))
    for chart, stop, step in ((0, modulus, 1), (1, modulus, p)):
        for t in range(0, stop, step):
            u, v = (1, t) if chart else (t, 1)
            for terms, den, shift, power, precision, ring, powers in tables:
                value = homogeneous(terms, u, v) % modulus
                if value == 0:
                    continue
                level = 0
                while value % p == 0:
                    value //= p
                    level += 1
                if (level + shift) % power:
                    break
                if exponent - level >= precision and value * pow(den, -1, ring) % ring not in powers:
                    break
            else:
                raise AssertionError("a primitive direction survived the independent local check")
    return True


def exact_search(seed, forms, limit, height, budget):
    tables = []
    for p in primerange(5, limit + 1):
        local = place_forms(forms, p)
        allowed = [i for i in range(p + 1) if test_coordinate(
            local, 1 if i == p else i, 0 if i == p else 1, p, 1)[0]]
        tables.append((p, allowed))
    poly, denom, _ = forms[0]
    report = search(([denom * v for v in poly], [], []), tables, height, budget)
    report["counterexamples"] = []
    for u, v, scaled_c in report.get("quartic_points", []):
        c = Fraction(scaled_c, denom)
        s = square_root(Fraction(homogeneous(forms[1][0], u, v), forms[1][1]))
        z = cube_root(abs(Fraction(homogeneous(forms[2][0], u, v), forms[2][1])))
        if s and z:
            report["counterexamples"].append(genuine_solution(seed, c / z, s / z))
    return report


def construct(gp, seed, direct, mask, prime_limit, height, budget):
    assert direct["chart"] == 1 and direct["scale"] == 1
    reverse = direct["direction"] == "reciprocal"
    M, K = int(seed["seed"]["M"]), int(seed["target"]["K"])
    assert direct["B"] == 27 * M**(1 + reverse)
    basis = [b for i, b in enumerate(direct["basis"]) if mask & (1 << i)]
    F, H = (gp_polys([b[i] for b in basis]) for i in (0, 1))
    code = f"setrand(1);\n{PROGRAM}\npencil({M},{K},{F},{H},{int(reverse)});quit(0);\n"
    try:
        definition, out = map(json.loads, pari(gp, code, stack=700_000_000, timeout=30).splitlines())
    except subprocess.TimeoutExpired:
        return {"mask": mask, "status": "pari_timeout"}
    except (ArithmeticError, subprocess.CalledProcessError) as error:
        return {"mask": mask, "status": "pari_error", "error": " ".join(str(error).split())[:500]}
    choices, delta, norm_root, quadrics = definition
    record = {"mask": mask, "evaluations": choices, "delta": delta,
              "norm_square_root": norm_root, "quadrics": quadrics}
    if isinstance(out, int):
        return {**record, "status": "excluded_by_conic", "quadratic_form_obstruction": out}
    anchor, pencil, coefficients = out
    x = symbols('x')
    A, B, C = (Poly.from_list([Fraction(v) for v in poly], x) for poly in coefficients)
    assert (A**3 + M * B**3 - 3 * K * K * C**2).is_zero
    forms = padded_forms(coefficients)
    primes = sorted(set(primerange(2, 54)) | {
        int(p) for factors in (seed["seed"]["fac"], seed["target"]["kfac"])
        for p in factors if int(p) <= prime_limit})
    local = {p: place_test(forms, p, 7, 150000) for p in primes}
    record.update(conic_anchor=anchor, conic_parameterization=pencil, forms=coefficients, local=local)
    excluded = {p: result["modulus_exponent"] for p, result in local.items() if result["status"] == "excluded"}
    if excluded:
        record["independent_local_checks"] = [p for p, exponent in excluded.items()
                                              if check_exclusion(forms, p, exponent)]
        return {**record, "status": "excluded_by_local_pencil"}
    result = exact_search(seed, forms, prime_limit, height, budget)
    if "local_obstruction" in result:
        status = "excluded_by_local_pencil"
    elif result["counterexamples"]:
        status = "counterexample"
    else:
        status = "bounded_no_hit"
    return {**record, "status": status, "search": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--seeds", type=Path, required=True)
    parser.add_argument("--covers", type=Path, required=True)
    parser.add_argument("--tag", type=int, nargs=2, required=True)
    parser.add_argument("--direction", choices=("direct", "reciprocal"), default="direct")
    parser.add_argument("--prime-limit", type=int, default=239)
    parser.add_argument("--height", type=int, default=100000000)
    parser.add_argument("--budget", type=int, default=300000)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if min(args.height, args.budget, args.prime_limit) <= 0:
        parser.error("use positive bounds")
    seed = next(r for r in json.loads(args.seeds.read_text(encoding="utf-8"))["new_joins"]
                if [r["target"][k] for k in ("m", "n")] == args.tag)
    row = next(r for r in json.loads(args.covers.read_text(encoding="utf-8"))["rows"]
               if r["tag"] == args.tag)
    cover = next(q for q in row["two_covers"]["quotients"]
                 if q["chart"] == 1 and q["direction"] == args.direction and q["status"] == "sieved")
    masks = set(cover["surviving_classes"])
    for pair in row["two_covers"].get("joint") or []:
        if [1, args.direction] in pair["charts"]:
            j = pair["charts"].index([1, args.direction])
            masks.intersection_update(t[j] for t in pair["surviving_pairs"])
    rows = []
    for mask in sorted(masks):
        report = construct(args.gp, seed, cover, mask, args.prime_limit, args.height, args.budget)
        rows.append(report)
        print(mask, report["status"], report.get("error", ""), flush=True)
    args.out.write_text(json.dumps({"tag": args.tag, "direction": args.direction, "prime_limit": args.prime_limit,
                                   "height_cap": args.height, "budget": args.budget,
                                   "rows": rows}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
