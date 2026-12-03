"""Find true square and cube seeds on common fixed left coordinates."""
import argparse
import json
import subprocess
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt
from pathlib import Path

from sympy import integer_nthroot, primerange
from audit_exact_square_frontiers import integral_triple_obstructions
from audit_moving_sixth_pairs import local_at
from search_elliptic_quadruples import certify_candidate
from verify_four_residual import integral_local_obstructions
from verify_k3_exact import checked_factorization

DATA = Path(__file__).with_name("data")


def reduced(coords):
    g = gcd(*coords)
    return tuple(v // g for v in coords)


def verify_seed(row, power):
    f, *legs, aux = row
    if len(legs) != 4 or min(row) <= 0 or gcd(f, *legs) != 1:
        raise ValueError("seed has invalid coordinates")
    if f**6 != sum(x**6 for x in legs) + aux**power:
        raise ValueError("seed identity fails")
    root, exact = integer_nthroot(aux, 6 // power)
    if exact:
        return certify_candidate((f, *legs[:3]), (legs[3], int(root)))


def square_charts(executable, requests):
    lines = "".join(" ".join(map(str, row)) + "\n" for row in sorted(requests))
    out = subprocess.run([str(executable)], input=lines, text=True, capture_output=True, check=True)
    rows = set()
    for line in out.stdout.splitlines():
        f, *legs, w = map(int, line.split())
        if (f, legs[0], 0) not in requests and (f, *legs[:2]) not in requests:
            raise ValueError("unexpected search chart")
        row = (f, *sorted(legs), w)
        verify_seed(row, 2)
        rows.add(row)
    return sorted(rows)


def independent_control(executable):
    requests = {(f, a, b) for f in range(2, 21) for a in range(1, f)
                for b in (0, 1)}
    expected = set()
    for f in range(2, 21):
        for legs in combinations_with_replacement(range(1, f), 4):
            n = f**6 - sum(t**6 for t in legs)
            if n > 0 and gcd(f, *legs) == 1 and isqrt(n)**2 == n:
                expected.add((f, *legs, isqrt(n)))
    if expected != set(square_charts(executable, requests)):
        raise ArithmeticError("independent small square box mismatch")
    pinned = {(f, a, b) for f, a, b in requests if b}
    if set(square_charts(executable, pinned)) != {r for r in expected if 1 in r[1:-1]}:
        raise ArithmeticError("fixed second leg mismatch")


def projections(row, count):
    f, *legs, _ = row
    for kept in sorted(set(combinations(sorted(legs), count))):
        yield reduced((f, *kept))


def square_pool(cubes, one_height, two_height, executable):
    one = {p for row in cubes for p in projections(row, 1)
           if not (set(integral_local_obstructions(p[0]**6-p[1]**6)) - {13})}
    two = {p for row in cubes for p in projections(row, 2)}
    requests = {(f*k, a*k, 0) for f, a in one for k in range(1, one_height//f+1)}
    requests.update((f*k, a*k, b*k) for f, a, b in two for k in range(1, two_height//f+1))
    return sorted(one), sorted(two), len(requests), square_charts(executable, requests)


@cache
def factor(n):
    return checked_factorization(n)


def pair_shape(a, b):
    return reduced(tuple(sorted((a, b))))


def arms_at(row, ratio):
    f, *legs, _ = row
    for i, a in enumerate(legs):
        if reduced((f, a)) == ratio:
            remaining = legs[:i] + legs[i+1:]
            return {pair_shape(*p) for p in combinations(remaining, 2)}
    return set()


def first_bad(p, q, k):
    small = (2, 3, 7, 13, 19, 31, 37, 43, 61)
    for ell in small:
        if not local_at(ell, p, q, -k):
            return ell
    rest = sorted(set(factor(p)) | set(factor(q)) | set(factor(k)) | set(primerange(5,421)))
    return next((ell for ell in rest if ell not in small and not local_at(ell,p,q,-k)), None)


def joined_scales(p, q, k, conic, cubic):
    """A common normalized contribution reconstructs both scales without roots."""
    v, w = map(Fraction, conic)
    x, y = map(Fraction, cubic)
    if p*v*v+q*w*w != k or p*x**3+q*y**3 != k or min(v,w,x,y)<=0:
        raise ValueError("positive points on both quotient curves required")
    if v*v != x**3:
        return None
    assert w*w == y**3
    return v/x, w/y


def join_control():
    p,q = 1+2**6, 3**6+5**6
    a,b = Fraction(7,11), Fraction(13,17)
    k=p*a**6+q*b**6
    assert joined_scales(p,q,k,(a**3,b**3),(a*a,b*b)) == (a,b)
    assert joined_scales(1,1,65,(1,8),(4,1)) is None


def audit(cube_window, executable, one_height, two_height):
    previous=json.loads((DATA/"single_cube_seeds.json").read_text(encoding="utf-8"))
    if (cube_window["mode"], cube_window["first_f"], cube_window["last_f"],cube_window["rhs_tested"]) != ("unrestricted",1001,1250,250):
        raise ValueError("expected the full next integer cube interval")
    cubes=sorted(tuple(r) for r in cube_window["seeds"]+[r["seed"] for r in previous["seed_library"]])
    for row in cubes:
        verify_seed(row,3)
    one,two,requests,squares = square_pool(cubes,one_height,two_height,executable)
    obstructions=[]
    for i,row in enumerate(cubes):
        f,*legs,u = row
        for j,d in enumerate(legs):
            kept=legs[:j]+legs[j+1:]
            common=gcd(f,*kept)
            k=(d**6+u**3)//common**6
            factors=factor(k)
            witness=next(([p,e] for p,e in sorted(factors.items()) if p%4==3 and e%2),None)
            obstructions.append({"cube_id":i,"left":reduced((f,*kept)),"K":k,
                                 "inert_odd_valuation":witness})
    joint=[]
    for ratio in one:
        cube_ids=[i for i,r in enumerate(cubes) if ratio in set(projections(r,1))]
        square_ids=[i for i,r in enumerate(squares) if ratio in set(projections(r,1))]
        k=ratio[0]**6-ratio[1]**6
        left_shapes=sorted(set().union(*(arms_at(squares[i],ratio) for i in square_ids)))
        right_shapes=sorted(set().union(*(arms_at(cubes[i],ratio) for i in cube_ids)))
        trials=[]
        for a in left_shapes:
            for b in right_shapes:
                p=sum(x**6 for x in a)
                q=sum(x**6 for x in b)
                trials.append({"square_shape":a,"cube_shape":b,"bad_prime":first_bad(p,q,k)})
        joint.append({"left_ratio":ratio,"K":k,"square_ids":square_ids,"cube_ids":cube_ids,
                      "crossed_pairs":trials})
    squares_two=defaultdict(list)
    for i,row in enumerate(squares):
        for p in projections(row,2):
            squares_two[p].append(i)
    shared_two=[{"left":p,"square_ids":squares_two[p],
                 "cube_ids":[i for i,r in enumerate(cubes) if p in set(projections(r,2))]}
                for p in two if p in squares_two]
    return {"cube_window":cube_window,"cube_seeds":cubes,"square_seeds":squares,
            "one_anchor_rhs_bound":one_height,"two_anchor_rhs_bound":two_height,
            "distinct_integer_charts":requests,"two_anchor_charts":two,
            "two_anchor_rational_sixth_obstructions":[
                [p,[l for l in integral_triple_obstructions(p[0]**6-sum(x**6 for x in p[1:])) if l not in (13,19)]]
                for p in two],"shared_two":shared_two,"three_anchor_projections":obstructions,
            "shared_one":joint,"counterexamples":[hit for rows,deg in ((cubes,3),(squares,2))
                                                  for row in rows if (hit:=verify_seed(row,deg))]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cube-window",type=Path,required=True,
                        help="raw unrestricted 1001..1250 output or this audit's saved report")
    parser.add_argument("--square-exe",type=Path,required=True)
    parser.add_argument("--one-height",type=int,default=6000)
    parser.add_argument("--two-height",type=int,default=6000)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if not 2<=min(args.one_height,args.two_height)<=max(args.one_height,args.two_height)<=20000:
        parser.error("bounds must be between 2 and 20000")
    raw=json.loads(args.cube_window.read_text(encoding="utf-8-sig"))
    exe=args.square_exe.resolve()
    independent_control(exe)
    join_control()
    result=audit(raw.get("cube_window",raw),exe,args.one_height,args.two_height)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
