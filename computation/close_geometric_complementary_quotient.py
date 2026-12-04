"""Close geometric 3+2 fibers on the complementary Mordell quotient."""
import argparse
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import gcd
from pathlib import Path

from sympy import factorint, primerange

from audit_elliptic_residuals import pari
from audit_geometric_third_direction import saturation_at
from construct_geometric_three_two import independence, orbit
from construct_three_two_blocks import models
from extend_geometric_three_two import compatible, compatible_reduced
from sieve_three_two_rank_one import add, order_of_curve, reduction

DATA = Path(__file__).with_name("data")


def signed_points(row, scale):
    x, y, P, Q = (row[k] for k in ("x", "y", "P", "Q"))
    return [(Fraction(P*Q*u*u, scale**2*v**4), Fraction(-P*P*Q, scale**3*v**6))
            for u, v in ((x, y), (y, x))]


def rank_interval(n, points, gp, seconds):
    seeds = "[" + ",".join(f"[{x},{y}]" for x, y in points) + "]"
    code = (f"setrand(1);default(factor_proven,1);e=ellinit([0,{n}]);"
            f"iferr(r=ellrank(e,0,{seeds});print([r[1],r[2],r[3]]),err,print(errname(err)));"
            "quit(0);\n")
    attempts = []
    for stack in (640_000_000, 1_280_000_000):
        try:
            raw = pari(gp, code, stack=stack, timeout=seconds).strip()
        except subprocess.TimeoutExpired:
            attempts.append({"stack_bytes": stack, "status": "timeout"})
            break
        except (subprocess.CalledProcessError, ArithmeticError):
            attempts.append({"stack_bytes": stack, "status": "pari_error"})
            break
        if raw.startswith("["):
            lo, hi, sha_lower = json.loads(raw)
            return {"interval": [lo, hi], "sha_2rank_lower": sha_lower, "stack_bytes": stack}
        attempts.append({"stack_bytes": stack, "status": raw})
        if raw != "e_STACK":
            break
    return {"attempts": attempts}


def finite_image(P, Q, scale, p):
    # F=0 gives infinity. The check includes every point on that chart.
    sixths = {pow(j, 6, p) for j in range(p)}
    image = {None} if -P*pow(Q, -1, p)%p in sixths else set()
    cube_values = {}
    for j in range(p):
        cube_values.setdefault(pow(j, 6, p), set()).add(pow(j, 3, p))
    x_factor = -P*Q*pow(scale, -2, p) % p
    y_factor = P*P*Q*pow(scale, -3, p) % p
    p_inverse = pow(P, -1, p)
    for s in range(p):
        t6 = (1-Q*pow(s, 6, p))*p_inverse % p
        for t3 in cube_values.get(t6, ()):
            image.add((x_factor*s*s % p, y_factor*t3 % p))
    return image


def residue_table(P,Q,scale,points,p,image=finite_image):
    left,right=(orbit(reduction(pt,p),p) for pt in points)
    target=image(P,Q,scale,p)
    rows=[(i,j) for i,a in enumerate(left) for j,b in enumerate(right) if add(a,b,p) in target]
    return p,len(left),len(right),rows


def summarize_table(table):
    p,left,right,rows=table
    canonical=json.dumps(rows,separators=(",",":")).encode("ascii")
    return {"p":p,"orders":[left,right],"count":len(rows),"sha256":hashlib.sha256(canonical).hexdigest()}


def verify_saved(row):
    data=row["obstruction"]
    if data["status"]!="entire_subgroup_excluded":
        return
    points=[tuple(map(Fraction,pt)) for pt in row["points"]]
    constant=int(row["constant"])
    P,Q=row["P"],row["Q"]
    x,y=row["x"],row["y"]
    assert Q==x**6+y**6 and P==Q*Q-(x*y)**6
    assert constant*row["scale"]**6==P**3*Q**2
    assert points==signed_points(row,row["scale"])
    assert all(y*y==x*x*x+constant for x,y in points)
    assert gcd(*data["torsion_orders"].values())==1
    assert all(order_of_curve(constant,int(p))==n for p,n in data["torsion_orders"].items())
    assert all(order_of_curve(constant,int(p))==n for p,n in data["group_orders"].items())
    tables=[residue_table(row["P"],row["Q"],row["scale"],points,t["p"]) for t in data["tables"]]
    assert data["tables"]==[summarize_table(t) for t in tables]
    assert data["direct_search"]==compatible(tables,1_000_000)
    assert data["direct_search"]["status"]=="entire_subgroup_excluded"
    required={ell for order in data["group_orders"].values() for ell in factorint(order)}
    assert set(map(int,data["saturation"]))==required
    for ell,record in data["saturation"].items():
        assert record==json.loads(json.dumps(saturation_at(int(ell),constant,points)))
        if row["all_height_closed"]:
            assert not record["remaining_lines"]


def obstruction(P, Q, n, scale, points, prime_limit, image=finite_image):
    tables = []
    torsion_orders = {}
    for p in primerange(5, prime_limit+1):
        if 6*P*Q % p == 0:
            continue
        if gcd(*torsion_orders.values()) != 1:
            torsion_orders[p] = order_of_curve(n, p)
        tables.append(residue_table(P,Q,scale,points,p,image))
    if gcd(*torsion_orders.values()) != 1:
        return {"status": "torsion_not_certified_trivial", "torsion_orders": torsion_orders}
    fast = compatible_reduced(tables, 50000)
    if fast["status"] != "incompatible_tables":
        return {**fast, "torsion_orders": torsion_orders}
    selected = tables
    for p, _, _, _ in reversed(tables):
        trial = [t for t in selected if t[0] != p]
        if trial and compatible_reduced(trial, 50000)["status"] == "incompatible_tables":
            selected = trial
    replay = compatible(selected, 1_000_000)
    assert replay["status"] == "entire_subgroup_excluded"
    group_orders = {p: order_of_curve(n, p) for p, _, _, _ in selected}
    primes = sorted({ell for size in group_orders.values() for ell in factorint(size)})
    saturation = {ell: saturation_at(ell, n, points) for ell in primes}
    return {"status": "entire_subgroup_excluded", "torsion_orders": torsion_orders,
            "tables": [summarize_table(t) for t in selected], "direct_search": replay, "group_orders": group_orders,
            "saturation": saturation, "saturated_at_required_primes":
                all(not r["remaining_lines"] for r in saturation.values())}


def examine(row, gp, seconds, prime_limit, deep_limit):
    P, Q = row["P"], row["Q"]
    n, scale = next((n, k) for _, order, n, k in models(P, Q) if order == (0, 1, 2))
    points = signed_points(row, scale)
    assert all(y*y == x**3+n for x,y in points)
    ind = independence(n, points)
    obstruction_result = obstruction(P,Q,n,scale,points,prime_limit)
    deep = obstruction_result["status"]=="compatible" and deep_limit>prime_limit
    if deep:
        obstruction_result=obstruction(P,Q,n,scale,points,deep_limit)
    result = {"deep_finite_sieve":deep,"x":row["x"],"y":row["y"],"P":P,"Q":Q,"constant":str(n),"scale":scale,
              "points":[list(map(str, pt)) for pt in points],"independence":ind,
              "obstruction":obstruction_result}
    if ind and obstruction_result.get("saturated_at_required_primes"):
        result["rank"] = rank_interval(n,points,gp,max(seconds,22) if deep else seconds)
    result["all_height_closed"] = result.get("rank",{}).get("interval")==[2,2]
    return result


def rank_three_followup(row,gp):
    from construct_geometric_three_two import make_point

    constant=int(row["constant"])
    known=[tuple(map(Fraction,pt)) for pt in row["points"]]
    attempts=[]
    points=known
    for seed,effort in ((1,0),(1,2),(2,3),(3,4)):
        gp_points="["+",".join(f"[{x},{y}]" for x,y in points)+"]"
        command=(f"setrand({seed});default(factor_proven,1);e=ellinit([0,{constant}]);"
                 f"r=ellrank(e,{effort},{gp_points});"
                 "print([r[1],r[2],r[3],apply(P->[Str(P[1]),Str(P[2])],r[4])]);quit(0);\n")
        stamp={"seed":seed,"effort":effort,"seconds":40}
        try:
            lo,hi,sha,raw=json.loads(pari(gp,command,stack=640_000_000,timeout=40))
        except subprocess.TimeoutExpired:
            attempts.append({**stamp,"status":"timeout"})
            continue
        except (subprocess.CalledProcessError,ArithmeticError):
            attempts.append({**stamp,"status":"pari_error"})
            continue
        fresh=[tuple(map(Fraction,pt)) for pt in raw]
        assert all(y*y==x*x*x+constant for x,y in fresh)
        relations=[]
        for point in fresh:
            relation=next(([i,j] for i in range(-2,3) for j in range(-2,3)
                           if make_point(constant,known,(i,j))==point),None)
            relations.append(relation)
        attempts.append({**stamp,"interval":[lo,hi],"sha_2rank_lower":sha,
                         "returned_points":raw,"linear_combinations":relations})
        points=list(dict.fromkeys(known+fresh))
    return attempts


def quartic_followup(row,gp):
    constant=int(row["constant"])
    records=[]
    for initialized in (False, True):
        bounds=[10_000_000,1000]
        gp_curve="ellrankinit(E)" if initialized else "E"
        command=(f"setrand(1);default(factor_proven,1);E=ellinit([0,{constant}]);"
                 f"v=ell2cover({gp_curve});"
                 f"for(i=1,#v,R=v[i][1];P=v[i][2];W=hyperellratpoints(R,{bounds});"
                 "A=vector(#W,j,apply(t->Str(t),substvec(P,[x,y],W[j])));print([Vec(R),A]));quit(0);\n")
        try:
            out=pari(gp,command,stack=800_000_000,timeout=40)
        except subprocess.TimeoutExpired:
            records.append({"initialized":initialized,"bounds":bounds,"status":"timeout"})
            continue
        covers=[]
        for line in out.splitlines():
            coeffs,points=json.loads(line)
            assert all(y*y==x*x*x+constant for x,y in (tuple(map(Fraction,pt)) for pt in points))
            covers.append({"coefficients_high_to_low":list(map(str,coeffs)),"mapped_points":points})
        assert covers
        records.append({"initialized":initialized,"bounds":bounds,"status":"completed","covers":covers})
    return records


def controls():
    # P T^6+Q S^6=F^6 at (2,1,5). The first place uses the pole chart.
    P,Q = 244,9
    for p in primerange(5,75):
        if 6*P*Q%p:
            target = finite_image(P,Q,1,p)
            image = None if p==5 else reduction(
                (Fraction(-P*Q,25),Fraction(P*P*Q*8,125)),p)
            assert image in target


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DATA/"geometric_three_two_frontier.json")
    p.add_argument("--gp",type=Path)
    p.add_argument("--verify",type=Path)
    p.add_argument("--seconds",type=int,default=16)
    p.add_argument("--prime-limit",type=int,default=127)
    p.add_argument("--deep-prime-limit",type=int,default=293)
    p.add_argument("--rank-three-search",action="store_true")
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    controls()
    if a.verify:
        rows=json.loads(a.verify.read_text(encoding="utf-8"))["rows"]
        for row in rows:
            verify_saved(row)
        print(f"Replayed finite-domain certificates for {len(rows)} rows.")
        raise SystemExit
    if not a.gp or not a.out:
        p.error("--gp and --out are required when generating the report")
    if a.seconds<1 or a.prime_limit<5 or a.deep_prime_limit<a.prime_limit:
        p.error("positive timeout and prime limit at least five required")
    rows=json.loads(a.input.read_text(encoding="utf-8"))["seeds"]
    rows.sort(key=lambda r:(r["x"]!=294,r["x"],r["y"]))
    output=[]
    gp=a.gp.resolve()
    with ThreadPoolExecutor(4) as pool:
        for result in pool.map(lambda r:examine(r,gp,a.seconds,a.prime_limit,a.deep_prime_limit),rows):
            output.append(result)
            print(result["x"],result["y"],result["obstruction"]["status"],
                  result.get("rank"),result["all_height_closed"],flush=True)
    report={"seconds":a.seconds,"prime_limit":a.prime_limit,"deep_prime_limit":a.deep_prime_limit,"rows":output}
    if a.rank_three_search:
        for row in output:
            if row.get("rank",{}).get("interval")==[3,3]:
                row["point_search"]=rank_three_followup(row,gp)
                row["quartic_search"]=quartic_followup(row,gp)
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
