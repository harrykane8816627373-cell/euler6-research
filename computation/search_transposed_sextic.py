"""Sextic scale search with a transpose for each forced vanishing pattern."""
import argparse
import json
import subprocess
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from tempfile import TemporaryFile

from sympy import integer_nthroot, primerange

from audit_moving_sixth_pairs import sixths
from audit_shared_square_cube_charts import factor
from search_cube_ratio_lattices import append_good_places, lift_roots
from search_elliptic_quadruples import certify_candidate
from search_retained_pair_shapes import merge_roots
from search_ternary_cubic_lattices import run_fiber
from sieve_gaussian_ratio_lattices import ceil_div, determinant, gauss_reduce, interval

DATA = Path(__file__).with_name("data")


def patterns(coefficients, prime):
    m = {2: 8, 3: 9}.get(prime, prime)
    values = sixths(m)
    a, b, c = coefficients
    rhs = {(-c * z) % m: set() for z in values}
    for z in values:
        rhs[(-c*z) % m].add(int(z % prime != 0))
    return sorted({(int(x % prime != 0), int(y % prime != 0), z)
                   for x, y in product(values, repeat=2)
                   for z in rhs.get((a*x+b*y) % m, ()) if x or y or z})


def unit_roots(a, b, prime):
    if prime >= 5:
        return lift_roots(a, b, prime, 6)
    modulus = prime**6
    return modulus, [r for r in range(1, modulus) if r % prime and (a*r**6+b) % modulus == 0]


def make_chart(coefficients, pattern, eliminated):
    a, b = [i for i in range(3) if i != eliminated]
    ca, cb, ce = [coefficients[i] for i in (a, b, eliminated)]
    lattice = (1, [0], [])
    den = 1
    for prime, units in pattern:
        if not units[eliminated]:
            lattice = merge_roots(lattice, *unit_roots(ca, cb, prime))
        elif not units[a]:
            lattice = merge_roots(lattice, prime, [0])
        else:
            assert not units[b]
            den *= prime
    for prime, e in factor(abs(ce)).items():
        assert prime >= 5 and e == 1 and lattice[0] % prime and den % prime
        lattice = merge_roots(lattice, *lift_roots(ca, cb, prime, e))
    return (a, b, eliminated), den, lattice


def chart_choices(coefficients):
    for a, b in ((0, 1), (0, 2), (1, 2)):
        assert gcd(coefficients[a], coefficients[b]) == 1
    # For these pairwise coprime squarefree coefficients, every primitive
    # solution is pairwise primitive, so only one coordinate can vanish.
    assert all(e == 1 for a in coefficients for e in factor(abs(a)).values())
    forced = []
    for prime in primerange(2, 200):
        allowed = patterns(coefficients, prime)
        if not any(all(t) for t in allowed):
            assert allowed and all(sum(t) == 2 for t in allowed)
            forced.append((prime, allowed))
    for row in product(*(allowed for _, allowed in forced)):
        pattern = list(zip((p for p, _ in forced), row))
        charts = [make_chart(coefficients, pattern, e) for e in range(3)]
        impossible = next((t for t in charts if not t[2][1]), None)
        order, den, lattice = impossible or max(charts,key=lambda t: Fraction(t[1]*t[2][0],len(t[2][1])))
        yield pattern, order, den, lattice


def rectangle_lines(u, v, width, height):
    d = determinant(u, v)
    lo = ceil_div(min(u[0],u[0]*height)-max(u[1],u[1]*width), d)
    hi = (max(u[0],u[0]*height)-min(u[1],u[1]*width))//d
    for n in range(lo, hi+1):
        x,y = n*v[0],n*v[1]
        ax = interval(x,u[0],width) if u[0] else None
        ay = interval(y,u[1],height) if u[1] else None
        if ax is None:
            if not 1 <= x <= width:
                continue
            ax = ay
        if ay is None:
            if not 1 <= y <= height:
                continue
            ay = ax
        first, last = max(ax[0],ay[0]), min(ax[1],ay[1])
        if first <= last:
            yield x+first*u[0],y+first*u[1],u[0],u[1],last-first+1


def coefficient_bounds(coeffs, height):
    p, q, nk = coeffs
    return (int(integer_nthroot((-nk*height**6-1)//p,6)[0]),
            int(integer_nthroot((-nk*height**6-1)//q,6)[0]),height)


def preparation(coeffs, height):
    bounds = coefficient_bounds(coeffs,height)
    for pattern, order, den, lattice in chart_choices(coeffs):
        a,b,e = order
        ca,cb,ce = [coeffs[i] for i in order]
        lattice, used = append_good_places(ca, cb, -ce, 6, lattice) if lattice[1] else (lattice,[])
        m, roots, _ = lattice
        assert gcd(m,den) == 1
        report = {"pattern":pattern,"order":order,"denominator_divisor":den,
                  "modulus":str(m),"lattices":len(roots),"additional_places":used,
                  "coordinate_bounds":[bounds[a],bounds[b]//den]}
        yield report, roots, lattice[0]


def line_records(modulus, roots, den, bounds):
    if not all(bounds):
        return
    for r in roots:
        u,v = gauss_reduce((modulus,0),(r*den % modulus,1))
        yield from rectangle_lines(u,v,*bounds)


def sieve_primes(a,b,c,modulus,den):
    rows=[]
    for p in primerange(5,250):
        if modulus*den*a*b*c%p == 0:
            continue
        values={-c*x % p for x in sixths(p)}
        finite=sum((a*pow(t,6,p)+b)%p in values for t in range(p))
        allowed=finite+(a%p in values)
        rows.append((Fraction(allowed,p+1),p))
    return [p for _,p in sorted(rows)[:16]]


def exact_candidates(coeffs, height, executable):
    rows=[]
    hits=set()
    for report, roots, modulus in preparation(coeffs,height):
        if not roots:
            rows.append({**report,"status":"empty_local_branch"})
            continue
        order=report["order"]
        a,b,c=(coeffs[i] for i in order)
        den=report["denominator_divisor"]
        primes=sieve_primes(a,b*den**6,c,modulus,den)
        stage=0
        with TemporaryFile(mode="w+t",encoding="ascii") as output:
            with subprocess.Popen([str(executable)],stdin=subprocess.PIPE,stdout=output,encoding="ascii") as process:
                stream=process.stdin
                stream.write(f"{len(primes)} {a} {b*den**6} {-c}\n")
                stream.write(" ".join(map(str,primes))+"\n")
                for x,y,dx,dy,count in line_records(modulus,roots,den,report["coordinate_bounds"]):
                    stream.write(f"{count} {x} {y} {dx if count>1 else 0} {dy if count>1 else 0}\n")
                stream.close()
                if process.wait():
                    raise ArithmeticError("compiled sieve returned an error")
            output.seek(0)
            for line in output:
                fields=line.split()
                if fields[0]=="counts":
                    lines,total,first,survive=map(int,fields[1:])
                    break
                x,y=map(int,fields)
                y*=den
                if gcd(x,y)!=1:
                    continue
                n,r=divmod(-a*x**6-b*y**6,c)
                if n<=0 or r:
                    continue
                stage+=1
                z,exact=integer_nthroot(n,6)
                if exact:
                    result=[0,0,0]
                    for i,v in zip(order,(x,y,int(z))):
                        result[i]=v
                    if result[2]<=height:
                        assert sum(k*t**6 for k,t in zip(coeffs,result))==0
                        hits.add(tuple(result))
            else:
                raise ArithmeticError("missing compiled sieve counts")
        rows.append({**report,"sieve_primes":primes,"lines":lines,"unfiltered_vectors":total,
                     "after_first_prime":first,"after_all_primes":survive,"exact_tests":stage})
    return rows,sorted(hits)


def controls(executable):
    expected=(2,3,5)
    coeffs=(14279,11,-59)
    assert sum(k*t**6 for k,t in zip(coeffs,expected))==0
    _,found=exact_candidates(coeffs,5,executable)
    bounds=coefficient_bounds(coeffs,5)
    brute={v for v in product(*(range(1,k+1) for k in bounds))
           if gcd(*v)==1 and sum(k*t**6 for k,t in zip(coeffs,v))==0}
    assert expected in brute and set(found)==brute

    # Compare the line representation with a direct rectangle search.
    for m in range(2,18):
        for root in range(m):
            got={(x+j*dx,y+j*dy) for x,y,dx,dy,n in line_records(m,[root],1,(19,11))
                 for j in range(n)}
            want={(x,y) for x in range(1,20) for y in range(1,12) if (x-root*y)%m==0}
            assert got==want


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height",type=int,default=10**22)
    parser.add_argument("--cubic-budget",type=int,default=2_000_000)
    parser.add_argument("--input",type=Path,default=DATA/"retained_pair_shapes.json")
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    if not 1<=args.height<=10**24:
        parser.error("height must be between 1 and 10^24")
    if args.cubic_budget<1:
        parser.error("cubic budget must be positive")
    exe=args.exe.resolve()
    controls(exe)
    fiber=json.loads(args.input.read_text(encoding="utf-8"))["fibers"][0]
    coeffs=(fiber["P"],fiber["Q"],-fiber["K"])
    charts,hits=exact_candidates(coeffs,args.height,exe)
    f,a=fiber["ratio"]
    (b,c),(d,e)=fiber["pairs"]
    proofs=[certify_candidate((f*h,a*h,b*i,c*i),(d*j,e*j)) for i,j,h in hits]
    cubic=run_fiber(fiber["cubic_quotient"]["input"],10**24,args.cubic_budget,729)
    proofs.extend(r["counterexample"] for r in cubic["hits"] if "counterexample" in r)
    result={"h_at_most":args.height,"charts":charts,"coordinates":hits,"counterexamples":proofs,
            "primitive_rhs_at_least":None if hits else f*(args.height+1),
            "signed_cubic_budget":args.cubic_budget,"signed_cubic_box":cubic}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__ == "__main__":
    main()
