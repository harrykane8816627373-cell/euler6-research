#!/usr/bin/env python3
"""Seven-quotient certificates for the variable lambda linked-ratio family."""

import argparse
import json
from fractions import Fraction
from math import gcd
from time import perf_counter

from audit_elliptic_residuals import pari


GP_MODELS = """
default(factor_proven,1); setrand(1);
pack(x)=[numerator(x),denominator(x)];
shortmodel(b)={
  my(q=denominator(b),n=b*q^6,F=factor(abs(n)),s=1);
  for(i=1,matsize(F)[1],s*=F[i,1]^(F[i,2]\\6));
  [ellinit([0,0,0,0,n/s^6]),s/q]
};
isogmodel(a,b)={
  my(m=lcm(denominator(a),denominator(b)));
  ellinit([0,a*m^2,0,b*m^4,0])
};
torsion_points(E)={
  my(T=elltors(E),m,n,P);
  vector(T[1],i,n=i-1;P=[0];for(j=1,#T[2],m=n%T[2][j];n=n\\T[2][j];
    P=elladd(E,P,ellmul(E,T[3][j],m)));P)
};
usable(P)=(#P==2 && P[1]!=0 && P[2]!=0);
probe(i,j,h,e)={
  my(d=i^6+j^6,K=2*d^2+24*(i*j)^6,C=27*h^6*d^2-K,Ct=C-81/4*h^6*d^2,
     k=3*d,c=C/(9*h^6),E,R,T,seen=List());
  my(models=[isogmodel(-C-Ct,C*Ct),shortmodel(-C)[1],shortmodel(C^2)[1],
             shortmodel(-Ct)[1],shortmodel(Ct^2)[1],isogmodel(-k,c),isogmodel(k,c)]);
  for(m=1,#models,
    E=models[m];R=ellrank(E,e);listput(seen,R[1..2]);
    if(R[2]==0,T=torsion_points(E);
       if(!#select(usable,T),return([m,Vec(seen),apply(P->apply(pack,P),T)])));
  );
  [0,Vec(seen),[]]
};
"""

QUOTIENTS = ("J0", "M_-C", "M_C^2", "M_-Ct", "M_Ct^2", "Ef", "Ea")
LAMBDA_GRID = tuple(sorted({Fraction(p, q) for p in range(1, 9) for q in range(1, 9)}))


def constants(i, j, lam):
    d = i**6 + j**6
    K = 2*d**2 + 24*(i*j)**6
    k = 3*d*lam**2
    C = 27*lam**6*d**2 - K
    return d, K, k, C, C - Fraction(9, 4)*lam**2*k**2


def gp_rows(gp, body):
    output = pari(gp, GP_MODELS + body + "\nquit(0);\n", stack=128000000)
    return [json.loads(line) for line in output.splitlines()]


def parameter_grid(gp, effort):
    params = ','.join(map(str, LAMBDA_GRID))
    program = f"foreach([{params}],h,print(probe(2,1,h,{effort})));"
    rows = gp_rows(gp, program)
    assert len(rows) == len(LAMBDA_GRID) == 43
    results = {}
    for lam, (index, ranks, torsion) in zip(LAMBDA_GRID, rows):
        row = {"rank_intervals": ranks}
        if index:
            assert ranks[-1] == [0, 0]
            assert all(len(P) == 1 or P[0][0] == 0 or P[1][0] == 0 for P in torsion)
            row.update(method="seven_quotients", excluding_quotient=QUOTIENTS[index-1],
                       torsion_order=len(torsion))
        elif lam == 1:
            row["method"] = "fixed_coefficient_certificate"
        results[lam] = row
    return results


def boundary_ranks(gp, bound):
    pairs = [(i, j) for i in range(2, bound+1) for j in range(1, i) if gcd(i, j) == 1]
    models = [constants(i, j, Fraction(1))[1] for i, j in pairs]
    rows = gp_rows(gp, f"foreach({models},K,my(E=shortmodel(K)[1]);"
                   "print([ellrank(E,1)[1..2],#torsion_points(E)]));")
    assert len(rows) == len(pairs)
    empty = [f"{i}:{j}" for (i, j), row in zip(pairs, rows) if row == [[0, 0], 1]]
    print(f"Boundary models with no affine points: {len(empty)}/{len(pairs)}: {', '.join(empty)}")
    assert "2:1" in empty


def identities():
    from sympy import expand, symbols

    t, d, u, v, f, a, z = symbols("t d u v f a z", nonzero=True)
    k = 3*d
    l_minus = Fraction(3, 4)*(t**2-k**2/t**2)
    l_plus = Fraction(3, 4)*(t**2+k**2/t**2)
    D = Fraction(9, 16)*(t**4+3*k**2)*(t**4+k**2/3)/t**4
    assert expand(D-l_minus**2-27*d**2) == 0
    assert expand(D-l_plus**2-Fraction(27, 4)*d**2) == 0
    assert expand((u+v)**6+(u-v)**6-(u*u+v*v)*(2*(u*u+v*v)**2+24*u*u*v*v)) == 0
    assert expand(f**6-a**6-(f*f-a*a)*((f*f-a*a)**2+3*f*f*a*a)) == 0
    Y, U, c = symbols("Y U c")
    C, Ct = z**6-Y**2, z**6-U**2
    assert expand((z**3*Y*U)**2-z**6*(z**6-C)*(z**6-Ct)) == 0
    for b, ordinate in ((C, Y), (Ct, U)):
        assert expand((b*ordinate/z**3)**2-(-b/z**2)**3-b**2) == 0
    k = f*f-a*a
    assert expand(f*f*(f*f*a*a+c) - f*f*(f**4-k*f*f+c)) == 0
    assert expand(a*a*(f*f*a*a+c) - a*a*(a**4+k*a*a+c)) == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--effort", type=int, default=2)
    parser.add_argument("--boundary-bound", type=int, default=10)
    args = parser.parse_args()
    if not __debug__:
        parser.error("certificate replay requires Python assertions to be enabled")
    if args.boundary_bound < 2:
        parser.error("--boundary-bound must be at least 2")
    start = perf_counter()
    identities()
    results = parameter_grid(args.gp, args.effort)
    unresolved = []
    for lam, row in results.items():
        if row.get("method") == "seven_quotients":
            print(f"lambda={lam}: {row['excluding_quotient']} rank=0, torsion order={row['torsion_order']}")
        elif row.get("method") == "fixed_coefficient_certificate":
            print("lambda=1: excluded by the prior fixed-coefficient certificate")
        else:
            unresolved.append(lam)
            print(f"lambda={lam}: unresolved by seven quotients, rank intervals={row['rank_intervals']}")
    print(f"Excluded at all heights by this run: {len(results)-len(unresolved)}/{len(results)}; "
          f"remaining for the cubic certificate: {unresolved}")
    print(f"Grid and identities: {perf_counter()-start:.3f} s")
    boundary_ranks(args.gp, args.boundary_bound)
    print(f"Total: {perf_counter()-start:.3f} s")


if __name__ == "__main__":
    main()
