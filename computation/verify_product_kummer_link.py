"""Verify the product Kummer link and compare the two Selmer conditions at 2."""
import argparse
import json
from itertools import product
from pathlib import Path

from sympy import expand, primerange, symbols

from audit_elliptic_residuals import pari
from sieve_shared_reciprocal_classes import DATA, affine_and_infinity, raw_kummer_readout


def local_multiply(left,right):
    # In Q_2(pi), pi**3=2. Modulo pi**7 the coefficient moduli are 8,4,4.
    result=[0,0,0]
    for i,a in enumerate(left):
        for j,b in enumerate(right):
            q,r=divmod(i+j,3)
            result[r]+=a*b*2**q
    return tuple(v%m for v,m in zip(result,(8,4,4)))


def dyadic_lines():
    modulus=(8,4,4)
    units=[u for u in product(*(range(m) for m in modulus)) if u[0]%2]
    squares={local_multiply(u,u) for u in units}
    positive=(1,2,0)  # 1+pi**4
    negative=(7,1,0)  # pi-1
    assert all(a not in squares for a in (positive,negative,local_multiply(positive,negative)))
    return {"modulus_pi_power":7,"basis_coefficients_moduli":modulus,
            "unit_count":len(units),"unit_square_residue_count":len(squares),
            "product_and_positive_reciprocal_line":positive,
            "negative_reciprocal_line":negative}


def finite_check(P,Q,p,sign,roots):
    d=4*P*Q
    for t2,_,s,f in affine_and_infinity(P,sign*Q,p):
        if f:
            ts=t2*s*s % p
            x_product=-d*sign*ts % p
            x_reciprocal=pow(ts,-1,p) if ts else None
        else:
            x_product=None
            x_reciprocal=0
        value_product=0 if x_product is None else sum(
            1<<i for i,r in enumerate(roots)
            if pow((x_product+r*r)%p or 3*r**4%p,(p-1)//2,p)==p-1
        )
        assert value_product==raw_kummer_readout(x_reciprocal,p,roots,sign)


def controls():
    u,v,P,Q,t,s=symbols("u v P Q t s")  # t represents theta, s is the coefficient sign
    d=4*P*Q
    x=-d*s*u*v
    y=d*(P*u**3-s*Q*v**3)
    polynomial=y*y-x**3-d*d*(P*u**3+s*Q*v**3)**2
    assert all(expand(polynomial.subs(s,sign))==0 for sign in (1,-1))
    assert expand(x+t*t-t*t*(1-s*t*u*v)-s*u*v*(t**3-d))==0
    # Positive denominator control and signed reductions.
    for p in primerange(5,85):
        if 6*244*9%p:
            roots=[r for r in range(p) if (r**3-4*244*9)%p==0]
            for sign in (1,-1):
                finite_check(244,9,p,sign,roots)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--prime-limit",type=int,default=300)
    args=parser.parse_args()
    controls()
    old=json.loads((DATA/"shared_reciprocal_classes.json").read_text(encoding="utf-8"))
    prior=json.loads((DATA/"geometric_selmer_parity.json").read_text(encoding="utf-8"))
    source=json.loads((DATA/"geometric_product_rank.json").read_text(encoding="utf-8"))
    parities={tuple(r["parameters"]):r for r in prior["rows"]}
    by_pair={(r["x"],r["y"]):r for r in source["rows"]}
    rows=[]
    for row in old["known_classes_and_frobenius"]:
        pair=tuple(row["parameters"])
        P,Q=(by_pair[pair][c] for c in ("P","Q"))
        D=P*Q
        d=4*D
        assert d==int(row["radicand"]) and D%8==D%9==1
        constants=(d*d,d,-d)
        code=f"print(apply(n->ellrootno(ellinit([0,n])),{list(constants)}));quit(0);\n"
        roots=json.loads(pari(args.gp.resolve(),code,timeout=15))
        assert roots==[parities[pair]["root_number"]]*2+[-parities[pair]["root_number"]]
        witnesses=[]
        for p in primerange(5,args.prime_limit+1):
            if 6*D%p==0:
                continue
            roots_mod_p=[r for r in range(p) if (r**3-d)%p==0]
            if roots_mod_p:
                for sign in (1,-1):
                    finite_check(P,Q,p,sign,roots_mod_p)
                witnesses.append(p)
        minimum=3 if not row["span_survivors"] else 2
        if pair==(798,761):
            minimum=3  # The separate full group sieve requires rank three.
        corank2=minimum+int((-1)**minimum!=roots[0])
        corank3=[r for r in parities[pair]["corank_options"] if r>=minimum]
        assert corank3
        rows.append({"parameters":pair,"root_numbers":roots,
                     "checked_split_primes":witnesses,"product_rank_lower_if_positive":minimum,
                     "product_2primary_corank_lower_if_positive":corank2,
                     "product_3primary_corank_options_if_positive":corank3})
    args.out.write_text(json.dumps({"curve_order":["product","positive_reciprocal","negative_reciprocal"],
                                    "dyadic":dyadic_lines(),"prime_limit":args.prime_limit,"rows":rows},
                                   indent=2)+"\n",encoding="utf-8",newline="\n")
    for row in rows:
        print(row["parameters"],row["root_numbers"],row["product_2primary_corank_lower_if_positive"],
              row["product_3primary_corank_options_if_positive"])


if __name__=="__main__":
    main()
