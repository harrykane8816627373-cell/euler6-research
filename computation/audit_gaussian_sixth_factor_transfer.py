"""Split a Gaussian sixth-power chart using the linear factor of u³+i v³."""
import argparse
import json
from functools import cache
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path

from sympy import factorint, primerange, sqrt_mod

from search_triangle_gaussian_single_square import gaussian_charts, joint_failure, power, support_failure
from search_tangent_covers import gaussian_prime, multiply
from sieve_shared_reciprocal_classes import DATA


def conjugate(z):
    return z[0],-z[1]


def norm(z):
    return z[0]**2+z[1]**2


def quotient(z,w):
    num=multiply(z,conjugate(w))
    den=norm(w)
    if any(t%den for t in num):
        return None
    return tuple(t//den for t in num)


def factor_sides(z,support):
    fixed=(1,1) if support.get(2) else (1,0)
    variable=[]
    assert gcd(*z)==1
    for p,e in sorted(support.items()):
        if p==2:
            continue
        a=power(gaussian_prime(p),e)
        choices=[t for t in (a,conjugate(a)) if quotient(z,t) is not None]
        assert len(choices)==1
        prime_power=choices[0]
        if p%3==2:
            fixed=multiply(fixed,prime_power)
        else:
            variable.append((p,prime_power))
    for size in range(len(variable)+1):
        for selection in combinations(variable,size):
            left=fixed
            for _,w in selection:
                left=multiply(left,w)
            right=quotient(z,left)
            assert right is not None and gcd(norm(left),norm(right))==1
            yield left,right


def reduce_gaussian(z,m):
    return z[0]%m,z[1]%m


def powmod(z,n,m):
    v=(1,0)
    while n:
        if n%2:
            v=reduce_gaussian(multiply(v,z),m)
        z=reduce_gaussian(multiply(z,z),m)
        n//=2
    return v


def right_coefficient(right,unit):
    return multiply(right,(4,0) if unit==1 else (0,4))


def left_value(left,h,m):
    z=reduce_gaussian(multiply(power(left,2),powmod(h,12,m)),m)
    return 4*z[0]%m,-2*z[1]%m


def power_class(a,p,n):
    return a%p!=0 and pow(a,(p-1)//gcd(n,p-1),p)==1


@cache
def square_minus_one(p):
    return int(sqrt_mod(-1,p))


def embeddings(z,p):
    i=square_minus_one(p)
    return (z[0]+i*z[1])%p,(z[0]-i*z[1])%p


def support_obstruction(left,right,unit,p):
    L,Lc=embeddings(left,p)
    R,Rc=embeddings(right_coefficient(right,unit),p)
    if L and R:
        if Lc and Rc:
            return None
        L,Lc,R,Rc=Lc,L,Rc,R
    l,rr=Lc**2%p,L**2%p
    assert l and Rc
    if not L:
        assert R
        residues=((l*pow(Rc,-1,p)%p,6),(3*l*pow(R,-1,p)%p,6))
    else:
        assert not R
        residues=((-3*l*pow(rr,-1,p)%p,12),(-8*l*pow(Rc,-1,p)%p,6))
    for value,exponent in residues:
        if not power_class(value,p,exponent):
            return {"p":p,"value":value,"power":exponent,"type":"support"}
    return None


@cache
def projective_directions(p,m):
    return tuple([(x,1) for x in range(m)]+[(1,x) for x in range(0,m,p)])


@cache
def sixths_at_small(p,m):
    # At 2 and 3 both Gaussian norm denominators are units.
    return {powmod((a,b),6,m) for a,b in product(range(m),repeat=2) if (a*a+b*b)%p}


def possible_small(left,right,unit,p,m):
    coeff=right_coefficient(right,unit)
    targets={reduce_gaussian(multiply(coeff,z),m) for z in sixths_at_small(p,m)}
    return any(left_value(left,h,m) in targets for h in projective_directions(p,m) if norm(h)%p)


def possible_good(left,right,unit,p):
    coeff=right_coefficient(right,unit)
    if p%4==3:
        a,b=coeff
        inv=pow(norm(coeff),-1,p)
        inverse=(a*inv%p,-b*inv%p)
        return any(powmod(multiply(left_value(left,h,p),inverse),(p*p-1)//6,p)==(1,0)
                   for h in projective_directions(p,p))

    L,Lc=embeddings(left,p)
    R,Rc=embeddings(coeff,p)
    primal=gcd(6,p-1)
    for t in range(p+1):
        # The two independent components of h are [t:1] and [1:0].
        a,b=(1,0) if t==p else (t,1)
        A=(L*L*pow(a,12,p)+3*Lc*Lc*pow(b,12,p))*pow(R,-1,p)%p
        B=(Lc*Lc*pow(b,12,p)+3*L*L*pow(a,12,p))*pow(Rc,-1,p)%p
        if not (A or B) or (not a*b and not A*B):
            continue
        if (not A or pow(A,(p-1)//primal,p)==1) and (not B or pow(B,(p-1)//primal,p)==1):
            return True
    return False


def audit_branch(left,right,unit,support,limit):
    for p in sorted(support):
        if p==2:
            continue
        bad=support_obstruction(left,right,unit,p)
        if bad:
            return bad
    for p,m in ((2,128),(3,81)):
        if not possible_small(left,right,unit,p,m):
            return {"p":p,"modulus":m,"type":"empty"}
    for p in primerange(5,limit+1):
        if p not in support and not possible_good(left,right,unit,p):
            return {"p":p,"modulus":p,"type":"empty"}
    return None


def sixth_free_part(N,support):
    scale=prod(p**(e//6) for p,e in support.items())
    reduced={p:e%6 for p,e in support.items() if e%6}
    return N//scale**6,reduced,scale


def audit_transfers(charts,support,limit):
    assert support[2]==1 and all(e<6 for e in support.values()) and 3 not in support
    branches=[]
    for z in charts:
        for left,right in factor_sides(z,support):
            for k in (1,-1):
                bad=audit_branch(left,right,k,support,limit)
                branches.append({"anchor":z,"linear_factor":left,"remaining_factor":right,
                                 "unit":[1,0] if k==1 else [0,1],"obstruction":bad})
    return branches


def controls():
    assert left_value((2,-1),(1,0),101)==(12,8)
    assert sixth_free_part(2*5**7,{2:1,5:7})==(10,{2:1,5:1},5)
    # The last control has a denominator and 12th-order reduction at some primes.
    for u,v,h in ((1,1,1),(1,2,1),(44,117,5)):
        N=(u**6+v**6)//h**6
        assert N*h**6==u**6+v**6
        support={int(p):int(e) for p,e in factorint(N).items()}
        assert any(audit_branch(left,right,k,support,113) is None
                   for z in gaussian_charts(N,support) if gcd(*z)==1
                   for left,right in factor_sides(z,support) for k in (1,-1))


def audit_row(row,limit,first_limit):
    N=row["q"]
    support={int(p):e for p,e in row["factors"].items()}
    reduced,factors,scale=sixth_free_part(N,support)
    charts=[(A,B) for A,B in gaussian_charts(reduced,factors)
            if not support_failure(A,B,factors) and not joint_failure(A,B,factors,first_limit)]
    branches=audit_transfers(charts,factors,limit)
    surviving=sum(b["obstruction"] is None for b in branches)
    extra={"sixth_scale":scale} if scale>1 else {}
    return {"F":row["F"],"triangle":[row[k] for k in ("m","n","c")],"N":N,"branches":branches,
            "surviving_branches":surviving,"all_height_closed":surviving==0,**extra}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=DATA/"screened_triangle_remainders.json")
    parser.add_argument("--prime-limit",type=int,default=500)
    parser.add_argument("--first-prime-limit",type=int,default=229)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    controls()
    src=json.loads(args.input.read_text(encoding="utf-8"))["triangle_seeds"]
    rows=[audit_row(row,args.prime_limit,args.first_prime_limit) for row in src]
    for row in rows:
        print(row["F"],len(row["branches"]),row["surviving_branches"],row["all_height_closed"])
    args.out.write_text(json.dumps({"first_prime_limit":args.first_prime_limit,
                                   "prime_limit":args.prime_limit,"rows":rows},indent=2)+"\n",
                        encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
