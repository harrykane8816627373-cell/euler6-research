#!/usr/bin/env python3
"""Refine the remaining 965:504 pairings using Montgomery x-coordinate phases."""

import argparse
import json
from functools import cache
from itertools import product
from math import gcd, lcm
from pathlib import Path

from sympy import primerange

from audit_moving_sixth_pairs import local_signature
from cayley_sixth_pairs import (
    coefficient_cycle, compatibility, exact_ratio, family, reduction_cycle, unit_class, valuation_unit,
)
from verify_k3_exact import checked_factorization


F, A = 965, 504
K = F**6-A**6
DEEP_PRIMES = (13,97,113,461)
RAMIFIED_EXTRA_PRIMES = (73,673,4621)


def double(point, modulus):
    x,z=point
    return ((x*x-z*z)**2%modulus,4*x*z*(x*x-x*z+z*z)%modulus)


def differential_add(left,right,base,modulus):
    x,z=left
    u,v=right
    d,e=base
    return e*(x*u-z*v)**2%modulus,d*(x*v-z*u)**2%modulus


def ladder(t0,n,modulus):
    """Return x/c on y^2=x(x^2-cx+c^2) as a projective pair modulo modulus."""
    base=t0*t0%modulus,1
    left,right=(1,0),base
    for bit in bin(n)[2:]:
        both=differential_add(left,right,base,modulus)
        if bit=="0":
            left,right=double(left,modulus),both
        else:
            left,right=both,double(right,modulus)
    return left


@cache
def classes(p):
    reps={0:0}
    for n in range(1,p):
        reps.setdefault(unit_class(p,n),n)
    return reps


def deep_period(row,p,depth):
    return len(reduction_cycle(row,p))*p**(depth-1)


@cache
def phase_at_index(row,p,depth,n):
    """Return v_p mod 6 and a unit class, retaining unknown deep cancellation."""
    cycle=coefficient_cycle(row,p)
    raw=cycle[n%len(cycle)]
    if raw:
        return 0,unit_class(p,raw)
    modulus=p**depth
    x,z=ladder(row.seed,n,modulus)
    if not z%p:
        if not x%p:
            raise ArithmeticError("invalid projective reduction")
        return 0,1
    u=(1+pow(x*pow(z,-1,modulus)%modulus,3,modulus))%modulus
    if u==0:
        return None
    e,value=valuation_unit(u,p)
    return e%6,unit_class(p,value)


@cache
def torsion_phase(row,p):
    """Initial unit at a finite quadratic-factor zero in the good reduction."""
    cycle=reduction_cycle(row,p)
    order=len(cycle)
    if order%4 != 2:
        return None
    index=order//2
    point=cycle[index]
    if point is None:
        return None
    u=point[0]*pow(row.c,-1,p)%p
    if (u*u-u+1)%p:
        return None
    for depth in range(2,17):
        modulus=p**depth
        x,z=ladder(row.seed,index,modulus)
        base=(1+pow(x*pow(z,-1,modulus)%modulus,3,modulus))%modulus
        if base:
            e,unit=valuation_unit(base,p)
            return index,e,unit
    raise ArithmeticError("unable to read the initial quadratic-factor valuation")


def phase_at_odd_multiple(row,p,depth,n):
    anchor=torsion_phase(row,p)
    if anchor is not None:
        j,v,u=anchor
        if n%j == 0:
            e,k=valuation_unit(n//j,p)
            return (v+2*e)%6,unit_class(p,u*k*k)
    return phase_at_index(row,p,depth,n%deep_period(row,p,depth))


def make_constraint(first, second, compatible):
    size=len(second)
    buckets={b:bytearray((size+7)//8) for b in set(second)}
    for j,b in enumerate(second):
        buckets[b][j//8] |= 1 << (j%8)
    masks={b:int.from_bytes(bits,"little") for b,bits in buckets.items()}
    return [first,{a:sum(bits for b,bits in masks.items() if compatible(a,b)) for a in set(first)}]


def old_constraints(row1,row2,indices):
    support=checked_factorization(K)
    primes=sorted(set(primerange(5,100))|{p for p in support if p<=6000})
    result=[]
    for p in primes:
        a,b=coefficient_cycle(row1,p),coefficient_cycle(row2,p)
        ap,bp=({cycle[n%len(cycle)] for n in range(1,lcm(2,len(cycle))+1,2)}
                for cycle in (a,b))
        check=compatibility(row1,row2,K,p)
        if all(check(x,y) for x,y in product(ap,bp)):
            continue
        result.append(make_constraint([a[n%len(a)] for n in indices],
                                      [b[n%len(b)] for n in indices],check))
    return result


def new_constraint(row1,row2,indices,p,depth):
    phases=[]
    unknown=[]
    for row in (row1,row2):
        values=[phase_at_odd_multiple(row,p,depth,n) for n in indices]
        phases.append(values)
        unknown.append(values.count(None))
    reps=classes(p)
    e,k=valuation_unit(K,p)
    target=e%6,-k%p

    def check(x,y):
        if x is None or y is None:
            return True
        return local_signature(p,((x[0],reps[x[1]]),(y[0],reps[y[1]]),target))

    return make_constraint(*phases,check), unknown


def no_linear_zero(row,p):
    cycle=reduction_cycle(row,p)
    inv=pow(row.c,-1,p)
    return all(q is None or (q[0]*inv+1)%p for q in
               (cycle[n%len(cycle)] for n in range(1,lcm(2,len(cycle))+1,2)))


def ramified_extra_constraint(row1,row2,indices,p,depth):
    ramified_left = row1.c%p == 0
    unit_or_quadratic = row2 if ramified_left else row1
    ramified = row1 if ramified_left else row2
    assert ramified.c%p==0 and unit_or_quadratic.c%p and K%p
    assert no_linear_zero(unit_or_quadratic,p)
    expected=(0,unit_class(p,K))
    values=[phase_at_odd_multiple(unit_or_quadratic,p,depth,n) for n in indices]
    unrestricted=[0]*len(indices)
    if ramified_left:
        output=make_constraint(unrestricted,values,lambda _,b: b is None or b == expected)
        unknown=[0,values.count(None)]
    else:
        output=make_constraint(values,unrestricted,lambda a,_: a is None or a == expected)
        unknown=[values.count(None),0]
    return output,unknown


def count_window(row1,row2,bound,depth):
    indices=range(1,bound+1,2)
    mask0=(1<<len(indices))-1
    old=old_constraints(row1,row2,indices)
    refined=[new_constraint(row1,row2,indices,p,depth) for p in DEEP_PRIMES]
    refined.extend(ramified_extra_constraint(row1,row2,indices,p,depth) for p in RAMIFIED_EXTRA_PRIMES)
    counts=[0]*(1+len(refined))
    first=None
    for i,n in enumerate(indices):
        mask=mask0
        for sequence,options in old:
            mask &= options[sequence[i]]
            if not mask:
                break
        if not mask:
            continue
        counts[0]+=mask.bit_count()
        for j,((sequence,options),_) in enumerate(refined,1):
            mask &= options[sequence[i]]
            counts[j]+=mask.bit_count()
            if not mask:
                break
        if mask and first is None:
            first=[n,2*((mask & -mask).bit_length()-1)+1]
    return {"seeds":[row1.seed,row2.seed],"counts":counts,"first_survivor":first,
            "unknown_per_arm":[r[1] for r in refined]}


def local_phase_match(p,x,y):
    if x is None or y is None:
        return True
    reps=classes(p)
    e,k=valuation_unit(K,p)
    return local_signature(p,((x[0],reps[x[1]]),(y[0],reps[y[1]]),(e%6,-k%p)))


def residue_rows_at_19(row1,row2):
    p=19
    a,b=coefficient_cycle(row1,p),coefficient_cycle(row2,p)
    check=compatibility(row1,row2,K,p)
    return sorted({i%3 for i in range(1,lcm(2,len(a))+1,2)
                   for j in range(1,lcm(2,len(b))+1,2)
                   if check(a[i%len(a)],b[j%len(b)])})


def sparse_window(bound,depth):
    row1,row2=family(3),family(42)
    assert residue_rows_at_19(row1,row2)==[0]
    assert torsion_phase(row2,73)[:2]==(3,2)
    phase73=(0,unit_class(73,K))
    step=3*73**2
    primes=sorted(set(primerange(5,100))|set(checked_factorization(K)))
    tables=[]
    for p in primes:
        a,b=coefficient_cycle(row1,p),coefficient_cycle(row2,p)
        ap,bp=({cycle[n%len(cycle)] for n in range(1,lcm(2,len(cycle))+1,2)}
                for cycle in (a,b))
        check=compatibility(row1,row2,K,p)
        # Sort the smallest allowed sets first to reduce scalar probes.
        density=sum(check(x,y) for x,y in product(ap,bp))/(len(ap)*len(bp))
        if density<1:
            tables.append((density,a,b,check))
    tables.sort(key=lambda x:x[0])
    left_at_673=(0,unit_class(673,K))
    left_at_4621=(0,unit_class(4621,K))
    rights=0
    after_valuation=0
    after_two_extra=0
    after_old=0
    after_full=0
    first=None
    candidates=[]
    for j in range(step,bound+1,2*step):
        if phase_at_odd_multiple(row2,73,depth,j)!=phase73:
            continue
        rights+=1
        ej,_=valuation_unit(j,13)
        right_phases=[phase_at_odd_multiple(row2,p,depth,j) for p in DEEP_PRIMES]
        lookups=[(a,{a0 for a0 in set(a) if check(a0,b[j%len(b)])}) for _,a,b,check in tables]
        divisor=3*13**((ej+1)%3)
        while divisor<=bound:
            for i in range(divisor,bound+1,2*divisor):
                if (i//divisor)%13==0:
                    continue
                after_valuation+=1
                if phase_at_odd_multiple(row1,673,depth,i)!=left_at_673:
                    continue
                if phase_at_odd_multiple(row1,4621,depth,i)!=left_at_4621:
                    continue
                after_two_extra+=1
                if any(seq[i%len(seq)] not in allowed for seq,allowed in lookups):
                    continue
                after_old+=1
                if all(local_phase_match(p,phase_at_odd_multiple(row1,p,depth,i),y)
                       for p,y in zip(DEEP_PRIMES,right_phases)):
                    after_full+=1
                    pair=[i,j]
                    candidates.append(pair)
                    if first is None or pair<first:
                        first=pair
            divisor*=13**3
    return {"bound":bound,"forced_right_divisor":step,"right_indices_after_73":rights,
            "pairs_after_valuation_congruence":after_valuation,"after_673_4621":after_two_extra,
            "after_original_finite_sieve":after_old,"after_full_new_sieve":after_full,
            "lexicographic_first":first,"surviving_index_pairs":sorted(candidates)}


def direct_phase(seed,n,p,depth):
    modulus=p**depth
    x,z=ladder(seed,n,modulus)
    if not z%p:
        if not x%p:
            raise ArithmeticError("projective readout lost its unit coordinate")
        return 0,1
    value=(1+pow(x*pow(z,-1,modulus)%modulus,3,modulus))%modulus
    if value==0:
        return None
    e,u=valuation_unit(value,p)
    return e%6,u


def division_polynomial_readout(seed,n,p,depth):
    """Independent projective readout for the retained high-index certificates."""
    row=family(seed)
    modulus=p**depth
    a,b,_=row.coefficients
    x,y=(int(q)%modulus for q in row.point)
    psi_two=2*y%modulus
    inv=pow(psi_two,-1,modulus)

    @cache
    def psi(i):
        if i==0:
            return 0
        if i==1:
            return 1
        if i==2:
            return psi_two
        if i==3:
            return (3*x**4+4*a*x**3+6*b*x*x-b*b)%modulus
        if i==4:
            return psi_two*(2*x**6+4*a*x**5+10*b*x**4-10*b*b*x*x-4*a*b*b*x-2*b**3)%modulus
        m=i//2
        if i%2:
            return (psi(m+2)*psi(m)**3-psi(m-1)*psi(m+1)**3)%modulus
        return psi(m)*inv*(psi(m+2)*psi(m-1)**2-psi(m-2)*psi(m+1)**2)%modulus

    z=psi(n)**2%modulus
    return (x*z-psi(n-1)*psi(n+1))%modulus,row.c*z%modulus


def finish_sparse_candidates(pairs,cap,depth):
    left,right=family(3),family(42)
    result=[]
    for n,m in pairs:
        bad=None
        for p in primerange(5,cap+1):
            if p==7 or left.c*right.c%p==0:
                continue
            a,b=direct_phase(3,n,p,1),direct_phase(42,m,p,1)
            if a is not None and b is not None and p>=421 and K%p:
                continue
            if a is None:
                a=direct_phase(3,n,p,depth)
            if b is None:
                b=direct_phase(42,m,p,depth)
            if a is None or b is None:
                continue
            e,k=valuation_unit(K,p)
            sig=(a,b,(e%6,-k%p))
            if not local_signature(p,sig):
                modulus=p**depth
                for seed,index in ((3,n),(42,m)):
                    x,z=ladder(seed,index,modulus)
                    u,v=division_polynomial_readout(seed,index,p,depth)
                    assert (u%p or v%p) and (x*v-z*u)%modulus==0
                bad={"prime":p,"valuation_classes_and_units":sig}
                break
        result.append({"indices":[n,m],"first_obstruction":bad})
    return {"prime_cap":cap,"precision":depth,"pairs":result,
            "undecided":sum(row["first_obstruction"] is None for row in result)}


def eliminate_ramified_pair():
    p=97
    row1,row2=family(6),family(21)
    order=len(reduction_cycle(row2,p))
    inv=pow(row2.c,-1,p)
    observed=set()
    for n in range(1,lcm(2,order)+1,2):
        point=reduction_cycle(row2,p)[n%order]
        if point is not None:
            observed.add(point[0]*inv%p)
    assert p-1 not in observed and row1.c%p==0 and row2.c%p
    e,k=valuation_unit(K,p)
    _,u=valuation_unit(row1.seed**6+1,p)
    ratio=pow(u*pow(k,-1,p)%p,(p-1)//2,p)
    assert e==1 and ratio==p-1
    return {"seeds":[6,21],"prime":p,"unit_ratio_legendre":-1,
            "other_arm_period":order,"other_arm_square_ratios":sorted(observed),
            "K_valuation":e,"status":"all_indices_excluded"}


def eliminate_3_14():
    row1,row2=family(3),family(14)
    p=19
    a,b=coefficient_cycle(row1,p),coefficient_cycle(row2,p)
    check=compatibility(row1,row2,K,p)
    left_mod3=sorted({i%3 for i in range(1,lcm(2,len(a))+1,2)
                     for j in range(1,lcm(2,len(b))+1,2)
                     if check(a[i%len(a)],b[j%len(b)])})
    assert left_mod3==[0]
    p=13
    j,e,u=torsion_phase(row1,p)
    assert j==3 and e%2==0 and valuation_unit(K,p)[0]%2==1
    b=coefficient_cycle(row2,p)
    other={b[n%len(b)] for n in range(1,lcm(2,len(b))+1,2)}
    assert other=={2} and pow(-u*pow(2,-1,p)%p,(p-1)//2,p)==p-1
    return {"seeds":[3,14],"prime_for_index":19,"left_mod3":left_mod3,
            "prime_for_unit_class":p,"left_unit_at_half_period":u,"right_unit_residues":sorted(other),
            "negated_unit_ratio_legendre":-1,"status":"all_indices_excluded"}


def controls():
    for i in (3,14,21,42):
        row=family(i)
        for p in DEEP_PRIMES:
            for n in (1,3,5,7,9,11,13):
                a=exact_ratio(row,n)**2
                modulus=p**3
                x,z=ladder(i,n,modulus)
                assert (x*a.denominator-z*a.numerator)%modulus==0 and (x%p or z%p)
                e,u=valuation_unit(a.numerator**3+a.denominator**3,p)
                direct=phase_at_index(row,p,3,n%deep_period(row,p,3))
                assert direct==(None if e>=3 else (e%6,unit_class(p,u)))
                decoded=phase_at_odd_multiple(row,p,3,n)
                assert decoded is None or decoded==(e%6,unit_class(p,u))
    # Independently confirm nontrivial valuation growth at three p-divisible multipliers.
    for seed,p,j in ((3,13,3),(42,13,3),(14,97,3)):
        row=family(seed)
        n=p*j
        d=12
        modulus=p**d
        x,z=ladder(seed,n,modulus)
        u=(1+pow(x*pow(z,-1,modulus)%modulus,3,modulus))%modulus
        e,v=valuation_unit(u,p)
        assert phase_at_odd_multiple(row,p,3,n)==(e%6,unit_class(p,v))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound",type=int,default=262143)
    parser.add_argument("--depth",type=int,default=3)
    parser.add_argument("--sparse-bound",type=int,default=0)
    parser.add_argument("--finish-primes",type=int,default=50000)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    if args.bound<1 or args.depth<1 or args.sparse_bound<0:
        parser.error("positive bounds required")
    controls()
    initial=[]
    for seed in (3,14,42):
        for p in DEEP_PRIMES+RAMIFIED_EXTRA_PRIMES:
            if family(seed).c%p==0:
                continue
            reading=torsion_phase(family(seed),p)
            if reading is not None:
                j,v,u=reading
                initial.append({"seed":seed,"prime":p,"odd_half_period":j,"valuation":v,"unit_mod_p":u})
    result={"maximum_odd_index":args.bound,"precision_for_linear_factor":args.depth,
            "quadratic_factor_phases":initial,
            "primes_in_order":DEEP_PRIMES+RAMIFIED_EXTRA_PRIMES,
            "all_index_obstructions":[eliminate_ramified_pair(),eliminate_3_14()],
            "windows":[count_window(family(3),family(42),args.bound,args.depth)]}
    if args.sparse_bound:
        assert sparse_window(args.bound,args.depth)["after_full_new_sieve"]==result["windows"][0]["counts"][-1]
        result["sparse_window"]=sparse_window(args.sparse_bound,args.depth)
        result["sparse_finishing"]=finish_sparse_candidates(
            result["sparse_window"]["surviving_index_pairs"],args.finish_primes,args.depth)
    text=json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.out:
        args.out.write_text(text,encoding="utf-8",newline="\n")
    else:
        print(text,end="")


if __name__=="__main__":
    main()
