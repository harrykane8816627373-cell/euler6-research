#!/usr/bin/env python3
"""Generate right norm phases against an independent pool of left sixth classes."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, nthroot_mod, primerange

from audit_reverse_square_fibres import signed_cube_sums
from construct_gaussian_cubic_bridge import norm as gaussian_norm
from descend_four_block_difference import factored
from search_elliptic_quadruples import certify_candidate, multiples, pencil, reconstruct, residual_candidates
from sieve_gaussian_ratio_lattices import integer_signature, split_unit
from verify_eisenstein_lifts import (UNITS, conjugate, multiply as eisenstein_multiply,
                                    norm as eisenstein_norm, power as eisenstein_power, split_factor)
from verify_joint_norm_cubic_seeds import (eisenstein_images, eisenstein_sixths,
                                           gaussian_seeds, gaussian_squared_images)
from verify_joint_residuals import descend, local_failure, positive_integer_cube_pairs


DATA = Path(__file__).with_name("data")
MODULI = ((13,13),(2,16),(3,27),(7,7),(11,11),(19,19),(31,31),(5,5))
PROBES = (2,3,7,5,11,13,19,31,43,61,79,109)


def low_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


@cache
def inverse_eisenstein_table(p,modulus):
    """Index eta by primitive target z whenever eta*delta^6=z modulo modulus."""
    table = [0]*(modulus*modulus)
    sixths = [z for z in eisenstein_sixths(modulus) if z[0]%p or z[1]%p]
    for u,v in product(range(modulus),repeat=2):
        bit = 1 << (modulus*u+v)
        for a,b in sixths:
            x,y = (u*a-v*b)%modulus,(u*b+v*(a-b))%modulus
            if x%p or y%p:
                table[modulus*x+y] |= bit
    return table


@cache
def right_tags(g,p,modulus):
    table = inverse_eisenstein_table(p,modulus)
    mask = 0
    for x,y in gaussian_squared_images(g,p,modulus):
        mask |= table[modulus*x+y]
    return mask


def in_mask(eta,mask,modulus):
    a,b = eta
    return bool((mask >> (modulus*(a%modulus)+b%modulus)) & 1)


def combine_signature(left,right,p):
    e,u = left
    f,v = right
    modulus = 8 if p==2 else 9 if p==3 else p
    return (e+f)%6,u*v%modulus


def signature(n):
    return tuple(integer_signature(n,p) for p in PROBES)


def combined_key(left,right):
    return tuple(combine_signature(u,v,p) for u,v,p in zip(left,right,PROBES))


@cache
def observed_norm_classes(p,modulus):
    """None is an unknown class, retained when the unit digits are unreadable."""
    unit_precision = 8 if p==2 else 9 if p==3 else p
    result = []
    for u,v in product(range(modulus),repeat=2):
        value = eisenstein_norm((u,v))%modulus
        available = False
        if value:
            e,_ = split_unit(value,p)
            available = modulus//p**e>=unit_precision
        result.append(integer_signature(value,p) if available else None)
    return tuple(result)


@cache
def backwards_mask(p,modulus,linear_class,possible_left_classes):
    return sum(1 << i for i,q in enumerate(observed_norm_classes(p,modulus))
               if q is None or combine_signature(linear_class,q,p) in possible_left_classes)


def phase_masks(g,L,left_columns=None):
    masks = []
    for p,m in MODULI:
        forward = right_tags(tuple(t%m for t in g),p,m)
        backward = forward
        if left_columns is not None:
            backward &= backwards_mask(p,m,integer_signature(L,p),frozenset(left_columns[p]))
        masks.append((m,backward,forward))
    return masks


def positive_parameters(mask,modulus,bound):
    """Enumerate eta=(u,v) with 1<=v<=u<=bound from the permitted residue classes."""
    for tag in low_bits(mask):
        a,b = divmod(tag,modulus)
        for u in range(a or modulus,bound+1,modulus):
            for v in range(b or modulus,u+1,modulus):
                yield u,v


def crt_parameters(first,second,bound):
    """Combine the permitted residues in each coordinate before generating eta."""
    m,a_mask,_ = first
    n,b_mask,_ = second
    inverse = pow(m,-1,n)
    stride = m*n
    for u in range(-bound,bound+1):
        a_row = (a_mask >> ((u%m)*m)) & ((1<<m)-1)
        b_row = (b_mask >> ((u%n)*n)) & ((1<<n)-1)
        for a,b in product(low_bits(a_row),low_bits(b_row)):
            v = a+m*((b-a)*inverse%n)
            start = -bound+(v+bound)%stride
            for candidate in range(start,bound+1,stride):
                if u or candidate:
                    yield u,candidate


def sixth_scale(n,d):
    common = gcd(n,d)
    u,exact_u = integer_nthroot(n//common,6)
    v,exact_v = integer_nthroot(d//common,6)
    return Fraction(int(u),int(v)) if exact_u and exact_v else None


def unit_mask(n):
    return int(n%2!=0) | (int(n%3!=0)<<1) | (int(n%7!=0)<<2)


def left_box(bound):
    powers = [n**6 for n in range(bound+1)]
    masks = [unit_mask(n) for n in range(bound+1)]
    for F in range(2,bound+1):
        if masks[F]!=7:
            continue
        for A,B,C in combinations_with_replacement(range(1,F),3):
            if masks[A]&masks[B] or (masks[A]|masks[B])&masks[C] or gcd(F,A,B,C)!=1:
                continue
            K = powers[F]-powers[A]-powers[B]-powers[C]
            if K>0 and local_failure(K,{}) is None:
                yield (F,A,B,C),K,("box",F,A,B,C)


def independent_left(bound,archive_count,left_input):
    for row in left_box(bound):
        yield row
    if archive_count:
        for c in residual_candidates(DATA/"seven_term_seeds.csv",archive_count,Counter()):
            yield c.coordinates,c.residual,("elliptic",*c.seed,c.multiple)
    if left_input:
        items = json.loads(left_input.read_text(encoding="utf-8"))
        for i,row in enumerate(items):
            if not isinstance(row,list) or len(row)!=4 or any(type(t) not in (int,str) for t in row):
                raise ValueError(f"left row {i} must contain four exact rationals")
            values = tuple(map(Fraction,row))
            scale = lcm(*(t.denominator for t in values))
            integers = tuple(int(t*scale) for t in values)
            common = gcd(*integers)
            if min(integers)<=0:
                raise ValueError(f"left row {i} has a nonpositive coordinate")
            F,A,B,C = (t//common for t in integers)
            K = F**6-A**6-B**6-C**6
            if K<=0:
                raise ValueError(f"left row {i} has no positive residual")
            yield (F,A,B,C),K,("custom",i)


def evaluate_match(g,eta,L,Q,left_rows,cube_denominators):
    D = L*Q
    matches = [(coordinates,identifier,scale) for coordinates,K,identifier in left_rows
               if (scale:=sixth_scale(K,D)) is not None]
    if not matches:
        return {"status":"only_local_same_class"}
    L_factors,Q_factors = factored(L),factored(Q)
    factors = dict(L_factors+Q_factors)
    if any(e>=6 for e in factors.values()):
        return {"status":"outside_sixth_free_chart"}
    if local_failure(D,factors):
        return {"status":"global_local_test_failed"}
    stage,classes = descend(factors)
    if stage!="unresolved":
        return {"status":stage}
    if not any(row["linear"]==L and tuple(row["seed"])==eta and row["extra_prime"] is None
               for row in classes):
        return {"status":"generated_phase_fails_support"}
    exact = []
    for coordinates,identifier,scale in matches:
        witness = {"left":identifier,"common_scale":str(scale)}
        if all(g) and g[0]**6+g[1]**6==D:
            pair = tuple(scale*abs(t) for t in g)
            witness["integer_counterexample"] = certify_candidate(tuple(map(Fraction,coordinates)),pair)
        exact.append(witness)
    cubics = [[str(Fraction(u,q)),str(Fraction(v,q))]
              for u,v,q in signed_cube_sums(D,factors,cube_denominators) if v>0]
    return {"status":"exact_same_sixth_class","D":D,"gaussian":g,"eisenstein":eta,
            "exact":exact,"positive_rational_cubic_pairs":cubics}


def index_rows(rows):
    index = defaultdict(list)
    columns = defaultdict(set)
    for key,coordinates,K,identifier in rows:
        index[key].append((coordinates,K,identifier))
        for p,item in zip(PROBES,key):
            columns[p].add(item)
    return index,columns


def gaussian_norm_classes(g,L,p):
    """Return a necessary D class when all primitive images have unit Eisenstein norm."""
    modulus = 16 if p==2 else 27 if p==3 else p
    norms = {eisenstein_norm(z)%modulus for z in gaussian_squared_images(g,p,modulus)}
    if any(n%p==0 for n in norms):
        return None
    return {combine_signature(integer_signature(L,p),integer_signature(n,p),p) for n in norms}


def restrict_left_by_gaussian(g,L,index):
    remaining = set(index)
    steps = []
    for i,p in enumerate(PROBES):
        classes = gaussian_norm_classes(g,L,p)
        if classes is None:
            continue
        kept = {k for k in remaining if k[i] in classes}
        if kept!=remaining:
            steps.append((p,len(remaining)-len(kept)))
        remaining = kept
        if not remaining:
            break
    return remaining,steps


def gauss_from_left_support(left_rows,bound):
    primes = tuple(int(p) for p in primerange(2,bound+1) if p==2 or p%4==1)
    supports = set()
    for _,_,K,_ in left_rows:
        exponents = [(p,split_unit(K,p)[0]%6) for p in primes if K%p==0]
        eligible = [(p,e) for p,e in exponents if e and (p!=2 or e==1)]
        supports.update((pe,) for pe in eligible)
        supports.update(combinations(eligible,2))
    for support in sorted(supports):
        phases = {tuple(sorted(map(abs,g),reverse=True)) for g in gaussian_seeds(support)}
        for g in sorted(phases):
            assert gcd(*g)==1
            yield g,support


def gaussian_parameters(left_rows,gauss_bound,support_bound):
    seen = set()
    for a in range(1,gauss_bound+1):
        for b in range(a+1):
            if gcd(a,b)!=1:
                continue
            g = a,b
            factors = factored(gaussian_norm(g))
            if any(e>=6 for _,e in factors):
                continue
            seen.add(g)
            yield g,factors,"coordinate_box"
    for g,factors in gauss_from_left_support(left_rows,support_bound):
        if g not in seen:
            seen.add(g)
            yield g,factors,"left_support"


@cache
def eis_from_support(factors):
    seeds = {(1,0)}
    for p,e in factors:
        pi,_ = split_factor(p)
        options = (eisenstein_power(pi,e),eisenstein_power(conjugate(pi),e))
        seeds = {eisenstein_multiply(w,z) for w in seeds for z in options}
    phases = {eisenstein_multiply(w,unit) for w in seeds for unit in UNITS}
    assert all(eisenstein_norm(eta)==prod(p**e for p,e in factors) for eta in phases)
    return phases


def eisenstein_parameters(masks,left_index,L,bound,support_primes):
    yield from ((eta,"crt") for eta in crt_parameters(masks[0],masks[1],bound))
    supports = set()
    if not support_primes:
        return
    for rows in left_index.values():
        for _,K,_ in rows:
            eligible = [(p,e) for p,e in support_primes(K) if L%p]
            supports.update((pe,) for pe in eligible)
            supports.update(combinations(eligible,2))
    for factors in sorted(supports):
        for eta in sorted(eis_from_support(factors)):
            if max(map(abs,eta))>bound:
                yield eta,"left_support"


def run(left_bound,archive_count,gauss_bound,eisen_bound,cube_bound,left_input,support_bound,eis_support_bound,feedback):
    left_rows = []
    left_counts = Counter()
    for coordinates,K,identifier in independent_left(left_bound,archive_count,left_input):
        left_rows.append((signature(K),coordinates,K,identifier))
        left_counts[identifier[0]] += 1
    if not left_rows:
        raise ValueError("the left bounds leave an empty local table")

    @cache
    def index_for_linear(factors):
        compatible = []
        for key,coordinates,K,identifier in left_rows:
            if all(split_unit(K,p)[0]%6==e for p,e in factors):
                compatible.append((key,coordinates,K,identifier))
        index,columns = index_rows(compatible)
        prefixes = [{k[:depth] for k in index} for depth in range(3,len(PROBES)+1)]
        return index,columns,prefixes

    split_primes = tuple(int(p) for p in primerange(13,eis_support_bound+1) if p%12==1)

    @cache
    def eis_support(K):
        exponents = ((p,split_unit(K,p)[0]%6) for p in split_primes if K%p==0)
        return tuple((p,e) for p,e in exponents if e)

    counts = Counter({"common_full_local_key":0,"exact_same_sixth_class":0,
                      "passed_right_crt":0,"passed_right_left_support":0})
    prefix_failures = Counter()
    feedback_failures = Counter()
    examples = []
    nearest = []
    cube_denominators = [factorint(q) for q in range(1,cube_bound+1)]
    for g,factors,source in gaussian_parameters(left_rows,gauss_bound,support_bound):
        L = gaussian_norm(g)
        counts["gaussian_"+source] += 1
        left_index,left_columns,prefixes = index_for_linear(factors)
        if not left_index:
            counts["gaussian_parameters_without_left_support"] += 1
            continue
        if feedback:
            kept,steps = restrict_left_by_gaussian(g,L,left_index)
            for p,removed in steps:
                feedback_failures[p] += removed
            if not kept:
                counts["gaussian_parameters_without_full_feedback"] += 1
                continue
            if steps:
                rows = ((key,c,K,i) for key,source_rows in left_index.items()
                        if key in kept for c,K,i in source_rows)
                left_index,left_columns = index_rows(rows)
                prefixes = [{k[:depth] for k in left_index} for depth in range(3,len(PROBES)+1)]
        Lkey = signature(L)
        masks = phase_masks(g,L,left_columns)
        _,start,forward = masks[0]
        counts["initial_forward_residue_classes"] += forward.bit_count()
        counts["initial_bidirectional_residue_classes"] += start.bit_count()
        if not all(mask for _,mask,_ in masks):
            continue
        for eta,eta_source in eisenstein_parameters(masks,left_index,L,eisen_bound,eis_support if split_primes else None):
            counts["eisenstein_"+eta_source] += 1
            first_remaining = 2 if eta_source=="crt" else 0
            if any(not in_mask(eta,mask,m) for m,mask,_ in masks[first_remaining:]):
                continue
            counts["all_phase_and_left_column_tests"] += 1
            counts["passed_right_"+eta_source] += 1
            Q = eisenstein_norm(eta)
            if gcd(*eta)!=1 or gcd(L,Q)!=1 or Q%3==0:
                continue
            if L==Q==1:
                counts["trivial_sixth_class"] += 1
                continue
            counts["primitive_and_disjoint_support"] += 1
            key = combined_key(Lkey,signature(Q))
            if key[:3] not in prefixes[0]:
                prefix_failures["2,3,7"] += 1
                continue
            counts["common_2_3_7_key"] += 1
            if key not in left_index:
                for depth,values in enumerate(prefixes[1:],4):
                    if key[:depth] not in values:
                        prefix_failures[str(PROBES[depth-1])] += 1
                        candidate_key,identifier = next((k,rows[0][2]) for k,rows in left_index.items()
                                                        if k[:depth-1]==key[:depth-1])
                        nearest.append((-depth,g,eta,source,eta_source,identifier,
                                        candidate_key[depth-1],key[depth-1]))
                        break
                continue
            counts["common_full_local_key"] += 1
            outcome = evaluate_match(g,eta,L,Q,left_index[key],cube_denominators)
            counts[outcome["status"]] += 1
            if "exact" in outcome:
                examples.append(outcome)
    return {"left_bounds":{"integer_box":left_bound,"elliptic_index_count":archive_count},
            "left_sources":dict(left_counts),"left_distinct_keys":len({r[0] for r in left_rows}),
            "right_bounds":{"gaussian":gauss_bound,"signed_eisenstein":eisen_bound,
                            "gaussian_support_primes":support_bound,"eisenstein_support_primes":eis_support_bound,
                            "left_support_size":2},
            "phase_moduli":MODULI,"join_primes":PROBES,"stages":dict(counts),
            "gaussian_feedback":{"enabled":feedback,"discarded_left_key_associations":dict(feedback_failures)},
            "cube_denominator_bound_after_exact_join":cube_bound,
            "first_failed_shared_class":dict(prefix_failures),
            "longest_partial_matches":[{"gaussian":g,"eisenstein":eta,"gaussian_source":source,
                                        "eisenstein_source":eta_source,"left":identifier,
                                        "first_failed_prime":PROBES[-negative_depth-1],
                                        "left_class":left_class,"right_class":right_class}
                                       for negative_depth,g,eta,source,eta_source,identifier,left_class,right_class
                                       in sorted(nearest)[:10]],
            "exact_matches":examples}


def match_control(D,L,g,eta):
    # This tests the scalar and backward-class machinery, without treating D as
    # a residual of the original equation.
    left = D*7**6
    columns = {p:{integer_signature(left,p)} for p in PROBES}
    assert all(in_mask(eta,mask,m) for m,mask,_ in phase_masks(g,L,columns))
    assert combined_key(signature(L),signature(eisenstein_norm(eta)))==signature(D)==signature(left)
    assert sixth_scale(left,D)==7 and sixth_scale(D,left)==Fraction(1,7)
    for p in PROBES:
        allowed = gaussian_norm_classes(g,L,p)
        assert allowed is None or integer_signature(left,p) in allowed


def eisenstein_denominator_control():
    q = 13
    q6 = q**6
    X = int(min(nthroot_mod(-1,6,q6,all_roots=True)))
    Y = 1
    L = X*X+Y*Y
    D,residue = divmod(X**6+Y**6,q6)
    assert residue==0
    pi,_ = split_factor(q)
    for factor in (pi,conjugate(pi)):
        delta6 = eisenstein_power(factor,6)
        coordinates = eisenstein_multiply((X*X,Y*Y),conjugate(delta6))
        if all(x%q6==0 for x in coordinates):
            eta = tuple(x//q6 for x in coordinates)
            break
    else:
        raise ArithmeticError("no Eisenstein cancellation at 13")
    assert eisenstein_norm(eta)*L==D
    assert eisenstein_multiply(eta,delta6)==(X*X,Y*Y)
    match_control(D,L,(X,Y),eta)
    return {"sixth_pair":[str(Fraction(X,q)),str(Fraction(Y,q))],
            "gaussian":(X,Y),"eisenstein":eta,"D":D,"quotient_prime":q}


def controls():
    # Check the inverted tables against the forward criterion, including zero divisors.
    for p,m in ((5,5),(7,7),(2,16)):
        for g in ((1,0),(3,2),(1,1)):
            mask = right_tags(g,p,m)
            expected = gaussian_squared_images(g,p,m)
            for eta in product(range(m),repeat=2):
                assert in_mask(eta,mask,m)==bool(expected&eisenstein_images(eta,m))
    assert right_tags((1,0),5,5).bit_count()==12
    seed,index = (337075,26460,7602,64638),13
    curve = pencil(*seed)
    k2 = curve.k**2
    point = next(P for i,P in multiples((2*k2+1,k2*(k2+1),0),curve.point,index) if i==index)
    F,A,B,C = reconstruct(curve,point)
    K = F**6-A**6-B**6-C**6
    classes = sorted(gaussian_norm_classes((12,7),193,109))
    assert integer_signature(K,109)==(0,64) and (0,64) not in classes
    g = (3,2)
    m,n = 13,16
    first,second = (m,right_tags(g,13,m),0),(n,right_tags(g,2,n),0)
    baseline = {eta for eta in positive_parameters(first[1],m,220) if in_mask(eta,second[1],n)}
    exact_crt = {eta for eta in crt_parameters(first,second,220) if 1<=eta[1]<=eta[0]}
    assert exact_crt==baseline
    # Both controls use a genuine target with all ring representations available.
    verified = []
    for X,Y,q in ((117,44,5),(88,57,1)):
        D = (X**6+Y**6)//q**6
        Lnorm = (X*X+Y*Y)//q**6
        eta = X*X,Y*Y
        assert X**6+Y**6==D*q**6 and (X*X+Y*Y)==Lnorm*q**6
        assert gaussian_norm((X,Y))*eisenstein_norm(eta)==D*q**6
        candidates = [g for g in gaussian_seeds(factored(Lnorm))
                      if all(in_mask(eta,mask,m) for m,mask,_ in phase_masks(g,Lnorm))]
        assert candidates and eisenstein_norm(eta)*Lnorm==D
        canonical = next(g for g in candidates if 0<=g[1]<=g[0] and g[0]>0)
        match_control(D,Lnorm,canonical,eta)
        pairs = list(positive_integer_cube_pairs(D,dict(factored(D))))
        rational_pairs = []
        if q==1:
            assert (3441,7708) in pairs
        else:
            factors = dict(factored(D))
            rows = signed_cube_sums(D,factors,[factorint(t) for t in range(1,q*q+1)])
            rational_pairs = [[str(Fraction(u,d)),str(Fraction(v,d))] for u,v,d in rows if v>0]
            assert [str(Fraction(X*X,q*q)),str(Fraction(Y*Y,q*q))] in rational_pairs
        verified.append({"sixth_pair":[str(Fraction(X,q)),str(Fraction(Y,q))],
                         "gaussian_options":candidates,"eisenstein":eta,"D":D,
                         "positive_integer_cubic_pairs":pairs,"positive_rational_cubic_pairs":rational_pairs})
    excluded = []
    for eta in ((13024,9025),(14620,4761)):
        L = sum(eta)
        candidates = gaussian_seeds(factored(L))
        for p,m in MODULI:
            kept = tuple(g for g in candidates if in_mask(eta,right_tags(tuple(x%m for x in g),p,m),m))
            if not kept:
                excluded.append({"eta":eta,"linear":L,"first_excluding_modulus":m})
                break
            candidates = kept
        else:
            raise ArithmeticError("negative control escaped its aligned phase obstruction")
    return {"mod_5_independent_eta_count_for_g_1_0":12,
            "gaussian_feedback_control":{"gaussian":(12,7),"left":("elliptic",*seed,index),
                                         "prime":109,"left_class":(0,64),"possible_classes":classes},
            "inversion_controls":verified,"eisenstein_nonunit_control":eisenstein_denominator_control(),
            "excluded_before_cubic_values":excluded}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left-box",type=int,default=90)
    parser.add_argument("--ellipse-count",type=int,default=9)
    parser.add_argument("--left-input",type=Path)
    parser.add_argument("--support-primes",type=int,default=211)
    parser.add_argument("--eisenstein-support-primes",type=int,default=997)
    parser.add_argument("--gaussian",type=int,default=36)
    parser.add_argument("--eisenstein",type=int,default=180)
    parser.add_argument("--cube-denominator",type=int,default=25)
    parser.add_argument("--gaussian-feedback",action="store_true")
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    if (min(args.gaussian,args.eisenstein,args.cube_denominator)<1 or
            min(args.left_box,args.ellipse_count,args.support_primes,args.eisenstein_support_primes)<0):
        parser.error("right bounds must be positive and left bounds nonnegative")
    result = run(args.left_box,args.ellipse_count,args.gaussian,args.eisenstein,args.cube_denominator,
                 args.left_input,args.support_primes,args.eisenstein_support_primes,args.gaussian_feedback)
    result["controls"] = controls()
    output = json.dumps(result,indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
