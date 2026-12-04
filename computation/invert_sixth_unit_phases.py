"""Invert one- or two-unit phases to complete small sums of sixth powers."""
from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement

from sympy import integer_nthroot, nthroot_mod

from audit_exact_square_frontiers import integral_triple_obstructions
from verify_four_residual import integral_local_obstructions

PLACES=((2,8),(3,9),(7,7),(13,13),(19,19),(31,31),(37,37),(43,43),
        (61,61),(67,67),(73,73),(79,79),(97,97),(103,103),(109,109),
        (127,127),(139,139),(151,151),(163,163),(223,223))


@cache
def unit_counts(prime,modulus,terms):
    units={pow(t,6,modulus) for t in range(1,modulus) if t%prime}
    masks=[0]*modulus
    sums={0}
    for count in range(terms+1):
        for r in sums:
            masks[r]|=1<<count
        sums={(r+s)%modulus for r in sums for s in units}
    return tuple(masks)


def choices(target,terms):
    for p,m in PLACES:
        count=unit_counts(p,m,terms)[target%m]
        if target%p**6:
            count &= ~1
        yield p,count


@lru_cache(maxsize=2)
def sixth_powers(bound):
    return tuple(x**6 for x in range(bound+1))


def upper(target,terms):
    return int(integer_nthroot(max(0,target-terms+1),6)[0])


def unit_roots(target,p):
    modulus=p**6
    if p in (2,3):
        return [r for r in range(1,modulus) if r%p and (r**6-target)%modulus==0]
    return [int(r) for r in nthroot_mod(target,6,modulus,all_roots=True) if r%p]


# Test z and the residual together. A row of bits repeats with period m.
# Include prime powers to distinguish ramified unit classes and zero.
WINDOW=8192
SIEVE_MODULI=(64,729,49,13,19,31,37,43,61,67,73,79,97,103,109,127,139,
              151,157,163,181,193,199,211,223,229,241,271,277,283,307,313)

@cache
def residue_rows(modulus,remaining):
    powers=[pow(i,6,modulus) for i in range(modulus)]
    images=set(powers)
    allowed=images if remaining==1 else {(a+b)%modulus for a in images for b in images}
    repeat=((1<<(modulus*((WINDOW+2*modulus-1)//modulus)))-1)//((1<<modulus)-1)
    rows=[]
    for target in range(modulus):
        bits=sum(1<<i for i,value in enumerate(powers) if (target-value)%modulus in allowed)
        rows.append((bits.bit_count(),bits*repeat))
    return rows


def possible_least(target,terms,bound):
    filters=[]
    for modulus in SIEVE_MODULI:
        count,bits=residue_rows(modulus,terms-1)[target%modulus]
        if not count:
            return
        if count<modulus:
            filters.append((count/modulus,modulus,bits))
    filters.sort()
    for first in range(1,bound+1,WINDOW):
        mask=(1<<min(WINDOW,bound-first+1))-1
        for _,modulus,bits in filters:
            mask &= bits>>(first%modulus)
            if not mask:
                break
        while mask:
            bit=mask&-mask
            mask-=bit
            yield first+bit.bit_length()-1


class BudgetExceeded(Exception):
    pass


class Inverter:
    def __init__(self,budget):
        self.budget=budget
        self.counts=Counter()

    def work(self,n):
        self.counts["operations"]+=n
        if self.counts["operations"]>self.budget:
            raise BudgetExceeded

    def solve(self,target,terms):
        self.counts[f"targets_with_{terms}_terms"]+=1
        if target<terms:
            return ()
        if terms==1:
            root,ok=integer_nthroot(target,6)
            return ((int(root),),) if ok else ()
        early=(integral_local_obstructions(target) if terms==4 else
               integral_triple_obstructions(target) if terms==3 else [])
        if early:
            self.counts[f"local_rejection_at_{early[0]}"]+=1
            return ()
        if terms in (2,3):
            return self.sieved_least(target,terms)
        suitable=[]
        bound=upper(target,terms)
        for p,count in choices(target,terms):
            if not count:
                self.counts[f"local_rejection_at_{p}"]+=1
                return ()
            if count<8 and count.bit_length()<=terms:
                # Estimate the number of choices of unit terms before the next stage.
                cost=(bound+1 if count&4 else 0)+(6*(1+bound//p**6) if count&2 else 0)
                suitable.append((cost,-p,p,count))
        if suitable:
            _,_,p,count=min(suitable)
            return self.by_units(target,terms,bound,p,count)
        return self.enumerate_first(target,terms,bound)

    def by_units(self,target,terms,bound,p,count):
        answers=set()
        modulus=p**6
        if count&1:
            self.counts[f"zero_units_at_{p}"]+=1
            answers.update(tuple(p*t for t in row) for row in self.solve(target//modulus,terms))
        if count&2:
            self.counts[f"one_unit_at_{p}"]+=1
            for r in unit_roots(target,p):
                for x in range(r,bound+1,modulus):
                    self.work(1)
                    y=(target-x**6)//modulus
                    assert (target-x**6)%modulus==0
                    answers.update(tuple(sorted((x,*(p*t for t in row))))
                                   for row in self.solve(y,terms-1))
        if count&4:
            self.counts[f"two_units_at_{p}"]+=1
            values=sixth_powers(bound)
            table=defaultdict(list)
            self.work(bound)
            for x in range(1,bound+1):
                if x%p:
                    table[values[x]%modulus].append(x)
            for x in range(1,bound+1):
                if x%p==0:
                    continue
                for y in table.get((target-values[x])%modulus,()):
                    if y<x:
                        continue
                    self.work(1)
                    left=target-values[x]-values[y]
                    if left<0:
                        continue
                    assert left%modulus==0
                    answers.update(tuple(sorted((x,y,*(p*t for t in row))))
                                   for row in self.solve(left//modulus,terms-2))
        return tuple(sorted(answers))

    def sieved_least(self,target,terms):
        limit=int(integer_nthroot(target//terms,6)[0])
        answers=[]
        self.counts[f"least_term_sieves_{terms}"]+=1
        self.work(1)
        for x in possible_least(target,terms,limit):
            self.work(1)
            for row in self.solve(target-x**6,terms-1):
                if row[0]>=x:
                    answers.append((x,*row))
        return tuple(answers)

    def enumerate_first(self,target,terms,bound):
        # One chosen least term is enough for coverage of all multisets.
        answers=set()
        for x in range(1,min(bound,int(integer_nthroot(target//terms,6)[0]))+1):
            self.work(1)
            for row in self.solve(target-x**6,terms-1):
                if row[0]>=x:
                    answers.add((x,*row))
        return tuple(sorted(answers))


def completion(target,terms,budget,initial_prime=None):
    search=Inverter(budget)
    try:
        if initial_prime is None:
            hits=search.solve(target,terms)
        else:
            count=dict(choices(target,terms))[initial_prime]
            if not 0<count<8 or count.bit_length()>terms:
                raise ValueError("initial prime must force at most two, and fewer than all, units")
            hits=search.by_units(target,terms,upper(target,terms),initial_prime,count)
    except BudgetExceeded:
        return {"status":"budget_exhausted","counts":dict(search.counts)}
    assert all(sum(x**6 for x in hit)==target for hit in hits)
    return {"status":"completed","counts":dict(search.counts),"hits":hits}


def controls():
    # Select an integer target with exactly two units at 19.
    units={pow(x,6,19):x for x in range(1,19)}
    rows=[(1,2,3,4),(19,38,units[7],units[11]),(7,14,21,38)]
    for row in rows:
        n=sum(x**6 for x in row)
        bound=upper(n,4)
        wanted=[t for t in combinations_with_replacement(range(1,bound+1),4) if sum(x**6 for x in t)==n]
        actual=completion(n,4,1000000)
        assert actual["status"]=="completed" and set(actual["hits"])==set(wanted)
        assert tuple(sorted(row)) in actual["hits"]
