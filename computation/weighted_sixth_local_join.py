"""Join actual double sixths to a moving third term using full local scale charts."""

from functools import cache
from itertools import product
from math import gcd

from sieve_gaussian_ratio_lattices import integer_signature


@cache
def unit_data(p):
    n=gcd(6,p-1)
    units={pow(x,6,p) for x in range(1,p)}
    representatives={}
    for t in range(1,p):
        key=pow(t,(p-1)//n,p)
        representatives.setdefault(key,t)
        if len(representatives)==n:
            break
    return units,representatives


def finite_class(u,p):
    return pow(u,(p-1)//gcd(6,p-1),p)


@cache
def allowed_scales(p,Rsig,Msig):
    phases=(0,Msig[0],Rsig[0])
    if p<=3:
        modulus=8 if p==2 else 9
        # At the least valuation, the unit part of each nonzero term is fixed.
        residues=(1,Msig[1],-Rsig[1])
        for lowest in set(phases):
            offsets=tuple((e-lowest)%6 for e in phases)
            terms=tuple(p**e*u%modulus for e,u in zip(offsets,residues))
            for active in product((False,True),repeat=3):
                if any(t and e==0 for t,e in zip(active,offsets)) and sum(
                    t*u for t,u in zip(active,terms)
                )%modulus==0:
                    return True
        return False

    if len(set(phases))>1:
        chars=(1,Msig[1],finite_class(-1,p)*Rsig[1]%p)
        minus=finite_class(-1,p)
        return any(phases[i]==phases[j] and minus*chars[i]%p==chars[j]
                   for i,j in ((0,1),(0,2),(1,2)))
    # A smooth plane sextic has genus 10 and hence a point at these primes.
    if p>421:
        return True

    units,representatives=unit_data(p)
    values=(1,representatives[Msig[1]],-representatives[Rsig[1]])
    for lowest in set(phases):
        block=[{v*u%p for u in units} for e,v in zip(phases,values) if e==lowest]
        if len(block)<2:
            continue
        if any(any(-x%p in B for x in A) for i,A in enumerate(block) for B in block[i+1:]):
            return True
        if len(block)==3:
            A,B,C=block
            if any((-x-y)%p in C for x in A for y in B):
                return True
    return False


def fails_at(R,M,p):
    return not allowed_scales(p,integer_signature(R,p),integer_signature(M,p))


def controls():
    # Literal evaluation of all affine triples for unit coefficients at small odd primes.
    for p in (5,7,13,19):
        powers={pow(x,6,p) for x in range(p)}
        units=powers-{0}
        for R,M in product(range(1,p),repeat=2):
            expected=any((a or b or c) and (a+M*b-R*c)%p==0
                         for a,b,c in product(powers,repeat=3))
            actual=allowed_scales(p,(0,finite_class(R,p)),(0,finite_class(M,p)))
            assert expected==actual and units
    for p in (2,3,5,7,13,19,37,73,97):
        M=1+7**6
        for c,s,z in ((3,1,1),(81,15,1),(15,30,1)):
            R=c**6+M*s**6
            assert z==1 and not fails_at(R,M,p)
