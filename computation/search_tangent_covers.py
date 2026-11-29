"""Construct and match the two covers of the positive tangent locus."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod
from time import perf_counter

from sympy import factorint, integer_nthroot, isprime, primerange, sqrt_mod

from search_conic_pencil import square_root
from search_elliptic_quadruples import ODD_DIFFERENCE_PRIMES
from verify_eisenstein_lifts import ONE, conjugate, evaluate
from verify_eisenstein_lifts import multiply as eisenstein_multiply
from verify_eisenstein_lifts import power as eisenstein_power
from verify_eisenstein_lifts import reduce_pair, split_factor


@lru_cache(None)
def factors(value):
    result = factorint(value)
    assert value < 2**64 and prod(p**e for p, e in result.items()) == value
    assert all(isprime(p) for p in result)
    return result


def sextic_factors(m, n):
    """Cache factorizations after the two elementary algebraic splits."""
    D = m**6 - n**6//4
    C = m**6 + n**6
    for value, parts in ((D, (m**3-n**3//2, m**3+n**3//2)),
                         (C, (m*m+n*n, m**4-m*m*n*n+n**4))):
        known_factors[value] = dict(Counter(factors(parts[0])) + Counter(factors(parts[1])))
    return D, C


known_factors = {}


def support(value):
    if value in known_factors:
        return known_factors[value]
    return factors(value)


@lru_cache(None)
def squares(modulus):
    return {x*x % modulus for x in range(modulus)}


@lru_cache(None)
def base_images(h, p):
    sq = squares(p)
    roots = {x*x % p: x for x in range(p)}
    cubes = {}
    for x in range(1, p):
        cubes.setdefault(x**3 % p, set()).add(x in sq)
    D = (h**6 - pow(4, -1, p)) % p
    left, right = set(), set()
    for s in range(p):
        B = (1+s*s) % p
        A = h*h*B % p
        fa = (1-s*s)*pow(2*h, -1, p) % p
        root = roots.get((A*A+4*fa*fa) % p)
        if root is not None:
            for H in (root, -root):
                if all((H+sign*A)*pow(2,-1,p) % p in sq for sign in (1,-1)):
                    left.add(B in sq)
        right.update(cubes.get((1+s**6)*pow(D,-1,p) % p, ()))
    return left & right


def two_classes(m, n, C):
    divisors = [1]
    for p in support(C):
        divisors += [e*p for e in divisors]
    return [e for e in divisors
            if all(pow(2*e, (p-1)//2, p) == 1 for p in factors(m) if p != 2)]


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def gaussian_prime(p):
    a, b = p, int(sqrt_mod(-1, p))
    while b*b > p:
        a, b = b, a % b
    c = isqrt(p-b*b)
    assert b*b+c*c == p
    return b, c


def orientations(D):
    result = [(1, 0)]
    for p, exponent in support(D).items():
        if exponent % 3 == 0:
            continue
        z = gaussian_prime(p)
        a, b = multiply(z,z) if exponent % 3 == 2 else z
        result = [multiply(w, v) for w in result for v in ((a,b),(a,-b))]
    return result


def passes_support(z, D):
    for p, exponent in support(D).items():
        if p % 12 != 1 or exponent % 3 == 0:
            continue
        i = int(sqrt_mod(-1,p))
        components = [(z[0] + sign*i*z[1]) % p for sign in (1,-1)]
        assert components.count(0) == 1
        if pow(max(components)*pow(2,-1,p), (p-1)//3, p) != 1:
            return False
    return True


def eisenstein_witness(D):
    """A prime forcing the cube-unit class omega^2, incompatible with parity."""
    primes = [p for p,e in support(D).items() if e % 3]
    if D % 2 == 0 or any(p % 12 == 1 for p in primes):
        return None
    return next((p for p in sorted(primes) if p % 9 in (2,5) and p != 2), None)


@lru_cache(None)
def eisenstein_cubes(modulus):
    return {eisenstein_power(pair, 3, modulus)
            for pair in product(range(modulus), repeat=2)}


def eisenstein_local(linear, K, p, modulus):
    cubes = {t**3 % modulus for t in range(modulus)}
    linear_values = {linear*t % modulus for t in cubes}
    possible = {reduce_pair(eisenstein_multiply(K, cube), modulus)
                for cube in eisenstein_cubes(modulus)}
    return any((a+b)%modulus in linear_values
               for a,b in possible if (a%p or b%p) and a in squares(modulus) and b in squares(modulus))


def eisenstein_support(linear, K, placement, inert):
    for p in inert:
        quotient = eisenstein_multiply(K, (-2,-1))
        # (omega-1)*(-2-omega) = 3, and rational units are cubes when p is inert.
        if eisenstein_power(quotient, (p*p-1)//3, p) != ONE:
            return False
    for p, direction in placement:
        root = split_factor(p)[1]
        other = (-1-root)%p
        if direction == 0:
            ratios = [evaluate(K,t,p)*pow(t-1,-1,p)%p for t in (root,other)]
            if not all(ratios) or pow(ratios[0],(p-1)//3,p) != pow(ratios[1],(p-1)//3,p):
                return False
        else:
            t = root if direction == 1 else other
            ratio = evaluate(conjugate(K),t,p)*pow(-t*linear,-1,p)%p
            if pow(ratio,(p-1)//3,p) != 1:
                return False
    return True


def eisenstein_classes(D):
    """All oriented cube classes surviving the indicated local rows."""
    exponents = {p:e%3 for p,e in support(D).items() if e%3}
    split = [(p,e) for p,e in exponents.items() if p%12 == 1]
    inert = [p for p in exponents if p%3 == 2]
    assert not exponents.keys() - {p for p,_ in split} - set(inert)
    for directions in product((0, 1, -1), repeat=len(split)):
        linear = prod(p**e for p,e in exponents.items())
        K = ONE
        for (p,e), direction in zip(split,directions):
            if direction:
                factor = split_factor(p)[0]
                if direction == -1:
                    factor = conjugate(factor)
                K = eisenstein_multiply(K,eisenstein_power(factor,e))
                linear //= p**e
        for unit in ((1,0),(0,1),(-1,-1)):
            seed = eisenstein_multiply(unit,K)
            placement = [(p,direction) for (p,_),direction in zip(split,directions)]
            if (all(eisenstein_local(linear,seed,p,modulus) for p,modulus in
                    ((2,4),(3,9),(7,7),(13,13),(19,19),(37,37)))
                    and eisenstein_support(linear,seed,placement,inert)):
                yield linear,seed


def numerator_obstruction(m):
    for p in ODD_DIFFERENCE_PRIMES:
        v = 0
        while m % p == 0:
            m //= p
            v += 1
        if v % 2:
            return p
    return None


def verify_descent_rows():
    for u,v in ((1,2),(1,4),(2,3),(3,4),(5,6),(7,8),(8,9),(12,19)):
        for denominator in (1,11):
            D = (u**6+v**6)*denominator**3
            assert list(eisenstein_classes(D))
    for p,modulus in ((3,9),(7,7)):
        sixths = {u**6 % modulus for u in range(modulus) if u%p}
        sums = sixths | {(u+v)%modulus for u,v in product(sixths,repeat=2)}
        equal_squares = {2*u*u % modulus for u in range(modulus) if u%p}
        assert all(-pow(4,-1,modulus)*b**3 % modulus not in sums for b in equal_squares)
    assert numerator_obstruction(1337) == 7


@lru_cache(None)
def projective_cubes(p, modulus):
    cubes = {x**3 % modulus for x in range(modulus)}
    directions = [(x,1) for x in range(modulus)] + [(1,y) for y in range(0,modulus,p)]
    return cubes, [(multiply(multiply(v,v),v), sum(x*x for x in v)) for v in directions]


def gaussian_images(z, p, modulus, scale=1):
    cubes, chart = projective_cubes(p,modulus)
    images = set()
    for cube, norm in chart:
        u, v = multiply(z,cube)
        if u % modulus in cubes and v % modulus in cubes and (u % p or v % p):
            images.add(norm*scale % p in squares(p))
    return images


def two_images(m, n, e, p):
    """B modulo squares on a good inert prime, including x=0 and infinity."""
    sq = squares(p)
    A, C = m**6 % p, (m**6+n**6) % p
    result = set()
    for i,j in [(i,1) for i in sq] + [(1,0)]:  # i,j are squared chart coordinates
        if (e*i+A*j)*pow(2,-1,p) % p not in sq:
            continue
        if (e*i+C*j)*pow(2*e,-1,p) % p not in sq:
            continue
        if j == 0:
            B = e
        elif i == 0:
            B = C*e
        else:
            x = e*i % p
            B = (x*x+2*A*x+A*C)*x % p  # differs by a unit square from B/a^2
        if B % p:
            result.add(B % p in sq)
    return result


def descend(m,n,primes):
    D, C = m**6-n**6//4, m**6+n**6
    es = two_classes(m,n,C)
    ds = []
    for z in orientations(D):
        if passes_support(z,D) and all(gaussian_images(z,p,k) for p,k in
                                        ((3,9),(7,7),(13,13),(19,19),(37,37))):
            ds.append(z)
    pairs = set(product(es,ds))
    initial = len(pairs)
    for p in primes:
        if not pairs or m*n*C*D % p == 0:
            continue
        left = {e: two_images(m,n,e,p) for e in es}
        right = {}
        for z in ds:
            c, exact = integer_nthroot(D//(z[0]**2+z[1]**2), 3)
            assert exact and c**3*(z[0]**2+z[1]**2) == D
            right[z] = gaussian_images(z,p,p,int(c))  # c and 1/c have the same square class
        pairs = {(e,z) for e,z in pairs if left[e] & right[z]}
    return es, ds, initial, pairs


def rational_search(m,n,height):
    h = Fraction(m,n)
    D = h**6-Fraction(1,4)
    left, right, hits = [], [], set()
    for b in range(1,height+1):
        for c in range(1,b+1):
            if gcd(b,c) != 1:
                continue
            w = Fraction(c,b)
            value = (1+w**6)/D
            num, exact_num = integer_nthroot(value.numerator,3)
            den, exact_den = integer_nthroot(value.denominator,3)
            if exact_num and exact_den:
                right.append((w,Fraction(int(num),int(den))))
            if b == c:
                continue
            t = Fraction(b,c)
            offset = 2*h**3*t
            small = square_root((t*t-1-offset)/2)
            if small is None:
                continue
            large = square_root((t*t-1+offset)/2)
            if large is not None:
                left.append((t,large/h,small/h))
    for (f,r,s),(w,beta) in product(left,right):
        v = square_root((r*r+s*s)/beta)
        if v is None:
            continue
        coords = [Fraction(1),r,s,w*v,v,f]
        den = lcm(*(q.denominator for q in coords))
        nums = [int(den*q) for q in coords]
        nums = tuple(x//gcd(*nums) for x in nums)
        assert min(nums)>0 and sum(x**6 for x in nums[:-1])==nums[-1]**6
        hits.add(nums)
    return len(left),len(right),hits


def run(bound,height):
    counts = Counter()
    survivors = []
    primes = [p for p in primerange(11,160) if p % 4 == 3]
    start = perf_counter()
    for n in range(2,bound+1,2):
        for m in range(1,bound+1,4):
            if gcd(m,n)!=1 or m*n%21 or 4*m**6<=n**6:
                continue
            counts['basic'] += 1
            D, C = sextic_factors(m,n)
            if any(p%4==3 and e%6 for p,e in support(D).items()):
                continue
            counts['norm'] += 1
            if any(p%8!=1 for p in support(C)):
                continue
            counts['quadrics'] += 1
            if any(not base_images(m*pow(n,-1,p)%p,p) for p in primes if m*n*D%p):
                continue
            counts['base images'] += 1
            es, ds, initial, pairs = descend(m,n,primes)
            counts['left nonempty'] += bool(es)
            counts['right nonempty'] += bool(ds)
            counts['both nonempty'] += bool(initial)
            counts['before matching'] += initial
            counts['after matching'] += len(pairs)
            if pairs:
                survivors.append((m,n))
            print(f'{m}/{n}: {len(es)} square classes, {len(ds)} Gaussian orientations, '
                  f'{initial} pairs -> {len(pairs)}')
    print(dict(counts), 'sieve seconds', round(perf_counter()-start,3))
    remaining = []
    for m,n in survivors:
        print(f'{m}/{n} height {height}:',rational_search(m,n,height))
        D = m**6-n**6//4
        witness = eisenstein_witness(D)
        classes = list(eisenstein_classes(D))
        if witness:
            print(f'{m}/{n} excluded by the Eisenstein unit at 2 and {witness}')
            assert not classes
        print(f'{m}/{n}: {len(classes)} Eisenstein cube classes')
        obstructed = numerator_obstruction(m)
        if classes and obstructed:
            print(f'{m}/{n} excluded by the odd valuation of the numerator at {obstructed}')
        if classes and not obstructed:
            remaining.append((m,n))
    print('Remaining tangent parameters:', remaining)
    if bound in (500,800,1400):
        assert not remaining
    if bound in (500,800):
        assert survivors == [(497,12),(273,152)]
        expected = (1909,546,32,12) if bound == 500 else (4871,1241,62,29)
        assert tuple(counts[k] for k in ('basic','norm','quadrics','base images')) == expected
    if bound == 1400:
        assert len(survivors) == 6
        assert tuple(counts[k] for k in ('basic','norm','quadrics','base images')) == (14971,3479,176,75)
    return counts,remaining


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound',type=int,default=500)
    parser.add_argument('--height',type=int,default=180)
    args = parser.parse_args()
    if args.bound<1 or 2*args.bound**6>=2**64 or args.height<1:
        parser.error('positive bounds and 2*bound^6 < 2^64 required')
    verify_descent_rows()
    run(args.bound,args.height)
