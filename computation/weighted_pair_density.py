"""Check local factors and count a finite initial segment of the squarefree weights."""
from math import gcd, prod
from sympy import factorint, primerange


def quartic(u, v):
    return u**4-u*u*v*v+v**4


def roots(p):
    return {1: 6, 5: 2}.get(p % 12, 0)


def verify():
    for v in (1, 5, 11, 25, 65):
        for p in primerange(5, 200):
            if 42*v % p == 0:
                continue
            rs = [x for x in range(p) if (x**6+v**6) % p == 0]
            assert len(rs) == roots(p)
            for x in rs:
                assert sum(((x+p*y)**6+v**6) % (p*p) == 0 for y in range(p)) == 1
                assert gcd(x*x+v*v, quartic(x, v)) % p != 0
                if p % 12 == 5:
                    assert (x*x+v*v) % p == 0
                    assert 3 not in {i*i % p for i in range(1, p)}


def experiment(v, bound):
    assert v > 0 and gcd(v, 42) == 1
    density = prod(1-1/p for p in factorint(42*v))
    density *= prod(1-roots(p)/p**2 for p in primerange(5, 100001) if 42*v % p)
    count = excluded = 0
    for u in range(1, bound+1):
        if gcd(u, 42*v) != 1:
            continue
        q = u*u + v*v
        assert q*quartic(u, v) == u**6 + v**6
        factors = factorint(q)
        if max(factors.values()) > 1 or max(factorint(quartic(u, v)).values(), default=0) > 1:
            continue
        count += 1
        excluded += any(p % 12 == 5 for p in factors)
    return dict(v=v, bound=bound, product_to_100000=density,
                squarefree=count, inert_obstruction=excluded)


if __name__ == "__main__":
    assert __debug__
    verify()
    for base in (1, 5, 11):
        print(experiment(base, 10000))
