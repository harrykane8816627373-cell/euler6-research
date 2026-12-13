"""Search the two scale-independent shape parameters of a reflecting conic."""
from collections import defaultdict, Counter
from math import gcd

import sympy as s


def coeffs(z, w):
    # w^5 times the coefficients of P^2,P,1 in A(P,z/w).
    return ((1750*z**3 + 3250*z*z*w + 1250*z*w*w - 250*w**3)*w**2,
            (-3500*z**4 + 2375*z**3*w + 1175*z*z*w**2 + 825*z*w**3 - 75*w**4)*w,
            1750*z**5 - 5625*z**4*w + 5100*z**3*w**2 - 1450*z*z*w**3
            + 150*z*w**4 - 5*w**5)


def constant(t, d):
    return 4*(10*t+d)*(70*t**3+85*t*t*d+20*t*d*d+d**3)


def verify_identity():
    p, q, y, T = s.symbols("p q y T")
    poly = s.expand(T - sum(s.binomial(6, 2*j)*(p+q*y)**(6-2*j)*(1-y*y)**j
                            for j in range(4)))
    h = s.Matrix(4, 4, lambda i, j: poly.coeff(y, i+j)/s.binomial(6, i+j))
    P, Q, d, w = s.symbols("P Q d w")
    a, b, c = coeffs(Q*w, w)
    A = s.cancel((a*P**2+b*P+c)/w**5)
    B = s.cancel(constant((P-Q)*d, d)/d**4)
    assert s.expand(625*h.det()-4*(A*T+B).subs({P: p**2, Q: q**2})) == 0
    assert s.expand(A.subs(P, Q-s.Rational(1, 10))-55*Q*(11*Q-1)**2) == 0
    assert s.expand(A.subs(Q, 0)+5*(10*P+1)*(5*P+1)) == 0
    assert s.expand(A.subs({P: 2, Q: 0})) % 3 == 0
    assert s.diff(A, P).subs({P: 2, Q: 0}) % 3 != 0


def root729(a, b, c):
    r = 2
    for m in (3, 9, 27, 81, 243):
        r, = [j for j in (r, r+m, r+2*m) if ((a*j+b)*j+c) % (3*m) == 0]
    return r


def sixth(n, d):
    g = gcd(n, d)
    return s.integer_nthroot(n//g, 6)[1] and s.integer_nthroot(d//g, 6)[1]


def run(height):
    counts = Counter()
    buckets = defaultdict(list)
    for d in range(1, height+1):
        if d % 3:
            inv = pow(d, -1, 729)
            for n in range(2*d % 3, height+1, 3):
                if gcd(n, d) == 1:
                    buckets[n*inv % 729].append((n, d))
                    counts["P"] += 1
    for z in range(9, height+1, 9):
        unit = z
        while unit % 9 == 0:
            unit //= 9
        for w in range(1, height+1):
            if gcd(z, w) > 1 or unit*w % 3 != 1:
                continue
            counts["Q"] += 1
            a, b, c = coeffs(z, w)
            for n, d in buckets[root729(a, b, c)]:
                counts["mod729"] += 1
                t, D = n*w-z*d, d*w
                B = constant(t, D)
                if B == 0:
                    assert 10*t+D == 0
                    counts["B_zero"] += 1
                    continue
                num = -n**3*((a*n+b*d)*n+c*d*d)
                den = 2*D*B
                if num*den <= 0:
                    continue
                counts["positive"] += 1
                if sixth(abs(num), abs(den)):
                    counts["sixth"] += 1
                    print("necessary condition only", n, d, z, w)
    print(height, dict(counts))


if __name__ == "__main__":
    assert __debug__
    verify_identity()
    assert sixth(64*5, 729*5) and not sixth(2, 3)
    run(1024)
