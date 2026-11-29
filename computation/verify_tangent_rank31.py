"""Finite certificates for the rank-two criterion on Y^2 = X^3 - D^2."""
from itertools import combinations, combinations_with_replacement


def add(P,Q):
    if P is None or Q is None:
        return Q if P is None else P
    x,y = P
    u,v = Q
    if x == u:
        if (y+v)%31 == 0:
            return None
        slope = 3*x*x*pow(2*y,-1,31)%31
    else:
        slope = (y-v)*pow((x-u)%31,-1,31)%31
    X = (slope*slope-x-u)%31
    return X,(slope*(x-X)-y)%31


def line(P):
    points = {None}
    Q = None
    for _ in range(5):
        Q = add(Q,P)
        points.add(Q)
    assert Q is None
    return points


def check_class(d):
    group = {None} | {(x,y) for x in range(31) for y in range(31)
                      if (y*y-x**3+d*d)%31 == 0}
    assert len(group) == 25
    lines = {P:line(P) for P in group}
    pairs = set()
    for u,v in [(i,1) for i in range(31)]+[(1,0)]:
        for b in range(31):
            if (u**6+v**6-d*b**3)%31:
                continue
            assert u*v*b % 31
            def point(a,den):
                inv = pow(den,-1,31)
                return d*b*inv**2%31,d*(a*inv)**3%31
            P,Q = point(u,v),point(v,u)
            assert P in group and Q in group and Q not in lines[P]
            pairs.add((P,Q))
    assert len(pairs) == 36
    return len(pairs)


def verify():
    classes = {28*x**3%31 for x in range(1,31)}
    assert sorted(classes) == [3,6,7,12,14,17,19,24,25,28]
    assert all(check_class(d)==36 for d in classes)
    sixths = sorted({x**6%31 for x in range(31)})
    for k in range(2,6):
        nontrivial = [v for v in combinations_with_replacement(sixths,k) if any(v) and sum(v)%31==0]
        assert nontrivial == ([(1,2,4,8,16)] if k==5 else [])
    assert sum((a+b)%31 in classes for a,b in combinations((1,2,4,8,16),2))==5
    assert (273**6-152**6//4)%31==28
    print("Ten residue classes, 36 independent ordered pairs each. Five forced pairs when 31 divides f.")


if __name__ == '__main__':
    verify()
