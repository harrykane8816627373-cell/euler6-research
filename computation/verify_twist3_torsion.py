#!/usr/bin/env python3
"""Verify the degree-one torsion test for the rank-zero twist C3."""

from math import comb


P = 41
N = 36


def polynomial():
    """Increasing coefficients of (x^2+1/3)(x^3-15*x^2/4+3*x-5/4)."""
    inv4 = pow(4, -1, P)
    quadratic = (pow(3, -1, P), 0, 1)
    cubic = (-5*inv4, 3, -15*inv4, 1)
    return [
        sum(a*b for i, a in enumerate(quadratic) for j, b in enumerate(cubic) if i+j == k) % P
        for k in range(6)
    ]


def monomial_series(x, degree):
    """Coefficients of (x+t)^degree through t^(N-1)."""
    return [comb(degree, i)*pow(x, degree-i, P) % P if i <= degree else 0 for i in range(N)]


def ordinate_series(x, y, f):
    """The branch y(t) with y(0)=y and x(t)=x+t in F_P[[t]]."""
    powers = [monomial_series(x, degree) for degree in range(len(f))]
    expanded_f = [sum(a*b for a, b in zip(f, column)) % P for column in zip(*powers)]
    coefficients = [y]
    inverse = pow(2*y, -1, P)
    for i in range(1, N):
        cross = sum(coefficients[j]*coefficients[i-j] for j in range(1, i))
        coefficients.append((expanded_f[i]-cross)*inverse % P)
    assert [
        sum(coefficients[j]*coefficients[i-j] for j in range(i+1)) % P for i in range(N)
    ] == expanded_f
    return coefficients


def modular_rank(vectors):
    rows = [row[:] for row in vectors]
    rank = 0
    for column in range(N):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        basis_row = rows[rank]
        inverse = pow(basis_row[column], -1, P)
        for i in range(rank+1, len(rows)):
            scalar = rows[i][column]*inverse % P
            if scalar:
                rows[i] = [(a-scalar*b) % P for a, b in zip(rows[i], basis_row)]
        rank += 1
        if rank == len(rows):
            break
    return rank


def jet_vectors(x, y, f):
    y_series = ordinate_series(x, y, f)
    powers = [monomial_series(x, i) for i in range(N//2+1)]
    rows = powers[:]
    for i, power in enumerate(powers[:(N-5)//2+1]):
        rows.append([
            sum(power[j]*y_series[k-j] for j in range(min(i, k)+1)) % P for k in range(N)
        ])
    assert len(rows) == 35
    return rows


def verify():
    f = polynomial()
    branch = []
    checked = 0
    for x in range(P):
        rhs = sum(a*pow(x,i,P) for i, a in enumerate(f)) % P
        if rhs == 0:
            branch.append(x)
        for y in range(1, P):
            if y*y % P != rhs:
                continue
            assert modular_rank(jet_vectors(x, y, f)) == 35, (x, y)
            checked += 1
    assert checked == 40 and branch == [9]
    print("C3 mod 41: all 40 non-Weierstrass affine points fail the 36-torsion test.")


if __name__ == "__main__":
    verify()
