"""Certify mirror virtual-unit spaces and sieve their common local cube classes."""

from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt, prod

from audit_imaginary_weighted_joins import ANCHOR_PROGRAM, multiply
from audit_inverse_weighted_joins import weighted_points
from audit_weighted_join_support import residue, ring_power
from certify_open_weighted_joins import (
    MIRROR_GENERATE,
    MIRROR_VERIFY,
    gp_lines,
    quadratic_index_bound,
    scalar_character,
    split_unit_residue,
)
from sympy import primerange, sqrt_mod

FUNDAMENTAL = (
    ANCHOR_PROGRAM
    + MIRROR_GENERATE
    + r"""
vunits(D,wantunit)={
  my(B=bnfinit(x^2-D,1), d=B.cyc, V=List());
  if(wantunit,listput(V,compact(B,bnfunits(B)[1][1])));
  for(i=1,#d,if(d[i]%3==0,
    my(T=redpow(B,B.gen[i],d[i]/3),Q=bnfisprincipal(B,idealpow(B,T,3),5));
    if(sum(j=1,#Q[1],abs(Q[1][j])),error("principal relation failed"));
    listput(V,compact(B,Q[2]));
  ));
  print([d,Vec(V)]);
};
"""
)


def factor_text(products):
    return (
        "["
        + ",".join(
            "[" + ",".join(f"[{Fraction(a)},{Fraction(b)},{int(e)}]" for a, b, e in factors) + "]"
            for factors in products
        )
        + "]"
    )


def virtual_products(gp, D, wantunit):
    ((invariants, products),) = gp_lines(gp, FUNDAMENTAL + f"\nvunits({D},{int(wantunit)});")
    assert len(products) == sum(d % 3 == 0 for d in invariants) + int(wantunit)
    assert all(e in (1, 2) for factors in products for _, _, e in factors)
    ideals = gp_lines(gp, MIRROR_VERIFY + f"\nmirrorcheck({D},{factor_text(products)});")
    assert ideals == [[] for _ in products]
    return invariants, products


def imaginary_bound(gp, exe, M):
    invariants, witnesses, generators = gp_lines(
        gp,
        ANCHOR_PROGRAM + f"\nB=bnfinit(x^2+{M},1); print(B.cyc);print(group_orders(B,{M}));"
        "print(apply(G->vector(3,i,if(i==1,G[1,1],if(i==2,G[1,2],G[2,2]))),B.gen));",
    )
    order = prod(invariants)
    log_bound = next(k for k in range(1, (4 * M).bit_length() + 2) if Fraction(1359, 500) ** k > 4 * M)
    for limit in (1_000_000, 100_000_000):
        certificate = quadratic_index_bound(exe, M, order, limit, log_bound)
        if Fraction(certificate["class_group_index_upper"]) < 3:
            return {
                "invariants": invariants,
                "reduced_order_witnesses": witnesses,
                "generators": generators,
                "bound": certificate,
                "rank": sum(d % 3 == 0 for d in invariants),
            }
    return {
        "invariants": invariants,
        "reduced_order_witnesses": witnesses,
        "generators": generators,
        "bound": certificate,
        "rank": None,
    }


def pvaluation(value, p):
    if not value:
        return float("inf")
    value = Fraction(value)
    count = 0
    for a, sign in ((value.numerator, 1), (value.denominator, -1)):
        while a % p == 0:
            a //= p
            count += sign
    return count


def inert_character(factors, D, p):
    z, val = (1, 0), 0
    for a, b, e in factors:
        a, b = Fraction(a), Fraction(b)
        power = min(pvaluation(a, p), pvaluation(b, p))
        scale = Fraction(p) ** (-power)
        v = (residue(a * scale, p), residue(b * scale, p))
        z = multiply(z, ring_power(v, e, D, p), D, p)
        val += e * power
    assert val % 3 == 0
    return ring_power(z, (p * p - 1) // 3, D, p)


def ramified_3_unit(factors, D):
    """Normalize at the uniformizer r, with r^2=D, and then reduce modulo 27."""
    value, val = (1, 0), 0
    for a, b, e in factors:
        a, b = Fraction(a), Fraction(b)
        exponent = min(2 * pvaluation(a, 3), 2 * pvaluation(b, 3) + 1)
        power, odd = divmod(exponent, 2)
        scale = Fraction(D) ** (-power)
        u, v = (b * scale, a * scale / D) if odd else (a * scale, b * scale)
        term = residue(u, 27), residue(v, 27)
        assert term[0] % 3
        value = multiply(value, ring_power(term, e, D, 27), D, 27)
        val += e * exponent
    assert val % 3 == 0
    return value


@cache
def unit_cosets(D):
    units = {(a, b) for a in range(27) if a % 3 for b in range(27)}
    cubes = {ring_power(z, 3, D, 27) for z in units}
    classes = {}
    for v in sorted(units):
        if v not in classes:
            for w in cubes:
                classes[multiply(v, w, D, 27)] = v
    return classes


def prime_character(factors, D, p):
    if p <= 3 or D % p == 0:
        return None
    split = pow(D, (p - 1) // 2, p) == 1
    if split != (p % 3 == 1):
        return None
    if split:
        root = int(sqrt_mod(D, p))
        value = scalar_character(factors, D, root, p)
        assert scalar_character(factors, D, -root % p, p) * value % p == 1
        return root, (value, 0)
    return None, inert_character(factors, D, p)


def all_readouts(products, D, p):
    chars = [prime_character(f, D, p) for f in products]
    if chars[0] is None:
        return None
    root = chars[0][0]
    assert all(r == root for r, _ in chars)
    return root, [z for _, z in chars]


def mask_products(chars, D, p):
    powers = [tuple(ring_power(z, i, D, p) for i in range(3)) for z in chars]
    values = {}
    for mask in product(range(3), repeat=len(chars)):
        v = 1, 0
        for j, e in enumerate(mask):
            v = multiply(v, powers[j][e], D, p)
        values[mask] = v
    return values


def class_space(gp, exe, M):
    assert M % 8 == 2 and M % 3 == 2
    D = 3 * M
    invariants, products = virtual_products(gp, D, True)
    imag = imaginary_bound(gp, exe, M)
    info = {
        "M": M,
        "candidate_real_invariants": invariants,
        "imaginary_subgroup": imag,
        "virtual_units": products,
    }
    upper = imag["rank"]
    if upper is None:
        return {**info, "status": "no_three_rank_certificate"}
    if len(products) <= upper:
        _, twists = virtual_products(gp, -M, False)
        j = int(sqrt_mod(-M, 9))
        for twist in twists:
            u = split_unit_residue(twist, -M, j, 3)
            # Use mod 9 at the lifted square root, stripping the full valuation at 3.
            v = split_unit_residue(twist, -M, j, 3, precision=2)
            assert u == v % 3
            if v not in (1, 8):
                upper -= 1
                info["nonprimary_imaginary_witness"] = {
                    "factors": twist,
                    "root_mod_9": j,
                    "unit_mod_9": v,
                }
                break
    exponents = set(product(range(3), repeat=len(products))) - {(0,) * len(products)}
    independent_at = []
    # A nontrivial readout certifies independence. An inconclusive window leaves the field open.
    for p in primerange(5, 1600):
        readouts = all_readouts(products, D, p)
        if readouts is None:
            continue
        _, chars = readouts
        values = mask_products(chars, D, p)
        new = {e for e in exponents if values[e] == (1, 0)}
        if new != exponents:
            independent_at.append({"p": p, "characters": chars})
        exponents = new
        if not exponents:
            break
    status = "certified" if len(products) == upper + 1 and not exponents else "incomplete"
    return {
        **info,
        "status": status,
        "dimension_upper": upper + 1,
        "independence_witnesses": independent_at,
        "dependent_masks_after_sampling": sorted(exponents),
    }


def support_character(K, D, p, split_root, h=1):
    if split_root is not None:
        return pow(3 * h * split_root % p, (p - 1) // 3, p), 0
    return ring_power((0, 3 * h), (p * p - 1) // 3, D, p)


def image_character(triple, M, K, p, root, radicand=None):
    c, s, z = triple
    d = M if radicand is None else radicand
    h = isqrt(M // d)
    assert d * h * h == M
    a, b = 9 * K * pow(z, 3, p) % p, 3 * h * pow(s, 3, p) % p
    if root is not None:
        x, y = (a + b * root) % p, (a - b * root) % p
        if x:
            return pow(x, (p - 1) // 3, p), 0
        assert y and c % p == 0
        return pow(y, -((p - 1) // 3), p), 0
    assert a or b
    return ring_power((a, b), (p * p - 1) // 3, 3 * d, p)


def mirror_mod27(M, K, products, radicand=None):
    d = M if radicand is None else radicand
    h = isqrt(M // d)
    assert d * h * h == M and M % 9 == 2
    D = 3 * d
    m = 27
    cube = {pow(v, 3, m) for v in range(m) if v % 3}
    cosets = unit_cosets(D % m)
    units = [ramified_3_unit(f, D) for f in products]
    local_classes = {
        cosets[(h * s * pow(d, -1, m) % m, K * z * pow(d, -2, m) % m)]
        for c, s, z in product(cube, repeat=3)
        if (c * c + M * s * s - 3 * K * K * z * z) % m == 0
    }
    masks = {v for v, u in mask_products(units, D, m).items() if cosets[u] in local_classes}
    initial = {
        "p": 3,
        "modulus": 27,
        "mirror_unit_reductions": units,
        "alpha_cosets": sorted(local_classes),
        "remaining": sorted(masks),
    }
    return initial


def mirror_sieve(M, K, kf, products, limit, radicand=None):
    d = M if radicand is None else radicand
    h = isqrt(M // d)
    assert d * h * h == M
    D = 3 * d
    initial = mirror_mod27(M, K, products, d)
    masks = set(initial["remaining"])
    changes = [initial]
    support = set(kf)
    places = 0
    for p in sorted(set(primerange(5, limit + 1)) | support):
        if not masks:
            break
        if M % p == 0:
            continue
        readouts = all_readouts(products, D, p)
        if readouts is None:
            continue
        places += 1
        root, chars = readouts
        labels = (
            {support_character(K, D, p, root, h)}
            if p in support
            else {image_character(t, M, K, p, root, d) for t in weighted_points(M, K, p)}
        )
        values = mask_products(chars, D, p)
        restricted = {e for e in masks if values[e] in labels}
        if masks != restricted:
            changes.append(
                {
                    "p": p,
                    "root": root,
                    "support": p in support,
                    "basis_characters": chars,
                    "alpha_characters": sorted(labels),
                    "remaining": sorted(restricted),
                }
            )
        masks = restricted
    return {"changes": changes, "places": places, "surviving_exponents": sorted(masks)}
