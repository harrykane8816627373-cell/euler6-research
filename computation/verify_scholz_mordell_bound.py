#!/usr/bin/env python3
"""Verify the finite cubic residue and dyadic splitting tables."""


def quadratic_product(left, right):
    """Multiply in (Z/9Z)[t]/(t^2 - 2)."""
    a, b = left
    c, d = right
    return (a * c + 2 * b * d) % 9, (a * d + b * c) % 9


def quadratic_power(value, exponent):
    result = (1, 0)
    for _ in range(exponent):
        result = quadratic_product(result, value)
    return result


def verify_three():
    assert {a**3 % 9 for a in range(9) if a % 3} == {1, 8}
    units = {(a, b) for a in range(9) for b in range(9) if a % 3 or b % 3}
    cubes = {quadratic_power(unit, 3) for unit in units}
    assert len(units) == 72 and len(cubes) == 8
    assert cubes == {unit for unit in units if quadratic_power(unit, 8) == (1, 0)}
    assert quadratic_power((1, 1), 8) == (1, 3)
    assert (1, 1) not in cubes


def verify_seven():
    cubes = {a**3 % 7 for a in range(1, 7)}
    assert cubes == {1, 6}
    for unit in range(1, 7):
        assert (2 * unit**3) % 7 not in cubes
        assert all((x**3 - 2 * unit**3) % 7 for x in range(7))
    assert -3 % 7 in {a * a % 7 for a in range(1, 7)}
    roots_of_two = {a for a in range(7) if a * a % 7 == 2}
    assert roots_of_two == {3, 4}
    assert not {(1 + a) % 7 for a in roots_of_two} & cubes


def verify_two():
    def behavior(radicand):
        if radicand % 4 != 1:
            return "ramified"
        return "split" if radicand % 8 == 1 else "inert"

    assert {d: (behavior(d), behavior(-3 * d)) for d in (1, 2, 3, 5, 6, 7)} == {
        1: ("split", "inert"),
        2: ("ramified", "ramified"),
        3: ("ramified", "ramified"),
        5: ("inert", "split"),
        6: ("ramified", "ramified"),
        7: ("ramified", "ramified"),
    }


if __name__ == "__main__":
    verify_three()
    verify_seven()
    verify_two()
    print("Scholz-Mordell finite certificates passed at 2, 3 and 7.")
