"""Exactly verify the triangle condition for Pivot with LP distances."""

from fractions import Fraction
from functools import lru_cache


GRID = 2**19
SIGN_THRESHOLD = 5 * GRID // 2
BOUND_SCALE = 10**15
ALPHA = Fraction(601, 500)
P2 = ALPHA - 1
P3 = 1 - ALPHA / 2 - P2
LP_POSITIVE = (True, True, False)  # ab, ac, bc
EXPECTED_TOTALS = (137_737, 68_869, 12_037_845)


@lru_cache(maxsize=None)
def rectangle_lower_bound(lp_positive, weight_low, weight_high, x_low, x_high):
    """Return the scaled, rounded-down minimum of a pair's triangle term."""
    weight_min = Fraction(weight_low, GRID)
    weight_max = Fraction(weight_high, GRID)
    quadratic = 2 * P2
    endpoint_values = []
    for x_endpoint in (x_low, x_high):
        x = Fraction(x_endpoint, GRID)
        y = x * x / (1 + x)
        linear = (2 * P3 if lp_positive else 0) - 2 * ALPHA * y
        # Minimize the pair's quadratic in the input distance at fixed x.
        stationary_point = -linear / (2 * quadratic)
        weight = min(weight_max, max(weight_min, stationary_point))
        f_uv = P3 * weight + quadratic * weight**2 + ALPHA * (1 - 2 * weight) * y
        opposite_cost = 1 - weight if lp_positive else weight
        endpoint_values.append(f_uv - P3 * opposite_cost)
    scaled = BOUND_SCALE * min(endpoint_values)
    return scaled.numerator // scaled.denominator


def tighten_box(box):
    """Narrow the grid intervals while retaining every feasible point."""
    for _ in range(4):
        for edge, lp_positive in enumerate(LP_POSITIVE):
            offset = 2 * edge
            other = 2 * ((edge + 1) % 3)
            last = 2 * ((edge + 2) % 3)

            # Apply the triangle inequalities to both distance triples.
            for coordinate in (0, 1):
                interval = box[offset + coordinate]
                first = box[other + coordinate]
                second = box[last + coordinate]
                interval[0] = max(
                    interval[0], first[0] - second[1], second[0] - first[1]
                )
                interval[1] = min(interval[1], first[1] + second[1])

            weight, x = box[offset : offset + 2]
            # Keep the sign boundary in both cases. When dividing by four,
            # round upper bounds up and lower bounds down.
            if lp_positive:
                weight[1] = min(weight[1], (SIGN_THRESHOLD - x[0] + 3) // 4)
                x[1] = min(x[1], SIGN_THRESHOLD - 4 * weight[0])
            else:
                weight[0] = max(weight[0], (SIGN_THRESHOLD - x[1]) // 4)
                x[0] = max(x[0], SIGN_THRESHOLD - 4 * weight[1])


def verify_triangles():
    """Certify triangles with LP-positive ab and ac and LP-negative bc."""
    # Store the input and LP distance intervals for ab, ac, and bc, in order.
    pending = [[[0, GRID] for _ in range(6)]]
    visited = 0
    certified = 0
    smallest_bound = None

    while pending:
        box = pending.pop()
        visited += 1
        tighten_box(box)
        widths = [high - low for low, high in box]
        if min(widths) < 0:
            continue

        bound = sum(
            rectangle_lower_bound(lp_positive, *box[2 * edge], *box[2 * edge + 1])
            for edge, lp_positive in enumerate(LP_POSITIVE)
        )
        if bound >= 0:
            certified += 1
            if smallest_bound is None or bound < smallest_bound:
                smallest_bound = bound
            continue

        width = max(widths)
        if width < 2:
            raise RuntimeError(f"Uncertified box at grid resolution: {box}")
        axis = widths.index(width)
        low, high = box[axis]
        midpoint = (low + high) // 2
        # Both closed children contain the midpoint.
        right = [interval.copy() for interval in box]
        box[axis][1] = midpoint
        right[axis][0] = midpoint
        pending.extend((box, right))

    return visited, certified, smallest_bound


def main():
    totals = verify_triangles()
    if totals != EXPECTED_TOTALS:
        raise RuntimeError(f"Expected totals {EXPECTED_TOTALS}, got {totals}")
    visited, certified, smallest_bound = totals
    print("Pivot triangle certificate: PASS")
    print(f"Boxes visited: {visited}")
    print(f"Certified terminal boxes: {certified}")
    print(f"Smallest scaled lower bound: {smallest_bound}")


if __name__ == "__main__":
    main()
