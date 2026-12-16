"""Rational certificates for the fixed candidate theorem in calibration.tex."""

from fractions import Fraction as Q
from math import ceil, floor


def exclude(k, zlo, zhi, llo, lhi):
    """Enclose any possible stationary point as we compute backwards."""
    xlo, xhi = 1 / (1 - llo), 1 / (1 - lhi)
    rlo, rhi = zlo * (1 - lhi), zhi * (1 - llo)
    end, cap = xhi, rhi
    mlo, mhi = zlo + xlo, zhi + xhi
    slo = shi = 0
    for i in range(k, 0, -1):
        rlo, rhi = rlo - lhi * xhi, rhi - llo * xlo
        if i == k:
            pen = rhi
            if k * pen <= k - 1:
                return True
        if rhi <= 0:
            return True
        slo += max(0, rlo)
        shi += rhi
        if i > 1:
            if rlo <= 0:
                return False
            xlo /= rhi
            xhi /= rlo
            mlo += xlo
            mhi += xhi
    if shi < k - 1 + llo * zlo or slo > k - 1 + lhi * zhi:
        return True
    if ceil(mlo) > floor(mhi):
        return True
    # Positive second variation along the best direction for these bounds.
    slope = (mlo - zlo) / end - 1 - pen
    return slope > 0 and slope**2 > 4 * pen * (1 + cap)


def count(k, a, b, c, d, depth=0):
    if exclude(k, a, b, c, d):
        return 1
    assert depth < 40
    if b - a >= d - c:
        mid = (a + b) / 2
        return count(k, a, mid, c, d, depth + 1) + count(k, mid, b, c, d, depth + 1)
    mid = (c + d) / 2
    return count(k, a, b, c, mid, depth + 1) + count(k, a, b, mid, d, depth + 1)


def main():
    for k in (2, 3, 4):
        leaves = count(k, Q(k - 1, k), Q(1), Q(0), Q(1, k))
        print("k =", k, "excluded rectangles:", leaves)


if __name__ == "__main__":
    main()
