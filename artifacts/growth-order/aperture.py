"""Averaged Abel signals, in units where the squared-offset bin width is one."""

from decimal import Decimal as D, getcontext
from math import isclose, log10, sqrt

getcontext().prec = 65
ZERO, ONE = D(0), D(1)


def primitive(z, smooth):
    """Integral 2 * integral_0^1 p(v) sqrt((z-v)_+) dv, using u=z-v."""
    if z <= 0:
        return ZERO
    lo = max(ZERO, z - 1)
    if smooth:
        # p(v)=30 v^2(1-v)^2, supported on [0,1], continuously differentiable.
        coefficients = [30*c for c in (
            (z*(1-z))**2, -2*z+6*z*z-4*z**3,
            1-6*z+6*z*z, 2-4*z, ONE)]
    else:
        coefficients = [ONE]
    return sum(4*c*(z**(i+1)*z.sqrt() - lo**(i+1)*lo.sqrt())/(2*i+3)
               for i, c in enumerate(coefficients))


def averaged(z, width, pair, smooth=False):
    a = primitive(z, smooth)
    b = primitive(z-width, smooth)
    if not pair:
        return a-b
    return a - 2*primitive(z-width/2, smooth) + b


def quadrature(z, width, pair, smooth, n=40000):
    # Independent midpoint integration of raw chord differences.
    def reach(x):
        return sqrt(max(0, x))

    total = 0.0
    for j in range(n):
        v = (j+.5)/n
        x = z - v
        p = 30*(v*(1-v))**2 if smooth else 1
        length = (reach(x) - 2*reach(x-width/2) + reach(x-width)
                  if pair else reach(x) - reach(x-width))
        total += p * 2*length
    return total/n


def single_peak(width):
    # At the peak the two ends of the bin have the same ideal signal.
    b = ONE/width
    x = 4*b-2
    s = 2/(x+(x*x+12).sqrt())  # left end divided by shell width
    return averaged(1+s*width, width, False)


def double_peak(width):
    assert width <= D("1.5")
    maximum = averaged(2*width/3, width, True)
    expected = (8*width**3/27).sqrt()
    assert abs(maximum/expected-1) < D("1e-50")
    return maximum


def run():
    error = 0
    for w in [D(".04"), D(".7")]:
        for z in [D(".03"), D(".5"), D("1.1"), D("2")]:
            for pair in (False, True):
                for smooth in (False, True):
                    exact = float(averaged(z, w, pair, smooth))
                    approx = quadrature(float(z), float(w), pair, smooth)
                    error = max(error, abs(exact-approx))
    assert error < 2e-6
    print(f"largest quadrature discrepancy, 32 checks: {error:.4g}")
    print("m/B     ideal single    box single      box double      smooth double at z=B/2")
    last = None
    for exponent in range(1, 7):
        width = D(10)**-exponent
        values = [2*width.sqrt(), single_peak(width), double_peak(width),
                  abs(averaged(D(".5"), width, True, True))]
        assert min(values) > 0
        print(f"1e-{exponent}    " + "    ".join(f"{x:.7E}" for x in values))
        if last:
            slopes = [log10(x/y) for x, y in zip(last, values)]
        last = values
    print("final slopes in squared width: ", [round(s, 7) for s in slopes])
    assert all(isclose(s, e, abs_tol=1e-4)
               for s, e in zip(slopes, [.5, 1, 1.5, 2]))
    # Coarse sampling of the entire neighborhood checks the proposed maxima.
    for w in [D(".02"), D(".45"), D("1.4")]:
        for pair in (False, True):
            peak = double_peak(w) if pair else single_peak(w)
            sampled = max(abs(averaged(D(i)/600, w, pair)) for i in range(2101))
            assert sampled <= peak+D("1e-45") and sampled > D(".99")*peak


if __name__ == "__main__":
    run()
