"""Deterministic checks for RESOLUTION, DESIGN and PILOT. Python standard library only."""

from decimal import Decimal as D, getcontext
from itertools import combinations
from math import isclose, log2, sqrt

getcontext().prec = 105
ZERO, ONE = D(0), D(1)


def packet(k):
    """Fractions sin^2(j pi / (2k)) for selected k, without floating point trig."""
    t = (2 - D(2).sqrt()) / 4
    v = (2 - D(3).sqrt()) / 4
    return [ZERO, *{
        1: [],
        2: [D(".5")],
        3: [D(".25"), D(".75")],
        4: [t, D(".5"), 1 - t],
        6: [v, D(".25"), D(".5"), D(".75"), 1 - v],
    }[k], ONE]


def signed_sum(edges, primitive):
    return sum((-1)**j * (primitive(r) - primitive(l))
               for j, (l, r) in enumerate(zip(edges, edges[1:])))


def packet_read(edges, z):
    if len(edges) == 3 and z >= edges[2]:
        # Equal halves. Rationalize both differences before subtracting to
        # keep precision even on exponentially distant anchor groups.
        u, v, w = [(z - x).sqrt() for x in edges]
        return (edges[2] - edges[0])**2 / ((u+v)*(v+w)*(u+w))
    return abs(2 * signed_sum(edges, lambda x: max(z - x, ZERO).sqrt()))


def mesh(n, b, k):
    return [(D(i)/n)**b for i in range(1, n+k+3)]


def contrast(edges, sites):
    return max(packet_read(edges, z) for z in sites)


def slopes():
    print("Quadratic clock, k alternating runs. Slopes under dose halving")
    print("k   rim on fixed mesh    interior on fixed mesh    rim on scaled ray")
    for k in [1, 2, 3, 4, 6]:
        u = packet(k)
        for j in range(1, k):
            assert abs(signed_sum(u, lambda x: x**j)) < D("1e-95")
        assert abs(signed_sum(u, lambda x: x**k)) > D("1e-6")
        # Both labels switch at every internal boundary, only one at either end.
        f = [0] + [1-i % 2 for i in range(k)] + [k % 2]
        g = [0] + [i % 2 for i in range(k)] + [k % 2]
        assert all(sum(a != b for a, b in zip(w, w[1:])) == k for w in (f, g))
        assert [x-y for x, y in zip(f, g)][1:-1] == [(-1)**i for i in range(k)]
        sites = mesh(32, 1, k)
        values = []
        for n in [22, 23]:
            delta = ONE / (2**n)
            terminal = [v * delta**2 for v in u]
            # Remaining dose [1/2, 1/2+delta] has width delta+delta^2 in x.
            interior = [D(".25") + v * (delta + delta**2) for v in u]
            values.append([contrast(terminal, sites), contrast(interior, sites),
                           packet_read(terminal, terminal[1])])
        rates = [log2(x/y) for x, y in zip(*values)]
        print(k, " ".join(f"{v:20.9f}" for v in rates))
        assert all(abs(x-y) < 0.0002 for x, y in zip(rates, [2*k, k, 1]))

    delta = ONE / 1024
    edges = [v * delta**2 for v in packet(2)]
    print("Rim packet, a=k=2, delta=1/1024, N=64 + 4 seed rays")
    values = []
    for b in (1, 2, 3):
        sites = mesh(64, b, 2)
        measured = contrast(edges, sites)
        assert measured == packet_read(edges, sites[0])
        values.append(measured)
        print(f"b={b}    contrast={measured:.10E}    first site={sites[0]}")
    print(f"cubic/uniform on this packet = {values[-1]/values[0]:.4f}")
    assert D("300000") < values[-1]/values[0] < D("350000")
    # Check the N exponent separately, far from the first-ray crossover.
    for b in (1, 2, 3):
        tiny = [v * (ONE / 2**18)**2 for v in packet(2)]
        gains = [contrast(tiny, mesh(n, b, 2)) for n in (32, 64)]
        assert abs(log2(gains[1]/gains[0]) - 1.5*b) < 0.0001


def programs(cells, k):
    """Enumerate both initial labels and every placement of 0..k changes."""
    for n in range(k+1):
        for switches in combinations(range(1, cells), n):
            for first in (0, 1):
                mask = 0
                intervals = []
                for j, (start, end) in enumerate(zip((0, *switches), (*switches, cells))):
                    if first ^ (j % 2):
                        mask |= (1 << end) - (1 << start)
                        intervals.append((start/cells, end/cells))
                yield mask, intervals


def scan(intervals, sites, a):
    bands = [(l**a, h**a) for l, h in intervals]
    return [2 * sum(sqrt(max(0, z-l)) - sqrt(max(0, z-h))
                    for l, h in bands) for z in sites]


def powers(n, b, k):
    return [(i/n)**b for i in range(1, n+k+3)]


def anchor_sites(delta, a, k, rho=1):
    # Exactly the large-constant construction from DESIGN.md.
    r = k*(a-1)/(a*(k-.5))
    assert r >= 1
    b = 10*(k+2)**2
    s = min(1, 2*delta)
    sites = [1+rho*i/(k+2) for i in range(1, k+2)]
    anchors = 1
    while s < 1:
        if (b+2)*s <= 1:
            sites.extend(((2+j)*s)**a for j in range(b+1))
        s = min(1, 2*delta*(s/delta)**r)
        anchors += 1
    return sorted(set(sites)), anchors


def exhaust(cells, k, a, b, n):
    sites = powers(n, b, k)
    rays = [(mask, scan(bands, sites, a)) for mask, bands in programs(cells, k)]
    assert len(set(mask for mask, _ in rays)) == len(rays)
    best = [float("inf")] * (cells+1)
    count = 0
    for (f, u), (g, v) in combinations(rays, 2):
        mismatch = (f ^ g).bit_count()
        best[mismatch] = min(best[mismatch], max(abs(x-y) for x, y in zip(u, v)))
        count += 1
    # Infimum over D >= delta on this finite class.
    q = k-.5
    ratios = []
    for d in range(1, cells+1):
        delta = d/cells
        scale = min(delta**(a/2), n**(b*q)*delta**(a*k), n**q*delta**k)
        ratios.append(min(best[d:]) / scale)
    assert min(ratios) > 0.001
    print(f"{cells:2}   {k}  {a}  {b}  {n:2}    {count:7}     "
          f"{min(ratios):.6g}    {min(best[1:]):.7g}")
    return count


def anchor_check():
    print("a   log2(1/delta)   anchors    sites    worst packet / target")
    for a in (4, 8):
        for bits in (16, 32, 64):
            delta = ONE / 2**bits
            sites, count = anchor_sites(float(delta), a, 2)
            points = [D.from_float(x) for x in sites]
            if a == 4:
                assert count == bits
            # Sweep packet locations, including those between scale groups.
            # For a packet strictly beyond a previous site, only nearby deeper
            # sites and the first seed ray are needed for this lower check.
            worst = D("Infinity")
            for i in range(bits):
                s = delta * 2**i
                width = (s + delta)**a - s**a
                edges = [s**a + u * width for u in packet(2)]
                nearby = [z for z in points if z > edges[0]][:5]
                worst = min(worst, contrast(edges, nearby) / delta**(a//2))
            assert worst > D("1e-40")
            print(f"{a}       {bits:4}        {count:4}    {len(sites):5}    {worst:.3E}")


def pilot_check():
    """Use independent interval integration for the two real growth programs."""
    def layers(h, delta, switch_back):
        radius = 0.0
        bands = []
        for t0, t1, label, speed in [(1, h, 1, 2), (h, delta, 0, 1),
                                      (delta, 0, int(switch_back), 1)]:
            end = radius + speed*(t0*t0 - t1*t1)
            if label:
                bands.append((radius, end))
            radius = end
        return radius, bands

    def read(bands, p):
        return 2*sum(sqrt(max(0, h-p)) - sqrt(max(0, l-p)) for l, h in bands)

    print("Moving rim, 64 fixed offsets versus 1 rim-relative offset")
    for bits in (6, 8, 10, 12):
        delta = 2**(-bits)
        m = delta**2
        fixed = [1+0.75*(j-1)/63 for j in range(64)]
        rel_min = float("inf")
        fixed_min = float("inf")
        for i in range(1025):
            h = .5 + .5*i/1024
            y, f = layers(h, delta, False)
            y2, g = layers(h, delta, True)
            assert y == y2 and isclose(y, 2-h*h, abs_tol=1e-14)
            signal = lambda p: abs(read(f, p)-read(g, p))/(2*delta)
            fixed_min = min(fixed_min, max(map(signal, fixed)))
            rel_min = min(rel_min, *(signal(y - m + e*m) for e in (-.01, 0, .01)))
        # Largest gap in squared radius >= .75/(64+1), for ANY 64 fixed sites.
        gap = .75/65
        ceiling = delta/(sqrt(gap)+sqrt(gap-m))
        assert 0 < fixed_min <= ceiling+1e-11
        assert isclose(rel_min, sqrt(1.01)-.1, abs_tol=1e-7)
        print(f"1/{2**bits:4}   fixed sweep={fixed_min:.7f}    any fixed <= {ceiling:.7f}"
              f"    pilot >= {rel_min:.7f}")


if __name__ == "__main__":
    slopes()
    print("M    k  a  b   N      pairs     min E/scale    min contrast")
    total = sum(exhaust(*case) for case in [
        (24, 1, 1, 1, 8), (24, 2, 2, 1, 8), (24, 2, 2, 2, 8), (24, 2, 2, 3, 8),
        (12, 3, 2, 3, 8), (14, 2, 4, 4, 10), (14, 2, 6, 3, 10)])
    print(f"{total} pair-design evaluations")
    anchor_check()
    pilot_check()
