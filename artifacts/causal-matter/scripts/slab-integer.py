"""Independent audit with exact rational arithmetic on serialized coefficients.

No extrapolation of the data back to a floating-point guarantee on the PDE
solver. The data define a separate, conditional set of compatible histories.
"""
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from struct import unpack_from, calcsize
import sys

if not __debug__:
    raise RuntimeError("verification requires assertions")

S = 10**12
TOL = S//100


class Input:
    def __init__(self, path, magic):
        raw = Path(path).read_bytes()
        assert raw[:8] == magic and raw[-32:] == sha256(raw[:-32]).digest()
        self.source = raw[8:40]
        self.body = raw[40:-32]
        self.at = 0

    def read(self, fmt):
        x = unpack_from("<"+fmt, self.body, self.at)
        self.at += calcsize("<"+fmt)
        return x


def lines(raw, n):
    # Convert to a common exact denominator of 65535 without rounding.
    def knot():
        w, = raw.read("B")
        assert w in (0, 1)
        a = raw.read(f"{3*n}"+("H" if w else "B"))
        return a if w else [257*v for v in a]
    side, count = raw.read("HI")
    assert side == n
    p, ranges = -1, {}
    for _ in range(count):
        pulse, = raw.read("H")
        if pulse != p:
            t, = raw.read("I")
            assert p < 0 or (pulse == p+1 and t == 0)
            p, a = pulse, knot()
        end, r = raw.read("Id")
        b = knot()
        assert t < end
        rr = int(Fraction(r)*S)
        assert 0 <= rr < TOL
        for time in range(t+1, end+1):
            key = (p,time)
            assert key not in ranges
            ranges[key] = (a,b,end-time,time-t,rr)
        t, a = end, b
    assert raw.at == len(raw.body)
    return ranges


def layers(reader, n):
    # Take differences of exact *dyadic* prefix totals, including at
    # unequal band boundaries. Tiles and residuals are separately prefixed.
    box = reader.read("512d")
    inner = reader.read(f"{3*(n-8)}d")
    out = []
    for axis, stride in enumerate((1,8,64)):
        start, prev = 0, 0
        for band in range(8):
            total = Fraction(box[511-(7-band)*stride])
            end = ((band+1)*n+7)//8
            for i in range((band*n+7)//8,end):
                curr = total if i==end-1 else start+Fraction(inner[(n-8)*axis+i-band])
                out.append(curr-prev)
                prev = curr
            start = total
    assert len(out)==3*n
    return out


def audit(native, compact):
    r = Input(native,b"CM-SLB01")
    c = Input(compact,b"CM-LIN01")
    assert r.source == c.source
    n, windows = r.read("QQ")
    assert windows > 0 and 8 < n <= 256
    dictionary = lines(c,n)

    def scaled():
        return [x.numerator*S//(x.denominator*n*n) for x in layers(r,n)]
    left = scaled()
    weights = layers(r,n)
    assert all(x>0 for x in weights)
    palette = []
    holds = checks = maximum = cushion = 0
    previous = -1
    for _ in range(windows):
        p,start,end,radius,gain = r.read("QQQdd")
        assert radius>=0 and gain>=0 and start<end
        if p != previous:
            overlap = None
            previous = p
        last, bend = scaled(), scaled()
        # Exp((u-1)*gain) <= 1. Drop it, then round each root up.
        square = Fraction(radius)**2 * (16*S*S) / n
        roots = [v*square for v in weights]
        allowance = [1+isqrt(x.numerator//x.denominator) for x in roots]
        k = end-start
        for j in range(1,k+1):
            a,b,x,y,rr = dictionary.pop((p,start+j))
            assert rr+100 < TOL
            den = (x+y)*65535
            # Scale two endpoint and one bend coefficient down. Coefficient
            # weights sum to <= 5/4. One further floor costs <1 unit.
            aa,cc,bb = k*(k-j), k*j, j*(k-j)
            lows = [(u*aa+v*cc+w*bb)//(k*k) for u,v,w in zip(left,last,bend)]
            possible, sure = [], []
            for lo0,err,lft,rgt in zip(lows,allowance,a,b):
                lo,hi = lo0-err,lo0+err+3
                v = S*(x*lft+y*rgt)
                bound = (max(hi*den-v,v-lo*den)+den-1)//den
                maximum = max(bound,maximum)
                cushion = max(cushion,bound-rr)
                assert bound<=rr+100
                possible.append((lo-TOL,hi+TOL))
                sure.append((hi-TOL,lo+TOL))
                assert hi-lo<2*TOL
            if all(any(a>d or c>b for (a,b),(c,d) in zip(row,possible))
                   for row in palette):
                palette.append(possible)
            if overlap is not None:
                merged = [(max(a,c),min(b,d)) for (a,b),(c,d) in zip(overlap,sure)]
            if overlap is None or any(a>=b for a,b in merged):
                holds+=1
                overlap=sure
            else:
                overlap=merged
            checks+=len(lows)
        left=last
    assert not dictionary and r.at==len(r.body) and len(palette)<=holds
    return checks,len(palette),holds,maximum,cushion,sha256(Path(native).read_bytes()).hexdigest()


if __name__=="__main__":
    print(*audit(*sys.argv[1:]),sep="\t")
