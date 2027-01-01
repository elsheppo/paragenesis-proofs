"""Estimate the full sequence of regional allocations from isolated pulses."""
import csv
from itertools import product
from temporal import path,run,measure,SEEDS,quadrant
import sys
N=4
ZERO='0'*N
SINGLE=['0'*i+'1'+'0'*(N-i-1) for i in range(N)]
BASIS=[ZERO,*SINGLE]
PATTERNS=[''.join(code) for code in product('01',repeat=N)]
MULTI=[code for code in PATTERNS if code not in BASIS]


def read(seed,code,cold=False,fine=False):
    with path(seed,code,cold,fine).open() as f:
        rows=list(csv.reader(f))
    assert len(rows)==len(code)
    last=0
    values=[]
    for i,(s,q,h,r,c,t,reg,added,cum) in enumerate(rows,1):
        assert (int(s),int(q),float(h),int(r),c,int(t))==(seed,quadrant(seed),.15 if fine else .3,int(cold),code,i)
        x,g,v=map(float,(reg,added,cum))
        assert abs(v-last-g)<1e-6
        values.append((x,g,v))
        last=v
    return values


def eligible(rows):
    return all(abs(v-i*90)<=.2 for i,(_,g,v) in enumerate(rows,1))


def forecast(seed):
    samples={c:read(seed,c) for c in BASIS}
    assert all(eligible(x) for x in samples.values()), f'Unmatched pulse budget on {seed}'
    base=samples[ZERO]
    for i,c in enumerate(SINGLE):
        assert samples[c][:i]==base[:i]
    # One contribution per intervention. No combination results enter the sum.
    rows=[]
    for c in MULTI:
        values=[r[0]+sum(samples[SINGLE[j]][t][0]-r[0] for j,b in enumerate(c) if b=='1')
                for t,r in enumerate(base)]
        rows.append([c,*values])
    with (run/f'{seed}-predictions.csv').open('w') as f:
        csv.writer(f).writerows(rows)


if __name__=='__main__':
    if sys.argv[1]=='plan':
        for seed in SEEDS:
            measure(seed,BASIS)
            try:
                forecast(seed)
            except AssertionError as e:
                print('Skipped',seed,e,flush=True)
    if sys.argv[1]=='test':
        for seed in SEEDS:
            if (run/f'{seed}-predictions.csv').exists():
                measure(seed,MULTI)
    if sys.argv[1]=='transfer':
        for seed in SEEDS:
            measure(seed,[ZERO,SINGLE[0]],fine=True)
