"""Report forecasts, inventory errors, and changes lost when episodes are pooled."""
from timeseries import *
from statistics import mean


def contrast(s,a,b,fine):
    aa=read(s,a,fine=fine)
    bb=read(s,b,fine=fine)
    assert eligible(aa) and eligible(bb)
    d=[r[0]-t[0] for r,t in zip(aa,bb)]
    pooled=sum(d)
    l1=sum(abs(x) for x in d)
    normalized=[90*(r[0]/r[1]-t[0]/t[1]) for r,t in zip(aa,bb)]
    hidden=(l1-abs(pooled))/2
    print(s,a,b, 'fine' if fine else 'coarse',
          'stage differences',*[round(x,4) for x in d],
          'sum',round(pooled,4),'offset',round(hidden,4),
          'recovery %',round(100*(1-pooled/d[0]),2),
          'dose-adjusted sum',round(sum(normalized),4))


def check(seed):
    with (run/f'{seed}-predictions.csv').open() as f:
        plans={c:list(map(float,row)) for c,*row in csv.reader(f)}
    assert list(plans)==MULTI
    base=read(seed,ZERO)
    single=[read(seed,c) for c in SINGLE]
    errs=[[],[],[]]
    total=[[],[],[]]
    kept=[]
    replays={c:read(seed,c) for c in PATTERNS}
    for code,x in replays.items():
        for other,y in replays.items():
            for j,(a,b) in enumerate(zip(x,y)):
                if code[j]!=other[j]:
                    break
                assert max(abs(r-s) for r,s in zip(a,b))<=1e-8
    for c,p in plans.items():
        y=replays[c]
        if not eligible(y):
            print('excluded',seed,c,[x[2] for x in y])
            continue
        kept.append(c)
        for t in range(N):
            expected=base[t][0]+sum(single[i][t][0]-base[t][0] for i,v in enumerate(c) if v=='1')
            assert abs(p[t]-expected)<1e-7

        memoryless=[(single[t] if bit=='1' else base)[t][0] for t,bit in enumerate(c)]
        for k,pred in enumerate([p,memoryless,[r[0] for r in base]]):
            gap=[u-v[0] for u,v in zip(pred,y)]
            errs[k].extend(map(abs,gap))
            total[k].append(abs(sum(gap)))
    print(seed,len(kept),'stage MAE',[round(mean(r),5) for r in errs], 'total MAE',[round(mean(r),5) for r in total])
    return errs,total


if __name__=='__main__':
    if sys.argv[1]=='forecast':
        tables=[check(seed) for seed in SEEDS]
        for k in [0,1]:
            print('stage' if k==0 else 'total', [mean(x for t in tables for x in t[k][j]) for j in range(3)])
    if sys.argv[1]=='timing':
        for b in [ZERO,'0100']:
            for fine in [False,True]:
                for seed in SEEDS:
                    if path(seed,b,fine=fine).exists() and path(seed,'1000',fine=fine).exists():
                        contrast(seed,'1000',b,fine)
