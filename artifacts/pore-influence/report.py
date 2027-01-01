"""Audit the held-out comparison against the selections saved before any test growth."""
from pathlib import Path
import csv
from math import isclose, sqrt
from statistics import median
from screen import folder, choose

SEEDS = [311,587,929,1201]
def analyze():
    all_effects=[]
    n=0
    for seed in SEEDS:
        rows, chosen, quiet=choose(seed,(folder/f'{seed}.csv').read_text())
        n+=len(rows)
        picks=list(map(int,(folder/f'{seed}.picks').read_text().split()))
        assert picks==list(dict.fromkeys(chosen.values()))
        by_site={}
        for raw in csv.reader((folder/f'{seed}.truth').read_text().splitlines()):
            s, k = map(int,raw[:2])
            flow,predicted,fixed,observed,total,ref_share,ref_total=map(float,raw[2:])
            assert s==seed and k not in by_site and k in picks and abs(total-90)<.2 and abs(ref_total-90)<.2
            assert isclose(flow,rows[k][0],rel_tol=1e-10)
            assert isclose(predicted,rows[k][1],rel_tol=1e-10)
            volume=(ref_share+observed)*total-ref_share*ref_total
            by_site[k]=(flow,predicted,fixed,observed,volume)
            all_effects.append((flow,predicted,fixed,observed,volume))
        assert list(by_site)==picks
        print(seed,len(rows),'top and flow match',chosen['predicted']==chosen['flow'])
        for kind in ['gain','loss','typical']:
            k=chosen[kind]
            print(kind,k,'predicted / fixed / moving in pp, net change in mm³',*[round(x*100,6) for x in by_site[k][1:4]],round(by_site[k][4],6))
        random_edits=[abs(by_site[k][3]) for name,k in chosen.items() if name.startswith('random')]
        print('median and max random pp', median(random_edits)*100,max(random_edits)*100)
        print('largest among replays',max(by_site,key=lambda k: abs(by_site[k][3])))
        for row in csv.reader((folder/f'{seed}.bounds').read_text().splitlines()):
            key,portion,s,cnt=row[:4]
            assert int(s)==seed and int(cnt)==len(rows)//int(portion[-1])
            base,x,y,m,lo,hi=map(float,row[4:])
            assert x>=0 and y>=0 and lo<=min(m,0)<=max(m,0)<=hi
            # Recalculate the endpoints from the logged scalars rather than the printed interval.
            dlo,dhi=(m-sqrt(x*y))/2,(m+sqrt(x*y))/2
            print(key,portion,cnt,'bounds pp',round(100*dlo,5),round(100*dhi,5),'max endpoint drift pp',round(100*max(abs(dlo-lo),abs(dhi-hi)),9))
    print('candidates',n,'replays',len(all_effects),'correct sign',sum(x[1]*x[3]>0 for x in all_effects))
    print('max absolute error in pp', 100*max(abs(x[1]-x[3]) for x in all_effects))


if __name__ == '__main__':
    analyze()
