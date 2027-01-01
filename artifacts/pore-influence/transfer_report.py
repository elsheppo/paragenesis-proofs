"""Check the exact spatial mapping of the frozen choices across resolutions."""
import csv
from steer import SEEDS,out

if __name__=='__main__':
    hits, ratios, outside = 0, [], 0
    for j,seed in enumerate(SEEDS):
        coarse={r[2]:r for r in csv.reader((out/f'{seed}.truth').read_text().splitlines())}
        plans={k:list(map(int,v.split(','))) for k,v in [line.split('=') for line in (out/f'{seed}.plan').read_text().splitlines()]}
        fine=list(csv.reader((out/f'{seed}.fine').read_text().splitlines()))
        assert [r[2] for r in fine]==['gain','loss','quiet']
        for s,q,name,n,h,r,d,vol,t0,t in fine:
            assert int(s)==seed and int(q)==j and int(n)==len(plans[name]) and float(h)==0.15
            for k in plans[name]:
                assert 2 <= k%60 <= 58 and k//60<48
                assert (2*k)%120==2*(k%60) and (2*k)//120==k//60
            r,d,vol,t0,t=map(float,(r,d,vol,t0,t))
            assert abs(vol-((r+d)*t-r*t0))<1e-6 and max(abs(t0-90),abs(t-90))<.2
            pred,lo,hi,previous=map(float,[coarse[name][i] for i in [4,6,7,9]])
            if name!='quiet':
                hits+=int(pred*d>0 and pred*vol>0)
                ratios.append(d/previous)
            print(seed,name, f'{100*r:.3f} -> {100*(r+d):.3f}%, {100*d:+.3f} pp, {vol:+.3f} mm³')
    print('Both signs correct',hits,'fine/coarse share-effect ratios',min(ratios),max(ratios))
