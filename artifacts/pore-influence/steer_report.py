"""Check recorded controls, signs, raw volumes and the actual selections before summarizing."""
import csv
from math import isclose
import random
from steer import out, SEEDS

def audit():
    hits = outside = chosen_out = 0
    for j,seed in enumerate(SEEDS):
        patches={}
        for s,k,n,flow,score in csv.reader((out/f'{seed}.csv').read_text().splitlines()):
            assert int(s)==seed and int(n)>=30
            patches[int(k)]=(float(flow),float(score))
        plans={k:list(map(int,v.split(','))) for k,v in [line.split('=') for line in (out/f'{seed}.plan').read_text().splitlines()]}
        assert plans['random']==random.Random(23917+seed).sample(sorted(patches),16)
        by_score=sorted(patches,key=lambda k:patches[k][1])
        assert plans['loss']==by_score[:16] and plans['gain']==by_score[-16:]
        assert plans['quiet']==sorted(patches,key=lambda k:abs(patches[k][1]))[:len(patches)//4]
        assert plans['flow']==sorted(patches,key=lambda k:patches[k][0])[-16:]
        data=list(csv.reader((out/f'{seed}.truth').read_text().splitlines()))
        assert [r[2] for r in data]==list(plans)
        print(seed, len(patches),'candidates')
        for s,quad,name,n,*values in data:
            assert (int(s),int(quad),int(n))==(seed,j,len(plans[name]))
            p,m,lo,hi,ref,d,net,v0,v=map(float,values)
            assert abs(p-sum(patches[k][1] for k in plans[name]))<1e-8
            assert abs(m-lo-hi)<1e-8 and lo<=min(m,0) and max(0,m)<=hi
            assert abs(net-((ref+d)*v-ref*v0))<1e-6
            assert max(abs(v0-90),abs(v-90))<0.2
            outside+=int(d>hi or d<lo)
            if name in ('gain','loss'):
                hits+=int(p*d>0 and p*net>0)
                chosen_out+=int(d>hi or d<lo)
            print(f'{name:6} n={n:>3} baseline {ref*100:.3f}%   change {100*d:+.4f} pp   volume {net:+.4f} mm³')
    print('Correct intended signs in both measures',hits,'Moving results outside fixed interval',outside,'of which targeted',chosen_out)

if __name__=='__main__':
    audit()
