"""Independent timing intervention. All ranking choices precede growth."""
import csv
from pathlib import Path
import hashlib
import os
from temporal import HELD, quadrant, measure, run
from screen import run as probe
from timeseries import read, eligible

def prepare(seeds=HELD,manifest='new.sha256'):
    digests=[]
    for seed in seeds:
        os.environ['PORE_QUADRANT']=str(quadrant(seed))
        raw=probe(seed,'plan')
        rows=sorted((float(p),int(k)) for s,k,n,f,p in csv.reader(raw.splitlines()))
        assert rows[15][0]<0
        plan='loss='+','.join(str(k) for _,k in rows[:16])
        for filename,content in [(f'{seed}.plan',plan),(f'{seed}-candidates.csv',raw)]:
            dest=run/filename
            dest.write_text(content)
            digests.append(hashlib.sha256(dest.read_bytes()).hexdigest()+'  '+filename)
        print(seed,len(rows),plan,flush=True)
    (run/manifest).write_text('\n'.join(digests)+'\n')

def check():
    for seed in HELD:
        a,b=[read(seed,c,fine=True) for c in ('1000','0100')]
        print(seed,'dose match',eligible(a),eligible(b),'max mass error',max(abs(v-90*i) for seq in (a,b) for i,(_,_,v) in enumerate(seq,1)))
        assert eligible(a) and eligible(b)
        print('first minus second, by pulse and sum',*[round(x[0]-y[0],5) for x,y in zip(a,b)],round(sum(x[0]-y[0] for x,y in zip(a,b)),5))

if __name__=='__main__':
    prepare()
    for seed in HELD:
        measure(seed,['1000','0100'],fine=True)
    check()
