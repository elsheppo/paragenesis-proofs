"""Check all 76 readings per pulse, work, timing pairs and the activity witness."""
import argparse
import csv
import math
from pathlib import Path
from statistics import median
import subprocess
from collections import defaultdict
from hashlib import sha256
import sys

p=argparse.ArgumentParser()
p.add_argument("path",type=Path)
p.add_argument("--program",default="active_score")
p.add_argument("--solver",default="growth")
p.add_argument("--reps",type=int,default=2)
p.add_argument("--cpu",type=Path)
args=p.parse_args()
exe="target/release/examples/"+args.program
chunks=args.path.read_text().strip().split("\nJ ")
digest=chunks.pop(0).split()[1]
assert chunks and len(digest)==64
header="n case mode full direct attempted accepted stages blocks monitors checks charged bound error drift occupancy uneven abs_change change fail dense_us method_us".split()
out=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
out.writerow(header)
group=defaultdict(list)
inputs=[]
keys=set()
largest=0.
rows=0
cpu={}
if args.cpu:
    lines=args.cpu.read_text().splitlines()[1:]
    while lines:
        h=lines.pop(0).split()
        assert h[0]=="candidate"
        key=(int(h[1]),int(h[2]))
        size=int(subprocess.check_output([exe,"--input",f"{key[0]}:{key[1]}"]).split()[2])
        cpu[key]=(h,[list(map(float,s.split())) for s in lines[:size]])
        del lines[:size]
def compare(x,y):
    assert len(x)==len(y) and len(x)>0
    assert all(len(a)==len(b)==76 for a,b in zip(x,y))
    return max(abs(u-v) for a,b in zip(x,y) for u,v in zip(a,b))
def mass(y):
    sums=[0.,0.,0.]
    worst=0.
    for a in y:
        for i in range(72):
            sums[i%3]+=.05*a[i]
        for j in range(3):
            worst=max(worst,abs(sums[j]-a[72+j]-(a[75]/4 if j<2 else 0)))
    return worst
for chunk in chunks:
    k,*ls=chunk.splitlines()
    n,c=map(int,k.split())
    assert (n,c) not in keys
    keys.add((n,c))
    raw=subprocess.check_output([exe,"--input",f"{n}:{c}"])
    inputs.append(raw)
    first,*pulses=raw.splitlines()
    assert int(first.split()[0])==n and int(first.split()[2])==len(pulses)
    ticks=[math.ceil(float(p.split()[0])*(10*n*n+256)) for p in pulses]
    cuts=[int(p.split()[1]) for p in pulses]
    scope=sum(t-j for t,j in zip(ticks,cuts))
    d=[]
    timing={0:[],1:[],2:[]}
    y={0:[],1:[],2:[]}
    for line in ls:
        kind,*w=line.split()
        assert all(math.isfinite(float(x)) for x in w)
        if kind=="D":
            assert len(w)==79 and float(w[76])>=0 and float(w[77])>=abs(float(w[78]))-1e-12
            d.append(list(map(float,w)))
        elif kind=="R":
            assert len(w)==16
            t,m=map(int,w[:2])
            assert t==len(timing[m]) and float(w[-1])>0
            if t:
                assert w[2:-1]==timing[m][0][:-1]
            timing[m].append(w[2:])
        else:
            assert kind=="Y" and len(w)==77
            y[int(w[0])].append(list(map(float,w[1:])))
    assert len(d)==len(pulses)
    rows+=len(d)
    truth=[a[:76] for a in d]
    assert mass(truth)<1e-9 and compare(truth,y[0])<1e-10
    for i,j in enumerate(cuts):
        assert 0<=j<=ticks[i] and (j<ticks[i] or d[i][76:]==[0.,0.,0.])
    if (n,c) in cpu:
        h,x=cpu[n,c]
        assert int(h[3])==sum(ticks)*n**3
        assert compare(x,truth)<=float(h[-2])+1e-9 and mass(x)<1e-9
        largest=max(largest,compare(x,y[1]))
    for m in range(3):
        assert len(timing[m])==(1 if m==2 else args.reps)
        rec=timing[m][0]
        full,direct,attempted,accepted,stages,blocks,monitors,checks,charged=map(int,rec[:9])
        bound,err,drift,fail=map(float,rec[9:13])
        assert full==n**3*sum(ticks) and direct+accepted==sum(ticks)
        assert min(direct,accepted,stages,blocks,monitors)>=0 and checks>=3 and attempted>=accepted
        assert fail in (0.,1.) and (not fail or direct==sum(ticks))
        assert charged==direct*n**3+(n**3+24)*(2*stages+2*blocks+6*monitors+checks)+256*(stages+monitors+len(pulses))
        assert abs(compare(y[0],y[m])-err)<1e-13 and abs(mass(y[m])-drift)<1e-13
        error=compare(truth,y[m])
        if m<2:
            assert drift<1e-9 and 0<=bound<=.01 and error<=bound+1e-9
        if not m:
            assert direct==sum(ticks) and attempted==stages==blocks==monitors==0
            continue
        if m==1:
            assert accepted==(0 if fail else scope)
        def us(v): return median(float(x[-1]) for x in timing[v])
        activity=[sum(r[j] for r in d) for j in range(76,79)] if m==1 and accepted else [0.]*3
        out.writerow([n,c,("direct","protected","probe")[m],*rec[:9],rec[9] if m==1 else "-",error,drift,
                       max(a[75] for a in d),*activity,int(fail),us(0),us(m)])
        group[n,m].append((full,charged,error,drift,fail,us(0),us(m),accepted*n**3,activity[1],bound))
src={f:(Path("scripts")/f).read_bytes() for f in dict.fromkeys(
    ["skip_gpu.cu","skip_active.cu","active.cu","tube.cuh","growth.cu",args.solver+".cu"])}
if args.solver=="enduring":
    src["signed.cuh"]=Path("scripts/signed.cuh").read_bytes()
if args.solver=="stride":
    from stride_source import specialize
    specialize(src)
assert sha256(repr((src,inputs,args.reps,args.solver)).encode()).hexdigest()==digest
assert all(k in keys for k in cpu)
print("Schedules",len(keys),"pulses",rows,"CPU subset",len(cpu),"peak device to CPU",largest,file=sys.stderr)
for m in (1,2):
    for n in sorted({key[0] for key in keys})+[0]:
        l=[r for (i,j),table in group.items() if m==j and n in (i,0) for r in table]
        v=list(zip(*l))
        print("side", n or "pooled","checked" if m==1 else "unverified",len(l),"failed",int(sum(v[4])),
              "charged %+6.2f%% saved, %.3fx speed, %.2f%% advanced, max error %.4g bound %.4g drift %.3g active %.4g" %
              (100*(1-sum(v[1])/sum(v[0])),sum(v[5])/sum(v[6]),100*sum(v[7])/sum(v[0]),max(v[2]),max(v[9]),max(v[3]),sum(v[8])),
              file=sys.stderr)
