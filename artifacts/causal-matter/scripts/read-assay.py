"""Cross-check the supplementary experiment against pre-existing cold comparisons."""
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import math
import runpy
import subprocess
import sys

if not __debug__:
    raise RuntimeError("requires checks")

degree=runpy.run_path("scripts/interval-audit.py")["degree"]
assay=runpy.run_path("scripts/assay.py")

def read(path):
    data=path.read_text().split("\nJ ")
    assert data[0].startswith("H ") and data[-1].endswith("\n")
    trials={}
    for s in data[1:]:
        k,*lines=s.splitlines()
        key=k.replace(" ",":")
        assert key not in trials
        d=defaultdict(list)
        for line in lines:
            name,*r=line.split()
            assert all(math.isfinite(float(q)) for q in r)
            d[name].append(r)
        trials[key]=d
    return data[0].split()[1],trials

def verify(key,inp,live,old):
    n,i=map(int,key.split(":"))
    l=n**3
    assert live.keys()==({"P","C","Q","Y","B","D","S","G"}|({"A"} if "A" in live else set()))
    # All numerical readings and paths must be unchanged by instrumentation.
    for name in ("B","D"):
        assert live[name]==old[name],(key,name)
    assert live["Y"]==[r for r in old["Y"] if r[0]=="1"],key
    op,=[r for r in old["R"] if r[:2]==["0","1"]]
    N,_,_,_,_,blocks,_,_,charge=map(int,op[2:11])
    ceiling=float(op[11])
    failed=int(op[14])
    assert live["C"]==[[op[10],op[11],op[14]]]
    p,=live["P"]
    assert len(p)==8
    extra,steps,kept,calls=map(int,p[:4])
    reported,mean,absolute,spread=map(float,p[4:])
    rms,net,movement,deviation=map(float,live["Q"][0])
    assert len(live["Q"])==1
    trace=list(map(int,live["B"][0]))
    assert len(trace)==2*blocks
    # A rejection's final interval never reaches the callback.
    assert calls==blocks-failed
    windows=[]
    j=a=0
    for pulse,text in enumerate(inp.splitlines()[1:]):
        dt,t=text.split()[:2]
        end=math.ceil((10*n*n+256)*float(dt))
        t=int(t)
        while t<end and j<calls:
            k,r=trace[2*j:2*j+2]
            assert t+k<=end and k>0
            s=degree("allot",k)
            if l*k>(l+24)*(2*s+3+7*r)+256*(s+r+1):
                if windows and windows[-1][0]==pulse and sum(windows[-1][1:])==t:
                    windows[-1][2]+=k
                else:
                    windows.append([pulse,t,k])
                a+=1
            t+=k
            j+=1
    assert a==kept and j==calls
    assert extra==(24+kept)*(l+24)+256*(calls+21)
    if failed:windows=[]
    assert steps==sum(t[2] for t in windows)
    assert windows==[list(map(int,r[:3])) for r in live["A"]]
    endpoints=[float(v) for r in live["A"] for v in r[3:]]
    assert len(endpoints)==2*len(windows)
    assert all(0<=v<=.0022 for v in endpoints)
    assert all(a<=b+1e-13 for a,b in zip(endpoints,endpoints[1:]))
    assert not endpoints or max(endpoints)*math.sqrt(20)<=ceiling+1e-12
    assert abs(math.sqrt(8)*sum(endpoints)-reported)<1e-12
    assert 0<=rms<=reported+1e-10 and mean<=net+1e-10
    assert 0<=absolute<=movement+1e-10 and 0<=spread<=deviation+1e-10
    assert abs(net)<=movement+1e-10 and 0<=deviation<=movement+1e-10
    assert abs((mean+reported)-net)<=rms+1e-10
    assert movement-absolute<=reported+rms+1e-10
    assert deviation-spread<=.5*(reported+rms)+1e-10
    assert steps or all(x==0. for x in (net,mean,absolute,movement,deviation,spread,reported,rms))
    s,=live["S"]
    g,=live["G"]
    assert len(s)==20 and len(g)==2
    support=[]
    for q in (0,1):
        z=list(map(float,s[q*10:q*10+10]))
        assert 0<=z[0]<=z[-1]<=1 and all(a<=b for a,b in zip(z,z[1:]))
        bound=max([0.]+[a-(reported*2**j)**2 for j,a in enumerate(z,4)])
        fraction=int(g[q])/l
        assert bound<=fraction+1e-10 and 0<=fraction<=1
        if not steps: assert fraction==bound==0
        support.extend((bound,fraction))
    assert support[0]>=support[2]-1e-12 and support[1]>=support[3]
    return [n,i,N,charge,extra,steps,len(windows),failed,*p[4:],*live["Q"][0],*support]

def main(infile,raw):
    digest,observed=read(infile)
    old=read(raw)[1]
    inputs=[(k,subprocess.check_output(["target/release/examples/allot","--input",k])) for k in observed]
    assert digest==sha256(repr((assay["sources"](),inputs)).encode()).hexdigest()
    rows=[verify(k,s,observed[k],old[k]) for k,s in inputs]
    assert rows
    w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    w.writerow("n case full base extra selected runs failed uncertainty net_min absolute_min spread_min rms true_net true_absolute true_spread above_01_min above_01_actual above_05_min above_05_actual".split())
    w.writerows(rows)

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
