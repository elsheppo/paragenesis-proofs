"""Which active intervals actually saved charged work?

Independent of timing. Reprice each attempted block, then remove the maximum
physical contribution of all non-saving blocks from the activity witness.
"""
import argparse
import csv
from pathlib import Path
import math
import subprocess
import sys

if not __debug__:
    raise RuntimeError("requires assertions")

def degree(solver,k):
    assert k>=1
    if k==1:
        return 1
    # Integer-only square root independent of the two proposal implementations.
    a,b=(41*k,20) if solver=="stride" else (1134*(k-1)+625,625)
    return 1+math.isqrt((a-1)//b)

def spans(solver,n,t,end,dt,raw):
    # Validate the possible range of each adaptive span independent of output counts.
    top=.00136*1.4
    v4=solver=="allot"
    start=t
    while t<end:
        k,it=next(raw)
        assert 1<=it<=4
        cap=min(end-t,t//6+1)
        assert 1<=k<=cap
        z=(t-start)/(end-start)
        scale=1. if n>=64 else 1.6
        if cap==1:
            pass
        elif dt*end>=.25-1e-14 and t>start:
            growth=(1.+7.*z*z)*scale
            low=.81 if v4 else 1.
            if k<cap:
                top=min(top,k*dt/(low*growth))
            high=1.
            if v4:
                high=min(1.68,1.22+.75*z)
                if top<(.00152-.000086*4.8)*(1.70-.17*4.8)-1e-14:
                    high=min(1.68,1.01+.85*z)
            assert top+1e-14>=max(.00089*.54,(k-1)*dt/(high*growth))
        else:
            if dt*end>=.25-1e-14:
                h=.001*scale
            elif start==0:
                h=(.00033 if n>=64 else .00065)*(1.+3.*z)
            elif v4:
                h=(.001 if n>=64 else .00155)*(1.+2.*z*z)
            else:
                h=(.0011 if n>=64 else .0019)*(1.+2.*z*z)
            assert k==min(cap,math.ceil(h/dt))
        t+=k
        yield k,it

def audit(solver,key,rows):
    n,i=map(int,key.split())
    head,*full=subprocess.check_output(["target/release/examples/"+solver,"--input",f"{n}:{i}"]).splitlines()
    assert int(head.split()[0])==n
    readings=[list(map(float,r.split()[1:])) for r in rows if r.startswith("D ")]
    assert len(readings)==len(full)
    trace,=[list(map(int,r.split()[1:])) for r in rows if r.split()[0]=="B"]
    rec,=[r.split() for r in rows if r.startswith("R 0 1 ")]
    accepted,stages,blocks,monitors,checks=map(int,rec[6:11])
    assert len(trace)==2*blocks
    refused=int(rec[15])
    vertices=n**3
    assert refused in (0,1) and (not refused or not accepted)
    ceiling=0
    pos=adv=strict=bad=spent=0
    x=y=0.
    net=0
    for s,q in zip(full,readings):
        T,start=s.split()[:2]
        T=float(T)
        k=math.ceil(T*(10*n*n+256))
        start=int(start)
        skip=0
        if start==k or refused and pos==blocks:
            continue
        iters=iter(zip(trace[2*pos::2],trace[2*pos+1::2]))
        for b,m in spans(solver,n,start,k,T/k,iters):
            count=degree(solver,b)
            allocated=(vertices+24)*(2*count+2+7*m)+256*(count+m)
            profit=b*vertices-allocated
            spent+=allocated
            net+=profit
            if profit>0:
                strict+=b
                ceiling+=profit
            else:
                skip+=b
                bad+=1
            adv+=b
            pos+=1
            if refused and pos==blocks:
                break
        # Reading indices 76 and 77 measure scaled solid increment over the
        # entire affected portion of this pulse. Bound omitted variation.
        x+=max(0.,q[76]-skip*(T/k)*32.*1.023**2)
        y+=max(0.,q[77]-skip*(T/k)*128.*(1.023**2-.0225))
    assert pos==blocks and adv==int(rec[5])
    assert accepted==(0 if refused else adv)
    overhead=(vertices+24)*(checks-monitors)+256*len(readings)
    assert overhead>=0
    assert spent+overhead+int(rec[4])*vertices==int(rec[11])
    assert int(rec[3])-int(rec[11])==(net if not refused else -spent)-overhead
    if refused:
        strict=ceiling=0
        x=y=0.
    return [n,i,adv,accepted,blocks,bad,strict,strict*vertices,ceiling,spent,overhead,
            int(rec[3])-int(rec[11]),f"{y:.10e}",f"{x:.10e}"]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("solver",choices=["stride","allot"])
    p.add_argument("record",type=Path)
    args=p.parse_args()
    records=args.record.read_text().split("\nJ ")[1:]
    out=[]
    for section in records:
        key,*rows=section.splitlines()
        out.append(audit(args.solver,key,rows))
    assert out and len({tuple(r[:2]) for r in out})==len(records)
    w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    w.writerow("n case attempted accepted blocks expensive beneficial covered gross spent setup net movement_min spread_min".split())
    w.writerows(out)

if __name__=="__main__":
    main()
