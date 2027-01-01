"""Reprice all stages from block lengths, including retries and discarded work.
Apply score-growth to the remaining records. Emit only on successful checks.
"""
import argparse
from hashlib import sha256
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("verification requires Python assertions")
parser = argparse.ArgumentParser()
parser.add_argument("path", type=Path)
parser.add_argument("--reps", default=2, type=int)
parser.add_argument("--cpu", type=Path)
parser.add_argument("--audit", type=Path)
a = parser.parse_args()
exe = "target/release/examples/stride"

def count(k):
    return 1 if k == 1 else math.ceil(math.sqrt(2.05*k))

def validate(key, rows, block):
    n, case = key
    o = subprocess.check_output([exe,"--input",f"{n}:{case}"]).decode().splitlines()
    p = [row.split() for row in o[1:]]
    durs = [float(row[0]) for row in p]
    steps = [math.ceil(t*(10*n*n+256)) for t in durs]
    dt = [t/k for t,k in zip(durs,steps)]
    cuts = [int(row[1]) for row in p]
    d = [[float(v) for v in r.split()[1:]] for r in rows if r.startswith("D ")]
    assert len(d)==len(p) and len(block)%2==0
    scope = sum(steps)-sum(cuts)
    previous = 0.
    for r,b in zip(d,cuts):
        assert len(r)==79 and -1e-10<=r[75]<=1+1e-10
        assert 0<=r[76]<=r[77]+1e-10<=1+2e-10 and abs(r[78])<=r[77]+1e-10
        assert -1e-10<=r[75]-r[78]<=1+1e-10
        if not b:
            assert abs(r[78]-(r[75]-previous))<1e-10
        previous=r[75]
    records = [r.split() for r in rows if r.startswith("R 0 ")]
    assert [int(r[2]) for r in records]==[0,1,2]
    assert int(records[0][10])==3+4*len(p) and int(records[0][15])==0
    q = records[2]
    assert int(q[5])==int(q[6])==sum(steps) and int(q[15])==int(q[9])==0
    assert int(q[10])==3+16+6*len(p)
    sizes=[]
    for t,k in zip(dt,steps):
        j=0
        while j<k:
            b=min(k-j,1 if j<10 else min(j//2+1,math.ceil(.003/t)))
            j+=b
            sizes.append(b)
    assert [int(q[i]) for i in [7,8]]==[sum(map(count,sizes)),len(sizes)]
    r = records[1]
    direct,attempted,accepted,stages,blocks,monitors,reported=map(int,r[4:11])
    failed=int(r[15])
    assert failed in (0,1) and 0<=attempted<=scope and (not failed or attempted>0)
    assert accepted==(0 if failed else scope) and direct==sum(steps)-accepted
    assert failed or attempted==scope
    assert len(block)==2*blocks and bool(block)==bool(scope)
    assert stages==sum(map(count,block[::2])) and attempted==sum(block[::2])
    assert monitors==sum(block[1::2]) and all(1<=x<=4 for x in block[1::2])
    # A failing final block is charged even though it gets discarded.
    rest=list(zip(block[::2],block[1::2]))
    checks=3
    first=None
    singleton=[0]*len(p)
    for i,(k,t) in enumerate(zip(steps,cuts)):
        if t:
            checks+=4
        if t==k:
            continue
        if first is None:
            first=i
            checks+=16
        checks+=5
        while t<k:
            span,it=rest.pop(0)
            assert 1<=span<=min(k-t,t//6+1)
            checks+=it
            t+=span
            singleton[i]+=int(span==1)
            if failed and not rest:
                break
        if failed and not rest:
            checks+=5+4*(len(p)-first-1)
            break
        checks+=1
    assert not rest and reported==checks
    if not accepted:
        assert float(r[12])==0
    # Deduct the largest possible contribution from singleton blocks.
    x=y=0.
    if accepted:
        for s,t,row in zip(singleton,dt,d):
            x+=max(0.,row[76]-32*1.023**2*t*s)
            y+=max(0.,row[77]-128*(1.023**2-.0225)*t*s)
    return [n,case,len(p),len(block)//2,sum(singleton),int(bool(accepted and first+1<len(p))),f"{x:.10e}",f"{y:.10e}"]

raw=a.path.read_text()
assert raw.startswith("H ") and raw.endswith("\n") and a.reps>=1
parts=raw.split("\nJ ")
assert len(parts)>1
keys=set()
audit=["n\tcase\tpulses\tblocks\tsingletons\trenewed\tuneven_floor\tabsolute_floor"]
for case in parts[1:]:
    key,*rows=case.splitlines()
    key=tuple(map(int,key.split()))
    assert key not in keys
    keys.add(key)
    only,=[r for r in rows if r.split()[0]=="B"]
    info=validate(key,rows,list(map(int,only.split()[1:])))
    audit.append("\t".join(map(str,info)))
if a.cpu:
    lines=a.cpu.read_text().splitlines()[1:]
    seen=set()
    while lines:
        h=lines.pop(0).split()
        assert len(h)==12 and h[0]=="candidate" and 0<=float(h[-2])<=.01
        key=tuple(map(int,h[1:3]))
        assert key not in seen and key in keys
        seen.add(key)
        size=int(subprocess.check_output([exe,"--input",f"{key[0]}:{key[1]}"]).split()[2])
        for _ in range(size):
            y=lines.pop(0).split()
            assert len(y)==76 and all(math.isfinite(float(z)) for z in y)
    assert seen
with TemporaryDirectory() as tmp:
    path=Path(tmp)/"check.dat"
    path.write_text("".join(r for r in raw.splitlines(keepends=True) if r.split()[0]!="B"))
    command=[sys.executable,"scripts/score-growth.py",str(path),"--program","stride","--solver","stride","--reps",str(a.reps)]
    if a.cpu:
        command.extend(["--cpu",str(a.cpu)])
    result=subprocess.run(command,capture_output=True)
    if result.returncode:
        sys.stderr.buffer.write(result.stderr)
        result.check_returncode()
if a.audit:
    a.audit.write_text("\n".join(audit)+"\n")
print("Raw SHA256",sha256(raw.encode()).hexdigest(),file=sys.stderr)
sys.stderr.buffer.write(result.stderr)
sys.stdout.buffer.write(result.stdout)
