"""Irregular region attacks and an independent check of layer storage charges."""
from pathlib import Path
import csv
import itertools
import json
import subprocess
import sys
import tempfile
from io import StringIO

if not __debug__:
    raise RuntimeError("verification requires assertions")
BASE=Path("evidence")
EXE=Path("out/cuts/cuts")
TESTS="32:400 32:401 32:500 32:11 32:203 34:405 64:400 64:500".split()
SHAPES="plane diagonal sphere peaks rest".split()

def lines(name):
    with (BASE/(name+".tsv")).open() as src:
        return list(csv.DictReader(src,delimiter="\t"))

def key(r):
    return r["n"]+":"+r["case"]

def summary():
    old={key(r):r for r in lines("cuts")}
    a,b=lines("regions"),lines("layers")
    assert [(key(r),r["shape"]) for r in a]==[(k,s) for k in TESTS for s in SHAPES]
    assert list(map(key,b))==TESTS
    for r in a:
        n,t,u,x,y,v=map(int,[r[j] for j in ("n","count","levels","within_01","observed_within_01","vacuous")])
        assert u==int(old[key(r)]["times"]) and 0<=x<=y<=u and 0<=v<=u-x
        h=r["shape"]
        if h!="sphere":
            assert t=={"diagonal":n**3//2,"plane":n*n,"peaks":512,"rest":n**3-512}[h]
        else:
            assert t==sum(25*sum((2*j+1-n)**2 for j in pt)<=9*n*n for pt in itertools.product(range(n),repeat=3))
        for j in ("max","mean"):
            assert 0<=float(r[j+"_error"])<=float(r[j+"_radius"])+1e-10<=.500000001
    for r in b:
        z=old[key(r)]
        n=int(r["n"])
        d=3*(n-8)
        w=int(z["windows"])
        assert r["full"]==z["full"] and r["base"]==z["base"] and z["times"]==r["levels"]
        total=int(r["levels"])
        assert int(r["width"])==d
        assert int(r["queries"])==3*n*total
        assert 0<=int(r["all_blocks"])<=int(r["all_levels"])<=int(r["central"])<=total
        assert 3*n*int(r["all_levels"])<=int(r["within_01"])<=int(r["queries"])
        volume=int(z["bytes"])+8*d*2*(w+1)
        assert int(r["bytes"])==volume
        increment=(3*(n**3+24)+2*d)*2*(w+1)+1024+48*n+256*(1+w)
        assert int(r["extra"])==int(z["extra"])+increment
        assert 0<=float(r["max_error"])<=float(r["max_bound"])+1e-10
    s=StringIO()
    writer=csv.writer(s,delimiter="\t",lineterminator="\n")
    def counts(rows,names):
        return [sum(int(r[j]) for r in rows) for j in names.split()]
    writer.writerow("shape levels guaranteed observed_ok vacuous max_radius max_error".split())
    for shape in SHAPES:
        group=[r for r in a if r["shape"]==shape]
        writer.writerow([shape,*counts(group,"levels within_01 observed_within_01 vacuous"),
                         *[f"{max(float(r[j]) for r in group):.10e}" for j in ("max_radius","max_error")]])
    t=StringIO()
    writer=csv.writer(t,delimiter="\t",lineterminator="\n")
    writer.writerow("group jobs full base index saving_pct bytes queryable central all_blocks all_levels queries guaranteed max_bound max_error".split())
    for name,rows in [("controls",b[3:6]),("medium",b[:3]),("large",b[6:]),("all",b)]:
        full,base,cost=counts(rows,"full base extra")
        writer.writerow([name,len(rows),full,base,cost,f"{100*(1-(base+cost)/full):.6f}",
                         *counts(rows,"bytes levels central all_blocks all_levels queries within_01"),
                         *[f"{max(float(r[j]) for r in rows):.10e}" for j in ("max_bound","max_error")]])
    return {"regions_summary":s.getvalue(),"layers_summary":t.getvalue()}

def archive():
    sample=Path("inputs/dual-feed.json")
    with tempfile.TemporaryDirectory() as d:
        dst=Path(d)/"record.bin"
        out=json.loads(subprocess.check_output([EXE,"--record-slabs",sample,dst]))
        meta=out.pop("cuts")
        assert meta==json.loads((BASE/"layers_example.json").read_bytes())
        assert out==json.loads((BASE/"dual-feed.json").read_bytes())
        assert dst.stat().st_size==meta["archive_bytes"]
        q=["slab 1 2155 0 15 16","fine 1 2155 15 0 0 16 32 32",
           "mask 1 2155 "+" ".join("16" if i%8==3 else "0" for i in range(512)),
           "1 2155 0 0 0 8 8 8","fine 1 2155 0 0 0 32 32 32"]
        q+=[f"slab 1 2155 {i} 0 32" for i in range(3)]
        q+=["mask 1 2155 "+"0 "*512,"mask 1 2155 "+"65 "*512,"slab 1 2155 0 0 33",
            "slab 1 2155 3 0 32","slab 1 1 1 0 1","fine 1 2155 2 0 0 2 3 3"]
        def read(queries):
            return subprocess.check_output([EXE,"--read",dst],input=("\n".join(queries)+"\n").encode(),stderr=-1).splitlines()
        answers=read(q)
        assert len(answers)==len(q) and answers==read(q[::-1])[::-1] and answers[8:]==[b"unavailable"]*6
        assert answers[1]==answers[2] and answers[1].endswith(b"\tfalse") and answers[0].endswith(b"\ttrue")
        assert answers[3]==answers[5]==answers[6]==answers[7]
        for i,j in [(0,1),(3,4)]:
            mid,r=map(float,answers[i].split()[:2])
            lo,hi=map(float,answers[j].split()[:2])
            assert lo-1e-10<=mid-r and mid+r<=hi+1e-10
        raw=dst.read_bytes()
        for bad in (raw[:-1],raw[:3000]+b"00"+raw[3002:]):
            dst.write_bytes(bad)
            proc=subprocess.run([EXE,"--read",dst],input=b"slab 1 2155 0 15 16\n",capture_output=True)
            assert proc.returncode and not proc.stdout
        dst.unlink()
        subprocess.run([EXE,"--record-slabs",sample,dst],check=True,stdout=-1)
        assert dst.read_bytes()==raw

def check(deep):
    for name,data in summary().items():
        assert (BASE/(name+".tsv")).read_text()==data
    if "--receipts" in sys.argv:return
    archive()
    cases=TESTS if deep else TESTS[:6]
    for mode,name,num in [("--shapes","regions",5),("--layers","layers",1)]:
        want=(BASE/(name+".tsv")).read_bytes().splitlines()[:1+num*len(cases)]
        got=subprocess.check_output([EXE,mode,*cases]).splitlines()
        assert got==want
        print("Replayed",name,len(cases),"runs",flush=True)

if __name__=="__main__":
    if "--price" in sys.argv:
        sys.stdout.write(summary()[sys.argv[-1]])
    else:
        check("--extended" in sys.argv)
        print("Region and layer verification passed",flush=True)
