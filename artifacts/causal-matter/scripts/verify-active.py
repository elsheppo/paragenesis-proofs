#!/usr/bin/env python3
"""Offline replay of reacting-block studies, incl. adversarial metering checks."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import math
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("verification requires assertions")
os.chdir(Path(__file__).resolve().parents[1])
PY = sys.executable
BIN = Path("target/release/examples")
E = Path("evidence")
OUT = Path("out")
OUT.mkdir(exist_ok=True)
SIDES = [16,32,64]
RUST = ["active_probe","active_stage","active_grid","active_score","active_map",
        "active_signed","graded_input","enduring","boundary_block","stride"]
GRID = "16:3:0.002,0.004:0.10,0.08 32:3:0.001,0.002,0.003:0.11,0.09,0.07 32:2:0.001,0.002:0.08,0.06,0.04 32:7:0.0015,0.0025:0.13,0.10,0.08".split()
PILOT = "24:0:0.0015:0.28,0.2,0.14:fast 24:1:0.0015:0.28,0.2,0.14:fast 24:2:0.0015:0.28,0.2,0.14:fast 24:3:0.0015:0.28,0.2,0.14:fast 24:4:0.0015:0.28,0.2,0.14:fast 24:100:0.001,0.002:0.155,0.105:fast 24:103:0.001,0.002:0.16,0.13:fast".split()
FIRST = [203,205,6,8,11,13,16,204]

def run(*args, data=None):
    return subprocess.check_output(args,input=data)

def keys(sides, ids):
    return [f"{n}:{i}" for n in sides for i in ids]

def match(name, data):
    if data!=(E/name).read_bytes():
        (OUT/("failed-"+name)).write_bytes(data)
        raise ValueError(f"{name} mismatch, see out/failed-{name}")
    print("matched", name, len(data.splitlines())-1, "rows", flush=True)

def locks():
    # The only subsequent edits to either of the first two packers add
    # optional solver branches. Recreate the locked byte strings.
    for v in ("active","enduring","stride"):
        for row in (E/f"{v}_lock.sha256").read_text().splitlines():
            expected,path=row.split()
            data=Path(path).read_bytes()
            if path in ("scripts/growth-colab.py","scripts/score-growth.py") and v!="stride":
                who="a" if "colab" in path else "args"
                flag=f'if {who}.solver=="stride":\n    from stride_source import specialize\n    specialize(src)\n'.encode()
                assert data.count(flag)==1
                data=data.replace(flag,b'')
                if v=="active":
                    flag=f'if {who}.solver=="enduring":\n    src["signed.cuh"]=Path("scripts/signed.cuh").read_bytes()\n'.encode()
                    assert data.count(flag)==1
                    data=data.replace(flag,b'')
            assert sha256(data).hexdigest()==expected,(v,path)
    pins={"active":"02e8c2faca79e3252bc7bafa12da5fcaa63e601dc20f23394dd6d77d6df2aa2a",
          "enduring":"eb4a835913a541b5a2ef37a838213952d56768a99a9cc6f7e5ee966f6afd2707",
          "replicate":"d78d4eb8b26e560e32ce2c87be4e741f44d9400e70afce1f7eabaa3fb2c6a530"}
    for label,digest in pins.items():
        assert sha256(Path(f"examples/skip/{label}_blind.rs").read_bytes()).hexdigest()==digest
    print("Three method and challenge locks passed",flush=True)

def protocols():
    for exe,start in [("active_score",100),("enduring",200),("stride",300)]:
        short=0
        for i in range(start,start+(10 if start==100 else 20)):
            geometries=[]
            for n in SIDES:
                header,*p=run(BIN/exe,"--input",f"{n}:{i}").decode().splitlines()
                side,seed,length=map(int,header.split())
                assert side==n and length==len(p)
                ps=[list(map(float,row.split())) for row in p]
                assert all(len(s)==74 for s in ps)
                geometries.append((seed,[(s[0],*s[2:]) for s in ps]))
            assert geometries[0]==geometries[1]==geometries[2]
            def loads(s):
                return [sum(max(0.,x) for x in s[2+j::3]) for j in range(2)]
            assert min(loads(ps[0]))>0
            duration=sum(s[0] for s in ps)
            if start>100 and i<start+10:
                assert .32<=ps[-1][0]<=.56 and min(loads(ps[-1]))>=6-1e-12
                if len(ps)>1:
                    assert .03-1e-12<=duration-ps[-1][0]<=.105+1e-12
                else:
                    short+=1
            else:
                assert 2<=len(ps)<=5 and .22-1e-12<=duration<=.48+1e-12
        assert short==(5 if start>100 else 0)
    print("All challenge geometries and bath values agree across meshes",flush=True)

def rust():
    dev=keys([16,32],range(8))
    for name,args in (("active_probe",dev),("active_stage",dev),("active_grid",GRID),
                      ("active_map",PILOT),("active_signed",PILOT)):
        match(name+".tsv",run(BIN/name,*args))
    match("boundary_block.tsv",run(BIN/"boundary_block"))
    match("boundary_joint.tsv",run(BIN/"boundary_block","--joint"))
    for exe,label,case in [
        ("active_score","active_first",dev),
        ("active_score","active_cpu",keys([16,32],range(100,110))),
        ("enduring","active_refill",keys([32],range(10,18))),
        ("enduring","enduring_cpu",keys([16,32],range(200,220))),
        ("stride","stride_dev_cpu",keys([32],FIRST)),
        ("stride","stride_cpu",keys([16,32],range(300,320))),
    ]:
        raw=run(BIN/exe,"--both",*case)
        header,*rs=raw.splitlines()
        assert header.endswith(b"\tus") and len(rs)==2*len(case)
        match(label+".tsv",b"".join(x.rsplit(b"\t",1)[0]+b"\n" for x in raw.splitlines()))

def load_table(name):
    with (E/(name+".tsv")).open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    data={(int(r["n"]),int(r["case"]),r["mode"]):r for r in rows}
    assert len(data)==len(rows)
    return data

def path_envelope(key,raw):
    """Necessary constraints on an authentic span trace, no chemical information."""
    n=int(key.split(":")[0])
    spans=list(raw)
    for r in run(BIN/"stride","--input",key).splitlines()[1:]:
        t,c=r.split()[:2]
        total=float(t)
        end=math.ceil(total*(10*n*n+256))
        dt=total/end
        start=int(c)
        j=start
        high=.00136*1.4
        while j<end and spans:
            s=spans.pop(0)
            z=(j-start)/(end-start)
            cap=min(j//6+1,end-j)
            assert 1<=s<=cap
            if cap==1:
                j+=s
                continue
            if total>=.25 and j>start:
                # Peak never falls. Both factors in base*factor are positive
                # and nonincreasing in peak. Intersect all earlier upper limits.
                scale=(1.+7.*z*z)*(1. if n>=64 else 1.6)
                if s<cap:
                    high=min(high,s*dt/scale)
                assert high+1e-15>=max(.00089*.54,(s-1)*dt/scale),(key,j,s,high)
            else:
                if total>=.25:
                    h=.001*(1. if n>=64 else 1.6)
                elif start==0:
                    h=(.00033 if n>=64 else .00065)*(1.+3.*z)
                else:
                    h=(.0011 if n>=64 else .0019)*(1.+2.*z*z)
                assert s==min(cap,math.ceil(h/dt)),(key,j,s,h)
            j+=s
    assert not spans

def physical_witness(row):
    assert len(row)==79 and all(map(math.isfinite,row))
    end,spread,absolute,net=row[-4:]
    start=end-net
    assert 4*spread**2+net**2<=absolute+1e-10
    assert absolute<=min(start+end,2.-start-end)+1e-10

def envelope(path):
    for record in path.read_text().split("\nJ ")[1:]:
        k,*rows=record.splitlines()
        b,=[r for r in rows if r.split()[0]=="B"]
        path_envelope(":".join(k.split()),list(map(int,b.split()[1::2])))
        for r in rows:
            if r.startswith("D "):
                physical_witness(list(map(float,r.split()[1:])))

def receipts(deep=False):
    # Machine-independent replay of all recorded arrays. Time is aggregated
    # from device logs, never reconstructed by timing the CPU.
    for label,version,reps,expect in [
        ("active_development","active",2,["32:3",*keys([64],[3,0,1,2,4,5,6,7])]),
        ("active_blind","active",2,keys(SIDES,range(100,110))),
        ("enduring_pilot","enduring",1,keys([64],range(10))),
        ("enduring_main","enduring",2,keys(SIDES,range(200,210))),
        ("enduring_renew","enduring",2,keys(SIDES,range(210,220))),
        ("stride_pilot","stride",1,keys([64],[203,205,6,8,200,207,0,11,13,16])),
        ("stride_main","stride",2,keys(SIDES,range(300,310))),
        ("stride_renew","stride",2,keys(SIDES,range(310,320))),
    ]:
        path=E/(label+".dat")
        cases=[":".join(r.split()[1:]) for r in path.read_text().splitlines() if r.startswith("J ")]
        assert cases==expect,(label,cases)
        if version=="stride":
            envelope(path)
            audit=OUT/(label+"_audit.tsv")
            args=[PY,"scripts/score-stride.py",path,"--audit",audit]
            if label=="stride_main":
                assert [line.split()[1:3] for line in (E/"stride64.tsv").read_text().splitlines() if line.startswith("candidate ")]==[["64","300"],["64","307"]]
                args.extend(["--cpu",E/"stride64.tsv"])
            if deep and label!="stride_pilot":
                # The two Schur bisections need not pick identical step lengths.
                # Compare every extra Rust reading to independent device truth.
                programs=[x for x in expect if not x.startswith("64:")]
                dest=OUT/(label+"_readings.tsv")
                data=run(BIN/"stride","--candidate",*programs)
                assert data.count(b"candidate ")==len(programs)
                dest.write_bytes(data)
                match(label+".tsv",run(PY,"scripts/score-stride.py",path,"--cpu",dest))
        else:
            args=[PY,"scripts/score-growth.py",path]
            if version=="enduring":
                args.extend(["--solver",version,"--program",version])
        match(label+".tsv",run(*args,"--reps",str(reps)))
        if version=="stride":
            match(label+"_audit.tsv",audit.read_bytes())
        rows=load_table(label)
        assert len(rows)==2*len(expect)
        if "pilot" in label or "development" in label:
            continue
        cpu=load_table(version+"_cpu")
        # Rust tests each cell against the current best bracket. CUDA
        # bisects from zero in parallel, then reduces the upper bounds.
        # In V3 the step length itself depends on that bound.
        for key,d in rows.items():
            if key[0]==64:
                continue
            c=cpu[key]
            adaptive=version=="stride" and key[2]=="protected"
            fields="full" if adaptive else "full direct attempted accepted stages blocks monitors checks charged"
            for field in fields.split():
                assert c[field]==d[field],(key,field,c[field],d[field])
            if adaptive:
                assert 0<=float(c["bound"])<=.01 and float(c["error"])<=float(c["bound"])+1e-9
                assert 0<=float(c["drift"])<1e-9
            assert (c["fail"]=="true")==bool(int(d["fail"]))
            for field,atol in (("error",1e-11),("occupancy",1e-8),("uneven",1e-8),("abs_change",1e-8),("change",1e-8)):
                if c[field]!="-" and not (adaptive and field=="error"):
                    assert abs(float(c[field])-float(d[field]))<atol,(key,field)
    print("Archived GPU receipts and witness counts passed",flush=True)

def tamper():
    raw=(E/"stride_pilot.dat").read_text()
    lines=raw.splitlines()
    def change(line, at, value):
        items=line.split()
        items[at]=value
        return " ".join(items)
    for fake in [[1446,1687,1960],[51,42],[42,22,120],[42,1]]:
        try:
            path_envelope("64:203",fake)
        except AssertionError:
            continue
        raise ValueError(f"forged path accepted {fake}")
    for values in [[.32,.8,.8,.094],[.12,.01,.4,.04]]:
        try:
            physical_witness([0.]*75+values)
        except AssertionError:
            continue
        raise ValueError("impossible mineral movement")
    attacks=[]
    for prefix,index,value in [
        ("H ",1,"0"*64),("B ",1,"0"),("B ",2,"5"),("D ",77,"100"),
        ("D ",4,"nan"),("Y 1 ",8,"nan"),("Y 1 ",6,"0.8"),("R 0 1 ",11,"0"),
        ("R 0 0 ",16,"-42"),("R 0 1 ",12,"0.02"),("R 0 1 ",1,"1"),
        ("R 0 1 ",7,"0"),("R 0 1 ",10,"3"),("Y 1 ",0,None),("B",0,None),("D ",0,None)
    ]:
        line=next(r for r in lines if r.startswith(prefix))
        attacks.append(raw.replace(line+"\n","" if value is None else change(line,index,value)+"\n",1))
    attacks.append(raw.split("\nJ ")[0]+"\nJ "+raw.split("\nJ ")[1]+"\n")
    with TemporaryDirectory() as tmp:
        p=Path(tmp)/"altered.dat"
        for idx,text in enumerate(attacks):
            p.write_text(text)
            r=subprocess.run([PY,"scripts/score-stride.py",p,"--reps","1"],capture_output=True)
            assert r.returncode and not r.stdout,(idx,r.stdout)
        p.write_text(raw)
        for flag in ("-O","-OO"):
            r=subprocess.run([PY,flag,"scripts/score-stride.py",p,"--reps","1"],capture_output=True)
            assert r.returncode and not r.stdout and b"requires Python assertions" in r.stderr
    print("Rejected",len(attacks),"corrupted records and two disabled-check invocations",flush=True)


def host():
    # Test direct, protected and rollback from synthetic inputs, then
    # verify that the parser rejects out-of-domain or altered witnesses.
    subprocess.run([PY,"scripts/check_active.py","scripts/skip_gpu.cu"],check=True)
    subprocess.run([PY,"scripts/stride_source.py"],check=True)
    flags=["c++","-O3","-std=c++17","-ffp-contract=off","-DSKIP_HOST","-x","c++"]
    for binary,src in [("active-host","scripts/skip_active.cu"),("stride-host","out/stride-source/stride.cu")]:
        subprocess.run([*flags,src,"-o",OUT/binary],check=True)
    programs=["16:200","32:11","32:16","32:203"]
    digest=run(PY,"scripts/growth-colab.py","local-stride",*programs,"--solver","stride","--program","stride").strip()
    path=OUT/"local-stride.dat"
    with path.open("wb") as f:
        f.write(b"H "+digest+b"\n")
        for key in programs:
            inp=run(BIN/"stride","--input",key)
            f.write(b"J "+key.replace(":"," ").encode()+b"\n")
            for r in run(OUT/"active-host",data=inp).splitlines():
                f.write(b"D "+r+b"\n")
            f.write(run(OUT/"stride-host","2",data=inp))
    result=run(PY,"scripts/score-stride.py",path)
    counts=[s.split()[19] for s in result.splitlines() if b"protected" in s]
    assert counts==[b"0",b"0",b"1",b"0"], counts
    head,*rows=inp.splitlines()
    patch=rows[0].split()
    bad=[]
    for j,x in [(0,b"-0.1"),(0,b"nan"),(1,b"0"),(2,b"1.1"),(3,b"-2")]:
        changed=patch[:]
        changed[j]=x
        bad.append(head+b"\n"+b" ".join(changed)+b"\n")
    bad.extend([inp+b"0",b"3 77 1\n",b"4 -1 1\n",b"32 43 0\n"])
    for s in bad:
        assert subprocess.run([OUT/"stride-host"],input=s,capture_output=True).returncode!=0
    print("Rebuilt host solver with independent witness and nine malformed inputs",flush=True)

def main():
    locks()
    subprocess.run(["shasum","-a","256","-c",E/"RESEARCH.sha256"],check=True,stdout=subprocess.DEVNULL)
    subprocess.run(["cargo","+1.95.0","build","--release","--locked","--offline","-j","2",
                    *[x for n in RUST for x in ("--example",n)]],check=True)
    protocols()
    tamper()
    if "--receipts" not in sys.argv:
        host()
        match("stride_weight.tsv",run(PY,"scripts/weight-attack.py"))
        rust()
    if "--extended" in sys.argv:
        raw=run(BIN/"stride","--candidate","64:300","64:307")
        def untimed(data):
            return [r.rsplit(b" ",1)[0] if r.startswith(b"candidate ") else r for r in data.splitlines()]
        assert untimed(raw)==untimed((E/"stride64.tsv").read_bytes())
    receipts(deep="--extended" in sys.argv)
    match("growth_summary.tsv",run(PY,"scripts/report-growth.py"))
    match("growth_deletion.tsv",run(PY,"scripts/report-growth.py","--deletion"))
    print("Active chemistry verification passed.",flush=True)

if __name__=="__main__":
    main()
