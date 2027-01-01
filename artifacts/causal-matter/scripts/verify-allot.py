"""Replay the locked forecast and the independently priced activity measurement."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import math
import os
import runpy
import subprocess
import sys

if not __debug__:
    raise RuntimeError("verification requires assertions")
os.chdir(Path(__file__).resolve().parents[1])
prior=runpy.run_path("scripts/verify-active.py")
run,keys,match,load_table=(prior[k] for k in ("run","keys","match","load_table"))
E,OUT,BIN,PY=(prior[k] for k in ("E","OUT","BIN","PY"))
COHORTS=[("allot",400,"reproduce","c66d5d9769f0522b267e0a42d00f7f2602c527bfb747fcc9b0061583399707c2"),
         ("confirm",500,"falsify","c2e19977802839de69359e0d9cddc1d8c21f901eca36406a427db011a78a9c46")]
SIDES=[16,32,64]

def check_inputs(label,index,name,expected):
    assert sha256(Path(f"examples/skip/{name}_blind.rs").read_bytes()).hexdigest()==expected
    singles=0
    for i in range(index,index+20):
        programs=[]
        for n in SIDES:
            header,*rows=run(BIN/"allot","--input",f"{n}:{i}").splitlines()
            side,seed,p=map(int,header.split())
            assert side==n and p==len(rows)
            pulses=[list(map(float,r.split())) for r in rows]
            programs.append((seed,[(a[0],*a[2:]) for a in pulses]))
            assert all(len(a)==74 for a in pulses)
            for a in pulses:
                assert 0<a[0]<=1
                for j in range(2,74,3):
                    v=a[j:j+3]
                    assert v==[-1.]*3 or all(0<=x<=1 for x in v)
        assert programs[0]==programs[1]==programs[2]
        def load(a):
            return min(sum(max(0.,x) for x in a[j::3]) for j in (2,3))
        assert load(pulses[0])>0
        if i<index+10:
            assert .32<=pulses[-1][0]<=.56 and load(pulses[-1])>=6-1e-12
            if p==1: singles+=1
            else: assert .03-1e-12<=sum(a[0] for a in pulses[:-1])<=.105+1e-12
        else:
            assert 2<=p<=5 and .22-1e-12<=sum(a[0] for a in pulses)<=.48+1e-12
    assert singles==5,label
    print("Verified sealed inputs",label,flush=True)

def feasible(d,h):
    prior["physical_witness"](d)
    _,w,a,mu=d[-4:]
    if not h:
        assert w==a==mu==0
        return
    lo,hi=min(1.,128*.0225*h),min(1.,128*(1.023**2-.0225)*h)
    # Hard caps on positive and negative volume needed by the two
    # one-sided first moments. Convexity maximizes deviations on each
    # signed part by putting the mass at its endpoints.
    p,q=(a+mu)/(2*hi),(a-mu)/(2*lo)
    assert min(p,q)>=-1e-10 and p+q<=1+1e-10
    bound=p*abs(hi-mu)+q*abs(-lo-mu)+(1-p-q)*abs(mu)
    assert a-abs(mu)-1e-10<=2*w<=bound+1e-10 and w>=0

def activity(solver,path):
    for block in path.read_text().split("\nJ ")[1:]:
        key,*data=block.splitlines()
        n=int(key.split()[0])
        d=[list(map(float,r.split()[1:])) for r in data if r.startswith("D ")]
        rows=run(BIN/solver,"--input",key.replace(" ",":")).splitlines()[1:]
        assert len(d)==len(rows)
        for r,t in zip(d,rows):
            duration,cut=t.split()[:2]
            duration=float(duration)
            ticks=math.ceil(duration*(10*n*n+256))
            feasible(r,duration*(ticks-int(cut))/ticks)

def untimed(data):
    head,*rows=data.splitlines()
    assert head.endswith(b"\tus")
    assert all(len(r.split(b"\t"))==len(head.split(b"\t")) for r in rows)
    return b"".join(r.rsplit(b"\t",1)[0]+b"\n" for r in [head,*rows])

def strip_candidates(data):
    return [r.rsplit(b" ",1)[0] if r.startswith(b"candidate ") else r for r in data.splitlines()]

def compare_cpu(label,index,extended,quick):
    small=keys([16,32],range(index,index+20))
    if not quick:
        match(label+"_cpu.tsv",untimed(run(BIN/"allot","--both",*small)))
    large=keys([64],[index,index+7])
    raw=(E/(label+"64.tsv")).read_bytes()
    assert [b":".join(x.split()[1:3]).decode() for x in raw.splitlines() if x.startswith(b"candidate ")]==large
    if extended:
        assert strip_candidates(run(BIN/"allot","--candidate",*large))==strip_candidates(raw)
    return load_table(label+"_cpu")

def arm(label,index,name,offset,cpu,extended):
    tag=label+"_"+name
    path=E/(tag+".dat")
    expected=keys(SIDES,range(index+offset,index+offset+10))
    actual=[r.splitlines()[0].replace(" ",":") for r in path.read_text().split("\nJ ")[1:]]
    assert expected==actual
    file=OUT/(tag+"_audit.tsv")
    score=[PY,"scripts/allot.py","score",path]
    args=["--audit",file]
    if not offset:args+=["--cpu",E/(label+"64.tsv")]
    match(tag+".tsv",run(*score,*args))
    match(tag+"_audit.tsv",file.read_bytes())
    activity("allot",path)
    match(tag+"_strict.tsv",run(PY,"scripts/interval-audit.py","allot",path))
    if extended:
        extra=OUT/(tag+"_readings.tsv")
        small=[x for x in expected if not x.startswith("64:")]
        data=run(BIN/"allot","--candidate",*small)
        assert data.count(b"candidate ")==len(small)
        extra.write_bytes(data)
        match(tag+".tsv",run(*score,"--cpu",extra))
    data=load_table(tag)
    assert len(data)==60
    for key,d in data.items():
        if key[0]==64:continue
        c=cpu[key]
        assert c["full"]==d["full"]
        if key[-1]=="probe":
            for j in "direct attempted accepted stages blocks monitors checks charged".split():
                assert d[j]==c[j]
            assert abs(float(c["error"])-float(d["error"]))<1e-11
        else:
            assert 0<=float(c["error"])<=float(c["bound"])+1e-9 and 0<=float(c["bound"])<=.01
            assert (c["fail"]=="true")==bool(int(d["fail"]))
            for j in ("uneven","abs_change","change"):
                assert abs(float(c[j])-float(d[j]))<1e-8
        assert abs(float(c["occupancy"])-float(d["occupancy"]))<1e-8
        assert 0<=float(c["drift"])<1e-9

def challenger():
    for values,h in [([.5,.5,.5,0.],.3),([.2,.0,.1,0.],.1),([.2,.01,.3,0.],.001),([.2,.01,.2,0.],0.)]:
        try:feasible([0.]*75+values,h)
        except AssertionError:continue
        raise AssertionError("impossible variation accepted")
    check=runpy.run_path("scripts/interval-audit.py")
    for path in ((1,),(1000,), (42,1), (42,300)):
        try:
            n=64
            last=run(BIN/"allot","--input","64:400").splitlines()[-1].split()
            t,start=float(last[0]),int(last[1])
            k=math.ceil(t*(10*n*n+256))
            raw=iter((b,1) for b in path)
            seq=check["spans"]("allot",n,start,k,t/k,raw)
            for _ in path:next(seq)
        except AssertionError:continue
        raise AssertionError(("impossible path accepted",path))
    print("Rejected four impossible paths and four impossible chemical witnesses",flush=True)

def local():
    # Includes a real change of exterior fluid, a tough unbalanced feed,
    # and an unaccelerated side. Reconstruct witnesses in separate processes.
    label="test-merit"
    cases=["16:200","32:11","32:203"]
    run(PY,"scripts/host-growth.py","test-price","allot",*cases)
    run(PY,"scripts/assay.py",label,*cases,"--host")
    p=OUT/"test-price.dat"
    run(PY,"scripts/allot.py","score",p)
    activity("allot",p)
    a=OUT/(label+".dat")
    result=run(PY,"scripts/read-assay.py",a,p)
    assert len(result.splitlines())==4
    with TemporaryDirectory() as root:
        fake=Path(root)/"forged.dat"
        for first,idx,bad in (("A ",3,"100"),("P ",1,"1"),("Q ",1,"1"),("C ",1,"0"),("B ",1,"1"),("P ",8,"0.7"),("G ",1,"-1"),("G ",2,"999999"),("S ",2,"2"),("S ",1,"nan")):
            data=a.read_bytes()
            x=next(r for r in data.splitlines() if r.startswith(first.encode()))
            r=x.split()
            r[idx]=bad.encode()
            fake.write_bytes(data.replace(x+b"\n",b" ".join(r)+b"\n",1))
            q=subprocess.run([PY,"scripts/read-assay.py",fake,p],capture_output=True)
            assert q.returncode and not q.stdout
    print("Recomputed independent movement. Ten corrupted records rejected",flush=True)


def proof(label,index):
    expected=keys([32,64],range(index,index+10))
    a=E/(label+"_merit.dat")
    k=[row[2:].replace(" ",":") for row in a.read_text().splitlines() if row.startswith("J ")]
    assert k==expected
    match(label+"_merit.tsv",run(PY,"scripts/read-assay.py",a,E/(label+"_main.dat")))

def rust_activity(extended,quick):
    cases=keys([32],range(400,420))
    large=keys([64],[400,407])
    saved=(E/"allot_within.tsv").read_bytes().splitlines()
    assert [b":".join(r.split()[:2]).decode() for r in saved[1:]]==cases+large
    score=load_table("allot_cpu")
    preds=[r.split() for r in (E/"allot64.tsv").read_text().splitlines() if r.startswith("candidate ")]
    for line in saved[1:]:
        n,i,full,cost,extra,kept,groups,f,*fields=line.decode().split()
        n,i=int(n),int(i)
        if n==32:
            r=score[n,i,"protected"]
            assert (full,cost,f)==(r["full"],r["charged"],r["fail"])
            assert int(kept)<=int(r["accepted"])
        else:
            q,=[p for p in preds if int(p[2])==i]
            assert (full,cost)==(q[3],q[9]) and int(kept)<=int(q[6])
        assert int(extra)>=4*(n**3+24)+256 and int(groups)<=int(kept)
        u,net,a,w,rms,s,y,b=map(float,fields)
        assert 0<=rms<=u+1e-10 and abs(net+u-s)<=rms+2e-10
        assert 0<=a<=y+1e-10 and 0<=w<=b+1e-10
    if quick:return
    run(PY,"scripts/within.py")
    exe=OUT/"within/measure"
    env=dict(os.environ)
    env["WITHIN_FORCE_RECOVERY"]="1"
    match("allot_force.tsv",untimed(subprocess.check_output([exe,"32:400"],env=env)))
    subset=cases+(large if extended else [])
    # Check that the stand-alone certificate is identical without any reference run.
    pred=untimed(run(exe,"--predict",*subset))
    want=b"".join(b"\t".join(row.split(b"\t")[:12])+b"\n" for row in saved[:1+len(subset)])
    assert pred==want
    oracle=untimed(run(exe,*subset))
    assert oracle==b"\n".join(saved[:1+len(subset)])+b"\n"
    env=dict(os.environ)
    env["WITHIN_SUPPORT"]="1"
    raw=subprocess.check_output([exe,"--predict","32:400","32:203","32:11","16:400"],env=env)
    match("support_rust.tsv",untimed(raw))
    oracle=subprocess.check_output([exe,"32:400","32:203","32:11","16:400"],env=env)
    assert untimed(raw)==b"".join(b"\t".join(s.split(b"\t")[:14])+b"\n" for s in oracle.splitlines())
    print("Standalone and checked endpoint estimates match for",len(subset),"programs",flush=True)

def comparisons():
    args=keys(SIDES,range(400,410))
    match("allot_crossover.tsv",run(PY,"scripts/crossover.py","check",*args,
        "--score",E/"allot_crossover.dat","--reference",E/"allot_main.dat"))
    for name in ("joined","breakdown","merit","crossed"):
        match("growth_"+name+".tsv",run(PY,"scripts/replication.py",name))

def outside(quick):
    expected=keys(SIDES,range(600,606))
    path=E/"outside.dat"
    actual=[r.splitlines()[0].replace(" ",":") for r in path.read_text().split("\nJ ")[1:]]
    assert expected==actual
    job=BIN/"off_support"
    for i in range(600,606):
        programs=[]
        for n in SIDES:
            h,*p=run(job,"--input",f"{n}:{i}").splitlines()
            side,seed,num=map(int,h.split())
            assert n==side and num==len(p)
            programs.append((seed,[(r.split()[0],*r.split()[2:]) for r in p]))
        assert programs[0]==programs[1]==programs[2]
    audit=OUT/"outside_audit.tsv"
    match("outside.tsv",run(PY,"scripts/off-support.py","score",path,"--audit",audit))
    match("outside_audit.tsv",audit.read_bytes())
    activity("off_support",path)
    match("outside_summary.tsv",run(PY,"scripts/replication.py","outside"))
    first=keys([16,32],range(600,606))
    if not quick:
        match("outside_cpu.tsv",run(job,"--check",*first))
    data=load_table("outside")
    with (E/"outside_cpu.tsv").open() as source:
        rows=list(csv.DictReader(source,delimiter="\t"))
    assert [f'{r["n"]}:{r["case"]}' for r in rows]==first
    assert len(data)==36
    for r in rows:
        n,i=int(r["n"]),int(r["case"])
        gpu=data[n,i,"protected"]
        assert int(r["pulses"])==int(run(job,"--input",f"{n}:{i}").split()[2])
        assert r["full"]==gpu["full"] and r["accepted"]==gpu["accepted"]
        assert r["failed"] in {"true","false"} and (r["failed"]=="true")==bool(int(gpu["fail"]))
        assert 0<=float(r["error"])<=float(r["bound"])+1e-9 and 0<=float(r["bound"])<.01
        assert 0<=float(r["balance"])<1e-9
        assert abs(float(r["movement"])-float(gpu["abs_change"]))<1e-8
        assert abs(float(r["uneven"])-float(gpu["uneven"]))<1e-8
    print("Six outside schedules checked at three resolutions",flush=True)

def main():
    extended="--extended" in sys.argv
    quick="--receipts" in sys.argv
    run("shasum","-a","256","-c",E/"allot_lock.sha256")
    run("shasum","-a","256","-c",E/"activity_lock.sha256")
    run("shasum","-a","256","-c",E/"RESEARCH.sha256")
    run("cargo","+1.95.0","build","--release","--locked","--offline","-j","2","--example","allot","--example","stride","--example","formation","--example","off_support")
    challenger()
    for name in ["stride_main","stride_renew"]:
        path=E/(name+".dat")
        activity("stride",path)
        match(name+"_strict.tsv",run(PY,"scripts/interval-audit.py","stride",path))
    if not quick:
        local()
        print(run(PY,"scripts/check-formation.py").decode().strip(),flush=True)
        dev=keys([32],[*range(300,310),*prior["FIRST"]])
        match("allot_dev_cpu.tsv",untimed(run(BIN/"allot","--both",*dev)))
    for c in COHORTS:
        check_inputs(*c)
        label,index=c[:2]
        cpu=compare_cpu(label,index,extended,quick)
        for name,offset in (("main",0),("renew",10)):
            arm(label,index,name,offset,cpu,extended)
        proof(label,index)
    rust_activity(extended,quick)
    comparisons()
    outside(quick)
    print("Forecast and activity checks passed",flush=True)

if __name__=="__main__":
    main()
