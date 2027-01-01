"""Replay the auxiliary rewind test. --receipts prices archived rows only."""
import csv
from io import StringIO
import math
from hashlib import sha256
import json
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("assertions required")

E=Path("evidence")
small=["16:400","32:11","32:16","32:203","34:405"]
sustained=[f"32:{i}" for base in (400,500) for i in range(base,base+10)]
large=["64:400","64:500"]
keys=small+sustained+large
exe=Path("out/cuts/cuts")

def records(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def price():
    rows=records(E/"cuts.tsv")
    assert [f'{r["n"]}:{r["case"]}' for r in rows]==keys
    prior={}
    for label in ("allot_dev","allot","confirm"):
        for r in records(E/(label+"_cpu.tsv")):
            if r["mode"]=="protected":
                prior[r["n"],r["case"]]=[r[j] for j in ("full","charged","blocks","accepted")]
    for label in ("allot","confirm"):
        for ln in (E/(label+"64.tsv")).read_text().splitlines():
            if ln.startswith("candidate "):
                a=ln.split()
                if int(a[2]) not in (400,500): continue
                # The frozen --candidate stream gives monitors instead of
                # window count. Both selected cases have a single split pulse.
                n3=64**3
                direct,stages,mon,cost=map(int,[a[4],a[7],a[8],a[9]])
                rem=cost-direct*n3-(n3+24)*(2*stages+7*mon+29)-256*(stages+mon+1)
                windows,residual=divmod(rem,2*(n3+24))
                assert residual==0 and windows>0
                prior[a[1],a[2]]=[a[3],a[9],str(windows),a[6]]
    for r in rows:
        n=int(r["n"])
        assert r["failed"]=="false"
        if n!=34:
            assert prior[str(n),r["case"]]==[r[j] for j in ("full","base","windows","times")]
        w,s,t=map(int,[r["windows"],r["times"],r["within_01"]])
        assert 0<=t<=s and w<=s and bool(s)==bool(w) and int(r["comparisons"])==512*s
        expected=6400+w*(2*(n**3+24+2048)+512)+(2*(n**3+24+1536) if w else 0)
        assert int(r["extra"])==expected
        assert int(r["bytes"])==(8*(1026+1029*w) if w else 0)
        assert 0.<=float(r["max_norm_ratio"])<=1.+1e-7
        assert 0.<=float(r["max_error"])<=float(r["worst_bound"])+1e-10
        assert (float(r["worst_bound"])<.01)==(s==t)
    out=StringIO()
    w=csv.writer(out,delimiter="\t",lineterminator="\n")
    w.writerow("group jobs dense base extra saving_pct blocks times all_boxes_times share_pct boxes_per_time min_certified_answers bytes max_bound comparisons max_error peak_ratio".split())
    for name,sel in (("controls",rows[:5]),("medium",rows[5:-2]),("large_pair",rows[-2:]),("all",rows)):
        def total(j):
            return sum(int(r[j]) for r in sel)
        full,base,extra=map(total,["full","base","extra"])
        times,t=map(total,["times","within_01"])
        w.writerow([name,len(sel),full,base,extra,f"{100*(1-(base+extra)/full):.5f}",total("windows"),
                    times,t,f"{100*t/times:.6f}",46656,t*46656,total("bytes"),
                    f'{max(float(r["worst_bound"]) for r in sel):.10e}',total("comparisons"),
                    *[f'{max(float(r[j]) for r in sel):.10e}' for j in ("max_error","max_norm_ratio")]])
    return out.getvalue().encode()

def interactive():
    # Reverse the query stream in a new process. Check unsupported
    # requests and explicitly cross an exposure change.
    q=[b"0 4000 0 0 0 8 8 8",b"0 3713 4 1 3 6 3 4",b"0 5448 1 6 4 2 7 5",
       b"0 3434 0 0 0 8 4 4",b"0 3433 0 0 0 8 4 4",b"0 5449 0 0 0 8 4 4",
       b"1 1 0 0 0 8 4 4",b"0 4000 0 0 0 9 4 4",b"0 4000 0 2 0 1 1 4",b"unreadable"]
    def ask(key,queries):
        return subprocess.check_output([exe,"--query",key],input=b"\n".join(queries)+b"\n",stderr=-1).splitlines()
    r=ask("32:400",q)
    assert len(r)==len(q) and r==ask("32:400",q[::-1])[::-1]
    assert all(x.endswith(b"\ttrue") for x in r[:4]) and r[4:]==[b"unavailable"]*6
    r=ask("32:11",[b"1 1 0 0 0 8 8 8",b"0 1564 0 0 0 8 8 8",b"1 1 0 0 0 8 8 8"])
    assert r[0]==r[2] and all(x.endswith(b"\ttrue") for x in r)
    for line in r:
        a,e,_=line.split()
        assert math.isfinite(float(a)) and 0<=float(e)<.01

def disk():
    path=Path("inputs/dual-feed.json")
    ask=[b"1 2155 0 0 0 8 8 8",b"1 2513 1 1 3 3 6 6",b"1 1 0 0 0 8 8 8",
         b"1 2771 0 0 0 8 8 8",b"1 1429 2 0 1 4 2 2"]
    with TemporaryDirectory() as root:
        f=Path(root)/"test.bin"
        def invoke(*args):
            return subprocess.check_output([exe,*args])
        def refuse(*args):
            p=subprocess.run([exe,*args],capture_output=True)
            assert p.returncode and not p.stdout and p.stderr.startswith(b"cuts: ")
        def read(q):
            return subprocess.check_output([exe,"--read",f],input=b"\n".join(q)+b"\n",stderr=-1).splitlines()
        data=json.loads(invoke("--record",path,f))
        report=data.pop("cuts")
        assert data==json.loads((E/"dual-feed.json").read_bytes())
        assert report==json.loads((E/"cuts_example.json").read_bytes())
        raw=f.read_bytes()
        assert report["archive_bytes"]==len(raw) and report["source_sha256"]==sha256(path.read_bytes()).hexdigest()
        assert report["charged_with_index"]-report["index_charge"]==data["work"]["charged"]
        assert raw[8:40]==sha256(path.read_bytes()).digest() and raw[-32:]==sha256(raw[:-32]).digest()
        r=read(ask)
        assert r==read(ask[::-1])[::-1] and r[2]==b"unavailable"
        assert abs(float(r[3].split()[0])-data["readings"][-1]["mean_fill"])<1e-10
        assert b"\n".join(r)+b"\n"==(E/"cuts_queries.tsv").read_bytes()
        refuse("--record",path,f)
        assert f.read_bytes()==raw
        # One batch of nonsequential reads, then corruption and truncation.
        q=[f"1 {1429+((997*k)%1343)} 1 1 1 3 4 5".encode() for k in range(1343)]
        arr=read(q)
        assert len(arr)==len(q) and all(x.endswith(b"\ttrue") for x in arr) and arr==read(q[::-1])[::-1]
        for fake in (raw[:9],raw[:-16],raw+b"x",raw[:277]+bytes([raw[277]^32])+raw[278:]):
            f.write_bytes(fake)
            refuse("--read",f)
        target=Path(root)/"again.bin"
        invoke("--record",path,target)
        assert target.read_bytes()==raw
    print("Archive bytes and order reproduced, four damaged histories and an overwrite refused",flush=True)

def replay(extended):
    subprocess.run(["rustfmt","+1.95.0","--edition","2021","--config","skip_children=true",
                    "--check","examples/active/cuts.rs","examples/active/cut_file.rs",
                    "examples/active/layers.rs","examples/active/regions.rs"],check=True)
    subprocess.run([sys.executable,"scripts/cuts.py"],check=True)
    interactive()
    disk()
    assert subprocess.check_output([exe,"--reject","32:400","32:11"])==(E/"cuts_reject.tsv").read_bytes()
    refusals=records(E/"cuts_reject.tsv")
    assert all(r["failed"]=="true" and r["bytes"]==r["times"]==r["windows"]=="0" for r in refusals)
    assert int(refusals[1]["extra"])>8000
    saved=(E/"cuts.tsv").read_bytes().splitlines()
    chosen=keys if extended else small+sustained
    result=subprocess.check_output([exe,"--check",*chosen]).splitlines()
    assert result==saved[:len(chosen)+1]
    # Cold predictions have no reference calls. Check the diagnostic
    # fields and work charges before any per-level comparison.
    inspect=chosen if extended else small+sustained[:1]+sustained[10:11]
    pred=subprocess.check_output([exe,"--predict",*inspect]).splitlines()
    assert pred==[b"\t".join(saved[i].split(b"\t")[:11]) for i in [0]+[1+keys.index(k) for k in inspect]]
    print("Checked all intermediate levels on",len(chosen),"schedules and order reversal",flush=True)

if __name__=="__main__":
    if "--price" in sys.argv:
        sys.stdout.buffer.write(price())
    else:
        assert price()==(E/"cuts_summary.tsv").read_bytes()
        if "--receipts" not in sys.argv:
            replay("--extended" in sys.argv)
        flags=[x for x in sys.argv[1:] if x in ("--receipts","--extended")]
        subprocess.run([sys.executable,"scripts/section-check.py",*flags],check=True)
        print("Spatial and temporal index verification passed",flush=True)
