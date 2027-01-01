"""Offline end-to-end test of the optional full-layer archive."""
from pathlib import Path
import subprocess
import json
import csv
import sys
import tempfile
import os
import struct
from hashlib import sha256
from math import prod

if not __debug__:
    raise RuntimeError("verification requires assertions")
ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
CUT = Path("out/cuts/cuts")
STORE = Path("out/slabs/store")
ALL = Path("evidence/layers.tsv")


def build():
    # Reuse the read-only reference observer, only exposing its validated
    # native decoder to this child. Leave the ordinary reader untouched.
    src, out = Path("out/cuts"), STORE.parent
    out.mkdir(parents=True,exist_ok=True)
    for name in ("mineral.rs","observed.rs","observed_tight.rs","output.rs"):
        (out/name).write_bytes((src/name).read_bytes())
    decoder = Path("examples/active/cut_file.rs").read_text()
    assert decoder.count("fn decode(") == 1
    (out/"cut_file.rs").write_text(decoder.replace("fn decode(","pub(super) fn decode("))
    driver = (src/"main.rs").read_text()
    include = '#[path="../../examples/active/cut_file.rs"] mod cut_file;'
    assert driver.count("fn main() {") == driver.count(include) == 1
    driver = driver.replace(include,"mod cut_file;").replace("fn main() {","#[allow(dead_code)] fn original() {")
    driver += """
#[path="../../examples/active/slab_store.rs"] mod compact;
fn main() {
    if let Err(s) = compact::command() {
        eprintln!("{s}");
        std::process::exit(1)
    }
}
"""
    (out/"main.rs").write_text(driver)
    flags = ["rustc","+1.95.0","--edition=2021","-O","-Dwarnings",out/"main.rs"]
    raw = subprocess.check_output(["cargo","+1.95.0","build","--offline","--release",
              "--locked","-j","2","--lib","--message-format=json"])
    for line in raw.splitlines():
        obj = json.loads(line)
        if obj["reason"]!="compiler-artifact":
            continue
        name = obj["target"]["name"]
        if name in ("serde","serde_json","sha2"):
            lib, = [x for x in obj["filenames"] if x.endswith(".rlib")]
            flags.extend(["--extern",name+"="+lib,"-L","dependency="+str(Path(lib).parent)])
    # The reference driver has a different CLI, so its old main function
    # and paths retained only for interoperability are intentionally unused.
    subprocess.run([*flags,"-o",STORE],check=True)
    subprocess.run([*flags,"--test","-o",out/"tests"],check=True)
    subprocess.run([out/"tests","--test-threads=1"],check=True,stdout=sys.stderr)


def build_input(n, case):
    packet = subprocess.check_output(
        ["target/release/examples/allot", "--input", f"{n}:{case}"], text=True)
    header, *rows = packet.splitlines()
    side, seed, count = map(int, header.split())
    assert side == n and count == len(rows)
    feeds = []
    for row in rows:
        duration, _, *values = map(float, row.split())
        assert len(values) == 72
        baths = [values[j:j+3] for j in range(0,72,3)]
        feeds.append(dict(duration=duration, baths=[
            None if t == [-1.0]*3 else t for t in baths]))
    return json.dumps(dict(side=n, seed=seed, pulses=feeds),
                      sort_keys=True, separators=(",", ":")).encode()


def prepare(path, row):
    n, case = int(row["n"]), int(row["case"])
    program, native = path/"job.json", path/"native.bin"
    program.write_bytes(build_input(n, case))
    data = json.loads(subprocess.check_output([CUT,"--record-slabs",program,native]))
    audit = data["cuts"]
    assert audit["steps"] == int(row["levels"])
    assert audit["payload_bytes"] == int(row["bytes"])
    assert audit["index_charge"] == int(row["extra"])
    assert audit["charged_with_index"] == int(row["extra"]) + int(row["base"])
    assert audit["all_slabs_within_01"] == audit["steps"]
    assert abs(audit["worst_layer_bound"]-float(row["max_bound"])) < 1e-11
    return program,native

def price_table():
    # Count arbitrary fields separately from the eight physical runs.
    lines=["n\td\tprofiles_bits\tupper_bits\tper_layer_bits"]
    for n in (16,32,34,64,128,256):
        bands=[(n*(i+1)+7)//8-(n*i+7)//8 for i in range(8)]*3
        def middle(t):
            poly = [1]
            for _ in range(t):
                out = [0]*(len(poly)+24)
                for j,x in enumerate(poly):
                    for k in range(25):
                        out[j+k]+=x
                poly=out
            mid=poly[t*12]
            assert mid==max(poly) and sum(poly)==25**t
            assert mid**2*(t*(25**2-1)+1)>=25**(2*t)
            return mid
        lower=prod(middle(t) for t in bands)
        upper=prod(1 if t==1 else min(101**(t-1), (t-1)*51**(t-1), 51**t) for t in bands)
        assert lower<=upper
        bits=lambda x:(x-1).bit_length()
        lines.append(f"{n}\t{3*(n-8)}\t{bits(lower)}\t{bits(upper)}\t{bits(51**(3*n))}")
    return "\n".join(lines)+"\n"


def archive(path, row, old, program, exercise):
    """Parse the record independently. Verify every header and both knot widths."""
    raw=path.read_bytes()
    assert raw[:8]==b"CM-LIN01" and raw[8:40]==sha256(program).digest()
    assert raw[-32:]==sha256(raw[:-32]).digest()
    n,num=struct.unpack_from("<HI",raw,40)
    assert n==int(old["n"]) and num==int(row["segments"])
    at=46
    count=[0,0]
    def knot():
        nonlocal at
        width=raw[at]
        assert width in (0,1)
        count[width]+=1
        at+=1
        values=struct.unpack_from(f"<{3*n}"+("H" if width else "B"),raw,at)
        at+=3*n*(1+width)
        return [v/(65535 if width else 255) for v in values]
    pulse=-1
    runs=coverage=0
    cap=0.
    checks=[]
    for _ in range(num):
        p,=struct.unpack_from("<H",raw,at)
        at+=2
        if p!=pulse:
            t,=struct.unpack_from("<I",raw,at)
            at+=4
            assert pulse<0 or (p==pulse+1 and t==0)
            pulse=p
            runs+=1
            y=knot()
        end,r=struct.unpack_from("<Id",raw,at)
        at+=12
        cap=max(cap,r)
        assert t<end and 0<=r<0.01
        z=knot()
        for u in {t+1,(t+end+1)//2,end}:
            for axis,l,h in [(0,n//2-1,n//2),(1,0,n),(2,1,n-1)]:
                sl=slice(axis*n+l,axis*n+h)
                v=((end-u)*sum(y[sl])+(u-t)*sum(z[sl]))/((end-t)*(h-l))
                checks.append((f"slab {p} {u} {axis} {l} {h}",v,r))
        coverage+=end-t
        t,y=end,z
    assert at+32==len(raw)==int(row["packed"])
    assert count==[int(row["u8"]),int(row["u16"])]
    assert len(raw)==78+4*runs+14*num+count[0]*(1+3*n)+count[1]*(1+6*n)
    assert coverage==int(old["levels"]) and coverage*3*n==int(row["checks"])==int(old["queries"])
    assert 0<=float(row["error"])<=float(row["inherited"])+1e-10<=cap+2e-10
    assert abs(cap-float(row["radius"]))<1e-11
    assert len(raw)<=int(row["wide_only"])
    assert not int(row["narrow_only"]) or len(raw)<=int(row["narrow_only"])
    assert int(row["native"])==int(old["bytes"])+72
    assert int(row["f64_model"])==78+24*n+int(row["windows"])*(48*n+18)
    if not exercise:
        return
    def ask(q):
        lines="\n".join(x[0] for x in q)+"\n"
        ans=subprocess.check_output([STORE,"read",path],input=lines,stderr=-1,text=True)
        return ans.splitlines()
    a=ask(checks)
    assert len(a)==len(checks) and a==ask(checks[::-1])[::-1]
    for answer,(_,v,r) in zip(a,checks):
        x,b,ok=answer.split()
        assert abs(float(x)-v)<1e-13 and float(b)==(r+1e-10) and ok=="true"
    unsupported=["slab 0 0 0 1 2","slab 0 1 3 1 2","slab 0 1 0 2 2","fine 0 2 0 0 0 1 1 1"]
    assert ask([(q,) for q in unsupported])==["unavailable"]*len(unsupported)


def require_failure(*args):
    p=subprocess.run([STORE,*args],capture_output=True,input=b"")
    assert p.returncode==1 and not p.stdout and b"panicked" not in p.stderr


def attack():
    with tempfile.TemporaryDirectory() as root:
        root=Path(root)
        src="inputs/dual-feed.json"
        native,compact,ordinary=(root/k for k in ("native","compact","tiles"))
        subprocess.run([CUT,"--record-slabs",src,native],stdout=-1,check=True)
        subprocess.run([CUT,"--record",src,ordinary],stdout=-1,check=True)
        subprocess.run([STORE,"pack",native,compact],stdout=-1,check=True)
        raw=compact.read_bytes()
        require_failure("pack",native,compact)
        assert compact.read_bytes()==raw
        require_failure("pack",ordinary,root/"not-created")
        assert not (root/"not-created").exists()
        require_failure("audit",src,ordinary,compact)
        require_failure("audit",src,native,"evidence/slab-64-400.lin")
        for bad in [raw[:10],raw[:-1],raw+b"x",raw[:70]+bytes([raw[70]^1])+raw[71:]]:
            compact.write_bytes(bad)
            require_failure("read",compact)
        print("Refused four damaged files, overwrite, source mismatch and two tile-only requests",flush=True)


def main():
    if "--bits" in sys.argv:
        print(price_table(),end="")
        return
    assert price_table()==Path("evidence/layer_bits.tsv").read_text()
    subprocess.run(["cargo","+1.95.0","build","--example","allot","--release","--locked",
                    "--offline","-j","2"],check=True)
    quick="--receipts" in sys.argv
    if not quick:
        subprocess.run(["rustfmt","+1.95.0","--edition","2021","--check",
                        "examples/active/slab_store.rs"],check=True)
        if "--reuse-build" not in sys.argv:
            subprocess.run([sys.executable,"scripts/cuts.py"],check=True)
        build()
        if "--build" in sys.argv:
            return
        attack()
    with ALL.open() as f:
        layers=list(csv.DictReader(f,delimiter="\t"))
    with Path("evidence/slabs.tsv").open() as f:
        data=list(csv.DictReader(f,delimiter="\t"))
    with Path("evidence/cuts.tsv").open() as f:
        windows={(r["n"],r["case"]):r["windows"] for r in csv.DictReader(f,delimiter="\t")}
    with Path("evidence/slab_holds.tsv").open() as f:
        holds=list(csv.DictReader(f,delimiter="\t"))
    with Path("evidence/slab_integer.tsv").open() as f:
        exact=list(csv.DictReader(f,delimiter="\t"))
    assert len(layers)==len(data)==len(holds)==len(exact)==8
    for i,(old,row) in enumerate(zip(layers,data)):
        n,k=row["n"],row["case"]
        assert n==old["n"] and k==old["case"] and row["windows"]==windows[n,k]
        hold, ex = holds[i], exact[i]
        assert all((r["n"],r["case"])==(n,k) for r in (hold,ex))
        assert hold["times"]==old["levels"] and ex["checks"]==row["checks"]
        assert int(hold["palette_min"])<=int(hold["consecutive_min"])<=int(hold["consecutive_max"])
        assert float(hold["separation_slack"])>0 and float(hold["static_floor"])>.01
        assert 0<int(ex["max_ppt"])<10**10 and 0<=int(ex["radius_excess_ppt"])<=100
        assert 0<int(ex["dictionary_lower"])<=int(ex["holds_upper"])
        if k=="400":
            assert ex["dictionary_lower"]==ex["holds_upper"]=="8"
        packed=Path(f"evidence/slab-{n}-{k}.lin")
        archive(packed,row,old,build_input(int(n),int(k)),not quick)
        if quick or (i>=6 and "--extended" not in sys.argv):
            continue
        with tempfile.TemporaryDirectory() as root:
            root=Path(root)
            job,native=prepare(root,old)
            sample=root/"packed.bin"
            first=subprocess.check_output([STORE,"pack",native,sample],text=True)
            assert sample.read_bytes()==packed.read_bytes()
            control=subprocess.check_output([STORE,"constant",native],text=True)
            assert [n,k,*control.split()]==list(hold.values())
            witness=subprocess.check_output([sys.executable,"scripts/slab-integer.py",native,packed],text=True)
            assert [n,k,*witness.split()]==list(ex.values())
            last=subprocess.check_output([STORE,"audit",job,native,packed],text=True)
            assert [n,k,*first.split(),*last.split()]==list(row.values())
            print("Verified packed layers against fresh fields",n,k,flush=True)
    print("Compact record lengths, queries and layer bounds checked",flush=True)


if __name__=="__main__":
    main()
