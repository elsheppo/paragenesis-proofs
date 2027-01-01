"""Direct measurement of chemical activity on cheaper intervals.

Build read-only observers in temporary copies of the proposal and the
independent unmodified dense dynamics. The two run in separate processes.
"""
from hashlib import sha256
from pathlib import Path
import argparse
import base64
import math
import subprocess
import sys
import tempfile
import zlib

if not __debug__:
    raise RuntimeError("assertions required")

def patch(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)

def sources():
    subprocess.run(["shasum","-a","256","-c","evidence/allot_lock.sha256"],check=True,stdout=-1)
    subprocess.run([sys.executable,"scripts/allot.py","prepare"],check=True)
    d=Path("out/allot-src")
    r=Path("scripts")
    x=(d/"allot.cu").read_text()
    x=x[:x.index("static void sync_device()")]
    x=patch(x,"static Report solve(const Input &u, Method method) {",
        '#define MEASURE_SOLVER 1\n#include "merit.cuh"\nstatic Report solve(const Input &u, Method method,Merit &meter) {')
    x=patch(x,"o.stages+=e.propose(span,!probe);",
              "int cost=e.propose(span,!probe);o.stages+=cost;")
    x=patch(x,"                    acc=cand;",
        "                    meter.trial(int(j),e,span,cost,int(o.monitors)-before,acc.e,cand.e);\n                    acc=cand;")
    x+="""
int main() try {
    Input u=read_job();
    std::cout<<std::setprecision(17);
    Merit meter(u.n);
    const Report o=solve(u,Guarded,meter);
    meter.finish(o.failed!=0);
    std::cout<<"C "<<o.charge(u.n)<<" "<<o.bound<<" "<<o.failed<<"\\\\n";
    std::cout<<"B";
    for(int k:o.path)std::cout<<" "<<k;
    std::cout<<"\\\\n";
    for(auto y:o.rows) {
        std::cout<<"Y 1";
        for(double v:y)std::cout<<" "<<v;
        std::cout<<"\\\\n";
    }
    return 0;
} catch(const std::exception &e) {
    std::cerr<<e.what()<<'\\\\n';
    return 1;
}
""".replace("\\\\n","\\n")
    y=(r/"skip_active.cu").read_text()
    y=patch(y,"void simulate(",'#include "merit.cuh"\nvoid simulate(')
    y=patch(y,"    for (const Pulse &pulse : pulses) {","    Ground audit(n); int j=-1;\n    for (const Pulse &pulse : pulses) {\n        ++j;")
    y=patch(y,"            apply(size, Advance{","            audit.before(j,step,cube);\n            apply(size, Advance{")
    y=patch(y,"            std::swap(cube.old, cube.next);","            std::swap(cube.old, cube.next);\n            audit.after(j,step+1,cube);")
    y=patch(y,"\n}\n\nint main() try {","\n    audit.finish();\n}\n\nint main() try {")
    files={p:(d/p).read_bytes() for p in ["active.cu","skip_gpu.cu","kinetic.cuh","tight.cuh"]}
    files.update({"merit.cuh":(r/"merit.cuh").read_bytes(),"measured.cu":x.encode(),"ground.cu":y.encode()})
    return files

# The same driver runs on the host and Colab. Files exist only in its scratch directory.
ENGINE=r'''
import os,base64,zlib,subprocess,tempfile
from pathlib import Path
from hashlib import sha256
assert sha256(repr(settings).encode()).hexdigest()==digest
src,inputs=settings
with tempfile.TemporaryDirectory() as td:
    w=Path(td)
    for name,data in src.items(): (w/name).write_bytes(data)
    def command(cmd,data=None,export=False):
        env=dict(os.environ)
        env.pop("SAVE_WITNESS",None)
        if export:env["SAVE_WITNESS"]="1"
        r=subprocess.run(cmd,input=data,cwd=w,capture_output=True,env=env)
        if r.returncode:
            print(r.stderr.decode()[-2000:],flush=True)
            r.check_returncode()
        return r.stdout
    if gpu:
        device=command(["nvidia-smi","--query-gpu=name,compute_cap","--format=csv,noheader"]).decode().strip()
        print(device,flush=True)
        flags=["nvcc","-O3","-std=c++17","-arch=sm_"+device.split()[-1].replace(".",""),"--fmad=false"]
    else:
        flags=["c++","-O3","-std=c++17","-DSKIP_HOST","-ffp-contract=off","-x","c++"]
    for file in ["measured","ground"]:
        command([*flags,file+".cu","-o",file])
    for j,(key,inp) in enumerate(inputs):
        a=command(["./measured"],inp,True)
        if j==0:
            assert command(["./measured"],inp)==a
        b=command(["./ground"],inp)
        (w/"validation.bin").unlink()
        rows=b.splitlines(keepends=True)
        block=b"J "+key.replace(":"," ").encode()+b"\n"+a+b"".join(b"D "+r for r in rows[:-2])+rows[-2]+rows[-1]
        print("GROWTH",digest,j,base64.b64encode(zlib.compress(block,9)).decode(),flush=True)
        print("done",j,key,flush=True)
'''

def pack(name,keys,host,decode):
    src=sources()
    inputs=[(key,subprocess.check_output(["target/release/examples/allot","--input",key])) for key in keys]
    digest=sha256(repr((src,inputs)).encode()).hexdigest()
    print(digest,flush=True)
    if decode is None:
        encoded=base64.b64encode(zlib.compress(repr((src,inputs)).encode(),9))
        job=Path("out")/(name+".py")
        job.write_text(f"import ast,base64,zlib\nsettings=ast.literal_eval(zlib.decompress(base64.b64decode({encoded!r})).decode())\ndigest={digest!r}\ngpu={not host!r}\n"+ENGINE)
        if not host:return
        decode=Path("out")/(name+".log")
        with decode.open("wb") as log:
            subprocess.run([sys.executable,job],stdout=log,check=True)
    parts=[]
    for line in decode.read_text().splitlines():
        if "GROWTH " not in line:continue
        tag,j,code=line.split("GROWTH ")[-1].split()
        assert tag==digest and int(j)==len(parts)
        data=zlib.decompress(base64.b64decode(code,validate=True))
        assert data.startswith(("J "+keys[len(parts)].replace(":"," ")+"\n").encode())
        parts.append(data)
    assert len(parts)==len(keys)
    (Path("out")/(name+".dat")).write_bytes(b"H "+digest.encode()+b"\n"+b"".join(parts))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("name")
    parser.add_argument("cases",nargs="+")
    parser.add_argument("--host",action="store_true")
    parser.add_argument("--decode",type=Path)
    args=parser.parse_args()
    pack(args.name,args.cases,args.host,args.decode)
