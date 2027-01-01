"""Replay a complete paired arm without CUDA using the same C++ entry points.
Use one worker, native binary64, no GPU emulation timing claims.
"""
from pathlib import Path
import argparse
import subprocess
import sys
import time

p=argparse.ArgumentParser()
p.add_argument("label")
p.add_argument("method",choices=("stride","allot"))
p.add_argument("cases",nargs="+")
p.add_argument("--interrupt-file",type=Path)
p.add_argument("--reps",default=2,type=int)
a=p.parse_args()
root=Path(__file__).resolve().parents[1]
out=Path("out")
out.mkdir(exist_ok=True)

def call(*cmd,data=None):
    return subprocess.check_output(cmd,input=data,cwd=root)
pack=[sys.executable,"scripts/growth-colab.py","--solver","stride","--program","stride"] if a.method=="stride" else [sys.executable,"scripts/allot.py","pack"]
digest=call(*pack,a.label,*a.cases,"--reps",str(a.reps)).strip()
folder=out/(a.method+"-source" if a.method=="stride" else "allot-src")
if a.method=="stride":
    call(sys.executable,"scripts/stride_source.py")
bin_dir=out/("host-"+a.label)
bin_dir.mkdir(exist_ok=True)
for binary,src in [("direct",Path("scripts/skip_active.cu")),("trial",folder/(a.method+".cu"))]:
    call("c++","-O3","-DSKIP_HOST","-ffp-contract=off","-std=c++17","-x","c++",src,"-o",bin_dir/binary)
for key in a.cases:
    part=bin_dir/(digest.decode()+"-"+key.replace(":","-"))
    if part.exists():
        continue
    if a.interrupt_file and a.interrupt_file.exists():
        print("Released CPU between complete schedules")
        raise SystemExit
    started=time.monotonic()
    data=call("target/release/examples/"+a.method,"--input",key)
    reference=call(bin_dir/"direct",data=data)
    prediction=call(bin_dir/"trial",str(a.reps),data=data)
    block=b"J "+key.encode().replace(b":",b" ")+b"\n"+b"".join(b"D "+r+b"\n" for r in reference.splitlines())+prediction
    tmp=part.with_suffix(".tmp")
    tmp.write_bytes(block)
    tmp.replace(part)
    print(key,round(time.monotonic()-started,3),flush=True)
(out/(a.label+".dat")).write_bytes(b"H "+digest+b"\n"+b"".join(
    (bin_dir/(digest.decode()+"-"+k.replace(":","-"))).read_bytes() for k in a.cases))
