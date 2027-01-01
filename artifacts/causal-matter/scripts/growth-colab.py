"""Source and input only. Rebuild a Colab job, or verify and unpack its stdout."""
from hashlib import sha256
from pathlib import Path
import argparse
import base64
import subprocess
import zlib

p = argparse.ArgumentParser()
p.add_argument("name")
p.add_argument("jobs", nargs="+", help="side:case")
p.add_argument("--decode", type=Path)
p.add_argument("--program", default="active_score")
p.add_argument("--solver", default="growth")
p.add_argument("--reps", default=2, type=int)
a = p.parse_args()
out = Path("out")
out.mkdir(exist_ok=True)
src = {f: (Path("scripts")/f).read_bytes() for f in
       dict.fromkeys(["skip_gpu.cu","skip_active.cu","active.cu","tube.cuh","growth.cu",a.solver+".cu"])}
if a.solver=="enduring":
    src["signed.cuh"]=Path("scripts/signed.cuh").read_bytes()
if a.solver=="stride":
    from stride_source import specialize
    specialize(src)
raw = subprocess.check_output(["target/release/examples/"+a.program,"--input",*a.jobs]).splitlines(True)
inputs = []
while raw:
    n = 1+int(raw[0].split()[2])
    inputs.append(b"".join(raw[:n]))
    del raw[:n]
assert len(a.jobs)==len(inputs)==len(set(a.jobs))
settings = (src, inputs, a.reps, a.solver)
digest = sha256(repr(settings).encode()).hexdigest()
print(digest)
if a.decode:
    lines = []
    for line in a.decode.read_text().splitlines():
        if "CM_RESULT " in line:
            tag, j, code = line.split("CM_RESULT ")[-1].strip().split()
            assert tag==digest and int(j)==len(lines)
            block = zlib.decompress(base64.b64decode(code,validate=True))
            n,case = a.jobs[len(lines)].split(":")
            assert int(n)==int(inputs[len(lines)].split()[0])
            lines.append(f"J {n} {case}\n".encode()+block)
    if len(lines)!=len(a.jobs):
        raise ValueError(f"received {len(lines)} of {len(a.jobs)} cases")
    (out/(a.name+".dat")).write_bytes(("H "+digest+"\n").encode()+b"".join(lines))
else:
    payload=base64.b64encode(zlib.compress(repr(settings).encode(),9))
    code=f"import ast,base64,zlib\nsettings=ast.literal_eval(zlib.decompress(base64.b64decode({payload!r})).decode())\ndigest={digest!r}\n"+"""
import subprocess, base64, zlib, time
from pathlib import Path
from hashlib import sha256
assert sha256(repr(settings).encode()).hexdigest()==digest
src,inputs,reps,solver=settings
for name,code in src.items():
    Path(name).write_bytes(code)
device=subprocess.check_output(["nvidia-smi","--query-gpu=name,compute_cap","--format=csv,noheader"],text=True).splitlines()[0]
print(device,flush=True)
cc=device.split()[-1].replace(".","")
def run(cmd, data=None):
    p=subprocess.run(cmd,input=data,capture_output=True)
    if p.returncode:
        print(p.stderr.decode()[-2400:],flush=True)
        p.check_returncode()
    return p.stdout
for name in (solver,"skip_active"):
    run(["nvcc","-O3","-std=c++17","-arch=sm_"+cc,"--fmad=false",name+".cu","-o",name])
for j,data in enumerate(inputs):
    t=time.monotonic()
    ref=run(["./skip_active"],data)
    result=run(["./"+solver,str(reps)],data)
    block=b"".join(b"D "+r+b"\\n" for r in ref.splitlines())+result
    print("CM_RESULT",digest,j,base64.b64encode(zlib.compress(block,9)).decode(),flush=True)
    print("done",j,round(time.monotonic()-t,2),flush=True)
"""
    (out/(a.name+".py")).write_text(code)
