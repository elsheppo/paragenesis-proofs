"""Bundle only the CUDA source and public pulse inputs. No account state goes to the VM.
Run the generated file using colab run (auto-release). Decode its output with --decode.
"""
import argparse
import base64
from hashlib import sha256
from pathlib import Path
import subprocess
import zlib

out = Path("out")
out.mkdir(exist_ok=True)
parser = argparse.ArgumentParser()
parser.add_argument("--decode", type=Path)
parser.add_argument("--output")
parser.add_argument("--sweep", action="store_true", help="use the fixed additional growth schedules")
args = parser.parse_args()
jobs = [(n,c) for n in (16,32,64,128,256) for c in range(8 if n<=64 else 6 if n==128 else 3)]
program = "skip"
if args.sweep:
    program = "skip_jump"
    jobs = [(64, c) for c in (1,2,3,4,5,8,9)]
if not args.output:
    args.output = "sweep.tsv" if args.sweep else "gpu.tsv"
def schedule(n,c):
    return subprocess.check_output(["target/release/examples/"+program,"--drive",str(n),str(c)],text=True)

src = Path("scripts/skip_gpu.cu").read_bytes()
inputs = [schedule(n,c) for n,c in jobs]
digest = sha256(src+repr(inputs).encode()).hexdigest()
if args.decode:
    seen = []
    lines = []
    for line in args.decode.read_text().splitlines():
        if "CM_DATA " in line:
            tag,idx,code = line.split("CM_DATA ")[-1].strip().split()
            assert tag==digest and int(idx)==len(seen)
            n,c = jobs[int(idx)]
            rows=zlib.decompress(base64.b64decode(code,validate=True)).decode().splitlines()
            assert len(rows)==int(inputs[int(idx)].split()[2])
            for i,r in enumerate(rows):
                assert len(r.split())==76
                lines.append(f"{n}\t{c}\t{i}\t{r}\n")
            seen.append(idx)
    if len(seen)!=len(jobs):
        raise ValueError(f"received {len(seen)} of {len(jobs)} assignments")
    header = ["side","case","pulse"]+[f"{i}_{q}" for i in range(24) for q in "abt"]+["a","b","t","m4"]
    (out/args.output).write_text("\t".join(header)+"\n"+"".join(lines))
    print("validated",len(lines),"pulse rows",digest)
else:
    code=f"src={src!r}\ninputs={inputs!r}\ndigest={digest!r}\n"+"""
import subprocess, base64, zlib, time
from pathlib import Path
from hashlib import sha256
assert sha256(src+repr(inputs).encode()).hexdigest()==digest
Path("skip_gpu.cu").write_bytes(src)
device = subprocess.check_output(["nvidia-smi","--query-gpu=name,compute_cap","--format=csv,noheader"],text=True).splitlines()[0]
print(device,flush=True)
cc=device.split()[-1].replace(".","")
build=subprocess.run(["nvcc","-O3","-std=c++17","-arch=sm_"+cc,"--fmad=false","skip_gpu.cu","-o","solver"],capture_output=True,text=True)
if build.returncode: raise RuntimeError(build.stderr)
for idx,case in enumerate(inputs):
    start=time.monotonic()
    proc=subprocess.run(["./solver"],input=case.encode(),capture_output=True,timeout=540)
    if proc.returncode:raise RuntimeError(proc.stderr)
    if idx==0:
        assert subprocess.check_output(["./solver"],input=case.encode())==proc.stdout
    print("CM_SECONDS",idx,round(time.monotonic()-start,4))
    print("CM_DATA",digest,idx,base64.b64encode(zlib.compress(proc.stdout,9)).decode(),flush=True)
"""
    (out/"colab-ref.py").write_text(code)
    print("bundled",len(inputs),"drives",digest)
