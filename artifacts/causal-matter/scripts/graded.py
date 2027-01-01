"""Development horizon scan, public inputs only. No reference or speed scores."""
import base64
import zlib
import subprocess
from pathlib import Path
from hashlib import sha256
import sys

keys=[f'64:{i}' for i in range(10)]
data=subprocess.check_output(['target/release/examples/graded_input',*keys])
src={s:(Path('scripts')/s).read_bytes() for s in ('skip_gpu.cu','active.cu','signed.cuh','graded.cu')}
payload=repr((src,data)).encode()
digest=sha256(payload).hexdigest()
if len(sys.argv)>1:
    result=next(l.split() for l in Path(sys.argv[1]).read_text().splitlines() if l.startswith('GRADED '))
    assert result[1]==digest
    data=zlib.decompress(base64.b64decode(result[2],validate=True)).decode().splitlines()
    assert len(data)==81
    print('\n'.join('\t'.join(l.split()) for l in data))
else:
    code=f"enc={base64.b64encode(zlib.compress(payload))!r}\ndigest={digest!r}\n"+"""
import ast,base64,zlib,subprocess
from pathlib import Path
from hashlib import sha256
code=zlib.decompress(base64.b64decode(enc))
assert sha256(code).hexdigest()==digest
src,data=ast.literal_eval(code.decode())
for f,v in src.items(): Path(f).write_bytes(v)
device=subprocess.check_output(['nvidia-smi','--query-gpu=name,compute_cap','--format=csv,noheader'],text=True).splitlines()[0]
print(device,flush=True)
subprocess.run(['nvcc','-O3','-std=c++17','--fmad=false','-arch=sm_'+device.split()[-1].replace('.',''),'graded.cu','-o','graded'],check=True)
o=subprocess.check_output(['./graded'],input=data)
print('GRADED',digest,base64.b64encode(zlib.compress(o,9)).decode(),flush=True)
"""
    Path('out/graded.py').write_text(code)
