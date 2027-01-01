"""Use the locked packer and scorer with a different input reader only."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("assertions required")

p=Path("inputs/off_support.jsonl")
assert sha256(p.read_bytes()).hexdigest()=="9ab0ff3a574d0a34c926103434b34213f1b2d96f34d44be796161ee43375ca16"
assert len(p.read_bytes().splitlines())==6
subprocess.run(["shasum","-a","256","-c","evidence/allot_lock.sha256"],stdout=-1,check=True)
subprocess.run([sys.executable,"scripts/allot.py","prepare"],check=True)
where=Path("out/allot-src")
if sys.argv[1]=="pack":
    keys=[f"{n}:{i}" for n in (16,32,64) for i in range(600,606)]
    subprocess.run([sys.executable,where/"growth-colab.py","outside",*keys,"--program","off_support","--solver","allot",*sys.argv[2:]],check=True)
elif sys.argv[1]=="score":
    source=(where/"score.py").read_text()
    for old,new in [("examples/allot","examples/off_support"),('"--program","allot"','"--program","off_support"')]:
        assert source.count(old)==1
        source=source.replace(old,new)
    script=where/"outside-score.py"
    script.write_text(source)
    subprocess.run([sys.executable,script,*sys.argv[2:]],check=True)
else:
    raise ValueError("pack or score")
