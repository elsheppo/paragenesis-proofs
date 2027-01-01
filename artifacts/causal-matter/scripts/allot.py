"""Build fourth comparison from the immutable third runner and scorer.

The estimator, physical updates, meter and report format are shared.
The two CUDA functions and two scalar parameters match the Rust policy.
"""
from pathlib import Path
import sys
import subprocess

if not __debug__:
    raise RuntimeError("verification requires assertions")
dest=Path("out/allot-src")
dest.mkdir(parents=True,exist_ok=True)

def patch(text,old,new):
    if text.count(old)!=1:
        raise ValueError(f"template mismatch: {old}")
    return text.replace(old,new)

def source(name):
    return (Path("scripts")/name).read_text()

def emit():
    # Keep separate method locks valid. Specialize a copy of each wrapper.
    # The same pack and digest routines apply to archival replay.
    s=source("stride_source.py").split("if __name__")[0]
    s=patch(patch(s,"2.05 * k","(1134. * (k - 1) + 625.) / 625."),"0.35 /","0.06 /")
    (dest/"allot_source.py").write_text(s)
    s=source("stride.cu")
    a=s.index("static std::vector<int> plan(")
    b=s.index("static Input read_job()")
    (dest/"allot.cu").write_text(s[:a]+source("budget.cuh")+"\n"+s[b:])
    for name,who in [("growth-colab.py","a"),("score-growth.py","args")]:
        s=source(name)
        s=patch(s,'if '+who+'.solver=="stride":','if '+who+'.solver=="allot":')
        s=patch(s,"from stride_source import specialize","from allot_source import specialize")
        s=patch(s,"    specialize(src)",'    src["allot.cu"]=Path("out/allot-src/allot.cu").read_bytes()\n    specialize(src)')
        # Use the locked runner to supply the last dictionary slot, then
        # replace it above with the complete specialized runner.
        s=patch(s,who+'.solver+".cu"','"stride.cu"')
        s=patch(s,'    src["allot.cu"]=', '    del src["stride.cu"]\n    src["allot.cu"]=')
        (dest/name).write_text(s)
    s=source("score-stride.py")
    s=s.replace('"stride"', '"allot"')
    s=patch(s,"examples/stride","examples/allot")
    s=patch(s,"scripts/score-growth.py","out/allot-src/score-growth.py")
    s=patch(s,"2.05*k","(1134*(k-1)+625)/625")
    (dest/"score.py").write_text(s)
    from importlib.util import module_from_spec, spec_from_file_location
    spec=spec_from_file_location("allot_source",dest/"allot_source.py")
    m=module_from_spec(spec)
    spec.loader.exec_module(m)
    files={s:source(s).encode() for s in ["skip_gpu.cu","active.cu"]}
    m.specialize(files)
    for name,data in files.items():
        (dest/name).write_bytes(data)

if __name__=="__main__":
    emit()
    cmd=sys.argv[1]
    if cmd=="prepare":
        pass
    elif cmd=="pack":
        subprocess.run([sys.executable,dest/"growth-colab.py",*sys.argv[2:],"--program","allot","--solver","allot"],check=True)
    elif cmd=="score":
        subprocess.run([sys.executable,dest/"score.py",*sys.argv[2:]],check=True)
    elif cmd=="host":
        subprocess.run(["c++","-O3","-std=c++17","-ffp-contract=off","-DSKIP_HOST","-x","c++",dest/"allot.cu","-o","out/allot"],check=True)
    else:
        raise ValueError("choose prepare, pack, score or host")
