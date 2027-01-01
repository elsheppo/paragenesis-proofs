"""Install a read-only endpoint observer in an out-of-tree copy of the fixed Rust solver."""
from pathlib import Path
from subprocess import run
import sys
import os

if not __debug__:
    raise RuntimeError("assertions required")
root=Path(__file__).resolve().parents[1]
os.chdir(root)
folder=Path("examples/active")
out=Path("out/within")
out.mkdir(exist_ok=True,parents=True)

def change(src,old,new):
    assert src.count(old)==1
    return src.replace(old,new)

def build():
    run(["shasum","-a","256","-c","evidence/allot_lock.sha256"],check=True,stdout=-1)
    run(["cargo","+1.95.0","build","--release","--lib","--locked","--offline","-j","2"],check=True)
    src=(folder/"budget.rs").read_text().split("\n#[cfg(test)]\nmod tests")[0]
    src=change(src,"fn part(model:","pub fn part(model:")
    src=change(src,"mode: Mode) -> Stats","mode: Mode, meter: &mut super::Selected) -> Stats")
    src=change(src,"let mix = recurrence(span);","let prev = out.monitors;\n            let mix = recurrence(span);")
    src=change(src,"                acc = cand;", """
                if meter.meter.record(span,mix.len()+1,out.monitors-prev,(&x,acc.e),(&w.prev,cand.e)) {
                    meter.take(idx,t,span);
                }
                acc = cand;""")
    (out/"observed.rs").write_text(src)
    prelude='#[allow(dead_code)] #[path="observed.rs"] mod policy;\n'
    for name,path in (("stage","economy"),("tube","tight"),("movement","movement"),("drives","confirm")):
        prelude+=f'#[allow(dead_code)] #[path="../../examples/active/{path}.rs"] mod {name};\n'
    (out/"main.rs").write_text((folder/"within.rs").read_text()+"\n"+prelude)
    run(["rustc","+1.95.0","--edition=2021","-O","-Dwarnings","-L","dependency=target/release/deps",
         "--extern","causal_matter=target/release/libcausal_matter.rlib",out/"main.rs","-o",out/"measure"],check=True)
    run(["rustc","+1.95.0","--edition=2021","--test","-O","-Dwarnings",folder/"movement.rs","-o",out/"tests"],check=True)
    run([out/"tests"],check=True,stdout=sys.stderr)

if __name__=="__main__":
    if "--support" in sys.argv:
        sys.argv.remove("--support")
        os.environ["WITHIN_SUPPORT"]="1"
    build()
    if sys.argv[1:]:
        run([out/"measure",*sys.argv[1:]],check=True)
