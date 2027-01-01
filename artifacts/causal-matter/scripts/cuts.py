"""Add a read-only spatial recorder to a temporary copy of the locked Rust solver.
Only --check calls the reference trajectory. No third-party libraries or GPU.
"""
from pathlib import Path
import os
import json
import subprocess
import sys

root=Path(__file__).resolve().parents[1]
os.chdir(root)
folder=Path("examples/active")
out=Path("out/cuts")
out.mkdir(exist_ok=True,parents=True)

def change(s,a,b):
    if s.count(a)!=1:
        raise ValueError(f"locked pattern missing or ambiguous: {a}")
    return s.replace(a,b)

def read(path):
    return path.read_text().split("\n#[cfg(test)]\nmod tests")[0]

def build():
    subprocess.run(["shasum","-a","256","-c","evidence/allot_lock.sha256"],check=True,stdout=-1)
    src=read(folder/"budget.rs")
    src=change(src,"mode: Mode) -> Stats","mode: Mode, tape: &mut super::Tape) -> Stats")
    src=change(src,"                acc = cand;", """
                if let Some(previous)=tape.windows.last() {
                    if previous.pulse!=idx {
                        assert_eq!(previous.end,steps(n,&ps[previous.pulse]));
                    }
                }
                tape.record(idx, t, span, cand.e, cand.gain-acc.gain,
                            (0..n.pow(3)).map(|i| (x[i][3], w.prev[i][3], work.bend(i), work.inverse(i))));
                acc = cand;""")
    (out/"observed.rs").write_text(src)
    src=read(folder/"tight.rs")
    src=change(src,'#[path = "kinetic.rs"]','#[path = "../../examples/active/kinetic.rs"]')
    src+="""
impl TubeWork {
    pub fn bend(&self,i:usize)->f64 {self.nodes[i].b[3]}
    pub fn inverse(&self,i:usize)->f64 {1./self.weights[i]}
}
"""
    (out/"observed_tight.rs").write_text(src)
    # Clone the reference time loop verbatim with a post-reaction observer.
    # The original Rust API, also used in the solver, stays unmodified.
    src=read(Path("src/mineral.rs")).rstrip()
    entry="pub fn advance_refined(&self, cells: &mut [Cell], pulse: &Pulse, factor: usize) -> Report {"
    copy=src[src.index(entry):].removesuffix("}")
    copy=change(copy,entry,"pub fn reference(&self, cells: &mut [Cell], pulse: &Pulse, mut visit: impl FnMut(usize,&[Cell])) -> Report {\n        let factor=1;")
    copy=change(copy,"for _ in 0..substeps {","for step in 0..substeps {")
    copy=change(copy,"c.react(dt);\n            }","c.react(dt);\n            }\n            visit(step+1,cells);")
    (out/"mineral.rs").write_text(src[:-1]+copy+"}\n")
    output=Path("examples/formation.rs").read_text()
    report="pub(super) "+output[output.index("fn report("):output.index("fn solve(")]
    (out/"output.rs").write_text("use super::policy::Stats; use serde_json::{json,Value};\n"+report)
    mods="""
#[path="../../examples/active/cut_file.rs"] mod cut_file;
#[path="../../examples/active/regions.rs"] mod regions;
#[path="../../examples/active/layers.rs"] mod layers;
#[path="../../examples/active/exposures.rs"] mod exposures;
mod output;
extern crate self as causal_matter;
#[allow(dead_code)] pub mod mineral;
#[allow(dead_code)] #[path="observed.rs"] mod policy;
#[allow(dead_code)] #[path="observed_tight.rs"] mod tube;
#[allow(dead_code)] #[path="../../examples/active/economy.rs"] mod stage;
#[allow(dead_code)] #[path="../../examples/active/confirm.rs"] mod drives;
"""
    (out/"main.rs").write_text((folder/"cuts.rs").read_text()+mods)
    args=["rustc","+1.95.0","--edition=2021","-O","-Dwarnings",out/"main.rs"]
    # Use exactly the dependency artifacts selected by Cargo for this crate.
    raw=subprocess.check_output(["cargo","+1.95.0","build","--offline","--locked","--lib","--release","-j","2","--message-format=json"])
    found={}
    for line in raw.splitlines():
        item=json.loads(line)
        if item["reason"]=="compiler-artifact" and item["target"]["name"] in {"serde","serde_json","sha2"}:
            library,=[x for x in item["filenames"] if x.endswith(".rlib")]
            found[item["target"]["name"]]=library
    for name in ("serde","serde_json","sha2"):
        args.extend(["--extern",name+"="+found[name],"-L","dependency="+str(Path(found[name]).parent)])
    subprocess.run([*args,"-o",out/"cuts"],check=True)
    subprocess.run([*args,"--test","-o",out/"tests"],check=True)
    subprocess.run([out/"tests","--test-threads=1"],check=True,stdout=sys.stderr)

if __name__=="__main__":
    build()
    if sys.argv[1:]:
        subprocess.run([out/"cuts",*sys.argv[1:]],check=True)
