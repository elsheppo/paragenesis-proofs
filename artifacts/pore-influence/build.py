"""Expose a transport edit in a private copy of the engine. No edit to the live tree."""
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

study = Path(__file__).resolve().parent
run = Path(os.environ.get("PORE_INFLUENCE_DATA", study/"data"))
source = run/"input/morphogenesis.rs"
lib = run/"input/libparagenesis.rlib"
deps = Path(sys.argv[1]).resolve()
for path, digest in [(source, "1741c4f9de9cfef2201efaa506d2f4151a6c2d348e5cc6acadee0f32efc9569a"),
                     (lib, "494b23f8b8bb0087e5aab9d9af08a2a067ceffc42d3dd57d1ff98398f90ac094")]:
    if sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(f"Wrong archived input: {path}")
raw = source.read_text()
def span(a,b):
    start = raw.index(a)
    return raw[start:raw.index(b,start)]
# Keep the pocket initializer, transport, evolution, reinitialization and volume measures.
text = ('#![allow(dead_code,unused_imports)]\n' + span('use std::sync::atomic', 'impl MorphQuality') +
        span('pub const REFERENCE_PROBE_LK_MM', '/// Solve `α') +
        span('impl MorphogenesisField {', '    /// Evolve 3D Robin-Laplace free-boundary chrysocolla') +
        span('    fn run_free_boundary_evolution(', '    /// Decompose newly-deposited') + '}\n' +
        span('fn advance_front_step(', '#[cfg(test)]'))
def change(old, new):
    global text
    assert text.count(old)==1, old
    text = text.replace(old,new)
change('crate::schema::ast','paragenesis::grammar')
change('crate::math','paragenesis::math')
change('pub metrics: MorphMetrics,','pub metrics: MorphMetrics, feeds:Vec<bool>,')
change('final_conc: conc,','final_conc: conc, feeds:feeder,')
# Only fluid-fluid transport is changed. Both directions of each link use the same mask.
change('let mut last_res = f32::INFINITY;', '''let mut last_res = f32::INFINITY;
    let patch=PATCH.load(Ordering::Relaxed) as usize;
    let mask=MASK.lock().unwrap().clone();''')
change('sum_num += wm * cj;', '''let wm=if patch != 0 && dx != 0 &&
            (if patch==u32::MAX as usize {mask[patch_id(id,nid,dims)]}
            else {patch_id(id,nid,dims)==patch}) {wm*(1.0-LOSS as f32)} else {wm};
            sum_num += wm * cj;''')
temporal = "--pulses" in sys.argv
program = (study/'predict.rs').read_text()
name="probe"
if temporal:
    name="pulses"
    program=program[:program.index("fn main()")] + (study/"pulses.rs").read_text()
    change("for ep in schedule {", """before_start(&phi,&feeder,dims);
        for (turn,ep) in schedule.iter().enumerate() {
           before_pulse(turn,&phi,&feeder,dims,&conc_atomic);""")
    change("phi = next_phi;\n            }", """phi = next_phi;
            }
            record(turn+1,&phi,dims);
            PATCH.store(0,Ordering::Relaxed);""")
out=run/(name+".rs")
out.write_text(text+'\n'+program)
cmd = ["rustc","+1.95.0","--edition=2021","-O","-C","lto=thin","-C","codegen-units=1","-L",f"dependency={deps}",
       "--extern",f"paragenesis={lib}"]
for dep in ["serde","rayon"]:
    match, = deps.glob("lib"+dep+"-*.rlib")
    cmd += ["--extern",f"{dep}={match}"]
fine = "--fine" in sys.argv
if fine:
    cmd+=["--cfg","finer"]
subprocess.run([*cmd,str(out),"-o",str(run/(name+"-fine" if fine else name))], check=True)
