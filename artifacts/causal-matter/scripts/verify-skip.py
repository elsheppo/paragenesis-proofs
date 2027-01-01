"""Offline replay for five prospectively frozen first-pass studies and subsequent controls.

Rust runs the predictors, dense physics, scoring and work meters. This driver
compares artifacts, removes only timings and cross-checks archived FP64 jobs.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import io
import math
import os
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
EVIDENCE = Path("evidence")
OUT = Path("out")
OUT.mkdir(exist_ok=True)
BIN = Path("target/release/examples")
CARGO = ["cargo", "+1.95.0"]
BUILD = ["--release", "--locked", "--offline"]
EXAMPLES = ["skip", "skip_ref", "skip_blind", "skip_future", "skip_late", "skip_jump", "skip_onset", "skip_diagnosis"]


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def invoke(command, *args):
    return subprocess.check_output([BIN / command, *map(str, args)], text=True)


def compare(name, content):
    (OUT / ("recheck-" + name)).write_text(content)
    check(content.encode() == (EVIDENCE / name).read_bytes(), "Mismatch in " + name)
    print("matched", name, len(content.splitlines()) - 1, "rows", flush=True)


def time_free(name, command, *args):
    lines = invoke(command, *args)
    (OUT / ("timed-" + name)).write_text(lines)
    rows = lines.splitlines()
    check(rows[0].endswith("\tus_full\tus"), "unknown timing columns")
    for row in rows[1:]:
        check(all(col.isdecimal() for col in row.split("\t")[-2:]), "invalid clock data")
    compare(name, "".join(row.rsplit("\t", 2)[0] + "\n" for row in rows))


def error(a, b):
    check(len(a) == len(b) == 76 and all(map(math.isfinite, a + b)), "invalid readout")
    return max(abs(x - y) for x, y in zip(a, b))


def gpu_table():
    ref = {}
    with (EVIDENCE / "skip_reference.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["series"] == "mesh_dt":
                vec = [float(row[f"p{j}_{s}"]) for j in range(24) for s in "abt"]
                vec.extend(float(row[s]) for s in "abt")
                vec.append(4 * float(row["m"]))
                ref[int(row["n"]), int(row["case"]), int(row["pulse"]) - 1] = vec
    jobs = [(n, c) for n in (16, 32, 64, 128, 256)
            for c in range(8 if n <= 64 else 6 if n == 128 else 3)]
    drives = [invoke("skip", "--drive", n, c) for n, c in jobs]
    tag = sha256(Path("scripts/skip_gpu.cu").read_bytes() + repr(drives).encode()).hexdigest()
    check(tag == "afa563891dff2039f05c3fbdbc62b3c6777d11e5727755e0e2f5a199e3e85327", "GPU job digest")
    keys = [(n, c, i) for (n, c), text in zip(jobs, drives)
            for i in range(int(text.split()[2]))]
    gpu = {}
    with (EVIDENCE / "skip_gpu.tsv").open() as f:
        records = csv.reader(f, delimiter="\t")
        check(next(records)[-4:] == ["a", "b", "t", "m4"], "GPU convention")
        for row in records:
            key = tuple(map(int, row[:3]))
            check(key not in gpu, "repeated GPU packet")
            gpu[key] = list(map(float, row[3:]))
    check(list(gpu) == keys and len(keys) == 72 and len(ref) == 38, "GPU coverage")
    delta = max(error(gpu[k], v) for k, v in ref.items())
    check(delta < 1e-11, "CPU and GPU disagree")
    print("max Rust to CUDA disagreement on 38 pulses", delta, flush=True, file=sys.stderr)
    output = io.StringIO()
    print("side\tcase\tpulses\tmesh_delta\tpeak_m4\tmethod\tfull\tupdates\tgeometry\tchecks\tfaces\tcharged\tbound\terror", file=output)
    for (n, c), text in zip(jobs, drives):
        lines = text.splitlines()
        times = [float(t) for t in lines[1::25]]
        count = len(times)
        full = n ** 3 * sum(math.ceil(t * (10 * n * n + 256)) for t in times)
        vals = [gpu[n, c, i] for i in range(count)]
        delta = "NA" if n == 16 else f"{max(error(v, gpu[n//2,c,i]) for i,v in enumerate(vals)):.9e}"
        gross = [0., 0., 0.]
        for v in vals:
            for j in range(3):
                gross[j] += 0.05 * sum(v[j:72:3])
                check(abs(gross[j] - v[72+j] - (v[75]/4 if j < 2 else 0)) < 1e-10, "GPU budget")
        fields = ["NA", full] + ["NA"] * 7
        if c == 0 or (c == 1 and n <= 128) or (c == 4 and n <= 64):
            data = invoke("skip", "--predict", n, c).splitlines()
            check(len(data) == count + 1, "missing first-pass report")
            method, updates, geom, checks, faces, charged, bound = data[0].split()
            check(int(charged) == int(updates) + int(geom) + int(checks), "meter mismatch")
            err = max(error(v, list(map(float, r.split()))) for v, r in zip(vals, data[1:]))
            check(err <= float(bound) + 1e-9 and float(bound) <= 0.01, "prediction outside tube")
            fields = [method, full, updates, geom, checks, faces, charged, bound, f"{err:.9e}"]
        print(n, c, count, delta, f"{max(v[75] for v in vals):.9e}", *fields, file=output, sep="\t")
    return output.getvalue()


def supplement():
    cases = (1, 2, 3, 4, 5, 8, 9)
    drives = [invoke("skip_jump", "--drive", 64, c) for c in cases]
    tag = sha256(Path("scripts/skip_gpu.cu").read_bytes() + repr(drives).encode()).hexdigest()
    check(tag == "02ec3718df9f15f764f94fb6e13da00c901acc353d9f3619dfc58c1f20b43624", "sweep digest")
    keys = [(64, c, i) for c, d in zip(cases, drives) for i in range(int(d.split()[2]))]
    with (EVIDENCE / "skip_sweep.tsv").open() as f:
        records = csv.reader(f, delimiter="\t")
        check(next(records)[-4:] == ["a", "b", "t", "m4"], "sweep convention")
        rows = list(records)
    check(len(rows) == len(keys) == 30, "sweep coverage")
    for key, row in zip(keys, rows):
        check(tuple(map(int, row[:3])) == key, "sweep order")
        if key[2] == 0:
            gross = [0., 0., 0.]
        v = list(map(float, row[3:]))
        check(len(v) == 76 and all(map(math.isfinite, v)), "bad sweep packet")
        for j in range(3):
            gross[j] += 0.05 * sum(v[j:72:3])
            check(abs(gross[j] - v[72+j] - (v[75]/4 if j < 2 else 0)) < 1e-10, "sweep budget")
    time_free("skip_sweep_check.tsv", "skip_jump", "--gpu", *[f"64:{c}" for c in cases])
    compare("skip_address.tsv", invoke("skip_witness", "4,17,1,2", "8,17,16,24",
                                      "16,17,16,24", "32,17,16,24"))


def preload_meter():
    buffer = io.StringIO()
    print("table\tcase\tn\tguard\told_charge\tadditional\tcharged\tfull", file=buffer)
    for name in ("skip_preparation", "skip_preload"):
        with (EVIDENCE / (name + ".tsv")).open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                n = int(r["n"])
                check(r["restart"] == "false", "additional accounting required on restart")
                old = int(r["charged"])
                check(old == sum(int(r[k]) for k in ("updates", "geometry", "checks")), "meter total")
                # One more field scan, plus initialization of k+2 ratios.
                extra = int(r["fast"]) * (n**3 + 24 + 2) + int(r["prefix_steps"])
                print(name, r["case"], n, r["guard"], old, extra, old+extra, r["full"], sep="\t", file=buffer)
    return buffer.getvalue()


def preload():
    time_free("skip_preparation.tsv", "skip_preparation", 8, 16, 32)
    time_free("skip_preload.tsv", "skip_preload", 8, 16, 32)
    compare("skip_meter.tsv", preload_meter())


def carry_lock():
    # Rustfmt swapped two module declarations after scoring. Reconstruct the
    # pre-format bytes and check the entire pre-opening commitment.
    for entry in (EVIDENCE / "CARRY_FREEZE.sha256").read_text().splitlines():
        digest, path = entry.split()
        raw = Path(path).read_bytes()
        if path == "examples/skip_counterfeed.rs":
            cases = b'#[path = "skip/counterfeed.rs"]\nmod counterfeed;\n'
            solver = b'#[allow(dead_code)]\n#[path = "skip_carry.rs"]\nmod experiment;\n'
            check(raw.count(cases + solver) == 1, "unexpected wrapper")
            raw = raw.replace(cases + solver, solver + cases)
        check(sha256(raw).hexdigest() == digest, "changed before challenge " + path)


def paired_clocks():
    with (EVIDENCE / "skip_counterfeed.tsv").open() as f:
        ref = {(r["n"], r["case"]): r for r in csv.DictReader(f, delimiter="\t")}
    with (EVIDENCE / "skip_clock.tsv").open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    check(len(records) == 120 and len(ref) == 30, "timing census")
    for i in range(4):
        rows = records[i*30:(i+1)*30]
        check({(r["n"], r["case"]) for r in rows} == set(ref), "timing coverage")
        for r in rows:
            original = ref[r["n"], r["case"]]
            check(int(r["round"]) == i and all(original[k] == r[k] for k in ("full", "charged", "error", "bound")),
                  "timing did not run the same comparison")
            check(r["reference_first"] == str((i+int(r["case"])) % 2 == 0).lower(), "pair order")
            check(min(int(r["reference_ns"]), int(r["predictor_ns"])) > 0, "invalid clock")
        a, b = (sum(int(r[f]) for r in rows)/1e9 for f in ("reference_ns", "predictor_ns"))
        print(f"Archived pair {i+1} dense {a:.4f}s, predictor {b:.4f}s, reduction {1-b/a:.3%}", flush=True)


def carry():
    time_free("skip_carry.tsv", "skip_carry", 8, 16, 32)
    time_free("skip_counterfeed.tsv", "skip_counterfeed", 8, 16, 32)
    for name in ("skip_carry", "skip_counterfeed"):
        with (EVIDENCE / (name + ".tsv")).open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        check(len(rows) == (36 if name == "skip_carry" else 30), "missing program")
        for r in rows:
            check(int(r["charged"]) == sum(int(r[v]) for v in ("updates", "checks", "monitor", "geometry")), "cost")
            check(r["stress"] == "false" and float(r["error"]) <= 0.01, "policy")
            check(r["restart"] == "false" or int(r["updates"]) >= int(r["full"]), "unpaid replay")
        for n in ("8", "16", "32", "all"):
            part = [r for r in rows if r["n"] == n or n == "all"]
            full, update, charged = (sum(int(r[f]) for r in part) for f in ("full", "updates", "charged"))
            hits = sum(int(r["fast"]) > 0 for r in part)
            print(name, n, f"{hits}/{len(part)} accepted, update savings {1-update/full:.4%}, "
                  f"charged savings {1-charged/full:.4%}", flush=True)


def verify():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--gpu-table", action="store_true", help="Print comparison of archived CUDA and fresh Rust runs only")
    mode.add_argument("--supplement", action="store_true", help="Replay the A100 sweep and interval witness only")
    mode.add_argument("--preload", action="store_true", help="Replay the two preload policies only")
    mode.add_argument("--carry", action="store_true", help="Replay the final flux and precision check only")
    args = parser.parse_args()
    if args.gpu_table:
        print(gpu_table(), end="")
        return
    for name in ["FREEZE", "SKIP_FREEZE", "LATE_FREEZE", "JUMP_FREEZE", "PRELOAD_FREEZE", "RESEARCH"]:
        subprocess.run(["shasum", "-a", "256", "-c", EVIDENCE / (name + ".sha256")],
                       check=True, stdout=subprocess.DEVNULL)
    carry_lock()
    paired_clocks()
    groups = {
        "supplement": ["skip_jump", "skip_memory", "skip_witness"],
        "preload": ["skip_preparation", "skip_preload"],
        "carry": ["skip_carry", "skip_counterfeed"],
    }
    targets = next((targets for k, targets in groups.items() if getattr(args, k)), None)
    if targets is None:
        targets = list(dict.fromkeys(EXAMPLES + sum(groups.values(), [])))
    subprocess.run([*CARGO, "build", *BUILD, "-j", "2", *[x for n in targets for x in ("--example", n)]], check=True)
    if args.carry:
        carry()
        return
    if args.preload:
        preload()
        return
    if args.supplement:
        supplement()
        return
    compare("skip_reference.tsv", invoke("skip_ref"))
    compare("skip_supply.tsv", invoke("skip", "--supply"))
    time_free("skip_moving.tsv", "skip", "--moving")
    time_free("skip_dev.tsv", "skip", "auto", 8, 16, 32)
    time_free("skip_blind.tsv", "skip_blind", 8, 16, 32)
    time_free("skip_forecast_dev.tsv", "skip_future", 8, 16, 32)
    time_free("skip_late.tsv", "skip_late", 8, 16, 32)
    time_free("skip_onset.tsv", "skip_onset", 8, 16, 32)
    time_free("skip_jump_dev.tsv", "skip_jump", 8, 16, 32)
    compare("skip_diagnosis.tsv", invoke("skip_diagnosis", 8, 16, 32))
    compare("skip_gpu_check.tsv", gpu_table())
    time_free("skip_active.tsv", "skip_jump", "--gpu", 16, 32, 64, 128)
    supplement()
    preload()
    carry()
    print("First-pass checks passed.", flush=True)


if __name__ == "__main__":
    verify()
