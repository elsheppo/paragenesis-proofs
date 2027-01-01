"""Offline replay and serving-path attacks for the boundary experiment. Rust does the science."""
from hashlib import sha256
from pathlib import Path
import argparse
import os
import re
import struct
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
os.chdir(root)
out = Path("out")
out.mkdir(exist_ok=True)
evidence = Path("evidence")
parser = argparse.ArgumentParser()
parser.add_argument("--extended", action="store_true", help="also regenerate both 4096-word censuses and the full 16 cubed operator test")
parser.add_argument("--chip", action="store_true", help="require the 17 local public files")
args = parser.parse_args()
os.environ.setdefault("RAYON_NUM_THREADS", "8")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def cli(name):
    return str(Path("target/release/examples") / name)


def execute(name, *a):
    result = subprocess.run([cli(name), *map(str, a)], check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return result.stdout, result.stderr


def compare(name, actual, sides=None):
    expected = (evidence/name).read_bytes()
    if sides:
        rows = expected.splitlines(keepends=True)
        expected = rows[0]+b"".join(row for row in rows[1:] if int(row.split()[0]) in sides)
    (out/("recheck-"+name)).write_bytes(actual)
    check(actual == expected, "evidence mismatch "+name)
    print("matched", name, len(actual.splitlines())-1, "data rows", flush=True)


def wire():
    results = b""
    for n in [8, 16]:
        results += execute("imprint","--build-map",n)[0]
    compare("assay.txt", results)
    count = 0
    with tempfile.TemporaryDirectory(dir=out) as folder:
        broken = Path(folder)/"bad.map"
        for row in results.decode().splitlines():
            path, size, digest = row.split()
            data = Path(path).read_bytes()
            check(len(data) == int(size) and sha256(data).hexdigest() == digest, path)
            def read(p, word, values, ok=True):
                call = subprocess.run([cli("imprint"), "--read-map", str(p), str(word), ",".join(map(str, values))], capture_output=True)
                if not ok:
                    check(call.returncode != 0 and not call.stdout and b"panicked" in call.stderr, "invalid read accepted")
                    return
                check(call.returncode == 0, call.stderr)
                fields = re.fullmatch(rb"side=(\d+) mode=(\d+) word=(\d+) denominator=(\d+) spent=\[([^\]]+)\] retained=(\d+) total=(\d+)\n",call.stdout)
                check(fields and (int(fields[1]),int(fields[2]),int(fields[3])) == (data[4],data[5],word), "wrong specimen")
                spent = list(map(int,fields[5].split(b", ")))
                check(len(spent) == 24 and min(spent) >= 0 and int(fields[6])>=0, "bad output")
                check(sum(spent)+int(fields[6]) == int(fields[7]) == (1<<36)*sum(values), "unbalanced tracer")
                check(int(fields[4]) == (1<<36)*(2**32-1), "scale")
                return call.stdout
            v=[2**32-1,0,1]*8
            a=read(path,4095,v)
            read(path,0,[0]*24)
            read(path,17,[2**32-1]*24)
            check(read(path,4095,v)==a,"order dependence")
            for word,values in [(4096,v),(-1,v),(0,v[:-1]),(0,[2**32]+v[1:])]:
                read(path,word,values,False)
            nan = data[:6]+struct.pack("<d",float("nan"))+data[14:-32]
            for bad in (data[:-1],data[:60]+bytes([data[60]^1])+data[61:],nan+sha256(nan).digest()):
                broken.write_bytes(bad)
                read(broken,0,v,False)
            count += 1
    print("wire",count,"calibrations with order, balance and 7 rejection checks each",flush=True)


subprocess.run(["shasum","-a","256","-c","evidence/FREEZE.sha256"],check=True)
# The original commitment covers the sealed schedules and the explanation together.
pin = subprocess.check_output(["shasum","-a","256","examples/inquiry/blind.rs","BLIND.md"])
check(sha256(pin).hexdigest()=="6faa8bc1766cae02399dc3c182576cd5c018eb3c4ebb88d0bf781ead93916d2c","blind commitment")
subprocess.run(["cargo","+1.95.0","build","--release","--offline","--locked",*[a for x in ("chip","mineral","inquiry","inquiry_controls","imprint","develop","reach","twins") for a in ("--example",x)]],check=True)
if args.chip or all(Path(line.split()[1]).exists() for line in (evidence/"CHIP.sha256").read_text().splitlines()):
    subprocess.run(["shasum","-a","256","-c","evidence/CHIP.sha256"],check=True)
    compare("chip.tsv",execute("chip")[0])
else:
    print("Optical comparison skipped. See CHIP.md to fetch public inputs.", flush=True)
compare("mineral.txt",re.sub(rb" time=[^\n]*",b"",execute("mineral")[0]))
compare("develop.tsv",execute("develop")[0])
compare("reach.tsv",execute("reach",4,8,16,32,64)[0])
compare("duration.tsv",execute("reach","--duration",4,8,16,32)[0])
if args.extended:
    compare("duration64.tsv",execute("reach","--duration",64)[0])
compare("twins.tsv",execute("twins",8,16,32)[0])
sides = [8,16,32] if args.extended else [8]
compare("imprint.tsv",execute("imprint",*sides)[0],sides)
full = [8,16] if args.extended else [8]
compare("apertures.tsv",execute("imprint","--apertures",*full)[0],full)
compare("imprint_fit.tsv",execute("imprint","--fit","--report",*full)[0],full)
wire()
for n in full:
    compare("resp"+str(n)+".tsv",execute("imprint","--response",n)[0])
compare("inquiry_controls.tsv",execute("inquiry_controls")[0])
scores, covers = execute("inquiry")
compare("inquiry.tsv",scores)
compare("covers.tsv",covers)
print("Boundary-fed memory checks passed.",flush=True)
