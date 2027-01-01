"""Check ordinary stdin jobs against the locked Rust executable, including non-dyadic mesh sizes."""
import json
from pathlib import Path
import subprocess

if not __debug__:
    raise RuntimeError("requires assertions")
bin_dir=Path("target/release/examples")
cold=bin_dir/"formation"
test=bin_dir/"allot"

def run(raw):
    value=json.loads(subprocess.check_output([cold],input=raw))
    assert value["real_arithmetic_reading_bound"]<.01 and value["numerical_balance_residual"]<1e-9
    assert all(len(r["fresh_minus_spent"])==24 and len(r["mean_dissolved"])==3 for r in value["readings"])
    return value

def invalid(raw):
    p=subprocess.run([cold],input=raw,capture_output=True)
    assert p.returncode and not p.stdout and b"formation:" in p.stderr

for key in ("16:400","18:416","32:400","34:405"):
    header,*pulses=subprocess.check_output([test,"--input",key]).splitlines()
    n,seed,count=map(int,header.split())
    inp=dict(side=n,seed=seed,pulses=[])
    for row in pulses:
        t,_,*values=map(float,row.split())
        baths=[None if values[i]<0 else values[i:i+3] for i in range(0,len(values),3)]
        inp["pulses"].append(dict(duration=t,baths=baths))
    y=run(json.dumps(inp).encode())
    _,head,*values=subprocess.check_output([test,"--candidate",key]).splitlines()
    q=head.split()
    assert len(values)==len(y["readings"])==count
    assert int(q[9])==y["work"]["charged"] and int(q[6])==y["work"]["replaced_steps"]
    assert abs(float(q[10])-y["real_arithmetic_reading_bound"])<1e-15
    for r,v in zip(y["readings"],values):
        assert sum(r["fresh_minus_spent"],[])+r["mean_dissolved"]+[r["mean_fill"]]==list(map(float,v.split()))

data=Path("inputs/dual-feed.json").read_bytes()
q=run(data)
assert q==run(data) and q["work"]["saving_fraction"]>0
assert q==json.loads(Path("evidence/dual-feed.json").read_bytes())
for bad in [data+b"{}", data.replace(b"32,",b"33,",1),data.replace(b"0.54",b"1.1"),
           data.replace(b"null,",b"",1),data.replace(b"0.011",b"0.0"),data.replace(b"seed",b"answer"),
           data.replace(b'"pulses"',b'"oracle":true,"pulses"'),b"null",b":"]:
    invalid(bad)
print("Cold entry point matched four locked runs, reproduced the example and rejected nine malformed inputs.")
