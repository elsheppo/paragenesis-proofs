"""Generate combination forecasts from five controls and audit them on new stones."""
from hashlib import sha256
from statistics import mean
import subprocess
import sys
from compare_timing import check
from temporal import FRESH, measure, path, run
from new_stones import prepare
from timeseries import BASIS, MULTI, PATTERNS, eligible, forecast, read

manifest = run/'prospective.sha256'

def hashes():
    files = [run/'fresh-spatial.json', run/'fresh-plans.sha256']
    for s in FRESH:
        files.extend(run/f'{s}{end}' for end in ('-predictions.csv','-spatial.bin','.plan','-candidates.csv'))
    return ''.join(sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in files)

def plan():
    assert not manifest.exists(), 'Preserve the frozen forecasts'
    assert not any(path(s,c).exists() or (run/f'{s}-{c}-x1-c0.u8').exists() for s in FRESH for c in MULTI)
    prepare(FRESH,'fresh-plans.sha256')
    for s in FRESH:
        measure(s,BASIS)
        forecast(s)
    subprocess.run(['node','spatial.mjs','predict','--fresh'],check=True)
    manifest.write_text(hashes())
    print('Predictions frozen',sha256(manifest.read_bytes()).hexdigest())

def audit():
    assert manifest.read_text()==hashes()
    failed=[(s,c) for s in FRESH for c in PATTERNS if not eligible(read(s,c))]
    print('Failed cumulative dose checks',failed,flush=True)
    if failed:
        raise ValueError('Review ineligible cases before pooling')
    tables=[check(s) for s in FRESH]
    for k in [0,1]:
        print('stage' if k==0 else 'total',[mean(x for t in tables for x in t[k][j]) for j in range(3)],flush=True)
    subprocess.run(['node','spatial.mjs','check','--fresh'],check=True)

if __name__=='__main__':
    if sys.argv[1]=='plan':
        plan()
    elif sys.argv[1]=='test':
        assert manifest.read_text()==hashes()
        for s in FRESH:
            measure(s,MULTI)
        audit()
    elif sys.argv[1]=='audit':
        audit()
    else:
        raise SystemExit('Use plan, test or audit.')
