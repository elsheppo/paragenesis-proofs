"""Keep the original physical interventions, skip prediction and run only growth."""
from steer import SEEDS,out,folder
import os
import subprocess

for quadrant,seed in enumerate(SEEDS):
    args = [line for line in (out/f'{seed}.plan').read_text().splitlines() if line.split('=')[0] in ('gain','loss','quiet')]
    assert len(args)==3
    data=subprocess.check_output([str(folder/'probe-fine'),str(seed),'transfer',*args],
        env=dict(os.environ,RAYON_NUM_THREADS='3',PORE_QUADRANT=str(quadrant)),text=True)
    (out/f'{seed}.fine').write_text(data)
    print(data,flush=True)
