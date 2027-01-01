"""Test full groups using two more static solves per group, without running growth."""
import sys
from screen import folder, run, choose


def groups(seed):
    rows,_,_=choose(seed,(folder/f'{seed}.csv').read_text())
    out=[]
    for name, key in [('score', lambda k: abs(rows[k][1])), ('flow', lambda k: rows[k][0])]:
        order=sorted(rows,key=key)
        for divisor in [4,2]:
            ids=order[:len(rows)//divisor]
            raw=(folder/f'{seed}.group').read_text() if name=='score' and divisor==2 else run(seed,'group',ids)
            out.append(f'{name},1/{divisor},'+raw.strip())
    text='\n'.join(out)+'\n'
    (folder/f'{seed}.bounds').write_text(text)
    print(text)


if __name__=='__main__':
    for seed in sys.argv[1:]:
        groups(int(seed))
