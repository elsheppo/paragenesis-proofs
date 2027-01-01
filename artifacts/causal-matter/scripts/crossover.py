"""Factorial cold-start diagnostic on fixed inputs. No timing credit.

One binary changes the proposal degree, the other the schedule. The fourth
cell is the original paired run. Validate every answer against its existing
separate full solution, never supplied to any of the three diagnostic runs.
"""
import argparse
import base64
import csv
from hashlib import sha256
import math
from pathlib import Path
import runpy
import subprocess
import sys
import zlib
from stride_source import specialize

if not __debug__:
    raise RuntimeError("assertions required")
FILES=["skip_gpu.cu","active.cu","tight.cuh","kinetic.cuh"]
VARIANTS=["old","degree","controller"]
degree=runpy.run_path("scripts/interval-audit.py")["degree"]

def build():
    subprocess.run(["shasum","-a","256","-c","evidence/allot_lock.sha256"],stdout=-1,check=True)
    subprocess.run([sys.executable,"scripts/allot.py","prepare"],check=True)
    old={f:(Path("scripts")/f).read_bytes() for f in FILES[:2]}
    specialize(old)
    modern={f:(Path("out/allot-src")/f).read_bytes() for f in FILES}
    assert all(old[f]==modern[f] for f in FILES if f!="active.cu")
    ans={}
    for mode in VARIANTS:
        files=dict(modern if mode=="degree" else old)
        driver=Path("out/allot-src/allot.cu") if mode=="controller" else Path("scripts/stride.cu")
        text=driver.read_text().split("static void sync_device()")[0]
        text+="""
int main() try {
    auto a=read_job();
    auto r=solve(a,Guarded);
    std::cout<<std::setprecision(17);
    std::cout<<"C "<<r.charge(a.n)<<" "<<r.bound<<" "<<r.failed<<" "<<r.checks<<" "<<r.direct<<'\\\\n';
    std::cout<<"B";
    for (int x:r.path) std::cout<<" "<<x;
    std::cout<<'\\\\n';
    for(auto y:r.rows) {
        std::cout<<"Y";
        for(double v:y)std::cout<<" "<<v;
        std::cout<<'\\\\n';
    }
    return 0;
} catch(const std::exception &e) {std::cerr<<e.what();return 1;}
""".replace("\\\\n","\\n")
        files["trial.cu"]=text.encode()
        ans[mode]=files
    return ans

def input_pair(key):
    # Challenge arms here always end in a long exposure. The C++ runner
    # independently recomputes and checks the cut before using the program.
    packet=subprocess.check_output(["target/release/examples/allot","--input",key])
    lines=packet.splitlines()
    n=int(lines[0].split()[0])
    w=lines[-1].split()
    t=float(w[0])
    assert .32<=t<=.56
    k=math.ceil(t*(10*n*n+256))
    active=[abs(float(w[i])-float(w[i+1])) for i in range(2,len(w),3) if float(w[i])>=0]
    share=.485 if len(active)>=16 and max(active)<=.65 else (.36 if len(lines)>2 else .37)
    w[1]=str(k-(math.floor(share*k) if n>=32 else 0)).encode()
    old=b"\n".join(lines[:-1]+[b" ".join(w)])+b"\n"
    return old,packet

ENGINE=r'''
import os,base64,zlib,subprocess,tempfile
from pathlib import Path
from hashlib import sha256
assert sha256(repr(settings).encode()).hexdigest()==digest
variants,inputs=settings
def command(cmd,folder,data=None):
    r=subprocess.run(cmd,input=data,cwd=folder,capture_output=True)
    if r.returncode:
        print(r.stderr.decode()[-1600:],flush=True)
        r.check_returncode()
    return r.stdout
with tempfile.TemporaryDirectory() as td:
    if gpu:
        card=command(["nvidia-smi","--query-gpu=name,compute_cap","--format=csv,noheader"],td).decode().strip()
        print(card,flush=True)
        flags=["nvcc","-O3","-std=c++17","-arch=sm_"+card.split()[-1].replace(".",""),"--fmad=false"]
    else:flags=["c++","-O3","-std=c++17","-DSKIP_HOST","-ffp-contract=off","-x","c++"]
    for tag,files in variants.items():
        d=Path(td)/tag
        d.mkdir()
        for name,data in files.items():(d/name).write_bytes(data)
        command(flags+["trial.cu","-o","trial"],d)
    for j,(key,old,modern) in enumerate(inputs):
        b=b"J "+key.encode()+b"\n"
        for tag in variants:
            out=command(["./trial"],Path(td)/tag,modern if tag=="controller" else old)
            b+=b"M "+tag.encode()+b"\n"+out
        print("CROSS",digest,j,base64.b64encode(zlib.compress(b,9)).decode(),flush=True)
        print("done",j,key,flush=True)
'''

def check(prog,tag,block,d):
    head,*ps=prog.splitlines()
    n=int(head.split()[0])
    info,path,*ys=block
    cost=int(info[1])
    bound=float(info[2])
    failed,checks,direct=map(int,info[3:])
    assert info[0]=="C" and len(info)==6 and path[0]=="B" and len(ys)==len(ps)==len(d)
    assert failed in (0,1) and 0<=bound<=.01
    error=drift=0.
    mass=[0.,0.,0.]
    for a,b in zip(ys,d):
        v=list(map(float,a[1:]))
        assert len(v)==76 and a[0]=="Y" and all(map(math.isfinite,v))
        error=max(error,max(abs(u-w) for u,w in zip(v,b)))
        for j in range(3):
            mass[j]+=.05*sum(v[j:72:3])
            drift=max(drift,abs(mass[j]-v[72+j]-(v[75]*.25 if j<2 else 0.)))
    assert error<=bound+1e-9 and drift<1e-9
    k=[math.ceil(float(a.split()[0])*(10*n*n+256)) for a in ps]
    start=int(ps[-1].split()[1])
    assert all(int(a.split()[1])==count for a,count in zip(ps[:-1],k))
    raw=list(map(int,path[1:]))
    assert not len(raw)%2 and bool(raw)==(start!=k[-1])
    x=start
    st=mon=0
    for length,it in zip(raw[::2],raw[1::2]):
        assert 1<=length<=min(x//6+1,k[-1]-x) and 1<=it<=4
        st+=degree("allot" if tag=="degree" else "stride",length)
        mon+=it
        x+=length
    assert (failed or x==k[-1]) and (not failed or bound==0 and raw)
    assert direct==sum(k[:-1])+(k[-1] if failed else start)
    assert checks==3+4*len(ps)+(16+5+mon+(5 if failed else 1) if raw else 0)
    assert cost==direct*n**3+(n**3+24)*(2*st+len(raw)+6*mon+checks)+256*(st+mon+len(ps))
    return sum(k)*n**3,cost,failed,bound,error,drift

def main():
    p=argparse.ArgumentParser()
    p.add_argument("label")
    p.add_argument("keys",nargs="+")
    p.add_argument("--host",action="store_true")
    p.add_argument("--decode",type=Path)
    p.add_argument("--score",type=Path)
    p.add_argument("--reference",type=Path)
    args=p.parse_args()
    cases=[(k,*input_pair(k)) for k in args.keys]
    settings=(build(),cases)
    digest=sha256(repr(settings).encode()).hexdigest()
    if args.score:
        truth={t.splitlines()[0].replace(" ",":"):[[float(z) for z in r.split()[1:77]] for r in t.splitlines()[1:] if r.startswith("D ")] for t in args.reference.read_text().split("\nJ ")[1:]}
        header,*blocks=args.score.read_text().split("\nJ ")
        assert header=="H "+digest and len(blocks)==len(cases)==len(set(args.keys))
        rows=[]
        for (key,old,new),block in zip(cases,blocks):
            k,*data=block.split("\nM ")
            assert k==key and len(data)==len(VARIANTS)
            for tag,body in zip(VARIANTS,data):
                label,*rest=body.splitlines()
                assert label==tag
                result=check(new if label=="controller" else old,tag,[s.split() for s in rest],truth[key])
                rows.append([*key.split(":"),tag,*result])
        w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
        w.writerow("n case variant full cost failed bound error drift".split())
        w.writerows(rows)
        return
    print(digest,flush=True)
    if not args.decode:
        data=base64.b64encode(zlib.compress(repr(settings).encode(),9))
        job=Path("out")/(args.label+".py")
        job.write_text(f"import ast,base64,zlib\nsettings=ast.literal_eval(zlib.decompress(base64.b64decode({data!r})).decode())\ndigest={digest!r}\ngpu={not args.host!r}\n"+ENGINE)
        if not args.host:return
        args.decode=Path("out")/(args.label+".log")
        with args.decode.open("wb") as f:subprocess.run([sys.executable,job],check=True,stdout=f)
    chunks=[]
    for line in args.decode.read_text().splitlines():
        if "CROSS " not in line: continue
        d,j,z=line.split("CROSS ")[-1].split()
        assert d==digest and int(j)==len(chunks)
        chunks.append(zlib.decompress(base64.b64decode(z,validate=True)))
    assert len(chunks)==len(cases)
    (Path("out")/(args.label+".dat")).write_bytes(b"H "+digest.encode()+b"\n"+b"".join(chunks))

if __name__=="__main__":main()
