"""Recompute ratios from full groups. Never divide the times of different cards."""
import csv
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("verification requires assertions")

def cases(arm):
    data = (Path("evidence")/(arm+".dat")).read_text().split("\nJ ")[1:]
    views = list(csv.DictReader((Path("evidence")/(arm+".tsv")).read_text().splitlines(),delimiter="\t"))
    assert len(views)==2*len(data)
    result=[]
    audit={}
    if arm.startswith(("stride_","allot_","confirm_")) or arm=="outside":
        with (Path("evidence")/(arm+"_audit.tsv")).open() as f:
            audit={(int(r["n"]),int(r["case"])):r for r in csv.DictReader(f,delimiter="\t")}
        assert len(audit)==len(data)
    for block,protected,empirical in zip(data,views[::2],views[1::2]):
        key,*rows=block.splitlines()
        n,i=map(int,key.split())
        assert protected["mode"]=="protected" and empirical["mode"]=="probe"
        assert all((str(n),str(i))==(r["n"],r["case"]) for r in [protected,empirical])
        d=[s for s in rows if s.startswith("D ")]
        pairs=[[float(s.split()[-1]) for s in rows if s.startswith(f"R {j} ") and int(s.split()[2])<2] for j in range(2)]
        assert all(len(p)==2 for p in pairs)
        m,alg=[{k:float(v) for k,v in rec.items() if k not in ("mode",) and v!="-"} for rec in [protected,empirical]]
        assert all(m[k]==sum(times)/2. for k,times in zip(["dense_us","method_us"],zip(*pairs)))
        assert m["dense_us"]==alg["dense_us"]
        m.update(pulses=len(d),covered=m["accepted"]*n**3,probe_cost=alg["charged"],probe_us=alg["method_us"],
                 probe_peak=alg["error"],direct1=pairs[0][0],fast1=pairs[0][1],direct2=pairs[1][0],fast2=pairs[1][1],
                 wins=sum(int(a>b) for a,b in pairs))
        if audit:
            a=audit[n,i]
            assert len(d)==int(a["pulses"]) and m["blocks"]==int(a["blocks"])
            singles=int(a["singletons"]) if m["accepted"] else 0
            m.update(multi=(m["accepted"]-singles)*n**3,renewed=int(a["renewed"]),
                     uneven_floor=float(a["uneven_floor"]),absolute_floor=float(a["absolute_floor"]))
        result.append(m)
    return result

def report(name,values,side,machine):
    r=[v for v in values if side==0 or v['n']==side]
    def total(k):
        return sum(row[k] for row in r)
    def peak(k):
        return max(row[k] for row in r)
    def ratio(a,b):
        return f"{total(a)/total(b):.5f}" if machine!="mixed" else "-"
    def seconds(k):
        return f"{total(k)/1e6:.6f}" if machine!="mixed" else "-"
    def savings(k):
        return f"{100.-100.*total(k)/total('full'):.5f}"
    extra=["-"]*4
    if "multi" in r[0]:
        extra=[f"{100*total('multi')/total('full'):.5f}",int(total("renewed")),
               f"{total('absolute_floor'):.8e}",f"{total('uneven_floor'):.8e}"]
    print(name,machine,side or "all",len(r),int(total("pulses")),int(total("pulses")*76),
          int(total("fail")),int(total("full")),int(total("charged")),savings("charged"),
          f"{100*total('covered')/total('full'):.5f}",seconds("dense_us"),seconds("method_us"),
          ratio("dense_us","method_us"),ratio("direct1","fast1"),ratio("direct2","fast2"),
          int(total("wins")),f"{peak('bound'):.8e}",f"{peak('error'):.8e}",f"{peak('drift'):.8e}",
          f"{total('abs_change'):.8e}",f"{total('uneven'):.8e}",savings("probe_cost"),
          ratio("dense_us","probe_us"),f"{peak('probe_peak'):.8e}",*extra,sep="\t")

def deletion():
    print("arm\tomit_all_meshes_of_case\tcharged_saving_pct\tspeed")
    for arm in [n+"_"+k for n in ("stride","allot","confirm") for k in ("main","renew")
                if (Path("evidence")/(n+"_"+k+".dat")).exists()]:
        rows=cases(arm)
        for i in sorted({int(r["case"]) for r in rows}):
            def total(k):
                return sum(x[k] for x in rows if x["case"]!=i)
            print(arm,i,f"{100-100*total('charged')/total('full'):.6f}",f"{total('dense_us')/total('method_us'):.6f}",sep="\t")

if __name__=="__main__":
    if "--deletion" in sys.argv:
        deletion()
        raise SystemExit
    print("study card n runs pulses readings rollbacks dense charged saving_pct accepted_pct dense_s method_s speed pair1 pair2 faster_pairs max_bound error balance movement uneven empirical_save_pct empirical_speed empirical_error multi_pct renewed absolute_floor uneven_floor".replace(" ","\t"))
    for name,arms in [
        ("active",[("blind","L4")]),
        ("enduring",[("main","T4"),("renew","L4")]),
        ("stride",[("main","T4"),("renew","T4")]),
        ("allot",[("main","T4"),("renew","T4")]),
        ("confirm",[("main","T4"),("renew","T4")]),
    ]:
        if not all((Path("evidence")/(name+"_"+key+".dat")).exists() for key,_ in arms):
            continue
        whole=[]
        for suffix,device in arms:
            key=name+"_"+suffix
            values=cases(key)
            assert len(values)==30
            for side in [16,32,64,0]:
                report(key,values,side,device)
            whole.extend(values)
        if len(arms)>1:
            hardware={m for _,m in arms}
            report(name+"_both",whole,0,hardware.pop() if len(hardware)==1 else "mixed")
