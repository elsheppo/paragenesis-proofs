"""Recompute pooled comparisons, proof costs and matched stage/schedule ablations."""
import csv
import runpy
import sys
from pathlib import Path
from statistics import median

if not __debug__:
    raise RuntimeError("requires assertions")
E=Path("evidence")
methods=runpy.run_path("scripts/report-growth.py")
cohorts=["allot","confirm"]
sides=[16,32,64,0]

def table(name):
    with (E/(name+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def records(rows):
    data={(int(q["n"]),int(q["case"])):q for q in rows}
    assert len(rows)==len(data)
    return data

def joined():
    data={arm:sum([methods["cases"](name+"_"+arm) for name in cohorts],[]) for arm in ("main","renew")}
    data["both"]=data["main"]+data["renew"]
    print((E/"growth_summary.tsv").read_text().splitlines()[0])
    for name,full in data.items():
        for side in sides:
            methods["report"](name,full,side,"T4")

def breakdown():
    w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    w.writerow("group side jobs direct_equivalent actual_direct stages_and_mixing block_cost checks overhead net_work saved_pct equal_run_mean_pct".split())
    groups={arm:[r for label in cohorts for r in table(label+"_"+arm) if r["mode"]=="protected"] for arm in ("main","renew")}
    groups["both"]=groups["main"]+groups["renew"]
    for group,data in groups.items():
        for n in sides:
            rows=[r for r in data if not n or int(r["n"])==n]
            a=b=c=d=e=f=g=0
            discounts=[]
            for r in rows:
                l=int(r["n"])**3
                full,cost,st,mon,bl,ex=map(int,(r[j] for j in ("full","charged","stages","monitors","blocks","direct")))
                a+=full
                b+=ex*l
                c+=st*(2*(l+24)+256)
                d+=2*bl*(l+24)
                e+=mon*(7*(l+24)+256)
                f+=cost
                discounts.append(1.-cost/full)
            g=f-b-c-d-e
            assert g>0
            w.writerow([group,n or "all",len(rows),a,b,c,d,e,g,f,f"{100*(1-f/a):.5f}",f"{100*sum(discounts)/len(rows):.5f}"])

def merit():
    w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    w.writerow("group side jobs ordinary guarded extra saving_pct selected_cell_pct active positive_net worst_rms largest_bound smallest_spread_min median_spread_min min_above_01 median_above_01 max_above_01 median_true_01 min_above_05 median_above_05 max_above_05 median_true_05".split())
    for labels in [[cohorts[0]],[cohorts[1]],cohorts]:
        base=records([r for s in labels for r in table(s+"_main") if r["mode"]=="protected"])
        proof=records([r for s in labels for r in table(s+"_merit")])
        assert {k for k in base if k[0]>=32}==proof.keys()
        for k,r in proof.items():
            assert r["base"]==base[k]["charged"] and r["full"]==base[k]["full"]
            assert int(r["selected"])<=int(base[k]["accepted"])
        for side in [32,64,0]:
            keys=[k for k in base if not side or k[0]==side]
            a=sum(int(base[k]["full"]) for k in keys)
            b=sum(int(base[k]["charged"]) for k in keys)
            # A never-eligible mesh has no selected blocks and needs no diagnostic.
            c=sum(int(proof[k]["extra"]) for k in keys if k in proof)
            d=sum(int(proof[k]["selected"])*k[0]**3 for k in keys if k in proof)
            def series(j):
                return [float(proof[k][j]) if k in proof else 0. for k in keys]
            values=[max(series("rms")),max(series("uncertainty")),min(series("spread_min")),median(series("spread_min"))]
            for t in ("01","05"):
                g=series(f"above_{t}_min")
                values.extend([min(g),median(g),max(g),median(series(f"above_{t}_actual"))])
            w.writerow([labels[0] if len(labels)==1 else "both",side or "all",len(keys),a,b,c,f"{100*(1-(b+c)/a):.5f}",f"{100*d/a:.5f}",sum(x>0 for x in series("spread_min")),sum(x>0 for x in series("net_min")),*[f"{x:.10e}" for x in values]])

def outside():
    data=methods["cases"]("outside")
    assert len(data)==18
    print((E/"growth_summary.tsv").read_text().splitlines()[0])
    for name,sel in [("sparse",data[:]),("long",data[:]),("all",data)]:
        if name!="all":
            sel=[v for v in sel if (v["case"]<603)==(name=="sparse")]
        assert len(sel)==(18 if name=="all" else 9)
        for n in sides:
            methods["report"](name,sel,n,"T4")

def crossed():
    r=table("allot_crossover")
    w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    w.writerow("controller stages side jobs direct_equivalent charged saving_pct wins_vs_original rollbacks worst_error".split())
    original=records([row for row in r if row["variant"]=="old"])
    for a,b,t in [("3","3","old"),("3","4","degree"),("4","3","controller"),("4","4","locked")]:
        data=records([row for row in r if row["variant"]==t]) if t!="locked" else records([row for row in table("allot_main") if row["mode"]=="protected"])
        assert data.keys()==original.keys() and len(data)==30
        for n in sides:
            keys=[k for k in data if not n or k[0]==n]
            total=cost=wins=failed=0
            for k in keys:
                u=data[k]
                assert u["full"]==original[k]["full"]
                total+=int(u["full"])
                c=int(u.get("charged",u.get("cost")))
                cost+=c
                wins+=int(c<int(original[k]["cost"]))
                failed+=int(u.get("failed",u.get("fail")))
            w.writerow([a,b,n or "all",len(keys),total,cost,f"{100*(1-cost/total):.5f}",wins,failed,f'{max(float(data[k]["error"]) for k in keys):.10e}'])

if __name__=="__main__":
    {"joined":joined,"breakdown":breakdown,"merit":merit,"crossed":crossed,"outside":outside}[sys.argv[1]]()
