import json, sys, statistics as st
R=[json.loads(l) for l in open(sys.argv[1])]
PAPER = {1:(20.99,799.56,38.1),2:(107.82,2302.19,276.57),3:(59.87,851.16,34.8),4:(277.13,3398.03,413.35),5:(140.73,859.94,24.45),
 6:(651.67,5232.73,513.59),7:(298.98,727.03,42.66),8:(1394.23,3773,528.87),9:(1194.02,709.71,289.26),10:(5628.47,862.02,1281.6)}
GAPP = {1:(0.23,301.95,37.59),2:(1.68,1748.09,276.27),3:(0.31,382.13,34.69),4:(2.82,2857.63,413.35),5:(0.24,294.21,24.37),
 6:(4.37,4577.59,513.51),7:(0.14,161.09,42.66),8:(3.23,3327.42,528.53),9:(0.35,413.78,289.26),10:(1.37,581.53,1281.6)}
m = lambda v: sum(v)/len(v)
def gaps(rs, v, left, loss):
    return (m([abs(r["LB"]-r[v]["bars"]) for r in rs]), m([abs(r["B_left"]-r[v][left]) for r in rs]), m([abs(r["B_loss"]-r[v][loss]) for r in rs]))
rows=[]; tot={}
print("nhom n | bai: thanh/left/loss | goc tai lap | goc that (left/loss) | sua: thanh/left/loss | #inst ghi lech | #inst chon pattern loi | #thanh loi | thanh doi(-/+) | dat LB goc->sua | GAP goc tai lap | GAP sua | valid")
for g in range(1,11):
    rs=[r for r in R if r["group"]==g]; n=len(rs)
    if not n: continue
    o=lambda k: m([r["orig"][k] for r in rs]); f=lambda k: m([r["fix"][k] for r in rs])
    mis=sum(1 for r in rs if r["orig"]["bars_misrecorded"]>0)
    chos=sum(1 for r in rs if r["orig"]["bars_defect_chosen"]>0)
    nb=sum(r["orig"]["bars_defect_chosen"] for r in rs); totbars=sum(r["orig"]["bars"] for r in rs)
    dec=sum(1 for r in rs if r["fix"]["bars"]<r["orig"]["bars"]); inc=sum(1 for r in rs if r["fix"]["bars"]>r["orig"]["bars"])
    lbo=sum(1 for r in rs if r["orig"]["bars"]==r["LB"]); lbf=sum(1 for r in rs if r["fix"]["bars"]==r["LB"])
    go=gaps(rs,"orig","left_rep","loss_rep"); gt=gaps(rs,"orig","left_true","loss_true"); gf=gaps(rs,"fix","left_rep","loss_rep")
    valid=all(r["orig"]["valid"] and r["fix"]["valid"] for r in rs)
    fixcons=all(r["fix"]["bars_misrecorded"]==0 for r in rs)
    rec=dict(group=g,n=n,paper=PAPER[g],orig=(o("bars"),o("left_rep"),o("loss_rep")),orig_true=(o("left_true"),o("loss_true")),
             fix=(f("bars"),f("left_rep"),f("loss_rep")),inst_misrec=mis,inst_chosen=chos,bars_defect=nb,total_bars=totbars,
             dec=dec,inc=inc,lb_orig=lbo,lb_fix=lbf,gap_paper=GAPP[g],gap_orig=go,gap_orig_true=gt,gap_fix=gf,valid=valid,fix_consistent=fixcons,
             ow_events=sum(r["orig"]["overwrite_events"] for r in rs),
             bars_diff_sum=sum(r["fix"]["bars"]-r["orig"]["bars"] for r in rs),
             time_orig=o("time_s"), time_fix=f("time_s"))
    rows.append(rec)
    print(g,n,"|",PAPER[g],"|",tuple(round(x,2) for x in rec["orig"]),"|",tuple(round(x,2) for x in rec["orig_true"]),"|",tuple(round(x,2) for x in rec["fix"]),"|",mis,"|",chos,"|",f"{nb}/{totbars}","|",f"-{dec}/+{inc}","|",f"{lbo}->{lbf}","|",tuple(round(x,2) for x in go),"|",tuple(round(x,2) for x in gf),"|",valid,fixcons)
json.dump(rows,open(sys.argv[2],"w"),indent=1)
A=R
print("TONG: inst", len(A), "| ghi lech", sum(1 for r in A if r["orig"]["bars_misrecorded"]>0), "| chon pattern loi", sum(1 for r in A if r["orig"]["bars_defect_chosen"]>0),
      "| thanh loi", sum(r["orig"]["bars_defect_chosen"] for r in A), "/", sum(r["orig"]["bars"] for r in A),
      "| so thanh doi", sum(1 for r in A if r["fix"]["bars"]!=r["orig"]["bars"]), "giam", sum(1 for r in A if r["fix"]["bars"]<r["orig"]["bars"]), "tang", sum(1 for r in A if r["fix"]["bars"]>r["orig"]["bars"]),
      "| tong chenh thanh", sum(r["fix"]["bars"]-r["orig"]["bars"] for r in A),
      "| LB", sum(1 for r in A if r["orig"]["bars"]==r["LB"]), "->", sum(1 for r in A if r["fix"]["bars"]==r["LB"]),
      "| left that - ghi (tong)", sum(r["orig"]["left_true"]-r["orig"]["left_rep"] for r in A), "| loss ghi - that", sum(r["orig"]["loss_rep"]-r["orig"]["loss_true"] for r in A),
      "| events", sum(r["orig"]["overwrite_events"] for r in A))
# chi tiết các instance đổi số thanh
ch=[(r["group"],r["k"],r["orig"]["bars"],r["fix"]["bars"],r["LB"]) for r in A if r["fix"]["bars"]!=r["orig"]["bars"]]
from collections import Counter
print("phan bo chenh lech thanh (sua-goc):", sorted(Counter(b-a for _,_,a,b,_ in ch).items()))
# trong các instance có pattern lỗi được chọn: số thanh đổi thế nào
aff=[r for r in A if r["orig"]["bars_defect_chosen"]>0]
print("trong inst co pattern loi duoc chon:", len(aff), "giam", sum(1 for r in aff if r["fix"]["bars"]<r["orig"]["bars"]), "tang", sum(1 for r in aff if r["fix"]["bars"]>r["orig"]["bars"]), "bang", sum(1 for r in aff if r["fix"]["bars"]==r["orig"]["bars"]))
na=[r for r in A if r["orig"]["bars_defect_chosen"]==0]
print("inst khong co pattern loi:", len(na), "doi so thanh", sum(1 for r in na if r["fix"]["bars"]!=r["orig"]["bars"]))
