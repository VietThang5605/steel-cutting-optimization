"""So sánh cùng tổng ngân sách thời gian: (A) Gurobi giải MILP gốc, không điểm khởi đầu; (B) chon_mau.py rồi MILP gốc với MIP start.
  python khoi_dau.py INSTANCE SEED TONG_GIAY GIAY_CHON_MAU GEN     (GIAY_CHON_MAU = 0: chạy A)
Ngân sách B: MILP gốc được TONG - (thời gian sinh cột + chọn mẫu). Không tính thời gian dựng mô hình ở cả A và B."""
import sys,os,json,time
import numpy as np
from chon_mau import *
from so_bo_sinh import cot   # KD_OUT đặt thì dùng bộ sinh của so_bo_sinh.py (tree15, ...)
def fixes(I,X,s):
    fix={}
    for c in I.C:
        q=s.get(c); S=[]; ns=0; lo=full=False
        if q:
            st=sorted(q['strips'],key=lambda o:I.order_rank[o]); lo=q['leftover']>0; full=abs(q['x']-I.L[c])<1e-9*I.L[c]
            pos=[1]+list(range(3 if lo else 2,200)); S=list(zip(st,pos)); ns=len(st)+lo
        T=set(S); used=set(o for o,_ in S)
        for j in range(1,I.J[c]+1): fix[X['alpha',c,j]]=int(j<=ns)
        fix[X['gP',c]]=int(bool(q) and not full); fix[X['gT',c]]=int(bool(q) and full)
        for i in range(1,I.I[c]+1): fix[X['delta',c,i]]=int(bool(q) and i==q['passes'])
        fix[X['lam',c]]=int(bool(q) and q['line'] is not None); fix[X['tau',c]]=int(lo)
        z=I.D[c]*q['leftover']*q['x']/q['passes'] if q else 0
        fix[X['theta',c]]=int(lo and q['leftover']>=I.a and z>=I.bmin)
        for (a,b,k,w,t) in I.opts[c]: fix[X['rho',c,a,b]]=int(bool(q) and (q['line'],q['speed'])==(a,b))
        for o in I.Oc[c]:
            fix[X['phi',o,c]]=int(o in used)
            for j in range(1,I.J[c]+1): fix[X['mu',o,c,j]]=int((o,j) in T)
    return fix
n,seed,TL,T1,gen=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5]
I=sm.load_instance(f'{B}/{n}/{n}.dat'); m,X=sm.build_model(I,symmetry=True); out=os.path.join(H,'ket_qua',os.environ.get('KD_OUT','khoi_dau')); os.makedirs(out,exist_ok=True)
tag=f"{n}_{'B_'+gen if T1 else 'A'}_T{int(TL)}_s{seed}"; r=dict(instance=n,cach='B' if T1 else 'A',gen=gen if T1 else None,seed=seed,tong=TL,threads=8)
rest=TL; x0=None
if T1:
    t=time.time(); cols=cot(I,gen,seed) if os.environ.get('KD_OUT') else columns(I,gen,2000); s,g=choose(I,cols,T1,seed,8,f'{out}/{tag}.chonmau.log'); el=time.time()-t; rest=TL-el
    if s is None: sys.exit('KQ chon mau khong co nghiem '+tag)
    V,inf=IC.check(I,s); g0,x0,_=sm.fixed_lp_gurobi(m,fixes(I,X,s),threads=8)
    r.update(t_heuristic=round(el,1),Z_heuristic=inf['Z'],vi_pham_heuristic=len(V),Z_LP_co_dinh=g0.ObjVal,noi_LP=sum(v.X for v in g0.getVars()[len(m.key):]))
g,xs=sm.to_gurobi(m,threads=8,time_limit=rest,gap=1e-4,log=f'{out}/{tag}.log'); g.Params.Seed=seed; g.Params.OutputFlag=1
if x0:
    for a,b in zip(xs,x0): a.Start=b.X
g.optimize(); r.update(status=g.Status,bound=g.ObjBound,runtime=g.Runtime,Z=None)
if g.SolCount:
    v=np.array([x.X for x in xs]); V,inf=IC.check(I,IC.from_model(I,X,v)); r.update(Z=g.ObjVal,gap=g.MIPGap,vi_pham=len(V),Z_kiem_tra=inf['Z']); np.save(f'{out}/{tag}.npy',v)
json.dump(r,open(f'{out}/{tag}.json','w'),indent=1); print('KQ',json.dumps(r),flush=True)
