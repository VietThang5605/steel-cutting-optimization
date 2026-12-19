"""Sinh mẫu cắt theo bề rộng rồi chọn mẫu bằng một MILP nhỏ (Gurobi), cho bài toán xẻ cuộn của Sierra-Paradinas và cs. (2024).

  python chon_mau.py INSTANCE --gen tree|ffd|all --tl 120 --seed 1 --out ket_qua
Mỗi cột = (cuộn c, số dải mỗi đơn, chiều dài dùng x, số pass, line, tốc độ, dải thừa). Chi phí của cột là chính xác theo hàm mục tiêu
gốc; phần chung giữa các cuộn (u+, u-, Cmax) nằm trong MILP nhỏ. Vì chỉ dùng các cột đã sinh, nghiệm là khả thi cho bài gốc nhưng
cận dưới của MILP nhỏ KHÔNG phải cận dưới của bài gốc.
  gen=ffd : chỉ mẫu pha 1 (xếp theo bề rộng giảm dần)     gen=tree: thêm các nhánh bớt dần một loại dải rồi lấp lại (ý tưởng TREE)
  gen=all : liệt kê mọi mẫu, tối đa --cap mẫu mỗi cuộn (đối chứng: TREE có cần thiết không?)
Với mỗi cuộn, bộ sinh được gọi trên mọi tập con tối đa 3 đơn và trên toàn bộ các đơn tương thích."""
import argparse, itertools, json, os, sys, time
H=os.path.dirname(os.path.abspath(__file__)); B=os.path.join(H,'..','datasets')
sys.path[:0]=[H,os.path.join(H,'..','sp_milp')]
import sp_model as sm, indep_check as IC
from tree_h2 import patterns

def all_patterns(cap,w,d,limit):
    out=[]; n=len(w)
    def rec(k,res,x):
        if len(out)>=limit: return
        if k==n:
            if any(x): out.append(tuple(x))
            return
        for y in range(min(int((res+1e-9)//w[k]),d[k]),-1,-1): rec(k+1,res-y*w[k],x+[y])
    rec(0,cap,[]); return out

def variants(I,c,cnt,x):
    """Mọi cách thực hiện một mẫu: với mỗi line giữ tốc độ nhanh nhất ở số pass nhỏ nhất hợp lệ. -> (f1, line, speed, pass, y, t)"""
    W,L,D=I.W[c],I.L[c],I.D[c]; n=sum(cnt.values()); tot=sum(I.wo[o]*k for o,k in cnt.items()); full=abs(x-L)<1e-9
    if n==1 and abs(tot-W)<1e-6: y,slit=0.,False
    else:
        y=W-2*I.r-tot; slit=True
        if y<-1e-6: return []
        if y<1e-6:
            y=0.
            if n<2: return []
    ns=n+(y>0)
    if ns>I.J[c] or y>max(0,W-2*I.r-I.wlow[c])+1e-9: return []
    res={}
    for i in range(1,I.I[c]+1):
        if any(D*I.wo[o]*x/i>I.bobar[o]+1e-6 for o in cnt): continue
        z=D*y*x/i; f1=10*(I.B[c]-D*W*x)
        if y>0:
            if y>=I.a and z>=I.bmin: f1+=D*y*x
            elif y<=I.sbar[c]: f1+=4*D*y*x
            else: continue
        if not slit and full and i==1: return [(f1,None,None,1,y,0.)]
        sw=sum(D*I.wo[o]*x/i*k for o,k in cnt.items())+z; wm0=min(I.wo[o] for o in cnt)
        for (m,s,k,wm,t) in I.opts[c]:
            if ns>k-1 or i>I.phat[(c,m)] or x/i>I.lbar[(c,m)] or x/i<I.llow[c] or sw>I.bm[m] or wm0<wm or 0<y<wm: continue
            e=(f1,m,s,i,y,t+I.tbar*(i-1+(not full)))
            if m not in res or e[5]<res[m][5]: res[m]=e
    return list(res.values())

def columns(I,gen,cap,partial=True):
    cols=[]; seen=set()
    for c in I.C:
        Os=sorted(I.Oc[c],key=lambda o:-I.wo[o]); D,L=I.D[c],I.L[c]
        subs=[list(s) for k in (1,2,3) for s in itertools.combinations(Os,k)]
        if len(Os)>3: subs.append(Os)
        xs=[L]
        if partial and c not in I.Cstar:
            for o in Os:
                for tgt in (I.bo[o],I.bo[o]+I.uplus[o],I.bo[o]-I.uminus[o]):
                    for k in (1,2,3):
                        x=tgt/(D*I.wo[o]*k)
                        if I.Lmin[c]<=x<=I.Lmax[c]: xs.append(x)
        for x in xs:
            for S in (subs if gen!='all' else [Os]):
                w=[I.wo[o] for o in S]; d=[int((I.bo[o]+I.uplus[o]+1e-6)//(D*I.wo[o]*x)) for o in S]
                if not any(d): continue
                P=set(all_patterns(I.W[c]-2*I.r,w,d,cap)) if gen=='all' else patterns(I.W[c]-2*I.r,w,d,gen=='tree')
                for j in range(len(S)):
                    if d[j] and abs(w[j]-I.W[c])<1e-6: P.add(tuple(int(q==j) for q in range(len(S))))
                for p in P:
                    cnt={o:k for o,k in zip(S,p) if k}; key=(c,round(x,6),tuple(sorted(cnt.items())))
                    if not cnt or key in seen: continue
                    seen.add(key)
                    for v in variants(I,c,cnt,x): cols.append((c,cnt,x)+v)
    return cols

def choose(I,cols,tl,seed,threads,log):
    import gurobipy as gp
    g=gp.Model('chon_mau'); g.Params.OutputFlag=0; g.Params.LogFile=log; g.Params.TimeLimit=tl; g.Params.Seed=seed; g.Params.Threads=threads
    z=[g.addVar(vtype='B',obj=10*q[3]+q[8]) for q in cols]; C=g.addVar(obj=10.)
    up={o:g.addVar(ub=I.uplus[o],obj=30.) for o in I.O}
    um={o:g.addVar(ub=I.uminus[o] if o in I.Ostar else gp.GRB.INFINITY,obj=30. if o in I.Ostar else 0.) for o in I.O}
    by={}; so={o:[] for o in I.O}; lt={m:[] for m in I.M}
    for v,q in zip(z,cols):
        by.setdefault(q[0],[]).append(v)
        for o,k in q[1].items(): so[o].append((I.D[q[0]]*I.wo[o]*k*q[2],v))
        if q[4] is not None: lt[q[4]].append((q[8],v))
    for vs in by.values(): g.addConstr(gp.quicksum(vs)<=1)
    for o in I.O: g.addConstr(gp.quicksum(a*v for a,v in so[o])-up[o]+um[o]==I.bo[o])
    for m in I.M: g.addConstr(gp.quicksum(a*v for a,v in lt[m])<=C)
    g.optimize()
    if not g.SolCount: return None,g
    sol={}
    for v,q in zip(z,cols):
        if v.X>.5: sol[q[0]]=dict(line=q[4],speed=q[5],x=q[2],passes=q[6],leftover=q[7],strips=[o for o in I.O for _ in range(q[1].get(o,0))])
    return sol,g

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('names',nargs='+'); ap.add_argument('--gen',default='tree'); ap.add_argument('--tl',type=float,default=120)
    ap.add_argument('--seed',type=int,default=1); ap.add_argument('--threads',type=int,default=8); ap.add_argument('--cap',type=int,default=2000); ap.add_argument('--out',default=os.path.join(H,'ket_qua')); a=ap.parse_args()
    for n in a.names:
        I=sm.load_instance(f'{B}/{n}/{n}.dat'); t=time.time(); cols=columns(I,a.gen,a.cap); tg=time.time()-t
        base=f'{a.out}/{n}_{a.gen}_s{a.seed}'; sol,g=choose(I,cols,a.tl,a.seed,a.threads,base+'.log')
        r=dict(instance=n,gen=a.gen,seed=a.seed,tl=a.tl,threads=a.threads,columns=len(cols),t_gen=round(tg,1),t_mip=round(g.Runtime,1),status=g.Status,Z=None,gap_chon_mau=None)
        if sol:
            V,inf=IC.check(I,sol); r.update(Z=inf['Z'],Z_mip=g.ObjVal,gap_chon_mau=g.MIPGap,vi_pham=len(V),cuon=len(sol)); json.dump(sol,open(base+'.sol.json','w'))
        json.dump(r,open(base+'.json','w'),indent=1); print(json.dumps(r),flush=True)
