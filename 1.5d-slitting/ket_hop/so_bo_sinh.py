"""So sánh các bộ sinh mẫu trong cùng một khung chọn mẫu (choose() của chon_mau.py). Không sửa chon_mau.py.
  ffd_k  : FFD trên mọi tập con <=3 đơn và toàn bộ đơn + mẫu một đơn với mọi số dải (không rẽ nhánh phối ghép)
  tree   : như chon_mau.py gen=tree (rẽ nhánh một tầng)
  tree15 : tree có giới hạn số dao trong bước lấp (số dải <= k-1, hoặc k-2 khi còn dải thừa) + mẫu dừng sớm (tiền tố trước khi lấp)
  rand   : với mỗi (cuộn, chiều dài) rút đều từ tập hợp lệ của all, số mẫu bằng tree15; luôn gồm cuộn giao nguyên
  all    : liệt kê, tối đa 2000 mẫu cho mỗi (cuộn, chiều dài)
Mọi bộ sinh dùng chung lưới chiều dài, có thêm Lmin và Lmax. Với mỗi line giữ cách có chi phí riêng 10*f1 + t nhỏ nhất.
  python so_bo_sinh.py phu                                : độ phủ mẫu Zenodo, số cột (không gọi Gurobi)
  python so_bo_sinh.py chay GEN SEED GIAY INSTANCE...     : chọn mẫu, ghi ket_qua/bo_sinh/"""
import sys, random, collections
import chon_mau as cm
from chon_mau import *
from tree_h2 import patterns as goc

def tree15(cap,w,d,lims):
    n=len(w); out=set()
    for N in lims:
        def fill(x,res,js):
            for j in js:
                y=min(int((res+1e-9)//w[j]),d[j]-x[j],N-sum(x))
                if y>0: x[j]+=y; res-=y*w[j]
        x=[0]*n; fill(x,cap,range(n)); out.add(tuple(x))
        for i in range(n):
            for k in range(x[i]-1,-1,-1):
                y=[x[q] if q<i else (k if q==i else 0) for q in range(n)]; out.add(tuple(y))
                fill(y,cap-sum(a*b for a,b in zip(y,w)),range(i+1,n)); out.add(tuple(y))
    return {p for p in out if any(p)}

def bien_the(I,c,cnt,x):
    """Như cm.variants, nhưng với mỗi line giữ cách có 10*f1 + t nhỏ nhất thay vì t nhỏ nhất."""
    tot={}; goc_I=I.I[c]; hat=None
    best={}
    for i in range(1,goc_I+1):
        I.I[c]=i; lo=None
        try: V=cm.variants(I,c,cnt,x) if i==1 else _mot_pass(I,c,cnt,x,i)
        finally: I.I[c]=goc_I
        for v in V:
            if v[1] is None: return [v]
            if v[1] not in best or 10*v[0]+v[5]<10*best[v[1]][0]+best[v[1]][5]: best[v[1]]=v
    return list(best.values())
def _mot_pass(I,c,cnt,x,i):
    """Chỉ xét đúng i pass: cấm các pass nhỏ hơn bằng cách gọi variants trên bản có bobar không đổi rồi lọc."""
    W,L,D=I.W[c],I.L[c],I.D[c]; n=sum(cnt.values()); tot=sum(I.wo[o]*k for o,k in cnt.items()); full=abs(x-L)<1e-9
    y=0. if (n==1 and abs(tot-W)<1e-6) else W-2*I.r-tot
    if y<-1e-6 or (abs(y)<1e-6 and n<2 and abs(tot-W)>1e-6): return []
    y=0. if y<1e-6 else y; ns=n+(y>0)
    if ns>I.J[c] or y>max(0,W-2*I.r-I.wlow[c])+1e-9 or any(D*I.wo[o]*x/i>I.bobar[o]+1e-6 for o in cnt): return []
    z=D*y*x/i; f1=10*(I.B[c]-D*W*x)
    if y>0:
        if y>=I.a and z>=I.bmin: f1+=D*y*x
        elif y<=I.sbar[c]: f1+=4*D*y*x
        else: return []
    sw=sum(D*I.wo[o]*x/i*k for o,k in cnt.items())+z; wm0=min(I.wo[o] for o in cnt)
    return [(f1,m,s,i,y,t+I.tbar*(i-1+(not full))) for (m,s,k,wm,t) in I.opts[c]
            if not(ns>k-1 or i>I.phat[(c,m)] or x/i>I.lbar[(c,m)] or x/i<I.llow[c] or sw>I.bm[m] or wm0<wm or 0<y<wm)]

def cot(I,gen,seed=1,cap=2000):
    rng=random.Random(seed); cols=[]
    for c in I.C:
        Os=sorted(I.Oc[c],key=lambda o:-I.wo[o]); D,L=I.D[c],I.L[c]; C0=I.W[c]-2*I.r
        subs=[list(s) for k in (1,2,3) for s in itertools.combinations(Os,k)]+([Os] if len(Os)>3 else [])
        lims=sorted({k-1 for (_,_,k,_,_) in I.opts[c]}|{k-2 for (_,_,k,_,_) in I.opts[c]}|{I.J[c],I.J[c]-1}); lims=[q for q in lims if q>=1]
        xs={round(L,9):L}
        if c not in I.Cstar:
            for x in [I.Lmin[c],I.Lmax[c]]+[t/(D*I.wo[o]*k) for o in Os for t in (I.bo[o],I.bo[o]+I.uplus[o],I.bo[o]-I.uminus[o]) for k in (1,2,3)]:
                if I.Lmin[c]<=x<=I.Lmax[c]: xs[round(x,6)]=x
        for x in xs.values():
            dm={o:int((I.bo[o]+I.uplus[o]+1e-6)//(D*I.wo[o]*x)) for o in Os}
            def mau(g):
                P=set()
                for S in ([Os] if g=='all' else subs):
                    w=[I.wo[o] for o in S]; d=[dm[o] for o in S]
                    if not any(d): continue
                    if g=='all': R=all_patterns(C0,w,d,cap)
                    elif g=='tree15': R=tree15(C0,w,d,lims)
                    else:
                        R=set(goc(C0,w,d,g=='tree'))
                        if g=='ffd_k' and len(S)==1: R|={(k,) for k in range(1,min(d[0],int((C0+1e-9)//w[0]))+1)}
                    P|={tuple(sorted((o,k) for o,k in zip(S,p) if k)) for p in R if any(p)}
                return P|{((o,1),) for o in Os if dm[o] and abs(I.wo[o]-I.W[c])<1e-6}
            def them(P):
                r=[]
                for p in sorted(P):
                    cnt=dict(p); V=bien_the(I,c,cnt,x)
                    if V: r.append([(c,cnt,x)+v for v in V])
                return r
            if gen!='rand': R=them(mau(gen))
            else:
                can=len(them(mau('tree15'))); T=them(mau('all'))
                ng=[r for r in T if sum(r[0][1].values())==1 and abs(I.wo[next(iter(r[0][1]))]-I.W[c])<1e-6]   # cuộn giao nguyên: mọi bộ sinh đều có
                con=[r for r in T if not any(r is q for q in ng)]; m=max(0,can-len(ng)); R=ng+(con if len(con)<=m else rng.sample(con,m))
            for r in R: cols+=r
    return cols

if __name__=='__main__':
    G=('ffd_k','tree','tree15','rand','all')
    if sys.argv[1]=='phu':
        import zen_sol as zs
        T=collections.Counter(); print('instance | mau | '+' | '.join(g+' phu/cot' for g in G))
        for n in "PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08".split():
            D=f'{B}/{n}'; I=sm.load_instance(f'{D}/{n}.dat'); s=IC.from_zenodo(I,zs.load_zenodo(D,n)); Z=[(c,tuple(sorted(collections.Counter(q['strips']).items())),q['x']) for c,q in s.items()]; r=[]
            for g in G:
                X=cot(I,g); K=collections.defaultdict(list); [K[(q[0],tuple(sorted(q[1].items())))].append(q[2]) for q in X]
                h=sum(any(abs(a-x)<=1e-3*I.L[c] for a in K.get((c,p),[])) for c,p,x in Z); r.append(f'{h}/{len(X)}'); T[g]+=h; T[g+'_cot']+=len(X)
            T['mau']+=len(Z); print(n,'|',len(Z),'|',' | '.join(r),flush=True)
        print(dict(T))
    else:
        gen,seed,tl=sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); out=os.path.join(H,'ket_qua','bo_sinh'); os.makedirs(out,exist_ok=True)
        for n in sys.argv[5:]:
            I=sm.load_instance(f'{B}/{n}/{n}.dat'); t=time.time(); X=cot(I,gen,seed); tg=time.time()-t; base=f'{out}/{n}_{gen}_s{seed}'; sol,g=choose(I,X,tl,seed,8,base+'.log')
            r=dict(instance=n,gen=gen,seed=seed,tl=tl,columns=len(X),t_gen=round(tg,1),t_mip=round(g.Runtime,1),status=g.Status,Z=None,gap_chon_mau=None)
            if sol: V,inf=IC.check(I,sol); r.update(Z=inf['Z'],gap_chon_mau=g.MIPGap,vi_pham=len(V),cuon=len(sol)); json.dump(sol,open(base+'.sol.json','w'))
            json.dump(r,open(base+'.json','w'),indent=1); print('KQ',json.dumps(r),flush=True)
