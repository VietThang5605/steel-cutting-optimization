"""Thử nhanh: dùng ý tưởng TREE (pha 1 FFD + rẽ nhánh bớt 1 chi tiết rồi lấp) sinh mẫu cắt theo BỀ RỘNG cho bài 2.
Thanh = W_c - 2r, chi tiết = w_o, nhu cầu = số dải còn được phép giao. Mỗi cuộn dùng hết chiều dài."""
import sys, time, json, math, random
sys.dont_write_bytecode=True
import os; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'
sys.path.insert(0,R+'sp_milp')
import sp_model as sm, indep_check as IC
def patterns(cap, w, d, branch):
    n=len(w); out=set()
    def fill(x,res,js):
        for j in js:
            y=min(int((res+1e-9)//w[j]), d[j]-x[j])
            if y>0: x[j]+=y; res-=y*w[j]
        return res
    x=[0]*n; fill(x,cap,range(n)); out.add(tuple(x))
    if branch:
        for i in range(n):
            base=list(x)
            while base[i]>0:
                base[i]-=1
                y=[base[k] if k<=i else 0 for k in range(n)]
                res=cap-sum(a*b for a,b in zip(y,w))
                fill(y,res,range(i+1,n)); out.add(tuple(y))
    return out
def evalpat(I,c,cnt,x):
    """cnt: {o:n}. Trả (line,speed,passes,leftover,cost_f1,time) tốt nhất hoặc None"""
    W,L,D=I.W[c],I.L[c],I.D[c]; n=sum(cnt.values())
    if n==0: return None
    tot=sum(I.wo[o]*k for o,k in cnt.items()); full=abs(x-L)<1e-9
    if n==1 and abs(tot-W)<1e-6: y=0.; slit=False
    else:
        y=W-2*I.r-tot; slit=True
        if y<-1e-6: return None
        if y<1e-6: y=0.
        if y==0 and n<2: return None
    ns=n+(y>0)
    if ns>I.J[c]: return None
    best=None
    for i in range(1,I.I[c]+1):
        if any(D*I.wo[o]*x/i>I.bobar[o]+1e-6 for o in cnt): continue
        z=D*y*x/i; f1=0.
        if y>0:
            if y>W-2*I.r-I.wlow[c]+1e-9: continue
            if y>=I.a and z>=I.bmin: f1=D*y*x
            elif y<=I.sbar[c]: f1=4*D*y*x
            else: continue
        f1+=10*(I.B[c]-D*W*x)
        if not slit and full and i==1: 
            cand=(10*f1,None,None,1,y); 
            if best is None or cand<best: best=cand
            continue
        sw=sum(D*I.wo[o]*x/i*k for o,k in cnt.items())+z
        for (m,s,k,wm,t) in I.opts[c]:
            if ns>k-1 or i>I.phat[(c,m)] or x/i>I.lbar[(c,m)] or x/i<I.llow[c] or sw>I.bm[m]: continue
            if min(I.wo[o] for o in cnt)<wm or (0<y<wm): continue
            tt=t+I.tbar*(i-1+(not full)); cost=10*f1+tt*3.5
            cand=(cost,m,s,i,y)
            if best is None or cost<best[0]: best=cand
        if best: break
    return best
def solve(I,branch=True,noise=0.,rng=random):
    rem=dict(I.bo); sol={}; free=set(I.C); cache={}
    def opts(c,allowpart):
        Os=[o for o in I.Oc[c] if rem[o]>1e-6]
        if not Os: return None
        Os.sort(key=lambda o:-I.wo[o]); L,D=I.L[c],I.D[c]; best=None
        xs=[L]
        if allowpart and c not in I.Cstar:
            xs=[I.Lmin[c],I.Lmax[c]]+[rem[o]/(D*I.wo[o]*k) for o in Os for k in range(1,4)]
            xs=[x for x in xs if I.Lmin[c]<=x<=I.Lmax[c]]
        for x in xs:
            w=[I.wo[o] for o in Os]; d=[int((rem[o]+I.uplus[o]+1e-6)//(D*wi*x)) for o,wi in zip(Os,w)]
            P=set(patterns(I.W[c]-2*I.r,w,d,branch))
            for j in range(len(Os)):
                if d[j]>=1 and abs(w[j]-I.W[c])<1e-6: P.add(tuple(int(k==j) for k in range(len(Os))))
            for p in P:
                cnt={o:k for o,k in zip(Os,p) if k}
                e=evalpat(I,c,cnt,x)
                if not e: continue
                gain=0.;sv=0.
                for o,k in cnt.items():
                    q=D*I.wo[o]*k*x; sv+=q; gain+=abs(rem[o])-abs(rem[o]-q)
                sc=(e[0]-30*gain)/sv
                if best is None or sc<best[0]: best=(sc,cnt,x,e)
        return best
    part=False; cache={c:opts(c,False) for c in free}
    while True:
        need=[o for o in I.Ostar if rem[o]>I.uminus[o]+1e-6]
        b=None
        for c in free:
            e=cache[c]
            if not e: continue
            if e[0]>=0 and not any(o in need for o in e[1]): continue
            if need and part and not any(o in need for o in e[1]): continue
            s=e[0]*(1+noise*rng.uniform(-1,1)) if noise else e[0]
            if b is None or s<b[0]: b=(s,c)
        if b is None:
            if need and not part:
                part=True; cache={c:(opts(c,True) if any(o in need for o in I.Oc[c]) else None) for c in free}; continue
            break
        c=b[1]; _,cnt,x,e=cache[c]
        for o,k in cnt.items(): rem[o]-=I.D[c]*I.wo[o]*k*x
        sol[c]=dict(line=e[1],speed=e[2],x=x,passes=e[3],strips=[o for o in I.O for _ in range(cnt.get(o,0))],leftover=e[4])
        free.discard(c); T=set(cnt)
        for q in free:
            if T & set(I.Oc[q]): cache[q]=opts(q,part)
        if len(sol)>400: break
    return sol
def run(I,branch,budget):
    rng=random.Random(1); t=time.time(); best=None;k=0;feas=0
    while True:
        s=solve(I,branch,0. if k==0 else rng.choice([.05,.15,.3]),rng); V,inf=IC.check(I,s); k+=1
        key=(len(V),inf['Z']); feas+=not V
        if best is None or key<best[0]: best=(key,s,V,time.time()-t)
        if time.time()-t>budget: return best,k,feas
if __name__=='__main__':
    P=dict(PS02=1218442,PS04=981550,PS06=1502368,PS08=1860073,PS10=1857757,PS12=2344594,AS02=1866610,AS04=685284,AS06=1192436,AS08=1346256)
    B=float(sys.argv[1]); out={}
    for n in sys.argv[2:]:
        I=sm.load_instance(f'{R}datasets/{n}/{n}.dat')
        for br in (False,True):
            (key,s,V,tb),k,f=run(I,br,B)
            print(n,'TREE' if br else 'FFD ','vi phạm',key[0],'Z %.0f'%key[1],'cuộn',len(s),'| so bài',('%+.1f%%'%(100*(key[1]/P[n]-1)) if n in P else '-'),'| lượt',k,'khả thi',f,'| %.1fs'%tb,[v[0]+':'+str(v[2]) for v in V[:2]],flush=True)
            if br: json.dump(s,open(f'sol_{n}.json','w'))
