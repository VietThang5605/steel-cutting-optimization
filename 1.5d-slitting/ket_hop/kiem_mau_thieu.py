"""(1) Công thức suy diễn của I_c có khớp dữ liệu không. (2) Mẫu nào của nghiệm Zenodo không có trong tập cột TREE / liệt kê. Không gọi Gurobi."""
import math, collections
from chon_mau import *
import zen_sol as zs
N="PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08 AS10 AS12".split()
tot=ok=0; lech=collections.Counter(); vd=[]
for n in N:
    I=sm.load_instance(f'{B}/{n}/{n}.dat')
    for c in I.C:
        v=[1.]+[I.D[c]*I.wo[o]*I.L[c]/I.bobar[o] for o in I.Oc[c]]+[I.B[c]/I.bm[m] for m in I.Mc[c]]+[I.L[c]/I.lbar[(c,m)] for m in I.Mc[c] if (c,m) in I.lbar]
        f=max(math.ceil(q) for q in v); tot+=1; ok+=f==I.I[c]
        if f!=I.I[c]: lech[I.I[c]-f]+=1; vd.append((round(max(v),4),I.I[c]))
print('I_c khop',ok,'/',tot,'lech (du lieu - cong thuc):',dict(lech)); print('vi du (ti so lon nhat, I_c):',sorted(vd)[:8],sorted(vd)[-8:])
for n in N[:10]:
    D=f'{B}/{n}'; I=sm.load_instance(f'{D}/{n}.dat'); s=IC.from_zenodo(I,zs.load_zenodo(D,n)); K={}
    for g in ('tree','all'): K[g]=collections.defaultdict(list); [K[g][(q[0],tuple(sorted(q[1].items())))].append(q[2]) for q in columns(I,g,2000)]
    r=dict(cuon=len(s)); ex=[]
    for g in K:
        mau=x_=0; k4=0
        for c,q in s.items():
            p=(c,tuple(sorted(collections.Counter(q['strips']).items())))
            if p not in K[g]: mau+=1; k4+=len(p[1])>3; ex.append((g,)+p+(round(q['x']/I.L[c],3),round(q['leftover'],1)))
            elif min(abs(a-q['x']) for a in K[g][p])>1e-3*I.L[c]: x_+=1
        r[g]=f'thieu mau {mau} (>3 don: {k4}), co mau nhung thieu chieu dai {x_}'
    r['cat_mot_phan']=sum(q['x']<I.L[c]*(1-1e-6) for c,q in s.items()); print(n,r); [print('    ',e) for e in ex[:4]]
