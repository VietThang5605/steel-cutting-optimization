"""Bộ sinh mẫu 'tree_du': chạy pha 1 + rẽ nhánh kiểu TREE trên nhiều mức sức chứa, mỗi mức chừa trước một phần dư.
Mức chừa: 0, a (ngưỡng nhập kho lại), và k*w_o (k = 1..K, o trong tập con): tức bỏ bớt k dải rồi xếp lại phần còn lại.
So với 'tree': thêm được các mẫu cố ý để lại dải thừa. Chỉ là bộ sinh; phần chọn mẫu dùng lại chon_mau.py (không sửa file đó).
  python sinh_mau_du.py phu        : đo độ phủ mẫu Zenodo và số cột (không gọi Gurobi)"""
import sys, collections
import chon_mau as cm
from chon_mau import *
_goc=cm.patterns; A=[0.]; K=[3]
def patterns_du(cap,w,d,branch):
    P=set(); muc={0.,A[0]}|{k*x for x in w for k in range(1,K[0]+1)}
    for r in muc:
        if cap-r>=min(w)-1e-9: P|=_goc(cap-r,w,d,branch)
    return {p for p in P if any(p)}
def columns_du(I,k=3,cap=2000):
    A[0]=I.a; K[0]=k; cm.patterns=patterns_du
    try: return cm.columns(I,'tree',cap)
    finally: cm.patterns=_goc
if __name__=='__main__' and sys.argv[1:]==['phu']:
    import zen_sol as zs
    print('instance | mau Zenodo | phu & so cot: tree | du K=0 | K=3 | K=8 | all(cap 2000)'); T=collections.Counter()
    for n in "PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08".split():
        D=f'{B}/{n}'; I=sm.load_instance(f'{D}/{n}.dat'); s=IC.from_zenodo(I,zs.load_zenodo(D,n))
        Z={(c,tuple(sorted(collections.Counter(q['strips']).items()))) for c,q in s.items()}; r=[]
        for g,f in (('tree',lambda:cm.columns(I,'tree',2000)),('K0',lambda:columns_du(I,0)),('K3',lambda:columns_du(I,3)),('K8',lambda:columns_du(I,8)),('all',lambda:cm.columns(I,'all',2000))):
            C=f(); h=len(Z&{(q[0],tuple(sorted(q[1].items()))) for q in C}); r.append(f'{h} / {len(C)}'); T[g]+=h; T[g+'_cot']+=len(C)
        T['mau']+=len(Z); print(n,'|',len(Z),'|',' | '.join(r),flush=True)
    print(dict(T))
