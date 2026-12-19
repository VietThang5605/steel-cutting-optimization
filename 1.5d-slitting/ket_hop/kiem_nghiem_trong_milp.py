"""Cố định mọi quyết định rời rạc của nghiệm kết hợp vào MILP gốc (1)-(68), giải LP: khả thi không cần nới thì nghiệm thỏa toàn bộ ràng buộc."""
import json,re
from chon_mau import *
src=open(os.path.join(H,'khoi_dau.py')).read(); exec(src[src.index('def fixes'):src.index('n,seed,TL')])
for n in "PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08 AS10 AS12".split():
    I=sm.load_instance(f'{B}/{n}/{n}.dat'); m,X=sm.build_model(I,symmetry=True)
    for g in ('tree15',):
        s=json.load(open(f'{H}/ket_qua/bo_sinh/{n}_{g}_s1.sol.json')); V,inf=IC.check(I,s)
        g0,x0,_=sm.fixed_lp_gurobi(m,fixes(I,X,s),threads=4); print('KQ',n,g,'vi pham',len(V),'Z kiem tra',round(inf['Z'],2),'Z trong MILP',round(g0.ObjVal,2),'noi',sum(v.X for v in g0.getVars()[len(m.key):]),flush=True)
