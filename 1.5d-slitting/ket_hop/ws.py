import sys,json,time; sys.dont_write_bytecode=True
import os; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path.insert(0,R+'sp_milp')
import numpy as np, sp_model as sm, indep_check as IC
n='AS12'; I=sm.load_instance(f'{R}datasets/{n}/{n}.dat'); s=json.load(open(f'sol_{n}.json'))
V,inf=IC.check(I,s); print('checker',len(V),inf['Z'])
m,X=sm.build_model(I,symmetry=True); fix={}
for c in I.C:
    q=s.get(c); ns=0; S=[]
    if q:
        st=sorted(q['strips'],key=lambda o:I.order_rank[o]); lo=q['leftover']>0
        pos=[1]+list(range(3 if lo else 2,99)); S=[(o,pos[k]) for k,o in enumerate(st)]; ns=len(st)+lo
        full=abs(q['x']-I.L[c])<1e-6
    for j in range(1,I.J[c]+1): fix[X['alpha',c,j]]=int(j<=ns)
    fix[X['gP',c]]=int(bool(q) and not full); fix[X['gT',c]]=int(bool(q) and full)
    for i in range(1,I.I[c]+1): fix[X['delta',c,i]]=int(bool(q) and i==q['passes'])
    fix[X['lam',c]]=int(bool(q) and q['line'] is not None); fix[X['tau',c]]=int(bool(q) and lo)
    z=I.D[c]*q['leftover']*q['x']/q['passes'] if q else 0
    fix[X['theta',c]]=int(bool(q) and lo and q['leftover']>=I.a and z>=I.bmin)
    for (a,b,k,w,t) in I.opts[c]: fix[X['rho',c,a,b]]=int(bool(q) and (q['line'],q['speed'])==(a,b))
    for o in I.Oc[c]:
        fix[X['phi',o,c]]=int(any(o==u for u,_ in S))
        for j in range(1,I.J[c]+1): fix[X['mu',o,c,j]]=int((o,j) in S)
g0,x0,_=sm.fixed_lp_gurobi(m,fix); print('LP co dinh: status',g0.Status,'Z',g0.ObjVal,'noi',sum(v.X for v in g0.getVars()[len(m.key):]),flush=True)
g,xs=sm.to_gurobi(m,threads=0,time_limit=300,gap=1e-4,log='AS12_ws.log')
for a,b in zip(xs,x0): a.Start=b.X
g.optimize(); print('KQ',g.Status,g.ObjVal,g.ObjBound,g.MIPGap,g.Runtime)
v=np.array([x.X for x in xs]); V,inf=IC.check(I,IC.from_model(I,X,v)); print('checker',len(V),inf['Z'])
