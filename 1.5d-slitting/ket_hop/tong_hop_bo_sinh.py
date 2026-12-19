"""Đọc ket_qua/bo_sinh/*.json, in bảng Z (trung vị, min, max theo seed) cho từng bộ sinh. python tong_hop_bo_sinh.py"""
import glob,json,os,collections,statistics as st
H=os.path.dirname(os.path.abspath(__file__)); G=['ffd_k','rand','tree','tree15','all']; T=collections.defaultdict(list)
for f in glob.glob(H+'/ket_qua/bo_sinh/*_s*.json'):
    if f.endswith('.sol.json'): continue
    r=json.load(open(f)); T[r['instance'],r['gen']].append(r)
print('| Instance | '+' | '.join(G)+' |\n|'+'---|'*(len(G)+1))
for n in "PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08 AS10 AS12".split():
    o=[]
    for g in G:
        R=T[n,g]; z=[r['Z'] for r in R if r['Z']]; f=lambda v:f'{v:,.0f}'.replace(',','.')
        o.append('–' if not z else f(z[0]) if len(z)==1 else f'{f(st.median(z))} [{f(min(z))}; {f(max(z))}] n={len(z)}/{len(R)}')
    print('|',n,'|',' | '.join(o),'|')
print('vi pham:',sum(r.get('vi_pham',0) for R in T.values() for r in R),'; so luot:',sum(map(len,T.values())))
