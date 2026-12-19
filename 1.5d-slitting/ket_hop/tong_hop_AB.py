"""Đọc ket_qua/khoi_dau_tree15/*.json, in bảng A/B 300 giây. Z lấy từ bộ kiểm tra độc lập. python tong_hop_AB.py"""
import glob,json,os,statistics as st
H=os.path.dirname(os.path.abspath(__file__)); R={}
for p in glob.glob(H+'/ket_qua/khoi_dau_tree15/*.json'):
    d=json.load(open(p)); R[d['instance'],d['cach'],d['seed']]=d
f=lambda v:f'{v:,.0f}'.replace(',','.')
p=lambda v:f'{v:.1f}'.replace('.',',')
print('| Instance | seed | A: Z | A: cận dưới | A: gap % | B: điểm đầu | B: Z | B: cận dưới | B: gap % | B so với A % |\n|'+'---|'*10)
for n in 'PS10 AS06 AS08 AS10 AS12'.split():
    for s in 1,2,3:
        a,b=R[n,'A',s],R[n,'B',s]; za,zb=a['Z_kiem_tra'],b['Z_kiem_tra']; g=lambda d:100*(1-d['bound']/d['Z_kiem_tra'])
        print('|',' | '.join([n,str(s),f(za),f(a['bound']),p(g(a)),f(b['Z_heuristic']),f(zb),f(b['bound']),p(g(b)),p(100*(zb/za-1))]),'|')
print('\nSố lượt:',len(R),'; vi phạm:',sum(d['vi_pham']+d.get('vi_pham_heuristic',0) for d in R.values()))
