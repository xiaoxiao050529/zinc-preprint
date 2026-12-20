import csv,json,numpy as np
from pathlib import Path
def read(f):return list(csv.DictReader(open(f,encoding='utf-8-sig')))
def data(k):return read(next(Path('data').glob(k+'*.csv')))
def ranks(x):
 u,ix,c=np.unique(x,return_inverse=True,return_counts=True)
 return (np.cumsum(c)-(c+1)/2)[ix]
def norm(x):
 x=x-x.mean()
 return x/np.linalg.norm(x)
fs=json.load(open('metadata.json',encoding='utf8'))['features']
m={a['cohort']:a for a in json.load(open('analysis/model_results.json',encoding='utf8')) if a['recommended']}
t={r['ID']:r for r in data('Data5e')}
a=data('Data6a')
assert len(t)==len(a)==25 and set(t)=={r['ID'] for r in a}
y=norm(ranks([float(r['code_max_yield_pct']) for r in a]))
X=np.column_stack([norm(ranks([float(t[r['ID']][k]) for r in a])) for k,_ in fs])
rho=y@X
rng=np.random.default_rng(20261218)
counts=np.zeros(18)
for j in range(100):
 yp=rng.permuted(np.tile(y,(1000,1)),axis=1)
 counts+=(abs(yp@X)>=abs(rho)-1e-12).sum(axis=0)
p=(counts+1)/100001
ix=p.argsort()
q=np.minimum.accumulate((p[ix]*18/np.arange(1,19))[::-1])[::-1][ix.argsort()].clip(max=1)
out=[]
for i,(k,name) in enumerate(fs):
 n=52 if i<5 else 103
 train=read('analysis/jstar030/train_%d.csv'%n)
 pairs=[(float(r[k]),int(r['Activity'])) for r in train if r[k]]
 rpb=np.corrcoef(np.array(pairs).T)[0,1]
 w=next(f['weight'] for f in m[n]['features'] if f['id']==k)
 out.append([name,k,n,len(pairs),rpb,m[n]['weight_kind'],w,rho[i],p[i],q[i]])
assert np.isfinite(rho).all() and abs(sum(r[6] for r in out[5:])-1)<1e-8
with open('data/Data6i_S21_associations.csv','w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['Descriptor','ID','Training set size','Complete pairs','Training rpb','Weight type','Weight','Test rho','P','BH adjusted P']);w.writerows(out)
for r in sorted(out,key=lambda r:r[-2])[:3]:print(r[0],r[-3:])
print(set(r[3] for r in out),sum(q<.05))
