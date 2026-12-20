from pathlib import Path
import numpy as np, csv
def rows(s):
 return list(csv.DictReader(next(Path('data').glob(s+'*.csv')).open(encoding='utf-8-sig')))
panel=rows('Panel128')
feat=rows('Data5b')
meta=rows('Data6i')
labels=[r['Activity'] for r in panel]
print(set(labels))
assert [x['ID'] for x in panel]==[x['ID'] for x in feat]
y=np.array([float(v.lower() in ('positive','active')) for v in labels])
X=np.array([[float(x[z['ID']]) for z in meta] for x in feat])
groups=[slice(0,52),slice(52,103),slice(103,128)]
assert [y[i].sum() for i in groups]==[14,37,8]
raw=np.corrcoef(np.column_stack([y,X]).T)[0,1:]
for g in groups:
 X[g]-=X[g].mean(0)
 y[g]-=y[g].mean()
X/=np.linalg.norm(X,axis=0)
y/=np.linalg.norm(y)
r=y@X
random=np.random.default_rng(98132)
count=np.zeros(len(r))
for i in range(100):
 perm=np.hstack([random.permuted(np.tile(y[g],(1000,1)),axis=1) for g in groups])
 count+=(np.abs(perm@X)>=np.abs(r)-1e-12).sum(0)
p=(1+count)/100001
order=p.argsort()
q=np.zeros(len(p))
q[order]=np.minimum.accumulate((len(p)*p[order]/np.arange(1,len(p)+1))[::-1])[::-1].clip(max=1)
with open('data/Pooled128.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f)
 w.writerow(['Descriptor','ID','Training set size','Training rpb','Weight type','Weight','Total n','Pooled r','Within-set r','Permutation P','BH adjusted P'])
 for j,z in enumerate(meta):
  w.writerow([z[a] for a in ['Descriptor','ID','Training set size','Training rpb','Weight type','Weight']]+[128,raw[j],r[j],p[j],q[j]])
  print(z['Descriptor'],round(r[j],3),round(q[j],5))
