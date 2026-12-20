from pathlib import Path
import csv,collections
from pypdf import PdfReader
p=PdfReader('analysis/B_map.pdf').pages[0]
colors=[]
for a,k in p.get_contents().operations:
 if k==b'rg': color=''.join('%02x'%round(float(x)*255) for x in a)
 if k==b'm': pts=[a]
 if k==b'l': pts.append(a)
 if k==b'B' and len(pts)==4: colors.append(color)
palette=['a5d2c7 82bcb0 92c6bf c5e0d4 b8d8d0','edce92 e6bd72','d6dbe3','d8cbbf','c6b1d5','9fb7d7','dfaaa6','b0c49a','dcb2cb']
labels=['EC 3','EC 4','No EC','Mixed','EC 5','EC 1','EC 2','EC 6','EC 7']
groups={col:lab for lab,cols in zip(labels,palette) for col in cols.split()}
lib=list(csv.DictReader(open('data/Data1e_Library_2660.csv',encoding='utf-8-sig')))
d=collections.defaultdict(list)
for r in lib:d[r['Panel C cluster']].append(r)
assert len(d)==138 and len(lib)==2660
cat={k:groups[c] for k,c in zip(sorted(d),colors)}
assert [sum(len(d[k]) for k in d if cat[k]==l) for l in labels]==[1446,229,280,528,66,58,34,16,3]
keys=sorted(d,key=lambda k:(-len(d[k]),k))
with open('data/Data1f_Panel_B_clusters.csv','w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f)
 w.writerow(['Cluster','Panel B group','Cluster size','Cluster % of library','EC annotation set','Sequences','% of cluster','% of library','PDB','AlphaFold'])
 for k in keys:
  n=len(d[k])
  for code,m in collections.Counter(r['EC numbers'] or 'No EC' for r in d[k]).most_common():
   count=sum(r['Source']=='PDB' and (r['EC numbers'] or 'No EC')==code for r in d[k])
   w.writerow([k,cat[k],n,round(n/26.6,4),code,m,round(100*m/n,4),round(m/26.6,4),count,m-count])

