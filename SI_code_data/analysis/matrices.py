import csv,json,statistics as st,math,collections,re
from pathlib import Path
def read(p,sep=','):return list(csv.DictReader(open(p,encoding='utf-8-sig'),delimiter=sep))
def save(f,head,rows):
 with open('data/'+f+'.csv','w',encoding='utf-8-sig',newline='') as out:
  w=csv.writer(out);w.writerow(head);w.writerows(rows)
a=read('analysis/member_ec.tsv','\t')
orig=read('data/Data1d_Cluster_membership.csv')
first={r['sequence_representative']:r['structure_cluster'] for r in orig}
a=[r for r in a if r['member']!='PDB_9LIN']
assert len(a)==len(first)==2660 and set(first)=={r['member'] for r in a}
assert len(set(r['cluster'] for r in a))==138
test={r['ID'] for r in read('data/Data6a_test_scores.csv')}
m=json.load(open('analysis/panel_map.json'));assert set(m.values())==test and len(set(m)&set(first))==24
rows=[]
for r in a:
 cl=sorted(set(re.findall(r'(?:^|,\s*)([1-7])\.',r['codes'])))
 group='Unannotated' if not cl else cl[0] if len(cl)==1 else 'Multiple'
 rows.append([r['accession'],r['source'],group,r['codes'],first[r['member']],r['cluster'],m.get(r['member'],'')])
print(collections.Counter(r[2] for r in rows),collections.Counter(r['record_status'] for r in a))
save('Data1e_Library_2660',['Accession','Source','EC class','EC numbers','Initial cluster','Panel C cluster','TestSet-1 accession'],sorted(rows,key=lambda r:(r[5],r[0])))
raw=read('data/Data5b_unscaled_inputs.csv')
X={r['ID']:r for r in raw}
features=list(raw[0])[1:]
assert len(features)==118 and len(X)==128
sets=[]
for fname,fout,n in [('train_52','Data5c_Dataset1_52',52),('train_103','Data5d_Dataset12_103',103),('test25_observed','Data5e_TestSet1_25',25)]:
 records=read('analysis/jstar030/'+fname+'.csv')
 ids=[r['Representative'] for r in records]
 assert len(set(ids))==n
 for r in records:
  for k in features:assert math.isclose(float(r[k]),float(X[r['Representative']][k]),abs_tol=1e-12)
 members=[r for r in raw if r['ID'] in ids]
 sets.append(members)
 save(fout,['ID',*features],[[r['ID']]+[r[k] for k in features] for r in members])
summary=[]
for f in features:
 line=[f]
 for s in sets:
  vals=[float(r[f]) for r in s];line.extend([st.mean(vals),st.stdev(vals)])
 summary.append(line)
save('Data5f_118_summary',['Feature','Dataset-1 mean','Dataset-1 SD','Dataset-1&2 mean','Dataset-1&2 SD','TestSet-1 mean','TestSet-1 SD'],summary)
print('validated',len(summary),max(features,key=len))

