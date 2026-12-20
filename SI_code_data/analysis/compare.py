from pathlib import Path
import json,csv,math,collections
models=json.load(open('analysis/model_results.json',encoding='utf8'))
raw=json.load(open('analysis/panel_scores.json',encoding='utf8'))['rows']
assert len(models)==8 and len(raw)==200
def get(f):return list(csv.DictReader(next(Path('data').glob(f+'*.csv')).open(encoding='utf-8-sig')))
labels={x['ID']:int(x['archived_label']) for x in get('Data6a')}
grid={x['candidate']:x for x in get('Data6d')}
names=['LR','SVM','RF','GBT']
scores={};summary=[]
for i,m in enumerate(models):
 a=[r for r in raw if r[0]==m['key']]
 assert len(a)==25 and {r[4]:r[5] for r in a}==labels
 assert all((r[6]>r[7])==r[8] for r in a)
 g=grid[m['candidate_id']]
 print(m['key'],g['family_rank'],g['family'],g['cohort_rank'])
 assert int(g['family_rank'])==1 and abs(float(g['Jstar'])-m['jstar'])<1e-8
 scores[m['key']]={r[4]:r[6] for r in a}
 tp,fn,fp,tn=[sum(r[5]==y and r[8]==pr for r in a) for y,pr in [(1,1),(1,0),(0,1),(0,0)]]
 ap=0;prev=0
 for s in sorted(set(r[6] for r in a),reverse=True):
  y=[r[5] for r in a if r[6]>=s];ap+=(sum(y)-prev)*sum(y)/len(y)/8;prev=sum(y)
 assert prev==8
 metrics=dict(tp=tp,fn=fn,fp=fp,tn=tn,ap=ap,f1=2*tp/(2*tp+fn+fp),mcc=(tp*tn-fn*fp)/math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)))
 assert all(abs(m['test'][k]-v)<1e-8 for k,v in metrics.items())
 summary.append(['Dataset-1' if i<4 else 'Dataset-1&2',names[i%4],m['candidate_id'],m['case']['k'],m['dev_ap'],m['jstar'],ap,metrics['mcc'],metrics['f1'],tp,fn,fp,tn,int(m['recommended'])])
for fname,head,rows in [('Data6g_model_comparison',['Training set','Model','Configuration','Features','Development AP','Jstar','Test AP','MCC','F1','TP','FN','FP','TN','Selected'],summary),('Data6h_panel_predictions',['Accession','Archived label',*scores],[[k,y,*[v[k] for v in scores.values()]] for k,y in labels.items()])]:
 with open('data/'+fname+'.csv','w',newline='',encoding='utf-8-sig') as f:
  w=csv.writer(f);w.writerow(head);w.writerows(rows)
