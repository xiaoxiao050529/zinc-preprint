import json,csv,math
import numpy as np
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
for k,v in [('A','arial.ttf'),('B','arialbd.ttf'),('I','timesi.ttf')]:fm.registerFont(TTFont(k,v))
def read(s):return list(csv.DictReader(open(next(Path('data').glob('Data'+s+'*.csv')),encoding='utf-8-sig')))
def text(x,y,s,n=8,t='A',a=0):
 c.setFont(t,n);c.setFillColor('black')
 [c.drawCentredString,c.drawString,c.drawRightString][a](x,y,str(s))
def line(x1,y1,x2,y2,col='#20272C',w=.5):
 c.setStrokeColor(col);c.setLineWidth(w);c.line(x1,y1,x2,y2)
def path(pts,col='#20272C',w=.6):
 if not pts:return
 p=c.beginPath();p.moveTo(*pts[0])
 for x,y in pts[1:]:p.lineTo(x,y)
 c.setStrokeColor(col);c.setLineWidth(w);c.drawPath(p)
def box(x,y,w,h,col):c.setFillColor(col);c.rect(x,y,w,h,stroke=0,fill=1)
def pct(x):return str(math.floor(x+.5))+'%'
D=json.load(open('metadata.json',encoding='utf8'));tr=np.load('data/fid.npz');peaks=read('3c')
idx=[['Protein','Preparation','Type','File','Yield (%)','Absolute ee (%)','Major','Workbook row']]
assert len(tr.files)==98
for j in range(13):
 H=556 if j<12 else 278
 c=Canvas('fig/trace%02d.pdf'%j,pagesize=(415,H))
 c.setTitle('GC–FID chromatograms')
 for i in range(2 if j<12 else 1):
  z=2*j+i;protein=D['ids'][z];code=D['codes'][z];top=H-278*i
  text(207,top-10,protein,10,'B')
  for h,r in enumerate(D['rows'][code]):
   left=212*(h%2);base=top-128*(h//2)-15
   g=['E','P','P++','PP'][h]
   text(left+4,base-10,g,8.6,'B',1)
   if r is None:
    idx.append([protein,g,'No record']+['']*5)
    text(left+101,base-65,'—',12)
    continue
   assert r['file'] in tr
   idx.append([protein,g,'FID',r['file'],r['yield'],r['ee'],r['major'],r['rid']])
   v=tr[r['file']];t=np.arange(len(v)-1)*v[0]/60000;y=v[1:]/1000
   value=r['yield']
   sy='0%*' if not value else '<1%' if value<.5 else pct(value)
   text(left+39,base-10,'Yield '+sy,8,'A',1)
   text(left+114,base-10,'ee',9.5,'I',1)
   text(left+125,base-10,('—' if r['ee']==None else pct(r['ee'])+' ('+r['major']+')'),8,'A',1)
   for a,(lo,hi) in enumerate([(5.1,5.6),(8.5,9.6)]):
    b=base-48-47*a;m=(t>=lo)&(t<=hi)
    x0=left+36;x1=left+198
    X=lambda q:x0+(x1-x0)*(q-lo)/(hi-lo)
    mn=min(0,float(y[m].min()));mx=max(0,float(y[m].max()))
    Y=lambda q:b+29*(q-mn)/(mx-mn or 1)
    line(x0,b,x0,b+31);line(x0,b,x1,b)
    path(list(zip(X(t[m]),Y(y[m]))),'#193E58',.60)
    ticks=[5.1,5.2,5.3,5.4,5.5,5.6] if not a else [8.5,8.7,8.9,9.1,9.3,9.5]
    for val in ticks:
     line(X(val),b-2,X(val),b);text(X(val),b-9,'%.1f'%val,6.7)
    fmt=lambda v:'%.2g'%v if abs(v)<1 else '%.3g'%v if abs(v)<999 else '%.0f'%v
    text(x0-3,b+26,fmt(mx),6.6,'A',2);text(x0-3,b-2,fmt(mn),6.6,'A',2)
   c.saveState();c.translate(left+7,base-58);c.rotate(90);text(0,0,'FID (mV)',7.3);c.restoreState()
   text(left+116,base-115,'Retention time (min)',7.3)
 c.save()

with open('data/GC100.csv','w',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(idx)
c=Canvas('fig/conf.pdf',pagesize=(470,244))
for i,r in enumerate(read('6g')):
 l=118*(i%4);b=134-i//4*121
 if i%4==0:text(0,b+97,r['Training set'],10,'B',1)
 text(l+69,b+80,r['Model'],9.5,'B')
 for j,k in enumerate(['TP','FN','FP','TN']):
  v=int(r[k]);x=l+32+j%2*38;y=b+(1-j//2)*29
  box(x,y,37,28,('#E5F0F2' if k in ('TP','TN') else '#FBEDE7'))
  text(x+18.5,y+10,str(v),11,'B')
 for j,k in enumerate(['+','−']):
  text(l+50.5+j*38,b+62,'Pred. '+k,7.3);text(l+29,b+40-j*29,'Obs. '+k,7.3,'A',2)
c.save()
c=Canvas('fig/curves.pdf',pagesize=(472,413))
def star(x,y):
 p=c.beginPath()
 for j in range(10):
  a=math.pi/2+j*math.pi/5;r=5.5 if j%2==0 else 2.45
  (p.moveTo if j==0 else p.lineTo)(x+math.cos(a)*r,y+math.sin(a)*r)
 p.close();c.setLineWidth(.85);c.setFillColor('#F47432');c.setStrokeColor('black');c.drawPath(p,stroke=1,fill=1)
def circ(x,y):c.setStrokeColor('black');c.setLineWidth(1.2);c.circle(x,y,6.4,stroke=1,fill=0)
def color(v):
 q=np.array([[67,36,132],[43,97,180],[0,149,153],[93,184,103],[241,178,32]])
 t=v*4;i=min(3,int(t));return '#%02x%02x%02x'%tuple((q[i]*(1-(t-i))+q[i+1]*(t-i)).astype(int))
pts=[['Model','Lowest included score','TP','FP','TN','FN','FPR','Recall','Precision','F1','At cutoff 0.50','Max F1']]
for j,k in enumerate(['52_logistic_l2','103_random_forest']):
 v=sorted([(float(x[k]),int(x['Archived label'])) for x in read('6h')],reverse=True);assert len(set(x[0] for x in v))==25
 fpr=[0];rec=[0];pre=[1];f1=[0];s=[1]
 for n,(p,_) in enumerate(v,1):
  tp=sum(r[1] for r in v[:n]);fp=n-tp
  fpr.append(fp/17);rec.append(tp/8);pre.append(tp/n);f1.append(2*tp/(n+8));s.append(p)
 sel=sum(p>.5 for p,_ in v);best=f1.index(max(f1))
 auc=sum((fpr[i]-fpr[i-1])*rec[i] for i in range(1,26))
 ap=sum((rec[i]-rec[i-1])*pre[i] for i in range(1,26))
 for i in range(26):
  tp=round(rec[i]*8);fp=i-tp
  pts.append([k,s[i] if i else '',tp,fp,17-fp,8-tp,fpr[i],rec[i],pre[i] if i else '',f1[i],int(i==sel),int(f1[i]==max(f1))])
 print(k,auc,ap,max(f1),best,s[best:best+2],sel)
 for a in [0,1]:
  l=36+j*237;b=239-187*a
  X=lambda x:l+x*183;Y=lambda y:b+y*139
  text(l-33,b+151,'ABCD'[j+a*2],12,'B',1)
  text(l+91,b+151,('Model-%d   ·   AUC %.3f'%(j+1,auc) if not a else 'AP %.3f     Max F1 %.3f'%(ap,max(f1))),9.6,'B')
  line(l-3,b-4,l-3,b+143);line(l-3,b-4,l+187,b-4)
  for t in np.arange(0,1.01,.2):
   text(X(t),b-14,'%.1f'%t,7.5);text(l-9,Y(t)-2,'%.1f'%t,7.5,'A',2)
  text(l+91,b-26,['False positive rate','Recall'][a],9)
  c.saveState();c.translate(l-27,b+69);c.rotate(90);text(0,0,['True positive rate','Precision'][a],9);c.restoreState()
  c.setDash(3,2);line(l,Y(.32 if a else 0),X(1),Y(.32 if a else 1),'#505050',.75)
  if a:
   for t in [.2,.4,.6,.8]:path([(X(x),Y(t*x/(2*x-t))) for x in np.linspace(t/(2-t),1,130)],'#5382A7',.65)
  c.setDash()
  u,p=(rec,pre) if a else (fpr,rec)
  xy=[(X(x),Y(y)) for x,y in zip(u,p)]
  if a:xy=[q for i,(x,y) in enumerate(xy) for q in ([(xy[i-1][0],y),(x,y)] if i else [(x,y)])]
  path(xy,'#101618',1.1)
  for i in range(1 if a else 0,26):
   c.setFillColor(color(s[i]));c.setStrokeColor('white');c.setLineWidth(.6);c.circle(X(u[i]),Y(p[i]),2.9,stroke=1,fill=1)
  if a:
   for i in range(26):
    if f1[i]==max(f1):star(X(u[i]),Y(p[i]))
  circ(X(u[sel]),Y(p[sel]))
text(2,9,'Score',8,'B',1)
for i in range(115):box(45+i,9,1.1,7,color(1-i/114))
text(40,9,'1',7);text(165,9,'0',7);circ(187,12);text(198,9,'Cutoff 0.50',8,'A',1);star(267,12);text(277,9,'Maximum F1',8,'A',1)
c.setDash(3,2);line(350,12,372,12,'#5382A7',.8);text(377,9,'Iso-F1 (0.2 to 0.8)',8,'A',1)
c.save()
with open('data/Curves.csv','w',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(pts)

