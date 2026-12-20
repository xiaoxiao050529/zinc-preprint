
from pathlib import Path
import csv,sys,subprocess
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
for name,f in [('A','arial'),('B','arialbd')]:pm.registerFont(TTFont(name,'C:/Windows/Fonts/'+f+'.ttf'))
import json,statistics as st,math
def read(name):return list(csv.DictReader(next(Path("data").glob(name+"*.csv")).open(encoding="utf-8-sig")))
d=json.load(open("metadata.json"))
rows=list(zip(d["ids"],d["codes"]))
rows.insert(4,("1JDI (no IPTG)","C2-NIPTG"))
data={(r['assay_code'],r['group']):float(r['apparent_yield_pct']) for r in read("Data3d")}
groups=['E','P','P++','PP'];colors=['#265AB0','#00826C','#D85A12','#803BA4']
vals=[[data.get((r[1],g)) for r in rows] for g in groups]
assert sum(x!=None for a in vals for x in a)==102
C=Canvas('fig/lines.pdf',pagesize=(510,295));C.setTitle('TestSet-1 | Apparent yields in Figure 3B order')
ink='#000000'
def txt(x,y,t,size=9,b=False,rot=0,side='center'):
 C.saveState();C.translate(x,y);C.rotate(rot);C.setFont('B' if b else 'A',size);C.setFillColor(ink);{'center':C.drawCentredString,'end':C.drawRightString,'start':C.drawString}[side](0,0,str(t));C.restoreState()
def line(x,y,u,v,col=ink,width=.65):
 C.setStrokeColor(col);C.setLineWidth(width);C.line(x,y,u,v)
def mark(x,y,k,s):
 C.setFillColor(colors[k]);C.setStrokeColor('white');C.setLineWidth(.42)
 if k==0:C.circle(x,y,s,fill=1)
 elif k==1:C.rect(x-s,y-s,2*s,2*s,fill=1)
 else:
  p=C.beginPath();p.moveTo(x,y+s*1.3);p.lineTo(x+s*1.15,y if k==2 else y-s)
  if k==2:p.lineTo(x,y-s*1.3)
  p.lineTo(x-s*1.15,y if k==2 else y-s);p.close();C.drawPath(p,fill=1)
def series(k,x,y,u,v):
 C.setDash([[0] if False else [],[4,2],[],[3,1.8]][k]);line(x,y,u,v,colors[k],1.35);C.setDash([])
for k in range(4):
 x=136+k*77;series(k,x,282,x+22,282);mark(x+11,282,k,3);txt(x+27,279,groups[k],10,True,side='start')
def plot(start,l,b,w,h,top,step):
 X=lambda i:l+6+(i-start)*(w-12)/(25-start)
 Y=lambda v:b+4+v*h/top
 for v in range(0,top+1,step):
  line(l,Y(v),l+w,Y(v),'#D6E0E7',.45);txt(l-5,Y(v)-3,v,8.3,side='end')
 line(l,b,l,b+h+8);line(l,b,l+w,b)
 for i in range(start,26):txt(X(i)+2.6,b-6,rows[i][0],7.9 if start else 8.6,False,90,'end')
 for k in [2,3,0,1]:
  a=vals[k]
  for i in range(start+1,26):
   if None not in a[i-1:i+1]:series(k,X(i-1),Y(a[i-1]),X(i),Y(a[i]))
 for k in [2,3,0,1]:
  for i in range(start,26):
   if vals[k][i]!=None:mark(X(i),Y(vals[k][i]),k,[2.7,2,3.5,2.4][k]*(.84 if start else 1))
 if not start:
  for i in [0,1]:txt(X(i),Y(100)+7,'',9,True)
plot(0,40,82,465,171,100,20);txt(12,168,'Maximum apparent yield (%)',10,True,90);txt(272,5,'Protein preparation',9.5,True)
C.setFillColor('white');C.rect(181,115,324,151,fill=1,stroke=0)
txt(202,253,'Lower yields (%)  ·  Entries 08–25',9,True,side='start');plot(8,202,153,298,83,10,2)
C.save()
features={r['ID']:r for r in read('Data5b')}
y={r['ID']:float(r['code_max_yield_pct']) for r in read('Data6a')}
assert len(y)==25 and sum(v>=9.5 for v in y.values())==8
for k,c in zip(d['ids'],d['codes']):
 assert abs(y[k]-max(data.get((c,g),0) for g in groups))<1e-7
out=[]
def fmt(x):return format(float(format(x,'.3g')),'.0f') if abs(x)>=1000 else format(x,'.3g')
for n,(first,last) in enumerate([(0,5),(5,11),(11,18)]):
 H=150*math.ceil((last-first)/2)+33
 C=Canvas(f'fig/bars{n}.pdf',pagesize=(510,H))
 for j,(lab,col) in enumerate([('<10%   (n = 17)','#3574A1'),('≥10%   (n = 8)','#D17437')]):
  x=144+j*135;C.setFillColor(col);C.rect(x,H-19,10,10,stroke=0,fill=1);txt(x+16,H-18,lab,10,True,side='start')
 for ix in range(first,last):
  key,name=d['features'][ix];a=ix-first;L=a%2*255+44;b=H-33-(a//2+1)*150+23
  txt(L-37,b+115,chr(65+ix-(5 if ix>=5 else 0)),11,True,side='start')
  txt(L+75,b+115,name,9.3,True)
  vals=[[float(features[k][key]) for k in y if (y[k]>=9.5)==j] for j in (0,1)]
  stats=[(st.mean(v),st.stdev(v)) for v in vals]
  out.append(['Dataset-1' if ix<5 else 'Dataset-1&2',key,name,*[u for pair in stats for u in pair]])
  lo=min([0]+[m-s for m,s in stats]);hi=max([0]+[m+s for m,s in stats])
  step=10**math.floor(math.log10((hi-lo)/3));step=next(step*t for t in [1,1.5,2,2.5,3,4,5,6,8,10] if step*t>=(hi-lo)/4)
  bot=math.floor(lo/step);top=math.ceil(hi/step)
  Y=lambda x:b+(x/step-bot)*99/(top-bot)
  for j in range(bot,top+1):
   v=Y(step*j);line(L,v,L+191,v,'#D8E0E6' if j else ink,.55);txt(L-5,v-3,fmt(step*j),8.4,side='end')
  line(L,b,L,b+99)
  for pos,j in enumerate(sorted(range(2),key=lambda t:-stats[t][0]) if ix>=5 else range(2)):
   m,s=stats[j]
   x=L+48+95*pos;C.setFillColor(['#3574A1','#D17437'][j]);C.rect(x-25,Y(0),50,Y(m)-Y(0),stroke=0,fill=1)
   line(x,Y(m-s),x,Y(m+s),ink,1.1)
   for q in [m-s,m+s]:line(x-7,Y(q),x+7,Y(q),ink,1.1)
   if ix>=5:txt(x,b-10,['<10%','≥10%'][j],7.6,True)
   txt(x,b-(20 if ix>=5 else 14),fmt(m)+' ± '+fmt(s),8.3,True)
 C.save()
with open('data/Feature_statistics.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['Model','Feature','Label','Mean below 10%','Sample SD below 10%','Mean at least 10%','Sample SD at least 10%']);w.writerows(out)
