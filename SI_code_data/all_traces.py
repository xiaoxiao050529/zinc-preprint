from pathlib import Path
import numpy as np,zipfile,io,sys,csv,struct,json,collections
import olefile
source=Path("GC_raw.zip")
zf=zipfile.ZipFile(source)
def reader(key):
 return list(csv.DictReader(next(Path('data').glob(key+'*.csv')).open(encoding='utf-8-sig')))
met=json.load(open("metadata.json",encoding="utf-8"))
codes=dict(zip(met['codes'],met['ids']))
audit={r['raw_file']:r for r in reader('Data3b')}
chosen={r['File']:r for r in reader('GC100') if r['File']}
manifest={r['Workbook key']:r for r in csv.DictReader(io.StringIO(zf.read('Manifest.csv').decode('utf-8-sig')))}
def signal(k):
 with olefile.OleFileIO(io.BytesIO(zf.read(manifest[k]['Path']))) as doc:
  b=doc.openstream('LSS Raw Data/Chromatogram Ch1').read()
 dt,n=struct.unpack_from('<II',b,4)
 assert n==int(manifest[k]['Channel 1 samples']) and dt==40
 return np.arange(n)*dt/60000,np.frombuffer(b,dtype='<d',offset=24,count=n)*.001

from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
for code,f in [('a','arial'),('b','arialbd'),('t','times'),('tb','timesbd'),('ti','timesi')]:
 fm.registerFont(TTFont(code,f+'.ttf'))
def doc(file,w=415,h=540):
 global c
 c=Canvas(file,pagesize=(w,h),invariant=1,pageCompression=1)
 c.setLineJoin(1);c.setLineCap(1)
def tx(x,y,s,size=8,ft='a',center=0,color='#111111'):
 c.setFillColor(color);c.setFont(ft,size)
 [c.drawString,c.drawCentredString,c.drawRightString][center](x,y,str(s))
def line(x,y,u,v,wd=.48,col='#151515'):
 c.setStrokeColor(col);c.setLineWidth(wd);c.line(x,y,u,v)
def ticks(z):
 if abs(z)<.000001:return '0'
 if abs(z)>10000:return '%.0fk'%(z/1000)
 return ('%.3g'%z if abs(z)<100 else '%.0f'%z)
def draw(keys,colors,X,Y,W,H,extent,xt,sz=7,showx=True,wd=.52):
 a,b=extent
 lines=[]
 for k,col in zip(keys,colors):
  x,y=signals[k]
  ok=(x>=a)&(x<=b)
  if ok.any():lines.append((x[ok],y[ok],col))
 if not lines:return
 hi=max(max(t[1]) for t in lines);lo=min(0,min(min(t[1]) for t in lines))
 up=max(hi+.06*(hi-lo),1e-7);low=lo-.03*(hi-lo)
 if up==low:up+=1
 def xp(x):return X+(x-a)*W/(b-a)
 def yp(y):return Y+(y-low)*H/(up-low)
 c.saveState()
 for x,y,col in lines:
  # Full acquisition: retain both extrema of every interval in temporal order.
  if len(x)>int(W*4):
   step=max(2,int(len(x)/(W*1.6)))
   mat=y[:len(y)//step*step].reshape(-1,step)
   pos=np.arange(len(mat))*step
   ix=np.unique(np.r_[0,pos+mat.argmax(1),pos+mat.argmin(1),np.arange(len(mat)*step,len(y)),len(y)-1])
   x=x[ix];y=y[ix]
  xx=xp(x);yy=yp(y)
  c.setLineWidth(wd);c.setStrokeColor(col);p=c.beginPath();p.moveTo(xx[0],yy[0])
  for u,v in zip(xx[1:],yy[1:]):p.lineTo(u,v)
  c.drawPath(p,stroke=1)
 c.restoreState()
 line(X,Y,X+W,Y);line(X,Y,X,Y+H)
 for val in [lo,hi] if H<54 else [lo,(hi+lo)/2,hi]:
  line(X-2,yp(val),X,yp(val));tx(X-3,yp(val)-sz*.31,ticks(val),sz,center=2)
 for val in xt:
  line(xp(val),Y,xp(val),Y-2)
  if showx:tx(xp(val),Y-sz-3,('%g'%val if b-a>2 else '%.1f'%val),sz,center=1)
def end():
 c.showPage();c.save()
signals={k:signal(k) for k in manifest}
assert len(set(codes)-set(sum(met['gels'],[])))==0
assert set(codes.values())==set(r['Protein'] for r in chosen.values())
assert len(chosen)==98 and len(signals)==270
for k,r in chosen.items():
 assert codes[audit[k]['sample_code']]==r['Protein']
 assert str(audit[k]['workbook_row'])==r['Workbook row']
navy='#193F64'
cols=[navy,'#cf5200','#009475','#8d52a2']
labs=['E','P','P++','PP']
main=((0,18.2),[0,3,6,9,12,15,18])
substrate=((5.1,5.6),[5.1,5.2,5.3,5.4,5.5,5.6])
prod=((8.5,9.6),[8.5,8.7,8.9,9.1,9.3,9.5])
def key(x,y,lab,col):
 line(x,y+2.9,x+14,y+2.9,1.25,col);tx(x+18,y,lab,8.1,'b')
def axes(tops):
 for x,s in zip([84,226,361],['Full acquisition','Acetophenone','1-Phenylethanol']):tx(x,tops,s,8.3,'b',1)
def triplet(k,Y,h=41):
 for x,wid,ext in [(32,103,main),(174,101,substrate),(307,101,prod)]:
  draw([k],[navy],x,Y,wid,h,*ext,sz=6.6,wd=.6)
def ylabel(x,y):
 c.saveState();c.translate(x,y);c.rotate(90);tx(0,0,'FID (mV)',8.4,'a',1);c.restoreState()
controls=['0-STA.gcd','20261113-xqc/PP-ETOAC.gcd','C.gcd','20261113-xqc/P-OC.gcd','P-C5.gcd']
doc('fig/baselines.pdf',415,482)
axes(470)
tx(1,470,'mV',8,'b')
for i,(k,title) in enumerate(zip(controls,['Zero standard','Ethyl acetate blank','Water control','Empty vector (P)','9LIN (P)'])):
 y=399-76*i
 tx(1,y+52,chr(65+i),10,'b');tx(16,y+52,title,9,'b')
 if i>=2:tx(408,y+52,['Yield 0%*','Yield 0%*','Yield 99%     |ee| 99% (R)'][i-2],8.5,'ti',2)
 triplet(k,y,41)
tx(1,72,'F',10,'b');tx(16,72,'Enantiomer standards',9,'b')
for j,v in enumerate(['R','S']):key(195+75*j,72,v,cols[j])
draw(['R-2.5-STA.gcd','S-2.5-STA.gcd'],cols,34,26,372,38,*prod,sz=7,wd=.75)
tx(210,1,'Retention time (min)',8.5,'a',1)
end()
for p,items in enumerate([list(codes.values())[:13],list(codes.values())[13:]]):
 doc('fig/overlay%d.pdf'%p,415,575)
 for j,lab in enumerate(labs):key(108+60*j,562,lab,cols[j])
 tx(146,542,'Acetophenone',9,'b',1);tx(332,542,'1-Phenylethanol',9,'b',1)
 for i,protein in enumerate(items):
  keys=[next((k for k,r in chosen.items() if r['Protein']==protein and r['Preparation']==label),None) for label in labs]
  y=500-i*38
  tx(1,y+12,protein,8.6,'b')
  if not keys[0]:tx(1,y+2,'E  —',7)
  valid=[k for k in keys if k];colors=[col for k,col in zip(keys,cols) if k]
  for x,ex in [(74,substrate),(257,prod)]:
   draw(valid,colors,x,y,150,28,*ex,sz=6.65,showx=(i==len(items)-1),wd=.72)
 tx(232,y-27,'Retention time (min)',8.6,'a',1)
 tx(1,542,'FID (mV)',8.2,'a')
 end()

groups={v:[] for v in codes.values()}
groups.update({'Blanks and controls':[],'Reference samples':[],'Calibration standards':[],'Other acquisitions':[]})
for k in manifest:
 code=audit.get(k,{}).get('sample_code','')
 group=codes.get(code)
 if not group:
  if code in ['J2','J2E']:group='Reference samples'
  elif code or k=='0-STA.gcd':group='Blanks and controls'
  elif k.endswith('-STA.gcd') and k[0] in 'TRS':group='Calibration standards'
  else:group='Other acquisitions'
 groups[group].append(k)
assert sum(len(groups[x]) for x in codes.values())==183
assert len(set(sum(groups.values(),[])))==270
doc('GC_traces.pdf',595.28,841.89)
c.setTitle('Supplementary File 8. GC–FID chromatograms')
def foot(n):
 tx(297.6,43,n,10,'t',1)
def bookmark(key,name):
 c.bookmarkPage(key);c.addOutlineEntry(name,key)
bookmark('index','Acquisition index')
tx(62,766,'Supplementary File 8. GC–FID chromatograms',15,'tb')
for j,s in enumerate(['The first 25 sections contain all 183 injections assigned to TestSet-1 proteins, including repeats.', 'Controls, reference samples, calibration standards and other acquisitions follow. File names match', 'the acquisition manifest in Supplementary File 7. Row numbers refer to the injection register.', 'Each record shows the full trace and two enlarged regions. Axes show retention time (min) and', 'FID signal (mV). Vertical scales are independent. The full trace retains local minima and maxima.', 'The preparation code at right identifies a run used in Fig. S8. Other runs retain their original IDs.']):
 tx(62,733-16*j,s,10.9,'t')
n=2
rows=[]
for j,(g,keys) in enumerate(groups.items()):
 rows.append([g,len(keys),n,'g%d'%j])
 n+=(len(keys)+3)//4
for j,block in enumerate([rows[:15],rows[15:]]):
 x=62+j*248
 for y in (602,577,190):line(x,y,x+221,y,1)
 for dx,v in zip([0,150,194],['Protein or group','Runs','Page']):tx(x+dx,586,v,10.5,'tb')
 for i,(g,count,num,dest) in enumerate(block):
  y=558-25*i
  tx(x,y,g,10.5,'t');tx(x+167,y,count,10.5,'t',2);tx(x+215,y,num,10.5,'t',2)
  c.linkRect('',dest,(x,y-4,x+220,y+12),relative=0,thickness=0)
for j,s in enumerate(['E, crude extract. P, purified enzyme. P++, purified enzyme with direct zinc addition.', 'PP, zinc-treated enzyme after dialysis. E++ and uninduced samples retain distinct identifiers.', 'The two short F2 files in Other acquisitions end before the analyte windows.']):
 tx(62,157-16*j,s,10.7,'t')
foot(1);c.showPage()
n=2
for g,ct,start,dest in rows:
 assert n==start
 keys=sorted(groups[g],key=lambda k:(int(audit[k]['workbook_row']) if k in audit else 9999,k))
 for a in range(0,len(keys),4):
  if a==0:bookmark(dest,g)
  tx(56,779,g,14,'tb')
  tx(540,779,'GC–FID     /     %d–%d of %d'%(a+1,min(a+4,ct),ct),10,'t',2)
  for j,k in enumerate(keys[a:a+4]):
   y=737-169*j
   tx(56,y,manifest[k]['Path'],9.3,'b')
   if k in audit:
    tag='Row '+audit[k]['workbook_row']
    if k in chosen:tag+='    ·    Fig. S8   '+chosen[k]['Preparation']
    tx(540,y,tag,9.1,'a',2)
   t=signals[k][0][-1]
   short=t<5.1
   for X,W,ex,title in [(85,450,main,'Full acquisition'),(85,200,substrate,'Substrate region'),(340,195,prod,'Product region')]:
    if short and X==85 and W==450:ex=((0,t),[0,t/2,t])
    if short and W<450:continue
    flag=(W==450)
    Y=y-(51 if flag else 134)
    draw([k],[navy],X,Y,W,40 if flag else 49,*ex,sz=7.6,wd=.64)
    if not flag:tx(X+W/2,Y+55,title,8,'a',1)
   ylabel(47,y-75)
   if short:tx(300,y-100,'Acquisition ended before the substrate and product regions.',10.7,'t',1)
   tx(305,y-158,'Retention time (min)',8.4,'a',1)
  c.linkRect('','index',(50,36,172,59),relative=0,thickness=0)
  tx(56,43,'Acquisition index',9,'t')
  foot(n);c.showPage();n+=1
c.save()
print('All runs:',sum(len(x) for x in groups.values()),'pages',n-1)
