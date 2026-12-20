"""Publication figures S3, S4 and S5. Run from the SI source directory."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
import csv,numpy as np,json
for ft,name in [('A','arial'),('B','arialbd'),('I','ariali')]:
 pdfmetrics.registerFont(TTFont(ft,name+'.ttf'))
def new(fn,h):
 global c
 c=Canvas('fig/'+fn+'.pdf',pagesize=(415,h),invariant=1)
 c.setLineWidth(.68)
def text(x,y,v,size=9,ft='A',rot=0,left=0):
 c.saveState();c.translate(x,y);c.rotate(rot);c.setFont(ft,size)
 [c.drawCentredString,c.drawString,c.drawRightString][left](0,0,str(v));c.restoreState()
def axes(x,y,w,h,xlim,ylim,xt,yt,xlab,ylab,fs=8):
 X=lambda a:x+w*(a-xlim[0])/(xlim[1]-xlim[0])
 Y=lambda b:y+h*(b-ylim[0])/(ylim[1]-ylim[0])
 c.line(x,y,x+w,y);c.line(x,y,x,y+h)
 for a in xt:
  c.line(X(a),y,X(a),y-2.6);text(X(a),y-11,'%g'%a,fs)
 for b in yt:
  c.line(x-2.6,Y(b),x,Y(b));text(x-5,Y(b)-fs*.33,'%g'%b,fs,left=2)
 text(x+w/2,y-23,xlab,fs+.6)
 if ylab:text(x-29,y+h/2,ylab,fs+.6,rot=90)
 return X,Y
def series(x,y,X,Y,blue=False,width=.8):
 c.saveState();c.setLineWidth(width);c.setLineJoin(1)
 if blue:c.setStrokeColorRGB(.16,.46,.54)
 p=c.beginPath()
 p.moveTo(X(x[0]),Y(y[0]))
 for a,b in zip(x[1:],y[1:]):p.lineTo(X(a),Y(b))
 c.drawPath(p);c.restoreState()
def rsq(y,pred):return 1-((y-pred)**2).sum()/((y-y.mean())**2).sum()
def dot(x,y,sd=0):
 c.saveState();c.setFillColorRGB(.085,.29,.36);c.setStrokeColorRGB(.085,.29,.36)
 if sd:
  c.line(x,y-sd,x,y+sd)
  for t in [y-sd,y+sd]:c.line(x-2,t,x+2,t)
 c.circle(x,y,2.12,fill=1,stroke=0);c.restoreState()
raw=json.loads(Path('data/BSA_AC.json').read_text())
new('BCA',434)
for j,k in enumerate('ABC'):
 base=316-j*144
 high=[1.8,3.6,4.2][j]
 X,Y=axes(60,base,338,91,(-.1,5.15),(-high*.022,high),range(6),np.arange(0,high,.5 if j!=2 else 1),'BSA concentration (mg/mL)','Absorbance at 562 nm',8.5)
 if k!='B':
  a=np.array(raw[k]);x=a[:,0];y=a[:,1:].mean(1);co=np.polyfit(x,y,1 if k=='A' else 2)
  R=rsq(y,np.polyval(co,x))
  u=np.linspace(0,5,151);series(u,np.polyval(co,u),X,Y,True,1.05)
  for val,m,sd in zip(x,y,a[:,1:].std(1,ddof=1) if k=='A' else np.zeros(len(x))):
   dot(X(val),Y(m),Y(sd)-Y(0))
 else:
  # Clip original experimental layer, preserving the exact points, whiskers and low-end segment.
  co=[-.014941,.659608,.180531];R=.9978
  imgx=X(-140.5/219);imgy=Y((440-542)/118.35);dx=X(1288/219)-X(0);dy=Y(542/118.35)-Y(0)
  c.saveState();p=c.beginPath()
  for xa,xb,ya,yb in [(-.06,.65,0,.66),(.65,1.8,.46,1.5),(1.8,3.45,1.18,2.45),(3.45,5.1,2.03,3.4)]:
   p.rect(X(xa),Y(ya),X(xb)-X(xa),Y(yb)-Y(ya))
  c.clipPath(p,stroke=0);c.drawImage('fig/i19.png',imgx,imgy,dx,dy,mask=[185,255,185,255,185,255]);c.restoreState()
 text(4,base+102,k,12,'B',left=1)
 text(59,base+102,'A = %.6f + %.6fc'%(co[-1],co[-2])+(' − %.6fc²'%(-co[0]) if j else ''),9.6,left=1)
 text(397,base+102,'R² = %.4f'%R,9.4,left=2)
c.save()
records=list(csv.DictReader(open('data/Standard_times.csv',encoding='utf-8-sig')))
new('GCstd',394)
for i,k in enumerate('TRS'):
 a=np.load('data/standards.npz')[k]
 t=np.arange(len(a)-1)*a[0]/60000;y=a[1:]/1000
 base=290-131*i
 text(4,base+91,'ABC'[i],12,'B',left=1)
 text(31,base+91,['Acetophenone','(R)-1-Phenylethanol','(S)-1-Phenylethanol'][i],10,'B',left=1)
 r=next(a for a in records if a['Standard']==k and float(a['Fraction (%)'])==2.5)
 text(398,base+91,r['Concentration (mM)']+' mM',9.5,left=2)
 X,Y=axes(52,base,147,73,(0,18.2),(-4,174),range(0,19,3),[0,50,100,150],'Retention time (min)','FID (V)')
 series(t,y/1000,X,Y,width=.65)
 start,end,top,xt=(5.1,5.65,28,[5.1,5.25,5.4,5.55]) if not i else (8.4,9.6,18,[8.4,8.7,9,9.3,9.6])
 m=(t>=start)&(t<=end)
 X,Y=axes(253,base,146,73,(start,end),(-.5,top),xt,np.arange(0,top,5),'Retention time (min)','FID (mV)')
 series(t[m],y[m],X,Y,width=.75)
 rt=float(r['Retention time (min)'])
 text(X(rt),Y(max(y[m]))+3,'%.3f'%rt,8.4)
c.save()
new('GCfit',141)
for j,k in enumerate('TRS'):
 x,y=np.array([[float(r['Concentration (mM)']),float(r['Area (uV s)'])/1e6] for r in records if r['Standard']==k]).T
 b=x@y/(x@x)
 pos=37+j*128
 X,Y=axes(pos,27,113,92,(-.6,22.5),(-.065,2.82),[0,5,10,15,20],np.arange(0,2.6,.5) if j==0 else [],'Concentration (mM)','Area (10⁶ µV s)' if not j else '')
 text(pos-3,129,'ABC'[j],10.6,'B')
 text(pos+59,129,['Acetophenone','(R)-1-Phenylethanol','(S)-1-Phenylethanol'][j],8.8,'B')
 series([0,x[-1]],[0,b*x[-1]],X,Y,True,1)
 for a,v in zip(x,y):dot(X(a),Y(v))
 text(pos+5,106,'R² = %.4f'%rsq(y,b*x),8.4,left=1)
c.save()
