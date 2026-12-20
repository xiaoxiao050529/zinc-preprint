from pathlib import Path
import json
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

WK=Path(__file__).resolve().parent
OUT=WK.parent/'fig'
R='Arial'
B='ArialBold'
fm.registerFont(TTFont(R,'C:/Windows/Fonts/arial.ttf'))
fm.registerFont(TTFont(B,'C:/Windows/Fonts/arialbd.ttf'))
INK='#000000'
LINE='#526371'
BLUE=('#245787','#eaf2f8','#8caac6')
TEAL=('#146d65','#e6f1ed','#8ab5aa')
A_HEIGHT=34.55
TRIM_PT=24.0

class Fig:
    def __init__(self,path,ht):
        self.H=ht
        self.cv=Canvas(str(path),pagesize=(180*mm,ht*mm),initialFontName=R, pageCompression=1, invariant=1)
        self.cv.setTitle('Figure 2A' if ht==A_HEIGHT else 'Figure 2')
        self.cv.setAuthor('')
        self.cv.setLineJoin(1)
        self.cv.setLineCap(0)
    def finish(self):
        self.cv.showPage()
        self.cv.save()
    def label(self,x,y,s,size=8,bold=False,color=INK,align='center',limit=None):
        cv=self.cv
        font=B if bold else R
        width=fm.stringWidth(s,font,size)/mm
        if limit is not None: assert width<=limit, (s, width,limit)
        x=x if align=='left' else x-width if align=='right' else x-width/2
        cv.setFillColor(HexColor(color))
        cv.setFont(font,size)
        cv.drawString(x*mm,(self.H-y)*mm-size*0.344,s)
    def rect(self,x,y,w,h,fill=None,edge=None,stroke=0.55,radius=0):
        cv=self.cv
        if edge:
            cv.setStrokeColor(HexColor(edge))
            cv.setLineWidth(stroke)
        if fill:
            cv.setFillColor(HexColor(fill))
        coords=(x*mm,(self.H-y-h)*mm,w*mm,h*mm)
        args=dict(fill=int(bool(fill)),stroke=int(bool(edge)))
        if radius: cv.roundRect(*coords,radius*mm,**args)
        else: cv.rect(*coords,**args)
    def line(self,x1,y1,x2,y2,color=LINE,w=.77):
        cv=self.cv
        cv.setStrokeColor(HexColor(color))
        cv.setLineWidth(w)
        cv.line(x1*mm,(self.H-y1)*mm,x2*mm,(self.H-y2)*mm)

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib.colors import HexColor
from pathlib import Path

HEIGHT = 291.15
U=180/2800
left=2444.3*U
right=2727.8*U
w=right-left
h=615.15*U
middle=(left+right)/2
INK2='#000000'
EDGE='#414f59'
SOFT='#9eaeb4'
colors={1:'#00893D',0:'#D52A29',None:'#B8C0C8'}
marks=json.loads((WK/'inset.json').read_bytes())

positions=json.loads((WK/'positions.json').read_bytes())
outcomes=json.loads((WK/'assay_labels.json').read_bytes())


assert outcomes.pop('PDB_9LIN')==1 and len(outcomes)==24 and sum(outcomes.values())==7
positions.pop('PDB_9LIN')
assert len(positions)==2660 and len(set(positions)-set(outcomes))==2636
def symbol(f,x,y,label,key=False,thin=False):
    f.cv.setFillColor(HexColor(colors[label]))
    f.cv.circle(x*mm,(f.H-y)*mm,3 if key else 1.37,stroke=0,fill=1)
def panel_c(f):
    f.label(1.1,103.5,'B',12.2,True,align='left')
    f.label(80.8,103.5,'TestSet-1 activity',10.2,True)
    f.label(middle,103.5,'Dataset-1&2',8.35,True,INK2,limit=w)
    inset(f,1669*U,True)
    for k,(x,y) in positions.items():
        if k in outcomes:continue
        f.cv.setFillColor(HexColor('#A9BAC6'))
        f.cv.circle(x*mm,(f.H-y)*mm,.68,stroke=0,fill=1)
    for k,activity in outcomes.items():symbol(f,*positions[k],activity)
    for x,l,txt in [(37,None,'Other library sequences (2,636)'),(96,1,'active (7)'),(118,0,'inactive (17)')]:
        symbol(f,x,150.4,l,True)
        f.label(x+2.4,150.4,txt,9,False,align='left')
def inset(f,y0,activity=False):
    if not activity: f.label(middle,y0-3.10,'Dataset-1&2',8.35,True,INK2,limit=w)
    y1=y0+h*38/103
    y2=y0+h*51/103
    y3=y0+h
    if activity:
        fills=('#f4f8fb','#fbf8f0','#f9f0eb')
    else:
        fills=('#9eb6d6','#edcd91','#ebc3a8')
    for start,stop,col in zip((y0,y1,y2),(y1,y2,y3),fills):
        f.rect(left,start,w,stop-start,col)
    def v(x,t,b,major=False):
        f.line(left+w*x,t,left+w*x,b,'#728791' if major else SOFT,.40 if major else .285)
    def horiz(y,lo=0,hi=1,major=False):
        f.line(left+w*lo,y,left+w*hi,y,'#728791' if major else SOFT,.40 if major else .285)
    x0=20/38
    r1=y0+(y1-y0)*13/18
    v(x0,y0,y1,True)
    horiz(r1,x0,1,True)
    v(x0+(1-x0)*4/5,r1,y1,True)
    if not activity:
        f.label(middle,(y2+y3)/2-1.43,'Dataset-1',7.3,True,INK2)
        f.label(middle,(y2+y3)/2+1.55,'52',7.6,False,INK2)
    else:
        # The numbers in these partitions are the membership counts of the original inset.
        r0=y0+(y1-y0)*18/20
        horiz(r0,0,x0)
        v(x0/2,r0,y1)
        v(x0+(1-x0)*3/5,r1,y1)
        v(11/13,y1,y2)
        horiz((y1+y2)/2,11/13,1)
        r2=y2+h*26/103
        r3=r2+h*12/103
        horiz(r2)
        horiz(r3)
        v(15/26,y2,r2)
        horiz(y2+(r2-y2)*6/11,15/26,1)
        for i in (1,2,3): v(i/4,r2,r3)
        horiz(r2+(r3-r2)*2/3,0,.25)
        v(.125,r2,r2+(r3-r2)*2/3)
        horiz(r2+(r3-r2)/3,.25,1)
        for i in (3,5,7): v(i/8,r2+(r3-r2)/3,r3)
        v(.5,r3,y3)
        for start in (0,.5):
            mid=start+3/14
            end=start+.5
            v(mid,r3,y3)
            horiz(r3+(y3-r3)/3,start,mid)
            v((start+mid)/2,r3+(y3-r3)/3,y3)
            horiz((r3+y3)/2,mid,end)
            v((mid+end)/2,r3,y3)
        side=2.96/mm
        for m in marks:
            x,y=(a*U for a in m['position'])
            assert left+side/2<x<right-side/2 and y0+side/2<y<y3-side/2
            symbol(f,x,y,m['activity'])
    for y in (y1,y2): horiz(y,0,1,True)
    f.rect(left,y0,w,h,edge=EDGE,stroke=.66)


def make_figure():
    f=Fig(WK/'C_data.pdf',HEIGHT)
    panel_c(f)
    f.finish()
    writer=PdfWriter()
    cfull=writer.add_page(PdfReader(WK/'C_map.pdf').pages[0])
    stream=cfull.get_contents()
    paths=[]
    removed=0
    for args,k in stream.operations:
        if k==b'f':
            assert [j for _,j in paths[-5:]]==[b'm',b'l',b'l',b'l',b'h']
            del paths[-5:]
            removed+=1
        else:paths.append((args,k))
    assert removed==2636
    stream.operations=paths
    cfull.replace_contents(stream)
    cfull.merge_page(PdfReader(WK/'C_data.pdf').pages[0])
    solo=PdfWriter()
    top,bottom=99.9,153.35
    single=solo.add_blank_page(width=180*mm,height=(bottom-top)*mm)
    single.merge_transformed_page(cfull,Transformation().translate(0,(bottom-HEIGHT)*mm))
    solo.add_metadata({'/Title':'Panel C | Candidate library and training records'})
    single.compress_content_streams()
    solo.write(OUT/'Panel_C.pdf')

    from pypdf.generic import TextStringObject
    bg=writer.add_page(PdfReader(WK/'B_map.pdf').pages[0])
    stream=bg.get_contents()
    ops=[];changed=0
    for a,k in stream.operations:
        if k==b'TJ':
            txt=''.join(str(e) for e in a[0] if isinstance(e,str))
            if txt.startswith(('Candidate library','138 Foldseek')):
                changed+=1
                continue
            if txt=='Mixed (529)':
                changed+=1
                continue
        ops.append((a,k))
    assert changed==3
    stream.operations=ops
    bg.replace_contents(stream)
    b=Fig(WK/'B_data.pdf',HEIGHT)
    b.label(1.1,47.3,'A',12.2,True,align='left')
    b.label(80.8,47.3,'Candidate library (2,660)',10.2,True)
    b.label(80.8,51.25,'138 Foldseek clusters',8.35)
    inset(b,847*U)
    b.label(73.05,96.76,'Mixed (528)',7.4,False,align='left')
    b.finish()
    bg.merge_page(PdfReader(WK/'B_data.pdf').pages[0])
    both=PdfWriter()
    top=43.6
    page=both.add_blank_page(width=180*mm,height=(bottom-top)*mm)
    for src in [bg,cfull]:
        page.merge_transformed_page(src,Transformation().translate(0,(bottom-HEIGHT)*mm))
    page.compress_content_streams()
    both.add_metadata({'/Title':'Candidate library and observed activity | Panels A and B'})
    both.write(OUT/'Panels_BC.pdf')
make_figure()
