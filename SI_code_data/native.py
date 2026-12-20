"""Figure S9. Run from the SI source directory with ReportLab and lxml.
All atom positions in points, y increasing down. PDF and CDXML share atom, bond and arrow records."""
from pathlib import Path
from math import sqrt,hypot
from itertools import count
from lxml import etree as X
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
for key,name in zip(('a','b','i'),('arial','arialbd','ariali')):
    fm.registerFont(TTFont(key,name+'.ttf'))
W,H=520,505
L=19
q=L*sqrt(3)/2
f=10.5
lw=.87
out=Path('fig')
out.mkdir(exist_ok=True)
c=Canvas('fig/native1.pdf',pagesize=(W,H),invariant=1)
c.setTitle('Figure S9. Fig. S9. Enzyme reactions and acetophenone reduction')
c.setLineWidth(lw)
c.setLineCap(1)
nums=count(3)
def idn():return str(next(nums))
offset=0
def nums2(*args):return ' '.join('%.3f'%(i+(offset if k%2 else 0)) for k,i in enumerate(args))
def add(e,tag,**a):return X.SubElement(e,tag,id=idn(),**a)
root=X.Element('CDXML',Name='Fig. S9. Enzyme reactions and acetophenone reduction',BoundingBox=nums2(0,0,W,H),
    LabelFont='3',LabelSize=str(f),LabelFace='96',CaptionFont='3',CaptionFace='0',CaptionSize='10',
    BondLength=str(L),BondSpacing='15',ChainAngle='120',LineWidth=str(lw),BoldWidth='3.6',
    HashSpacing='2.0',MarginWidth='1.45',ShowAtomStereo='no',ShowBondStereo='no',FractionalWidths='yes')
colors=X.SubElement(root,'colortable')
for col in ('1','0'): X.SubElement(colors,'color',r=col,g=col,b=col)
X.SubElement(X.SubElement(root,'fonttable'),'font',id='3',charset='iso-8859-1',name='Arial')
p=X.SubElement(root,'page',id='2',BoundingBox=nums2(0,0,W,H),Width=str(W),Height=str(H),WidthPages='1',HeightPages='1',PrintTrimMarks='no')
def line(x,y,u,v):c.line(x,H-y,u,H-v)
def poly(*points):
    path=c.beginPath()
    path.moveTo(points[0][0],H-points[0][1])
    for x,y in points[1:]:path.lineTo(x,H-y)
    path.close()
    c.drawPath(path,fill=1,stroke=0)
def text(x,y,s,sz=10,face=0,align='center',parent=None):
    # A caret introduces a superscript, underscores delimit italic stereodescriptors.
    pieces=[]
    for i,part in enumerate(s.split('_')):
        for j,word in enumerate(part.split('^')):
            k=2 if i%2 and parent is None else face
            ft=['a','b','i'][k]
            size=sz*(.72 if j else 1)
            if word:pieces.append((word,ft,size,64 if j else k,fm.stringWidth(word,ft,size),.45*sz if j else 0))
    if s=='CO₂ loss':
        pieces=[(w,'a',sz*k,face,fm.stringWidth(w,'a',sz*k),dy) for w,k,face,dy in [('CO',1,0,0),('2',.72,32,-.2*sz),(' loss',1,0,0)]]
    width=sum(r[4] for r in pieces)
    start=x-width/2 if align=='center' else x
    base=y+sz*.35
    t=add(p if parent is None else parent,'t',p=nums2(x,base),BoundingBox=nums2(start,base-.87*sz,start+width,base+.22*sz),Justification=align.capitalize())
    if parent is None:t.set('InterpretChemically','no')
    else:t.set('LabelAlignment','Left')
    for word,ft,size,style,w,dy in pieces:
        X.SubElement(t,'s',font='3',face=str(style if parent is None or style==64 else 96),color='3',size=str(sz)).text=word.replace('−','-')
        c.setFont(ft,size)
        c.drawString(start,H-base+dy,word)
        start+=w
def arrow(x,u,y,s,below=None):
    item=add(p,'graphic',GraphicType='Line',BoundingBox=nums2(u,y,x,y),ArrowType='FullHead',HeadSize='800',LineWidth='0.9')
    line(x,y,u-2,y)
    poly((u,y),(u-8,y-2.25),(u-6.3,y),(u-8,y+2.25))
    text((x+u)/2,y-11,s,9.6)
    if below:text((x+u)/2,y+11,below,9.6)
    return item.get('id')
def mol(nodes,edges):
    xs=[x for x,y,t in nodes]
    ys=[y for x,y,t in nodes]
    fr=add(p,'fragment',BoundingBox=nums2(min(xs)-8,min(ys)-7,max(xs)+11,max(ys)+7))
    ids=[]
    for x,y,t in nodes:
        n=add(fr,'n',p=nums2(x,y))
        ids.append(n.get('id'))
        if not t:continue
        symbol='N' if t.startswith('N') else 'O' if t=='oxide' else (t.strip('H')[0] if t!='H' else t)
        if symbol=='R':
            n.set('NodeType','GenericNickname')
            n.set('GenericNickname',t)
        else:
            n.set('Element',{'O':'8','P':'15','S':'16','H':'1','Z':'30','N':'7'}[symbol])
            n.set('NumHydrogens',str(int(t in ['OH','HO','HS','HO^−'])))
            if '−' in t or t=='oxide':n.set('Charge','-1')
            if '+' in t:n.set('Charge','2' if symbol=='Z' else '1')
            if symbol=='N':n.set('NumHydrogens','2' if t=='NH2' else '3')
        dx=fm.stringWidth('Zn' if symbol=='Z' else symbol,'a',f)/2
        if t in ['HO','HS','HO^−']:dx+=fm.stringWidth('H','a',f)
        if t in ('R1','R2'):
            text(x-dx,y,'R^'+t[1],f,align='left',parent=n)
        elif t=='NH2':
            text(x-dx,y,'NH',f,align='left',parent=n)
            z=n.find('t')
            X.SubElement(z,'s',font='3',face='32',size=str(f),color='3').text='2'
            c.setFont('a',7.4);c.drawString(x+11.5,H-y-5.6,'2')
        elif t=='oxide':
            text(x-dx-5,y,'^−_O',f,align='left',parent=n)
        else:text(x-dx,y,t,f,align='left',parent=n)
    for i,j,kind in edges:
        b=add(fr,'b',B=ids[i],E=ids[j])
        x,y,a=nodes[i]
        u,v,d=nodes[j]
        length=hypot(u-x,v-y)
        h,k=(u-x)/length,(v-y)/length
        def point(t,z=0):return x+t*h-z*k,y+t*k+z*h
        start=5.55 if a else 0
        end=length-(5.62 if d else 0)
        if kind=='ring':
            b.set('Order','2');b.set('DoublePosition','Right')
            line(*point(0),*point(length));line(*point(1.9,2.8),*point(length-1.9,2.8))
        elif kind=='=':
            b.set('Order','2')
            b.set('DoublePosition','Center')
            if a==d=='':
                line(*point(0),*point(length))
                line(*point(1.6,2.84),*point(length-1.6,2.84))
            else:
                for z in (-1.42,1.42):line(*point(start,z),*point(end,z))
        elif kind=='w':
            b.set('Display','WedgeBegin')
            poly(point(0,-.37),point(0,.37),point(end,1.95),point(end,-1.95))
        elif kind=='h':
            b.set('Display','WedgedHashBegin')
            for l in range(7):
                t=1.0+(end-1)*l/6
                z=.15+.25*l
                line(*point(t,z),*point(t,-z))
        else:line(*point(start),*point(end))
    return fr.get('id')
def heading(letter,title,y):
    text(3,y,letter,14,1,'left')
    text(23,y,title,12,1,'left')
def steps(mols,arrows):
    scheme=add(p,'scheme')
    for a,b,ar in zip(mols,mols[1:],arrows):
        add(scheme,'step',ReactionStepReactants=' '.join(a),ReactionStepProducts=' '.join(b),ReactionStepArrows=ar)
def lactyl(x,y,stage):
    n=[(x-2*q,y,''),(x-q,y-L/2,''),(x-q,y-1.5*L,'OH'),(x,y,''),(x+q,y-L/2,'O^−' if stage==2 else 'S')]
    e=[(0,1,''),(1,2,'w'),(1,3,''),(3,4,'')]
    if stage==1:
        n.extend([(x-L/2,y+q,'oxide'),(x+L/2,y+q,'OH')])
        e.extend([(3,5,''),(3,6,'')])
    else:
        n.append((x,y+L,'O'))
        e.append((3,5,'='))
    if stage!=2:
        n.append((x+2*q,y,'R'))
        e.append((4,len(n)-1,''))
    return mol(n,e)

from math import cos,sin,pi
def phen(x,y):
    return [(x+L*cos(i*pi/3),y+L*sin(i*pi/3),'') for i in range(6)],[(i,(i+1)%6,'ring' if i%2==0 else '') for i in range(6)]
def finish(j):
    c.showPage();c.save()
    (out/('native%d.cdxml'%j)).write_bytes(X.tostring(root,xml_declaration=True,encoding='UTF-8',doctype='<!DOCTYPE CDXML>'))
def restart(j,h):
    global c,H
    H=h
    for tag in list(p):p.remove(tag)
    root.set('BoundingBox',nums2(0,0,W,H));p.set('BoundingBox',nums2(0,0,W,H));p.set('Height',str(H))
    c=Canvas('fig/native%d.pdf'%j,pagesize=(W,H),invariant=1)
    c.setLineWidth(lw);c.setLineCap(1)
def cleavage(y,rna):
    # R1 and R2 denote the two RNA fragments. R is para-nitrophenyl in A.
    def fragment(x,product):
        n=[(x,y,'P'),(x,y-L,'O'),(x,y+L,'O^−'),(x-L,y,'HO' if product else 'O'),(x+L,y,'O' if rna else 'O^−')]
        e=[(0,1,'='),(0,2,''),(0,3,''),(0,4,'')]
        if not product:
            e.append((3,len(n),''));n.append((x-L-q,y-L/2,'R1' if rna else 'R'))
        if rna:
            e.append((4,len(n),''));n.append((x+L+q,y-L/2,'R2'))
        return mol(n,e)
    a=fragment(92,False)
    b=mol([(312,y,'R1' if rna else 'R'),(336,y,'OH')],[(0,1,'')])
    d=fragment(432,True)
    text(375,y,'+',13)
    ar=arrow(161,271,y,'Hydrolysis','at phosphorus')
    steps([[a],[b,d]],[ar])
    text(87,y+48,'Pre-tRNA' if rna else '4-Nitrophenyl phosphate',10.4)
    text(329,y+48,'Mature tRNA' if rna else '4-Nitrophenol',10.4)
    text(436,y+48,'5′-Phosphorylated trailer' if rna else 'Phosphate',10.4)
heading('A','YcdX phosphatase (1M65)',10)
cleavage(71,False)
text(87,134,'R = 4-nitrophenyl',9.8)

def shift(y):
    global offset
    offset=y
    c.translate(0,-y)
offset=0
shift(150)
heading('B','Glyoxalase II (Q04RQ6)',10)
s=lactyl(73,75,0)
t=lactyl(260,75,1)
la=lactyl(420,75,2)
text(460,71,'+',13)
g=mol([(480,71,'HS'),(499,71,'R')],[(0,1,'')])
a1=arrow(133,199,71,'Hydroxide','addition')
a2=arrow(320,369,71,'C–S cleavage')
steps([[s],[t],[la,g]],[a1,a2])
text(73,122,'_S_-D-lactoylglutathione',10.4)
text(260,122,'Tetrahedral intermediate',10.4)
text(443,122,'D-Lactate + glutathione',10.4)
def phosphate(n,e,idx=None):
    i=len(n)
    anchor=idx if idx is not None else (6 if i==10 else i-1)
    x,y,_=n[anchor]
    u,v=x+q,y-L/2
    n.extend([(u,v,'P'),(u-L/2,v-q,'O'),(u+q,v-L/2,'O^−'),(u+L/2,v+q,'O^−')])
    e.extend([(anchor,i,''),(i,i+1,'='),(i,i+2,''),(i,i+3,'')])
    return mol(n,e)
def sugar(x,y,bond):
    n=[(x+i*q,y-(i%2)*L/2,['HO','','','','','','O'][i]) for i in range(7)]
    n.extend([(x+2*q,y+L,'O'),(x+3*q,y-1.5*L,'OH'),(x+4*q,y+L,'OH')])
    e=[(j,j+1,'') for j in range(6)]+[(2,7,'='),(3,8,'w'),(4,9,bond)]
    return phosphate(n,e)
heading('C','L-Ribulose-5-phosphate 4-epimerase (1JDI)',159)
lr=sugar(16,249,'h')
dx=sugar(373,249,'w')
def intermediates():
    x,y=260,204
    en=mol([(x-L*.5-q,y-q,'HO'),(x-L*.5,y-q,''),(x,y,''),(x+L,y,''),(x+1.5*L,y-q,'OH'),(x-L/2,y+q,'O^−')],
        [(0,1,''),(1,2,''),(2,3,'='),(3,4,''),(2,5,'')])
    zn=mol([(218,y+q,'Zn^2+')],[])
    add(p,'graphic',GraphicType='Line',BoundingBox=nums2(244,y+q,233,y+q),LineType='Dashed')
    c.setDash(1.5,2)
    line(233,y+q,244,y+q)
    c.setDash()
    text(260,242,'+',13)
    x,y=231,285
    al=phosphate([(x-q,y-L/2,'H'),(x,y,''),(x,y+L,'O'),(x+q,y-L/2,''),(x+2*q,y,'O')],
        [(0,1,''),(1,2,'='),(1,3,''),(3,4,'')])
    return en,al
en,al=intermediates()
b1=arrow(159,206,245,'Retro-aldol','cleavage')
b2=arrow(311,355,245,'Aldol','addition')
steps([[lr],[en,al],[dx]],[b1,b2])
for mid,lab,conf in [(83,'L-Ribulose 5-phosphate','(3_S_,4_S_)'),(439,'D-Xylulose 5-phosphate','(3_S_,4_R_)')]:
    text(mid,326,lab,10.4)
    text(mid,340,conf,10.2)
text(260,326,'Zn-bound enolate and',10.4)
text(260,340,'glycolaldehyde phosphate',10.4)

finish(1)
offset=0
restart(2,495)

def backbone(x,y,atoms):
    return [(x+i*q,y-i%2*L/2,t) for i,t in enumerate(atoms)],[(i,i+1,'') for i in range(len(atoms)-1)]
def branch(n,e,i,t,bond):
    x,y,_=n[i];e.append((i,len(n),bond));n.append((x,y+(-L if i%2 else L),t))
heading('D','L-Rhamnulose-1-phosphate aldolase (9DGH parent)',10)
# Methyl end at left. The carbonyl is C2.
n,e=backbone(21,80,['','','','','','','O'])
for i,bond in [(1,'h'),(2,'w'),(3,'w'),(4,'=')]:branch(n,e,i,'O' if i==4 else 'OH',bond)
a=phosphate(n,e,6)
n,e=backbone(252,80,['','','','H'])
branch(n,e,1,'OH','h');branch(n,e,2,'O','=')
b=mol(n,e)
text(333,77,'+',14)
n,e=backbone(373,80,['HO','','','','O'])
branch(n,e,2,'O','=')
d=phosphate(n,e,4)
steps([[a],[b,d]],[arrow(168,232,76,'Retro-aldol','cleavage')])
for mid,label in [(86,'L-Rhamnulose 1-phosphate'),(275,'(_S_)-Lactaldehyde'),(416,'Dihydroxyacetone phosphate')]:text(mid,127,label,10.4)
heading('E','4-Phosphooxy-L-threonine dehydrogenase (1PS6)',168)
def pdxa(x,y,j):
    n,e=backbone(x,y,['HO','','','','','O'] if j<2 else ['NH2','','','','O'])
    if j!=2:
        branch(n,e,1,'O','=')
        branch(n,e,2,'NH2','h')
        branch(n,e,3,'OH' if not j else 'O','h' if not j else '=')
    else:
        n[0]=(x+q,y-L*1.5,'NH2')
        branch(n,e,2,'O','=')
    return phosphate(n,e,4 if j==2 else 5)
s=pdxa(17,239,0);t=pdxa(208,239,1);z=pdxa(402,239,2)
ar=arrow(139,187,234,'Oxidation','NAD^+')
br=arrow(332,379,234,'CO₂ loss')
steps([[s],[t],[z]],[ar,br])
for mid,label in [(74,'4-Phosphooxy-L-threonine'),(259,'2-Amino-3-oxo intermediate'),(450,'Aminoacetone phosphate')]:text(mid,291,label,10.4)
heading('F','Putative RNase Z (Q49744)',333)
cleavage(402,True)
text(260,477,'R¹ = tRNA body                    R² = 3′ trailer',10)
finish(2)
restart(3,246)
heading('G','Proposed zinc hydride mechanism in human carbonic anhydrase II',10)
text(10,47,'1   Zinc hydride formation',11,1,'left')
text(247,47,'hCAII–Zn–OH',12)
arrow(304,402,47,'Phenylsilane')
text(460,47,'hCAII–Zn–H',12,1)
text(10,87,'2   Carbonyl reduction',11,1,'left')
def species(x,y,group):
    n,e=phen(x,y)
    n.extend([(x+L+q,y-L/2,''),(x+L+2*q,y,''),(x+L+q,y-1.5*L,group)])
    e.extend([(0,6,''),(6,7,''),(6,8,'=' if group=='O' else '')])
    if group!='O':
        n.append((x+L+q,y+L*.52,'H'))
        e.append((6,9,''))
    return mol(n,e)
a=species(41,149,'O')
b=species(242,149,'O^−')
d=species(442,149,'OH')
steps([[a],[b],[d]],[arrow(111,203,141,'Hydride transfer','from hCAII–Zn–H'),arrow(312,404,141,'Protonation')])
for x,label,desc in [(57,'Acetophenone','Planar carbonyl'),(258,'Alkoxide','Tetrahedral center'),(458,'1-Phenylethanol','Alcohol product')]:
    text(x,186,label,11.4,1)
    text(x,204,desc,10.5)
text(259,233,'The scheme omits ancillary ligands, silicon-containing products and product stereochemistry.',10)
finish(3)
