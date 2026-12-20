from pathlib import Path
import csv,json,re,math
P,T,D=[json.load(open(f+'.json',encoding='utf8')) for f in ('text','tables','metadata')]
P=[v.replace('Table S8','Table S4b').replace('Table S9','Table S4c').replace('Table S4.','Table S4a.') for v in P]
P[208]=P[208].replace('Entries 01–25 follow the order of Table S7. ','')
T[6][0][-1]='Count'
T[4][0][2]='Included'
def read(name):return list(csv.DictReader(next(Path('data').glob(name+'*.csv')).open(encoding='utf-8-sig')))
def esc(s):
 s=str(s).replace('⌊','floor(').replace('⌋',')').replace('∶',':').replace('⁻¹','⁻¹').replace('₅₆₂','562').replace('₅₉₅','595').replace('₅','5').replace('₀','0').replace('₂','2').replace('₁','1').replace('⁻¹','−1').replace('⁻³','−3').replace(' ',' ').replace('≥',r'≥').replace('\n',' ')
 return re.sub(r'([&%$#_{}])',r'\\\1',s)
tex=[]
w=tex.append
w(r'''\documentclass[10pt,a4paper]{article}
\usepackage{graphicx,booktabs,fontspec,amsmath,xcolor,hyperref}
\IfFileExists{times.ttf}{\setmainfont{times.ttf}[BoldFont=timesbd.ttf,ItalicFont=timesi.ttf,BoldItalicFont=timesbi.ttf]\setsansfont{arial.ttf}[BoldFont=arialbd.ttf]\setmonofont{consola.ttf}}{\setmainfont{TeX Gyre Termes}\setsansfont{TeX Gyre Heros}\setmonofont{Latin Modern Mono}}
\setlength{\textwidth}{415.25bp}\setlength{\textheight}{686bp}
\setlength{\oddsidemargin}{18.02bp}\setlength{\topmargin}{4.8bp}
\setlength{\headheight}{0pt}\setlength{\headsep}{0pt}\setlength{\topskip}{11bp}
\setlength{\footskip}{15.5bp}
\hypersetup{hidelinks,pdftitle={Supplementary Information}}
\setlength{\parindent}{0pt}\setlength{\parskip}{0pt}
\setlength{\heavyrulewidth}{1.55bp}\setlength{\lightrulewidth}{1.35bp}
\setlength{\aboverulesep}{1.2bp}\setlength{\belowrulesep}{1.2bp}
\pagenumbering{arabic}
\makeatletter
\def\ps@si{\let\@oddhead\@empty\let\@evenhead\@empty
\def\@oddfoot{\hfil\normalfont\fontsize{9bp}{11bp}\selectfont\hyperlink{home}{\thepage}\hfil}\let\@evenfoot\@oddfoot}
\makeatother
\pagestyle{si}
\newcommand{\bodyfont}{\fontsize{11.04bp}{23.25bp}\selectfont}
\newcommand{\head}[1]{\par{\bfseries\fontsize{12bp}{23.25bp}\selectfont #1\par}\nobreak}
\newcommand{\sub}[1]{\par\addvspace{4bp}{\bfseries\fontsize{11.04bp}{18bp}\selectfont #1\par}\nobreak}
\newcommand{\sectionnameSI}[1]{\par{\bodyfont\bfseries #1\par}\nobreak}
\newcommand{\bodytext}[1]{\par{\bodyfont\hspace*{19.8bp}#1\par}}
\newcommand{\note}[1]{\par{\bodyfont #1\par}\nobreak\addvspace{7bp}}
\newcommand{\tabtitle}[2]{\par\addvspace{6bp}{\bodyfont\bfseries Table #1. #2.\par}\nobreak\addvspace{1bp}}
\newcommand{\legend}[3]{\par\nobreak\addvspace{6bp}{\bodyfont\textbf{Fig. #1. #2.} #3\par}}
\newcommand{\tocrow}[3]{\noindent\hyperlink{#1}{\hbox to\linewidth{#2#3\kern2bp\cleaders\hbox to 2.8bp{\hss.\hss}\hfill\kern3bp\pageref*{pg#1}}}\par}
\newcommand{\bibitemSI}[2]{\par{\fontsize{9.96bp}{14.2bp}\selectfont\interlinepenalty=10000\hangindent=36bp\hangafter=1\makebox[36bp][l]{#1}#2\par}}
\raggedbottom\sloppy\hyphenpenalty=2000
\newcommand{\ratioSI}[2]{\begingroup\fontsize{11bp}{13bp}\selectfont\begin{tabular}[c]{@{\hskip 5pt}c@{\hskip 5pt}}#1\\[-1pt]\hline #2\end{tabular}\endgroup}
\newcommand{\caSI}[1]{\textit{C}\textsubscript{\textit{#1}}}
\begin{document}\bodyfont\hypertarget{home}{}\pdfbookmark[0]{Table of Contents}{contents}
\begingroup\setlength{\topskip}{16.58bp}
{\centering\fontsize{15.96bp}{19bp}\selectfont Supplementary Information\par}''')
toc=[]
seen=set()
leaf=0
def register(kind,n,title):
 tag=kind+str(n)
 if tag in seen:return
 seen.add(tag)
 if n:
  label=('Fig.' if kind=='Figure' else 'Table')+' S'+str(n)
  short={'Table6':'Amino acid sequences of TestSet-1',}.get(tag,title)
  w(r'\pdfbookmark[2]{'+esc(label+'. '+short)+'}{nav'+tag+'}')
def body(x):w(r'\bodytext{'+esc(x)+'}')
def head(x):
 mt=re.fullmatch(r'Supplementary Table S(\d+[abc]?)( \(continued\))?\. (.*)',x)
 if mt:
  number=mt[1];tag='Table'+mt[1]
  suffix=r' \textit{(continued)}' if tag in seen else ''
  register('Table',number,mt[3])
  w(r'\tabtitle{S'+mt[1]+suffix+'}{'+esc(mt[3])+'}')
 elif not x.startswith('Supplementary Figure '):
  if re.match(r'^\d   ',x):x=x[0]+'.  '+x[4:]
  w(r'\head{'+esc(x)+'}')
def sub(x):w(r'\sub{'+esc(x)+'}')
def note(*xs):
 for x in xs:
  val=esc(P[x] if type(x)==int else x)
  for fn,_ in files:
   if fn.endswith('.xlsx'):val=val.replace(fn,r'\href{run:'+fn+r'}{\underline{'+fn+'}}')
  w(r'\note{'+val+'}')
def page(title,key=''):
 global leaf
 leaf+=1
 w(r'\clearpage\hypertarget{leaf%d}{}\label{pgleaf%d}'%(leaf,leaf))
 if key:w(r'\hypertarget{'+key+r'}{}')
 if key in chapters:
  name=chapters[key]
  toc.append(r'{\bfseries\tocrow{leaf%d}{}{%s}}'%(leaf,esc(name)))
  w(r'\pdfbookmark[0]{'+esc(name)+'}{b'+key+'}')
  head(name)
 if key in sections:
  name=sections[key]
  toc.append(r'\tocrow{leaf%d}{\hskip11.04bp}{%s}'%(leaf,esc(name)))
  w(r'\pdfbookmark[1]{'+esc(name)+'}{sec'+key+'}')
  w(r'\sectionnameSI{'+esc(name)+'}')
 if key not in chapters or title.startswith('Supplementary Table'):head(title)
def caption(num,title,desc=''):
 register('Figure',int(num.split()[0][1:]),title)
 w(r'\legend{'+esc(num).replace('(continued)',r'\textit{(continued)}')+'}{'+esc(title)+'}{'+esc(desc)+'}')
def fig(f,h=400,width=416.7):
 f='i%d.png'%f if type(f)==int else f+'.pdf'
 w(r'{\centering\includegraphics[width='+str(width)+'pt,height='+str(h)+r'pt,keepaspectratio]{fig/'+f+r'}\par}')
def table(rows,fmt=None,sz=9.96,stretch=1.48):
 if type(rows)==int:rows=T[rows]
 fmt=fmt or 'l'+'r'*(len(rows[0])-1)
 if fmt in ('lrrr','lrrrr','lrrrrrrr','llrl'*2,'lrrrrrr','rlrrrrrrrrrr','lrrrrrrr','lrrrrr','lllrrrr','lrr'*3):
  fmt='c'*len(fmt)
 w(r'\par\addvspace{5bp}{\fontsize{'+str(sz)+'}{'+str(sz+2)+r'}\selectfont\renewcommand{\arraystretch}{'+str(stretch)+r'}\setlength{\tabcolsep}{2.25pt}\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+fmt+r'@{}}\toprule')
 for i,r in enumerate(rows):
  if i>1 and rows[0][0]=='Cluster':
   if r[0]==rows[i-1][0]:r=['']*4+r[4:]
   else:w(r'\addlinespace[0.35pt]')
  cells=[r'\textbf{'+esc(c)+'}' if not i else esc(c) for c in r]
  if i and 'p{' in fmt and fmt.count('p{')==1:
   col=fmt.index('p')
   cells[col]=r'\raggedright '+cells[col]
  w(' & '.join(cells)+r'\\'+(r'\midrule' if not i else ''))
 w(r'\bottomrule\end{tabular*}\par}')
title=esc(P[1]).replace(' and prediction',r'\\and prediction')
w(r'\vspace{48.7bp}{\centering\fontsize{14.04bp}{18bp}\selectfont\bfseries '+title+r'\par}\vspace{11bp}')
w(r'{\fontsize{10.56bp}{15.5bp}\selectfont '+esc(P[2])+r'\textsuperscript{*}\par}')
w(r'{\centering\fontsize{9.96bp}{15.5bp}\selectfont *Corresponding author. Email: \href{mailto:ludiannan@tsinghua.edu.cn}{ludiannan@tsinghua.edu.cn}\par}')
w(r'\vspace{23.5bp}{\fontsize{12bp}{15bp}\selectfont\bfseries Table of Contents\par}\vspace{14bp}')
w(r'\fontsize{11.04bp}{23.25bp}\selectfont')
w('@@CONTENTS@@')
w(r'\endgroup')
def link(fn,title):
 w(r'\par\addvspace{5bp}{\bodyfont\href{run:'+fn+r'}{\underline{'+esc(title)+r'}}\par}')
files=[('Library.xlsx','Candidate sequences and EC annotations. The PDB sheet lists 1,263 structures and the AlphaFold sheet lists 2,635 models.'),('Proteins.xlsx','Protein identities, training protein functions and source organisms, activity labels and concentrations'),('Assays.xlsx','GC standards, T, R and S peak areas for each injection and paired assay results'),('Features.xlsx','Unscaled descriptor matrix (128 proteins × 118 features)'),('Models.xlsx','Model configurations (1,440 per training set), Fig. 5 scores, predictions, ablation and activity associations for 128 proteins'),('SI_code_data.zip','Analysis code, source data and LaTeX files')]
files.append(('GC_raw.zip','Original GC–FID acquisitions (270 files), file manifest and retention times for the 21 calibration standards'))
files.append(('GC_traces.pdf','Indexed GC–FID chromatograms for all 270 acquisitions, including the 183 runs assigned to the 25 TestSet-1 proteins, blanks and standards'))
chapters={'criteria':'1. Structure-based enzyme mining','seq':'2. Experimental validation','models':'3. Model training','compare':'4. Model performance and feature analysis','refs':'References','files':'Supplementary files'}
sections={'criteria':'1.1 Screening of experimental structures and predicted models','map':'1.2 Selection of TestSet-1','classes':'1.3 Enzyme classification by cluster and sequence',
'seq':'2.1 Protein identities and amino acid sequences','reg':'2.2 Protein electrophoresis and quantification',
'gc':'2.3 Gas chromatography and calibration','yield':'2.4 Apparent yield and enantiomeric excess','traces':'2.5 Chromatograms by protein and preparation','native':'2.6 Native reactions and ketone reduction',
'models':'3.1 Training datasets and activity labels','inputs':'3.2 Structural descriptors','dev':'3.3 Classifier selection',
'compare':'4.1 Classification performance and threshold choice','assoc':'4.2 Feature contributions and associations with activity'}
page('','criteria')
body('Each record was counted once, at the first failed check or at retention (R). Both screens used the same chain length limit (L). The PDB screen used deposited metal coordinates, whereas the AlphaFold screen used geometry and local confidence.')
head('Supplementary Table S1. Screening criteria for the candidate library')
note('The PDB worksheet in Library.xlsx lists all 1,263 entries that passed the initial geometry screen. Of these, 1,125 passed all checks and represented 603 distinct sequences.')
sub('A. Protein Data Bank [1]')
screen=['Code','Review','Outcome definition','Excluded','Remaining']
table([screen,
['S','Source','Bacterial entries with deposited zinc.','—','7,812'],
['G','Initial geometry','At least three distinct histidines within 3.2 Å of a single zinc ion.','6,549','1,263'],
['M','Metal identity','Exclude sites with a competing metal within 5 Å of the candidate site.','21','1,242'],
['A','Assembly','At least one biological assembly must contain a zinc ion coordinated by three distinct histidines from bacterial chains. Count only atoms with positive occupancy. Exclude annotated tags and runs of five or more histidines overlapping the first or last 30 residues. Accept Zn–N distances of 1.8–2.6 Å. Distances above 2.6 Å and up to 2.8 Å require a deposited metal contact agreeing within 0.08 Å.','60','1,182'],
['L','Chain length','At least one site must still qualify when each donor chain is limited to 550 residues.','57','1,125'],
['R','Retained','Structures entering sequence deduplication.','—','1,125']],'llp{209pt}rr',9.96,1.44)
page('Supplementary Table S1 (continued). Screening criteria for the candidate library')
sub('B. UniProt and AlphaFold [2, 3]')
note('Library.xlsx lists the 2,635 UniProtKB entries with AlphaFold models that met all criteria.')
table([screen,
['S','Source','Reviewed bacterial UniProt entries with the Zinc keyword (KW-0862).','—','19,801'],
['V','Availability','A linked AlphaFold model was available.','41','19,760'],
['G','Initial geometry','Three histidines in one chain had all three imidazole ring centroids within 8.0 Å of one another.','13,395','6,365'],
['L','Chain length','The chain contained at most 550 residues.','1,419','4,946'],
['D','Distance','The three pairwise distances between ring centroids were each at most 6.0 Å.','2,085','2,861'],
['Q','Confidence','At least one qualifying triplet had pLDDT ≥90 at each histidine.','226','2,635'],
['R','Retained','Models entering sequence deduplication.','—','2,635']],'llp{209pt}rr',9.96,1.44)
afmap=read('Data1g')
assert len(set(x['Representative accession'] for x in afmap if x['Representative source']=='PDB'))==26
assert len(set(x['Representative accession'] for x in afmap if x['Representative source']=='AF'))==2057

w(r'\bigskip')
sub('C. Combined library after sequence deduplication')
note('We counted identical amino acid sequences once. When both sources contained the same sequence, the PDB structure represented it in the library. The two sets shared 26 sequences.')
table([['Source','Records passing','Distinct sequences','Added to library'],['PDB','1,125','603','603'],['UniProtKB / AlphaFold','2,635','2,083','2,057'],['Combined','3,760','2,660','2,660']],'lrrr',9.96,1.4)
page('Supplementary Figure S1. Structural clusters and observed activity','map')

w(r'\medskip')
fig('Panels_BC',315)
tested=[r for r in read('Data1e') if r['TestSet-1 accession']]
assert len(tested)==24 and len({r['Initial cluster'] for r in tested})==23 and len({r['Panel C cluster'] for r in tested})==21

assert len(set(x['Panel C cluster'] for x in read('Data1e')))==138
caption('S1','Structural clusters and experimental validation of TestSet-1','(A) Each tile represents one of 138 structural clusters [4] and is scaled to its sequence count, as in main Fig. 2B. (B) We randomly selected 24 candidates from cluster representatives across EC categories. On the map, 19 clusters contain one tested candidate each, one contains two and one contains three. Experimental assays identified seven active (green) and 17 inactive (red) candidates. Grey dots indicate the other 2,636 sequences. The positive control 9LIN lies outside the library. All 25 TestSet-1 labels were withheld during model development. The insets show the training sets.')

w(r'\medskip')
page('Supplementary Table S2. EC classification of the 2,660 library sequences','classes')
from collections import Counter
ecrows=read('Data1f')
lib=read('Data1e')
tiles={}
for r in ecrows:tiles.setdefault(r['Cluster'],r)
assert len(tiles)==138 and sum(int(r['Sequences']) for r in ecrows)==len(lib)==2660
tb=[['EC category','Clusters','By cluster, n (%)','By sequence, n (%)']]
for code,name in zip(['1','2','3','4','5','6','7','Multiple','Unannotated'],['1   Oxidoreductases','2   Transferases','3   Hydrolases','4   Lyases','5   Isomerases','6   Ligases','7   Translocases','Mixed','No EC annotation']):
 label={'Multiple':'Mixed','Unannotated':'No EC'}.get(code,'EC '+code)
 group=[r for r in tiles.values() if r['Panel B group']==label]
 n=sum(int(r['Cluster size']) for r in group)
 rows=[r for r in lib if r['EC class']==code]
 m=len(rows)
 tb.append([name,len(group),f'{n:,} ({n/26.6:.2f})',f'{m:,} ({m/26.6:.2f})'])
note('Both columns report percentages of the 2,660 sequences. In the cluster count, each sequence takes the EC category of its tile in Fig. S1A (main Fig. 2B). In the sequence count, it retains its own annotation. Mixed indicates a cluster with heterogeneous annotations or a protein with more than one EC class, respectively.')
table(tb+[['Total',138,'2,660 (100.00)','2,660 (100.00)']],'lrrr',11.04,1.76)

rank={k:'%03d'%(i+1) for i,k in enumerate(sorted(tiles,key=lambda k:(-int(tiles[k]['Cluster size']),k)))}
parts=[]
for k in rank:
 rows=[r for r in ecrows if r['Cluster']==k]
 assert sum(int(r['Sequences']) for r in rows)==int(rows[0]['Cluster size'])
 if not parts or len(parts[-1])+len(rows)>(45 if len(parts)<5 else 38):parts.append([])
 parts[-1]+=rows
print('Cluster pages',list(map(len,parts)))
for ix,part in enumerate(parts):
 page('Supplementary Table S3'+(' (continued)' if ix else '')+'. EC annotations by cluster (138 clusters)','cluster' if not ix else '')
 tb=[['Cluster','Size','% of library','Category','EC annotation','Sequences','% of cluster']]
 for r in part:
  tb.append([rank[r['Cluster']],r['Cluster size'],'%.2f'%float(r['Cluster % of library']),r['Panel B group'],r['EC annotation set'],r['Sequences'],'%.2f'%float(r['% of cluster'])])
 if ix==0:note('Clusters are ranked by size, with ties ordered by original identifier. Each row gives the frequency of an EC annotation or combination within that cluster. Library percentages use all 2,660 sequences.')
 table(tb,'lrrllrr',9.6,1.09 if ix==0 else 1.15)

page('Supplementary Table S4. EC annotations by sequence (n = 2,660)','library')
ecsets=[set(r['EC numbers'].split(', '))-{''} for r in lib]
freq=Counter(k for codes in ecsets for k in codes)
assert len(freq)==102 and sum(map(bool,ecsets))==2307 and sum(len(x)>1 for x in ecsets)==58
ordered=sorted(freq,key=lambda k:(-freq[k],k))
ecdetail=[]
for k in ordered:
 h=[r for r,codes in zip(lib,ecsets) if k in codes]
 ecdetail.append([k,len(h),round(len(h)/26.6,5),sum(r['Source']=='PDB' for r in h),sum(r['Source']=='AF' for r in h),sum(bool(r['TestSet-1 accession']) for r in h)])
with open('data/Data1h_EC_2660.csv','w',encoding='utf-8-sig',newline='') as fd:
 wr=csv.writer(fd);wr.writerow(['EC annotation','Sequences','Percent of 2660','PDB','AlphaFold','Tested']);wr.writerows(ecdetail)
tb=[['EC number','n','% of 2,660']*3]
for j in range(34):
 tb.append(sum([[k,f'{n:,}',f'{pct:.2f}'] for k,n,pct,*rest in ecdetail[j::34]],[]))
note('Of 2,660 sequences, 2,307 had an EC annotation and 353 had none. The 102 distinct EC numbers include 83 complete and 19 partial assignments. A hyphen marks an unspecified level. Each EC number counts once per sequence, so 58 sequences contribute to more than one row.')
table(tb,'lrr'*3,9.96,1.21)
assert sum('-' in k for k in freq)==19

page('','seq')
head('Supplementary Table S5. Protein identities and EC annotations in TestSet-1')
note('Accessions link to the PDB [1] and UniProtKB [3]. A dash denotes an unavailable accession or EC number. A hyphen marks an unspecified EC level. Proteins.xlsx provides the individual records.')
sub('A. Protein identities')
ann=read('Data2c')
assert [r['Protein'] for r in ann]==D['ids']
tb=[['Protein','PDB entity','UniProtKB','Protein name','EC number']]
for r in ann:tb.append([r[k] or '—' for k in ['Protein','PDB entity','UniProt','Protein name','EC']])
table(tb,'lllp{182pt}l',9.1,1.27)

page('Supplementary Table S5 (continued). EC annotations in TestSet-1')
sub('B. EC frequencies and experimental activity')
activity={r['ID']:int(r['archived_label']) for r in read('Data6a')}
from collections import defaultdict
ecgroups=defaultdict(list)
for r in ann:ecgroups[r['EC'] or 'No EC annotation'].append(r['Protein'])
tb=[['EC number','Proteins','n','Active','Inactive']]
for key,names in sorted(ecgroups.items(),key=lambda a:(a[0]=='No EC annotation',-len(a[1]),a[0])):
 n=len(names);na=sum(activity[k] for k in names)
 tb.append([key,', '.join(names),n,na,n-na])
note('Each of the 25 proteins, including the positive control, is counted once. Activity was measured independently of EC annotation (Table S12).')
table(tb+[['Total','',25,8,17]],'lp{203pt}rrr',9.96,1.56)
seq={}
for i in range(14,20):
 for row in T[i]:
  if len(row)==1:
   num,protein,length,*info=[v.strip() for v in row[0].split('\t') if v.strip()]
   assert D['ids'][int(num)-1]==protein
   seq[int(num)]=[protein,length,[]]
  else:seq[int(num)][2].append(row)
assert len(seq)==25
# Break the text only between residues. Widths are Times New Roman capitals in thousandths of an em.
advance=dict(zip('ABCDEFGHIJKLMNOPQRSTUVWXYZ',[722,667,667,722,611,556,722,722,333,389,722,611,889,722,722,556,722,667,556,611,722,722,944,722,722,611]))
for start,end in [(1,4),(5,8),(9,12),(13,17),(18,21),(22,25)]:
 page('Supplementary Table S6'+(' (continued)' if start>1 else '')+'. TestSet-1 amino acid sequences, entries %02d–%02d'%(start,end),'sequences' if start==1 else '')
 if start==1:note('Five constructs include an N-terminal His tag and a TEV cleavage site. The other 20 lack this extension. The core sequences match the PDB entities or UniProtKB records in Table S5.')
 for j in range(start,end+1):
  protein,length,rows=seq[j]
  residues=''.join(''.join(z[1].split()) for z in rows)
  assert int(length.split()[0])==int(rows[-1][-1])==len(residues)
  lines=[''];used=0
  for aa in residues:
   if (used+advance[aa])*11.04>412000:
    lines.append('');used=0
   lines[-1]+=aa;used+=advance[aa]
  assert ''.join(lines)==residues
  if j>start:w(r'\vspace{16bp}')
  w(r'{\bodyfont\raggedright >'+esc(protein)+r'\hfill '+esc(length)+r'\par}')
  w(r'{\bodyfont\raggedright '+r'\\'.join(lines)+r'\par}')

codes=dict(zip(D['codes'],D['ids']));codes.update({'OC':'Empty vector','J2':'P64262','CN':'1JDI (no IPTG)'})
reg=read('Data2a')[:25];plates=read('Data2b')
assert reg[0]['TestSet_ID']=='9LIN'
reg[0].update(mass_kDa='22.899',chain_equivalent_uM='%.2f'%(1000*float(reg[0]['concentration_mg_mL'])/22.899))
page('Supplementary Table S7. Gel labels and protein concentrations','reg')
tb=[['Protein','Label','Panel','Length (aa)','Mass (kDa)','Conc. (mg/mL)','Chains (µM)']]
for r in reg+[read('Data2a')[29]]:
 a=next((a for a in plates if a['sample']==r['code'] and a['date']==r['date']),{})
 sd=a.get('sample_SD_mg_mL')
 warn=' (est.)' if r['code'] in ('A5','J4','H2') else ''
 tb.append([codes[r['code']],r['code'],r['Fig_S2_panels'].replace(' ',', ') or '—',r['length_aa'],r['mass_kDa'],r['concentration_mg_mL']+(' ± '+sd if sd else '')+warn,r['chain_equivalent_uM']])
for lab,code,pan,sample in [('1JDI (no IPTG)','CN','B','C-no IPTG'),('Empty vector','OC','H','OC')]:
 r=next(x for x in plates if x['sample']==sample)
 sd=r['sample_SD_mg_mL']
 ref=next(a for a in reg if a['code']=='C2')
 common=[ref['length_aa'],ref['mass_kDa']] if code=='CN' else ['—','—']
 um='%.2f'%(1000*float(r['concentration_mg_mL'])/float(ref['mass_kDa'])) if code=='CN' else '—'
 tb.append([lab,code,pan,*common,r['concentration_mg_mL']+(' ± '+sd if sd else ''),um])
note('Protein concentrations were obtained from plate-specific calibrations (mean ± SD for replicates). BCA absorbance was measured at 562 nm [5]. Chain concentrations (µM) equal 1,000 times the concentration in mg/mL divided by the reference mass in kDa. Estimates (est.) reflect an assumed standard unit of mg/mL or a reading below the lowest nonzero standard. For CN, this gives a nominal 1JDI equivalent based on total protein. A dash denotes an unavailable value.')
table([r[:2]+r[3:] for r in tb],'llrrrr',10,1.27)
page('Supplementary Figure S2. Protein electrophoresis','gel')
register('Figure',2,'SDS–PAGE of the 25 TestSet-1 proteins')
body('We mixed the protein fractions with reducing SDS–PAGE loading buffer (5× stock) and separated them on 15% SurePAGE Bis-Tris gels (10 × 8 cm, 12 wells). Each gel included a Rainbow 180 protein ladder (11–180 kDa). We pooled fractions with a band at the expected molecular mass (Table S7).')
def gel(i):
 width,height=[(1289,1037),(1638,1398),(1575,1177),(1546,1286),(1554,1125),(1607,1212),(1421,1045),(1522,1180),(1564,1180)][i]
 factor=min(369/width,(222 if i<2 else 267)/height)
 ww=width*factor
 hh=height*factor
 m=[.129,.274,.893,.164,.208,.249,.302,.092,.172][i]*ww
 short=', '.join(('1JDI (CN, no IPTG)' if k=='CN' else codes[k]+' ('+k+')') for k in D['gels'][i])
 w(r'\par\addvspace{7bp}{\centering\fontsize{10bp}{13bp}\selectfont\textbf{'+chr(65+i)+r'}\quad '+esc(short)+r'\par}')
 w(r'{\centering\setlength{\unitlength}{1pt}\begin{picture}(%.2f,%.2f)'%(ww,hh+13))
 if i==3:
  # Crop only the old text strip bearing the E5 typo. All twelve contiguous lanes are preserved.
  w(r'\put(0,0){\includegraphics[width=%.2fpt,trim=0 100.5 0 0,clip]{fig/i12.png}}\sffamily\fontsize{9.2}{10}\selectfont'%ww)
  for x,v in zip([152,366,487,607,709,815,926,1047,1170,1284,1399],['F7','F7','F7','F7E','F5','F5','F5','A5','A5','A5','A5E']):
   w(r'\put(%.2f,6){\makebox(0,0){%s}}'%(x*ww/1546,v))
 else:
  w(r'\put(0,0){\includegraphics[width=%.2fpt]{fig/i%d.png}}'%(ww,i+9))
 w(r'\put(%.2f,%.2f){\makebox(0,0){\sffamily\fontsize{9}{9}\selectfont\bfseries M}}\end{picture}\par}'%(m,hh+5))
for i in range(9):
 if i and i%2==0:page('')
 gel(i)
caption('S2','SDS–PAGE of the 25 TestSet-1 proteins','(A–I) Each panel shows a single gel with the original lane order. M identifies the molecular mass marker. Lane codes in parentheses correspond to Table S7. C2 denotes 1JDI, C2-37 denotes 1JDI induced at 37 °C and CN denotes the same construct without IPTG. F7E, J4E and A5E denote crude extracts of F7, J4 and A5. OC denotes the empty vector.')
page('Supplementary Figure S3. Protein quantification')
body('We incubated samples and bovine serum albumin (BSA) standards with BCA reagent at 37 °C for 30 min on all three plates and read absorbance at 562 nm [5]. A linear fit described plate A because absorbance rose approximately proportionally with concentration. On plates B and C, the response flattened at high BSA concentrations. A quadratic fit allowed the slope to decrease over this range.')
fig('BCA',418)
caption('S3','Plate-specific protein calibration','A is absorbance and c is BSA concentration (mg/mL). Points show means ± sample SD for three wells (A, B) or single wells (C). The short dashed segment in B shows low-end interpolation.')
page('','gc')
body('We used external standards to identify peaks and convert flame ionization detector (FID) areas to concentrations. A 400-fold dilution gave 21.25 mM acetophenone (8.50 M) and 20.50 mM of each alcohol (8.20 M). We analyzed 2.5, 5, 10, 20, 40, 60 and 100% of each diluted standard.')
fig('GCstd',380)
caption('S4','GC–FID traces of the 2.5% standards','Left, complete runs. Right, expanded peaks labeled with the retention time of the displayed injection. The minimum and maximum peak times across seven concentrations were (A) 5.235–5.361 min for acetophenone, (B) 8.485–8.766 min for (R)-1-phenylethanol and (C) 8.974–9.293 min for (S)-1-phenylethanol.')
page('')
body('We fitted integrated area y against concentration x by least squares through the origin, assuming zero analyte response at zero concentration. The calibration used peak areas directly, without normalization to an internal standard. For each analyte,')
w(r'{\centering \textit{y} = \textit{kx},\quad \textit{k} = Σ\textit{xy}/Σ\textit{x}²,\quad \textit{R}² = 1 − Σ(\textit{y} − \textit{kx})²/Σ(\textit{y} − ȳ)².\par}')

head('Supplementary Table S8. External standards and integrated FID peak areas')
note('T denotes acetophenone. R and S denote the 1-phenylethanol enantiomers. FID peak areas are given in µV s.')
table(0)
w(r'\medskip')
head('Supplementary Table S9a. Sample integration windows and external calibration equations')
note('The windows apply to samples. Concentrations were calculated as x = y/k. Assays.xlsx gives the corresponding peak areas. The mean area across the seven standards is denoted by ȳ.')
tb=[['Analyte','Window (min)','Range (mM)','Fitted equation']]+[[*r[:3],'y = '+r[3]+' x'] for r in T[1][1:]]
table(tb)
w(r'\medskip');fig('GCfit',143)
caption('S5','External calibration curves','One injection per concentration for (A) acetophenone, (B) (R)-1-phenylethanol and (C) (S)-1-phenylethanol. Lines give the fits in Table S9a.')
page('Supplementary Figure S6. Chromatographic controls')
fig('baselines',475)
caption('S6','GC–FID baselines, controls and enantiomer standards','(A) Zero standard. (B) Ethyl acetate blank. (C) Water control. (D) Purified empty-vector preparation. (E) Purified 9LIN. The left column shows the full run. The other columns expand the substrate and product regions on independent FID scales (mV). An asterisk denotes undetectable product. (F) Separate injections of the (R)- and (S)-alcohol standards (0.5125 mM each) are overlaid at their measured retention times.')
groups=['E','P','P++','PP']
def rnd(x):return str(math.floor(x+.5))
def showyield(y):return '0*' if y==0 else '<1' if y<.5 else rnd(y)
def yval(x):return '—' if not x else showyield(x['yield'])
def evals(x):return '—' if not x else ('—' if x['ee']==None else x['major']+' '+rnd(x['ee']))
pair=list(zip(D['ids'],D['codes']))+[('1JDI (no IPTG)','C2-NIPTG'),('Empty vector','OC')]
res=[['Protein']+groups+['Max.','Preparation','Paired |ee|']]
ee=[['Protein']+groups]
for name,code in pair:
 row=D['rows'][code]
 mx=max(x['yield'] for x in row if x)
 ix=[j for j,x in enumerate(row) if x and x['yield']==mx]
 vals=[yval(x) for x in row];ev=[evals(x) for x in row]
 if mx:
  for j in ix:
   vals[j]='@@'+vals[j];ev[j]='@@'+ev[j]
 res.append([name]+vals+[showyield(mx),' / '.join(groups[j] for j in ix) if mx else '—',' / '.join(evals(row[j]) for j in ix) if mx else '—'])
 ee.append([name]+ev)
page('','yield')
body('We disrupted the washed cells by high-pressure homogenization in 20 mM phosphate and 500 mM NaCl (pH 7.4). Centrifugation removed insoluble material. We filtered the supernatant and applied it to a 5 mL HisTrap FF column at 5 mL/min. After washing with 20 mM imidazole, we eluted bound proteins with a linear gradient of 20–500 mM imidazole over 15 column volumes and monitored absorbance at 280 nm.')
body('We pooled fractions selected by SDS–PAGE and dialyzed them against 10 mM Tris and 150 mM NaCl (pH 7.4) at 4 °C for at least 12 h using a 14 kDa cutoff membrane. Purified protein was used for P, P++ and PP.')
head('Supplementary Table S9b. Enzyme preparations for acetophenone reduction')
note('Zinc equivalents are relative to the enzyme. The codes apply to Tables S10 and S11 and Figs. S7 and S8.')
table([['Code','Preparation','Treatment'],['E','Crude extract','Clarified lysate before affinity purification.'],['P','Purified enzyme','No added zinc.'],['P++','Direct zinc addition','Add 1.5 equivalents of zinc immediately before the assay.'],['PP','Zinc treatment and dialysis','Add 10 equivalents of zinc and dialyze for 12 h before the assay.']],'p{30pt}p{132pt}p{220pt}',10.2,1.58)
page('')
body('We calculated apparent yield from the concentrations of acetophenone (T) and the two 1-phenylethanol enantiomers (R and S).')
w(r'{\centering Apparent yield (\%) = 100 × \ratioSI{\caSI{R} + \caSI{S}}{\caSI{T} + \caSI{R} + \caSI{S}}\par}')
head('Supplementary Table S10. Maximum apparent yield and paired enantiomeric excess (%)')
note('Bold marks the highest unrounded yield. Ties retain both paired values. An absent substrate peak was assigned zero concentration. 0* denotes undetectable product, <1 a nonzero yield rounded to zero, and a dash a missing or undefined result.')
table(res,'lrrrrrrr',9.96,1.14)
page('')
body('For each preparation, we calculated the absolute enantiomeric excess from the same injection that gave the maximum apparent yield. The larger concentration identifies the tentative major enantiomer.')
w(r'{\centering |ee| (\%) = 100 × \ratioSI{|\caSI{R} − \caSI{S}|}{\caSI{R} + \caSI{S}}\par}')
head('Supplementary Table S11. Enantiomeric excess (%) at each maximum yield')
note('R and S identify the major enantiomer. Bold marks the result paired with the highest yield. A dash indicates a missing run or an undefined or unreported ee. We did not assign ee below 2% yield or when either product peak was absent.')
table(ee,'lrrrr',10.2,1.32)
page('Supplementary Figure S7. Activity profiles by preparation','profiles')
fig('lines',277)
caption('S7','Maximum apparent yields by preparation','E, crude extract. P, purified enzyme. P++, purified enzyme with direct zinc addition. PP, zinc-treated enzyme after dialysis (Table S9b). The inset expands the lower end of the yield scale.')
w(r'\bigskip')
head('Supplementary Table S12. Activity labels in TestSet-1')
note('Proteins with a maximum apparent yield of at least 10% after rounding to the nearest whole percentage point were classified as active.')
table([['Group','Active','Inactive','Total'],['Library candidates',7,17,24],['Positive control',1,0,1],['TestSet-1',8,17,25]])
page('','traces')
register('Figure',8,'GC–FID traces by protein and preparation')
fig('overlay0',575)
page('')
fig('overlay1',575)
for j in range(13):
 page('')
 fig('trace%02d'%j,574)
 if j==12:
  caption('S8','GC–FID traces for the 25 TestSet-1 proteins','The first two pages overlay the 98 runs selected in Table S10. Within each window, traces share a signal scale and retain their original retention times. The individual traces that follow show E and P above P++ and PP (Table S9b), with independent scales for substrate and product. Yield and |ee| come from the same run. An asterisk denotes undetectable product. A dash denotes an unavailable trace or undetermined ee.')
  link('GC_traces.pdf','Supplementary File 8. Full chromatograms and repeat injections')
  link('GC_raw.zip','Supplementary File 7. Original GC–FID files')
page('','native')
register('Figure',9,'Reactions of six candidates and comparison with ketone reduction')
body('YcdX (1M65) hydrolyzes 4-nitrophenyl phosphate in vitro (Fig. S9A). Its physiological substrate remains uncertain [46]. Q04RQ6 is annotated as glyoxalase II. In this reaction, metal-bound hydroxide attacks the thioester carbonyl of S-D-lactoylglutathione. Collapse of the tetrahedral intermediate releases D-lactate and glutathione (Fig. S9B) [26, 27].')
body('AraD (1JDI) cleaves the C3–C4 bond of L-ribulose 5-phosphate. The zinc-stabilized enolate adds to the opposite face of the aldehyde, restoring the bond with inversion at C4 (Fig. S9C) [28, 45].')
w(r'\medskip')
fig('native1',396)
page('')
body('The parent aldolase of the engineered variant 9DGH cleaves L-rhamnulose 1-phosphate to give lactaldehyde and dihydroxyacetone phosphate (Fig. S9D). In the reverse reaction, a metal-stabilized enolate adds to the aldehyde [1, 47].')
body('PdxA (1PS6) oxidizes the C3 alcohol of 4-phosphooxy-L-threonine. A nicotinamide cofactor accepts hydride. Decarboxylation yields aminoacetone phosphate (Fig. S9E) [48]. Q49744 is annotated as a putative RNase Z. The family reaction cleaves the phosphodiester bond at the 3′ end of a tRNA precursor (Fig. S9F) [3, 49].')
w(r'\medskip')
fig('native2',392)
page('')
sub('Comparison with acetophenone reduction')
body('Ji and co-workers proposed that phenylsilane reacts with zinc-bound hydroxide in human carbonic anhydrase II (hCAII) to form a zinc hydride. Addition of hydride to acetophenone gives an alkoxide that releases 1-phenylethanol upon protonation [8]. Designed metallo-ketoreductases (dMKRs) also catalyze this net reduction with phenylsilane (Fig. S9G) [6].')
body('The closest analogy is the change in geometry at the electrophilic carbonyl carbon. Hydroxide in B, an enolate in C and in the reverse of D, and hydride in G each convert a planar carbonyl into a tetrahedral center. The incoming group and the fate of the adduct differ. In A and F the nucleophile attacks phosphorus. In E the alcohol donates hydride to the cofactor. Activity toward acetophenone alone does not establish a zinc hydride intermediate in any of the six candidates.')
w(r'\medskip')
fig('native3',147)
caption('S9','Reference reactions of six candidates and acetophenone reduction','(A) Phosphate ester hydrolysis. (B) Thioester hydrolysis. HS–R denotes glutathione. (C) C4 epimerization. (D) Retro-aldol cleavage by the parent aldolase. (E) Oxidation and decarboxylation. (F) Pre-tRNA processing inferred from family annotation. (G) Reduction with phenylsilane. Product configuration is unspecified. Schemes omit proton transfers and selected cofactors for clarity.')
panel=read('Panel128')
assert len(panel)==128 and [x['ID'] for x in panel]==[x['ID'] for x in read('Data5b')]
page('','models')
head('Supplementary Table S13. Dataset-1 activities of designed metallo-ketoreductases')
def point(x):
 v=x['Value (%)']
 return v if v.startswith('>') else '%g'%float(v)
tb=[['Design','Family','Yield (%)','Class']*2]
for i in range(26):
 tb.append(sum([[x['ID'].replace('DMKR','dMKR'),x['Parent or design family'].replace('Design ',''),point(x),x['Activity'].replace('Positive','active').replace('Negative','inactive')] for x in [panel[i],panel[i+26]]],[]))
note('Xu et al. [6] tested 52 designs with acetophenone. Roman numerals identify design families. These designs have no natural parent enzyme or assigned EC number. In both training sets, a reported yield or conversion of at least 10% before rounding defined an active protein. Substrates and conditions varied across studies.')
table(tb,'llrl'*2,9.96,1.32)
lit=json.load(open('data/Dataset2_refs.json',encoding='utf8'))
refno={'10.1016/j.mcat.2024.114057':7,'10.1038/s41557-020-00633-7':8,'10.1186/s40643-019-0253-9':9,**{d:i+29 for i,d in enumerate(lit)}}
assert len(P[253:])==28
def citations(x):
 ds=x['DOI'] or ('10.1002/cctc.202001871' if x['ID'] in ('KRED37','KRED39') else '')
 return ', '.join(map(str,sorted(refno[d] for d in ds.split(';'))))
for j in range(2):
 page('Supplementary Table S14a'+(' (continued)' if j else '')+'. Dataset-2 proteins and reported activities')
 tb=[['Protein or variant','Parent','Accession','Parent EC','Max. (%)','Class','Refs.']]
 for x in panel[52+26*j:min(103,78+26*j)]:
  tb.append([x['ID'].replace('_',' '),x['Parent or design family'].replace('CpSADH / CPCR2','CPCR2'),x['Reference'],x['Parent EC'],point(x)+('†' if x['Endpoint']=='Derived yield' else ''),x['Activity'].replace('Positive','active').replace('Negative','inactive'),citations(x)])
 if j==0:note('Maxima are reported yields or conversions. Conversion measures substrate consumption and yield measures product formation. The two coincide for selective, stoichiometric conversion with complete recovery. We retained the published endpoints (Proteins.xlsx). A dagger marks calculated yields, > a lower bound and a dash an unassigned EC number.')
 table(tb,'p{119pt}lllllp{58pt}',8.9,1.27)
 if j==1:
  head('Supplementary Table S14b. Activity counts by dataset')
  note('Proteins.xlsx lists all 128 proteins and their activity labels. TestSet-1 follows the criterion in Table S12.')
  table([['Dataset','Active','Inactive','Total'],['Dataset-1',14,38,52],['Dataset-2',37,14,51],['Combined training set',51,52,103],['TestSet-1',8,17,25],['All proteins',59,69,128]])
page('Supplementary Table S14c. Functions and source organisms of training proteins')
note('The 103 training records are grouped by parent enzyme. The 52 de novo designs have no natural parent or source species [6]. Functions and EC numbers describe the reference enzymes [1, 3]. The Training 103 worksheet in Proteins.xlsx lists each protein. GcAPRD lacks a complete EC assignment. The KRED39 annotation is from UniSave (Q2MJT8, version 69).')
training=read('Training103')
assert len(training)==103 and [r['Training ID'] for r in training]==[r['ID'] for r in panel[:103]]
parents={}
for r in training:parents.setdefault(r['Parent or design series'],[]).append(r)
order=['dMKR','hCAII','hCAVII','hCAXIII','TbSADH','RrADH-A','GcAPRD','CpSADH / CPCR2','BsBDHA','SsADH','CpCR','KRED39','KRED37']
assert set(order)==set(parents)
w(r'''{\fontsize{9.7bp}{12bp}\selectfont\renewcommand{\arraystretch}{1.09}\setlength{\tabcolsep}{3.3bp}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}p{75bp}rp{86bp}lp{146bp}@{}}\toprule
\textbf{Protein} & \textbf{n} & \textbf{Source species} & \textbf{EC} & \textbf{Reference function}\\\midrule''')
for k in order:
 recs=parents[k];r=recs[0]
 code=esc(k.replace('CpSADH / CPCR2','CPCR2'))
 if k=='dMKR':
  lab=r'dMKR 1–52';sp='—';ec='—'
 else:
  label=r['Reference PDB'] if r['Reference PDB']!='—' else r['UniProt']
  dest='https://www.rcsb.org/structure/'+label if len(label)==4 else r['Annotation source']
  lab=code+r'\newline\href{'+dest+r'}{'+esc(label)+'}'
  sp=r'\textit{'+esc(r['Source species'])+'}'
  ec='—' if k=='GcAPRD' else r['Parent EC']

 activity=r['Reference function or design objective'].replace('CO₂','CO2')
 if k.startswith('hCA'):activity='Carbonic anhydrase '+k[3:]+'. Reversible hydration of CO2.'
 elif k=='BsBDHA':activity='Reversible reduction of acetoin to (2R,3R)-butanediol'
 elif k in ('KRED37','RrADH-A','SsADH'):activity='Alcohol dehydrogenase. Reversible alcohol oxidation.'
 elif k in ('TbSADH','KRED39'):activity='Reversible oxidation of secondary alcohols to ketones'
 elif k=='GcAPRD':activity='Acetophenone reduction to 1-phenylethanol'
 w(' & '.join([r'\raggedright '+lab,str(len(recs)),r'\raggedright '+sp,ec,r'\raggedright '+esc(activity).replace('CO2',r'CO\textsubscript{2}')])+r'\tabularnewline[6bp]')
w(r'\bottomrule\end{tabular*}\par}')
page('Supplementary Table S15. Structural descriptors for the 128 proteins','inputs')
T[20][-1][-1]='Complete across the training and test sets'
note('The 118 descriptors are grouped by the properties they describe [11–21]. Each column summarizes the unscaled values for Dataset-1 (52 proteins), Dataset-1&2 (103) or TestSet-1 (25). The first number is the arithmetic mean. The second is the sample standard deviation (SD) across proteins, in the same units as the descriptor. Features.xlsx follows the same order and contains the complete 128 × 118 matrix.')
w(r'{\centering Mean = Σ\textit{x}/\textit{n},\qquad SD = [Σ(\textit{x} − mean)²/(\textit{n} − 1)]\textsuperscript{1/2}.\par}')
note('For each descriptor, x is its value for one protein and n is the number of proteins in the column. A negative mean denotes a negative average value of a signed descriptor, such as net charge.')
for j in range(1,6):T[20][j][0]='ABCDE'[j-1]+'. '+T[20][j][0]
table(20,'p{150pt}rp{216pt}',9.9,1.63)
summary={x['Feature']:x for x in read('Data5f')}
groups=read('S15_categories')
assert len(summary)==len(groups)==118 and {x['Feature'] for x in groups}==set(summary)
def form(v):return format(float(v),'.3g')
for j,letter in enumerate('ABCDE'):
 g=[x for x in groups if x['Group']==letter]
 assert len(g)==int(T[20][j+1][1])
 if letter!='E':page('Supplementary Table S15 (continued). Structural descriptors')
 else:w(r'\bigskip')
 w(r'\hypertarget{cat'+letter+'}{}')
 sub(letter+'. '+g[0]['Category']+' (n = '+str(len(g))+')')
 tb=[['Feature (mean ± SD)','Dataset-1','Dataset-1&2','TestSet-1']]
 for m in g:
  r=summary[m['Feature']]
  tb.append([r['Feature']]+[form(r[x+' mean'])+' ± '+form(r[x+' SD']) for x in ['Dataset-1','Dataset-1&2','TestSet-1']])
 table(tb,'lccc',9.12,[1.27,1.52,1.65,1.59,1.59][j])
page('Supplementary Table S16. Model families and development grid','dev')
T[21][6][1]='200 bootstrap trees, Gini criterion and ⌊√k⌋ features per split. Maximum leaves (3 or 5) × minimum samples per leaf (3 or 5) gives four combinations.'
T[21][-1][1]='4 scalings × 4 correlation limits × 5 feature counts × 18 classifier settings (5 LR + 5 SVM + 4 RF + 4 GBT).'
note('We evaluated the same 1,440 configurations for each training set using ten repeats of five-fold cross-validation. Scaling and feature selection used only the training folds. All configurations were valid for Dataset-1. For Dataset-1&2, 72 could not select 13 descriptors at the 0.50 correlation limit, leaving 1,368 valid configurations.')
table(21,'p{101pt}p{248pt}r',9.2,1.25)
sub('Selection score')
w(r'{\centering \textit{G} = mean validation AP − 0.03 (\textit{k} − 5)/8 − 0.30 max(0, \textit{d} − 0.05) − 0.30 max(0, \textit{s} − 0.04).\par}')
note('We ranked configurations by mean validation average precision (AP) after three penalties. The penalty for k descriptors rises from 0 at five to 0.03 at thirteen. The mean training minus validation AP gap d penalizes overfitting above 0.05. The SD s of the ten repeat means penalizes instability above 0.04. Each excess is weighted by 0.30.')
note('Models.xlsx contains 1,440 rows in each of Grid 1 (Dataset-1) and Grid 1 and 2 (Dataset-1&2). The Figure 5 sheet gives the best valid G per classifier, feature count and correlation limit in main Fig. 5A and B.')
import statistics
grid=read('Data6d')
for r in grid:
 if r['valid']=='1':
  score=float(r['mean_validation_AP'])-.03*(int(r['k'])-5)/8-.3*max(float(r['gap'])-.05,0)-.3*max(float(r['repeat_SD'])-.04,0)
  assert abs(score-float(r['Jstar']))<1e-8,(score,r)
wins=[]
for co,lab in [('52','A'),('103','B')]:

 tb=[['Classifier','Features','0.50','0.60','0.70','0.80','Mean G','SD']]
 for alg in ['LR','SVM','RF','GB']:
  for k in range(5,14,2):
   pts=[];vals=[]
   for rmax in [.5,.6,.7,.8]:
    rows=[r for r in grid if (r['cohort'],r['family'],r['k'],float(r['r_max']),r['valid'])==(co,alg,str(k),rmax,'1')]
    if rows:
     r=max(rows,key=lambda x:float(x['Jstar']));wins.append(dict(Panel='5'+lab,**r));vals.append(float(r['Jstar']));pts.append('%.4f'%vals[-1])
    else:pts.append('—')
   tb.append([alg if alg!='GB' else 'GBT',k,*pts,'%.4f'%statistics.mean(vals),'%.4f'%statistics.stdev(vals)])


assert len(wins)==156
with open('data/Points.csv','w',encoding='utf-8-sig',newline='') as f:
 dw=csv.DictWriter(f,fieldnames=list(wins[0]));dw.writeheader();dw.writerows(wins)
page('Supplementary Table S17. Development and test performance by classifier','compare')
tb=[['Training set','Model','k','Dev. AP','G','Test AP','MCC','F1','TP','FN','FP','TN']]
for x in read('Data6g'):
 tb.append([x['Training set'],('@@' if x['Selected']=='1' else '')+x['Model'],x['Features']]+['%.4f'%float(x[k]) for k in ['Development AP','Jstar','Test AP','MCC','F1']]+[x[k] for k in ['TP','FN','FP','TN']])
note('We selected the highest G within each classifier family (Table S16). Bold indicates the overall winner for each training set. Average precision (AP) weights precision at each cutoff by the gain in recall. Dev. AP measures validation performance and Test AP measures performance on TestSet-1. The Matthews correlation coefficient (MCC) ranges from −1 for complete disagreement to +1 for perfect agreement. F1 is the harmonic mean of precision and recall.')
table(tb,'llrrrrrrrrrr',9.1,1.47)
w(r'\bigskip')
fig('conf',210)
caption('S10','Confusion matrices for the eight models','Rows give observed classes and columns give predictions for TestSet-1. Active proteins are true positives (TP) or false negatives (FN). Inactive proteins are false positives (FP) or true negatives (TN). Activity required a probability above 0.50 or an SVM margin above zero.')
page('Supplementary Figure S11. Discrimination and threshold choice','roc')
body('The ideal ROC point is (0, 1), with no false positives and all active proteins recovered. Model-1 tracks the chance diagonal (Fig. S11A, AUC 0.515). Model-2 ranks active proteins higher (Fig. S11B, AUC 0.750). At 0.50, it recovers 6/8 active proteins with 4/17 false positives.')
body('At 0.50, Model-1 selects only one inactive protein (Fig. S11C). The last active protein ranks 22nd. Selecting the top 22 maximizes F1 (0.533), but precision is only 8/22. Lowering the threshold improves recall without correcting the weak ranking.')
body('For Model-2 (Fig. S11D), selecting ten at 0.50 gives precision 0.600 and recall 0.750. Selecting seven gives 0.714 and 0.625. Both maximize F1 (0.667) on the observed Pareto frontier. Neither improves one metric without sacrificing the other. We retained 0.50 for both models to avoid tuning on the test set. A new cutoff should be chosen on validation predictions using the assay budget or the cost of missed hits, then evaluated on independent proteins.')
fig('curves',265)
caption('S11','ROC and precision–recall curves','(A, B) Receiver operating characteristic curves and area under the curve (AUC). (C, D) Precision versus recall. Circles mark 0.50 and stars mark maximum F1. Dashed lines indicate chance performance or equal F1.')




page('Supplementary Table S18. Feature ablation and validation performance','assoc')
T[23][0][2]='AP after omission'
note('In this ablation experiment, we removed one descriptor at a time and refitted the model to assess how much that descriptor added beyond the remaining features. ΔAP is validation average precision after removing a descriptor minus that of the full model on the same split. Negative values indicate poorer ranking after removal. Means use 50 paired splits. SD measures variation among the ten repeat means.')
table(23,'lp{174pt}rrr',8.8,1.4)
page('')
head('Supplementary Table S19. Feature weights and activity across all 128 proteins')
note('Training r correlates a descriptor with the binary activity label. Logistic regression β gives the change in log odds per training SD. Random forest importance (MDI) measures the mean decrease in impurity and has no direction. A near-zero correlation can mask a nonlinear response.')
note('We coded active as 1 and inactive as 0. Pooled r is the point-biserial correlation for all 128 records. Within r uses values and labels centered within Dataset-1, Dataset-2 and TestSet-1 to remove differences in group means. These exploratory comparisons include training data.')
note('Two-sided P estimates how often shuffling labels within each set gives an equally large absolute within-set correlation (100,000 shuffles). Smaller P values give stronger evidence against random association. Adjusted P controls the false discovery rate across 18 comparisons by the Benjamini–Hochberg method.')
stats=read('Pooled128')

for n,model,kind in [(52,'Dataset-1, logistic regression','β'),(103,'Dataset-1&2, random forest','MDI')]:
 sub(model+' (n = %d)'%n)
 tb=[['Descriptor','Train r',kind,'Pooled r','Within r','P','Adj. P']]
 for z in stats:
  if int(z['Training set size'])!=n:continue
  f=lambda k:format(float(z[k]),'.3f').replace('-','−')
  tb.append([z['Descriptor'],f('Training rpb'),f('Weight'),f('Pooled r'),f('Within-set r'),*['<0.001' if float(z[k])<.001 else f(k) for k in ['Permutation P','BH adjusted P']]])
 table(tb,'lrrrrrr',9.2,1.19)
page('Supplementary references','refs')
assert len(lit)==16
extra=['[45] Luo, Y.; Samuel, J.; Mosimann, S. C.; Lee, J. E.; Tanner, M. E.; Strynadka, N. C. J. The Structure of L-Ribulose-5-phosphate 4-Epimerase: An Aldolase-like Platform for Epimerization. Biochemistry 2001, 40, 14763–14771. https://doi.org/10.1021/bi0112513.']
extra+=[
'[46] Redelberger, D.; et al. YcdY Protein of Escherichia coli, an Atypical Member of the TorD Chaperone Family. J. Bacteriol. 2011, 193, 6512–6516. https://doi.org/10.1128/JB.05927-11.',
'[47] Kroemer, M.; Merkel, I.; Schulz, G. E. Structure and Catalytic Mechanism of L-Rhamnulose-1-Phosphate Aldolase. Biochemistry 2003, 42, 10560–10568. https://doi.org/10.1021/bi0349266.',
'[48] Banks, J.; Cane, D. E. Biosynthesis of Vitamin B6: Direct Identification of the Product of the PdxA-Catalyzed Oxidation of 4-Hydroxy-L-threonine-4-phosphate Using Electrospray Ionization Mass Spectrometry. Bioorg. Med. Chem. Lett. 2004, 14, 1633–1636. https://doi.org/10.1016/j.bmcl.2004.01.065.',
'[49] de la Sierra-Gallay, I. L.; Pellegrini, O.; Condon, C. Structural Basis for Substrate Binding, Cleavage and Allostery in the tRNA Maturase RNase Z. Nature 2005, 433, 657–661. https://doi.org/10.1038/nature03284.']
for i,r in enumerate(P[253:]+['[%d] %s'%(refno[d],v) for d,v in lit.items()]+extra):

 r=re.sub(r'https?://doi.org/([^ ]+)',r'doi: \1',r)
 m=re.fullmatch(r'\[(\d+)\]\s*(.*)',r)
 assert m
 txt=esc(m[2])
 if 'doi: ' in txt:
  prefix,doi=txt.rsplit('doi: ',1);doi=doi.rstrip('.')
  txt=prefix+r'\href{https://doi.org/'+doi+'}{doi: '+doi+'}.'
 w(r'\bibitemSI{'+m[1]+'}{'+txt+'}')

page('Supplementary files','files')
for i,(fn,desc) in enumerate(files,1):
 w(r'\par\addvspace{10bp}{\bodyfont\textbf{Supplementary File '+str(i)+r'.}\quad\href{run:'+fn+r'}{\underline{'+esc(fn)+r'}}\par '+esc(desc.rstrip('.'))+r'.\par}')
w(r'\end{document}')
s='\n'.join(tex)
for j in range(1,6):
 a=esc(T[20][j][0]);s=s.replace(a+' & ',r'\hyperlink{cat'+'ABCDE'[j-1]+'}{'+a+'} & ',1)
for r in ann:
 for field,url in [('PDB entity','Entity record'),('UniProt','UniProtKB')]:
  if r[field]:
   label=esc(r[field])
   s=s.replace(' & '+label+' & ',' & '+r'\href{'+r[url]+'}{'+label+'} & ',1)
print('objects',len(seen));assert len(seen)==33 and len(toc)==20
s=s.replace('@@CONTENTS@@','\n'.join(toc))
s=re.sub(r'@@([^&\n]+?)(?= &|\\\\)',lambda m:r'\textbf{'+m[1]+'}',s)
s=s.replace('0*',r'0\textsuperscript{*}').replace('concentration.†',r'concentration.\textsuperscript{†}')
s=s.replace('inversion at C4'+r'\textsuperscript{28, 45}',r'inversion at C4 of the sugar\textsuperscript{28, 45}')
s=s.replace('52 de novo designs',r'52 \textit{de novo} designs')
s=s.replace('S-D-lactoylglutathione',r'\textit{S}-D-lactoylglutathione')
s=re.sub(r'\bee\b',lambda m:r'\textit{ee}',s)
s=re.sub(r'(?<![A-Za-z0-9])([RS])(?= [0-9]{1,3}(?: |\\|$)|\))',lambda m:r'\textit{'+m[1]+'}',s)
s=s.replace('R and S indicate',r'\textit{R} and \textit{S} indicate').replace('R and S denote',r'\textit{R} and \textit{S} denote').replace('R and S identify',r'\textit{R} and \textit{S} identify')
s=re.sub(r'\bFigures? (S\d+)',r'Fig. \1',s)
s=re.sub(r' (?<!\\)\[(\d+(?:[,– ]+\d+)*)\]',lambda m:r'\textsuperscript{'+m[1]+'}',s)
Path('SI.tex').write_text(s,encoding='utf8')

