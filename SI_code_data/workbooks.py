import csv,json,re
from pathlib import Path
def data(name):
 return list(csv.DictReader(next(Path('data').glob(name+'*.csv')).open(encoding='utf-8-sig')))
def parse(x,k):
 if not x:return None
 if 'EC' in k or k in ('Accession','Protein','ID','PDB ID','Cluster','Rank ID','Reference','Assay ID','sample_code','Record','record'):return x
 if re.fullmatch(r'-?\d+',x):return int(x)
 if re.fullmatch(r'-?\d+(\.\d+)?([eE][+-]?\d+)?',x):return float(x)
 return x
def rows(r,skip=[],rename={}):
 cols=[k for k in r[0] if k not in skip]
 return [[rename.get(k,k) for k in cols]]+[[parse(x[k],k) for k in cols] for x in r]
tbl={}
cl=data('Data1f');ranks={k:'%03d'%(i+1) for i,k in enumerate(sorted(set(r['Cluster'] for r in cl),key=lambda k:(-int(next(x['Cluster size'] for x in cl if x['Cluster']==k)),k)))}
cl=sorted(cl,key=lambda x:ranks[x['Cluster']])
tbl['Library']={'Clusters':rows([{'Rank ID':ranks[r['Cluster']],**r} for r in cl],rename={'Cluster':'Original cluster','Panel B group':'Figure S1A group'}),'Library':rows([{'Rank ID':ranks[r['Panel C cluster']],**r} for r in data('Data1e')],rename={'Panel C cluster':'Original cluster'}),'EC counts':rows(data('Data1h')),'PDB':rows(data('Data1b')),'AlphaFold':rows(data('Data1g'))}
ec={(x['Source'],x['Accession']):x['EC class'] for x in data('Data1e')}
for i,x in enumerate(data('Data1g')):
 tbl['Library']['AlphaFold'][i+1].extend([ec[x['Representative source'],x['Representative accession']].replace('Multiple','Mixed'),'R'])
tbl['Library']['AlphaFold'][0].extend(['Representative EC class','Code'])
tbl['Library']['PDB'][0].append('Code')
for i,x in enumerate(data('Data1b')):
 tbl['Library']['PDB'][i+1].append({'Excluded at metal review':'M','Excluded at assembly review':'A','Excluded by length':'L','Retained':'R'}[x['Screening outcome']])
for key in ['Library','Clusters']:
 for row in tbl['Library'][key]:
  for j,cell in enumerate(row):
   if cell in ('Multiple','Multiple / mixed'):row[j]='Mixed'
panel=data('Panel128')
for r in panel:
 r['Activity']={'Positive':'active','Negative':'inactive'}[r['Activity']]
 if r['Dataset']=='TestSet-1':
  r['Endpoint']='Apparent yield'
  if float(r['Value (%)'])==0:r['Value (%)']='0*'
  elif float(r['Value (%)'])<.5:r['Value (%)']='<1'
 if r['Value (%)'] not in ('0*','<1','>99'):
  from decimal import Decimal, ROUND_HALF_UP
  r['Value (%)']=str(int(Decimal(r['Value (%)']).quantize(Decimal('1'),rounding=ROUND_HALF_UP)))
 if r['ID'] in ['KRED37','KRED39']:r['DOI']='10.1002/cctc.202001871'
 if r['ID'].startswith('DMKR-'):r['Protein']='Designed metallo-ketoreductase '+r['ID'][5:]
conc=data('Data2a')[:25];conc.append(data('Data2a')[29]);conc[-1]['TestSet_ID']='P64262'
for x in conc:
 if x['code']=='C5':x.update(measurement_note='PDB 9LIN entity 1',mass_kDa='22.899',chain_equivalent_uM='36.25')
 x['SD (mg/mL)']=next((y['sample_SD_mg_mL'] for y in data('Data2b') if x['code']==y['sample'] and x['date']==y['date']),'')
for lab,code,pan,sample in [('1JDI (no IPTG)','CN','B','C-no IPTG'),('Empty vector','OC','H','OC')]:
 x=next(i for i in data('Data2b') if i['sample']==sample)
 rec={k:'' for k in conc[0]}
 rec.update(TestSet_ID=lab,code=code,Fig_S2_panels=pan,date=x['date'],concentration_mg_mL=x['concentration_mg_mL'],measurement_note='Total protein.',**{'SD (mg/mL)':x['sample_SD_mg_mL']})
 if code=='CN':
  rec.update(length_aa='231',mass_kDa='25.50',chain_equivalent_uM='67.22',measurement_note='Total protein expressed as 1JDI chain equivalents.')
 conc.append(rec)
tbl['Proteins']={'All 128':rows(panel,rename={'Value (%)':'Maximum (%)','Parent EC':'Reference EC'}),'Test set annotations':rows(data('Data2c')),'Concentrations':rows(conc,['register_ID','ID_note','Fig_S2_panels'],{'TestSet_ID':'Protein','Fig_S2_panels':'Figure S2 panels','length_aa':'Reference aa','mass_kDa':'Reference kDa'}),'BCA plates':rows(data('Data2b')),'Sequence groups':rows(data('Data4'))}
gc=data('Data3b')
for x in gc:
 if x['sample_code']=='水对照':x['sample_code']='Water blank'
 x['ID_as_recorded']={'1QRG':'9LIN','7U5O':'7U5Q','不适用':'N/A','P64262（母体）':'P64262 (parent)','1QXO':'1QX0'}.get(x['ID_as_recorded'],x['ID_as_recorded'])
tbl['Proteins']['Oct 27 readings']=[['Sample or standard','Standard (mg/mL, assumed)','Absorbance 1','Absorbance 2','Absorbance 3','Mean absorbance','Sample (mg/mL, estimated)'],*([x[0],x[1],*x[2:],None,None] for x in [['Standard',0,.154,.135,.134],['Standard',.25,.288,.262,.289],['Standard',.5,.425,.444,.441],['Standard',1,.63,.657,.678],['Standard',2,1.096,1.066,1.061],['Standard',3,1.413,1.368,1.365],['Standard',4,1.738,1.69,1.699],['Standard',5,1.958,1.996,1.695]]),['J4',None,.171,.175,.172,None,.030612668497070845],['A5',None,.326,.328,.330,None,.33169708705394624]]
tbl['Proteins']['Gel key']=[['Gel panel','Lane label','Protein or preparation','Type']]+[[p,k,v,t] for p,k,v,t in [('B','CN','C2 (1JDI), no IPTG','Uninduced preparation'),('D','A5','Q21A54','TestSet-1'),('D','A5E','Q21A54','Crude extract'),('D','F7E','1TXL','Crude extract'),('F','C2-37','1JDI','Induction at 37 °C'),('H','OC','Empty vector','Negative control')]]
def assay_summary(source,fields,skip=()):
 from decimal import Decimal,ROUND_HALF_UP
 items=data(source)
 for item in items:
  for field in fields:
   if item[field] and field==fields[0] and float(item[field])<0.5:
    item[field]='0*' if float(item[field])==0 else '<1'
    continue
   if item[field]!='':item[field]=str(int(Decimal(item[field]).quantize(Decimal('1'),rounding=ROUND_HALF_UP)))
 if source=='GC100':
  # Figure 3 identifies the FID. The acquisition channel links each observation to its integrated peaks.
  detector_files={x['file'] for x in data('Data3c') if x['channel']=='GC.1.1.DET.1.DetCh'}
  for item in items:
   if item['Type']=='No record':
    assert not item['File']
   else:
    assert item['Type'] in ('FID','Peak area') and item['File'] in detector_files
    item['Type']='FID'
  return rows(items,skip,{'Type':'Detector'})
 return rows(items,skip)
tbl['Assays']={'Panel':assay_summary('GC100',['Yield (%)','Absolute ee (%)'],['Workbook row']),'Standards':rows(data('Data3a')),'GC runs':rows(gc,['identity_note'],{'ID_as_recorded':'Assay ID'}),'Integrated peaks':rows(data('Data3c')),'Maxima':assay_summary('Data3d',['apparent_yield_pct','abs_ee_pct'])}
tbl['Assays']['Standard peaks']=rows(data('Standard_times'))
tbl['Assays']['Notation']=[['Symbol','Definition'],['0*','No product detected.'],['<1','A nonzero yield rounded to zero.'],['Blank','No measurement or unspecified ee.']]
tbl['Assays']['Dilution']=[['Fraction','T stock (M)','R stock (M)','S stock (M)','Dilution factor','T (mM)','R (mM)','S (mM)']]+[[x,8.5,8.2,8.2,400,None,None,None] for x in [.025,.05,.1,.2,.4,.6,1]]
import math
runs={v['workbook_row']:v for v in gc}
peaks=data('Data3c')
for v in gc:
 for a,analyte in zip('TRS',['substrate','E1 (R)','E2 (S)']):
  tot=sum(float(z['area_uV_s']) for z in peaks if z['file']==v['raw_file'] and z['assignment']==analyte)
  assert math.isclose(tot,float(v[a+'_area_uV_s']),rel_tol=1e-10)
for name,source,ref,raw in [('Panel','GC100','Workbook row','File'),('Maxima','Data3d','first_max_row','file')]:
 t=tbl['Assays'][name]
 t[0].extend(['T area (µV s)','R area (µV s)','S area (µV s)'])
 for row,r in zip(t[1:],data(source)):
  if not r[ref]:
   assert not r[raw]
   row.extend([None]*3)
  else:
   v=runs[r[ref]]
   assert v['raw_file']==r[raw]
   row.extend(float(v[k+'_area_uV_s']) for k in 'TRS')
tbl['Assays']['Notation']+= [['T','Acetophenone.'],['R / S','(R)- and (S)-1-phenylethanol.'],['Peak area','Integrated FID signal in µV s for the reported injection.'],['0 in area columns','No assigned peak was integrated.'],['Blank area','No injection was recorded for this preparation.'],['Peak totals','Areas assigned to the same compound in one run are summed.']]
train=data('Training103')
assert [r['Training ID'] for r in train]==[r['ID'] for r in panel[:103]]
prot=tbl['Proteins']
tbl['Proteins']={'All 128':prot['All 128'],'Training 103':rows(train),**prot}
mapping=data('S15_categories')
stats={x['Feature']:x for x in data('Data5f')}
assert len(mapping)==len(set(r['Feature'] for r in mapping))==len(stats)==118
order=[r['Feature'] for r in mapping]
newmat=[{'ID':r['ID'],**{f:r[f] for f in order}} for r in data('Data5b')]
tbl['Features']={'Matrix':rows(newmat),'Distributions':rows([{**r,**stats[r['Feature']]} for r in mapping]),'Group statistics':rows(data('Feature_statistics'))}
def grid(name):
 a=data(name)
 for x in a:
  if x['family']=='GB':x['family']='GBT'
 return rows(a,rename={'G':'Before SD penalty','Jstar':'G','r_max':'Correlation limit','k':'Features','family':'Classifier','cohort':'Training n'})
tbl['Models']={'Figure 5':grid('Points'),'Grid 1':grid('Data6d')[:1]+[r for r in grid('Data6d')[1:] if r[0]==52],'Grid 1 and 2':grid('Data6d')[:1]+[r for r in grid('Data6d')[1:] if r[0]==103],'Performance':rows(data('Data6g'),rename={'Jstar':'G'}),'Test scores':rows(data('Data6h'),rename={'Archived label':'Activity'}),'ROC and PR':rows(data('Curves')),'Associations':rows(data('Pooled128')),'Ablation':rows(data('Data6b'))}
assert len(tbl['Features']['Matrix'])==129 and all(len(x)==119 and None not in x for x in tbl['Features']['Matrix'])
assert all(len(tbl['Models'][k])==1441 for k in ('Grid 1','Grid 1 and 2'))
assert len(tbl['Models']['Figure 5'])==157
assert '1QRG' not in json.dumps(tbl)
Path('workbooks.json').write_text(json.dumps(tbl,ensure_ascii=False),encoding='utf8')

