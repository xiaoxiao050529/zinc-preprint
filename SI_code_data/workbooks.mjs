import fs from 'node:fs/promises';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';
const books=JSON.parse(await fs.readFile('workbooks.json','utf8'));
const out='../checkedBooks';
await fs.mkdir(out,{recursive:true});
function col(x){let a='';while(x){x--;a=String.fromCharCode(65+x%26)+a;x=Math.floor(x/26)}return a}
for(const [key,book] of Object.entries(books)){
 if(process.argv[2] && !process.argv.slice(2).includes(key)) continue;
 const wb=Workbook.create();
 let id=0;
 for(const [title,rows] of Object.entries(book)){
  const sh=wb.worksheets.add(title);
  const n=rows.length,m=rows[0].length;
  const rg=sh.getRangeByIndexes(0,0,n,m);rg.values=rows;
  const table=sh.tables.add('A1:'+col(m)+n,true,key+'Records'+(++id));
  table.style='TableStyleLight1';table.showFilterButton=true;table.showBandedRows=true;
  rg.format.font={name:'Calibri',size:10,color:'#182C38'};
  rg.format.rowHeight=16;
  for(let i=0;i<m;i++){
   const vals=rows.slice(1).map(x=>x[i]).filter(x=>x!=null);
   const numeric=vals.every(x=>typeof x==='number');
   const body=sh.getRangeByIndexes(1,i,n-1,1);
   const width=Math.min(60,Math.max(13,Math.min(32,rows[0][i].length+5),numeric?16:Math.max(0,...vals.map(v=>String(v).length))+2));
   body.format.columnWidth=width;
   if(numeric && vals.some(v=>!Number.isInteger(v)))body.setNumberFormat(title==='Matrix'?'0.000000':title==='Panel'||title.startsWith('Grid ')||title==='Figure 5'?'0.000000':'0.0000');
  }
  const head=sh.getRangeByIndexes(0,0,1,m);head.format.fill='#DCE9EE';head.format.font={name:'Calibri',size:10,bold:true,color:'#123548'};
  head.format.wrapText=true;head.format.rowHeight=title==='Matrix'?62:35;head.format.verticalAlignment='center';
  if(title==='Concentrations'){
   const cn=rows.findIndex(r=>r[0]==='CN')+1;
   sh.getRange('G'+cn).formulas=[['=1000*F'+cn+'/D'+cn]];
   sh.getRange('G'+cn).setNumberFormat('0.00');
   sh.getRange('H1:H'+n).format.columnWidth=52;
  }
  if(title==='Associations')sh.getRange('H2:K19').setNumberFormat('0.00000');
  if(title==='Panel')sh.getRange('E2:F101').setNumberFormat('0');
  if(title==='Maxima')sh.getRange('H2:I106').setNumberFormat('0');
  if(title==='All 128'){sh.getRange('H2:H129').setNumberFormat('0');sh.getRange('H2:I129').format.horizontalAlignment='center';}
  if(title==='Panel'||title==='Maxima'){
   sh.getRangeByIndexes(1,m-3,n-1,3).setNumberFormat('#,##0.00');
   sh.getRangeByIndexes(0,m-3,1,3).format.fill='#C6DED7';
  }
  if(title==='Training 103'){
    const wide=[14,33,24,34,29,16,39,14,15,46,42,34];
    wide.forEach((v,i)=>{sh.getRangeByIndexes(0,i,n,1).format.columnWidth=v;});
    sh.getRangeByIndexes(1,0,n-1,m).format.wrapText=true;
    sh.getRangeByIndexes(1,0,n-1,m).format.rowHeight=45;
    sh.getRangeByIndexes(1,0,n-1,m).format.verticalAlignment='center';
    sh.freezePanes.freezeColumns(2);
  }
  if(title==='Distributions'){
   sh.getRange('A1:A119').format.columnWidth=10;
   sh.getRange('B1:B119').format.columnWidth=34;
   sh.getRange('B2:B119').format.wrapText=true;
   sh.getRange('A2:I119').format.rowHeight=31;
   sh.getRange('A2:I119').format.verticalAlignment='center';
   sh.freezePanes.freezeColumns(3);
  }
  if(title==='Matrix'||title==='Distributions'){
    let offset=1;
    [40,32,21,15,10].forEach((count,i)=>{
     const region=title==='Matrix'?sh.getRangeByIndexes(0,offset,1,count):sh.getRangeByIndexes(offset,0,count,2);
     region.format.fill=['#CAE0EF','#D6E8DA','#F0E0C8','#E2DCF0','#CBDDE0'][i];
     offset+=count;
    });
  }
  if(title==='Dilution'){
    sh.getRange('F2:H8').formulas=Array.from({length:7},(_,j)=>['B','C','D'].map(k=>'=$A'+(j+2)+'*'+k+(j+2)+'*1000/$E'+(j+2)));
    sh.getRange('F2:H8').setNumberFormat('0.00000');
    sh.getRange('A2:A8').setNumberFormat('0.0%');
  }
  if(title==='Oct 27 readings'){
   sh.getRange('F2:F11').formulas=Array.from({length:10},(_,j)=>['=AVERAGE(C'+(j+2)+':E'+(j+2)+')']);
   sh.getRange('F2:G11').setNumberFormat('0.000000');
  }
  if(title==='Standards')sh.getRange('A2:F8').setNumberFormat('0.00000');
  sh.freezePanes.freezeRows(1);
  if(title==='Matrix')sh.freezePanes.freezeColumns(1);
  if(['All 128','Test set annotations','Concentrations'].includes(title)){const body=sh.getRangeByIndexes(1,0,n-1,m);body.format.wrapText=true;body.format.rowHeight=36;}
 }
 wb.recalculate();const file=await SpreadsheetFile.exportXlsx(wb);
 await file.save(out+'/'+key+'.xlsx');console.log(key,'ok');
}

