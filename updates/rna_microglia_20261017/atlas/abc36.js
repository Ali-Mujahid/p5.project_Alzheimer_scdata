(() => {
'use strict';
const $=id=>document.getElementById(id);
const {draw,definitions,defaults,esc,groups,bp}=window.ABC36plot;
let data=[],pos=0,style=defaults(),plate,found=[],busy=false;
const initial=defaults();
const mobile=matchMedia('(max-width:930px)');
const title=d=>d.ID+'   '+d.repeat+'  ·  '+(d.pairs.find(q=>q.focus)?.gene||d.genes);
const stem=d=>d.ID+'_'+d.repeat.replace(/[^A-Za-z0-9._-]/g,'_')+'_mm10';
const query=d=>[d.ID,d.chrom,d.repeat,d.genes,...d.elements.map(q=>q.element),...d.genesets.map(q=>q.gene)].join(' ').toLowerCase();
const unit=d=>d.kind==='abc'?'ABC':d.id.endsWith('h3')?'RPGC':'RPM';
function report(msg){$('error').hidden=!msg;$('error').textContent=msg}
function sidebar(show){$('editor').hidden=!show;$('toggle').setAttribute('aria-expanded',String(show))}
function selectTrack(id,scroll=false){
 const cur=$('box-'+id),open=scroll||!cur.classList.contains('open');
 document.querySelectorAll('.opt').forEach(el=>{
  const yes=el===cur&&open;el.classList.toggle('open',yes);
  el.querySelector('.fields').hidden=!yes;
  el.querySelector('button').setAttribute('aria-expanded',String(yes))
 });
 if(scroll){sidebar(true);cur.scrollIntoView({block:'nearest'})}
}
function controls(){
 let group='',html='';
 for(const d of definitions){
  const k=d.id,c=style[k],sym=['genes','body'].includes(d.kind);
  if(d.group!==group){group=d.group;html+='<div class="heading">'+group+'</div>'}
  const name=esc(d.group+' '+d.label);
  const input=(key,type,v,params='')=>'<input type="'+type+'" id="'+k+'-'+key+'" data-key="'+key+'" value="'+v+'" '+params+' aria-label="'+name+' '+key+'">';
  html+='<div id="box-'+k+'" class="opt" data-id="'+k+'"><div class="row">'+input('color','color',c.color)+'<button aria-expanded="false" aria-controls="fields-'+k+'">'+d.label+'<span class="chev">⌄</span></button></div><div class="fields" id="fields-'+k+'" hidden>';
  const lim='min="'+d.min+'" max="'+d.max+'" step="1"';
  html+='<label class="size">'+(d.kind==='genes'?'Lane':'Height')+' (px)'+input('slider','range',c.height,lim)+input('height','number',c.height,lim)+'</label>';
  if(sym){
   html+='<label>'+(d.kind==='genes'?'Exon':'Bar')+' size (px)'+input('size','number',c.size,'min="2" max="'+(d.kind==='genes'?24:60)+'" step="1"')+'</label>';
   html+='<label>Color'+input('hex','text',c.color,'maxlength="7" spellcheck="false" pattern="#[a-fA-F0-9]{6}"')+'</label>'
  }else{
   html+='<label>Maximum · '+unit(d)+input('limit','number',c.limit??'','min="0.000000001" step="any" placeholder="Auto"')+'</label><label>Scale<select aria-label="'+name+' scale" data-key="mode" id="'+k+'-mode">';
   for(const [m,title] of [['linear','Linear'],['sqrt','Square root'],['log','Log (1 + 9x)']])html+='<option value="'+m+'"'+(c.mode===m?' selected':'')+'>'+title+'</option>';
   html+='</select></label><label>Color'+input('hex','text',c.color,'maxlength="7" spellcheck="false" pattern="#[a-fA-F0-9]{6}"')+'</label>';
   html+='<label>Range<button class="auto" type="button">Auto</button></label>'
  }
  html+='<div class="foot"><small id="read-'+k+'"></small><button class="resetOne">Reset track</button></div></div></div>'
 }
 $('settings').innerHTML=html;
 document.querySelectorAll('.opt').forEach(el=>{
  const k=el.dataset.id;
  el.querySelector('.row button').onclick=()=>selectTrack(k);
  el.querySelector('.resetOne').onclick=()=>{
   style[k]={...initial[k]};sync(k);render()
  };
  if(el.querySelector('.auto'))el.querySelector('.auto').onclick=()=>{style[k].limit=null;sync(k);render()};
  for(const ctl of el.querySelectorAll('input,select')){
   ctl.oninput=()=>{
    const c=style[k],key=ctl.dataset.key,v=ctl.value;
    if(!ctl.validity.valid)return;
    if(key==='limit'){if(!v&&ctl.validity.badInput)return;c.limit=v===''?null:+v}
    else if(['color','hex','low'].includes(key)){
     if(!/^#[a-fA-F0-9]{6}$/.test(v))return;
     c[key==='hex'?'color':key]=v.toLowerCase()
    }else if(key==='mode')c.mode=v;
    else if(v){
     c[key==='slider'?'height':key]=Number(v);
     const margin=k==='genes'?19:3;
     if(key==='size')c.height=Math.max(c.height,c.size+margin);
     else if(['te','enh','genes'].includes(k))c.size=Math.min(c.size,c.height-margin)
    }
    sync(k,ctl);render()
   };
   ctl.onblur=()=>sync(k);
  }
 })
}
function sync(k,skip){
 const c=style[k];
 $('box-'+k).querySelectorAll('input,select').forEach(ctl=>{
  if(ctl===skip)return;
  const key=ctl.dataset.key,v=c[key==='hex'?'color':key==='slider'?'height':key]??'';
  if(String(v)!==ctl.value)ctl.value=v
 })
}
function render(){
 if(!data.length)return;
 plate=draw(data[pos],style);
 $('sheet').innerHTML=plate.svg;
 for(const d of definitions){
  const id=d.id,i=plate.info[id],note=$('read-'+id),input=$(id+'-limit');
  note.classList.toggle('clip',!!i?.clip);
  if(i){
   input.placeholder='Auto · '+i.auto;
   note.textContent='0–'+Number(i.max.toPrecision(4))+' '+unit(d)+(i.clip?' · clipped':'')+(style[id].limit===null?' · auto':'')
  }else note.textContent=input?'No score here':'Genomic width fixed'
 }
}
function go(idx,updateHash=true){
 if(!data.length)return;
 pos=(idx+data.length)%data.length;
 const d=data[pos];$('locus').value=pos;style.focusGene='';
 $('focusGene').replaceChildren(new Option('All genes',''),...Object.keys(d.rna.genes).sort().map(g=>new Option(g,g)));
 $('search').value='';$('results').hidden=true;$('hint').hidden=true;
 document.title=d.ID+' · '+d.repeat+' | TE genome browser';
 if(updateHash)history.replaceState(null,'','#'+d.ID);
 render();$('canvas').scrollTo(0,0);
 if(mobile.matches)sidebar(false)
}
function jump(){go(Math.max(0,data.findIndex(d=>d.ID===location.hash.substring(1).toUpperCase())),false)}
function search(){
 const term=$('search').value.trim().toLowerCase();
 found=data.map((d,i)=>[d,i]).filter(([d])=>query(d).includes(term));
 const pane=$('results');pane.hidden=!term;pane.replaceChildren();
 if(!found.length)pane.textContent='No matching loci';
 found.forEach(([d,j])=>{
  const btn=document.createElement('button');
  btn.textContent=d.ID+'   '+d.repeat+'   ·   '+d.chrom;
  const names=document.createElement('small');names.textContent=[...new Set(d.genesets.map(t=>t.gene))].join(', ');
  btn.append(names);btn.onclick=()=>go(j);pane.append(btn)
 })
}
function save(content,name,mime){
 const url=URL.createObjectURL(new Blob([content],{type:mime})),a=document.createElement('a');
 a.href=url;a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),60000)
}
function tsv(rows){
 const header=['locus','repeat','mm10_chr','TE_start','TE_end','assignment','element','element_start','element_end','gene','TSS','selected','ABC_WT3','ABC_WT21','ABC_5xFAD'];
 const vals=rows.flatMap(d=>d.pairs.map(q=>{
  const el=d.elements.find(a=>a.element===q.element);
  return [d.ID,d.repeat,d.chrom,d.te_start,d.te_end,d.interpretation,q.element,el?.start,el?.end,q.gene,q.tss,q.focus,...q.scores].map(v=>v??'NA')
 }));
 return [header,...vals].map(r=>r.join('\t')).join('\n')+'\n'
}
function expressionTSV(rows){
 const header=['locus','mm10_chr','TE_start','TE_end','TE_strand','repeat','type','feature','WT_3mo_per_M_gene_UMI','WT_21mo_per_M_gene_UMI','5xFAD_3mo_per_M_gene_UMI','n_WT3','n_WT21','n_5xFAD'];
 const values=[];
 for(const d of rows){
  const keys=[d.ID,d.chrom,d.te_start,d.te_end,d.strand,d.repeat];
  values.push([...keys,'TE_IRescue',d.repeat,...d.rna.te,4,3,4]);
  for(const [gene,means] of Object.entries(d.rna.genes))values.push([...keys,'Gene_UMI',gene,...means,4,3,4])
 }
 return [header,...values].map(a=>a.join('\t')).join('\n')+'\n'
}
// Store the SVGs without compression in a standard ZIP. No external service.
const crcTable=Array.from({length:256},(_,r)=>{for(let k=0;k<8;k++)r=r&1?0xedb88320^(r>>>1):r>>>1;return r>>>0});
function zip(items){
 const bin=new TextEncoder(),files=[],index=[];let offset=0,len=0;
 function head(sig,items){
  const a=new Uint8Array(4+items.reduce((acc,[n])=>acc+n,0)),v=new DataView(a.buffer);
  v.setUint32(0,sig,true);let i=4;for(const [size,val] of items){v['setUint'+size*8](i,val,true);i+=size}return a
 }
 const now=new Date(),date=(now.getFullYear()-1980)*512+(now.getMonth()+1)*32+now.getDate();
 for(const [name,svg] of items){
  const n=bin.encode(name),f=bin.encode(svg);let crc=-1;
  for(const b of f)crc=(crc>>>8)^crcTable[(crc^b)&255];crc=(crc^-1)>>>0;
  const meta=[[2,20],[2,0],[2,0],[2,0],[2,date],[4,crc],[4,f.length],[4,f.length],[2,n.length],[2,0]];
  const hd=head(0x04034b50,meta),cd=head(0x02014b50,[[2,20],...meta,[2,0],[2,0],[2,0],[4,0],[4,offset]]);
  files.push(hd,n,f);index.push(cd,n);offset+=hd.length+n.length+f.length;len+=cd.length+n.length;
 }
 return new Blob([...files,...index,head(0x06054b50,[[2,0],[2,0],[2,items.length],[2,items.length],[4,len],[4,offset],[2,0]])])
}
function exportSVG(p){
 // Drop hit areas so that all editors and converters keep underlying features visible.
 return p.svg.replace(/<rect [^>]+(?:class="hit"|data-array="[^"]*")[^>]*\/>/g,'').replace(/ data-tip="[^"]*"/g,'')
}
function progress(msg){$('progress').textContent=msg;$('progress').hidden=!msg}
async function download(type,all){
 if(busy||!data.length)return;
 busy=true;report('');$('more').open=false;
 const current=pos,rows=all?data:[data[pos]],snapshot=JSON.parse(JSON.stringify(style)),saveAs=all?'Microglia_ABC36_mm10':stem(rows[0]);
 document.querySelectorAll('.exports button').forEach(b=>b.disabled=true);
 try{
  if(type==='tsv'){save(tsv(rows),saveAs+'.tsv','text/tab-separated-values');return}
  if(type==='rna'){save(expressionTSV(rows),saveAs+'_RNA.tsv','text/tab-separated-values');return}
  if(type==='bins'){
   const mode=snapshot.mapping||'weighted',out=['locus\twindow\tmm10_chr\tstart\tend\tmapping\tWT_3mo_depth_RPM\tWT_21mo_depth_RPM\t5xFAD_3mo_depth_RPM'];
   for(const d of rows){
    const windows=all?Object.keys(d.coverage):['TE',snapshot.focusGene||'Neighborhood'];
    for(const key of windows){
     const {start,step,[mode]:arr}=d.coverage[key];
     for(let i=0;i<arr[0].length;i++){
      const lo=start+i*step;
      out.push([d.ID,key,d.chrom,lo,lo+step,mode,arr[0][i],arr[1][i],arr[2][i]].join('\t'))
     }
    }
   }
   save(out.join('\n')+'\n',saveAs+'_RNA_coverage_'+mode+'.tsv','text/tab-separated-values');return
  }
  let doc;const items=[];
  for(const [i,d] of rows.entries()){
   progress('Preparing '+type.toUpperCase()+'   ·   '+d.ID+'   ·   '+(i+1)+' of '+rows.length);
   await new Promise(resolve=>setTimeout(resolve,5));
   const page=draw(d,all&&d.ID!==rows[current]?.ID?{...snapshot,focusGene:''}:snapshot),svg=exportSVG(page);
   if(type==='svg')items.push([stem(d)+'.svg',svg]);
   else{
    if(!window.jspdf?.jsPDF)throw new Error('PDF library unavailable. Reload the page and try again.');
    const w=900,h=.75*page.H;
    if(!doc){
     doc=new window.jspdf.jsPDF({unit:'pt',orientation:'portrait',format:[w,h],compress:true,putOnlyUsedFonts:true});
     doc.setProperties({title:'Microglia · '+saveAs,subject:'Mouse mm10, ATAC, WT reference H3K27ac, RNA-seq read coverage, and predicted ABC'})
    }else doc.addPage([w,h],'portrait');
    const tmp=document.createElement('div');
    tmp.innerHTML=svg.replaceAll('–','-').replaceAll('×','x');
    await doc.svg(tmp.firstElementChild,{x:0,y:0,width:w,height:h})
   }
  }
  if(doc)save(doc.output('arraybuffer'),saveAs+'.pdf','application/pdf');
  else if(all)save(zip(items),saveAs+'_SVG.zip','application/zip');
  else save(items[0][1],items[0][0],'image/svg+xml')
 }catch(e){report('Export failed. '+e.message);console.error(e)}
 finally{busy=false;progress('');document.querySelectorAll('.exports button').forEach(b=>b.disabled=false)}
}
function bind(){
 controls();selectTrack('zwt3');
 $('toggle').onclick=()=>sidebar($('editor').hidden);
 $('info').onclick=()=>$('guide').showModal();
 $('reset').onclick=()=>{style=defaults();$('focusGene').value='';$('mapping').value='weighted';for(const d of definitions)sync(d.id);render()};
 $('mapping').onchange=e=>{style.mapping=e.target.value;render()};
 $('focusGene').onchange=e=>{
  style.focusGene=e.target.value;render();
  if(mobile.matches)sidebar(false);
  const c=$('canvas'),g=$('sheet').querySelector('[data-track="geneRNA0"]');
  c.scrollTop+=g.getBoundingClientRect().top-c.getBoundingClientRect().top-80;
 };
 $('editTE').onclick=()=>selectTrack('teRNA0',true);
 $('editGene').onclick=()=>selectTrack('geneRNA0',true);
 $('previous').onclick=()=>go(pos-1);$('next').onclick=()=>go(pos+1);
 $('locus').onchange=e=>go(+e.target.value);
 $('zoom').onchange=e=>{
  const w=+e.target.value;
  $('sheet').style.width=w?w+'px':'';
  $('sheet').style.maxWidth=w?'none':'';
  $('sheet').style.minWidth=w?'':'0'
 };
 $('search').oninput=search;
 $('search').onkeydown=e=>{if(e.key==='Enter'&&found.length)go(found[0][1]);if(e.key==='Escape')$('results').hidden=true};
 document.addEventListener('keydown',e=>{
  if($('guide').open)return;
  if(e.key==='Escape'){if(mobile.matches)sidebar(false);$('more').open=false}
  if(['INPUT','SELECT','TEXTAREA'].includes(e.target.tagName)||e.ctrlKey||e.altKey||e.metaKey)return;
  if(['ArrowRight','ArrowLeft'].includes(e.key)){e.preventDefault();go(pos+(e.key==='ArrowRight'?1:-1))}
 });
 document.addEventListener('click',e=>{
  if(!e.target.closest('.search'))$('results').hidden=true;
  if(!e.target.closest('#more'))$('more').open=false;
 });
 $('sheet').onclick=e=>{
  const node=e.target.closest('[data-track]');$('hint').hidden=true;
  if(mobile.matches&&!$('editor').hidden){sidebar(false);return}
  if(node)selectTrack(node.dataset.track,true)
 };
 $('sheet').onmousemove=e=>{
  const h=$('hint'),t=e.target,attr=t.dataset;
  let m=attr.tip;
  if(attr.array!=null){
   const rna=attr.window.endsWith('RNA');
   const series=rna?ABC36plot.rnaSeries(data[pos],style,attr.window):attr.window==='z'?data[pos].zoom:data[pos].wide;
   const box=t.getBoundingClientRect(),ar=series.tracks[+attr.array];
   const i=Math.max(0,Math.min(ar.length-1,Math.floor((e.clientX-box.left)*ar.length/box.width)));
   const a=series.start+i*series.step;
   m=(rna?'RNA-seq · ':'')+groups[+attr.array]+'   /   '+data[pos].chrom+':'+bp(a)+'–'+bp(a+series.step)+'   /   '+Number(ar[i].toPrecision(5))+(attr.array==='3'?' RPGC':' RPM')
  }
  h.hidden=!m;if(!m)return;
  h.textContent=m;
  h.style.left=Math.max(6,Math.min(innerWidth-h.offsetWidth-8,e.clientX+10))+'px';
  h.style.top=Math.max(8,e.clientY-h.offsetHeight-10)+'px'
 };
 $('sheet').onmouseleave=()=>$('hint').hidden=true;
 $('canvas').onscroll=()=>$('hint').hidden=true;
 for(const [id,type,all] of [['savePdf','pdf',false],['saveSvg','svg',false],['table','tsv',false],['allPdf','pdf',true],['allSvg','svg',true],['allTable','tsv',true],['rnaTable','rna',false],['allRNA','rna',true],['bins','bins',false],['allBins','bins',true]])$(id).onclick=()=>download(type,all);
 mobile.addEventListener('change',()=>sidebar(!mobile.matches));sidebar(!mobile.matches);
 window.onhashchange=jump
}
(async()=>{
 try{
  bind();
  const req=await fetch('abc36.json?v=bam3');
  if(!req.ok)throw new Error('Data request returned '+req.status);
  const payload=await req.json();
  if(!('DecompressionStream' in window))throw Error('Use a current browser with gzip support for these RNA tracks.');
  await Promise.all(payload.map(async d=>{
   const bytes=Uint8Array.from(atob(d.depthGz),c=>c.charCodeAt(0));
   d.coverage=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).json();
   delete d.depthGz;
   for(const key of ['TE','Neighborhood',...Object.keys(d.rna.genes)]){
    const v=d.coverage[key];
    for(const method of ['weighted','unique']){
     if(v[method].length!==3||v[method].some(a=>a.length*v.step!==v.end-v.start||a.some(n=>!Number.isFinite(n)||n<0)))throw Error('Coverage check failed at '+d.ID);
    }
   }
  }));
  data=payload;
  if(data.length!==36)throw new Error('Incomplete browser data');
  $('locus').replaceChildren(...data.map((d,i)=>new Option(title(d),i)));
  jump()
 }catch(e){report('Could not load the 36 loci. '+e.message);console.error(e)}
})();
})();
