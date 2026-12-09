'use strict';
(() => {
 const $=id=>document.getElementById(id), NS='http://www.w3.org/2000/svg';
 const G=['WT_3mo','WT_21mo','5xFAD_3mo'],targets=G.slice(1);
 const pretty=k=>({'up':'RNA up','down':'RNA down','other':'Other tested','untested':'RNA untested'}[k]||k.replaceAll('_',' '));
 const pal={'Higher in both':'#b74358','Lower in both':'#2878a0','Opposite directions':'#ad7827','Tied in either':'#a7afad','Both assays':'#226c79','RNA only':'#b74358','ATAC only':'#729834','Neither':'#797c83',WT_3mo:'#637580',WT_21mo:'#2479a7','5xFAD_3mo':'#ca5637',up:'#d53e4f',down:'#3288bd',other:'#939fa4',untested:'#b9bec2',H3K4me3:'#b56b1a',H3K27me3:'#7760a6',Subfamilies:'#47778b'};
 for(const a of ['RNA','ATAC'])for(const g of G)pal[a+' · '+g]=pal[g];
 const specs={
  pool:['Selected microglial populations','ATAC log2 ratio','RNA log2 ratio',''],
  TE:['All annotated TE copies','TE-body ATAC log2 ratio','TE RNA log2 ratio','All copies, including those with zero signal. RNA is IRescue allocation per million same-nucleus gene UMIs. ATAC is mean TE-body coverage relative to each track’s normalization mean. Display offsets are 1 for RNA and 0.1 for ATAC.'],
  TEabs:['TE-copy signal by condition','log2(1 + relative ATAC coverage)','log2(1 + TE RNA per million gene UMIs)','Within each condition, every annotated copy contributes. Zero is retained. Each bin shows the mean coordinates of its member copies.'],
  genomeabs:['Genome-window signal by condition','log2(1 + relative ATAC coverage)','log2(1 + RNA coverage RPM)','All nonoverlapping mm10 windows contribute, including those outside genes and TEs. Each bin shows the mean coordinates of its member windows.'],
  genome:['Genome-wide 10 kb windows','ATAC coverage log2 ratio','RNA coverage log2 ratio','Every 10 kb window and terminal partial window on the 66 mm10 reference sequences is included. RNA is primary aligned-base coverage per million retained alignments. ATAC is relative mean coverage. Display offsets are 0.01 for RNA and 0.1 for ATAC.'],
  tracks:['Genome-wide coverage','Genomic position (Mb)','','Each point represents the true mean coverage of a 10 kb window across the included mice. Enter an X range in Mb to inspect a locus. RNA alignment coverage includes genic and intergenic signal.'],
  scatter:['C1–C5 RNA and ATAC effects','TE-body ATAC log2 ratio','RNA edgeR log2 fold change','ATAC uses an unoffset ratio over the TE body. Colors use nominal mouse-level RNA P < 0.05. These clusters were selected in part by RNA and ATAC direction.'],
  state:['RNA state and whole-microglia ATAC','Whole-microglia ATAC log2 ratio','State RNA log2 ratio','One point per TE copy before density binning. The RNA mean uses nuclei of the indicated state and an offset of 1 per million gene UMIs. The ATAC measurement covers all microglia. State 9 has one eligible WT 3 mo mouse for statistical testing.'],
  native:['Native clusters and TE subfamilies','ATAC log2 ratio','RNA log2 ratio','Within the selected assay, nuclei are grouped by their native cluster. The other assay uses whole microglia. The two assays have independently fitted clusters. A comparison needs at least two eligible mice per group.'],
  histone:['Adult microglial histone context','H3K27me3 log2(1 + CPM / 5 kb)','H3K4me3 log2(1 + CPM / 5 kb)','Both axes are measured in Zhu adult reference microglia. Color indicates the RNA response in the selected project contrast.'],
  loc:['Example locus coverage','Genomic position (Mb)','','The displayed RNA and ATAC profiles use project microglia. The histone tracks use the Zhu adult reference. Values are averaged across the covered interval within each mouse and then across mice.'],
  profile:['Adult histone profiles','Position relative to TE body (5 kb flank bins)','Reference CPM per 5 kb','The center represents the oriented TE body. Each flanking interval spans 5 kb. RNA response divides copies into groups for the selected contrast. Missing reference intervals appear as gaps.'],
  atacprofile:['Accessibility around TE copies','Position relative to TE body (250 bp flank bins)','Relative ATAC coverage','Zero is the oriented TE body. The 20 intervals on each side span 5 kb in total. Tracks are equal-weight mouse means.']
 };
 let data,windowsArray,files,activeKeys=[],colors={},custom={},hidden=new Set(),revision=0,currentSvg=null,windowPromise;
 const el=(n,attrs={},str)=>{const a=document.createElementNS(NS,n);for(const [k,v] of Object.entries(attrs))a.setAttribute(k,String(v));if(str!==undefined)a.textContent=str;return a;};
 const add=(parent,n,attrs,str)=>parent.appendChild(el(n,attrs,str));const value=id=>$(id).value;
 const show=(id,b)=>$(id).hidden=!b;
 const label=(n)=>new Intl.NumberFormat('en',{maximumFractionDigits:2}).format(n);
 async function inflate(name){
  const r=await fetch(name);if(!r.ok)throw Error('Could not load '+name+' ('+r.status+').');
  const bytes=new Uint8Array(await r.arrayBuffer());
  if(bytes[0]!==31||bytes[1]!==139)return bytes.buffer;
  return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer()
 }
 function settings(){
  const v=value('view'), mode=window.MicrogliaPools.current?.display, pool=v==='pool', lines=pool&&mode==='tracks'||['tracks','loc','profile','atacprofile'].includes(v);
  for(const [id,b] of Object.entries({pooloptions:pool,poolQC:pool,poolLists:pool,condwrap:v.endsWith('abs')||pool&&mode==='absolute',tgwrap:pool?mode==='effect':!['tracks','loc','atacprofile','TEabs','genomeabs'].includes(v),clwrap:['scatter','histone','state','loc','profile','atacprofile'].includes(v),statewrap:v==='state',nativewrap:v==='native',markwrap:v==='profile',chromwrap:v==='tracks',aswrap:['tracks','loc'].includes(v)}))show(id,b);
  $('assay').options[3].disabled=v==='tracks';if(v==='tracks'&&value('assay')==='Histone')$('assay').value='RNA';
  const all=$('cl').querySelector('[value=All]');all.disabled=['state','loc'].includes(v);if(all.disabled&&value('cl')==='All')$('cl').value='C1';
  const paired=pool&&mode==='tracks'||['tracks','loc'].includes(v)&&value('assay')==='Paired';for(const id of ['aminwrap','amaxwrap'])show(id,paired);
  $('ylow').textContent=paired?'RNA Y minimum':'Y minimum';$('yhigh').textContent=paired?'RNA Y maximum':'Y maximum';
  return {v,lines,c:value('cl'),st:value('state'),native:value('native'),mark:value('mark'),assay:value('assay'),chr:value('chrom')}
 }
 function axisReset(){for(const id of ['xmin','xmax','ymin','ymax','amin','amax'])$(id).value='';}
 function chromReset(){axisReset();if(value('view')==='tracks'){
  const c=data.contigs.find(x=>x[0]===value('chrom'));$('xmin').value=c[1]>2e7?'10':'0';$('xmax').value=c[1]>2e7?'12':Math.min(2,c[1]/1e6).toFixed(6)
 }}
 function numbersFor(v,tt){
  const box=$('numbers');box.replaceChildren();if(!['TE','genome'].includes(v))return;
  const rows=data.stats.filter(r=>r.universe===v&&tt.includes(r.target));
  const table=document.createElement('table');
  for(const cells of [['Signal in either arm',...rows.map(r=>pretty(r.target))],...['Both assays','RNA only','ATAC only','Neither','Both higher','Both lower','All features'].map((k,i)=>[k,...rows.map(r=>label(r[['Both assays','RNA only','ATAC only','Neither','both_higher','both_lower','total'][i]]))])]){
   const tr=table.insertRow();for(const t of cells){const td=document.createElement(table.rows.length===1?'th':'td');td.textContent=t;tr.appendChild(td)}
  }box.appendChild(table)
 }
 function trackStyle(keys){
  if(JSON.stringify(keys)===JSON.stringify(activeKeys))return;activeKeys=keys;const d=$('trackstyle');d.replaceChildren();
  const head=document.createElement('strong');head.textContent='Visible series and colors';d.appendChild(head);
  for(const k of keys){let row=document.createElement('div');row.className='styleitem';const ck=document.createElement('input');ck.type='checkbox';ck.checked=!hidden.has(k);ck.setAttribute('aria-label','Show '+pretty(k));ck.oninput=()=>{ck.checked?hidden.delete(k):hidden.add(k);render()};const name=document.createElement('span');name.textContent=pretty(k);
   const pick=document.createElement('input');pick.type='color';pick.value=colors[k]||pal[k]||'#316b77';pick.setAttribute('aria-label',pretty(k)+' color');pick.oninput=()=>{colors[k]=pick.value;render()};row.append(ck,name,pick);d.appendChild(row);
   const detail=document.createElement('details'),head=document.createElement('summary');head.textContent=pretty(k)+' style';detail.appendChild(head);
   const style=custom[k]||(custom[k]={});for(const [field,title,options] of [['shape','Marker',['Default','Circle','Square','Diamond']],['radius','Marker radius',null],['weight','Line width',null]]){
    const l=document.createElement('label');l.textContent=title;const input=document.createElement(options?'select':'input');input.setAttribute('aria-label',pretty(k)+' '+title);
    if(options){for(const x of options)input.add(new Option(x,x));input.value=style[field]||'Default';}else{input.type='number';input.min=field==='radius'?'0':'.2';input.max='16';input.step='.2';input.placeholder='Default';input.value=style[field]??''}
    input.oninput=()=>{style[field]=options?input.value:(input.value===''?undefined:Math.min(16,Math.max(Number(input.min),Number(input.value))));render()};l.appendChild(input);detail.appendChild(l)
   }d.appendChild(detail)}
 }
 function numberInput(id,lo,hi){let a=Number(value(id));return Math.min(hi,Math.max(lo,Number.isFinite(a)?a:lo))}
 function range(id,base,pad){const a=value(id+'min')===''?base[0]-pad:Number(value(id+'min'));const b=value(id+'max')===''?base[1]+pad:Number(value(id+'max'));if(!Number.isFinite(a+b)||a>=b)throw Error('The '+id.toUpperCase()+' maximum must exceed its minimum.');return [a,b]}
 function drawGlyph(g,x,y,r,shape,color,alpha){
  const at={fill:color,'fill-opacity':alpha};if(shape==='Square')return add(g,'rect',{...at,x:x-r,y:y-r,width:2*r,height:2*r});
  if(shape==='Diamond')return add(g,'path',{...at,d:'M '+x+' '+(y-r*1.25)+' l '+r*1.25+' '+r*1.25+' l '+(-r*1.25)+' '+r*1.25+' l '+(-r*1.25)+' '+(-r*1.25)+' Z'});
  return add(g,'circle',{...at,cx:x,cy:y,r})
 }
 function styleText(g,x,y,s,size=12,more={}){return add(g,'text',{x,y,fill:'#243b41','font-family':'Helvetica, Arial, sans-serif','font-size':size,...more},s)}
 function makePanels(opts,tt){
  const {v,c,st,native,mark,assay,chr}=opts;
  if(v==='pool')return window.MicrogliaPools.getPanels(tt,value('cond'));
  if(v.endsWith('abs'))return (value('cond')==='all'?G:[value('cond')]).map(g=>({title:pretty(g),series:data[v][g]}));
  if(['tracks','loc'].includes(v)&&assay==='Paired')return ['RNA','ATAC'].map(a=>{
   const panel=makePanels({...opts,assay:a},tt)[0];panel.assay=a;panel.series=Object.fromEntries(Object.entries(panel.series).map(([k,s])=>[a+' · '+k,s]));return panel});
  if(v==='tracks'){
   const [_,size,index,n]=data.contigs.find(x=>x[0]===chr);const a=assay==='RNA'?0:3;
   const lo=value('xmin')===''?0:Number(value('xmin')),hi=value('xmax')===''?size/1e6:Number(value('xmax'));
   const series={};
   for(let j=0;j<3;j++){const rows=[];for(let i=Math.max(0,Math.floor(lo*100)-1);i<Math.min(n,Math.ceil(hi*100)+1);i++){
    const x=(i*10000+Math.min(size,(i+1)*10000))/2e6,y=windowsArray[(index+i)*6+a+j];rows.push([x,Number.isFinite(y)?y:null]);}series[G[j]]={n:rows.length,data:rows}}
   return [{title:chr+' · '+assay,series}]
  }
  if(v==='loc')return [{title:c+' · '+data.loc[c].locus,series:data.loc[c][assay]}];
  if(v==='atacprofile')return [{title:c,series:data.atacprofile[c]}];
  return tt.map(t=>{let key=({scatter:t+'/'+c,histone:t+'/'+c,state:t+'/'+c+'/'+st,native:t+'/'+native,profile:t+'/'+c+'/'+mark})[v]||t;
   return {title:pretty(t)+' vs WT 3mo'+(['scatter','state','histone','profile'].includes(v)?' · '+c:'')+(v==='state'?' · state '+st:'')+(v==='native'?' · '+native:'')+(v==='profile'?' · '+mark:''),series:data[v][key]||{}}
  })
 }
 function ticks(a,b){const step=(b-a)/4;const mag=10**Math.floor(Math.log10(step));const st=([1,2,2.5,5,10].find(i=>i*mag>=step-1e-10)||10)*mag;const list=[];for(let i=Math.ceil(a/st-1e-9);i*st<=b+1e-10&&list.length<12;i++)list.push(i*st);return list}
 function fmt(n,step){if(n!==0&&(Math.abs(n)<.001||Math.abs(n)>=1e5))return n.toExponential(1);return Number(n.toFixed(Math.min(9,Math.max(0,2-Math.floor(Math.log10(step)))))).toString()}
 let firstPool=true;
 async function render(){
  const rev=++revision;currentSvg=null;$('svg').disabled=$('pdf').disabled=true;
  try{
   const o=settings(),{v,lines,assay}=o,tt=value('tg')==='both'?targets:[value('tg')];
   if(v==='pool'){
    const pool=window.MicrogliaPools;await pool.init(()=>{if(value('view')==='pool')render()},l=>{
      axisReset();if(l.display==='tracks'){const len=data.contigs.find(c=>c[0]===l.chrom)[1];$('xmin').value=len>2e7?'10':'0';$('xmax').value=len>2e7?'12':Math.min(2,len/1e6)}
    });
    if(rev!==revision)return;
    if(firstPool){firstPool=false;await pool.apply();return}
    if(pool.dirty||!pool.current){$('status').textContent='Apply the population selection to update the figure.';for(const id of ['plot','method','numbers','poolQC'])$(id).replaceChildren();trackStyle([]);return}
    $('poolQC').textContent=pool.qcText();
   }
   if(v==='tracks'&&!windowsArray){$('status').textContent='Loading all genome windows…';
    windowPromise??=inflate('microglia_windows.f32.gz').then(b=>new Float32Array(b)).catch(e=>{windowPromise=null;throw e});
    windowsArray=await windowPromise;if(rev!==revision)return}
   const panels=makePanels(o,tt),spec=specs[v].slice(),keys=[...new Set(panels.flatMap(p=>Object.keys(p.series)))].sort((a,b)=>Object.keys(pal).indexOf(a)-Object.keys(pal).indexOf(b));
   if(v==='pool'){const l=window.MicrogliaPools.current, unit={subfamily:'TE subfamilies',copy:'TE copies',win:'10 kb genome windows'}[l.unit];
    spec[0]=unit+' · selected microglia';spec[3]=window.MicrogliaPools.notes();
    if(l.display==='absolute'){spec[1]='log2(1 + normalized ATAC signal)';spec[2]='log2(1 + normalized RNA signal)'}
    if(l.display==='tracks')spec[1]='Genomic position (Mb)';
   }
   if(v==='scatter'&&o.c==='All'){spec[0]='RNA and ATAC effects across TE copies';spec[3]='ATAC uses an unoffset TE-body coverage ratio. Colors reflect nominal mouse-level RNA P < 0.05. Eligible copies have both a fitted RNA effect and a finite ATAC ratio.'}
   trackStyle(keys);numbersFor(v,tt);
   const paired=panels.some(p=>p.assay);const W=numberInput('width',480,2400),H=numberInput('height',320,1600),font=W<660?11:13;
   let ylbl=spec[2];if(['tracks','loc'].includes(v))ylbl=assay==='RNA'?'RNA alignment coverage (RPM)':assay==='ATAC'?'Relative ATAC coverage':'Reference CPM per 5 kb';
   let ext=[Infinity,-Infinity,Infinity,-Infinity],maxCount=1,visible=0;
   for(const p of panels)for(const [k,s] of Object.entries(p.series)){if(hidden.has(k))continue;
    for(const [x,y,n] of s.data){if(y===null)continue;ext=[Math.min(ext[0],x),Math.max(ext[1],x),Math.min(ext[2],y),Math.max(ext[3],y)];maxCount=Math.max(maxCount,n||1);visible++}
    if(s.bounds&&s.n)ext=[Math.min(ext[0],s.bounds[0]),Math.max(ext[1],s.bounds[1]),Math.min(ext[2],s.bounds[2]),Math.max(ext[3],s.bounds[3])]
   }
   if(!visible)ext=[0,1,0,1];if(ext[0]===ext[1]){ext[0]-=.5;ext[1]+=.5}if(ext[2]===ext[3]){ext[2]-=.5;ext[3]+=.5}
   const xr=range('x',ext.slice(0,2),(ext[1]-ext[0])*.028),sharedY=paired?null:range('y',ext.slice(2),(ext[3]-ext[2])*.05);
   const tf=value('axis')==='linear'?x=>x:x=>Math.sign(x)*Math.log1p(Math.abs(x));
   const svg=el('svg',{xmlns:NS,viewBox:'0 0 '+W+' '+H,width:W,height:H,role:'img','aria-label':spec[0]});
   add(svg,'title',{},spec[0]);add(svg,'desc',{},spec[3]);add(svg,'rect',{x:0,y:0,width:W,height:H,fill:'#fff'});
   styleText(svg,20,29,spec[0],Math.min(23,W/36),{'font-weight':'bold'});
   if(v==='pool')styleText(svg,20,45,window.MicrogliaPools.current.plans.map((p,i)=>(i?'ATAC':'RNA')+' · '+p.selection).join('     '),Math.min(11,W/72));
   const defs=add(svg,'defs'),top=85,bottom=H-93,left=W<700?68:86,right=25,gap=panels.length>1&&!paired?44:0,pw=paired?W-left-right:(W-left-right-gap*(panels.length-1))/panels.length;
   const shape=value('shape'),radius=numberInput('radius',0,14),opacity=numberInput('opacity',.05,1);
   panels.forEach((p,i)=>{
    const top=paired?(i===0?78:Math.round((H-40)/2)+24):85,bottom=paired?(i===0?Math.round((H-40)/2)-32:H-100):H-93;
    let yr=sharedY;if(paired){let lo=Infinity,hi=-Infinity;for(const [k,s] of Object.entries(p.series))if(!hidden.has(k))for(const [,y] of s.data)if(y!==null){lo=Math.min(lo,y);hi=Math.max(hi,y)}
     if(!Number.isFinite(lo)||lo===hi){lo=0;hi=Math.max(1,hi||0)}yr=range(i===0?'y':'a',[lo,hi],(hi-lo)*.05)}
    const x0=left+(paired?0:i*(pw+gap)),xp=x=>x0+(tf(x)-tf(xr[0]))/(tf(xr[1])-tf(xr[0]))*pw,yp=y=>bottom-(tf(y)-tf(yr[0]))/(tf(yr[1])-tf(yr[0]))*(bottom-top);
    styleText(svg,x0+pw/2,paired?top-12:58,p.title+(paired&&v==='loc'?' · '+p.assay:''),W<690?10:14,{'text-anchor':'middle','font-weight':'bold'});
    const clip='view-'+i,cp=add(defs,'clipPath',{id:clip});add(cp,'rect',{x:x0,y:top,width:pw,height:bottom-top});
    const line=(x1,y1,x2,y2,stroke)=>add(svg,'line',{x1,y1,x2,y2,stroke,'stroke-width':.85});
    for(const y of ticks(...yr)){const yp0=yp(y);line(x0,yp0,x0+pw,yp0,y===0?'#88999b':'#e2e8e7');if(i===0||paired)styleText(svg,x0-7,yp0+4,fmt(y,yr[1]-yr[0]),font-1,{'text-anchor':'end'})}
    for(const x of ticks(...xr)){const xp0=xp(x);line(xp0,bottom,xp0,bottom+4,'#708184');if(x===0)line(xp0,top,xp0,bottom,'#aab8b8');styleText(svg,xp0,bottom+18,fmt(x,xr[1]-xr[0]),font-1,{'text-anchor':'middle'})}
    line(x0,top,x0,bottom,'#536c70');line(x0,bottom,x0+pw,bottom,'#536c70');
    const plot=add(svg,'g',{'clip-path':'url(#'+clip+')'});
    let measured=false;
    for(const [k,s] of Object.entries(p.series)){
     if(hidden.has(k)||!s.n)continue;measured=true;const color=colors[k]||pal[k]||'#316b77',sty=custom[k]||{},r0=sty.radius??radius,marker=sty.shape&&sty.shape!=='Default'?sty.shape:shape;
     if(lines){
      let d='',on=false;
      for(const [x,y] of s.data){if(y===null){on=false;continue}d+=(on?' L ':' M ')+xp(x).toFixed(2)+' '+yp(y).toFixed(2);on=true}
      if(d)add(plot,'path',{d,fill:'none',stroke:color,'stroke-width':sty.weight??numberInput('weight',.2,10),'stroke-opacity':opacity,'stroke-linejoin':'round'});
     }
     if(!lines||$('symbols').checked)for(const [x,y,n,name] of s.data){
      if(y===null||x<xr[0]||x>xr[1]||y<yr[0]||y>yr[1]||r0===0)continue;
      const rr=lines?r0:r0*(.54+1.40*Math.sqrt(Math.log1p(n)/Math.log1p(maxCount)));const glyph=drawGlyph(plot,xp(x),yp(y),rr,marker,color,opacity);
      add(glyph,'title',{},(name?name+' · ':'')+pretty(k)+' · '+Number(x.toPrecision(6))+', '+Number(y.toPrecision(6))+(lines?'':' · '+label(n)+' features'))
     }
    }
    if(paired){const yy=(top+bottom)/2;styleText(svg,19,yy,i===0?'RNA coverage (RPM)':v==='pool'?'ATAC coverage (RPM)':'Relative ATAC coverage',font-1,{transform:'rotate(-90 19 '+yy+')','text-anchor':'middle'})}
    if(!measured)styleText(svg,x0+pw/2,(bottom+top)/2,'No eligible plotted values',12,{'text-anchor':'middle'});
   });
   styleText(svg,(W+left-right)/2,bottom+40,spec[1],font,{'text-anchor':'middle'});
   const yy=(top+bottom)/2;if(!paired)styleText(svg,20,yy,ylbl,font,{transform:'rotate(-90 20 '+yy+')','text-anchor':'middle'});
   let pos=left,legendRow=0;for(const k of keys.filter(k=>!hidden.has(k))){const span=Math.max(55,pretty(k).length*(font*.49)+26);if(pos+span>W-8){legendRow++;pos=left}const y=H-(paired?43:32)+legendRow*14,col=colors[k]||pal[k]||'#316b77';
    if(lines)add(svg,'line',{x1:pos-3,y1:y-4,x2:pos+10,y2:y-4,stroke:col,'stroke-width':2.2});else drawGlyph(svg,pos+3,y-4,3.8,custom[k]?.shape&&custom[k].shape!=='Default'?custom[k].shape:shape,col,1);
    styleText(svg,pos+15,y,pretty(k),font-1);pos+=span}
   styleText(svg,left,H-10,v==='pool'&&window.MicrogliaPools.current.unit==='subfamily'?'Each point represents one TE subfamily.':lines?'Equal-weight mouse means or adult reference signal as labeled.':'Marker area increases with log bin count. Each eligible feature contributes once per comparison.',Math.min(11,W/72));
   $('plot').replaceChildren(svg);currentSvg=svg;$('svg').disabled=$('pdf').disabled=false;
   $('status').textContent=lines?'Measured signal · '+(v==='loc'?data.loc[o.c].locus:'mm10'):(v==='pool'&&window.MicrogliaPools.current.unit==='subfamily'?'Per-subfamily display · ':'Density display · ')+panels.map(p=>label(Object.entries(p.series).reduce((a,[k,s])=>a+(hidden.has(k)?0:s.n),0))+' features').join(' / ');
   $('method').textContent=spec[3];return svg;
  }catch(e){if(rev===revision){$('plot').replaceChildren();$('status').textContent=e.message;}return null}
 }
 function save(blob,name){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),60000)}
 function fname(){return ['microglia',value('view'),value('tg'),...['cond','cl','state','native','mark','assay','chrom'].filter(id=>!$(id).parentElement.hidden).map(value)].join('_').replace(/[^\w.-]/g,'_')}
 $('svg').onclick=()=>{if(currentSvg)save(new Blob([new XMLSerializer().serializeToString(currentSvg)],{type:'image/svg+xml'}),fname()+'.svg')};
 $('pdf').onclick=async()=>{if(!currentSvg)return;const snap=currentSvg.cloneNode(true),filename=fname(),w=+snap.getAttribute('width'),h=+snap.getAttribute('height');snap.setAttribute('width',w*.75);snap.setAttribute('height',h*.75);
  const box=document.createElement('div');box.style.cssText='position:fixed;left:-20000px;top:0;background:white;';box.appendChild(snap);document.body.appendChild(box);$('pdf').disabled=true;
  try{const pdf=new window.jspdf.jsPDF({unit:'pt',orientation:w>=h?'landscape':'portrait',format:[w*.75,h*.75],compress:true});await pdf.svg(snap,{x:0,y:0,width:w*.75,height:h*.75});pdf.save(filename+'.pdf')}
  catch(e){$('status').textContent='PDF export failed. '+e.message}finally{box.remove();$('pdf').disabled=!currentSvg}};
 $('reset').onclick=()=>{colors={};custom={};hidden.clear();activeKeys=[];for(const [id,n] of Object.entries({axis:'linear',width:1060,height:470,radius:2.6,weight:1.8,shape:'Circle',opacity:.85}))$(id).value=n;$('symbols').checked=false;chromReset();render()};
 for(const id of ['view','tg','cond','cl','state','native','mark','assay','chrom','xmin','xmax','ymin','ymax','amin','amax','width','height','radius','weight','shape','opacity','axis','symbols']){
  $(id).addEventListener('input',()=>{if(!data)return;if(['view','chrom'].includes(id))chromReset();else if(id==='assay'){for(const k of ['ymin','ymax','amin','amax'])$(k).value=''}else if(['cl','native','state','mark'].includes(id))axisReset();render()})
 }
 async function fileButtons(){
  const response=await fetch('microglia_signal_files.json');if(!response.ok)throw Error('Source file index unavailable');files=await response.json();
  for(const f of files.files){const b=document.createElement('button');b.textContent=f.label+' ('+Math.round(f.bytes/1048576)+' MiB)';$('files').appendChild(b);
   b.onclick=async()=>{b.disabled=true;const chunks=[];let total=0;try{
    for(const part of f.parts){const url=files.base+part;let r=await fetch(url);if(!r.ok)throw Error('Download failed at '+part);const a=await r.arrayBuffer();chunks.push(a);total+=a.byteLength;$('fileStatus').textContent=f.name+' · '+Math.round(total*100/f.bytes)+'%'}
    const blob=new Blob(chunks,{type:'application/octet-stream'});if(total!==f.bytes)throw Error('Size check failed');
    const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',await blob.arrayBuffer())),c=>c.toString(16).padStart(2,'0')).join('');if(hash!==f.sha256)throw Error('Checksum mismatch');
    save(blob,f.name);$('fileStatus').textContent='Verified and downloaded '+f.name
   }catch(e){$('fileStatus').textContent=e.message+'. You can retry this download.'}finally{b.disabled=false}}
  }
 }
 async function start(){try{
  data=JSON.parse(new TextDecoder().decode(await inflate('microglia_signal_data.json.gz?v=pop2')));
  for(const c of data.contigs)$('chrom').add(new Option(c[0],c[0]));
  for(const k of Object.keys(data.native).filter(k=>k.startsWith(targets[0]+'/'))){const n=k.split('/')[1];$('native').add(new Option(n,n))}
  if(new URLSearchParams(location.search).get('view')==='pool')$('view').value='pool';
  await render();await fileButtons()
 }catch(e){$('status').textContent=e.message}}
 start()
})();
