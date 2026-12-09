'use strict';
window.MicrogliaPools=(()=>{
 const $=id=>document.getElementById(id),G=['WT_3mo','WT_21mo','5xFAD_3mo'],axes=['RNA','ATAC'];
 const title=k=>k.replaceAll('_',' '),groups=['Higher in both','Lower in both','Opposite directions','Tied in either'],det=['Both assays','RNA only','ATAC only','Neither'];
 let exportingList=false;
 let S,M,task,version=0,dirty=true,last=null,onchange,onreset,format,nCache=new Map();
 function e(tag,p,text){const n=document.createElement(tag);if(text)n.textContent=text;if(p)p.appendChild(n);return n}
 async function readGzip(file){
  const res=await fetch(file);if(!res.ok)throw Error('Missing dataset '+res.status);const bytes=await res.arrayBuffer();return unpack(bytes)
 }
 async function unpack(bytes){let a=new Uint8Array(bytes);return a[0]===31&&a[1]===139?new Response(new Blob([a]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer():bytes}
 async function init(callback,reset){
  onchange=callback;onreset=reset;if(!task)task=(async()=>{
   const enc=new TextDecoder();[S,M]=await Promise.all([readGzip('pool_selector.json.gz').then(b=>JSON.parse(enc.decode(b))),fetch('pool_coordinates.json').then(r=>r.json())]);
   const host=$('pooloptions');for(const a of axes){
    const sec=e('fieldset',host);e('legend',sec,a+' nuclei');
    const mode=select(sec,'pool'+a+'Mode','Population',[['merged','Merge all clusters'],['choose','Select or merge clusters'],['direct','All nuclei · ignore labels']]);
    if(a==='RNA')select(sec,'poolRNAScheme','RNA labels',[['native','Native clusters (24)'],['states','Broad states (0, 1, 2, 9)']]);
    const box=e('div',sec);box.id='pool'+a+'Checks';box.className='clusterchecks';mode.oninput=()=>{checkboxes(a);invalidate()};
    if(a==='RNA')$('poolRNAScheme').oninput=()=>{checkboxes(a);invalidate()};checkboxes(a)
   }
   select(host,'poolUnit','Feature',[['subfamily','All TE subfamilies'],['copy','Individual TE copies'],['win','Genome windows (10 kb)']]);
   select(host,'poolChrom','Genomic scope',[['all','All chromosomes'],...Object.keys(M.chroms).map(c=>[c,c])]);
   select(host,'poolDisplay','Display',[['effect','Target vs WT 3 mo'],['absolute','Signal per condition'],['tracks','Paired regional coverage tracks']]);
   $('poolDisplay').oninput=()=>{if($('poolDisplay').value==='tracks'){$('poolUnit').value='win';if($('poolChrom').value==='all')$('poolChrom').value='chr1'}options();invalidate()};
   $('poolUnit').oninput=()=>{if($('poolUnit').value!=='win'&&$('poolDisplay').value==='tracks')$('poolDisplay').value='effect';options();invalidate()};
   $('poolChrom').oninput=()=>{if($('poolChrom').value==='all'&&$('poolDisplay').value==='tracks')$('poolDisplay').value='effect';options();invalidate()};
   const btn=e('button',host,'Apply populations');btn.type='button';btn.id='poolApply';btn.onclick=()=>apply().catch(err=>failure(err));
   const dl=e('button',host,'Download selection TSV.gz');dl.type='button';dl.id='poolTsv';dl.onclick=()=>download().catch(err=>failure(err));dl.disabled=true;
   if(new URLSearchParams(location.search).get('feature')==='copy')$('poolUnit').value='copy';
   initCopyLists();
   const note=e('p',host);note.id='poolNote';note.setAttribute('role','status');options()
  })().catch(err=>{task=null;throw err});await task;
 }
 function select(host,id,label,options){const l=e('label',host,label);const s=e('select',l);s.id=id;for(const [v,t] of options)s.add(new Option(t,v));return s}
 function options(){$('poolChrom').parentElement.hidden=$('poolUnit').value==='subfamily'}
 function failure(err){$('poolNote').textContent=err.message;$('poolApply').disabled=false}
 function invalidate(){dirty=true;version++;refreshCopyLists();$('poolNote').textContent='Selections changed. Apply populations to calculate this comparison.';$('poolTsv').disabled=true;onchange()}
 function checkboxes(a){
  const box=$('pool'+a+'Checks'),choose=$('pool'+a+'Mode').value==='choose';box.hidden=!choose;box.replaceChildren();
  if(!choose)return;const labels=a==='RNA'&&$('poolRNAScheme').value==='states'?[0,1,2,9]:S.native_labels[a];
  for(const k of labels){const l=e('label',box);const c=e('input',l);c.type='checkbox';c.checked=k===labels[0];c.value=k;c.setAttribute('aria-label',a+' cluster '+k);l.append(document.createTextNode(' '+k));c.oninput=invalidate}
 }
 function plan(a){
  const mode=$('pool'+a+'Mode').value,scheme=a==='RNA'?$('poolRNAScheme').value:'native',ids=scheme==='states'?[0,1,2,9]:S.native_labels[a];
  const chosen=mode==='choose'?[...$('pool'+a+'Checks').querySelectorAll('input:checked')].map(n=>Number(n.value)):ids;
  if(mode==='choose'&&chosen.length===0)throw Error('Select at least one '+a+' cluster.');
  const selection=mode==='direct'?'all nuclei, labels ignored':mode==='merged'?'all '+ids.length+' '+(scheme==='states'?'states':'clusters')+' merged':(scheme==='states'?'states ':'clusters ')+chosen.join(', ');
  return {selection,animals:S.assays[a].map(m=>{
   const k=mode==='direct'?[a==='RNA'?28:12]:chosen.map(x=>scheme==='states'?24+ids.indexOf(x):x);
   const blocks=mode==='direct'?[m.direct]:chosen.map(x=>m[scheme][x]).filter(Boolean);
   const n=blocks.reduce((v,b)=>v+b.n,0),d=blocks.reduce((v,b)=>v+b.d,0),reads=k.reduce((v,i)=>v+M.reads[a+'/'+m.mouse][i],0);
   return {id:m.mouse,group:G.indexOf(m.g),sex:m.sex,k:new Set(k),n,d,reads,blocks}
  })}
 }
 function tableForFamilies(plans){
  const n=S.features.length,means=Array.from({length:6},()=>new Float64Array(n)),N=new Int32Array(6);
  axes.forEach((a,ai)=>{for(const m of plans[ai].animals){if(m.d<=0||!m.n)continue;const ix=ai*3+m.group;N[ix]++;const factor=1e6/m.d;
   for(const block of m.blocks)for(let i=0;i<n;i++)means[ix][i]+=block.v[i]*factor
  }});for(let z=0;z<6;z++)for(let i=0;i<n;i++)means[z][i]=N[z]?means[z][i]/N[z]:NaN;
  return {key:'subfamily',n,means,name:i=>S.features[i]}
 }
 async function file(name){
  if(name.startsWith('small_')&&nCache.has(name))return nCache.get(name);
  for(let attempt=0;;attempt++){
   try{
    const r=await fetch(M.base+name);if(!r.ok)throw Error('Could not load '+name+' ('+r.status+').');
    const a=await r.arrayBuffer();if(name.startsWith('small_'))nCache.set(name,a);return a
   }catch(err){if(attempt>=3)throw err;await new Promise(resolve=>setTimeout(resolve,750*2**attempt))}
  }
 }
 async function coords(kind,c,plans){
  const res=M.resources[kind][c],parts=await Promise.all(res.parts.map(file));let gz=parts.length===1?parts[0]:await new Blob(parts).arrayBuffer();
  if(res.offset!==undefined)gz=gz.slice(res.offset,res.offset+res.bytes);if(gz.byteLength!==res.bytes)throw Error('Incomplete file for '+c);
  const digest=new Uint8Array(await crypto.subtle.digest('SHA-256',gz));if(Array.from(digest,x=>x.toString(16).padStart(2,'0')).join('')!==res.sha256)throw Error('Checksum mismatch for '+c);
  const buf=await unpack(gz),u=new Uint32Array(buf),fl=new Float32Array(buf),n=u[1];if(u[0]!==20261209||u[2]!==Number(kind==='copy'))throw Error('Unrecognized data format');let k=3;
  const take=()=>{const v=u.subarray(k,k+n);k+=n;return v};const starts=kind==='copy'?take().slice():null,lens=kind==='copy'?take().slice():null,ft=kind==='copy'?take().slice():null;
  const means=Array.from({length:6},()=>new Float64Array(n)),N=new Int32Array(6),L=M.chroms[c];
  for(let ai=0;ai<2;ai++){const special=kind==='copy'&&ai===0;for(const m of plans[ai].animals){
   const z=ai*3+m.group,depth=special?m.d:m.reads;const eligible=m.n>0&&depth>0&&(c!=='chrY'||m.sex==='male');
   if(eligible)N[z]++;const factor=1e6/depth,end=ai===0?29:13;
   for(let j=0;j<end;j++){
    const nz=u[k++],di=k,vi=k+nz;k+=2*nz;
    if(!eligible||!m.k.has(j))continue;let row=0;const v=special?fl:u;
    for(let i=0;i<nz;i++){row+=u[di+i];means[z][row]+=v[vi+i]*factor}
   }
  }}
  if(k!==u.length)throw Error('Coordinate payload length mismatch');
  for(let z=0;z<6;z++){const special=kind==='copy'&&z<3;for(let i=0;i<n;i++)means[z][i]=N[z]?means[z][i]/N[z]/(special?1:lens?lens[i]:Math.min(10000,L-i*10000)):NaN}
  return {key:c,n,means,starts,lens,ft,name:i=>kind==='copy'?c+':'+starts[i]+'-'+(starts[i]+lens[i])+':'+(ft[i]%2?'-':'+')+':'+M.taxa[ft[i]>>>1]:c+':'+(i*10000)+'-'+Math.min((i+1)*10000,L)}
 }
 function direction(dx,dy){
  if(dx===0||dy===0)return 3;
  if(dx>0&&dy>0)return 0;
  if(dx<0&&dy<0)return 1;
  return 2
 }
 function point(b,i,target,mode,unit){
  const j=target,A=b.means,x0=A[3][i],xt=A[3+j][i],y0=A[0][i],yt=A[j][i];if(mode==='absolute')return [Math.log2(1+xt),Math.log2(1+yt),xt>0?(yt>0?0:2):(yt>0?1:3)];
  const ox=unit==='subfamily'?1:.01,oy=unit==='win'?.01:1,dx=xt-x0,dy=yt-y0;
  return [Math.log2((xt+ox)/(x0+ox)),Math.log2((yt+oy)/(y0+oy)),direction(dx,dy)]
 }
 function summarize(blocks,unit,display){
  const result={},names=display==='effect'?groups:det;
  for(const j of display==='effect'?[1,2]:[0,1,2]){
   const ext=[Infinity,-Infinity,Infinity,-Infinity],s=Object.fromEntries(names.map(k=>[k,{n:0,data:[]}]));
   for(const b of blocks)for(let i=0;i<b.n;i++){const [x,y,g]=point(b,i,j,display,unit);if(!Number.isFinite(x+y))continue;s[names[g]].n++;
    if(unit==='subfamily')s[names[g]].data.push([x,y,1,b.name(i)]);
    else{if(x<ext[0])ext[0]=x;if(x>ext[1])ext[1]=x;if(y<ext[2])ext[2]=y;if(y>ext[3])ext[3]=y}
   }
   if(unit!=='subfamily'&&ext[0]!==Infinity){const side=56,size=side*side,X=new Float64Array(4*size),Y=new Float64Array(4*size),N=new Uint32Array(4*size);
    for(const b of blocks)for(let i=0;i<b.n;i++){const [x,y,g]=point(b,i,j,display,unit);if(!Number.isFinite(x+y))continue;
     const bx=Math.min(side-1,Math.floor((x-ext[0])/(ext[1]-ext[0]||1)*side)),by=Math.min(side-1,Math.floor((y-ext[2])/(ext[3]-ext[2]||1)*side)),k=g*size+bx*side+by;
     N[k]++;X[k]+=x;Y[k]+=y}
    for(let k=0;k<N.length;k++)if(N[k])s[names[Math.floor(k/size)]].data.push([X[k]/N[k],Y[k]/N[k],N[k]]);
   }
   result[G[j]]=s
  }return result
 }
 async function apply(){
  if(!S)return;const plans=axes.map(plan),unit=$('poolUnit').value,chrom=$('poolChrom').value,display=$('poolDisplay').value,my=++version;
  const btn=$('poolApply'),msg=$('poolNote');btn.disabled=true;dirty=true;refreshCopyLists();$('poolTsv').disabled=true;
  try{
   const blocks=[];if(unit==='subfamily')blocks.push(tableForFamilies(plans));
   else{const all=chrom==='all'?Object.keys(M.resources[unit]):[chrom];for(let j=0;j<all.length;j++){if(my!==version)return;const c=all[j];msg.textContent='Reading '+c+' · '+(j+1)+' of '+all.length;
     if(!M.resources[unit][c])continue;blocks.push(await coords(unit,c,plans))}}
   if(my!==version)return;
   const series=display==='tracks'?{}:summarize(blocks,unit,display),total=blocks.reduce((a,b)=>a+b.n,0);
   last={plans,unit,chrom,display,blocks,series,total};dirty=false;
   if(unit==='copy')Object.assign(last,copyCounts(last));
   refreshCopyLists();onreset(last);$('poolTsv').disabled=false;
   msg.textContent=axes.map((a,i)=>a+' · '+plans[i].selection).join(' | ')+'. '+total.toLocaleString('en')+' features.';onchange()
  }finally{btn.disabled=false}
 }
 const contrasts=[{index:1,label:'WT 21 mo',id:'WT_21mo'},{index:2,label:'5xFAD 3 mo',id:'5xFAD_3mo'}];
 const directions=['Higher in both','Lower in both'];
 const regionNames=['WT 21 mo only','Shared','5xFAD only'];
 const regionIds=['WT_21mo_only','shared','5xFAD_3mo_only'];
 function vennRegion(youngAged,disease,group){
  if(youngAged<0||disease<0)return -1;
  if(youngAged===group)return disease===group?1:0;
  return disease===group?2:-1
 }
 function copyCounts(state){
  const listCounts=[[0,0],[0,0]],vennCounts=[[0,0,0],[0,0,0]],unassessed=[0,0];
  for(const block of state.blocks)for(let i=0;i<block.n;i++){
   const aged=copyGroup(block,i,1),disease=copyGroup(block,i,2);
   if(aged>=0&&aged<2)listCounts[0][aged]++;
   if(disease>=0&&disease<2)listCounts[1][disease]++;
   for(let group=0;group<2;group++){
    const region=vennRegion(aged,disease,group);
    if(region>=0)vennCounts[group][region]++;
    else if((aged===group&&disease<0)||(disease===group&&aged<0))unassessed[group]++
   }
  }
  return {listCounts,vennCounts,unassessed}
 }
 function copyGroup(b,i,j){
  const a=b.means,dx=a[3+j][i]-a[3][i],dy=a[j][i]-a[0][i];
  return Number.isFinite(dx)&&Number.isFinite(dy)?direction(dx,dy):-1
 }
 // Distance between circle centers that gives the measured intersection area.
 function centerDistance(r,s,sharedArea){
  if(sharedArea===0)return r+s+0.07*Math.max(r,s);
  const maxArea=Math.PI*Math.min(r,s)**2;
  if(sharedArea>=maxArea*(1-1e-12))return Math.abs(r-s);
  let lo=Math.abs(r-s),hi=r+s;
  const acos=x=>Math.acos(Math.max(-1,Math.min(1,x)));
  for(let n=0;n<52;n++){
   const d=(lo+hi)/2;
   const a=acos((d*d+r*r-s*s)/(2*d*r)),b=acos((d*d+s*s-r*r)/(2*d*s));
   const area=r*r*(a-Math.sin(2*a)/2)+s*s*(b-Math.sin(2*b)/2);
   if(area>sharedArea)lo=d;else hi=d
  }
  return (lo+hi)/2
 }
 function vennChart(state,group){
  const counts=state.vennCounts[group],left=counts[0]+counts[1],right=counts[1]+counts[2];
  const ns='http://www.w3.org/2000/svg',svg=document.createElementNS(ns,'svg'),width=448;
  function node(tag,attrs,content){
   const el=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);
   if(content!==undefined)el.textContent=content;svg.append(el);return el
  }
  const text=(x,y,content,size=13,attrs={})=>node('text',{x,y,fill:'#20363b','font-family':'Arial, sans-serif','font-size':size,...attrs},content);
  const num=n=>n.toLocaleString('en'),heading=group===0?'Higher in RNA and ATAC':'Lower in RNA and ATAC';
  const lines=state.plans.flatMap((p,i)=>{
   const words=(axes[i]+' · '+p.selection).split(' '),parts=[''];
   for(const w of words){const k=parts.length-1;if((parts[k]+' '+w).length>65)parts.push(w);else parts[k]=(parts[k]+' '+w).trim()}
   return parts
  });
  const height=307+lines.length*14;
  for(const [k,v] of Object.entries({xmlns:ns,width,height,viewBox:'0 0 '+width+' '+height,role:'img','aria-label':heading+' relative to WT 3 mo'}))svg.setAttribute(k,v);
  node('title',{},heading+' relative to WT 3 mo');node('desc',{},regionNames.map((name,i)=>name+' '+num(counts[i])).join(', ')+'. '+lines.join('. '));
  node('rect',{x:0,y:0,width,height,fill:'#ffffff'});
  text(14,26,heading,20,{'font-weight':'bold'});text(14,48,'Compared with WT 3 mo · '+(state.chrom==='all'?'all chromosomes':state.chrom),12);
  for(const [x,color,label] of [[15,'#217e89','WT 21 mo · '+num(left)],[236,'#bc5b3e','5xFAD 3 mo · '+num(right)]]){
   node('circle',{cx:x+4,cy:70,r:4.5,fill:color});text(x+14,74,label,13,{'font-weight':'bold'})
  }
  if(left||right){
   const r=Math.sqrt(left/Math.PI),s=Math.sqrt(right/Math.PI),d=centerDistance(r,s,counts[1]);
   const minX=left&&right?Math.min(-r,d-s):left?-r:d-s,maxX=left&&right?Math.max(r,d+s):left?r:d+s;
   const scale=Math.min(396/(maxX-minX),74/Math.max(r,s)),x=224-(minX+maxX)*scale/2,xc=[x,x+d*scale],rs=[r*scale,s*scale];
   for(let i=0;i<2;i++)if(rs[i]>0)node('circle',{cx:xc[i],cy:157,r:rs[i],fill:['#63bac1','#efaa87'][i],'fill-opacity':.58,stroke:['#217e89','#bc5b3e'][i],'stroke-width':1.4});
   const l=xc[0]-rs[0],m=xc[0]+rs[0],u=xc[1]-rs[1],v=xc[1]+rs[1];
   const spans=[[l,right?Math.min(m,u):m],[Math.max(l,u),Math.min(m,v)],[left?Math.max(u,m):u,v]];
   spans.forEach(([a,b],i)=>{
    const label=num(counts[i]),size=Math.min(15,Math.floor((b-a-6)/(label.length*.60)));
    if(counts[i]&&size>=9)text((a+b)/2,157+size*.34,label,size,{'text-anchor':'middle','font-weight':'bold'})
   })
  }else text(224,162,'No qualifying TE copies',15,{'text-anchor':'middle'});
  regionNames.forEach((name,i)=>{const x=[76,224,372][i];text(x,249,name,12,{'text-anchor':'middle'});text(x,269,num(counts[i]),16,{'text-anchor':'middle','font-weight':'bold'})});
  lines.forEach((line,i)=>text(14,292+i*14,line,10));
  text(14,height-8,'Copies omitted for an unmeasured second contrast: '+num(state.unassessed[group]),10);
  return svg
 }
 let chartState=null;
 function initVenn(){
  const cards=$('poolVennCards');
  directions.forEach((_,group)=>{
   const card=e('div',cards);card.className='venn-card';
   const plot=e('div',card);plot.id='vennChart'+group;
   const downloads=e('div',card);downloads.className='venn-downloads';
   const error=err=>{$('poolListStatus').textContent=err.message};
   for(const [region,label] of regionNames.entries()){
    const btn=e('button',downloads,label+' TSV');btn.type='button';btn.id='vennList'+group+'_'+region;
    btn.setAttribute('aria-label',directions[group]+' · '+label+' TE copies · download TSV');
    btn.onclick=()=>downloadCopyList(null,group,region).catch(error)
   }
   for(const fmt of ['SVG','PDF']){
    const btn=e('button',downloads,fmt);btn.type='button';btn.id='venn'+fmt+group;
    btn.setAttribute('aria-label',directions[group]+' · download Venn '+fmt);btn.onclick=()=>saveVenn(group,fmt).catch(error)
   }
  })
 }
 function refreshVenn(ready){
  const cards=$('poolVennCards');cards.hidden=!ready;
  $('poolVennHint').textContent=ready?'':'Select individual TE copies and apply the populations to draw both diagrams.';
  if(!ready)return;
  if(chartState!==last){for(let g=0;g<2;g++)$('vennChart'+g).replaceChildren(vennChart(last,g));chartState=last}
  for(const b of cards.querySelectorAll('button'))b.disabled=exportingList;
 }
 async function saveVenn(group,fmt){
  if(dirty||last?.unit!=='copy')return;const state=last,svg=$('vennChart'+group).firstElementChild;
  const name=['Microglia_Venn',group===0?'higher_in_both':'lower_in_both',state.chrom,...state.plans.map((p,i)=>axes[i]+'-'+p.selection.replace(/[^A-Za-z0-9]+/g,'-').replace(/-$/,''))].join('_');
  if(fmt==='PDF'){
   const w=Number(svg.getAttribute('width')),h=Number(svg.getAttribute('height'));
   const pdf=new window.jspdf.jsPDF({unit:'pt',orientation:'landscape',format:[w,h],compress:true});
   const clone=svg.cloneNode(true),box=e('div',document.body);box.style.cssText='position:fixed;left:-20000px;top:0;';box.append(clone);
   try{await pdf.svg(clone,{x:0,y:0,width:w,height:h});if(!dirty&&last===state)pdf.save(name+'.pdf')}finally{box.remove()}
  }else{
   const blob=new Blob([new XMLSerializer().serializeToString(svg)],{type:'image/svg+xml'});
   const link=e('a',document.body);link.href=URL.createObjectURL(blob);link.download=name+'.svg';link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(link.href),60000)
  }
 }
 function initCopyLists(){
  const host=$('poolListGroups');
  for(const c of contrasts){
   const section=e('div',host);e('h3',section,c.label+' vs WT 3 mo');
   directions.forEach((name,group)=>{
    const button=e('button',section,name);button.type='button';button.id='copies'+c.index+'_'+group;
    button.setAttribute('aria-label',c.label+' vs WT 3 mo · '+name);
    button.onclick=()=>downloadCopyList(c,group).catch(err=>{$('poolListStatus').textContent=err.message})
   })
  }
  initVenn();
  $('poolUseCopies').onclick=()=>{
   if($('poolUnit').value==='subfamily')$('poolChrom').value='all';
   $('poolUnit').value='copy';$('poolDisplay').value='effect';options();invalidate();
   apply().catch(failure)
  };
  refreshCopyLists()
 }
 function refreshCopyLists(){
  const isCopy=$('poolUnit').value==='copy',ready=isCopy&&last?.unit==='copy'&&!dirty;
  refreshVenn(ready);
  $('poolUseCopies').hidden=isCopy;$('poolListGroups').hidden=!isCopy;
  $('poolListStatus').textContent='';
  $('poolListSelection').textContent=ready?axes.map((a,i)=>a+' · '+last.plans[i].selection).join(' | ')+' | '+(last.chrom==='all'?'All chromosomes':last.chrom):
   isCopy?'Apply the current populations to enable the four downloads.':'Use the RNA and ATAC populations selected above to calculate the copy lists.';
  for(const c of contrasts)directions.forEach((name,group)=>{
   const b=$('copies'+c.index+'_'+group);b.disabled=!ready||exportingList;
   b.textContent=ready?name+' ('+last.listCounts[c.index-1][group].toLocaleString('en')+')':name
  })
 }
 async function downloadCopyList(c,group,region=null){
  if(dirty||exportingList||last?.unit!=='copy')return;
  const state=last,startVersion=version,isVenn=region!==null,j=c?.index;
  const expected=isVenn?state.vennCounts[group][region]:state.listCounts[j-1][group];
  const comparison=isVenn?regionNames[region]:c.label;
  const same=()=>!dirty&&version===startVersion&&last===state;
  const stamp=state.plans.map((p,i)=>axes[i]+'='+p.selection).join('; ');
  const stem=state.plans.map((p,i)=>axes[i]+'-'+p.selection.replace(/[^A-Za-z0-9]+/g,'-').replace(/-$/,'')).join('_');
  const name=[isVenn?'Venn_'+regionIds[region]:c.id,'vs_WT_3mo',group===0?'higher_in_both':'lower_in_both',state.chrom,stem].join('_')+'.tsv.gz';
  const header=['TE_copy','chrom','start','end','strand','TE_subfamily'];
  if(isVenn)header.push('region','WT_21mo_direction','5xFAD_3mo_direction','RNA_WT_3mo','RNA_WT_21mo','RNA_5xFAD_3mo','ATAC_WT_3mo','ATAC_WT_21mo','ATAC_5xFAD_3mo','WT_21mo_RNA_log2ratio','WT_21mo_ATAC_log2ratio','5xFAD_3mo_RNA_log2ratio','5xFAD_3mo_ATAC_log2ratio');
  else header.push('RNA_WT_3mo','RNA_'+c.id,'ATAC_WT_3mo','ATAC_'+c.id,'RNA_log2ratio','ATAC_log2ratio');
  const enc=new TextEncoder();let blockIndex=0,offset=0,written=0;
  exportingList=true;refreshCopyLists();$('poolListStatus').textContent='Preparing '+comparison+' · '+directions[group]+'…';
  let message='';
  try{
   const stream=new ReadableStream({
    start(out){
     const meta=['# '+stamp,'# Contrast='+(isVenn?'WT_21mo/WT_3mo and 5xFAD_3mo/WT_3mo; measured in both; region='+regionIds[region]:c.id+'/WT_3mo')+'; direction='+directions[group]+'; scope='+state.chrom+'; assembly=mm10; coordinates=0-based half-open',
      '# RNA=IRescue allocations per million gene UMIs; ATAC=TE-body mean aligned-base coverage per million retained primary alignments; mice weighted equally; chrY males only',
      '# Strict comparisons use unrounded normalized means. Log2 target/control ratios use offsets of 1 for RNA and 0.01 for ATAC.'];
     out.enqueue(enc.encode([...meta,header.join('\t')].join('\n')+'\n'))
    },
    pull(out){
     if(!same()){out.error(Error('Population selection changed. Apply it before downloading.'));return}
     while(blockIndex<state.blocks.length){
      const b=state.blocks[blockIndex],rows=[],a=b.means,end=Math.min(b.n,offset+8192);
      for(;offset<end;offset++){
       const i=offset;let aged,disease;
       if(isVenn){
        aged=copyGroup(b,i,1);disease=copyGroup(b,i,2);
        if(vennRegion(aged,disease,group)!==region)continue
       }else if(copyGroup(b,i,j)!==group)continue;
       const start=b.starts[i],annotation=b.ft[i],row=[b.name(i),b.key,start,start+b.lens[i],annotation%2?'-':'+',M.taxa[annotation>>>1]];
       if(isVenn){
        const old=point(b,i,1,'effect','copy'),fad=point(b,i,2,'effect','copy');
        row.push(regionIds[region],groups[aged],groups[disease],...a.map(m=>m[i]),old[1],old[0],fad[1],fad[0])
       }else{
        const p=point(b,i,j,'effect','copy');row.push(a[0][i],a[j][i],a[3][i],a[3+j][i],p[1],p[0])
       }
       rows.push(row.join('\t'))
      }
      if(offset===b.n){offset=0;blockIndex++}
      if(rows.length){written+=rows.length;out.enqueue(enc.encode(rows.join('\n')+'\n'));return}
     }
     if(written!==expected){out.error(Error('TE-copy total failed verification. Please reapply the populations.'));return}
     out.close()
    }
   });
   const blob=await new Response(stream.pipeThrough(new CompressionStream('gzip'))).blob();
   if(!same())return;
   const link=e('a',document.body);link.href=URL.createObjectURL(blob);link.download=name;link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(link.href),60000);
   message='Downloaded '+written.toLocaleString('en')+' copies · '+comparison+' · '+directions[group]+'.'
  }finally{exportingList=false;refreshCopyLists();if(same()&&message)$('poolListStatus').textContent=message}
 }
 function getPanels(tt,condition){
  if(!last||dirty)return [];
  if(last.display==='tracks'){
   const b=last.blocks[0];if(!b)return [];const lo=$('xmin').value===''?0:Number($('xmin').value),hi=$('xmax').value===''?M.chroms[b.key]/1e6:Number($('xmax').value);
   return axes.map((a,ai)=>({assay:a,title:b.key+' · '+a,series:Object.fromEntries(G.map((g,j)=>{
    const data=[];for(let i=Math.max(0,Math.floor(lo*100)-1);i<Math.min(b.n,Math.ceil(hi*100)+1);i++){
     const x=(i*10000+Math.min(M.chroms[b.key],(i+1)*10000))/2e6,y=b.means[ai*3+j][i];data.push([x,Number.isFinite(y)?y:null])}
    return [a+' · '+g,{n:data.length,data}]
   }))}))
  }
  return (last.display==='absolute'?(condition==='all'?G:[condition]):tt).map(t=>({title:title(t)+(last.display==='effect'?' vs WT 3 mo':''),series:last.series[t]}))
 }
 function notes(){
  if(!last)return '';const l=last,desc=l.unit==='subfamily'?'RNA uses assigned IRescue counts per million gene UMIs. ATAC uses unambiguous TE-subfamily fragments per million admitted fragments.':l.unit==='copy'?'RNA uses IRescue allocations per million gene UMIs. ATAC is aligned-base coverage across the same copy per million retained primary alignments.':'RNA and ATAC are aligned-base coverage in 10 kb windows per million retained primary alignments in each selected population.';
  return desc+' '+(l.display==='effect'?'Offsets for log2 ratios are '+(l.unit==='subfamily'?'1 in each assay.':l.unit==='copy'?'1 for RNA and 0.01 for ATAC.':'0.01 in each assay.'):'')+' Mouse means receive equal weights. Custom selection effects are descriptive. ChrY uses male mice.'
 }
 function qcText(){if(!last)return '';return last.plans.map((p,j)=>axes[j]+': '+G.map((g,k)=>{const a=p.animals.filter(m=>m.group===k&&m.n>0&&(last.unit==='subfamily'||last.unit==='copy'&&j===0?m.d:m.reads)>0&&(last.unit==='subfamily'||last.chrom!=='chrY'||m.sex==='male'));return title(g)+' '+a.length+' mice / '+a.reduce((s,m)=>s+m.n,0).toLocaleString('en')+' nuclei'}).join(', ')).join(' · ')}
 async function download(){
  if(!last||dirty)return;const state=last,button=$('poolTsv'),msg=$('poolNote');button.disabled=true;
  try{const stamp=axes.map((a,i)=>a+'='+state.plans[i].selection).join('; ');const enc=new TextEncoder();let idx=-1,row=0;
   const stream=new ReadableStream({pull(controller){if(idx<0){controller.enqueue(enc.encode('# '+stamp+'\nfeature\tRNA_WT3\tRNA_WT21\tRNA_5xFAD\tATAC_WT3\tATAC_WT21\tATAC_5xFAD\tWT21_RNA_log2ratio\tWT21_ATAC_log2ratio\t5xFAD_RNA_log2ratio\t5xFAD_ATAC_log2ratio\n'));idx++;return}
    if(idx>=state.blocks.length){controller.close();return}const b=state.blocks[idx],lines=[];
    for(const end=Math.min(b.n,row+2048);row<end;row++){const a=point(b,row,1,'effect',state.unit),f=point(b,row,2,'effect',state.unit);
     lines.push([b.name(row),...b.means.map(m=>m[row]),a[1],a[0],f[1],f[0]].map((v,j)=>j===0?v:Number.isFinite(v)?Number(v.toPrecision(8)):'NA').join('\t'))}
    controller.enqueue(enc.encode(lines.join('\n')+'\n'));if(row>=b.n){row=0;idx++}
   }});const blob=await new Response(stream.pipeThrough(new CompressionStream('gzip'))).blob(),a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download='Microglia_selected_'+state.unit+'_'+(state.unit==='subfamily'?'all':state.chrom)+'.tsv.gz';a.click();setTimeout(()=>URL.revokeObjectURL(url),60000);msg.textContent='Downloaded '+state.total.toLocaleString('en')+' feature rows with this population selection.'
  }finally{button.disabled=dirty}
 }
 return {init,apply,getPanels,notes,qcText,get current(){return last},get dirty(){return dirty}}
})();
