/* Mouse-only ABC36 browser. Numeric transforms apply to drawing coordinates only. */
window.ABC36plot = (() => {
'use strict';
const ink='#172f40',mut='#50667a',rule='#d8e3e8',accent='#00786b',brown='#985320';
const groups=['WT 3 mo','WT 21 mo','5xFAD','H3K27ac'],palette=['#316fa5','#008575','#cf5926','#7953a1'];
const keys=['wt3','wt21','fad','h3'];
const definitions=[];
function define(id,group,label,color,height,kind='signal',mode='linear'){
 const bounds={body:[18,100],genes:[30,96],signal:[18,200],rna:[24,200],abc:[20,54]}[kind];
 definitions.push({id,group,label,color,height,kind,mode,min:bounds[0],max:bounds[1]});
}
define('te','A  /  Close-up','TE body','#ac437e',32,'body');
define('enh','A  /  Close-up','Regulatory interval',accent,32,'body');
for(let i=0;i<4;i++)define('z'+keys[i],'A  /  Close-up',i===3?'H3K27ac · WT reference':'ATAC · '+groups[i],palette[i],45);
for(let i=0;i<3;i++)define('teRNA'+i,'A  /  TE RNA','TE RNA · '+groups[i],palette[i],34,'rna');
for(let i=0;i<3;i++)define('score'+keys[i],'A  /  ABC bars','ABC · '+groups[i],palette[i],26,'abc');
for(let i=0;i<4;i++)define('w'+keys[i],'B  /  Neighborhood',i===3?'H3K27ac · WT reference':'ATAC · '+groups[i],palette[i],32);
define('genes','B  /  Neighborhood','Gene models','#183f59',36,'genes');
for(let i=0;i<3;i++)define('geneRNA'+i,'C  /  Gene RNA','Gene RNA · '+groups[i],palette[i],46,'rna');
const defaults=()=>Object.fromEntries(definitions.map(d=>[d.id,{color:d.color,height:d.height,mode:d.mode,limit:null,size:d.kind==='body'?14:9}]));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'}[c]));
const F=x=>String(+x.toFixed(3)), bp=x=>Math.round(x).toLocaleString('en-US'), val=x=>String(+x.toPrecision(4));
const score=x=>x==null?'n/a':x<.00005?'<0.0001':x.toFixed(4);
const nice=v=>{if(!v)return 1;const unit=10**Math.floor(Math.log10(v));return +([1,1.2,1.5,1.8,2,2.5,3,3.5,4,4.5,5,6,7,8,9,10,12].find(k=>unit*k>=v)*unit).toPrecision(6)};
const fraction=(x,max,m)=>{const a=Math.max(0,Math.min(x/max,1));return m==='sqrt'?Math.sqrt(a):m==='log'?Math.log10(1+9*a):a};
const modeLabel=m=>({linear:'linear',sqrt:'sqrt',log:'log'}[m]);
const tint=(aa,bb,t)=>'#'+[1,3,5].map(i=>Math.round(parseInt(aa.slice(i,i+2),16)*(1-t)+parseInt(bb.slice(i,i+2),16)*t).toString(16).padStart(2,'0')).join('');
const rnaValue=v=>!v?'0':v<0.01?String(+v.toPrecision(3)):v<10?v.toFixed(2):v.toFixed(1);
function draw(d,s){
 const parts=[],info={},L=40,R=1160,X=198,W=962,Z=826;
 const push=x=>parts.push(x);
 function text(x,y,t,z=14,c=ink,b=false,anchor='start',italic=false){
  if(t===''||t==null)return;
  push('<text x="'+F(x)+'" y="'+F(y)+'" font-size="'+z+'" font-weight="'+(b?'bold':'normal')+'" text-anchor="'+anchor+'" fill="'+c+'"'+(italic?' font-style="italic"':'')+'>'+esc(t)+'</text>');
 }
 function rect(x,y,w,h,c,tip='',extra=''){
  push('<rect x="'+F(x)+'" y="'+F(y)+'" width="'+F(w)+'" height="'+F(h)+'" fill="'+c+'"'+(tip?' data-tip="'+esc(tip)+'"':'')+extra+'/>')
 }
 function line(x,y,a,b,c=rule,w=1,dash=''){
  push('<line x1="'+F(x)+'" y1="'+F(y)+'" x2="'+F(a)+'" y2="'+F(b)+'" stroke="'+c+'" stroke-width="'+w+'"'+(dash?' stroke-dasharray="'+dash+'"':'')+'/>')
 }
 function polygon(pts,fill,stroke,width,tip=''){
  push('<polygon points="'+pts.map(([x,y])=>F(x)+','+F(y)).join(' ')+'" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+width+'"'+(tip?' data-tip="'+esc(tip)+'"':'')+'/>')
 }
 function flag(x,y,c){polygon([[x-4,y-5],[x+4,y-5],[x,y+1]],c,c,.6)}
 function begin(id,x,y,w,h){
  push('<g data-track="'+id+'">');rect(x,y,w,h,'#ffffff','',' class="hit" fill-opacity="0"');
 }
 function end(){push('</g>')}
 function header(y,l,t,tag){text(L,y,l,19,accent,true);text(71,y,t,19,ink,true);text(R,y,tag,13,mut,false,'end')}
 function axis(x1,x2,y,a,b,ticks,mb){
  line(x1,y,x2,y,'#829ca7');
  for(let i=0;i<=ticks;i++){
   const x=x1+(x2-x1)*i/ticks,q=a+(b-a)*i/ticks;
   line(x,y,x,y+5,'#829ca7');text(x,y+21,mb?(q/1e6).toFixed(4):bp(q),12.8,mut,false,i===0?'start':i===ticks?'end':'middle')
  }
 }
 function scale(id,auto,v){
  const c=s[id],max=c.limit||auto,clip=v.some(x=>x!=null&&x>max+1e-10);
  info[id]={auto,max,clip,peak:Math.max(...v.filter(x=>x!=null),0)};
  const display=max<.0001||max>=100000?max.toExponential(2):val(max);
  return {max,clip,label:'0–'+display+(clip?'*':'')+(c.mode==='linear'?'':' '+modeLabel(c.mode))}
 }
 const status={'full enhancer':'Hamagami enhancer','ATAC candidate':'ATAC peak candidate','exploratory only':'Exploratory reference','unscored':'No assigned element'}[d.interpretation];
 const selected=d.pairs.find(q=>q.focus),el=selected&&d.elements.find(k=>k.element===selected.element);
 const mid=selected?selected.mid:Math.floor((d.te_start+d.te_end)/2);
 const z=d.zoom,w=d.wide,px=v=>X+(v-z.start)/(z.end-z.start)*(Z-X),rx=v=>X+(v-w.start)/(w.end-w.start)*W;
 const chrom=(a,b)=>d.chrom+':'+bp(a)+'–'+bp(b);
 text(L,31,'MOUSE MICROGLIA     /     REGULATORY LOCI     /     mm10',13,accent,true);
 text(R,31,status,14,el&&el.source!=='Reference only'?accent:brown,true,'end');
 text(L,71,d.ID,29,s.te.color,true);text(120,71,d.repeat,29,ink,true);
 text(R,69,'TE body    '+chrom(d.te_start,d.te_end)+'    ('+d.strand+')',16,mut,false,'end');line(L,86,R,86,ink,1.4);
 header(114,'A','Repeat and regulatory interval',bp(z.end-z.start)+' bp view    /    20 bp bins    /    4 mice per ATAC group');
 const yz=130,ys=yz+s.te.height+s.enh.height+6;
 const za=ys+keys.reduce((a,k)=>a+s['z'+k].height+8,0)-8;
 const fx=px(d.te_start),fy=px(d.te_end);
 rect(fx,yz,fy-fx,za-yz,tint(s.te.color,'#ffffff',.9));
 for(const x of [fx,fy])line(x,yz,x,za,s.te.color,.8,'3 4');
 function interval(id,y,label,note,objs){
  const c=s[id],cy=y+c.height/2,sz=Math.min(c.height-3,c.size);
  begin(id,L,y,Z-L,c.height);
  text(L,cy+4,label,14,c.color,true);text(X-10,cy+4,note,12,mut,false,'end');
  if(!objs.length)text(X,cy+4,'No qualifying interval assigned',13,mut);
  else line(X,cy,Z,cy,'#a4b8c2',.8);
  objs.forEach((v,i)=>{
   const a=px(v.start),b=px(v.end);
   rect(a,cy-sz/2,b-a,sz,v.active?c.color:tint(c.color,'#ffffff',.34),v.name+'  '+chrom(v.start,v.end));
   if(objs.length>1&&sz>=11)text((a+b)/2,cy+3.4,i+1,10,'#ffffff',true,'middle')
  });
  end()
 }
 interval('te',yz,'TE body',bp(d.te_end-d.te_start)+' bp',[{start:d.te_start,end:d.te_end,active:true,name:d.repeat}]);
 interval('enh',yz+s.te.height,el?.source==='ATAC'?'ATAC peak':el?.source==='Reference only'?'Reference':'Enhancer',d.elements.length>1?'2 peaks':el?bp(el.end-el.start)+' bp':'',d.elements.map(q=>({...q,name:q.element,active:q.element===el.element})));
 function assaySet(obj,prefix,rr,y){
  const autoA=nice(Math.max(...obj.tracks.slice(0,3).map(a=>Math.max(...a))));
  obj.tracks.forEach((a,i)=>{
   const id=prefix+keys[i],c=s[id],h=c.height,by=y+h,st=(rr-X)/a.length;
   const sc=scale(id,i<3?autoA:nice(Math.max(...a)),a);
   begin(id,L,y-2,rr-L,h+4);
   text(L,y+h/2+4,groups[i],14,c.color,true);
   text(X-9,y+h/2+4,sc.label,Math.min(11.8,145/sc.label.length),sc.clip?brown:mut,false,'end');
   let path='M'+X+' '+F(by);
   a.forEach((v,j)=>{path+='V'+F(by-h*fraction(v,sc.max,c.mode))+'H'+F(X+st*(j+1))});
   push('<path fill="'+c.color+'" d="'+path+'V'+F(by)+'Z"/>');
   line(X,by,rr,by,'#abbfc9',.8);
   rect(X,y,rr-X,h,'#ffffff','',' fill-opacity="0" data-array="'+i+'" data-window="'+prefix+'"');
   end(); y+=h+8
  });return y-8
 }
 assaySet(z,'z',Z,ys);
 const maxTE=nice(Math.max(...d.rna.te));
 text(L,za+24,'TE RNA',13,ink,true);
 text(X,za+24,'IRescue assignments per million gene UMIs   /   one value per TE copy',12.6,mut);
 let zy=za+36;
 d.rna.te.forEach((v,i)=>{
  const id='teRNA'+i,c=s[id],h=c.height,by=zy+h,sc=scale(id,maxTE,[v]);
  begin(id,L,zy-1,Z-L,h+3);
  text(L,zy+h/2+4,groups[i],14,c.color,true);
  text(X-9,zy+h/2+4,sc.label,Math.min(11.8,142/sc.label.length),sc.clip?brown:mut,false,'end');
  line(X,by,Z,by,'#abbfc9',.8);
  const height=h*fraction(v,sc.max,c.mode);
  rect(fx,zy,fy-fx,h,tint(c.color,'#ffffff',.92));
  rect(fx,by-height,fy-fx,height,c.color,'TE RNA · '+d.repeat+' · '+groups[i]+'   /   '+val(v)+' per million gene UMIs',' data-rna="'+v+'"');
  line(fx,by,fy,by,c.color,1.3);
  const after=Z-fy>85;
  text(after?fy+9:fx-9,zy+h/2+4,rnaValue(v),13.3,ink,true,after?'start':'end');
  end();zy+=h+7
 });
 axis(X,Z,zy-7,z.start,z.end,4,false);text(L,zy+13,d.chrom+'   /   bp',12,mut);
 text(L,zy+37,'ATAC shows mean aligned depth per million mapped reads. The WT H3K27ac reference uses RPGC.',13,mut);
 const right=862;
 let bottom=zy+54;
 if(selected){
  text(right,148,'SELECTED PROMOTER',12,accent,true);text(right,178,selected.gene,23,ink,true,'start',true);
  text(right,201,'TSS '+bp(selected.tss)+'    /    '+(Math.abs(mid-selected.tss)/1000).toFixed(1)+' kb away',13,mut);
  text(right,228,'ABC score',14,ink,true);text(R,228,'Scale',12,mut,false,'end');
  let by=239;
  selected.scores.forEach((v,j)=>{
   const id='score'+keys[j],c=s[id],sc=scale(id,.15,[v]),h=c.height,cy=by+h/2;
   begin(id,right,by,R-right,h);
   text(right,cy+4,groups[j],13,c.color,true);
   rect(937,cy-h*.21,82,h*.42,'#e8eff2');rect(937,cy-h*.21,82*fraction(v,sc.max,c.mode),h*.42,c.color,String(v));
   text(1076,cy+4,score(v),13,ink,true,'end');text(R,cy+4,sc.label,Math.min(10.5,132/sc.label.length),sc.clip?brown:mut,false,'end');
   end();by+=h
  });
  text(right,by+16,'Predictions for the complete interval',13,mut);line(right,by+29,R,by+29);
  text(right,by+52,el.element,14,s.enh.color,true);text(right,by+73,chrom(el.start,el.end),13,ink);
  text(right,by+94,bp(el.overlap_bp)+' bp overlap   /   '+(100*el.overlap_bp/(d.te_end-d.te_start)).toFixed(1)+'% of TE',13,mut);
  bottom=Math.max(bottom,by+112)
 }else{
  text(right,150,'NO ABC SCORE',13,brown,true);text(right,185,d.genes,19,ink,true,'start',true);
  ['No qualifying regulatory interval','overlaps this repeat.','RNA is shown independently.','Missing scores do not imply inactivity.'].forEach((a,i)=>text(right,218+22*i,a,14,mut));
  bottom=Math.max(bottom,330)
 }
 line(843,130,843,bottom-12);line(L,bottom,R,bottom);
 let y=bottom+30;
 header(y,'B','Promoter neighborhood',bp((w.end-w.start)/1000)+' kb view    /    '+bp(w.step)+' bp signal bins');
 y+=28;
 const wideEnd=y+keys.reduce((a,k)=>a+s['w'+k].height+8,0)-8;
 text(L,y-8,'ATAC-seq',12,mut,true);
 rect(rx(z.start),y-6,rx(z.end)-rx(z.start),wideEnd-y+6,tint(s.te.color,'#ffffff',.9));
 y=assaySet(w,'w',R,y);
 const anchorColor=s.te.color,geneColor=s.genes.color;
 for(const [x,col] of [[rx(mid),anchorColor],...(selected?[[rx(selected.tss),geneColor]]:[])]){
  flag(x,wideEnd-keys.reduce((a,k)=>a+s['w'+k].height+8,0)+6,col);
  line(x,wideEnd-keys.reduce((a,k)=>a+s['w'+k].height+8,0)+9,x,y,col,1.3,'4 3')
 }
 y+=13;
 const genes=new Map();
 for(const g of d.genesets){if(!genes.has(g.gene))genes.set(g.gene,[]);genes.get(g.gene).push(g)}
 const models=[];
 for(const [gene,transcripts] of genes){
  const q=transcripts.find(t=>t.gene===selected?.gene&&t.TSS===selected.tss)||transcripts.slice().sort((a,b)=>Math.abs(a.TSS-mid)-Math.abs(b.TSS-mid))[0];
  const starts=transcripts.map(t=>rx(t.TSS)),left=Math.max(X,rx(q.txStart)),right=Math.min(R,rx(q.txEnd));
  const lw=9.6*gene.length+12,label=Math.max(X,Math.min(rx(q.TSS)-lw/2,R-lw));
  models.push({q,left,right,label,starts,a:Math.min(left,label,...starts)-8,b:Math.max(right,label+lw,...starts)+8})
 }
 const lanes=[];
 models.sort((a,b)=>a.a-b.a).forEach(o=>{
  let i=lanes.findIndex(x=>o.a>x);if(i<0)i=lanes.length;
  lanes[i]=o.b;o.lane=i
 });
 const gh=s.genes.height,gs=Math.min(s.genes.size,gh-19);
 begin('genes',L,y,R-L,lanes.length*gh);
 text(L,y+14,'Genes',14,geneColor,true);if(lanes.length>1)text(L,y+34,'RefSeq',12,mut);
 for(const {q,lane,left,right,label,starts} of models){
  const by=y+lane*gh,cy=by+15+(gh-15)/2,sign=q.strand==='+'?1:-1;
  text(label,by+12,q.gene,13.2,geneColor,true,'start',true);line(left,cy,right,cy,geneColor,1);
  for(let x=left+7;x<right-4;x+=18){
   line(x-2*sign,cy-2.5,x+sign,cy,geneColor,.86);line(x-2*sign,cy+2.5,x+sign,cy,geneColor,.86)
  }
  for(const [a,b] of q.exons){
   const f=Math.max(X,rx(a)),t=Math.min(R,rx(b));
   if(t>f)rect(f,cy-gs/2,Math.max(.9,t-f),gs,geneColor,q.transcript+'   '+q.gene+'   '+chrom(a,b))
  }
  for(const x of starts)flag(x,cy-gs/2+1,q.gene===selected?.gene&&Math.abs(rx(selected.tss)-x)<.1?geneColor:'#869caa')
 }
 end();y+=lanes.length*gh+18;
 flag(X+4,y-2,anchorColor);text(X+15,y,selected?'Element midpoint':'TE midpoint',12.6,mut);
 if(selected){flag(X+162,y-2,geneColor);text(X+173,y,'Selected start',12.6,mut)}
 text(R,y,'One RefSeq transcript per gene. Triangles mark supplied starts.',12.5,mut,false,'end');
 axis(X,R,y+13,w.start,w.end,5,true);text(L,y+34,d.chrom+'   /   Mb',12,mut);
 y+=51;line(L,y,R,y);y+=31;
 const columns=s.geneLayout==='columns';
 header(y,'C','Associated gene RNA', 'Mean gene UMIs per million gene UMIs    /    4, 3 and 4 RNA mice');
 y+=23;
 text(L,y,columns?'One column per gene in genomic order. Alternative starts share one gene estimate.':'Each bar spans one representative transcript. Height shows expression for the whole gene. Overlapping genes use separate rows.',13,mut);
 y+=18;
 const geneMax=nice(Math.max(...Object.values(d.rna.genes).flat()));
 const slots=columns?1:lanes.length;
 const arranged=models.slice().sort((a,b)=>a.q.TSS-b.q.TSS);
 const bars=arranged.map((o,i)=>{
  const center=columns?X+(i+.5)*W/arranged.length:o.label+(9.6*o.q.gene.length+12)/2;
  const width=columns?Math.min(135,W/arranged.length*.66):Math.max(.95,o.right-o.left);
  const x=columns?center-width/2:o.left;
  return {x,width,center,lane:columns?0:o.lane,gene:o.q.gene,transcript:o.q.transcript}
 });
 const lineHeight=[0,1,2].reduce((v,i)=>v+s['geneRNA'+i].height+8,0);
 for(let k=0;k<slots;k++){
  const row=bars.filter(q=>q.lane===k);
  for(const a of row){
   if(a.gene===selected?.gene){
    const sw=columns?W/arranged.length-2:Math.max(a.width,9.6*a.gene.length+10);
    const sx=columns?a.center-sw/2:Math.max(X,Math.min(a.x,a.center-sw/2));
    rect(sx,y,Math.min(R-sx,columns?sw:Math.max(sw,a.x+a.width-sx)),lineHeight+16,'#f1f8f6')
   }
   text(a.center,y+13,a.gene,13.2,a.gene===selected?.gene?accent:ink,true,'middle',true);
  }
  y+=20;
  for(let i=0;i<3;i++){
   const id='geneRNA'+i,c=s[id],h=c.height,by=y+h;
   const sc=scale(id,geneMax,Object.values(d.rna.genes).map(a=>a[i]));
   begin(id,L,y-1,R-L,h+4);
   text(L,y+h/2+4,groups[i],14,c.color,true);
   text(X-9,y+h/2+4,sc.label,Math.min(11.8,142/sc.label.length),sc.clip?brown:mut,false,'end');
   line(X,by,R,by,'#b4c6ce',.8);
   for(const a of row){
    const v=d.rna.genes[a.gene][i],bh=(h-15)*fraction(v,sc.max,c.mode);
    const tip=a.gene+'   /   '+groups[i]+'   /   '+val(v)+' gene UMIs per million';
    const ht=h-15;
    rect(a.x,by-ht,a.width,ht,tint(c.color,'#ffffff',.92),tip);
    rect(a.x,by-bh,a.width,bh,c.color,tip,' data-gene="'+esc(a.gene)+'" data-rna="'+v+'"');
    line(a.x,by,a.x+a.width,by,c.color,1.3);
    text(a.center,y+11.7,rnaValue(v),12.8,ink,false,'middle');
   }
   end();y+=h+8;
  }
  if(k<slots-1)y+=9
 }
 if(!columns){axis(X,R,y-8,w.start,w.end,5,true);text(L,y+13,d.chrom+'   /   Mb',12,mut);y+=22}
 text(L,y+12,'RNA values are mouse means in WT 3 mo, WT 21 mo and 5xFAD, respectively. A zero means no assigned RNA in the included mice.',12.6,mut);
 y+=27;
 line(L,y,R,y);y+=31;
 header(y,'D',selected?'Promoters and ABC predictions':'Promoters in view',selected?'Highlighted row matches the selected pair':'No eligible interval for ABC scoring');
 const xs=[49,309,445,603,765,921,1077];
 for(const [a,b,label] of [[40,661,'GENE AND REGULATORY INTERVAL'],[684,1160,'ABC SCORE']]){
  text(a+7,y+30,label,12,mut,true);line(a,y+37,b,y+37)
 }
 const align=i=>i===0?'start':i===1?'end':'middle';
 ['Gene','TSS (bp)','Region','Dist. (kb)','WT 3 mo','WT 21 mo','5xFAD'].forEach((a,i)=>text(xs[i],y+55,a,13,mut,true,align(i)));
 y+=65;
 for(const [j,q] of d.pairs.entries()){
  if(q.focus){rect(L,y,1120,23,'#e2f3ef');rect(L,y,3,23,accent)}
  else if(j%2)rect(L,y,1120,23,'#f3f7f9');
  const name=!selected?'TE center':el.source==='ATAC'?'ATAC '+q.element.slice(-1):el.source==='Reference only'?'Ref. window':q.element;
  [q.gene,bp(q.tss),name,(Math.abs(q.mid-q.tss)/1000).toFixed(1),...q.scores.map(score)].forEach((v,i)=>{
   const color=i>3&&selected?s['score'+keys[i-4]].color:q.focus&&i===0?accent:ink;
   text(xs[i],y+16,v,i===0?13.5:13.3,color,q.focus,align(i),i===0)
  });y+=23
 }
 line(L,y,R,y);y+=23;
 const note=!selected?'No scoring region overlaps this repeat. Distances use the TE midpoint. Missing scores do not imply inactivity.':
 d.ID==='A01'?'ATAC 1 contains a Lims1 promoter. The selected comparison uses ATAC 2.':
 d.ID==='A10'?'Exploratory window with only 3 bp of TE overlap. Its boundaries have no project peak support.':
 el.source==='Reference only'?'Exploratory assay window. Its boundaries have no project peak support.':
 'ABC predicts contributions of complete regulatory intervals to each promoter. The scores cannot isolate the effect of the repeat.';
 text(L,y,note,13,ink,true);
 text(L,y+21,'All conditions share a WT H3K27ac reference. RNA expression is measured independently of the ABC predictions.',13,mut);
 text(L,y+42,'* on scales indicates saturation. '+(Object.keys(info).some(k=>s[k].mode==='log')?'Log uses log10(1 + 9 × value / maximum). ':'')+'Genomic coordinates use mm10 BED intervals.',12,mut);
 const H=Math.ceil(y+63);
 const svg='<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="'+H+'" viewBox="0 0 1200 '+H+'" font-family="Helvetica, Arial, sans-serif"><title>'+esc(d.ID+' / '+d.repeat+' — microglia')+'</title><rect width="1200" height="'+H+'" fill="#ffffff"/>'+parts.join('')+'</svg>';
 return {svg,info,H}
}
return {definitions,defaults,draw,esc,groups,bp};
})();
