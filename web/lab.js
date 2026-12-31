'use strict';
const $ = id => document.getElementById(id);
const C = {mint:'#60e1c4',gold:'#ffb878',violet:'#c3a8ff',muted:'#afc2d7',red:'#ff8585',line:'#344456',white:'#edf5ff'};
const names=['Deep','Middle','Shallow'], colors=[C.gold,C.mint,C.violet];
const size=MODELS.temps.length, ref=(k,t)=>MODELS.cases[k*size+t/2];
const state={k:1,t:130,metric:'flux',depth:4,case:0,testMetric:'flux',testDepth:30};
let live=false, order=12, latest=null;
const fmt=(x,n=2)=>Math.abs(x)<1e-8?'0':Math.abs(x)<.01?x.toPrecision(2):x.toFixed(n);
const press=(id,v)=>$(id).querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.v===String(v))));
const bind=(id,fn)=>$(id).querySelectorAll('button').forEach(b=>b.onclick=()=>fn(b.dataset.v));
const arrow='<svg aria-hidden="true"><use href="#arrow"/></svg>';
const line=(a,b,c,d,color=C.line,dash='')=>'<line x1="'+a+'" y1="'+b+'" x2="'+c+'" y2="'+d+'" stroke="'+color+'" stroke-dasharray="'+dash+'"/>';
const label=(x,y,str,anchor='middle',color=C.muted,px=12)=>'<text x="'+x+'" y="'+y+'" font-size="'+px+'" text-anchor="'+anchor+'" fill="'+color+'">'+str+'</text>';
const rect=(x,y,w,h,color,alpha)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+color+'" opacity="'+alpha+'"/>';
const path=(pts,color,width=2.3)=>'<path d="M'+pts+'" stroke="'+color+'" stroke-linecap="round" stroke-linejoin="round" stroke-width="'+width+'" fill="none"/>';
const dot=(x,y,c)=>'<circle cx="'+x+'" cy="'+y+'" r="5" fill="'+c+'" stroke="#101c2b" stroke-width="2"/>';
const svg=(w,h,s,desc)=>'<svg class="plot" viewBox="0 0 '+w+' '+h+'" font-family="system-ui,sans-serif" role="img" aria-label="'+desc+'">'+s+'</svg>';
function limits(min,max){
 const r=(max-min)/4, p=10**Math.floor(Math.log10(r));
 const step=p*([1,1.5,2,2.5,3,4,5,6,8,10].find(k=>k*p>=r) || 10);
 return [Math.floor(min/step)*step,Math.ceil(max/step)*step,step];
}
function plot(host,output,m,mode,depthKey) {
 const box=$(host),w=Math.max(246,box.clientWidth),compact=w<470,h=compact?214:254;
 const l=compact?37:46,r=w-17,a=44,b=h-44;
 const x=t=>l+(r-l)*Math.log10(t*10)/Math.log10(20000);
 const col={temp:1,flux:2,slope:3}[mode], ink={temp:C.gold,flux:C.mint,slope:C.violet}[mode];
 const title={temp:'Temperature (K)',flux:'Convective flux (W/m²)',slope:'Log slope of T⁴ vs. τ'}[mode];
 const samples=m.layers.flatMap(([conv,rows])=>rows.map(row=>({conv,row})));
 const data=samples.map(s=>s.row[col]);
 const [low,high,step]=limits(Math.min(0,...data.map(v=>Math.abs(v)<1e-8?0:v)),Math.max(mode==='slope' ? .65 : 0,...data));
 const y=v=>b-(b-a)*(v-low)/(high-low);
 const violation=(v,conv)=>mode==='flux'?v< -1e-8:mode==='slope'&&!conv&&v>.65000001;
 let s=label(0,15,title,'start',ink,compact?11:12);
 s+=rect(r-101,5,12,10,C.mint,.35)+label(r,15,'Convective','end',C.muted,11);

 for(const [conv,rows] of m.layers){
   const left=x(rows[0][0]),right=x(rows[rows.length-1][0]);
   if(conv)s+=rect(left,a,right-left,b-a,C.mint,.085);
   if(left>l+.1)s+=line(left,a,left,b,'#568980','3 4');
 }
 for(let j=0;j<=Math.round((high-low)/step);j++){
   const val=low+step*j;
   s+=line(l,y(val),r,y(val),Math.abs(val)<1e-9?'#708499':C.line);
   s+=label(l-8,y(val)+4,Number(val.toFixed(5)),'end',C.muted,11);
 }
 for(const tick of [.1,1,10,100,1000]){
   s+=label(x(tick),b+17,tick,'middle',C.muted,11);
 }
 if(mode==='slope'){
   s+=line(l,y(.65),r,y(.65),C.gold,'4 4');
   s+=label(r,y(.65)-6,'limit 0.65','end',C.gold,11);
 }
 s+=label((r+l)/2,h-4,'Optical depth τ  ·  log scale  →  deeper','middle',C.muted,compact?11:12);
 if(mode==='flux'){
   s+='<defs><linearGradient id="'+host+'fill" x1="0%" y1="0%" x2="0%" y2="100%"><stop stop-color="'+ink+'" stop-opacity=".35"/><stop offset="1" stop-color="'+ink+'" stop-opacity="0"/></linearGradient></defs>';
 }
 for(const [conv,rows] of m.layers){
   const pts=rows.map(z=>x(z[0])+','+y(z[col])).join(' L');
   if(mode==='flux'&&conv)s+='<path d="M'+pts+' L'+x(rows[rows.length-1][0])+','+y(0)+' L'+x(rows[0][0])+','+y(0)+' Z" fill="url(#'+host+'fill)"/>';
   s+=path(pts,ink);
   for(let j=1;j<rows.length;j++){
     const prev=rows[j-1],cur=rows[j];
     if(violation(cur[col],conv)&&violation(prev[col],conv))s+=line(x(prev[0]),y(prev[col]),x(cur[0]),y(cur[col]),C.red).replace('<line','<line stroke-width="3.5"');
   }
 }
 box.innerHTML=svg(w,h,s+'<g id="'+host+'rule"></g>',title+'. Shading marks convection. Inspect sampled depths with left and right arrows.');
 box.tabIndex=0; box.setAttribute('role','slider');
 box.setAttribute('aria-label',title+' depth probe');
 box.setAttribute('aria-valuemin','0');box.setAttribute('aria-valuemax',samples.length-1);
 let index=0;
 function probe(j,remember=true){
   index=Math.max(0,Math.min(samples.length-1,j));
   const {conv,row}=samples[index], [tau,T,fc,slope]=row;
   if(remember)state[depthKey]=tau;
   const color=violation(row[col],conv)?C.red:ink;
   const xv=x(tau),yv=y(row[col]);
   $(host+'rule').innerHTML=line(xv,a,xv,b,'#bacdda','3 3')+dot(xv,yv,color)+label(Math.min(r-32,Math.max(l+19,xv)),a-6,'τ '+fmt(tau,tau>1988 ? 3 : tau>=100 ? 1 : 2),'middle',C.white,11);
   const zone=conv?'Convection':'Radiation';
   const items=[['Layer',zone],['Temperature',fmt(T,1)+' K'],[mode==='slope'?'Gradient':'Convective flux',mode==='slope'?fmt(slope,3):fmt(fc,3)+' W/m²']];
   $(output).innerHTML=items.map(([name,value],n)=>'<div style="color:'+(n===2?color:C.white)+'"><small>'+name+'</small>'+value+'</div>').join('');
   box.setAttribute('aria-valuenow',index);
   box.setAttribute('aria-valuetext','Depth '+fmt(tau)+', '+zone+', '+title+' '+fmt(row[col],3));
 }
 function select(px,remember=true){
   const j=samples.reduce((best,s,i)=>Math.abs(x(s.row[0])-px)<Math.abs(x(samples[best].row[0])-px)?i:best,0);
   probe(j,remember);
 }
 box.onpointermove=box.onpointerdown=e=>select(e.clientX-box.getBoundingClientRect().left);
 box.onkeydown=e=>{
   const next={ArrowLeft:index-1,ArrowRight:index+1,ArrowUp:index+1,ArrowDown:index-1,Home:0,End:samples.length-1}[e.key];
   if(next!==undefined){e.preventDefault();probe(next)}
 };
 select(x(state[depthKey]),false);
}
const response=$('response');
function sweepLayout(){
 const w=Math.max(240,response.clientWidth),h=268,l=33,r=w-26,a=52,b=h-42;
 const X=t=>l+t/180*(r-l),Y=v=>b-v/23*(b-a);
 return {w,h,l,r,a,b,X,Y};
}
function sweep(){
 const {w,h,l,r,a,b,X,Y}=sweepLayout();
 let s=label(0,16,'Intrinsic cooling (W/m²)','start');
 for(const flux of [0,5,10,15,20])s+=line(l,Y(flux),r,Y(flux))+label(l-9,Y(flux)+4,flux,'end');
 for(const t of [0,30,60,90,120,150,180])s+=label(X(t),b+17,t);
 const x=X(state.t), ink=colors[state.k];
 s+=label((l+r)/2,h-2,'Starlight temperature (K)')+line(x,a-5,x,b,C.white,'4 4');
 s+='<rect x="'+(x-25)+'" y="24" width="50" height="23" rx="7" fill="'+ink+'"/>';
 s+=label(x,40,state.t+' K','middle','#091220',13);
 for(const i of [0,1,2].filter(i=>i!==state.k).concat(state.k)){
   s+=path(MODELS.temps.map(t=>X(t)+','+Y(ref(i,t).I)).join(' L'),colors[i],i===state.k?3:1.6);
   s+=dot(X(state.t),Y(ref(i,state.t).I),colors[i]);
 }
 response.innerHTML=svg(w,h,s,'Intrinsic cooling versus starlight temperature at three absorption depths.');
 response.setAttribute('aria-valuenow',state.t);
 response.setAttribute('aria-valuetext',state.t+' kelvin, '+names[state.k]+' absorption, '+fmt(ref(state.k,state.t).I)+' watts per square meter');
}
// Capture on the persistent container. Each model change replaces the SVG.
let drag=null;
response.onpointerdown=e=>{
 if(drag || e.button!==0 || !e.isPrimary)return;
 pause();
 const {w,h,l,r,X,Y}=sweepLayout(), rect=response.getBoundingClientRect();
 const x=(e.clientX-rect.left)*w/rect.width,y=(e.clientY-rect.top)*h/rect.height;
 const offset=x-X(state.t);
 const onLine=Math.abs(offset)<=(y>=24&&y<=47?25:12);
 const temperature=px=>2*Math.max(0,Math.min(90,Math.round((px-l)*90/(r-l))));
 const t=onLine?state.t:temperature(x);
 const distance=i=>Math.abs(y-Y(ref(i,t).I));
 const nearest=[state.k,0,1,2].reduce((i,j)=>distance(j)<distance(i)?j:i);
 // Grabbing the guide keeps the current curve, even when crossing other curves.
 const k=onLine||distance(nearest)>14?state.k:nearest;
 drag={id:e.pointerId,start:e.clientX,origin:onLine?X(t):x,scale:w/rect.width,temperature,
       tap:distance(nearest)<=14?nearest:k,moved:false};
 response.setPointerCapture(e.pointerId);
 if(t!==state.t||k!==state.k)setRun(k,t);
};
response.onpointermove=e=>{
 if(!drag||drag.id!==e.pointerId)return;
 const dx=(e.clientX-drag.start)*drag.scale;
 const t=drag.temperature(drag.origin+dx);
 if(!drag.moved&&t===state.t&&Math.abs(dx)<3)return;
 drag.moved=true;
 if(t!==state.t)setRun(state.k,t);
};
response.onpointerup=e=>{
 if(!drag||drag.id!==e.pointerId)return;
 response.onpointermove(e);
 const {moved,tap}=drag;
 drag=null;
 if(!moved&&tap!==state.k)setRun(tap,state.t);
};
response.onpointercancel=response.onlostpointercapture=e=>{
 if(drag&&drag.id===e.pointerId)drag=null;
};
response.onkeydown=e=>{
 const t={ArrowLeft:state.t-2,ArrowRight:state.t+2,ArrowDown:state.t-2,ArrowUp:state.t+2,Home:0,End:180}[e.key];
 if(t===undefined)return;
 e.preventDefault();
 setRun(state.k,Math.max(0,Math.min(180,t)));
};
function liveColumn(k,t){
 const key=[k,t,order].join('/');
 if(latest?.key===key)return latest.model;
 const start=performance.now();
 const model=PlEvJS.solve(t,MODELS.ks[k],order);
 const ms=performance.now()-start;
 latest={key,model};
 const saved=ref(k,t), difference=Math.abs(model.I/saved.I-1);
 const sameEdges=model.edges.length===saved.edges.length &&
   model.edges.every((v,j)=>Math.abs(v/saved.edges[j]-1)<1e-6);
 $('liveFlux').textContent=model.I.toFixed(8);
 $('difference').textContent=difference===0?'0':difference.toExponential(2);
 $('elapsed').textContent=ms<.1?'<0.1 ms':ms.toFixed(1)+' ms';
 $('solveCheck').textContent=(sameEdges&&difference<1e-6?
   'Cooling and boundary depths agree to within one part per million.':
   'The solvers disagree on cooling or boundary depths at the one-part-per-million threshold.')+
   ' The largest normalized matching residual is '+model.error.toExponential(1)+'.';
 return model;
}
function render(){
 const {t,k}=state;
 $('stellar').value=t;$('stellar').style.setProperty('--progress',t/1.8+'%');
 $('stellar').setAttribute('aria-valuetext',t+' kelvin');
 $('stemp').textContent=t+' K';$('kval').textContent='k = '+MODELS.ks[k].toFixed(2);
 $('lab').style.setProperty('--brightness',.65+.45*t/180);
 $('lab').style.setProperty('--shine',.15+.85*t/180);
 press('absorb',k);press('metric',state.metric);
 let m=ref(k,t);
 if(live){
   press('order',order);
   $('savedFlux').textContent=m.I.toFixed(8);
   try{m=liveColumn(k,t)}
   catch(err){
     pause();latest=null;
     for(const id of ['cool','tint','liveFlux','difference','elapsed'])$(id).textContent='—';
     $('csv').disabled=true;
     $('graph').hidden=true;$('readout').hidden=true;
     $('findingKey').textContent='Unresolved';
     $('findingTitle').textContent='No verified profile at these settings.';
     $('findingText').textContent='Try a different starlight or absorption depth.';
     $('solveCheck').textContent='PlEvJS could not verify this column. '+err.message;
     return;
   }
 }
 $('csv').disabled=false;
 $('graph').hidden=false;$('readout').hidden=false;
 $('cool').textContent=fmt(m.I);$('tint').textContent=fmt(m.Tint,1);
 const split=m.edges.length===3;
 plot('graph','readout',m,state.metric,'depth');
 $('findingKey').textContent=split?'Two convective zones':'One convective zone';
 $('findingTitle').textContent=split?'Convection stops, then starts again.':'One continuous region carries heat upward.';
 const [a,b,c]=m.edges.map(x=>fmt(x));
 $('findingText').textContent=split?'Gas carries heat from τ = '+a+' to '+b+'. Radiation carries it alone through the gap. Convection resumes at τ = '+c+'.':'The upper atmosphere transports heat by radiation. From τ = '+a+' down to the base, convection helps. '+(t===128&&k===1?'Try 130 K to see a gap open.':'');
 document.querySelectorAll('[data-run]').forEach(el=>el.setAttribute('aria-pressed',String(+el.dataset.run===t&&k===1)));
 if(live)return;
 const zero=ref(k,0).I;
 $('relative').textContent=t===0?'Without starlight the model loses '+fmt(zero)+' W/m² from its interior. Try adding some irradiation.':'At '+t+' K the interior loses '+fmt(m.I)+' W/m², '+(100*(1-m.I/zero)<.1?'less than 0.1':fmt(100*(1-m.I/zero),1))+'% below its unirradiated rate of '+fmt(zero)+' W/m². The deep temperature stays fixed.';
 sweep();
}
let timer;
function pause(){
 clearInterval(timer);timer=null;$('play').textContent='▶';$('play').setAttribute('aria-label','Play starlight sweep');
}
function setRun(k,t){pause();state.k=k;state.t=t;render()}
$('stellar').oninput=e=>setRun(state.k,+e.target.value);
$('reset').onclick=()=>{state.metric='flux';state.depth=4;order=12;setRun(1,130)};
$('play').onclick=()=>{
 if(timer){pause();return}
 state.t=0;render();
 $('play').textContent='Ⅱ';$('play').setAttribute('aria-label','Pause starlight sweep');
 timer=setInterval(()=>{state.t+=2;render();if(state.t>=180)pause()},120);
};
document.querySelectorAll('[data-run]').forEach(el=>el.onclick=()=>{state.metric='flux';state.depth=30;setRun(1,+el.dataset.run)});
bind('absorb',v=>setRun(+v,state.t));
bind('metric',v=>{state.metric=v;render()});
bind('order',v=>{pause();order=+v;render()});
function puzzle(){
 const j=state.case, m=j===3?ref(1,130):MODELS.rejected[j];
 press('choices',j);press('testMetric',state.testMetric);
 $('verdict').textContent=j===3?'Passes sampled checks':'Rejected profile';
 $('verdict').style.color=j===3?C.mint:C.red;
 $('why').textContent=['The flux goes the wrong way.','Both layers break a rule.','The radiative gradient is too steep.','Let convection stop and restart.'][j];
 $('because').textContent=[
 'Near τ = 30 the model needs convection to carry heat inward. Its lowest signed flux is '+fmt(100*m.minFlux,1)+'% of the intrinsic flux. The join passes the matching test, but this column fails.',
 'The required convective flux reaches '+fmt(100*m.minFlux,1)+'% of the intrinsic flux. Switch to Gradient and inspect the gas near τ = 4. It should already be convecting.',
 'This is the deepest single match. The radiative slope reaches '+(m.maxSlope||0).toFixed(3)+' above it, exceeding the imposed limit of 0.65. Improving the root precision cannot fix this.',
 'The upper layer convects from τ = 1.21 to 20.12. Below a radiative gap, convection restarts at 41.40. The coupled column loses 7.41% more internal heat than the rejected deep match at the same base temperature.'
 ][j];
 $('matchVals').innerHTML='<div><span>Deep T₀</span>'+fmt(m.T0)+' K</div><div><span>Intrinsic T</span>'+fmt(m.Tint)+' K</div>';
 $('advance').innerHTML=(j===3?'Explore this run':j===2?'Solve all three together':'Test the next match')+arrow;
 plot('testGraph','testReadout',m,state.testMetric,'testDepth');
}
function choose(i){
 state.case=i;state.testMetric=i===2?'slope':'flux';state.testDepth=[30,28,4,4][i];puzzle();
}
bind('choices',v=>choose(+v));
bind('testMetric',v=>{state.testMetric=v;puzzle()});
$('advance').onclick=()=>{
 if(state.case<3)choose(state.case+1);
 else{Object.assign(state,{k:1,t:130,depth:4,metric:'flux'});location.hash='lab'}
};
function toCSV(){
 const m=live?latest.model:ref(state.k,state.t);
 let rows=['T_ext_K,k,D,q,tau0,T0_K,Tint_K,intrinsic_W_m2,tau,zone,T_K,convective_W_m2,dlnT4_dlnTau,stellar_down_W_m2'];
 for(const [conv,samples] of m.layers)for(const [t,T,f,s,j] of samples){
  rows.push([state.t,MODELS.ks[state.k],1.5,.65,2000,m.T0,m.Tint,m.I,t,conv?'convective':'radiative',T,f,s,j].join(','));
 }
 return rows.join('\n')+'\n';
}
$('csv').onclick=()=>{
 pause();const a=document.createElement('a');
 const url=URL.createObjectURL(new Blob([toCSV()],{type:'text/csv'}));
 a.href=url;a.download=(live?'plevjs-order'+order:'plevpy')+'-'+state.t+'K-k'+MODELS.ks[state.k]+'.csv';
 document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),2000);
};
const notes=[...document.querySelectorAll('#reading > section')];
let active='lab',target=null;
let turning=false,pyPage='lab';
const evolutionView=createEvolution();
$('flip').onclick=()=>{
 if(!turning)location.hash=active==='evolution'?(live?'evolution':'evolution-js'):(live?(pyPage==='evolution'?'lab':pyPage):'live');
};
function showPage(id,nextLive){
 if(live!==nextLive)latest=null;
 live=nextLive;
 if(!live)pyPage=id||'lab';
 document.body.dataset.face=live?'js':'py';
 $('brandName').textContent=live?'PlEvJS':'PlEvPy';
 $('flipLabel').textContent=live?'Flip to PlEvPy':'Flip to PlEvJS';
 document.title=(live?'PlEvJS':'PlEvPy')+' • Planet cooling lab';
 active=id==='evolution'||id==='evolution-js'?'evolution':notes.some(n=>n.id===id)?'notes':id==='puzzle'?'puzzle':'lab';
 for(const area of ['notes','puzzle','lab','evolution'])$(area).hidden=active!==area;
 notes.forEach(n=>n.hidden=n.id!==id);
 const liveKey=id==='evolution-js'?'evolution-js':'live';
 document.querySelectorAll('nav a,aside a').forEach(el=>{
   const key=el.getAttribute('href').slice(1);
   if(key===(live?liveKey:el.closest('nav')?(active==='notes'?'case':active):id))el.setAttribute('aria-current','page');
   else el.removeAttribute('aria-current');
 });
 if(active==='evolution'){
   document.title=(live?'PlEvJS':'PlEvPy')+' • Thermal evolution';
   evolutionView.show(live);
 }
 if(active==='lab')render();
 if(active==='puzzle')puzzle();
 if(id==='compare'||id==='method')$(id).scrollIntoView();
 else window.scrollTo(0,0);
 document.querySelectorAll('.mark').forEach(el=>el.classList.remove('mark'));
 if(target){
   const details=target.closest('details');if(details)details.open=true;
   target.classList.add('mark');target.scrollIntoView({block:'center'});target=null;
 }
}
// Turn the entire sheet around its vertical axis. Swap content only when
// edge-on so there's one accessible page and one shared set of controls.
async function route(animate=false){
 if(turning)return;
 pause();drag=null;
 const id=location.hash.slice(1), nextLive=['live','compare','method','evolution-js'].includes(id);
 const page=document.body;
 if(!animate||nextLive===live||!page.animate||window.matchMedia('(prefers-reduced-motion: reduce)').matches){
   showPage(id,nextLive);return;
 }
 turning=true;
 page.dataset.turning='true';
 const direction=nextLive?-1:1;
 const face='perspective(155vw) translateZ(0px) rotateY(0deg)';
 const edge=sign=>'perspective(155vw) translateZ(-19vw) rotateY('+(sign*90)+'deg)';
 let out,back;
 try{
   out=page.animate([{transform:face},{transform:edge(direction)}],
     {duration:310,easing:'cubic-bezier(.45,0,.85,.7)',fill:'forwards'});
   await out.finished;
   showPage(id,nextLive);
   back=page.animate([{transform:edge(-direction)},{transform:face}],
     {duration:350,easing:'cubic-bezier(.15,.3,.25,1)'});
   out.cancel();
   await back.finished;
 }catch(err){
   if(err.name!=='AbortError')console.warn('Page turn interrupted',err);
   showPage(id,nextLive);
 }finally{
   out?.cancel();back?.cancel();
   delete page.dataset.turning;
   turning=false;
   if(location.hash.slice(1)!==id)route();
 }
}
$('search').oninput=e=>{
 const term=e.target.value.toLowerCase().trim(),el=$('hits');el.replaceChildren();
 if(term.length<2)return;
 const list=[...document.querySelectorAll('#reading p,#reading li,#reading h2,#reading h3,#reading summary,#reading .eq')].filter(p=>p.textContent.toLowerCase().includes(term));
 el.textContent=list.length+' matching passages';
 for(const node of list){
   const s=node.textContent.trim(),i=s.toLowerCase().indexOf(term),id=node.closest('section').id;
   const hit=document.createElement('button');
   hit.textContent=(i>30?'…':'')+s.slice(Math.max(0,i-30),i+term.length+40)+(s.length>i+term.length+40?'…':'');
   hit.onclick=()=>{target=node;if(location.hash==='#'+id)route();else location.hash=id};
   el.appendChild(hit);
 }
};
window.addEventListener('hashchange',route);
window.addEventListener('resize',()=>{if(active==='lab')render();if(active==='puzzle')puzzle();if(active==='evolution')evolutionView.draw()});
document.addEventListener('visibilitychange',()=>{if(document.hidden)pause()});
route();
