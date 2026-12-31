'use strict';
function createEvolution(){
 const inks=[C.violet,C.mint,C.gold], ids=['evoDark','evoLight','evoHeat'];
 const names=['Isolated','Starlight only','Starlight and deep heating'];
 const metrics=[
   ['Radius (Jupiter radii)','Rⱼ',1.1,1.41,[1.1,1.15,1.2,1.25,1.3,1.35,1.4],4],
   ['Intrinsic luminosity (10¹⁸ W) · log scale','× 10¹⁸ W',.05,32,[.05,.1,.3,1,3,10,30],3],
   ['Temperature at τ = 2,000 (K)','K',300,920,[300,400,500,600,700,800,900],1]
 ];
 const box=$('evoPlot'), msg=$('evoState'), flux=[];
 let n=12, mode=0, age=200, series=null, js=false, building=false, pointer=null;
 function status(message){
   msg.hidden=!message;msg.textContent=message;
   box.hidden=$('evoStats').hidden=$('evoStory').hidden=!!message;
   $('evoCSV').disabled=!!message;
 }
 function update(){
   $('arrival').value=n;
   $('arrival').style.setProperty('--progress',n/18*100+'%');
   $('switchTime').textContent=(n/4).toFixed(2)+' Gyr';
   $('arrival').setAttribute('aria-valuetext',$('switchTime').textContent);
   press('evoMetric',mode);
   if(js&&flux.length!==91)return;
   try{
     series=js?[ThermalJS.track(flux,null,0),ThermalJS.track(flux,n,0),ThermalJS.track(flux,n,1)]:
       [TRACKS.dark,TRACKS[n+'-0'],TRACKS[n+'-1']];
     for(const rows of series){
       if(rows.length!==201||rows.some(row=>row.some((v,i)=>!Number.isFinite(v)||v<metrics[i][2]||v>metrics[i][3])))
         throw Error('Track outside the verified display range');
     }
     status('');
     const initial=series[0][n*10][0],end=series.map(rows=>rows[200][0]), L=series[2][n*10][1];
     $('growthTitle').textContent=end[2]>initial?'Deep heat reverses the contraction.':'Even the heated planet shrinks.';
     $('growthText').textContent='At switch-on the planet has a radius of '+initial.toFixed(4)+' Rⱼ. With starlight alone it shrinks to '+end[1].toFixed(4)+' Rⱼ. The deep source supplies 1 × 10¹⁸ W, '+(L<1?'more':'less')+' than the new intrinsic luminosity of '+L.toFixed(3)+' × 10¹⁸ W. The heated planet '+(end[2]>initial?'expands':'contracts')+' to '+end[2].toFixed(4)+' Rⱼ.';
     draw();
   }catch(e){series=null;status('Evolution unavailable. '+e.message)}
 }
 function build(){
   if(!js){building=false;return}
   try{
     // Yield between small batches so the first visit stays responsive.
     const start=performance.now();
     do{flux.push(PlEvJS.solve(flux.length*2,.1,12).I)}
     while(flux.length<91&&performance.now()-start<22);
     if(flux.length===91){building=false;update();return}
     status('Solving the JavaScript atmosphere grid · '+flux.length+' / 91');
     requestAnimationFrame(build);
   }catch(e){building=false;status('Atmosphere grid unavailable. '+e.message)}
 }
 function show(isJS){
   js=isJS;pointer=null;series=null;
   update();
   if(js&&flux.length<91&&!building){
     building=true;status('Building the JavaScript atmosphere grid…');requestAnimationFrame(build);
   }
 }
 function draw(){
   if(!series||box.hidden)return;
   const w=Math.max(244,box.clientWidth),small=w<540,h=small?286:335,l=small?34:46,r=w-14,a=51,b=h-44;
   const [title,unit,low,high,ticks,places]=metrics[mode];
   const project=v=>mode===1?Math.log(v):v;
   const x=j=>l+j/200*(r-l), y=v=>b-(b-a)*(project(v)-project(low))/(project(high)-project(low));
   const sx=x(n*10);
   let s=label(0,15,title,'start',C.muted,small?11:13);
   s+=rect(sx,a,r-sx,b-a,C.gold,.05);
   for(const tick of ticks){
     s+=line(l,y(tick),r,y(tick))+label(l-6,y(tick)+4,tick,'end',C.muted,11);
   }
   for(let t=0;t<=5;t++)s+=label(x(t*40),b+18,t);
   s+=label((l+r)/2,h-3,'Elapsed time (Gyr)');
   s+=line(sx,a-5,sx,b,C.gold,'4 4');
   const center=Math.max(33,Math.min(w-33,sx));
   s+='<rect x="'+(center-32)+'" y="23" width="64" height="23" rx="7" fill="'+C.gold+'"/>';
   s+=label(center,39,(n/4).toFixed(2)+' Gyr','middle','#101927',12);
   series.forEach((rows,i)=>{
     const pts=[];
     for(let j=i?n*10:0;j<=200;j++){
       // Draw the discontinuity at the switch, never across the prior step.
       if(i&&mode===1&&j===n*10&&n>0)pts.push(sx+','+y(series[0][j][mode]));
       pts.push(x(j)+','+y(rows[j][mode]));
     }
     s+=path(pts.join(' L'),inks[i],small?2.2:2.7);
   });
   box.innerHTML=svg(w,h,s+'<g id="ageRule"></g>',title+' versus time. Dashed line marks the onset of forcing.');
   function inspect(j){
     age=Math.min(200,Math.max(0,j));
     const values=series.map(rows=>rows[age][mode]);
     let guide=line(x(age),a,x(age),b,C.muted);
     values.forEach((v,i)=>{
       if(age>=n*10||!i)guide+=dot(x(age),y(v),inks[i]);
       $(ids[i]).textContent=v.toFixed(places)+' '+unit;
     });
     $('ageRule').innerHTML=guide;
     $('probeTime').textContent=(age/40).toFixed(3)+' Gyr';
     box.setAttribute('aria-valuenow',age/40);
     box.setAttribute('aria-valuetext',$('probeTime').textContent+', '+values.map((v,i)=>names[i]+' '+v.toFixed(places)+' '+unit).join(', '));
   }
   inspect(age);
   const at=e=>(e.clientX-box.getBoundingClientRect().left)*w/box.getBoundingClientRect().width;
   function move(e){
     if(pointer&&e.pointerId!==pointer.id)return;
     if(pointer?.switching){
       const next=Math.max(0,Math.min(18,Math.round((at(e)-pointer.offset-l)*20/(r-l))));
       if(next!==n){n=next;update()}
     }else inspect(Math.round((at(e)-l)*200/(r-l)));
   }
   box.onpointerdown=e=>{
     if(pointer||!e.isPrimary||e.button!==0)return;
     const top=(e.clientY-box.getBoundingClientRect().top)*w/box.getBoundingClientRect().width;
     const grab=top>=23&&top<=46?Math.abs(at(e)-center)<=32:Math.abs(at(e)-sx)<=10;
     pointer={id:e.pointerId,switching:grab,offset:at(e)-sx};
     box.setPointerCapture(e.pointerId);move(e);
   };
   box.onpointermove=move;
   box.onpointerup=e=>{if(pointer?.id===e.pointerId){move(e);pointer=null}};
   box.onlostpointercapture=box.onpointercancel=e=>{if(pointer?.id===e.pointerId)pointer=null};
   box.onkeydown=e=>{
     const j={ArrowLeft:age-1,ArrowDown:age-1,ArrowRight:age+1,ArrowUp:age+1,Home:0,End:200}[e.key];
     if(j!==undefined){e.preventDefault();inspect(j)}
   };
 }
 $('arrival').oninput=e=>{n=+e.target.value;update()};
 $('evoReset').onclick=()=>{n=12;age=200;mode=0;update()};
 bind('evoMetric',v=>{mode=+v;press('evoMetric',mode);draw()});
 $('evoCSV').onclick=()=>{
   if(!series)return;
   const lines=['solver,history,time_Gyr,external_K,deep_power_W,radius_RJ,intrinsic_W,base_K'];
   series.forEach((rows,i)=>rows.forEach(([r,L,T],j)=>{
     const on=i>0&&j>=n*10;
     lines.push([js?'PlEvJS':'PlEvPy',names[i],j/40,on?100:0,on&&i===2?1e18:0,r,L*1e18,T].join(','));
   }));
   const link=document.createElement('a');
   link.href=URL.createObjectURL(new Blob([lines.join('\n')+'\n'],{type:'text/csv'}));
   link.download=(js?'plevjs':'plevpy')+'-evolution-'+n/4+'Gyr.csv';
   document.body.appendChild(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(link.href),2000);
 };
 return {show,draw};
}
