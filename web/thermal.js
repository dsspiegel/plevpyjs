'use strict';
// E = -Eunit / r, where r is radius in Jupiter radii. Integrate x = 1/r
// directly. Power in 10^18 W, time in Gyr. No PlEvPy track data are inputs.
const ThermalJS=(()=>{
 const Rj=71492000, Mj=1.899e27, G=6.673e-11;
 const rate=365.25*86400*1e9*1e18/(G*Mj*Mj/(2*Rj));
 function step(x,h,f){
   const a=f(x),b=f(x+h*a/2),c=f(x+h*b/2),d=f(x+h*c);
   return x+h*(a+2*b+2*c+d)/6;
 }
 function scale(x){
   return ((1/x-x)/(1.2-1/1.2))*(1.2*x)**.325;
 }
 function loss(x,illuminated,flux){
   const u=scale(x), index=illuminated?50/u:0;
   if(!(u>0&&index>=0&&index<=90))throw Error('Outside the atmospheric flux grid');
   const n=Math.min(89,Math.floor(index));
   const F=flux[n]+(flux[n+1]-flux[n])*(index-n);
   const L=4*Math.PI*(Rj/x)**2*F*u**4/1e18;
   if(!Number.isFinite(L)||L<=0)throw Error('Invalid luminosity');
   return L;
 }
 function track(flux,onset,heat,substeps=10){
   // onset is an index in units of 0.25 Gyr. Null means isolated throughout.
   if(flux.length!==91||![0,1].includes(heat)||!(onset===null||Number.isInteger(onset)&&onset>=0&&onset<=18)
      ||!Number.isInteger(substeps)||substeps<1)throw Error('Invalid evolution inputs');
   const rows=[];
   let x=1/1.4;
   for(let j=0;j<=200;j++){
     const lit=onset!==null&&j>=onset*10;
     const source=lit?heat:0;
     const rhs=y=>rate*(loss(y,lit,flux)-source);
     const L=loss(x,lit,flux);
     rows.push([1/x,L,508.17882214*scale(x)]);
     if(j===200)break;
     const before=x;
     // Each interval is on one side of the switch, even its last RK stage.
     for(let i=0;i<substeps;i++)x=step(x,.025/substeps,rhs);
     if(Math.sign(x-before)!==Math.sign(L-source))throw Error('Unresolved change in radius');
   }
   return rows;
 }
 return {track,step,loss};
})();
if(typeof module!=='undefined')module.exports=ThermalJS;
