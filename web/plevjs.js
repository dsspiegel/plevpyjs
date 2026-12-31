// PlEvJS • one-beam grey atmosphere at fixed deep temperature.
// Same two-stream closure as plevpy/atm.py. No Python data or root guesses
// from the saved runs. Internally B=(T/100 K)^4, fluxes in σ (100 K)^4.
'use strict';
const PlEvJS = (() => {
 const D=1.5, q=.65, base=2000, T0=508.17882214, unit=5.670373;
 const deep=t=>(T0/100)**4*(t/base)**q;
 // Gauss–Legendre nodes and weights on [0,1], computed once per order.
 const rules=new Map();
 function gauss(n){
   if(rules.has(n))return rules.get(n);
   const rule=[];
   for(let j=1;j<=n;j++){
     let z=Math.cos(Math.PI*(j-.25)/(n+.5)),dp;
     for(let step=0;step<20;step++){
       let p=1,prev=0;
       for(let i=1;i<=n;i++) [prev,p]=[p,((2*i-1)*z*p-(i-1)*prev)/i];
       dp=n*(prev-z*p)/(1-z*z);
       z-=p/dp;
       if(Math.abs(p/dp)<2e-15)break;
       if(step===19)throw Error('Quadrature initialization failed');
     }
     rule.push([(1+z)/2,1/((1-z*z)*dp*dp)]);
   }
   rules.set(n,rule);
   return rule;
 }
 // Damped Newton in the log depths. Solve the 3x3 system with pivoting.
 function match(f,guess){
   let x=guess.map(Math.log);
   const norm=r=>Math.max(...r.map(Math.abs));
   for(let iter=0;iter<40;iter++){
     const r=f(x.map(Math.exp));
     if(norm(r)<2e-11)return x.map(Math.exp);
     const a=r.map(v=>[0,0,0,-v]);
     for(let j=0;j<3;j++){
       const dx=1e-5, plus=x.slice(),minus=x.slice();
       plus[j]+=dx; minus[j]-=dx;
       const hi=f(plus.map(Math.exp)),lo=f(minus.map(Math.exp));
       for(let i=0;i<3;i++)a[i][j]=(hi[i]-lo[i])/(2*dx);
     }
     for(let j=0;j<3;j++){
       for(let i=j+1;i<3;i++)if(Math.abs(a[i][j])>Math.abs(a[j][j]))[a[i],a[j]]=[a[j],a[i]];
       if(Math.abs(a[j][j])<1e-14)return null;
       const pivot=a[j][j];
       for(let k=j;k<=3;k++)a[j][k]/=pivot;
       for(let i=0;i<3;i++)if(i!==j){
         const m=a[i][j];
         for(let k=j;k<=3;k++)a[i][k]-=m*a[j][k];
       }
     }
     let step=1;
     for(;step>=1/4096;step/=2){
       const next=x.map((v,i)=>v+step*a[i][3]);
       const t=next.map(Math.exp);
       if(t[0]>.1&&t[1]>t[0]*1.001&&t[2]>t[1]*1.001&&t[2]<base&&norm(f(t))<norm(r)){
         x=next;break;
       }
     }
     if(step<1/4096)return null;
   }
   return null;
 }
 function solve(T,k,order=12){
   if(!Number.isInteger(T)||T<0||T>180||T%2||![.03,.1,.3].includes(k))throw Error('Outside the tested grid');
   if(order!==12&&order!==18)throw Error('Choose quadrature order 12 or 18');
   const rule=gauss(order), E=(T/100)**4, J=t=>E*Math.exp(-k*t);
   const stellar=t=>E*(1-D*Math.expm1(-k*t)/k+(k/D)*Math.exp(-k*t))/2;
   const rad=(t,i)=>stellar(t)+(1+D*t)*i/2;
   const slope=(t,i,B)=>t*(D*i+(D-k*k/D)*J(t))/(2*B);
   // At a radiative interface: P = U-B, M = B-V. An additive
   // radiation offset cancels in both. A black base has P=0.
   const P=(t,i)=>(i+(1-k/D)*J(t))/2, M=(t,i)=>(i+(1+k/D)*J(t))/2;
   // Integration by parts through a power-law region: propagate P or M
   // from its incident edge and integrate exp(-x) dB/d(Dτ) along the ray.
   function stream(t,B,edge,incoming){
     const z=D*t, end=D*Math.abs(edge-t), sign=edge>t?1:-1;
     let sum=0;
     for(let a=0;a<Math.min(40,end);){
       const width=Math.min(5,end-a,40-a,(z+sign*a)*.6);
       for(let j=0;j<order;j++){
         const x=a+rule[j][0]*width;
         sum+=width*rule[j][1]*Math.exp(-x)*(1+sign*x/z)**(q-1);
       }
       a+=width;
     }
     return incoming*Math.exp(-end)+sum*q*B/z;
   }
   const deepP=c=>stream(c,deep(c),base,0);
   const singleI=c=>2*(deep(c)-stellar(c))/(1+D*c);
   const mismatch=c=>deepP(c)-P(c,singleI(c));
   // Matching U at c fixes i. The other three equations match B at b,
   // U at a and V at b. Temperature continuity at c fixes the offset h.
   const coupledI=c=>2*deepP(c)-(1-k/D)*J(c);
   function residual([a,b,c]){
     const i=coupledI(c), A=rad(a,i), B=A*(b/a)**q;
     return [B-rad(b,i)-(deep(c)-rad(c,i)),
             stream(a,A,b,P(b,i))-P(a,i),stream(b,B,a,M(a,i))-M(b,i)];
   }
   function column(edges){
     const split=edges.length===3, c=edges.at(-1);
     const i=split?coupledI(c):singleI(c), h=deep(c)-rad(c,i);
     if(!(i>0&&c<base))return null;
     const errors=split?residual(edges):[mismatch(c)];
     const error=Math.max(...errors.map(Math.abs))/i;
     if(!(error<=1e-8))return null;
     const layers=[];
     let maxSlope=0,minFlux=0;
     for(let j=0;j<=edges.length;j++){
       const a=edges[j-1]||0, b=edges[j]||base, conv=j%2===1, offset=j>=2?h:0;
       const A=rad(a,i)+offset, lower=b===base?0:P(b,i), upper=M(a,i);
       function sample(t,save){
         const B=conv?A*(t/a)**q:rad(t,i)+offset;
         const grad=conv?q:slope(t,i,B);
         const up=conv?stream(t,B,b,lower):P(t,i);
         const down=conv?stream(t,B,a,upper):M(t,i);
         const fc=conv?i+J(t)-up-down:0;
         if(!Number.isFinite(B+grad+fc)||B<=0||B-down< -1e-9*i||B+up< -1e-9*i)return false;
         if(!conv)maxSlope=Math.max(maxSlope,grad);
         minFlux=Math.min(minFlux,fc/i);
         if(save)rows.push([t,100*B**.25,fc*unit,grad,J(t)*unit]);
         return grad<=q+1e-7&&fc/i>=-1e-7;
       }
       const rows=[], lo=Math.max(.1,a);
       // Check the upper atmosphere as well as the visible plot range.
       for(let n=0;n<=256;n++){
         const start=a||b*1e-10;
         if(!sample(start*(b/start)**(n/256),false))return null;
       }
       const count=Math.max(36,Math.round(52*Math.log10(b/lo)));
       const points=Array.from({length:count},(_,n)=>n===count-1?b:lo*(b/lo)**(n/(count-1)));
       if(b===base)for(let n=0;n<32;n++)points.push(b-.01*1200**(n/31));
       for(const t of points.sort((u,v)=>u-v))if(!sample(t,true))return null;
       layers.push([conv,rows]);
     }
     return {I:i*unit,Tint:100*i**.25,T0,edges,layers,error,maxSlope,minFlux};
   }
   // Scan for sign changes from the plotted top to the base. This can
   // miss tangencies and is only tested on the specified grid.
   let left=.1, fl=mismatch(left), found=null;
   for(let n=1;n<=128;n++){
     const right=.1*(base/.1)**(n/128),fr=mismatch(right);
     if(fl*fr<=0){
       let lo=left,hi=right;
       for(let j=0;j<48;j++){
         const mid=(lo+hi)/2;
         if(fl*mismatch(mid)>0)lo=mid;else hi=mid;
       }
       const candidate=column([(lo+hi)/2]);
       if(candidate&&found)throw Error('Multiple admissible joins');
       if(candidate)found=candidate;
     }
     left=right;fl=fr;
   }
   if(found)return found;
   for(const seed of [[1,2/k,5/k],[1,1.5/k,15/k],[1,1.4/k,40/k],[2,.8/k,60/k]]){
     if(seed[2]>=base)continue;
     const edges=match(residual,seed);
     if(edges){
       const result=column(edges);
       if(result)return result;
     }
   }
   throw Error('No admissible solution found');
 }
 return {solve};
})();
if(typeof module!=='undefined')module.exports=PlEvJS;
