// Procedural illustration only. Run node web/planet.cjs with @napi-rs/canvas available.
// A tilted sphere, seeded 3D value noise, zonal jets and vortices. No PlEvPy data.
const {createCanvas}=require('@napi-rs/canvas'),fs=require('fs')
let seed=394261
function rng(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed/4294967296}
const values=Float32Array.from({length:1<<18},()=>2*rng()-1)
const smooth=x=>x*x*(3-2*x),sat=x=>Math.max(0,Math.min(1,x))
function noise(x,y,z){
 const i=Math.floor(x),j=Math.floor(y),k=Math.floor(z),a=smooth(x-i),b=smooth(y-j),c=smooth(z-k),h=(i+991*j+2833*k)&262143
 const n=p=>values[p&262143]*(1-a)+values[(p+1)&262143]*a
 return (n(h)*(1-b)+n(h+991)*b)*(1-c)+(n(h+2833)*(1-b)+n(h+3824)*b)*c
}
function fbm(x,y,z,N=6){
 let amp=.55,s=0
 for(let i=0;i<N;i++){s+=amp*noise(x,y,z);x=2.04*x+31;y=2.04*y+48;z=2.04*z+79;amp*=.56}
 return s
}
let storms=[[-.35,.26,.25,.115,3.4],[.53,-.36,.22,.072,-2.3],[-.57,-.084,.126,.054,2.9],[.33,.59,.11,.065,2.7],[-.24,-.61,.15,.07,-2]]
for(let i=0;i<55;i++){let w=.02+.085*rng();storms.push([rng()*2-1,rng()*1.8-.9,w,w*(.38+.46*rng()),(rng()-.5)*5])}
const size=960,R=size*.5-3,canvas=createCanvas(size,size),ctx=canvas.getContext('2d'),pic=ctx.createImageData(size,size),pix=pic.data
const clr=[[36,39,58],[69,64,79],[123,78,66],[174,91,54],[214,124,75],[237,166,104],[253,198,141],[255,226,185],[255,244,219]]
for(let py=0;py<size;py++)for(let px=0;px<size;px++){
 const X=(px-size/2)/R,Y=(py-size/2)/R,rr=X*X+Y*Y
 if(rr>1)continue
 const Z=Math.sqrt(1-rr),inc=.27
 let x=X*Math.cos(inc)+Y*Math.sin(inc),y=-X*Math.sin(inc)+Y*Math.cos(inc)
 y=y*.981-Z*.194
 let spot=0
 for(let i=0;i<storms.length;i++){
   const [u,v,w,h,r]=storms[i];if(Math.abs(y-v)>2*h)continue
   let m=(x-u)/w,n=(y-v)/h,l=m*m+n*n
   if(l>4)continue
   const a=r*Math.exp(-1.48*l)
   if(i===0)spot=Math.exp(-2*l)
   x=u+w*(m*Math.cos(a)-n*Math.sin(a));y=v+h*(m*Math.sin(a)+n*Math.cos(a))
 }
 const z=Z*.57
 let p=fbm(5*x,11*y,5*z),q=fbm(9*x-3+p,15*y+2*p,8*z)
 let t=y+.04*p+.026*q+.005*fbm(x*60,y*70,z*55)
 let billow=fbm(16*x+3*q,31*t+4*p,z*14+q)
 t+=.02*billow
 let stripe=fbm(x*6+billow,75*t+q,z*8,5)
 let bands=.5+.21*Math.cos(t*24+.6)+.113*Math.sin(48*t+1.2)+.09*Math.cos(97*t)+.15*noise(0,t*22,0)
 let v=sat(bands+.38*stripe+.12*billow+.062*Math.cos(270*t+q*7)+.05*fbm(10*x,410*t,30*z,3)+.04*rng()-.09-.26*spot)*7.9999
 let j=Math.floor(v),frac=v-j
 let dot=-.6*X-.46*Y+.651*Z
 let light=.09+.97*Math.pow(sat((dot+.12)/1.12),.65)*Math.pow(Z,.15)
 let edge=Math.pow(1-Z,3)*Math.max(0,dot+.25)
 for(let c=0;c<3;c++){
   let a=clr[j][c]*(1-frac)+clr[j+1][c]*frac
   let haze=[1,5,15][c]*(1-dot)
   pix[4*(py*size+px)+c]=a*light+haze+edge*[176,163,148][c]+spot*[38,-5,-15][c]*light
 }
 pix[4*(py*size+px)+3]=255*sat((1-rr)*R/2)
}
ctx.putImageData(pic,0,0)
fs.writeFileSync('web/giant.webp',canvas.toBuffer('image/webp',93))
