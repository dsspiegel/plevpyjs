'use strict';
const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const {solve}=require('../web/plevjs.js');
const {track,step,loss}=require('../web/thermal.js');
console.log(process.version,process.platform,process.arch);
for(const file of ['web/plevjs.js','web/thermal.js','web/tracks.js','tests/thermal.cjs'])
 console.log(file,crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex'));
const saved=JSON.parse(fs.readFileSync('web/tracks.js','utf8').split('=',2)[1].trim().slice(0,-1));
const flux=Array.from({length:91},(_,i)=>solve(2*i,.1).I);
assert.throws(()=>loss(1/1.02,true,flux),/Outside/);
let x=1/1.4;
const rate=365.25*86400*1e9*1e18/1.6829980468444022e36;
for(let i=0;i<2000;i++)x=step(x,.0025,()=>rate);
assert(Math.abs(x-1/1.4-5*rate)<1e-12);
console.log('Constant-loss and extrapolation checks passed. RK4 steps 0.0025 and 0.00125 Gyr.');
let passed=0,failed=0;
const maxima=[0,0,0,0,0,0];
for(const [key,reference] of Object.entries(saved)){
 try{
   const [onset,heat]=key==='dark'?[null,0]:key.split('-').map(Number);
   const js=track(flux,onset,heat),fine=track(flux,onset,heat,20);
   const err=[0,0,0,0,0,0];
   assert.equal(js.length,201);
   for(let j=0;j<201;j++){
     if(onset!==null&&j<=onset*10)assert(Math.abs(js[j][0]-saved.dark[j][0])<1e-6);
     for(let m=0;m<3;m++){
       err[m]=Math.max(err[m],Math.abs(js[j][m]/reference[j][m]-1));
       err[3+m]=Math.max(err[3+m],Math.abs(js[j][m]/fine[j][m]-1));
     }
   }
   assert(err.every((v,i)=>v<[1e-5,.001,.0001][i%3]),JSON.stringify(err));
   err.forEach((v,i)=>maxima[i]=Math.max(v,maxima[i]));
   passed++;
 }catch(e){failed++;console.log('FAILED',key,e.message)}
}
console.log({passed,failed,total:passed+failed},'max relative errors R, L, T0 vs Python then half step, passing trajectories',maxima);
assert.equal(passed,39);assert.equal(failed,0);
