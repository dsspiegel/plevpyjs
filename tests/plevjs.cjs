// Run from the repository root with node tests/plevjs.cjs
const {solve}=require('../web/plevjs.js');
const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const reference=JSON.parse(fs.readFileSync('web/models.js','utf8').split('=',2)[1].trim().slice(0,-1));
console.log(process.version,process.platform,process.arch);
for(const file of ['web/plevjs.js','web/models.js','tests/plevjs.cjs'])
 console.log(file,crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex'));
console.log('T0',reference.base,'K',reference.config,'k',reference.ks,'T_ext',reference.temps[0],reference.temps.at(-1),'K, step 2');
const baseline=solve(130,.1);
assert(Math.abs(baseline.Tint-101.80395680686)<1e-6);
console.log('130 K, k=.1',baseline.I,baseline.Tint,baseline.edges);
const limits={fluxRel:1e-6,edgeRel:1e-6,temperatureK:1e-3,convectiveWm2:1e-4,gradient:1e-6,match:1e-8};
function compare(m,r){
 const err={fluxRel:Math.abs(m.I/r.I-1),match:m.error,temperatureK:0,convectiveWm2:0,gradient:0,edgeRel:0};
 assert.equal(m.edges.length,r.edges.length);
 m.edges.forEach((e,j)=>err.edgeRel=Math.max(err.edgeRel,Math.abs(e/r.edges[j]-1)));
 assert.equal(m.layers.length,r.layers.length);
 m.layers.forEach(([conv,rows],j)=>{
   const [zone,values]=r.layers[j];
   assert.equal(conv,zone);
   assert.equal(rows.length,values.length);
   rows.forEach(([tau,T,fc,g],n)=>{
     const v=values[n];
     assert(Math.abs(tau-v[0])<1e-6,'depth mismatch');
     err.temperatureK=Math.max(err.temperatureK,Math.abs(T-v[1]));
     err.convectiveWm2=Math.max(err.convectiveWm2,Math.abs(fc-v[2]));
     err.gradient=Math.max(err.gradient,Math.abs(g-v[3]));
   });
 });
 for(const name in err)assert(err[name]<=limits[name],name+' '+err[name]);
 return err;
}
let passed=0, failed=0;
const maxima=[{},{}];
reference.cases.forEach((r,n)=>{
 const t=reference.temps[n%reference.temps.length],k=reference.ks[Math.floor(n/reference.temps.length)];
 try{
   const m=solve(t,k);
   const errors=[compare(m,r),compare(m,solve(t,k,18))];
   errors.forEach((row,i)=>{for(const key in row)maxima[i][key]=Math.max(maxima[i][key]||0,row[key])});
   passed++;
 }catch(e){console.log('FAILED',t,k,e.message);failed++}
});
console.log({passed,failed,total:reference.cases.length},'maxima among passing runs, 12 vs Python and 12 vs 18',maxima);
if(failed)process.exitCode=1;
