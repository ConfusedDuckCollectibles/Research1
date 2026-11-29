// Independent standard-library check of the bound; runs with Node.js.
const assert = require('node:assert/strict');
const sample = 4266, eventCap = sample - 3504 + 376 + 353;
const roundLo = 209/200, roundHi = 223/200, highPoint = 217/200;
// This integrates 1/t by Simpson's rule instead of using Math.log.
function lnRatio(a,b) {
  const n = 1000, h=(a-b)/n;
  let sum=1/a+1/b;
  for(let i=1;i<n;i++)sum+=(i%2?4:2)/(b+i*h);
  return h*sum/3;
}
const chi95 = 3.841458820694124, z=Math.sqrt(chi95);
const w=lnRatio(roundHi,roundLo);
const dNeeded=Math.ceil(16*chi95/(w*w));
const beta=lnRatio(highPoint,1);
assert.equal(eventCap,1491);
assert.equal(dNeeded,14621);
assert.ok(w < 4*z/Math.sqrt(sample));
assert.ok(beta < 2*z/Math.sqrt(eventCap));
assert.ok(eventCap*beta*beta/4 < chi95);
// Conditional Cox information and marginal integration check on a synthetic,
// deliberately different collection of asymmetric binary risk sets.
const sets=[[8,12,1],[7,19,0],[9,21,1],[20,6,0],[1,19,0],[7,3,1]];
function terms(b, offset) {
  let l=0,s=0,i=0;
  for(const [a,c,y] of sets) {
    const v=c*Math.exp(b+offset), p=v/(a+v);
    l+=y*(b+offset)-Math.log(a+v);
    s+=y-p;
    i+=p*(1-p);
  }
  return {l,s,i};
}
for(const b of [-3,-1,0,.08,1,3]) {
  const X=[[-1,.2],[0,.3],[1,.5]].map(([off,w])=>[terms(b,off),w]);
  const ws=X.map(([x,w])=>w*Math.exp(x.l)), norm=ws.reduce((a,b)=>a+b,0);
  const means=f=>X.reduce((s,[x],i)=>s+ws[i]*f(x)/norm,0);
  const info=means(x=>x.i)-means(x=>x.s*x.s)+means(x=>x.s)**2;
  const lm=x=>Math.log([[-1,.2],[0,.3],[1,.5]].reduce((s,[off,w])=>s+w*Math.exp(terms(x,off).l),0));
  const h=.0002, fd=-(lm(b+h)+lm(b-h)-2*lm(b))/(h*h);
  assert.ok(Math.abs(info-fd)<2e-6);
  assert.ok(info<=sets.length/4);
}
console.log({sample,eventCap,dNeeded,width:w,minimumAllEventWidth:4*z/Math.sqrt(sample),
  maximumLowerEndpoint: Math.exp(beta-2*z/Math.sqrt(eventCap)),
  likelihoodRatioUpperBound:eventCap*beta*beta/4});
