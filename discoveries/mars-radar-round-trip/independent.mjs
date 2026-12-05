import assert from 'node:assert/strict';
const dt=17.55e-6, c=299792458, er=3.15, n=Math.sqrt(er), depth=c*dt/(2*n);
const dbFactor=10/Math.LN10;
// Exact imaginary part of sqrt(er*(1+i*loss)), cancellation-free.
function powerDb(loss, f, bed) {
  const rAir=(n-1)/(n+1), rBed=(Math.sqrt(bed)-n)/(Math.sqrt(bed)+n);
  const nImag=n*loss/Math.sqrt(2*(Math.hypot(1,loss)+1));
  const ref=2*dbFactor*Math.log(Math.abs((1-rAir*rAir)*rBed/rAir));
  return ref-dbFactor*4*(2*Math.PI*f/c)*nImag*depth;
}
for(const [f,db] of [[20000000,-29.2],[17500000,-26.8]]) {
  const results=[];
  for(const bed of [4,4.5,21,33,40]) {
    let l=0,h=.02;
    for(let i=0;i<60;i++){
      const q=(l+h)/2;
      if(powerDb(q,f,bed)>db)l=q;else h=q;
    }
    assert(Math.abs(powerDb((l+h)/2,f,bed)-db)<1e-9);
    results.push((l+h)/2);
  }
  console.log(f/1e6,results.map(x=>x.toFixed(7)).join(', '));
  assert(results[2]>.0033&&results[4]<.0039);
}
