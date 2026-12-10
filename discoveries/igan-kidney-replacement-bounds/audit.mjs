import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const input = JSON.parse(readFileSync(new URL('./inputs.json', import.meta.url), 'utf8'));
const expected = JSON.parse(readFileSync(new URL('./results.json', import.meta.url), 'utf8'));
const exact = (rows)=>{
const comb=(n,k)=>{if(k<0||k>n)return 0n;let f=1n;k=Math.min(k,n-k);for(let i=1;i<=k;i++)f=f*BigInt(n-i+1)/BigInt(i);return f;};
let freq=[1n],obs=0;
for(const [a,b,n,m] of rows){const t=a+b,nf=Array(freq.length+t).fill(0n);
for(let x=0;x<=t;x++){const c=comb(n,x)*comb(m,t-x);for(let j=0;j<freq.length;j++)nf[j+x]+=freq[j]*c;}freq=nf;obs+=a;}
const den=freq.reduce((x,y)=>x+y,0n), sum=x=>x.reduce((a,b)=>a+b,0n), k=freq[obs], ld=Number(sum(freq.slice(0,obs+1)))/Number(den),rt=Number(sum(freq.slice(obs)))/Number(den);
const tilt=(logr,left)=>{const a=freq.map((q,j)=>Math.log(Number(q))+j*logr),m=Math.max(...a),p=a.map(x=>Math.exp(x-m));return (left?p.slice(0,obs+1):p.slice(obs)).reduce((x,y)=>x+y,0)/p.reduce((x,y)=>x+y,0);};
const solve=(fn)=>{let l=-40,h=40;for(let j=0;j<100;j++){const m=(l+h)/2;if(fn(m)>0)l=m;else h=m;}return Math.exp((l+h)/2);};
return {rows,obs,oneSided:ld,exactNumerator:sum(freq.slice(0,obs+1)).toString(),exactDenominator:den.toString(),ordered:Number(sum(freq.filter(x=>x<=k)))/Number(den),central:Math.min(1,2*Math.min(ld,rt)),upper:solve(x=>tilt(x,true)-.025),lower:obs===0?0:solve(x=>.025-tilt(x,false))};
};

// Independent first-principles computation for the all-placebo extreme:
// sample each of the observed cases, without replacement.
const noTreatedProduct = (rows) => rows.reduce((p,[a,b,n,m]) => {
  assert.equal(a,0);
  for(let j=0;j<b;j++) p *= (m-j)/(n+m-j);
  return p;
},1);

for (const [name,rows] of Object.entries(input.scenarios)) {
  const out=exact(rows);
  for (const [key, value] of Object.entries(out)) {
    const target = expected[name][key];
    if (key === 'lower' || key === 'upper') {
      assert.ok(Math.abs(value-target) <= 1e-12*Math.max(1,Math.abs(target)), name+': '+key);
    } else {
      assert.deepEqual(value, target, name+': '+key);
    }
  }
  if(rows.every(([a]) => a===0)) {
    assert.ok(Math.abs(out.oneSided-noTreatedProduct(rows)) < 1e-12);
  }
}
const unions = new Set();
for(let both=0;both<=5;both++) unions.add(10+5-both);
assert.deepEqual([...unions].sort((a,b)=>a-b), [10,11,12,13,14,15]);
assert.ok(expected.knownTwo.central < 0.05);
assert.ok(expected.onlyVisionary.central > 0.05);
assert.ok(expected.oneMissingActiveTwo.central > 0.05);
console.log(JSON.stringify(expected,null,2));
