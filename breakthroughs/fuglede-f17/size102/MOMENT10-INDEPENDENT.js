"use strict";
const p=17,L=307,linesPerPoint=18,min=6,max=12;
const Q=(d,n)=>n*n+(p-linesPerPoint*(min+d))*n+L*min*d;
const ext=(d,k)=> k*(max-min)*(max-d);
const Q4min=d=>4*L*min*d-(p-linesPerPoint*(min+d))**2;
const allowed=(d,k)=>Array.from({length:308},(_,n)=>n).filter(n=>Q(d,n)<=ext(d,k));
const out=[];
for(let k=0;k<=10;k++){
 const s=10-k,c=s===0?12*k:s===1?null:12*k+1+18*(s-1);
 const N=allowed(10,k);
 out.push({k,incidenceMin:N[0]??null,incidenceMax:N.at(-1)??null,cover:c,
          joint:c===null?[]:N.filter(n=>n<=c)});
}
const assert=(x,s)=>{if(!x)throw Error(s);};
assert(Q4min(9)===2303&&4*ext(9,9)===648,"degree9");
assert(Q4min(10)===239&&out.every(r=>!r.joint.length),"degree10");
const h=[0,0,0,0,0,0,0,0,0,0,0,0];let hist=null;
for(let i=6;i<=11;i++)for(let j=i+1;j<=11;j++)for(let k=j+1;k<=11;k++){
 for(let a=0;a<=307;a++){
  const b=(18*138-307*k-(i-k)*a)/(j-k),c=307-a-b;
  if(![a,b,c].every(x=>x>=0&&Number.isInteger(x)))continue;
  if(i*(i-1)*a+j*(j-1)*b+k*(k-1)*c!==138*137)continue;
  hist=[[i,a],[j,b],[k,c]];
 }
}
assert(hist,"degree11 incidence positive control");
const v=[[0,0],[1,0],[0,1],[0,14],[0,15],[0,16],[16,15]],D=new Set();
const F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17;
for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){
 const [a,b]=v[i],[c,d]=v[j];
 D.add(a===c?17:F.find(s=>m(s*(a-c))===m(b-d)));
}
let cap=0;
for(const s of [...F,17])for(const t of F)cap=Math.max(cap,v.filter(([x,y])=>(s===17?x:m(y-s*x))===t).length);
assert(D.size===6&&cap===5,"seven-point cap5 control");
console.log(JSON.stringify({degree9:{fourMinimum:Q4min(9),fourUpper:4*ext(9,9)},degree10:out,
 degree11Control:{n:138,factors:0,Q:Q(11,138),noLineCurveCover:181,integerOccupancyHistogram:hist},
 sevenPointControl:{points:v,directions:[...D].sort((a,b)=>a-b),cap}}));
