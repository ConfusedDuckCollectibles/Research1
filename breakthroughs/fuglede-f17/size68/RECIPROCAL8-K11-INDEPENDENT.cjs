"use strict";
// Exact independent F17 replay. Uses anchor evaluations and Radon-grid,
// not a coefficient-scan catalogue or the author's homogeneous-gate checker.
const p=17,F=Array.from({length:17},(_,i)=>i),L=F.concat(17),mod=x=>(x%17+17)%17;
const check=(b,s)=>{if(!b)throw Error(s)};
const inv=F.map(x=>x?F.find(y=>x*y%17===1):0);
const P=F.map(x=>Array.from({length:17},(_,j)=>{let t=1;for(let i=0;i<j;i++)t=t*x%17;return t;}));
const dot=(a,b)=>mod(a.reduce((z,x,i)=>z+x*b[i],0));
const arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const zero=n=>Array(n).fill(0);
function inverse(A){
 let n=A.length,B=A.map((r,i)=>r.concat(arr(n,j=>+(i===j))));
 for(let j=0;j<n;j++){
  let a=B.findIndex((r,i)=>i>=j&&r[j]);check(a>=0,"Vandermonde inverse");
  [B[j],B[a]]=[B[a],B[j]];let z=inv[B[j][j]];B[j]=B[j].map(t=>mod(t*z));
  for(let i=0;i<n;i++)if(i!==j){let v=B[i][j];B[i]=B[i].map((t,k)=>mod(t-v*B[j][k]));}
 }return B.map(r=>r.slice(n));
}
function choose(n,k){
 const out=[],a=[];function walk(i){if(a.length===k){out.push(a.slice());return}
  for(let j=i;j<=n-k+a.length;j++){a.push(j);walk(j+1);a.pop();}}walk(0);return out;
}
function cat(d){
 const I=inverse(F.slice(0,d+1).map(x=>P[x].slice(0,d+1))), top=I[d],center=I[d-1];
 const pivot=center.findIndex(x=>x!==0),t=zero(d+1),catalog=[];
 function rec(j){
  if(j===d+1){
   t[pivot]=0;t[pivot]=mod(-dot(t,center)*inv[center[pivot]]);
   if(t[pivot]>9)return;let a=dot(t,top);if(a===0)return;
   const c=I.map(r=>dot(t,r));check(c[d-1]===0&&c[d]===a,"centering");
   const v=F.map(x=>dot(P[x].slice(0,d+1),c));
   if(v.some(x=>x>9)||v.reduce((s,x)=>s+x,0)!==68)return;
   const q=v.reduce((s,x)=>s+(x-4)**2,0);
   catalog.push({c,v,q,a});return;
  }
  if(j===pivot){rec(j+1);return}
  for(let u=0;u<=9;u++){t[j]=u;rec(j+1);}
 }
 rec(0);
 check(new Set(catalog.map(x=>x.c.toString())).size===catalog.length,"duplicate catalogue");
 return catalog;
}
const C=arr(5,i=>cat(i+1));
const catalog=C.map(D=>({n:D.length,lead:arr(16,i=>D.filter(x=>x.a===i+1).length),variance:D.reduce((a,x)=>(a[x.q]=(a[x.q]??0)+1,a),{})}));
check(JSON.stringify(catalog.map(x=>x.n))==="[0,0,0,12,64]","degree catalog");
check(catalog[4].lead.every(x=>x===4),"4 quintics for each lead");
const Q4=F.map(a=>C[3].filter(x=>x.a===a)),Q5=F.map(a=>C[4].filter(x=>x.a===a));
// Cross-ratio canonization: projectively map each ordered triple in the subset to 0,1,infty.
const e=L.map(x=>x===17?[1,0]:[x,1]),det=(a,b)=>mod(e[a][0]*e[b][1]-e[a][1]*e[b][0]);
const actions=new Array(18**3),key=(a,b,c)=>a*18**2+b*18+c;
for(let a of L)for(let b of L)for(let c of L)if(a!==b&&a!==c&&b!==c){
 const u=det(b,c),v=det(b,a);
 actions[key(a,b,c)]=Uint32Array.from(L,t=>{
  let d=mod(det(t,c)*v),i=d?mod(det(t,a)*u*inv[d]):17;return 1<<i;
 });
}
function canon(S){
 let best=1<<18;
 for(let a of S)for(let b of S)if(a!==b)for(let c of S)if(a!==c&&b!==c){
  const R=actions[key(a,b,c)];let z=0;
  for(let x of S)z|=R[x];
  if(z<best)best=z;
 }
 return best;
}
const orbits=new Map();
for(let S of choose(18,7)){let m=canon(S);orbits.set(m,(orbits.get(m)??0)+1);}
check(orbits.size===10&&Array.from(orbits.values()).reduce((s,n)=>s+n,0)===31824,"orbit closure");
const oldMasks=[131247,131167,131135,131191,131183,131287,131303,131431,131387,131471];
const oldCanonical=oldMasks.map(m=>canon(L.filter(x=>m&(1<<x))));
check(new Set(oldCanonical).size===10&&oldCanonical.every(m=>orbits.has(m)),"native orbit index match");
function chart(mask){
 const B=L.filter(x=>mask&(1<<x)),r=F.find(x=>!B.includes(x));
 const T=B.map(x=>x===17?0:inv[mod(x-r)]).sort((a,b)=>a-b);
 const W=T.map(x=>inv[T.reduce((a,j)=>j===x?a:mod(a*(x-j)),1)]);
 const idx=F.map(x=>F.map(y=>T.map(t=>mod(y-t*x))));
 const transcript={mask,oldMask:oldMasks[oldCanonical.indexOf(mask)],size:orbits.get(mask),T,W,
   quintic:[0,0,0],quartic:[0,0,0],quarticAffineChoices:0};
 const state=new Array(7);
 function join(D,counts,d,i=0){
  if(i<7){for(let h of D[i]){state[i]=h;join(D,counts,d,i+1);}return}
  counts[0]++;
  const variance=state.reduce((z,x)=>z+x.q,0);
  if(variance!==884&&variance!==918&&variance!==952)return;
  counts[1]++;
  const base=state.reduce((z,x)=>z+x.v[0],0),pp=F.slice(0,d+1);
  // A varying bivariate polynomial of degree <=d in each variable cannot be
  // constant on this (d+1)^2 Cartesian grid; no weighted coefficient test is used here.
  for(let x of pp)for(let y of pp)
   if((state.reduce((n,h,j)=>n+h.v[idx[x][y][j]],0)-base)%17!==0)return;
  counts[2]++;
 }
 // Leading common quintic numerator dilated to one; center all via affine translations.
 join(W.map(a=>Q5[a]),transcript.quintic,5);
 for(let a of F)for(let b of F){
  const a4=T.map((x,i)=>mod(W[i]*(a+b*x)));
  if(a4.some(x=>!Q4[x].length))continue;
  transcript.quarticAffineChoices++;
  for(let c of F){
   // Independent translation gauge: two selected exception levels have c3=0.
   const shift=T.map((x,i)=>mod(c*W[i]*(x-T[0])*(x-T[1])*inv[mod(4*a4[i])]));
   join(a4.map((x,i)=>Q4[x].map(h=>({q:h.q,v:F.map(t=>h.v[(t+shift[i])%17])}))),transcript.quartic,4);
  }
 }
 return transcript;
}
const cases=Array.from(orbits.keys()).sort((a,b)=>a-b).map(chart);
check(cases.every(x=>x.quintic[0]===16384&&x.quintic[1]===3712&&x.quintic[2]===0&&x.quartic[2]===0),"nonempty/census");
check(JSON.stringify(cases.map(x=>x.quartic[1]).sort((a,b)=>a-b))==="[0,0,0,0,0,0,544,544,544,2176]","quartic variance census");
const models=[{"i":14,"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}];
const horizontal=models.map(({i,Q})=>{
 check(Q.length===68&&new Set(Q).size===68,"literal Q sites");
 const by=Q.map(n=>[Math.floor(n/17),n%17]),profiles=L.map(t=>{
  const out=zero(17);for(let [x,y] of by)out[t===17?y:mod(x+t*y)]++;return out;
 });
 const at=d=>profiles.map(H=>mod(H.reduce((n,x,j)=>n+x*P[j][d],0)));
 for(let d=0;d<=9;d++)check(at(d).every(x=>x===0),"low horizontal degree");
 const h=at(10),Ib=inverse(F.slice(0,11).map(x=>P[x].slice(0,11))),coeff=Ib.map(r=>dot(r,h.slice(0,11)));
 check(F.every(x=>h[x]===dot(coeff,P[x].slice(0,11)))&&h[17]===coeff[10]&&coeff[10]!==0,"degree-ten horizontal interpolation");
 const roots=L.filter(x=>h[x]===0);check(roots.length===10,"horizontal ten roots");
 return {i,degreeTen:coeff,roots};
});
const weightControls=arr(3,duplicates=>{
 const raw=new Uint8Array(289);
 for(let x of F)for(let a=0;a<=3;a++)raw[17*x+mod(x*x+a)]++;
 for(let j=0;j<duplicates;j++){raw[j]++;raw[276-j]--;}
 check(raw.reduce((a,b)=>a+b,0)===68,"synthetic mass");
 const direct=L.map(s=>{
  const u=zero(17);
  for(let x of F)for(let y of F)u[s===17?x:mod(y-s*x)]+=raw[17*x+y];
  return u;
 });
 const Q=direct.reduce((v,a)=>a.reduce((y,z)=>y+(z-4)**2,v),0);
 const energy=raw.reduce((a,b)=>a+b*b,0);
 check(Q===17*energy-272&&Q===884+34*duplicates,"synthetic variance");
 for(let x of F)for(let y of F){
  const r=direct.reduce((a,H,s)=>a+H[s===17?x:mod(y-s*x)],0);
  check(r===68+17*raw[17*x+y],"synthetic integer Radon");
 }
 return {duplicates,Q,energy,max:Math.max(...direct.flat()),uniform:direct.filter(a=>a.every(t=>t===4)).length};
});
console.log(JSON.stringify({catalog,cases,horizontal,weightControls},null,2));
