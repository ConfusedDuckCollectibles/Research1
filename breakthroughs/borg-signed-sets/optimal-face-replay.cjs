'use strict';
const asser=(b,m)=>{if(!b) throw Error(m)};
const supp=['125','135','235','146','246','346'].map(s=>Array.from(s,c=>+c-1));
let F=[];
for(const S of supp) for(let a=0;a<27;a++) F.push(S.map((i,j)=>3*i+Math.floor(a/3**j)%3));
const t=Array(18).fill(76n);t[0]=1n;t[12]=-3n;
const total=t.reduce((a,b)=>a+b,0n);
const X=F.map(U=>F.map(V=>U.reduce((s,a)=>s+(V.includes(a)?t[a]:0n),0n)));
const diag=X.map((r,i)=>r[i]);
const sizes=t.map((_,a)=>F.filter(U=>U.includes(a)).length);
const d=X.reduce((s,r,i)=>s+r.filter((v,j)=>!F[i].some(a=>F[j].includes(a))&&v===0n).length,0);
asser(sizes.every(x=>x===27)&&d===15390,'sizes or disjointness');
asser(X.every((r,i)=>r.reduce((a,b)=>a+b,0n)===27n*diag[i]),'moment lift');
const tau=diag.reduce((a,b)=>a+b,0n);
const sep=diag[0]+diag[27]-diag[54];
asser(tau===27n*total&&sep===-1n,'value or separator');
const combos=t.map((_,a)=>Number(F[0].includes(a))+Number(F[27].includes(a))-Number(F[54].includes(a)));
asser(combos.every(v=>v>=0),'star separation');
const A=F.map(U=>t.map((_,i)=>Number(U.includes(i))));
const reduced=[], basis=[];
for (const r0 of A) {
  let r=r0.slice();
  for(const [i,q] of reduced){const a=r[i];r=r.map((x,j)=>(x-a*q[j]+10100)%101);}
  const i=r.findIndex(x=>x!==0); if(i<0) continue;
  let z=1;while((z*r[i])%101!==1)z++;
  reduced.push([i,r.map(x=>x*z%101)]);basis.push(r0);
}
const orth=[[1,1,1,-1,-2,0],[0,0,0,1,0,-1]];
asser(basis.length===16&&A.every(r=>orth.every(c=>r.reduce((s,a,i)=>s+a*c[Math.floor(i/3)],0)===0)),'rank 16');
let G=basis.map(r=>basis.map(s=>t.reduce((z,x,i)=>z+BigInt(r[i]*s[i])*x,0n)));
let prev=1n;const pivots=[];
for(let i=0;i<G.length;i++){const b=G[i][i];asser(b>0n,'positive pivot');pivots.push(b.toString());for(let j=i+1;j<G.length;j++)for(let k=i+1;k<G.length;k++){const x=G[j][k]*b-G[j][i]*G[i][k];asser(x%prev===0n,'exact division');G[j][k]=x/prev;}prev=b;}
console.log(JSON.stringify({faces:F.length,maxStar:sizes[0],orderedDisjoint:d,rank:basis.length,trace:tau.toString(),weight:total.toString(),separator:sep.toString(),lastLeadingPrincipalMinor:pivots.at(-1)},null,2));
