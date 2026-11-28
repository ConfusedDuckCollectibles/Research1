"use strict";
// Full planar section test for spectral size 68.
const p=17,I=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(I),m=x=>(x%p+p)%p;
const B=x=>1<<x,U=(1<<p)-1,ux=b=>P.filter(x=>b&B(x)), mask=t=>t.reduce((q,x)=>q|B(x),0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const iv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
const assert=(x,s)=>{if(!x)throw Error(s);};
const permutations=[
 P.map(x=>x===I?I:m(x+1)),P.map(x=>x===I?I:m(x*3)),P.map(x=>x===I?0:x===0?I:iv[x])
];
const gauge=B(0)|B(1)|B(I);
function reps(k){
 const done=new Uint8Array(1<<18),out=[];
 for(let j=0;j<done.length;j++)if(!done[j]&&pop[j]===k){
  const Q=[j];done[j]=1;
  for(let i=0;i<Q.length;i++){
   const S=ux(Q[i]);for(const v of permutations){const n=mask(S.map(x=>v[x]));
     if(!done[n]){done[n]=1;Q.push(n);}}
  }
  const g=Q.filter(q=>(q&gauge)===gauge).sort((a,b)=>a-b)[0];
  assert(g,"projective triple normalization");
  out.push({g,k,rawCount:Q.length,compat:Q.includes(mask([0,3,4,5,6,9]))});
 }
 return out;
}
function gate(g,n,cap,t){
 const allow=F.filter(s=>!(g&B(s))),h=new Int8Array(n).fill(-1);h[0]=0;
 const deltas=t.map(a=>t.map(b=>m(a-b)));
 // Distinct x makes vertical automatically absent. Check all prior pairs.
 const A=F.map(d=>F.map(y=>mask(allow.map(s=>m(y+d*s)))));
 let nodes=0,complete=0,first;
 function dfs(filled){
  nodes++;
  if(filled===n){complete++;if(!first)first=Array.from(h);return;}
  let wh=-1,opts=0,best=18;
  for(let i=1;i<n;i++)if(h[i]<0){
   let a=U;
   for(let j=0;j<n&&a;j++)if(h[j]>=0)a&=A[deltas[i][j]][h[j]];
   if(!a)return;
   if(pop[a]<best){best=pop[a];opts=a;wh=i;}
  }
  const tape=new Uint8Array(p);
  for(let a=opts;a;a&=a-1){
   const y=31-Math.clz32(a&-a);let ok=true;
   tape.fill(0);
   for(let j=0;j<n;j++)if(h[j]>=0){
    const s=m((y-h[j])*iv[deltas[wh][j]]);
    if(++tape[s]===cap){ok=false;break;}
   }
   if(!ok)continue;
   h[wh]=y;dfs(filled+1);h[wh]=-1;
  }
 }
 dfs(1);return {g,n,cap,nodes,complete,first};
}


function domains(n){
 const seen=new Set(),out=[];
 for(let s=0;s<=U;s++)if(pop[s]===n&&!seen.has(s)){
  const t=F.filter(x=>s&B(x)),orb=new Set();
  for(let a=1;a<p;a++)for(let b=0;b<p;b++)orb.add(mask(t.map(x=>m(a*x+b))));
  orb.forEach(z=>seen.add(z));out.push({t,sz:orb.size});
 }
 return out;
}
let out=[];
for(let [k,n,c] of [[14,5,4],[14,6,4],[10,11,4],[9,11,4],[8,11,4],[11,10,4],[10,10,4],[9,10,4],[12,9,4],[11,9,4],[10,9,4],[13,8,4],[12,8,4],[11,8,4],[14,7,4],[13,7,4],[12,7,4],[13,7,3],[12,8,3],[11,9,3],[10,10,3],[9,11,3]]){
 const rep=reps(k),dom=domains(n), rows=rep.flatMap(a=>dom.map(d=>({...a,...gate(a.g,n,c,d.t),...d})));
 assert(dom.reduce((r,a)=>r+a.sz,0)===F.filter(z=>z<n).reduce((r,j)=>r*(p-j)/(j+1),1),"domain coverage");
 out.push({k,n,c,reps:rep.length,domains:dom.length,nodes:rows.reduce((r,a)=>r+a.nodes,0),
 total:rows.reduce((r,a)=>r+a.complete,0),alive:rows.filter(a=>a.complete)});
}

const S=[[0,0],[0,2],[2,0],[2,2],[1,1]],can=(A)=>{
 for(const [x,y] of A)for(const [a,b] of A)for(const [c,d] of A){
  const r=m((a-x)*iv[2]),s=m((b-y)*iv[2]),u=m((c-x)*iv[2]),v=m((d-y)*iv[2]);
  if(!m(r*v-s*u))continue;
  if(S.every(([h,l])=>A.some(([P,Q])=>P===m(x+r*h+u*l)&&Q===m(y+s*h+v*l))))return true;
 }
 return false;
};
if(out[0].total!==2||out[1].total||out[0].alive.some(r=>r.complete!==1||!can(r.t.map((x,i)=>[x,r.first[i]]))))throw Error("five-point shapes");
console.log(JSON.stringify({stats:out.map(({k,n,c,reps,domains,nodes,total,alive})=>[n,18-k,c,reps,domains,nodes,total,alive.length]),five:out[0].alive}));
