
"use strict";
const F=[...Array(17).keys()],m=t=>(t%17+17)%17,I=F.map(t=>F.find(x=>t*x%17===1)??0);
const Q=F.flatMap(x=>F.map(y=>[x,y]));
const id=([x,y])=>17*x+y,iv=(t)=>I[m(t)],sq=F.map(t=>F.filter(x=>x*x%17===t));
const val=(c,x)=>c.reduceRight((s,t)=>m(s*x+t),0);
const dirs=Q.map(([x,y])=>x?y*I[x]%17:17),dtab=Q.map(([x,y])=>Q.map(([a,b])=>id([m(x-a),m(y-b)])));

// Independent exact equality case for this small field: translate each
// four-set to contain 0, and verify all ordered pair difference masks.
const aps=[], bits=(L)=>L.reduce((s,x)=>s|1<<x,0), common=[];
for(let d=1;d<=8;d++)for(const t of F)aps.push([bits([0,1,2,3].map(k=>m(t+d*k))),d]);
const steps=new Map();
for(const [key,d] of aps){
 const r=steps.get(key)??new Set();r.add(d);steps.set(key,r);
 if(r.size!==1)throw Error("AP step uniqueness");
}
const fs=[];
for(let i=1;i<17;i++)for(let j=i+1;j<17;j++)for(let k=j+1;k<17;k++)fs.push([0,i,j,k]);
let apPairs=0;
for(const A of fs)for(const B of fs){
 const D=bits(A.flatMap(x=>B.map(y=>m(x-y))));
 let n=0;for(let v=D;v;v&=v-1)n++;
 if(n<7)throw Error("Cauchy--Davenport");
 if(n===7){
  apPairs++;
  const aa=steps.get(bits(A)),bb=steps.get(bits(B));
  if(!aa||!bb||![...aa].some(x=>bb.has(x)))throw Error("Vosper equality");
 }
}

function shell(anchors){
 const ab=anchors.map(id),marks=new Map();
 for(const A of ab)for(const B of ab)if(A!==B){
  const [x,y]=Q[dtab[A][B]],s=dirs[dtab[A][B]];
  if(!x)continue;const k=iv(x*x);
  if(marks.has(s)&&marks.get(s)!==k)throw Error("anchor");
  marks.set(s,k);
 }
 const T=[...marks.keys()],
 weights=F.map(s=>T.map((t,i)=>T.reduce((u,z,j)=>i===j?u:m(u*(s-z)*iv(t-z)),1))),
 A=F.map(s=>weights[s].reduce((z,v,i)=>m(z+v*marks.get(T[i])),0)),
 lead=F.map(s=>T.reduce((z,t)=>m(z*(s-t)),1));
 const cutoff=(anchors[1][0]===0?3:4)-T.length,p=[],data={anchors,k:T.length,forms:0,positive:0,nodes:0,max:3,example:null};
 function one(){
  data.forms++;
  const H=F.map(s=>m(A[s]+lead[s]*val(p,s)));
  const good=new Uint8Array(Q.length);for(let t=1;t<17;t++)good[t]=1;
  for(const t of F)if(H[t])for(const x of sq[I[H[t]]])good[id([x,x*t%17])]=1;
  const common=Q.map(id).filter(v=>!ab.includes(v)&&ab.every(u=>good[dtab[v][u]]));
  function walk(L,s){
   data.nodes++;data.max=Math.max(data.max,L.length);
   if(L.length>=6){
    data.positive++;
    if(!data.example)data.example={H,A:L.map(i=>Q[i])};
    return;
   }
   for(let i=s;i<common.length;i++){
    const v=common[i];
    if(!L.every(u=>good[dtab[v][u]]))continue;
    const D=L.map(u=>dirs[dtab[v][u]]);
    if(new Set(D).size<D.length)continue;
    walk([...L,v],i+1);
   }
  }
  walk(ab,0);
 }
 function dfs(i){
  if(i===cutoff){one();return;}
  for(const v of F){p[i]=v;dfs(i+1);}
 }
 dfs(0);return data;
}
const result=[shell([[0,0],[0,1],[1,0]]),...F.slice(2).map(x=>shell([[0,0],[1,0],[x,1]]))];
console.log(JSON.stringify({normalizedFourSets:fs.length,apPairs,result}));
