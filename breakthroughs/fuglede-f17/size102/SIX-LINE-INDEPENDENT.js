"use strict";
// Independent size102 six-line gate: normalized triangles, exact critical pairs,
// and separate split-row MITM Boolean six-special reconstruction.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),M=x=>(x%17+17)%17;
const iv=F.map(x=>x?F.find(y=>x*y%17===1):0), bit=x=>1<<x;
const pc=new Uint8Array(1<<18);for(let j=1;j<pc.length;j++)pc[j]=pc[j>>1]+(j&1);
const mask=a=>a.reduce((v,x)=>v|bit(x),0),vals=(b,R=F)=>R.filter(x=>b&bit(x));
const sum=a=>a.reduce((x,y)=>x+y,0),sq=x=>x*x;
const assert=(x,s)=>{if(!x)throw Error(s);};
const choose=(a,k)=>!k?[[]]:a.flatMap((v,i)=>choose(a.slice(i+1),k-1).map(q=>[v,...q]));
const plane=F.flatMap(x=>F.map(y=>[x,y])), base=[[0,0],[1,0],[0,1]];
const slope=([x,y],[u,v])=>x===u?17:M((y-v)*iv[M(x-u)]);
function planarGate(k){
 const baseDir=[0,16,17], extras=P.filter(t=>!baseDir.includes(t));
 let palettes=0, nodes=0, terminal=0, witness=null;
 for(const add of choose(extras,k-3)){
  palettes++;
  const G=new Set(baseDir.concat(add));
  const pool=plane.filter(v=>base.every(z=>(z[0]!==v[0]||z[1]!==v[1])&&G.has(slope(v,z))));
  function go(S,i){
   nodes++;
   if(S.length===3){terminal++;if(!witness)witness=base.concat(S);return;}
   for(let j=i;j<pool.length;j++)if(S.every(z=>G.has(slope(pool[j],z))))go(S.concat([pool[j]]),j+1);
  }
  go([],0);
 }
 return {k,palettes,nodes,terminal,witness};
}
const planar=[4,5,6].map(planarGate);
assert(planar[0].terminal===0&&planar[1].terminal===0&&planar[2].terminal>0,"noncollinear control");
const AP=new Map();
for(const x of F)for(const h of F.slice(1)){
 const z=mask(Array.from({length:6},(_,j)=>M(x+h*j)));
 if(!AP.has(z))AP.set(z,new Set());
 AP.get(z).add(Math.min(h,17-h)); // step up to sign
}
assert(AP.size===136&&[...AP.values()].every(s=>s.size===1),"AP6 masks");
const reps6=[],orb6=new Set(),sixWith0=[];
for(let m=0;m<(1<<17);m++)if(pc[m]===6){
 if(m&1)sixWith0.push(m);
 if(!orb6.has(m)){
  const s=vals(m);reps6.push(s);
  for(const a of F.slice(1))for(const b of F)orb6.add(mask(s.map(x=>M(a*x+b))));
 }
}
const diffs=[],critical=[];let small=0,tested=0;
for(const a of reps6)for(const b of sixWith0){
 tested++;
 const T=vals(b);let d=0;
 for(const x of a)for(const t of T)d|=bit(M(x-t));
 if(pc[d]<11)small++;
 if(pc[d]===11){
  const x=AP.get(mask(a)),y=AP.get(b);
  assert(x&&y&&[...x].some(s=>y.has(s)),"critical pair without common step");
  critical.push({a,b:T,d:vals(d)});
 }
}
assert(orb6.size===12376&&reps6.length===49&&sixWith0.length===4368&&small===0&&critical.length===6,"size6 critical pairs");

function pgl(){
 const g=[P.map(t=>t===17?17:M(t+1)),P.map(t=>t===17?17:M(3*t)),P.map(t=>t===17?0:t===0?17:iv[t])];
 const done=new Uint8Array(1<<18),out=[];
 for(let b=0;b<done.length;b++)if(pc[b]===6&&!done[b]){
  const Q=[b];done[b]=1;
  for(let i=0;i<Q.length;i++)for(const a of g){const q=mask(vals(Q[i],P).map(x=>a[x]));if(!done[q]){done[q]=1;Q.push(q);}}
  out.push({S:vals(Math.min(...Q.filter(x=>x<1<<17))),size:Q.length});
 }
 assert(out.length===10&&sum(out.map(q=>q.size))===18564,"six-direction PGL");
 return out;
}
function catalog(deg){
 const table=F.map(()=>F.map(()=>[]));let least=Infinity;
 for(const a of F.slice(1))for(const b of deg===4?F:[0])for(const c of deg===2?[0]:F)for(const d of F){
  const g=F.map(t=>M(a*t**deg+b*t*t+c*t+d));
  if(sum(g)!==102||g.some(t=>t>15))continue;
  const q=sum(g.map(t=>sq(t-6)));least=Math.min(q,least);
  if(q<=442)table[a][b].push({g,c,d,q});
 }
 for(const row of table)for(const a of row)a.sort((x,y)=>x.q-y.q);
 return {table,least};
}
const c2=catalog(2),c3=catalog(3),c4=catalog(4);
assert([c2.least,c3.least,c4.least].join()==="272,204,136","variance floors");
const key=(q,a,b,c)=>((q*17+M(a))*17+M(b))*17+M(c);
function split(R,S,cb){
 const ms=R.map(a=>a[0]?.q??1e6),min=sum(ms);
 if(min>1122)return;
 const S0=[],H=new Map();
 function traverse(lo,hi,fn){
  const budget=1122-min+sum(ms.slice(lo,hi)), tail=[ms[hi-1]+(hi-2>=lo?ms[hi-2]:0),ms[hi-1],0];
  function go(i,q,a,b,c){
   if(i===hi){fn(q,a,b,c,S0);return;}
   for(const x of R[i]){
    if(q+x.q+tail[i-lo]>budget)break;
    S0.push(x);go(i+1,q+x.q,a+x.c,b+S[i]*x.c,c+x.d);S0.pop();
   }
  }
  go(lo,0,0,0,0);
 }
 traverse(0,3,(q,a,b,c,L)=>{
  const h=key(q,a,b,c);if(!H.has(h))H.set(h,[]);H.get(h).push(L.slice());
 });
 traverse(3,6,(q,a,b,c,R)=>{
  for(const L of H.get(key(1122-q,-a,-b,30-c))??[])cb(L.concat(R));
 });
}
function verify(S,N){
 const Q=[];
 for(const [x,y] of plane){
  const w=sum(N.map(({g},i)=>g[M(y-S[i]*x)]));
  if(w!==30&&w!==47)return null;
  if(w===47)Q.push([x,y]);
 }
 assert(Q.length===102,"mass");
 const rows=[];
 for(const s of P){
  const X=F.map(()=>[]);
  for(const [x,y] of Q){const [t,a]=s===17?[x,y]:[M(y-s*x),x];X[t].push(a);}
  const i=S.indexOf(s);
  assert(i<0?X.every(v=>v.length===6):X.every((v,t)=>v.length===N[i].g[t]),"line reprojection");
  if(i<0)rows.push({s,AP:X.flatMap((a,t)=>AP.has(mask(a))?[[t,a]]:[])});
 }
 return rows;
}
const phases=[];
for(const {S,size} of pgl())for(const L of [1,3,9,10]){
 const W=S.map(s=>iv[S.reduce((v,t)=>s===t?v:M(v*(s-t)),1)]),rows=[];
 const lead=W.map(w=>M(w*L));let matches=0;
 for(const a of F)for(const b of F)for(const c of F){
  const X=S.map((s,i)=>c4.table[lead[i]][M(W[i]*M(a+b*s+c*s*s))]);
  split(X,S,R=>{
   matches++;
   const G=verify(S,R);if(G)rows.push(G);
  });
 }
 if(rows.length)phases.push({S,size,L,matches,models:rows.map(G=>G.map(({s,AP})=>[s,AP.length])),control:rows.flat().find(t=>t.AP.length===5)??null});
}
assert(sum(phases.map(x=>x.models.length))===80,"model count");
const blocks=phases.flatMap(q=>q.models.flat());
const N=phases.find(x=>x.S.join()==="0,1,2,3,4,5");
assert(N.L===3&&N.models.length===4&&N.models.every(q=>q.at(-1)[0]===17&&q.at(-1)[1]===0),"marked consecutive stabilizer");
const allMax=Math.max(...blocks.map(a=>a[1]));
assert(allMax===5&&blocks.length===960&&N.control,"all regular chart bound and AP positive");
const reflected=N.control.AP.every(([,a])=>AP.has(mask(a.map(x=>M(5-3*x)))));
assert(reflected,"affine AP invariant sample");
const hist={};for(const [,v] of blocks)hist[v]=(hist[v]??0)+1;
assert(JSON.stringify(hist)===JSON.stringify({0:802,1:136,2:18,5:4}),"raw chart histogram");
console.log(JSON.stringify({planar,pairSearch:{reps:reps6.length,anchoredPartners:sixWith0.length,tests:tested,small,critical},APcount:AP.size,retained:phases,regularCharts:blocks.length,allMax,reflected,hist},null,2));
