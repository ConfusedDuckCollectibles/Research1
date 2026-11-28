
"use strict";
const QQ=[[1,2,15,16,23,27,29,33,35,38,48,50,56,58,62,66,70,74,75,83,86,90,95,101,103,111,112,116,120,122,123,129,144,147,148,149,157,158,159,162,177,183,184,186,190,194,195,203,205,211,216,220,223,231,232,236,240,244,248,250,256,258,268,271,273,277,279,283],[2,7,10,15,17,18,20,32,35,39,47,48,51,56,57,66,68,72,73,81,89,93,98,99,104,106,109,114,119,123,128,131,139,141,146,147,159,160,165,167,170,175,178,183,192,197,200,202,207,208,213,217,221,225,233,234,238,240,249,250,258,259,267,271,272,274,286,288],[5,6,11,12,23,25,27,29,38,42,43,45,59,60,62,66,74,77,79,83,91,93,96,101,105,111,113,116,123,127,129,133,138,144,147,151,155,159,162,168,173,177,179,183,190,193,195,201,205,210,213,215,223,227,229,232,240,244,246,247,261,263,264,268,277,279,281,283]], F=Array.from({length:17},(_,i)=>i),N=F.slice(1),m=x=>(x%17+17)%17,un=i=>[Math.floor(i/17),i%17],K=(a,b)=>17*a+b;
const ok=(x,s)=>{if(!x)throw Error(s)};
const sig=g=>g.join(',');
function phases(q){
 const profiles=Array.from({length:18},(_,d)=>{
  const g=new Uint8Array(17);
  for(const n of q){const [x,y]=un(n);g[d===17?x:m(y-d*x)]++;}
  return g;
 });
 const ax=Array.from({length:18},(_,d)=>d).filter(d=>Math.max(...profiles[d])>=10),[s,t]=ax;
 ok(ax.length===2 && Math.max(...profiles.flatMap(x=>[...x]))===10,"exact high directions");
 const g=profiles[s];
 const aff=(x,a,b)=>m(a*x+b);
 const gauges=d=>N.flatMap(a=>F.filter(b=>F.every(x=>g[aff(x,a,b)]===profiles[d][x])).map(b=>[a,b]));
 const a=gauges(s),b=gauges(t),L=new Map();
 ok(sig(a.map(sig))==="1,0,16,0"&&b.length===2,"full one-dimensional stabilizer");
 for(const [j,k] of a)for(const [l,n] of b)for(let z=0;z<2;z++){
  const Q=q.map(un).map(([x,y])=>{
   const u=aff(s===17?x:y-s*x,j,k),v=aff(t===17?x:y-t*x,l,n);
   return z?K(v,u):K(u,v);
  }).sort((a,b)=>a-b);L.set(sig(Q),Q);
 }
 ok(L.size===2,"two normalized phase signs");
 const gg=[...L.values()], flip=(q,d)=>sig(q.map(un).map(([x,y])=>d===0?K(m(-x),y):K(x,m(-y))).sort((a,b)=>a-b));
 ok([0,1].every(d=>flip(gg[0],d)===sig(gg[1])),"a single sign flips phase");
 return {labels:ax,levels:g.filter(x=>x===10).length,gauges:b,L:gg};
}
const q0=QQ.map(phases);
ok(sig(QQ[1].map(un).map(([x,y])=>K(m(4*x+2*y),m(15*x+13*y))).sort((a,b)=>a-b))===sig(QQ[2]),"transport 37 to 41");
const u20= (1n<<68n)-1n,all=u20|(u20<<68n)|(u20<<136n),bit=Array.from({length:204},(_,i)=>1n<<BigInt(i));
function gen(T){let map=new Int16Array(289).fill(-1);for(let i=0;i<68;i++)map[T[i]]=i;return map;}
function incBuild(A,B,C,rule,anchor,br,cr){
 const tests=[], per=Array.from({length:204},()=>[]),max=Array.from({length:3},()=>0n);
 for(let t=0;t<68;t++){
  const [x,y]=un(A[t]);
  for(let z=0;z<17;z++){
   const [u,v]=rule(x,y,z),b=br[u],c=cr[v];if(b<0||c<0)continue;
   const i=t,j=68+b,k=136+c;
   const w=bit[i]|bit[j]|bit[k];const idx=tests.length;
   tests.push({pts:[x,y,z],w});
   per[i].push(idx);per[j].push(idx);per[k].push(idx);max[0]|=bit[i];max[1]|=bit[j];max[2]|=bit[k];
  }
 }
 return {tests,per,mask:(max[0]|max[1]|max[2]),groups:max};
}
const normal=F.flatMap(a=>F.map(b=>[1,a,b])).concat(F.map(c=>[0,1,c]),[[0,0,1]]);
function peak(X){
 let best=0;
 for(const [a,b,c] of normal){
  const line=F.map(()=>0);
  for(const [x,y,z] of X)best=Math.max(best,++line[m(a*x+b*y+c*z)]);
 }
 return best;
}
function cover(J,calc){
 const {tests,per}=J,pick=[];let covers=0,nodes=0;
 function rec(used){
  nodes++;
  if(used===all){covers++;calc(pick.map(k=>tests[k].pts));return;}
  let use=null;
  // Last-to-first edge order, choose minimum remaining degree; scans do not assume degree-one closure.
  for(let i=203;i>=0;i--)if(!(used&bit[i])){
   const good=per[i].filter(j=>!(tests[j].w&used));
   if(!good.length)return;
   if(!use||good.length<use.length)use=good;
  }
  for(const j of use){pick.push(j);rec(used|tests[j].w);pick.pop();}
 }
 rec(0n);return {covers,nodes};
}
const results=q0.slice(0,2).map(({L,labels,levels,gauges})=>{
 const six=[];
 for(const A of L)for(const B of L)for(const C of L){
  const j=incBuild(A,B,C,(x,y,z)=>[K(x,z),K(y,z)],0,gen(B),gen(C));
  const sol=cover(j,()=>{});ok(!sol.covers,"six-cycle witness");
  six.push({nodes:sol.nodes,unsupported:j.per.filter(x=>!x.length).length});
 }
 const A=L[0],r=gen(A);let supported=0,covers=0,nodes=0;const peaks={},offsets=[];
 for(const d of F)for(const a of N)for(const b of N)for(const c of N){
  // Necessary fast rejection without conditional first-edge count.
  let aok=true;
  for(const u of A){
   const [x,y]=un(u);if(!F.some(z=>r[K(y,z)]>=0&&r[K(z,m(a*x+b*y+c*z+d))]>=0)){aok=false;break;}
  }
  if(!aok)continue;
  const J=incBuild(A,A,A,(x,y,z)=>[K(y,z),K(z,m(a*x+b*y+c*z+d))],0,r,r);
  if(J.mask!==all)continue;
  supported++;
  const res=cover(J,Z=>{const h=peak(Z);peaks[h]=(peaks[h]??0)+1;ok(h>11,"long component survived");});
  if(res.covers)offsets.push(...Array(res.covers).fill(d));
  covers+=res.covers;nodes+=res.nodes;
 }
 return {labels,levels,gauges,six,path:{choices:16**3*17,supported,covers,nodes,peaks,nonzeroOffsetCovers:offsets.filter(x=>x).length}};
});
console.log(JSON.stringify(results,null,2));
