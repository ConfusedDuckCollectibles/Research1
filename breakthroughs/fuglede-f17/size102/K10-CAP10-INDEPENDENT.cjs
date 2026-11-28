
"use strict";
// Usage: node K10-CAP10-INDEPENDENT.cjs [orbit-index]. All arithmetic is exact.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>{const a=x%17;return a<0?a+17:a;};
const iv=F.map(i=>F.find(x=>m(x*i)===1)??0),arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const pop=new Uint8Array(1<<18);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);
const mask=A=>A.reduce((v,t)=>v|1<<t,0),vals=(b,V=F)=>V.filter(x=>b&(1<<x)),sum=a=>a.reduce((x,y)=>x+y,0);
const CK=(b,s)=>{if(!b)throw Error(s);};
const Pw=F.map(x=>arr(6,i=>m(x**i)));
function profs(D){
 const R=arr(17,()=>[]);let least=1e9,ct=0;
 for(let lead=1;lead<17;lead++){
  const c=Array(6).fill(0);c[D]=lead;
  function rec(j){
   if(j===D-1){
    const g=Pw.map(a=>m(a.reduce((s,x,i)=>s+x*c[i],0)));
    if(g.some(x=>x>10)||sum(g)!==102)return;
    const q=sum(g.map(x=>(x-6)**2));CK(q%34===0,"q units");
    R[lead].push({c:c.slice(),g,q:q/34});ct++;least=Math.min(least,q/34);return;
   }
   for(const k of F){c[j]=k;rec(j+1);}
  }
  rec(0);
 }
 return {R,least,ct};
}
const W=S=>S.map(s=>iv[S.reduce((a,t)=>s===t?a:m(a*(s-t)),1)]);
function allMasks8(){
 const g=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:iv[x])],seen=new Uint8Array(1<<18),out=[];
 for(let b=0;b<seen.length;b++)if(pop[b]===8&&!seen[b]){
  const Q=[b];seen[b]=1;
  for(let i=0;i<Q.length;i++)for(const f of g){const z=mask(vals(Q[i],P).map(x=>f[x]));if(!seen[z]){seen[z]=1;Q.push(z);}}
  out.push({S:vals(Math.min(...Q.filter(x=>x<1<<17))),size:Q.length});
 }
 CK(sum(out.map(x=>x.size))===43758,"PGL8 coverage");
 return out;
}
const masks=allMasks8();
function roots(S){
 const src=mask(S),G=[];
 for(const a of F)for(const b of F)for(const c of F)for(const d of F){
  if((a||b||c||d)!==1||m(a*d-b*c)===0)continue;
  const q=P.map(s=>s===17?(c?m(a*iv[c]):17):m(c*s+d)?m((a*s+b)*iv[m(c*s+d)]):17);
  if(mask(S.map(t=>q[t]))===src)G.push(q);
 }
 const seen=new Set(),out=[];
 for(const s of P)if(!seen.has(s)){
  const B=[...new Set(G.map(g=>g[s]))].sort((a,b)=>a-b);
  B.forEach(t=>seen.add(t));out.push({r:s,ro:B});
 }
 return {G:G.length,out};
}
const tab3=profs(3),tab4=profs(4),tab5=profs(5);
CK([tab3.ct,tab4.ct,tab5.ct].join()==="0,28,224","local profiles");
const pc0=P.map(x=>Array.from({length:6},(_,d)=>m(x**d)));
function originalShift(z,u,deg){
 const c=z.c;
 const bin=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1],[1,5,10,10,5,1]];
 return {q:z.q,g:F.map(t=>z.g[m(t+u)]),c:Array.from({length:6},(_,d)=>m(c.slice(d).reduce((s,a,j)=>s+a*bin[d+j][d]*pc0[u][j],0)))};
}
const shiftCache=arr(6,()=>arr(17,()=>arr(17,()=>null)));
function getShift(deg,a,u){
 const R=shiftCache[deg][a];
 if(!R[u])R[u]=(deg===3?tab3:deg===4?tab4:tab5).R[a].map(z=>originalShift(z,u,deg));
 return R[u];
}
function makeLayer(X,num,source) {
 const D=arr(17,()=>null),V=[];
 for(const r of X){
  const u=source(r);let b=D[u];
  if(!b){b=D[u]={at:u,q:100,list:[]};V.push(b);}
  b.list.push(r);if(b.q>r.q)b.q=r.q;
 }
 V.sort((a,b)=>a.q-b.q);
 return {D,V,q:V[0]?.q??100};
}
function profileBins(S,A,B,d) {
 const W0=W(S),H=[];
 const floor=d===5?3:4,lim=40-(S.length-1)*floor;
 for(let i=0;i<S.length;i++){
  const a=m(A[i]*W0[i]),b=m(B[i]*W0[i]),ivw=iv[W0[i]];
  let opts=[];
  if(a)opts=getShift(d,a,m(b*iv[m(d*a)])).filter(z=>z.q<=lim);
  else if(d===5&&b)for(const u of F)opts.push(...getShift(4,b,u).filter(z=>z.q<=lim));
  else if(d===5&&!b)for(const l of F.slice(1))for(const u of F)opts.push(...getShift(3,l,u).filter(z=>z.q<=lim));
  // Quartic callers only use top-nonzero.
  const data=makeLayer(opts,0,z=>m(z.c[3]*ivw));
  H.push(data);
 }
 return H;
}
function joinIndependent(S){
 const W0=W(S),powers=S.map(t=>[1,t,m(t*t),m(t*t*t)]);
 const H={quarticGauges:0,quinticGauges:0,quinticCubicMatches:0,modular4:0,modular5:0};
 function pointkey(a,neg=0){
  let key=0;
  for(let i=0;i<a.length;i++)key=key*17+m((neg?-a[i]:a[i])+(neg&&a.length===6&&i===5?8:0));
  return key;
 }
 function enumerate(sets,start,r,done){
  const T=Array(r).fill(0),C=Array(4);
  function dfs(n){
   if(n===4){done(T,C);return;}
   for(const x of sets[start+n]){
    C[n]=x.orig;
    for(let i=0;i<r;i++)T[i]+=x.z[i];
    dfs(n+1);
    for(let i=0;i<r;i++)T[i]-=x.z[i];
   }
  }
  dfs(0);
 }
 function lower(B,tag){
  const D=B.map(({list},i)=>list.map(x=>({orig:x,z:[x.c[2],m(x.c[2]*S[i]),m(x.c[2]*powers[i][2]),x.c[1],m(x.c[1]*S[i]),x.c[0]]})));
  const L=new Map();
  enumerate(D,0,6,(v,X)=>{const k=pointkey(v);L.set(k,(L.get(k)??0)+1);});
  enumerate(D,4,6,(u,Y)=>{H[tag]+=L.get(pointkey(u,1))??0;});
 }
 function top(C){
  const D=C.map(({V},i)=>V.map(x=>({orig:x,z:powers[i].map(t=>m(t*W0[i]*x.at))})));
  const L=new Map();
  enumerate(D,0,4,(v,X)=>{
   const k=pointkey(v);if(L.has(k))throw Error("four c3 coefficients inject");
   L.set(k,X.slice());
  });
  enumerate(D,4,4,(u,Y)=>{
   const X=L.get(pointkey(u,1));if(!X)return;
   H.quinticCubicMatches++;lower(X.concat(Y),"modular5");
  });
 }
 const root=roots(S);
 for(const {r} of root.out)for(const f of F){
  const A=S.map(t=>r===17?1:m(t-r)),q=S.filter((_,i)=>A[i]).slice(0,2);
  const B=S.map(t=>m(f*(t-q[0])*(t-q[1]))),bins=profileBins(S,A,B,5);H.quinticGauges++;
  if(bins.some(z=>!z.V.length))continue;
  top(bins);
 }
 for(const a of F)for(const b of F)for(const c of F){
  if(![1,3,9,10].includes(a||b||c))continue;
  const A=S.map(t=>m(a+b*t+c*t*t));if(A.some((v,i)=>!v||!tab4.R[m(v*W0[i])].length))continue;
  for(const d of F)for(const e of F){
   H.quarticGauges++;
   const B=S.map(t=>m((t-S[0])*(t-S[1])*(d+e*t)));
   const J=profileBins(S,A,B,4);if(J.some(z=>z.V.length!==1))throw Error("quartic c3 fixed");
   lower(J.map(z=>z.V[0]),"modular4");
  }
 }
 return {S,...H};
}
CK([...tab4.R.flat(),...tab5.R.flat()].every(z=>z.q<=5),"all cap10 centered rows q <=5; inherited cutoff vacuous");

const i=process.argv[2]===undefined?null:Number(process.argv[2]);
CK(i===null||(Number.isInteger(i)&&i>=0&&i<masks.length),"orbit index");
for(let j=0;j<masks.length;j++)if(i===null||i===j)console.log(JSON.stringify({j,...joinIndependent(masks[j].S)}));

