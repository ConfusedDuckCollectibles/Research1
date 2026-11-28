
"use strict";
const p=17, F=Array.from({length:p},(_,i)=>i), P=F.concat(p);
const m=x=>(x%p+p)%p, inv=F.map(x=>x?F.find(y=>x*y%p===1):0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const bc=x=>pop[x], bit=x=>1<<x, mk=A=>A.reduce((r,x)=>r|bit(x),0), un=r=>P.filter(x=>r&bit(x));
const nonempty=[131135,131191,131287,131303,131431,131387];
function req(z,s){if(!z)throw Error(s);}
function catalogue(d){
 const out=F.map(()=>[]), hist={};
 let n=0,minVariance=Infinity;
 const coeff=Array(d+1).fill(0);
 for(let a=1;a<p;a++){
  coeff[d]=a;
  function pass(j){
   if(j>=0){for(let b=0;b<p;b++){coeff[j]=b;pass(j-1);}return;}
   let S=0,q=0;const h=[];
   for(const x of F){
    let y=0;for(let k=d;k>=0;k--)y=(y*x+coeff[k])%p;
    if(y>12)return;
    S+=y;q+=(y-4)**2;h.push(y);
   }
   if(S!==68)return;
   n++; minVariance=Math.min(minVariance,q); hist[q]=(hist[q]||0)+1;
   out[a].push({c:coeff.slice(),h,q,top:Math.max(...h)});
  }
  pass(d-2);
 }
 return {out,hist,n,minVariance:Number.isFinite(minVariance)?minVariance:null,counts:out.map(z=>z.length)};
}
const C=[null,...F.slice(1,6).map(catalogue)];
const required=[0,0,0,56,560];
req(C.slice(1).every((a,i)=>a.n===required[i]),"local count");
req(C.slice(4).every(t=>t.out.every(l=>l.every(a=>a.q%34===0))),"integer variance units");

function alph(T){return T.map(s=>inv[T.reduce((a,t)=>t===s?a:m(a*(s-t)),1)]);}
const polyeval=(poly,s)=>poly.reduceRight((v,a)=>m(v*s+a),0);
function interp(T,Y){
 const C=Array(T.length).fill(0);
 T.forEach((s,i)=>{
  let f=[1],a=Y[i];
  T.forEach(t=>{if(t!==s){
   a=m(a*inv[m(s-t)]);const g=Array(f.length+1).fill(0);
   for(let j=0;j<f.length;j++){g[j]=m(g[j]-t*f[j]);g[j+1]=m(g[j+1]+f[j]);}f=g;
  }});
  f.forEach((v,j)=>C[j]=m(C[j]+a*v));
 });
 return C;
}
function checkCase(mask){
 const missing=un(mask);
 const tail=mark(missing);
 const {T,X}=tail,W=alph(T);
 const rows=W.map(a=>C[5].out[a].filter(q=>q.q<=272));
 const refs=rows.map(r=>r.filter(z=>z.q===102));
 const byC3=rows.map(r=>F.map(c=>r.filter(z=>z.c[3]===c)));
 const ac=Array(7);
 const stats={mask,T,firstMinPairs:0,quad:0,possibleLocal:0,nodes:0,exactVariance:0,c2:0,firstVariance:null};
 const sPow=T.map(s=>[1,s,m(s*s),m(s*s*s),m(s*s*s*s)]);
 function dfs(S,k,val){
  stats.nodes++;
  if(k===S.length){
   if(val!==26)return;
   stats.exactVariance++;
   if(!stats.firstVariance)stats.firstVariance=ac.map(z=>z.c);
   if([0,1,2].some(e=>m(ac.reduce((v,a,t)=>v+a.c[2]*sPow[t][e],0))))return;
   stats.c2++;
   return;
  }
  const {idx:r,opt}=S[k];
  for(const z of opt){
   const vv=val+z.q/34;
   if(vv+3*(S.length-k-1)>26)continue;
   ac[r]=z;
   dfs(S,k+1,vv);
  }
 }
 for(let i=0;i<6;i++)for(let j=i+1;j<7;j++)for(const u of refs[i])for(const v of refs[j]){
  stats.firstMinPairs++;
  const h=Array.from({length:7},(_,z)=>z).find(z=>z!==i&&z!==j);
  const S=[T[i],T[j],T[h]];
  const ax=m(u.c[3]*inv[W[i]]),by=m(v.c[3]*inv[W[j]]);
  for(const c of F){
   stats.quad++;
   const q=interp(S,[ax,by,c]);
   const opt=[];
   for(let z=0;z<7;z++)if(z!==i&&z!==j){
    const c3=m(W[z]*polyeval(q,T[z]));
    const arr=byC3[z][c3].filter(w=>z>j||w.q>102);
    if(!arr.length)break;
    opt.push({idx:z,opt:arr});
   }
   if(opt.length!==5)continue;
   stats.possibleLocal++;
   ac[i]=u;ac[j]=v;
   opt.sort((a,b)=>a.opt.length-b.opt.length||a.idx-b.idx);
   dfs(opt,0,6);
  }
 }
 return stats;
}
function mark(T){
 const X=P.find(x=>!T.includes(x));
 req(X!==p,"each incoming mask uses infinity");
 return {T:T.map(s=>s===p?0:inv[m(s-X)]).sort((a,b)=>a-b),X};
}

function allOrbits(){
 // Direct exhaustive PGL images: an invertible matrix [a b;c d]
 // is scaled uniquely so its first nonzero entry equals 1.
 const acts=[];
 for(const a of F)for(const b of F)for(const c of F)for(const d of F){
  if((a||b||c||d)!==1||m(a*d-b*c)===0)continue;
  acts.push(P.map(s=>s===p?(c?m(a*inv[c]):p):m(c*s+d)?m((a*s+b)*inv[m(c*s+d)]):p));
 }
 req(acts.length===4896,"full PGL group");
 const seen=new Uint8Array(1<<18),out=[];
 for(let j=0;j<seen.length;j++){
  if(seen[j]||bc(j)!==7)continue;
  const T=un(j),Q=new Set(acts.map(a=>mk(T.map(s=>a[s]))));
  Q.forEach(k=>seen[k]=1);
  const preferred=nonempty.filter(k=>Q.has(k));
  req(preferred.length<=1,"rich mask orbit distinct");
  const mask=preferred[0]??Math.min(...Array.from(Q).filter(k=>k&bit(p)));
  out.push({mask,orbitSize:Q.size,rich:preferred.length===1});
 }
 req(out.reduce((z,a)=>z+a.orbitSize,0)===31824&&out.filter(a=>a.rich).length===6,"full seven-mask orbit coverage");
 return out;
}
const stats=allOrbits().map(({mask,...M})=>({...M,...checkCase(mask)}));
const rich=nonempty.map(k=>stats.find(a=>a.mask===k));
req(rich.map(a=>a.exactVariance).join(",")==="62,71,77,64,43,87","rich input control");

const tame=stats.map(({firstVariance,...r})=>r);
req(tame.length===10&&tame.reduce((z,a)=>z+a.exactVariance,0)===618&&tame.every(r=>!r.c2),"ten-mask C2 gate");
const positive=stats.find(r=>r.mask===131135);
// Independently evaluate its whole integer variance and the homogeneous C3/C2 sums.
const tab=positive.firstVariance.map(c=>F.map(t=>polyeval(c,t)));
const q=tab.map(r=>r.reduce((v,t)=>v+(t-4)**2,0));
const moments=(d,n)=>Array.from({length:n},(_,e)=>m(positive.firstVariance.reduce((v,c,j)=>v+c[d]*positive.T[j]**e,0)));
req(q.reduce((v,t)=>v+t,0)===884&&moments(3,4).every(x=>!x)&&moments(2,3).some(x=>x),"positive prefix witness");
globalThis.result={catalogue:C.slice(1).map(({out,...c})=>c),stats:tame,positiveControl:{
 mask:positive.mask,T:positive.T,coeffsAscending:positive.firstVariance,variance:q,C3:moments(3,4),C2:moments(2,3)}};


console.log(JSON.stringify(globalThis.result,null,2));
