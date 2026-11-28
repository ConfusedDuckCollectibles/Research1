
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
    if(y>9)return;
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

function check(mask){
 const T=mark(un(mask)).T, W=alph(T);
 const Q=Array(7),out={quintic:[0,0,0,0],quartic:[0,0,0,0],grids:[]};
 const trans=(P,c)=>{const a=P.c.slice(),d=a.length-1;
  const ch=(n,j)=>{let r=1;for(let i=1;i<=j;i++)r=r*(n+1-i)/i;return r;};
  const b=a.map((_,k)=>m(a.reduce((r,v,j)=>j<k?r:r+v*ch(j,k)*polyeval(F.map(x=>x===j-k?1:0),c),0)));
  return {c:b,h:F.map(t=>P.h[m(t+c)]),q:P.q};
 };
 const allTab=C[4].out.map(D=>F.map(s=>D.map(P=>trans(P,s))));
 if(allTab.some(A=>A.some(D=>D.some(P=>F.some(t=>polyeval(P.c,t)!==P.h[t])))))throw Error('translation');
 function leaf(S){
  S[0]++;
  const V=Q.reduce((r,a)=>r+a.q,0);
  if(![884,918,952].includes(V))return;
  S[1]++;
  for(let j=1;j<=5;j++)for(let n=0;n<=j;n++)if(m(Q.reduce((a,b,i)=>a+(b.c[j]??0)*polyeval(F.map(t=>t===n?1:0),T[i]),0)))return;
  S[2]++;
  if(m(Q.reduce((r,a)=>r+a.c[0],0)-24))return;
  S[3]++;
  const Z=F.flatMap(x=>F.map(y=>(Q.reduce((a,r,i)=>a+r.h[m(y-T[i]*x)],0)-24)/17));
  if(Z.some(x=>!Number.isInteger(x)||x<0||x>4)||Z.reduce((a,b)=>a+b,0)!==68)return;
  out.grids.push({V,C:Q.map(r=>r.c),hist:Z.reduce((h,x)=>(h[x]=(h[x]??0)+1,h),{})});
 }
 function dfs(D,S,i=0){
  if(i===7){leaf(S);return;}
  for(const u of D[i]){Q[i]=u;dfs(D,S,i+1);}
 }
 dfs(W.map(a=>C[5].out[a]),out.quintic);
 for(const a of F)for(const b of F){
  const L=T.map((s,i)=>m((a+b*s)*W[i]));
  if(L.some(t=>!t||!C[4].out[t].length))continue;
  for(const h of F){
   const D=L.map((l,i)=>{
    const c3=m(W[i]*h*(b?1:T[i]*T[i]));
    const t=m(c3*inv[m(4*l)]);
    return allTab[l][t];
   });
   dfs(D,out.quartic);
  }
 }
 return {mask,T,...out};
}
const Z=allOrbits().map(a=>check(a.mask));
if(C.slice(1,4).some(a=>a.n))throw Error('low profile degree');
if(Z.length!==10||Z.some(r=>r.quintic[2]||r.quartic[2]||r.grids.length))throw Error('weighted K11 survivor');
console.log(JSON.stringify({catalog:C.slice(1).map(({n,hist})=>({n,hist})),Z}));
