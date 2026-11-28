"use strict";
const p=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(17),m=x=>(x%p+p)%p,iv=F.map(x=>x?F.find(y=>x*y%p===1):0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const b=t=>1<<t, mask=A=>A.reduce((a,t)=>a|b(t),0),values=z=>P.filter(t=>z&b(t));
const require_=(v,s)=>{if(!v)throw Error(s);};
function reps(L){
 const G=[P.map(t=>t===17?17:m(t+1)),P.map(t=>t===17?17:m(3*t)),P.map(t=>t===17?0:t===0?17:iv[t])],seen=new Uint8Array(1<<18),out=[];
 for(let s=0;s<seen.length;s++)if(pop[s]===L&&!seen[s]){
  const Q=[s];seen[s]=1;for(let i=0;i<Q.length;i++)for(const g of G){const v=mask(values(Q[i]).map(t=>g[t]));if(!seen[v]){Q.push(v);seen[v]=1;}}
  out.push({T:values(Math.min(...Q.filter(z=>z<(1<<17)))),size:Q.length});
 }
 return out;
}
function profile(d,a,cap){
 const c=[a,0],out=[];
 function re(j){if(j<=d){for(const v of F){c[j]=v;re(j+1);}return;}
  const R=F.map(x=>m(c.reduce((s,a)=>s*x+a,0))),total=R.reduce((s,a)=>s+a,0),extra=(102-total)/17,Z=mask(F.filter(x=>!R[x]));
  if(R.some(a=>a>cap)||!Number.isInteger(extra)||extra<0||extra>pop[Z])return;
  for(let S=Z;;S=(S-1)&Z){
   if(pop[S]===extra&&(!S||cap===17)){const Q=R.map((a,t)=>a+(S&b(t)?17:0));out.push({c:c.slice(),Q,q:Q.reduce((s,a)=>s+(a-6)**2,0),peak:Math.max(...Q)});}
   if(!S)break;
  }
 }
 re(2);return out;
}

function AGLreps(L){
 const done=new Uint8Array(1<<17),out=[];
 for(let s=0;s<done.length;s++)if(pop[s]===L&&!done[s]){
  const T=values(s),Q=new Set();
  for(let a=1;a<17;a++)for(let b=0;b<17;b++)Q.add(mask(T.map(t=>m(a*t+b))));
  for(const t of Q)done[t]=1;
  out.push({T,size:Q.size});
 }
 return out;
}
const C2=F.map(a=>a?profile(2,a,16):[]),C3=F.map(a=>a?profile(3,a,16):[]);
const output=[];
for(let degree=2;degree<=3;degree++)for(const {T,size} of (degree===3?reps(5):AGLreps(5)))for(const lam of (degree===3?[1]:[1,3])){
 const W=T.map(s=>iv[T.reduce((z,t)=>s===t?z:m(z*(s-t)),1)]),A=W.map(w=>m(w*lam)),X=F.flatMap(x=>F.map(y=>T.map(t=>m(y-t*x))));
 const V=A.map(a=>(degree===3?C3:C2)[a]);
 let n=0,cn=0,pos=0,obs=0,checked=0,valid=[],chosen3=0;const Q=[];
 // m=6,L=5, sum of exceptional profile values 24+17*w.
 function end(){
  n++;if(m(Q.reduce((z,a)=>z+a.c[degree],0)-24))return;cn++;
  const g=[];
  for(const x of X){const n=Q.reduce((z,a,j)=>z+a.Q[x[j]],0)-24;if(n<0||n%17||n>3*17)return;g.push(n/17);}
  require_(g.reduce((z,a)=>z+a,0)===102,"total");
  for(const s of P){const f=Array(17).fill(0);for(const x of F)for(const y of F)f[s===17?x:m(y-s*x)]+=g[17*x+y];
   const i=T.indexOf(s);require_(f.every((w,j)=>w===(i<0?6:Q[i].Q[j])),"reprojection");}
  pos++;if(g.every(v=>v<=1))obs++;
  const d=Array(4).fill(0);for(const x of g)d[x]++;
  valid.push({c:Q.map(z=>z.c),peak:Q.map(z=>z.peak),d});
 }
 function rec(V,i){if(i===5){end();return;}for(const a of V[i]){Q[i]=a;rec(V,i+1);}}
 if(degree===2){
  for(const r of F){const St=T.map((s,i)=>{const delta=m(r*s*s*iv[m(2*lam)]);return V[i].map(q=>{
   const [a,,c]=q.c;return {c:[a,m(2*a*delta),m(c+a*delta*delta)],Q:F.map(x=>q.Q[m(x+delta)]),peak:q.peak};
  });});rec(St,0);}
 }else{
  const groups=V.map((vs,i)=>F.map(r=>vs.filter(z=>m(z.c[2]*iv[W[i]])===r)));
  const G=groups.slice(0,3).map(G=>F.filter(r=>G[r].length));
  const weights=T.slice(3).map(s=>T.slice(0,3).map(t=>T.slice(0,3).reduce((a,u)=>u===t?a:m(a*(s-u)*iv[m(t-u)]),1)));
  for(const a of G[0])for(const b of G[1])for(const c of G[2]){
   const t=[a,b,c,...weights.map(w=>m(w[0]*a+w[1]*b+w[2]*c))];checked++;
   if(t.every((r,i)=>groups[i][r].length)){chosen3++;rec(t.map((r,i)=>groups[i][r]),0);}
  }
 }
 output.push({degree,T,size,lam,checked,chosen3,n,cn,pos,obs,valid});
}
console.log(JSON.stringify({phases:output.length,local2:C2.map(a=>a.length),local3:C3.map(a=>a.length),orbits:{quadratic:output.filter(q=>q.degree===2).length/2,cubic:output.filter(q=>q.degree===3).length},
 count:output.reduce((r,a)=>r+a.pos,0),boolean:output.reduce((r,a)=>r+a.obs,0),
 totals:output.reduce((z,a)=>[z[0]+a.n,z[1]+a.cn,z[2]+a.pos,z[3]+a.obs],[0,0,0,0]),
 branches:output.filter(x=>x.cn).map(({valid,...r})=>r),survivors:output.filter(x=>x.pos)},null,2));
