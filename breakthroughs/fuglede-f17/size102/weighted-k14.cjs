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
const q=F.map(a=>a?profile(2,a,17):[]);
const output=[];
for(const {T,size} of reps(4))for(const lam of [1,3]){
 const W=T.map(s=>iv[T.reduce((z,t)=>s===t?z:m(z*(s-t)),1)]),A=W.map(w=>m(w*lam)),X=F.flatMap(x=>F.map(y=>T.map(t=>m(y-t*x))));
 let n=0,cn=0,pos=0,valid=[];const Q=[];
 function recur(i){if(i<4){for(const v of q[A[i]]){Q[i]=v;recur(i+1);}return;}
  n++;if(m(Q.reduce((z,a)=>z+a.c[2],0)-18))return;cn++;
  const g=[];
  for(const x of X){const n=Q.reduce((z,a,j)=>z+a.Q[x[j]],0)-18;if(n<0||n%17||n>6*17)return;g.push(n/17);}
  require_(g.reduce((z,a)=>z+a,0)===102,"total");
  for(const s of P){const f=Array(17).fill(0);for(const x of F)for(const y of F)f[s===17?x:m(y-s*x)]+=g[17*x+y];
   const i=T.indexOf(s);require_(f.every((w,j)=>w===(i<0?6:Q[i].Q[j])),"reprojection");}
  pos++;valid.push({c:Q.map(z=>z.c),peak:Q.map(z=>z.peak)});
 }
 recur(0);output.push({T,size,lam,n,cn,pos,valid});
}
console.log(JSON.stringify({small:profile(1,1,17),square:q[1],nonsquare:q[3],output},null,2));
