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

const lower={quadratic:[1,3].flatMap(a=>profile(2,a,17)).map(x=>x.q),cubic:profile(3,1,17).map(x=>x.q),quartic:[1,3,9,10].flatMap(a=>profile(4,a,17)).map(x=>x.q)};
require_(Math.min(...lower.quadratic)===272&&Math.min(...lower.cubic)===204&&Math.min(...lower.quartic)===136,"variance minima");
const C=F.map(a=>a?profile(4,a,15).filter(q=>q.q<=442):[]);
const F17m=F.map(a=>F.map(b=>m(a*b))),F17a=F.map(a=>F.map(b=>m(a+b)));
const vals=(t,piv)=>piv.map(i=>piv.reduce((z,j)=>j===i?z:m(z*(t.s-t.T[j])*iv[m(t.T[i]-t.T[j])]),1));
const output=[];
for(const {T,size} of reps(6))for(const lam of [1,3,9,10]){
 const W=T.map(s=>iv[T.reduce((z,t)=>s===t?z:m(z*(s-t)),1)]),A=W.map(w=>m(w*lam)),X=F.flatMap(x=>F.map(y=>T.map(t=>m(y-t*x))));
 const groups=A.map((a,i)=>F.map(u=>{
  const z=F.map(()=>[]),wi=iv[W[i]];
  for(const r of C[a])if(m(r.c[2]*wi)===u)z[m(r.c[3]*wi)].push({...r,e:r.q/34});
  const entries=z.flatMap((o,h)=>o.length?[{h,o,min:Math.min(...o.map(v=>v.e))}]:[]).sort((a,b)=>a.min-b.min);
  return {z:z.map(o=>({o,min:o.length?Math.min(...o.map(v=>v.e)):100})),entries,min:entries.length?entries[0].min:100};
 }));
 const quad=T.slice(3).map(s=>vals({s,T},[0,1,2]));
 const W4=new Map();for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let tail=[i,j],piv=T.map((_,x)=>x).filter(x=>x!==i&&x!==j);
  W4.set(i*6+j,{tail,piv,E:tail.map(k=>vals({s:T[k],T},piv))});}
 let qcuts=0,prefix=0,linear=0,ints=0,varsum=0,c0sum=0,positive=0;const chosen=[],opts=[],good=[];
 for(const a of F)for(const b of F)for(const c of F){
  const q=[a,b,c,...quad.map(w=>m(w[0]*a+w[1]*b+w[2]*c))];
  const Q=q.map((r,i)=>groups[i][r]),originalMin=Q.reduce((z,a)=>z+a.min,0);if(originalMin>33)continue;qcuts++;
  const order=T.map((_,i)=>i).sort((a,b)=>Q[a].entries.length-Q[b].entries.length);
  const left=order.slice(4).sort((a,b)=>a-b),{piv,tail,E}=W4.get(left[0]*6+left[1]);
  function pick(j,en,h0,h1){
   prefix++;
   if(j<4){
    const i=piv[j];
    for(const q of Q[i].entries){
     if(en+q.min-Q[i].min>33)break;
     opts[i]=q.o;
     pick(j+1,en+q.min-Q[i].min,F17a[h0][F17m[E[0][j]][q.h]],F17a[h1][F17m[E[1][j]][q.h]]);
    }
    return;
   }
   const G=Q[tail[0]].z[h0],H=Q[tail[1]].z[h1];
   if(en+G.min+H.min-Q[tail[0]].min-Q[tail[1]].min>33)return;
   linear++;
   opts[tail[0]]=G.o;opts[tail[1]]=H.o;
   const min=opts.map(o=>Math.min(...o.map(x=>x.e))),pmin=Array(7).fill(0);
   for(let i=5;i>=0;i--)pmin[i]=pmin[i+1]+min[i];if(pmin[0]>33)throw Error("min");
   function fin(i,e,s){
    if(i<6){for(const o of opts[i])if(e+o.e+pmin[i+1]<=33){chosen[i]=o;fin(i+1,e+o.e,s+o.c[4]);}return;}
    ints++;if(e!==33)return;varsum++;
    if(m(s-30))return;c0sum++;
    const g=[];
    for(const f of X){const n=chosen.reduce((z,r,i)=>z+r.Q[f[i]],0)-30;if(n!==0&&n!==17)return;g.push(n/17);}
    require_(g.reduce((z,a)=>z+a,0)===102,"total");
    for(const t of P){const f=Array(17).fill(0);for(const x of F)for(const y of F)f[t===17?x:m(y-t*x)]+=g[17*x+y];
     const i=T.indexOf(t);require_(f.every((w,j)=>w===(i<0?6:chosen[i].Q[j])),"reprojection");}
    positive++;good.push({c:chosen.map(v=>v.c),peak:chosen.map(v=>v.peak),grid:g.join("")});
   }
   fin(0,0,0);
  }
  pick(0,originalMin,0,0);
 }
 output.push({T,size,lam,qcuts,prefix,linear,ints,varsum,c0sum,positive,good});
}
const high=output.find(x=>x.T.join(",")==="0,3,4,5,6,9"&&x.lam===10);
const tris=new Set(),gaps=new Set();let gapChecks=0;
function can(x){let B=Infinity;for(let a=1;a<17;a++)for(let b=0;b<17;b++)B=Math.min(B,x.reduce((r,u)=>r|1<<m(a*u+b),0));return B;}
require_(high&&high.positive===16&&output.filter(x=>x.T===high.T&&x.positive).length===1,"harmonic peak");
for(const r of high.good){
 const t=high.T.filter((s,i)=>r.peak[i]===14);
 require_(t.length===3&&r.peak.filter(x=>x===13).length===3,"peak array");
 tris.add(t.join(","));
 for(let s of t)for(let v of F){
  const y=F.filter(x=>r.grid[17*x+m(s*x+v)]==="0");if(y.length===3){gapChecks++;gaps.add(can(y));}
 }
}
const mark={tris:Array.from(tris).sort(),gapChecks,gaps:Array.from(gaps)};
require_(mark.tris.length===8&&gapChecks===96&&mark.gaps.join(",")==="11","harmonic triples/gaps");
console.log(JSON.stringify({mark,models:output.reduce((s,r)=>s+r.positive,0),output:output.map(({good,...r})=>({...r,good:good.map(({grid,...a})=>a)}))},null,2));
