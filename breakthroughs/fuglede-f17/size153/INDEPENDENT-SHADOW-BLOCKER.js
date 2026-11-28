"use strict";
// Integer profiles and exact reduced-plane moments in F_17.
const p=17,F=Array.from({length:p},(_,i)=>i),m=x=>(x%p+p)%p;
const assert=(ok,s)=>{if(!ok)throw Error(s);};
const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0);
const pow=(x,k)=>k===0?1:m(x*pow(x,k-1));
const pairs=F.flatMap(x=>F.map(y=>[x,y]));
const sum=a=>a.reduce((s,x)=>s+x,0);
function listProfiles(a,allow17) {
 const Q=[];
 for(const c of F){
  const q=F.map(x=>m(a*x*x+c)), zeros=F.filter(x=>q[x]===0);
  for(let l=0;l<(allow17?(1<<zeros.length):1);l++){
   const g=q.slice();zeros.forEach((x,i)=>{if(l>>i&1)g[x]=17;});
   if(sum(g)===153)Q.push({g,c,l,v:sum(g.map(x=>(x-9)**2))});
  }
 }
 return Q;
}
function shadows(allow17,cap){
 const G=F.map(a=>listProfiles(a,allow17));
 let congruent=0, varianceOK=0, projected=0;
 const byR=Object.fromEntries(F.slice(2).map(r=>[r,0])), all=[];
 for(const r of F.slice(2)) for(const L of F.slice(1)){
  const lead=[r*(1-r),r-1,-r,1].map(a=>m(a*L));
  const I=pairs.map(([x,y])=>[x,y,m(y-x),m(y-r*x)]);
  for(const a of G[lead[0]])for(const b of G[lead[1]])for(const c of G[lead[2]])for(const d of G[lead[3]]){
   const P=[a,b,c,d], C=P.map(x=>x.c);
   if(m(sum(C))!==m(27))continue;
   congruent++;
   if(sum(P.map(x=>x.v))===1224)varianceOK++;
   let good=true;
   const W=I.map(v=>{const h=sum(P.map(({g},i)=>g[v[i]]))-27;if(h%17||h<0||h>17*cap)good=false;return h/17;});
   if(!good)continue;
   const counts=Array.from({length:4},()=>Array(17).fill(0));
   I.forEach((v,i)=>v.forEach((t,j)=>{counts[j][t]+=W[i];}));
   if(!P.every(({g},j)=>g.every((x,t)=>x===counts[j][t])))continue;
   byR[r]++;projected++;
   all.push({r,L,C,lifts:P.map(x=>x.l),W});
  }
 }
 return {congruent,varianceOK,projected,byR,all};
}
const A=shadows(true,1),B=shadows(false,2);
assert(A.projected===24&&A.all.every(x=>x.lifts.every(y=>!y)),"Boolean types");
assert(B.projected===24&&B.all.every(x=>x.W.every(y=>y<=1)),"no-full weighted types");
// Independent GL orbit of centered Wang representative. Probe all 17^4
// matrices but keep only those whose induced inverse line directions match
// one of the normalized projective four-profile skeletons.
const Q=A.all.find(v=>v.r===2&&v.L===16&&v.C.every(c=>c===11));
assert(Q,"specified representative");
const E=new Set(A.all.map(v=>v.W.join("")));
const orbit=new Set(), support=pairs.filter((_,i)=>Q.W[i]===1);
for(const a of F)for(const b of F)for(const c of F)for(const d of F){
 if(!m(a*d-b*c))continue;
 let z=0;const L=[0,17,1,2];
 for(const t of L){
  const u=t===17?b:m(a+b*t),v=t===17?d:m(c+d*t);
  if(u===0)z|=1;if(v===0)z|=2;if(u===v)z|=4;
 }
 if(z!==7)continue;
 const P=Array(289).fill(0);
 for(const [x,y] of support)P[17*m(a*x+b*y)+m(c*x+d*y)]=1;
 orbit.add(P.join(""));
}
assert(orbit.size===E.size&&[...E].every(t=>orbit.has(t)),"inequivalent Wang candidate");
// Single exact blocker condition. Scale factor 1224 uses |A|=9*17.
const table=[];
for(let b=175;b<=180;b++){
 const up=Math.floor((307*132-23*18*b+b*(b+17))/42), min=Math.ceil(b/5);
 const need=42840-1224*(b-175);
 const largestNo5Full=4*(17-9)**2+5*(16-9)**2+(5-9)**2+7*9**2;
 assert(min>up||up*largestNo5Full<need,"blocking bound");
 table.push([b,min,up,need,up*largestNo5Full]);
}
const gap=4*5*17-(3*5+1)*(5-1);
assert(4*(180-39)**2<=17*17*gap&&17*17*gap<4*(181-39)**2,"BMS integer bound");
const powers=Array.from({length:10},(_,i)=>F.map((_,j)=>m(sum(F.map(x=>pow(x,i+j))))));
assert(powers.every((a,i)=>a.every((v,j)=>v===(i+j===16?16:0))),"population coefficient moment");
const slim=X=>{const {all,...stats}=X;return stats;};
console.log(JSON.stringify({boolean:slim(A),noFullWeighted:slim(B),centeredGLOrbit:orbit.size,blocker:table,powerMatrix:powers},null,2));
