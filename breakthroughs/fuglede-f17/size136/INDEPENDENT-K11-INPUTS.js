"use strict";
// Independently reconstruct the size136 k11 input matrices and pointed arrays.
// node input.cjs mixed-profile-replay.json harmonic-exact-cover.json [k11-engine.cjs]
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17;
const rs=(p,k)=>m(p.reduce((a,b)=>m(a*k+b),0));
const verify=(t,s)=>{if(!t)throw Error(s);};
function input(I,A){
 const five=I.cubic5.flatMap(({S,sols})=>sols.map(q=>({SP6:S,coeff:q.map(([p,L])=>p.concat(L))})));
 const six=I.quartic.flatMap(({sols})=>sols.map(q=>q.map(([p,M])=>[p,M])));
 const Max={five:{},six:{}};
 const full=[];
 function gather(P,tag){
  const X=P.map(([p,L])=>F.map(t=>17-rs(p,t)-17*(L>>t&1)));
  const mx=Math.max(...X.flat()), C=Max[tag];C[mx]=(C[mx]??0)+1;
  if(tag!=="five"||mx!==17)return;
  const f=X.filter(v=>v.includes(17));
  verify(f.length===1&&f[0].filter(v=>v===17).length===1,"unique full profile");
  full.push({max:X.map(x=>Math.max(...x)).sort((a,b)=>a-b),q:f[0].reduce((s,t)=>s+(t-8)**2,0),g:f[0]});
 }
 for(const {sols} of I.cubic5)for(const q of sols)gather(q,"five");
 for(const q of six)gather(q,"six");
 verify(full.length===5&&five.length===26&&six.length===440,"complement census");
 const B=new Set(full.flatMap(({g})=>F.slice(1).flatMap(a=>F.map(b=>F.map(t=>g[m(a*t+b)]).join(",")))));
 const patterns=new Set();let caps=0,src=0;const ss={};
 for(const [S,sz] of A.Harmonic.orbits){
  const W=S.map(w=>[Math.floor(w/17),w%17]);
  const counts=P.map(s=>F.map(t=>W.filter(([x,y])=>(s===17?x:m(y-s*x))===t).length));
  if(counts.some(q=>Math.max(...q)>4))continue;caps++;
  for(const v of counts)for(const t of F)if(v[t]===4){
   src++;
   for(const s of F.slice(1))patterns.add(F.map(u=>v[m(t+s*u)]).join(""));
  }
 }
 for(const row of patterns){const q=[...row].reduce((a,b)=>a+Number(b)**2,0);ss[q]=(ss[q]??0)+1;}
 verify(caps===2&&src===6&&patterns.size===48&&B.size===1088,"marked polynomial inputs");
 const profiles2=[];
 for(const a of [1,3])for(const c of F){
  const X=F.map(t=>m(a*t*t+c)),Z=X.reduce((s,t,i)=>t===0?s|1<<i:s,0);
  for(let b=Z;;b=(b-1)&Z){
   const e=X.map((v,i)=>v+17*(b>>i&1));
   if(e.reduce((s,z)=>s+z,0)===136)profiles2.push({a,c,b,peak:Math.max(...e),q:e.reduce((s,t)=>s+(t-8)**2,0)});
   if(!b)break;
  }
 }
 verify(profiles2.every(r=>r.peak>=14&&r.q>=272),"quadratic minima with full lifts");
 const report={Max,full:full.map(({max,q})=>({max,q})),marked:{shapes:caps,lines:src,patterns:patterns.size,sqHistogram:ss},fullProfileOrbit:B.size,
   quadratic:{count:profiles2.length,minPeak:Math.min(...profiles2.map(x=>x.peak)),minQ:Math.min(...profiles2.map(x=>x.q)),liftMinQ:Math.min(...profiles2.filter(x=>x.b).map(x=>x.q))}};
 return {report,five,patterns:[...patterns]};
}
if(typeof profileInput!=="undefined")console.log(JSON.stringify(input(profileInput,harmonicInput).report));
else {
 const fs=require("fs"),load=f=>JSON.parse(fs.readFileSync(f,"utf8"));
 const a=input(load(process.argv[2]),load(process.argv[3]));
 if(process.argv[4]){
  const f=Function("five","markings","ids","wantFull","budget",fs.readFileSync(process.argv[4],"utf8"));
  a.report.orbits=[];for(let z=0;z<10;z++){
   const r=f(a.five,a.patterns,[z],0,25000000).out[0];
   verify(!r.zero&&!r.markerPass,"weighted ray survivor");
   a.report.orbits.push(r);
  }
 }
 console.log(JSON.stringify(a.report));
}
