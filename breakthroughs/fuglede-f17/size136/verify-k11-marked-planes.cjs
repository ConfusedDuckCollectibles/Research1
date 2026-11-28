"use strict";
// Input: the twelve exact representatives from the prior harmonic 17-point atlas.
const F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17,P=[...F,17];
const inv=F.map(x=>F.find(y=>x*y%17===1));
const req=(ok,s)=>{if(!ok)throw Error(s);};
const orbit=t=>Math.min(...F.slice(1).flatMap(a=>F.map(b=>t.reduce((s,x)=>s|1<<m(a*x+b),0))));
function contents(S,d){
 const T=F.map(()=>[]);for(const [x,y] of S)T[d===17?x:m(y-d*x)].push(d===17?y:x);return T;
}
const m17=new Map(),m16=new Map(),source=[];
req(R.length===12,"twelve full harmonic types");
let cap4full=0,oneWithMarks=0,cap4deletions=0;
for(const [i,r] of R.entries()){
 const t=r.points.map(x=>[Math.floor(x/17),x%17]);
 req(t.length===17&&new Set(r.points).size===17,"full section");
 const pk=Math.max(...P.flatMap(d=>contents(t,d).map(x=>x.length)));
 req(pk===r.peak,"peak");
 req(JSON.stringify(P.filter(d=>contents(t,d).every(x=>x.length===1)))===JSON.stringify([0,1,2,17]),"harmonic missing");
 if(pk<=4)cap4full++;
 for(const size of [17,16]){
  for(let j=0;j<(size===17?1:17);j++){
   const S=size===17?t:t.filter((_,z)=>z!==j);
   if(P.some(d=>contents(S,d).some(x=>x.length>4)))continue;
   if(size===16)cap4deletions++;
   let nr=0;
   for(const d of P){
    const C=contents(S,d);
    for(const h of F)if(C[h].length===4){
     nr++;
     const o=orbit(C[h]),list=size===17?m17:m16;
     for(const a of F.slice(1)){
      const pat=F.map(x=>C[m(a*x+h)].length).join("");
      if(!list.has(pat))list.set(pat,new Set());
      list.get(pat).add(o);
     }
     if(size===17)source.push({i,d,h,mask:o,offsets:C[h],native:F.map(x=>C[m(x+h)].length)});
    }
   }
   if(size===17&&nr)oneWithMarks++;
  }
 }
}
req(oneWithMarks===1&&source.length===6&&m17.size===48,"full marked universe");
const list=m=>[...m].sort(([a],[b])=>a.localeCompare(b)).map(([p,v])=>({p,marks:[...v].sort((a,b)=>a-b)}));
return {cap4full,cap4deletions,source,mark17:list(m17),mark16:list(m16)};

