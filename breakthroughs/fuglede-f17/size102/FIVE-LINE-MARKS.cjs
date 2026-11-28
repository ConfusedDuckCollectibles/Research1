"use strict";
const fs=require("node:fs");
const old=fs.readFileSync(process.argv[2]||"RICH13-RECIPROCITY-INDEPENDENT.js","utf8");
const iLast=old.lastIndexOf("console.log(");
if(iLast<0)throw Error("prior fixed-point script expected");
const {Q,groups,atlas}=new Function(old.slice(0,iLast)+"return {Q,groups,atlas};")();
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),mod=x=>(x%17+17)%17,inv=F.map(x=>F.find(y=>mod(x*y)===1)??0);
const mask=X=>X.reduce((s,t)=>s|1<<t,0),pop=x=>x.toString(2).replaceAll("0","").length;
const val=b=>F.filter(x=>b&(1<<x)),U=(1<<17)-1;
const ok=(x,s)=>{if(!x)throw Error(s);};
function canon(X){let out=1<<17;for(const a of F.slice(1))for(const b of F)out=Math.min(out,mask(X.map(x=>mod(a*x+b))));return out;}
const A=[],seen=new Uint8Array(1<<17),normal=new Int32Array(1<<17);
for(let b=0;b<=U;b++)if(pop(b)===6&&!seen[b]){
 const X=val(b);A.push({b,X});
 for(const d of F.slice(1))for(const c of F){const w=mask(X.map(x=>mod(d*x+c)));normal[w]=b;seen[w]=1;}
}
ok(A.length===49,"AGL mask count");
const profile=new Map();let ec=0,nodes=0,cells=0;
for(const {b,X:S} of A){
 const fit=F.map(d=>F.map(y=>mask(S.map(s=>mod(y+d*s))))),possible=[];
 for(const {b:d,X} of A){
  const h=Array(6).fill(-1);h[0]=0;
  let pc=0;
  function go(i){
   nodes++;
   if(i===6){
    const D=new Set();
    for(let j=0;j<6;j++)for(let k=0;k<j;k++)D.add(mod((h[j]-h[k])*inv[mod(X[j]-X[k])]));
    if(D.size===6)pc++;
    return;
   }
   let j0=-1,V=0,sc=18;
   for(let j=1;j<6;j++)if(h[j]<0){
    let W=U;
    for(let k=0;k<6;k++)if(h[k]>=0)W&=fit[mod(X[j]-X[k])][h[k]];
    if(!W)return;
    const q=pop(W);if(q<sc){sc=q;V=W;j0=j;}
   }
   for(const y of val(V)){h[j0]=y;go(i+1);h[j0]=-1;}
  }
  go(1);
  if(pc){possible.push(d);ec+=pc;cells++;}
 }
 profile.set(b,new Set(possible));
}
ok(ec===619&&cells===383,"six-point atlas counts");
// Marked uniform family in the old exact K12 grids, now imposing one common 6-slope set for all 17 rows.
const lines=(T,k)=>P.flatMap(s=>F.flatMap(t=>{
 const w=([x,y])=>s===17?x:mod(y-s*x),B=T.filter(x=>w(x)===t);
 return B.length===k?[{s,t,w,B}]:[];
}));
const common=Q.map(M=>P.filter(s=>!M.T.includes(s)).flatMap(s=>{
 const D=F.map(t=>F.filter(j=>s===17?M.grid[17*t+j]==="1":M.grid[17*j+mod(s*j+t)]==="1"));
 ok(D.every(x=>x.length===6),"regular six row");
 const C=D.map(x=>normal[mask(x)]),world=[...profile].filter(([,B])=>C.every(x=>B.has(x))).map(([p])=>p);
 return world.length?[{s,world}]:[];
}));
const survivors=[];
for(let k=0;k<12;k++){
 const candidates=groups[k];
 for(const h of candidates)if(lines(h.pts,5).some(z=>common[k].some(t=>t.s===z.s)))throw Error("marked five-line match");
 const clean=candidates.filter(h=>!lines(h.pts,5).length);
 if(clean.length){
  ok(k>=4&&k<8&&clean.length===10,"post-five GroupB");
  const rich=Q[k].rich;ok(rich.length===1&&rich[0].marks.every(m=>m===8191),"B rich marking");
  const m=Q[k].T.indexOf(rich[0].s);
  const C=[...new Set(clean.map(x=>x.word[m]))].sort((a,b)=>a-b);
  ok(!C.includes(8191)&&clean.every(x=>x.directions===12),"B reciprocal contradiction when both cap-four");
  survivors.push({k,count:clean.length,rich:rich[0],drivingDomains:C});
 }else ok(k<4||k>=8,"expected GroupB models");
}
function word(H,t){
 const v=F.map(i=>H.filter(h=>mod(h-t)===i).length);
 return F.slice(1).map(a=>F.map(i=>v[mod(a*i)]).join("")).sort()[0];
}
const marked={},cap={};
let all10=0;
for(const C of atlas[0].alive)for(const {h} of C.forms){
 const pts=C.A.map((a,i)=>[a,h[i]]);all10++;
 for(const {s,t,w,B} of lines(pts,5)){
  const l=canon(B.map(([x,y])=>s===17?y:x)),z=word(pts.map(w),t);
  marked[l]??={};marked[l][z]=(marked[l][z]??0)+1;
  ok(F.every(x=>z[x]===z[mod(-x)]),"radial not even");
 }
 if(lines(pts,5).length===0)throw Error("ten-direction cap-four shape");
}
ok(all10===10&&atlas.every(X=>X.missingSizes.every(k=>[6,8].includes(k))),"direction labels");
console.log(JSON.stringify({sixAtlas:{orbits:A.length,nodes,cells,shapes:ec},markedRegular:common,
 groupCounts:groups.map(q=>q.length),survivors,all10,marked},null,2));
