"use strict";
const a = [
 {n:[445,378,336,301,278,254,229,190,159,119,58],d:[42,18,6,10,2,4,2,3,2,4],c:[20,22,28,13,22,19,37,13,15,10],total:[65,22,6]},
 {n:[444,374,326,295,272,239,213,178,142,107,53],d:[50,28,10,7,9,6,4,4,8,3],c:[20,15,16,16,24,20,23,13,0,6],total:[81,42,8]},
];
const assert=(x,m)=>{if(!x)throw Error(m)};
const times=[0.803,0.739];
const approx=[[1,.90120,.85620,.83907,.80907,.803,.78979,.78122,.76837,.75766,.72980],
 [1,.88192,.81336,.78765,.76837,.739,.71909,.70409,.68696,.64839,.62911]];
const weights=a.map(({n,d,c,total},i)=>{
 let S=1, R=n[0], count=0;
 const w=[];
 for(let j=0;j<d.length;j++){
  assert(R===n[j],"risk table mismatch");
  R-=c[j];
  // Execute one event at a time rather than using interval telescoping.
  for(let k=0;k<d[j];k++){
   if(j<5) w.push(S/R);
   S*=1-1/R;
   R--;count++;
  }
  assert(R>=n[j+1],"negative remainder censoring");R=n[j+1];
  assert(Math.abs(S-approx[i][j+1])<.0015,"not close to curve");
  if(j===4) assert(Math.abs(S-times[i])<.0005,"printed five-year value");
 }
 assert(total.reduce((x,y)=>x+y,0)-count===(i===0?0:2),"total mismatch");
 return w;
});
const m=[[50,22,6],[76,22,6],[65,7,6],[65,33,6],[65,7,6],[64,34,6]];
for(let i=0;i<m.length;i+=2){
 let cs=[];
 for(let b=0;b<2;b++){
  const k=m[i+b], w=weights[b];
  assert(k.every((n,j)=>n<=a[b].total[j]),"incompatible reported cause counts");
  assert(k.reduce((x,y)=>x+y,0)===w.length,"unclassified events");
  let start=0;
  cs.push(k.map(n=>{const t=w.slice(start,start+n).reduce((x,y)=>x+y,0);start+=n;return t}));
 }
 const delta=cs[1].map((x,j)=>100*(x-cs[0][j]));
 assert(Math.abs(delta.reduce((x,y)=>x+y,0)-6.40353)<.002,"total");
 console.log(delta.map(x=>x.toFixed(4)).join(", "));
}
