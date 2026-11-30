"use strict";
const near=(x,pct)=>Math.abs(100*(1-x)-pct)<.05000000001;
// Enumerate all ordered exit labels (event vs censor) allowing in-interval ties.
// Collapsed tied event labels have identical product. No risk re-entry.
function bits(n,k){
 const xs=[];
 function f(t,s,e,m){
 if(t===k){xs.push([s,e,m]);return;}
 f(t+1,s,e,m);f(t+1,s*(n-t-1)/(n-t),e+1,m+(2**t));
 }f(0,1,0,0);return xs;
}
function encode(m0,d,m1){return m0+(m1*2**d);}
function km(n,a,b,p,q){
 const first=bits(n,n-a).filter(x=>near(x[0],p)),later=bits(a,a-b);
 const supports=new Map();let matches=0;
 for(const [s0,e0,m0] of first) for(const [s1,e1,m1] of later) if(near(s0*s1,q)){
  matches++;
  const key=e0+","+e1;
  if(!supports.has(key))supports.set(key,{e0,e1,risk12:100*(1-s0),risk24:100*(1-s0*s1),mask:encode(m0,n-a,m1)});
 }
 return {matches,supports:[...supports.values()].sort((x,y)=>x.e0-y.e0||x.e1-y.e1)};
}
const curve={
 device:km(22,13,8,27.8,27.8),
 controlFDA:km(34,22,5,33.1,55.3),
 controlIfPaper24:km(34,22,5,33.1,55.5),
 controlIfAbstract24:km(34,22,5,33.1,33.1),
};
if(curve.device.supports.some(x=>x.e1!==0)||!curve.controlFDA.matches)throw Error("timeline");
function interaction(a,b) {
 const se=x=>Math.log(x[2]/x[1])/3.92;
 const p=Math.log(a[0]/b[0]),s=Math.hypot(se(a),se(b));
 return {ratio:Math.exp(p),CI:[Math.exp(p-1.96*s),Math.exp(p+1.96*s)]};
}
// Exact closed-form bounds from extreme censor/event order (continuous risk interval).
function analyt(n,r,pLo,pHi){
 return [Math.ceil(r*pLo/(1-pLo)),Math.floor(n*pHi)];
}
const oracle={
 deviceE0:analyt(22,13,.2775,.2785),
 deviceE1:analyt(13,8,0,1-(1-.2785)/(1-.2775)),
 controlE0:analyt(34,22,.3305,.3315),
 controlE1:analyt(22,5,1-(1-.5525)/(1-.3315),1-(1-.5535)/(1-.3305))
};
if(JSON.stringify(oracle)!==JSON.stringify({deviceE0:[5,6],deviceE1:[0,0],controlE0:[11,11],controlE1:[3,7]}))
 throw Error("analytic count bound");
if(curve.controlFDA.supports.map(x=>x.e1).join()!=="3,4,5,6,7"||curve.controlIfAbstract24.supports.some(x=>x.e1!==0))
 throw Error("count support");
const contrasts={
 group1:{fdaProse12:33.1-27.8,graph12:27.8-33.1,fdaGraph24:27.8-55.3,jamaBody24:27.8-55.5},
 group2:{graph12:31.5-50.2,jamaBody24:44.3-70},
 composite12interaction:interaction([.90,.33,2.43],[.51,.38,.67]),
 composite24interaction:interaction([.53,.21,1.35],[.48,.38,.61]),
};
function counts(a,b) {
 const split=([n,f,h,d,y])=>({f:f/n,rep:(h-f)/n,total:h/n,admissionAndDeath:d+f-y,admissionNoObservedDeath:y-d,diedNoAdmission:y-f,neither:n-y});
 const [x,z]=[split(a),split(b)], t=x.total-z.total;
 if(Math.abs(x.f-z.f+x.rep-z.rep-t)>1e-12)throw Error("partition");
 return {device:x,control:z,observedRD:x.f-z.f,differenceInTotalEventsPerPatient:t,differenceInSubsequentEventsPerPatient:x.rep-z.rep,firstShare:(x.f-z.f)/t};
}
const reshape=counts([250,68,110,51,97],[255,105,178,67,127]);
const mitra=counts([152,85,159,53,97],[152,94,186,52,102]);
const principal=[];
let exactTables=0;
for(let a=1;a<=69;a++){
 let min=1,max=-1,n=0;
 for(let e1=Math.max(0,14-(69-a));e1<=Math.min(14,a);e1++)for(let e0=Math.max(0,24-(74-a));e0<=Math.min(24,a);e0++){
 const rd=(e1-e0)/a;min=Math.min(min,rd);max=Math.max(max,rd);n++;exactTables++;
 }
 if(min!==(Math.max(0,14-(69-a))-Math.min(24,a))/a ||
 max!==(Math.min(14,a)-Math.max(0,24-(74-a)))/a)throw Error("sharp threshold");
 principal.push({a,switched:143-2*a,min,max,n});
}
console.log(JSON.stringify({contrasts,oracle,curve,reshape,mitra,principalLate:{exactTables,noSwitchBeyondNet:principal.find(x=>x.a===69),twoWitnesses:principal.filter(x=>[63,64,65].includes(x.a)),unrestricted:[Math.min(...principal.map(x=>x.min)),Math.max(...principal.map(x=>x.max))]}},null,2));
