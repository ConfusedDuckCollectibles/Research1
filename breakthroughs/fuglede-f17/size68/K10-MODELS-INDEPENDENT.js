"use strict";
// node K10-MODELS-INDEPENDENT.js ROOT-K10-MODELS.json MARKED12-INDEPENDENT-EXPECTED.json
const fs=require("node:fs");
const read=path=>JSON.parse(fs.readFileSync(path,"utf8").replace(/^\x60{3}[^\n]*\n/,"").replace(/\n\x60{3}\s*$/,""));
const ARGS=read(process.argv[2]), PRIOR=read(process.argv[3]);

const req=(cond,s)=>{if(!cond)throw Error(s);};
const R=ARGS;
req(R.length===9,"model fixture count");
const Q=R[0].P;
const C=PRIOR.rows[0].out[0], S=C.x.map((x,i)=>[x,C.y[i]]);
const p=17,m=x=>(x%17+17)%17,F=Array.from({length:p},(_,i)=>i);
const iv=F.map(x=>F.find(y=>m(x*y)===1)||0);
const cross=(x,y,u,v)=>m(x*v-y*u),project=(x,y)=>x?m(y*iv[x]):17;
const ray=d=>d===17?[0,1]:[1,d];
const tag=X=>X.reduce((z,x)=>z|(1<<x),0);
const P=F.concat(17),fP=(a,b)=>project(a,b),un=b=>P.filter(t=>b&(1<<t));
const allowedMarks=new Set(PRIOR.rows.flatMap(z=>z.out.flatMap(y=>y.marks.map(a=>a[2]))));
const chartMasks=PRIOR.rows.map(z=>z.Q);
const delta=bits=>F.find(t=>!(bits&(1<<t)));
const finiteMasks=chartMasks.map(bits=>un(bits).map(s=>s===17?0:iv[m(s-delta(bits))]).sort((a,b)=>a-b));
function profileGate(r){
 const maskId=finiteMasks.findIndex(T=>T.join()===r.T.join());
 req(maskId>=0,"PGL conversion");
 req(r.P.length===68&&new Set(r.P.map(x=>x.join())).size===68,"unique model site fixture");
 const G=new Uint8Array(289);for(const [x,y] of r.P)G[x*17+y]=1;
 const list=r.T.map(s=>iv[r.T.filter(t=>s!==t).reduce((x,t)=>m(x*(s-t)),1)]);
 const pol=r.A.map((a,i)=>F.map(t=>[...a,m(r.phase*list[i])].reduceRight((y,b)=>m(y*t+b),0)));
 const marks=[],peaks=[];
 let energy=0;
 for(const s of P){
  const line=F.map(()=>[]);
  for(const [x,y] of r.P)line[s===17?x:m(y-s*x)].push(s===17?y:x);
  const vals=line.map(L=>L.length),i=r.T.indexOf(s);
  req(i<0?vals.every(q=>q===4):vals.join()===pol[i].join(),"direct exact line profiles");
  if(i<0)continue;
  energy+=vals.reduce((a,v)=>a+(v-4)**2,0);peaks.push(Math.max(...vals));
  vals.forEach((a,t)=>{
   if(a!==12)return;
   let low=1<<17;
   for(let u=1;u<17;u++)for(let v=0;v<17;v++)low=Math.min(low,tag(line[t].map(w=>m(u*w+v))));
   marks.push({s,t,mask:((1<<17)-1)^low});
  });
 }
 req(energy===884&&peaks.join()===r.peaks.join(),"variance and peaks");
 req(JSON.stringify(marks)===JSON.stringify(r.rich),"all marks reproduced");
 for(const x of F)for(const y of F){
  const sum=pol.reduce((z,q,i)=>z+q[m(y-r.T[i]*x)],0);
  req(sum===28+17*G[x*17+y],"direct Radon inversion");
 }
 return {mask:chartMasks[maskId],peaks,marks,validMarks:marks.filter(k=>allowedMarks.has(k.mask)).length};
}
const verified=R.map(profileGate);
req(verified[0].mask===131391&&Math.max(...verified[0].peaks)===9&&!verified[0].marks.length,"type A positive");
req(verified.slice(1).every(v=>v.mask===131543&&v.marks.length===4&&!v.validMarks&&v.marks.every(a=>a.mask===119296)),"type B invalid exact rich marks");
const [a,b,c]=S;
const [x,y]=b.map((v,i)=>m(v-a[i])),[u,v]=c.map((v,i)=>m(v-a[i]));
const d=iv[cross(x,y,u,v)];if(!d)throw Error("noncollinear fixture basis");
const atlas=S.map(([e,f])=>[m(d*cross(e-a[0],f-a[1],u,v)),m(d*cross(x,y,e-a[0],f-a[1]))]);
const grid=new Uint8Array(289);Q.forEach(([x,y])=>grid[x*17+y]=1);
let bases=0,allowed=0,cop=new Map;
const directions=L=>{
 const D=new Set();
 for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
  const x=m(Math.floor(L[i]/17)-Math.floor(L[j]/17)),y=m(L[i]%17-L[j]%17);D.add(project(x,y));
 }
 return Array.from(D).sort((a,b)=>a-b);
};
for(const [a,b] of Q)for(const [c,d] of Q)for(const [e,f] of Q){
 let [x,y,u,v]=[c-a,d-b,e-a,f-b];if(!cross(x,y,u,v))continue;bases++;
 const M=atlas.map(([r,s])=>m(a+r*x+s*u)*17+m(b+r*y+s*v));
 if(M.every(z=>grid[z])){
  allowed++;
  const set=M.slice().sort((a,b)=>a-b),key=set.join(",");
  if(cop.has(key))cop.get(key).embeddings++;
  else cop.set(key,{sites:set,D:directions(set),embeddings:1});
 }
}
const lists=Array.from(cop.values());
const masks=lists.map(a=>tag(a.D));
const normalU=P.filter(r=>!R[0].T.includes(r)).map(s=>s===17?0:project(m(-s),1)).sort((a,b)=>a-b);
const uMask=tag(normalU);
const incidence=lists.map(a=>lists.map(b=>{
 const c=a.sites.filter(t=>b.sites.includes(t));
 return {size:c.length,directions:directions(c).length};
}));
let pairCount=lists.map(a=>lists.map(b=>0)), examples={};let pairMatrices=[];
for(const a of F)for(const b of F)for(const c of F)for(const d of F){
 if((a||b||c||d)!==1||!cross(a,b,c,d))continue;
 const f=(l,x,y)=>tag(l.map(s=>{const [u,v]=ray(s); return fP(m(a*u+x*v),m(y*u+d*v));}));
 const ls=masks.map((_,i)=>f(lists[i].D,b,c)===uMask);
 const rs=masks.map((_,i)=>f(lists[i].D,c,b)===uMask);
 for(let i=0;i<ls.length;i++)if(rs[i])for(let j=0;j<ls.length;j++)if(ls[j]){
  pairCount[i][j]++;pairMatrices.push([i,j,[a,b,c,d]]);
  examples[i+","+j]??=[a,b,c,d];
 }
}

req(bases===284784&&allowed===40&&lists.length===5&&lists.every(r=>r.embeddings===8),"finite exact copy census");
req(JSON.stringify(pairMatrices)==="[[1,1,[1,7,7,1]],[1,1,[1,12,12,14]]]","dual matching");
const smallIntersections=[];
for(let i=0;i<lists.length;i++)for(let j=i+1;j<lists.length;j++){
 const z=lists[i].sites.filter(k=>lists[j].sites.includes(k));
 if(z.length<=4)smallIntersections.push([i,j,z]);
}
req(JSON.stringify(smallIntersections)==="[[0,3,[47,137,169,259]],[2,4,[47,137,169,259]]]","shared collinear 4-set");
console.log(JSON.stringify({verified,atlas,bases,allowed,copies:lists,normalU,incidence,smallIntersections,pairCount,pairMatrices,examples},null,2));
