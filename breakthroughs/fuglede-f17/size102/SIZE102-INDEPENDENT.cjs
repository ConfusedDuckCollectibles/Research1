"use strict";

function auditProfiles(){
const p=17,F=Array.from({length:p},(_,i)=>i),m=x=>((x%p)+p)%p,out={};
for(let d=2;d<=5;d++){
 const jet=F.map(x=>Array.from({length:d},(_,j)=>m(x**j)));
 const C=new Int8Array(d-1),G0=new Int32Array(17);
 const hs=Array.from({length:13},()=>({n:0,q:{},lead:{}}));
 for(let a=1;a<p;a++){
  F.forEach((x,i)=>G0[i]=m(a*x**d));
  function visit(j) {
   if(j===d-1){
    let su=0,sq=0,pk=0;
    for(let i=0;i<p;i++){
     let v=G0[i];for(let z=0;z<j;z++)v+=C[z]*jet[i][z];
     v%=p;su+=v;sq+=v*v;pk=Math.max(pk,v);if(pk>12||su>102)return;
    }
    if(su!==102)return;
    const q=(sq-612)/34;if(!Number.isInteger(q))throw Error('variance');hs[pk].n++;hs[pk].q[q]=(hs[pk].q[q]||0)+1;hs[pk].lead[a]=(hs[pk].lead[a]||0)+1;return;
   }
   for(let x=0;x<p;x++){C[j]=x;visit(j+1);}
  }
  visit(0);
 }
 out[d]=Object.fromEntries(hs.flatMap((h,i)=>h.n?[[i,h]]:[]));
}
return out;
}

function planarAudit(expected){
const p=17,F=Array.from({length:p},(_,i)=>i),m=x=>((x%p)+p)%p,iv=F.map(i=>F.find(j=>m(i*j)===1)??0);
const bit=i=>1<<i,U=bit(p)-1,ms=a=>a.reduce((v,i)=>v|bit(i),0),els=(s,V=F)=>V.filter(i=>s&bit(i));
const bc=new Uint8Array(bit(18));for(let x=1;x<bc.length;x++)bc[x]=bc[x>>1]+(x&1);
function canon(a){let r=U;for(let s=1;s<17;s++)for(const t of F)r=Math.min(r,ms(a.map(x=>m(s*x+t))));return r;}

const P=F.concat(17);
function projectiveOrbits(k){
 const gs=[P.map(i=>i===17?17:m(i+1)),P.map(i=>i===17?17:m(3*i)),P.map(i=>i===17?0:i===0?17:iv[i])];
 const saw=new Uint8Array(bit(18)),out=[];for(let b=0;b<saw.length;b++)if(bc[b]===k&&!saw[b]){
  const bin=[b];saw[b]=1;
  for(let i=0;i<bin.length;i++)for(const g of gs){const z=ms(els(bin[i],P).map(t=>g[t]));if(!saw[z]){saw[z]=1;bin.push(z);}}
  out.push({S:els(Math.min(...bin.filter(t=>t<bit(17)))),size:bin.length});
 }
 return out;
}
const domainsByN=new Map();
function xDomains(n){
 if(domainsByN.has(n))return domainsByN.get(n);
 const seen=new Uint8Array(1<<17),A=[];
 for(let b=0;b<=U;b++)if(bc[b]===n&&!seen[b]){
  const D=els(b);A.push(D);
  for(let c=1;c<17;c++)for(const t of F)seen[ms(D.map(x=>m(c*x+t)))]=1;
 }
 domainsByN.set(n,A);return A;
}
function shapes(n,S){
 const v=S[0],bad=new Set(S.slice(1).map(s=>iv[m(s-v)])),good=F.filter(s=>!bad.has(s));
 const range=Array.from({length:17},(_,d)=>F.map(h=>ms(good.map(q=>m(h+d*q)))));
 const axes=xDomains(n);
 let nodes=0;const shapes=[];
 for(const A of axes){
  const H=new Int16Array(A.length).fill(-1);H[0]=0;
  const avail=A.map((_,i)=>i===0?1:range[m(A[i]-A[0])][0]);
  const D=A.map(x=>A.map(y=>m(x-y)));
  function grow(av,t){
   nodes++;
   if(t===n){shapes.push(A.map((y,i)=>[H[i],m(y+v*H[i])]));return;}
   let u=-1,z=18;
   for(let i=1;i<A.length;i++)if(H[i]<0){if(!av[i])return;if(bc[av[i]]<z){u=i;z=bc[av[i]];}}
   for(const h of els(av[u])){
    const occur=new Int8Array(17);let legal=true;
    for(let j=0;j<A.length;j++)if(H[j]>=0&&++occur[m((h-H[j])*iv[D[u][j]])]>=4){legal=false;break;}
    if(!legal)continue;
    const next=av.slice();for(let j=1;j<A.length;j++)if(H[j]<0&&j!==u)next[j]&=range[D[j][u]][h];
    H[u]=h;grow(next,t+1);H[u]=-1;
   }
  }
  grow(avail,1);
 }
 return {nodes,shapes};
}
const row=(s,[x,y])=>s===17?x:m(y-s*x);
const results={};
for(const [n,k] of [[11,9],[11,8],[12,7],[12,8]]){
 const os=projectiveOrbits(k),report={orbits:os.length,subsets:os.reduce((x,y)=>x+y.size,0),nodes:0,graphs:0,survivorOrbits:[],domains:[],q1Orbits:[],no4:0,dirNumbers:[]};
 const domains=new Set(),counts=new Set();
 for(const {S,size} of os){
  const z=shapes(n,S);report.nodes+=z.nodes;report.graphs+=z.shapes.length;if(z.shapes.length)report.survivorOrbits.push(size);
  let q1=0;
  for(const X of z.shapes){
   const H=P.map(s=>{const c=new Uint8Array(17);for(const u of X)++c[row(s,u)];return c;});
   if(H.every(c=>Math.max(...c)<4))report.no4++;
   let marked=false,nD=0;
   for(const s of P){
    const labels=X.map(u=>row(s,u));if(new Set(labels).size!==n){nD++;continue;}
    const b=canon(labels);domains.add(b);if(b===6079)marked=true;
   }
   counts.add(nD);if(marked)q1++;
  }
  if(q1)report.q1Orbits.push({S,size,q1});
  if(n===12&&k===8&&S.join()==='0,1,3,4,5,6,7,9'){
   report.explicitPrecursor=z.shapes;
   report.precursorProjection=z.shapes.map(X=>S.map(s=>canon(X.map(u=>row(s,u)))));
  }
 }
 report.domains=[...domains].sort((a,b)=>a-b);report.dirNumbers=[...counts].sort((a,b)=>a-b);results[n+':'+k]=report;
}
const allowed=new Set(results['12:8'].domains);
const good=[],bad=[];
for (const {j,S,control} of expected.models){
 const X=Array.from(control.grid,(w,k)=>w==="1"?[Math.floor(k/17),k%17]:null).filter(Boolean);
 if(X.length!==102)throw Error("bad grid mass");
 for(const s of P){
  const c=new Uint8Array(17);for(const u of X)++c[row(s,u)];
  const i=S.indexOf(s),cf=control.profiles[i];
  for(const t of F)if(c[t]!==(!cf?6:m(cf.reduce((z,a,k)=>z+a*t**k,0))))throw Error("profile inconsistency");
 }
 const rich=S.flatMap(s=>F.map(t=>({s,t,L:X.filter(u=>row(s,u)===t)})).filter(o=>o.L.length===12)
  .map(({s,t,L})=>({s,t,b:canon(L.map(u=>u[0]))})));
 const rejecting=rich.filter(o=>!allowed.has(o.b));(rejecting.length?bad:good).push({j,gauge:control.gauge,rich,rejecting});
}
return {results,good,bad:bad.length,allBadMarked6079:bad.filter(q=>q.j<2).length};
}


const fs=require("node:fs");
const marked=JSON.parse(fs.readFileSync(process.argv[2]||"K10-MARKED-EXPECTED.json","utf8"));
const computed={profiles:auditProfiles(),geometry:planarAudit(marked)};
const g=computed.geometry, cap10=computed.profiles;
const must=(test,name)=>{if(!test)throw Error(name);};
must(!Object.keys(cap10[2]).length&&Object.keys(cap10[3]).join()==="12","lower degrees");
must(JSON.stringify(cap10[4][10].q)==='{"4":12,"5":16}',"cap10 quartics");
must(JSON.stringify(cap10[5][9].q)==='{"4":16}'&&JSON.stringify(cap10[5][10].q)==='{"3":32,"4":64,"5":112}',"cap10 quintics");
must(g.results["11:9"].graphs===0&&g.results["11:8"].graphs===120&&g.results["11:8"].no4===0,"11-cap exclusions");
must(g.results["11:8"].q1Orbits.map(z=>z.size).join()==="306,612","mark6079 orbits");
must(g.results["12:7"].dirNumbers.join()==="10"&&g.results["12:8"].dirNumbers.join()==="10","12-point direction count");
must(g.results["12:8"].survivorOrbits.join()==="2448,306,612","12-point orbits");
must(g.results["12:8"].domains.join()==="4095,7935,8063,8127,14327,14331,15351,15615","12-point domains");
must(g.results["12:8"].precursorProjection.length===1&&g.results["12:8"].precursorProjection[0].every(x=>x===14331),"raw reciprocal precursor");
must(g.good.length===1&&g.bad===17&&g.allBadMarked6079===4&&g.good[0].j===2&&g.good[0].gauge.join()==="1,13","grid filtering");
must(g.good[0].rich.map(x=>x.b).join()==="8063,4095","two contradictory marks");
console.log(JSON.stringify(computed,null,2));
