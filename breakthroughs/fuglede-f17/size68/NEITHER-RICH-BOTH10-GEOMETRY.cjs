
"use strict";
const F=[...Array(17).keys()],m=x=>(x%17+17)%17,inv=F.map(x=>F.find(y=>x*y%17===1)??0);
const ky=(x,y)=>17*x+y,un=i=>[Math.floor(i/17),i%17];
const table=new Uint8Array(4913);for(let c=0;c<17;c++)for(let z=0;z<17;z++)for(let a=0;a<17;a++)table[289*c+17*z+a]=(a+272-c*z)%17;
const pow=F.map(x=>F.reduce((s,i)=>(s.push(i?x*s[i-1]%17:1),s),[]));
const mon=[];for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)mon.push([a,b]);
const V=F.flatMap(x=>F.map(y=>Uint8Array.from(mon,([a,b])=>pow[x][a]*pow[y][b]%17)));
function step(S,ids){
 const d=S.d,B=Array(d).fill(null);let r=0;
 for(const k of ids){
  const x=S.eval(k).slice();
  for(let i=0;i<d;i++){
   const c=x[i];if(!c)continue;const u=B[i];
   if(u){const v=289*c;
    for(let j=i+1;j<d;j++)x[j]=table[v+17*u[j]+x[j]];
    x[i]=0;
   }else{
    const w=inv[c];x[i]=1;
    for(let j=i+1;j<d;j++)x[j]=x[j]*w%17;
    B[i]=x;r++;break;
   }
  }
  if(r===d)return null;
 }
 if(r===0)return S;
 const g=Array.from({length:d},(_,i)=>i).filter(i=>!B[i]),len=g.length,H=Array.from({length:d},()=>new Uint8Array(len));
 for(let k=d-1;k>=0;k--){
  if(!B[k])H[k][g.indexOf(k)]=1;
  else{const r=B[k];for(let j=k+1;j<d;j++)if(r[j]){
   const a=289*r[j];
   for(let p=0;p<len;p++)H[k][p]=table[a+17*H[j][p]+H[k][p]];
  }}
 }
 const ready=new Array(289);
 return {d:len,eval:site=>{
  let row=ready[site];if(row)return row;
  const x=S.eval(site),out=new Uint16Array(len);
  for(let i=0;i<d;i++)if(x[i]){
   const r=H[i],v=x[i];for(let j=0;j<len;j++)out[j]+=v*r[j];
  }
  return ready[site]=Uint8Array.from(out,x=>x%17);
 }};
}
function proof({P,anchors},lim=100000){
 const R=anchors.map(un),opts=R.map(([x,y])=>F.slice(1).map(h=>P.map(([a,b])=>ky(m((x-a)*inv[h]),m((y-b)*inv[h])))));
 const st=R.map(()=>[0,0,45,0]);let first=null,cut=false,visits=0;
 const hs=[];
 function dfs(k,S){
  if(k===R.length){first=hs.slice();return;}
  const D=st[k];
  for(let h=1;h<=(k?16:1)&&!cut&&!first;h++){
   if(visits>=lim){cut=true;return;}
   visits++;D[0]++;
   const rows=opts[k][h-1].slice(),[x,y]=R[k];
   for(let j=0;j<k;j++)if(h!==hs[j]){
    const t=inv[m(h-hs[j])],[a,b]=R[j];rows.push(ky(m((x-a)*t),m((y-b)*t)));
   }
   const T=step(S,rows);if(!T)continue;
   D[1]++;D[2]=Math.min(D[2],T.d);D[3]=Math.max(D[3],T.d);
   hs.push(h);dfs(k+1,T);hs.pop();
  }
 }
 dfs(0,{d:45,eval:k=>V[k]});
 return {visits,cut,first,st};
}

function extra({P,anchors,selected},lim=400000){
 const targets=selected.map(o=>{
  const keys=[...o.mask].flatMap((v,i)=>v==="1"?[i]:[]);
  if(keys.length!==58||anchors.some(i=>o.mask[i]!=="1"))throw Error("actual target support");
  const I=keys.indexOf(anchors[0]),R=keys.map(un);
  const opts=keys.map(k=>{
   const [x,y]=un(k);
   return F.slice(1).map(h=>P.map(([a,b])=>ky(m((x-a)*inv[h]),m((y-b)*inv[h]))));
  });
  const ind=new Map(keys.map((k,i)=>[k,i])), tail=keys.filter(k=>!anchors.includes(k));
  const dd=R.map(([x,y])=>R.map(([a,b])=>F.map(h=>h?ky(m((x-a)*inv[h]),m((y-b)*inv[h])):-1)));
  return {id:o.id,keys,I,R,opts,ind,tail,dd,memo:new Set(),domainsFail:0,arcFail:0,possible:null};
 });
 const cache=new Map(),opt=k=>{
  if(cache.has(k))return cache.get(k);
  const [x,y]=un(k),z=F.slice(1).map(h=>P.map(([a,b])=>ky(m((x-a)*inv[h]),m((y-b)*inv[h]))));
  cache.set(k,z);return z;
 };
 const xPath=[],hPath=[],nb=F.slice(1),HB=mask=>31-Math.clz32(mask&-mask);
 let visits=0,cut=false,sharedLeaves=0,forms=0,unresolved=[],low=0;
 function test(q,ev,key){
  if(q.possible||q.memo.has(key))return;
  q.memo.add(key);
  const D=q.opts.map(row=>row.reduce((s,A,i)=>A.every(k=>!ev[k])?s|1<<i:s,0));
  D[q.I]&=1;
  if(D.some(z=>!z)){q.domainsFail++;return;}
  const S=q.R.map((_,i)=>q.R.map((_,j)=>nb.map(h=>nb.reduce((s,g,k)=>h===g||!ev[q.dd[i][j][m(h-g)]]?s|1<<k:s,0))));
  let more=true;
  while(more){
   more=false;
   for(let i=0;i<D.length;i++){
    let mask=D[i],ok=mask;
    for(;mask;mask&=mask-1){
     const h=HB(mask),live=S[i];
     for(let j=0;j<D.length;j++)if(i!==j&&!(live[j][h]&D[j])){ok&=~(1<<h);break;}
    }
    if(!ok){q.arcFail++;return;}
    if(ok!==D[i]){D[i]=ok;more=true;}
   }
  }
  q.possible={key,D};
 }
 function all(S,L){
  const a=new Uint8Array(S.d);if(S.d>3)throw Error("short kernel");
  for(let i=0;i<S.d;i++){
   a.fill(0);a[i]=1;
   function go(j){
    if(j===S.d){
     const ev=V.map((_,i)=>S.eval(i).reduce((s,v,t)=>s+v*a[t],0)%17),i=ev.findIndex(t=>t);
     if(i<0)throw Error("nonzero eval");
     const key=ev.map(t=>t*inv[ev[i]]%17).join(",");
     forms++;
     for(const q of L)test(q,ev,key);
     return;
    }
    for(const h of F){a[j]=h;go(j+1);}
   }
   go(i+1);
  }
 }
 function go(k,S,seq,L){
  if(cut||L.every(q=>q.possible))return;
  if(k===seq.length){
   if(seq===anchors)sharedLeaves++;
   if(S.d<=3){all(S,L);return;}
   if(seq!==anchors){
    unresolved.push({id:L[0].id,d:S.d});return;
   }
   low++;
   for(const q of L)if(!q.possible)go(k,S,anchors.concat(q.tail),[q]);
   return;
  }
  const u=seq[k],[x,y]=un(u);
  for(let h=1;h<=(k?16:1);h++){
   if(visits>=lim){cut=true;return;}
   visits++;
   const rows=opt(u)[h-1].slice();
   for(let j=0;j<k;j++)if(hPath[j]!==h){
    const z=inv[m(h-hPath[j])],[a,b]=un(xPath[j]);rows.push(ky(m((x-a)*z),m((y-b)*z)));
   }
   const T=step(S,rows);if(!T)continue;
   xPath.push(u);hPath.push(h);go(k+1,T,seq,L);hPath.pop();xPath.pop();
   if(cut||L.every(q=>q.possible))return;
  }
 }
 go(0,{d:45,eval:k=>V[k]},anchors,targets);
 return {visits,cut,sharedLeaves,forms,low,unresolved,targets:targets.map(({id,memo,domainsFail,arcFail,possible})=>({id,forms:memo.size,domainsFail,arcFail,possible}))};
}

function compare(a,b){return a.slice().sort((u,v)=>u-v).join(",")===b.slice().sort((u,v)=>u-v).join(",");}
function physical(fixtures){
 const det=([x,y],[u,v])=>m(x*v-y*u),sub=([x,y],[u,v])=>[m(x-u),m(y-v)];
 const maps=[];
 const verified=fixtures.plan.map(({P,anchors,selected},index)=>{
  const o=P[0],u=sub(P[1],o),v=sub(P.find(z=>det(u,sub(z,o))),o),z=inv[det(u,v)];
  const R=selected.map(t=>{
   if(!det(t.u,t.v)||fixtures.models[t.i].Q.length!==68)throw Error("bad target");
   const send=(p)=>{
    const q=sub(p,o),a=m(det(q,v)*z),b=m(det(u,q)*z);
    return ky(m(t.a[0]+t.u[0]*a+t.v[0]*b),m(t.a[1]+t.u[1]*a+t.v[1]*b));
   };
   if(!compare(P.map(send),t.p))throw Error("marked transform");
   const outside=new Set(fixtures.models[t.i].Q.filter(p=>!t.p.includes(p)));
   if(outside.size!==58||anchors.some(k=>!outside.has(send(un(k)))))throw Error("anchor transfer");
   const mask=V.map((_,j)=>outside.has(send(un(j)))?1:0).join("");
   maps.push({id:t.id,i:t.i,p:t.p});
   return {...t,mask};
  });
  return {P,anchors,selected:R,index};
 });
 if(new Set(maps.map(u=>u.id)).size!==maps.length)throw Error("duplicated target");
 return {verified,maps};
}
function show(g){
 const {verified,maps}=physical(g);
 const rows=[];
 for(const a of verified){
  const small=proof(a,150000);
  const t={index:a.index,visits:small.visits,rankClosed:!small.cut&&!small.first};
  if(!t.rankClosed){
   const r=extra(a,330000);
   if(r.cut||r.unresolved.length||r.targets.some(x=>x.possible||x.forms!==x.domainsFail+x.arcFail))throw Error("unresolved geometry "+a.index);
   t.fallback={visits:r.visits,sharedLeaves:r.sharedLeaves,forms:r.forms,low:r.low,check:r.targets.map(({id,forms,domainsFail,arcFail})=>({id,forms,domainsFail,arcFail}))};
  }
  rows.push(t);
 }
 return {maps,rows};
}
if(typeof process==="object")console.log(JSON.stringify(show(JSON.parse(require("node:fs").readFileSync(process.argv[2]??"NEITHER-RICH-BOTH10-GEOMETRY-FIXTURES.jsonl","utf8")))));
