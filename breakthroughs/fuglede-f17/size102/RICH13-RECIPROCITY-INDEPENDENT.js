"use strict";
// Independent rich13 atlas, Boolean reconstruction, and reciprocal domain pruning.
function planarCatalog(){
"use strict";
// Independent partial planar graph census by exact domain recomputation.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17;
const inv=F.map(x=>F.find(y=>m(x*y)===1)??0),bit=x=>1<<x,idx=x=>31-Math.clz32(x);
const u=(1<<17)-1,pc=new Uint8Array(1<<18);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const mask=a=>a.reduce((h,x)=>h|bit(x),0),values=(b,R=F)=>R.filter(x=>b&bit(x));
const assert=(x,s)=>{if(!x)throw Error(s);};
function agl(k){
 const seen=new Uint8Array(1<<17),A=[];let N=0;
 for(let b=0;b<=u;b++)if(pc[b]===k&&!seen[b]){
  const X=values(b);A.push(X);
  for(const a of F.slice(1))for(const c of F){
   const b=mask(X.map(x=>m(a*x+c)));
   if(!seen[b]){seen[b]=1;N++;}
  }
 }
 return {A,N};
}
function pgl(k){
 const used=new Int32Array(1<<18).fill(-1),results=[];
 const gens=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:inv[x])];
 for(let b=0;b<used.length;b++)if(pc[b]===k&&used[b]===-1){
  const R=[b],id=results.length;used[b]=id;
  for(let i=0;i<R.length;i++)for(const a of gens){
   const v=mask(values(R[i],P).map(x=>a[x]));
   if(used[v]===-1){used[v]=id;R.push(v);}
  }
  const finite=Math.min(...R.filter(x=>x<bit(17)));
  results.push({finite:values(finite),size:R.length});
 }
 return {used,results};
}
function run(n,k,cap){
 const X=agl(n),D=agl(17-k),G=pgl(18-k);let visits=0,cells=0,shapes=0;
 const forbid=new Set(),actual=new Set(),alive=[];
 for(const M of D.A){
  const b=mask(M), allowed=F.filter(x=>!(b&bit(x)));
  const fit=F.map(d=>F.map(y=>mask(allowed.map(s=>m(y+d*s)))));
  for(const A of X.A){
   const h=new Int8Array(n).fill(-1),D=A.map(x=>A.map(y=>m(x-y))),seen=[];
   h[0]=0;
   function go(j){
    visits++;
    if(j===n){
     let f=bit(17);
     for(let i=0;i<n;i++)for(let j=0;j<i;j++)f|=bit(m((h[i]-h[j])*inv[D[i][j]]));
     // Vertically forbidden; determine projective orbit of actual missing directions.
     f=(u^(f&u))|bit(17);
     actual.add(pc[f]);shapes++;seen.push({f,h:Array.from(h)});return;
    }
    let i=-1,Q=0,z=18;
    for(let a=1;a<n;a++)if(h[a]===-1){
     let s=u;
     for(let c=0;c<n&&s;c++)if(h[c]>=0)s&=fit[D[a][c]][h[c]];
     if(!s)return;
     if(pc[s]<z){z=pc[s];i=a;Q=s;}
    }
    for(let t=Q;t;t&=t-1){
     const y=idx(t&-t),count=new Uint8Array(17);let good=true;
     for(let j=0;j<n;j++)if(h[j]>=0){
      if(++count[m((y-h[j])*inv[D[i][j]])]===cap){good=false;break;}
     }
     if(good){h[i]=y;go(j+1);h[i]=-1;}
    }
   }
   go(1);
   if(seen.length){
    cells++;alive.push({A,M,forms:seen});
    forbid.add(G.used[b|bit(17)]);
   }
  }
 }
 return {alive,n,k,cap,X:[X.N,X.A.length],D:[D.N,D.A.length],visits,cells,shapes,
  missingSizes:[...actual].sort((a,b)=>a-b),forbidden:[...forbid].map(x=>G.results[x]).sort((a,b)=>a.finite.join(",").localeCompare(b.finite.join(",")))};
}

const R=[[10,5],[11,5],[12,5]].map(([k,c])=>run(13,k,c));
return R;
}
function booleanGrids(){
"use strict";
// Independent size102 six-line gate: normalized triangles, exact critical pairs,
// and separate split-row MITM Boolean six-special reconstruction.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),M=x=>(x%17+17)%17;
const iv=F.map(x=>x?F.find(y=>x*y%17===1):0), bit=x=>1<<x;
const pc=new Uint8Array(1<<18);for(let j=1;j<pc.length;j++)pc[j]=pc[j>>1]+(j&1);
const mask=a=>a.reduce((v,x)=>v|bit(x),0),vals=(b,R=F)=>R.filter(x=>b&bit(x));
const sum=a=>a.reduce((x,y)=>x+y,0),sq=x=>x*x;
const assert=(x,s)=>{if(!x)throw Error(s);};
const choose=(a,k)=>!k?[[]]:a.flatMap((v,i)=>choose(a.slice(i+1),k-1).map(q=>[v,...q]));
const plane=F.flatMap(x=>F.map(y=>[x,y]));

function pgl(){
 const g=[P.map(t=>t===17?17:M(t+1)),P.map(t=>t===17?17:M(3*t)),P.map(t=>t===17?0:t===0?17:iv[t])];
 const done=new Uint8Array(1<<18),out=[];
 for(let b=0;b<done.length;b++)if(pc[b]===6&&!done[b]){
  const Q=[b];done[b]=1;
  for(let i=0;i<Q.length;i++)for(const a of g){const q=mask(vals(Q[i],P).map(x=>a[x]));if(!done[q]){done[q]=1;Q.push(q);}}
  out.push({S:vals(Math.min(...Q.filter(x=>x<1<<17))),size:Q.length});
 }
 assert(out.length===10&&sum(out.map(q=>q.size))===18564,"six-direction PGL");
 return out;
}
function catalog(deg){
 const table=F.map(()=>F.map(()=>[]));let least=Infinity;
 for(const a of F.slice(1))for(const b of deg===4?F:[0])for(const c of deg===2?[0]:F)for(const d of F){
  const g=F.map(t=>M(a*t**deg+b*t*t+c*t+d));
  if(sum(g)!==102||g.some(t=>t>15))continue;
  const q=sum(g.map(t=>sq(t-6)));least=Math.min(q,least);
  if(q<=442)table[a][b].push({g,c,d,q});
 }
 for(const row of table)for(const a of row)a.sort((x,y)=>x.q-y.q);
 return {table,least};
}
const c2=catalog(2),c3=catalog(3),c4=catalog(4);
assert([c2.least,c3.least,c4.least].join()==="272,204,136","variance floors");
const key=(q,a,b,c)=>((q*17+M(a))*17+M(b))*17+M(c);
function split(R,S,cb){
 const ms=R.map(a=>a[0]?.q??1e6),min=sum(ms);
 if(min>1122)return;
 const S0=[],H=new Map();
 function traverse(lo,hi,fn){
  const budget=1122-min+sum(ms.slice(lo,hi)), tail=[ms[hi-1]+(hi-2>=lo?ms[hi-2]:0),ms[hi-1],0];
  function go(i,q,a,b,c){
   if(i===hi){fn(q,a,b,c,S0);return;}
   for(const x of R[i]){
    if(q+x.q+tail[i-lo]>budget)break;
    S0.push(x);go(i+1,q+x.q,a+x.c,b+S[i]*x.c,c+x.d);S0.pop();
   }
  }
  go(lo,0,0,0,0);
 }
 traverse(0,3,(q,a,b,c,L)=>{
  const h=key(q,a,b,c);if(!H.has(h))H.set(h,[]);H.get(h).push(L.slice());
 });
 traverse(3,6,(q,a,b,c,R)=>{
  for(const L of H.get(key(1122-q,-a,-b,30-c))??[])cb(L.concat(R));
 });
}
function verify(S,N){
 const Q=[];
 for(const [x,y] of plane){
  const w=sum(N.map(({g},i)=>g[M(y-S[i]*x)]));
  if(w!==30&&w!==47)return null;
  if(w===47)Q.push([x,y]);
 }
 assert(Q.length===102,"mass");
 const rows=[];
 for(const s of P){
  const X=F.map(()=>[]);
  for(const [x,y] of Q){const [t,a]=s===17?[x,y]:[M(y-s*x),x];X[t].push(a);}
  const i=S.indexOf(s);
  assert(i<0?X.every(v=>v.length===6):X.every((v,t)=>v.length===N[i].g[t]),"line reprojection");
 
 }
 const marked=Array(289).fill(0);for(const [x,y] of Q)marked[17*x+y]=1;
 return marked.join("");
}


const grids=[];let all=0;
for(const {S} of pgl())for(const L of [1,3,9,10]){
 const W=S.map(s=>iv[S.reduce((v,t)=>s===t?v:M(v*(s-t)),1)]);
 const lead=W.map(w=>M(w*L));
 for(const a of F)for(const b of F)for(const c of F){
  const X=S.map((s,i)=>c4.table[lead[i]][M(W[i]*M(a+b*s+c*s*s))]);
  split(X,S,R=>{
   const grid=verify(S,R);if(grid===null)return;
   all++;
   if(R.every(p=>Math.max(...p.g)<=13))grids.push({T:S,lam:L,grid,peak:R.map(p=>Math.max(...p.g))});
  });
 }
}
assert(all===80&&grids.length===12,"cap13 Boolean shadows");
return grids;
}
const atlas=planarCatalog(),M=booleanGrids();

const F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17,I=F.map(x=>F.find(y=>x*y%17===1)??0);
const mask=a=>a.reduce((z,x)=>z|1<<x,0);
const af=(x,y)=>m(x+y);
function canon(T){
 let b=1<<17,a0=0,c0=0;
 for(const a of F.slice(1))for(const c of F){
  const k=mask(T.map(x=>m(a*x+c)));
  if(k<b){b=k;a0=a;c0=c;}
 }
 return {b,a:a0,c:c0};
}
const small=new Set(atlas.find(q=>q.k===11).alive.map(c=>mask(c.A)));
const AA=atlas.find(q=>q.k===12).alive,MN=new Map();
function lifts(S,vertical){
 const key=S.join()+":"+vertical;
 if(MN.has(key))return MN.get(key);
 const T=S.filter(x=>x!==vertical).map(x=>x===17?0:I[m(x-vertical)]),{a,c,b}=canon(T);
 const out=AA.filter(x=>mask(x.M)===b).flatMap(({A,forms})=>forms.map(({h,f})=>{
  const pts=A.map((X,j)=>{const Y=m(I[a]*(h[j]-c*X));return [Y,m(X+vertical*Y)];});
  const Dset=new Set();
  for(let i=0;i<13;i++)for(let j=0;j<i;j++){const [x,y]=pts[i],[v,w]=pts[j];Dset.add(x===v?17:m((y-w)*I[m(x-v)]));}
  if(S.some(s=>Dset.has(s)))throw Error("incorrect lifted orientation");
  for(const s of Dset)for(const t of F)if(pts.filter(([x,y])=>(s===17?x:m(y-s*x))===t).length>5)throw Error("incorrect lifted cap");
  return {pts,D:mask(A),directions:Dset.size};
 }));
 MN.set(key,out);return out;
}
const Q=M.flatMap(({T,grid,lam,peak},i)=>[{T,grid,lam,i,rich:T.flatMap((s,j)=>{
 const rows=F.map(t=>F.filter(x=>grid[17*x+m(s*x+t)]==="1")).filter(X=>X.length===13);
 if(!rows.length)return [];
 const marks=rows.map(X=>canon(X).b);
 return [{s,marks}];
})}]);
const row=(P,s)=>canon(P.map(([x,y])=>m(y-s*x))).b;

const groups=Q.map(M=>lifts(M.T,M.T[0]).map(g=>({...g,word:M.T.map(s=>row(g.pts,s)),out:Array(M.T.length).fill(null)})));
const forced=Q.map(g=>g.rich.filter(x=>x.marks.some(b=>!small.has(b))));
const counts=[groups.map(L=>L.length)],examples=[];
for(let i=0;i<20;i++){
 const supported=Q.map((M,j)=>M.rich.map(({s,marks})=>{
  const at=M.T.indexOf(s);
  return {s,marks,dom:new Set(groups[j].map(g=>g.word[at]))};}));
 let changes=0;
 for(const [j,M] of Q.entries()){
  const old=groups[j];
  groups[j]=old.filter(shape=>forced[j].every(({s,marks})=>{
   const q=shape.word[M.T.indexOf(s)];
   return supported.some(G=>G.some(a=>a.marks.includes(q)&&marks.every(m=>a.dom.has(m))));
  }));
  changes+=old.length-groups[j].length;
 }
 counts.push(groups.map(L=>L.length));
 if(!changes)break;
}
for(const [i,g] of groups.entries())if(g.length)examples.push({i,shape:g[0],rich:forced[i]});
const slim=atlas.map(({alive,...v})=>v);
const type=M.map(({T,lam})=>[T,lam]);
if(JSON.stringify(counts)!==JSON.stringify([[24,24,24,24,51,51,51,51,10,10,10,10],[8,8,8,8,51,51,51,51,0,0,0,0],[4,4,4,4,51,51,51,51,0,0,0,0],[4,4,4,4,51,51,51,51,0,0,0,0]]))throw Error("fixed point");
const survivingDirectionCounts=groups.map(G=>G.reduce((H,r)=>(H[r.directions]=(H[r.directions]??0)+1,H),{}));
console.log(JSON.stringify({slim,type,counts,rich:Q.map(q=>q.rich),forced,examples,survivingDirectionCounts},null,2));
