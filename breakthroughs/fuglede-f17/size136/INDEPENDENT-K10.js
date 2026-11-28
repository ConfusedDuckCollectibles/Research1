"use strict";
// Independent size-136 k=10 gate: alternate permutation search, all support words.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17;
const inv=F.map(x=>F.find(y=>m(x*y)===1)??0),bit=x=>1<<x,idx=x=>31-Math.clz32(x);
const u=(1<<16)-1,pc=new Uint8Array(1<<17);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const mask=a=>a.reduce((h,x)=>h|bit(x),0),values=(b,R=F)=>R.filter(x=>b&bit(x));
const assert=(x,s)=>{if(!x)throw Error(s);};
const plane=F.flatMap(x=>F.map(y=>[x,y]));
const WW=plane.filter(([x,y])=>m(6-2*x*x)+m(6+y*y)+m(6-2*(y-x)**2)+m(6+(y-2*x)**2)===41);
const TT=plane.filter(([x,y])=>x+y>=17);
function chart(E,d){
 const Z=F.map(()=>[]);
 for(const [x,y] of E){const [t,s]=d===17?[x,y]:[m(y-d*x),x];Z[t].push(s);}
 return Z.every(z=>z.length===8)?Z.map(a=>a.sort((u,v)=>u-v)):null;
}
function orbit(){
 const canon=new Int32Array(1<<17).fill(-1),scale=new Uint8Array(1<<17),base=[];
 for(let b=0;b<canon.length;b++)if(pc[b]===8&&canon[b]===-1){
  base.push(b);
  const A=values(b);
  for(const a of F.slice(1))for(const c of F){
   const v=mask(A.map(x=>m(a*x+c)));
   assert(canon[v]===-1||canon[v]===b,"overlap");
   canon[v]=b;scale[v]=inv[a];
  }
 }
 return {canon,scale,base};
}
const O=orbit();assert(O.base.length===95,"orbit count");
const wk=new Set(WW.map(([x,y])=>17*x+y)),bad=P.filter(d=>!chart(WW,d));
assert(WW.length===136&&bad.join()==="0,1,2,17","Wang shape");
const A=[];
const act=(M,s)=>{const [a,b,c,d]=M; const x=s===17?b:m(a+b*s),y=s===17?d:m(c+d*s);return x?m(y*inv[x]):17;};
for(const a of F)for(const b of F)for(const c of F)for(const d of F){
 const M=[a,b,c,d];if(!m(a*d-b*c)||bad.some(x=>!bad.includes(act(M,x))))continue;
 const pts=WW.map(([x,y])=>[m(a*x+b*y),m(c*x+d*y)]);
 const [x,y]=pts[0]; // enumerate all translations by selecting the pivot's image
 for(const [t,s] of WW){
  const i=m(t-x),j=m(s-y);
  if(pts.every(([u,v])=>wk.has(17*m(u+i)+m(v+j))))A.push(M.concat(i,j));
 }
}
assert(A.length===16,"Wang automorphisms");
const C=[],seen=new Set(bad);
for(const d of P)if(!seen.has(d)){
 const D=[...new Set(A.map(M=>act(M,d)))].sort((a,b)=>a-b);D.forEach(x=>seen.add(x));
 C.push({d,orbit:D,T:chart(WW,d).map(X=>{const b=mask(X);return {X,k:O.canon[b],a:O.scale[b]};})});
}
assert(C.map(a=>a.d).join()==="3,5,6"&&C.map(a=>a.orbit.length).join()==="8,2,4","chart orbits");
let leaves=0,visits=0;
function permutations(X,Y,palette,Emit){
 // Alternate traversal: assign x indices in a fixed interleaved order.
 const J=[0,4,2,6,1,5,3,7],ids=new Uint8Array(8);
 const M=X.map((x,i)=>X.map((z,j)=>Y.map(y=>Y.map(v=>m((y-v)*inv[m(x-z)])))));
 let choices=0;
 function go(h,U,B){
  visits++;
  if(h===8){leaves++;Emit(B,Array.from(ids,j=>Y[j]));return;}
  const i=J[h];
  for(let b=U;b;b&=b-1){
   const q=idx(b&-b);let W=B,good=true,O1=0,O2=0,O3=0;
   for(let z=0;z<h;z++){
    const j=J[z],k=bit(M[i][j][q][ids[j]]-1);
    if(!(k&palette)||(O3&k)){good=false;break;}
    O3|=O2&k;O2|=O1&k;O1|=k;W|=k;
   }
   if(!good||pc[W]>10)continue;
   ids[i]=q;go(h+1,U^bit(q),W);
  }
 }
 go(0,255,0);
}
const palettes=Array.from({length:1<<16},(_,i)=>i).filter(a=>pc[a]===10);
const nword=Math.ceil(palettes.length/32), encode=F.map(()=>new Uint16Array(1<<16));
for(const a of F.slice(1))for(let b=1;b<(1<<16);b++){
 const s=b&-b;encode[a][b]=encode[a][b^s]|bit(m(a*(idx(s)+1))-1);
}
const D=[...new Set(C.flatMap(q=>q.T.map(x=>x.k)))];assert(D.length===14,"domain count");
const table=new Map(),cache=new Map();let exactMasks=0;
for(const x of D)for(const y of D){
 const Q=new Set(),pass=new Uint8Array(1<<16);
 permutations(values(x),values(y),u,a=>Q.add(a));exactMasks+=Q.size;
 for(const b of Q){
  // Enumerate small missing sets, then complement; equivalent to all allowed supersets.
  const R=u^b;
  function visit(U,needed,part){
   if(!needed){pass[u^part]=1;return;}
   for(let a=U;pc[a]>=needed;a&=a-1){const c=a&-a;visit(a^c,needed-1,part|c);}
  }
  visit(R,6,0);
 }
 table.set(x*131072+y,pass);
}
const da={visits,leaves,exactMasks};
assert(leaves===21994&&exactMasks===20721,"independent pair atlas");
function conditioned(x,y){
 const sc=m(y.a*inv[x.a]),k=(x.k*131072+y.k)*17+sc;
 if(cache.has(k))return cache.get(k);
 const pass=table.get(x.k*131072+y.k),R=new Uint32Array(nword);
 for(let t=0;t<palettes.length;t++)if(pass[encode[sc][palettes[t]]])R[t>>5]|=bit(t&31);
 cache.set(k,R);return R;
}
const G=[];
let gauges=0,gaugeNonempty=0;
for(const [i,X] of C.entries())for(const [j,Y] of C.entries())for(const r of F.slice(1))for(const c of F){
 gauges++;
 const Rs=F.map(t=>conditioned(X.T[t],Y.T[m(r*t+c)]));let passed=0;
 for(let w=0;w<nword;w++){
  let s=0xffffffff;
  for(const q of Rs){s&=q[w];if(!s)break;}
  for(;s;s&=s-1){
   const pal=palettes[32*w+idx(s&-s)];
   assert(i===j&&c===0,"shifted or distinct-chart gauge escaped");
   G.push({i,r,pal});passed++;
  }
 }
 if(passed)gaugeNonempty++;
}
assert(gauges===2448&&gaugeNonempty===22&&G.length===242,"joined gauge verdict");
let rowCount=0,rowMax=0,high=0;
for(const g of G){
 const {i,r,pal}=g,T=C[i].T;
 g.axis=F.slice(1).filter(s=>!(pal&bit(s-1)));
 g.const=g.axis.map(()=>F.map(()=>new Set()));
 for(const t of F){
  const X=T[t].X,Y=T[m(r*t)].X;let n=0;
  permutations(X,Y,pal,(b,Y)=>{
   n++;
   for(const [a,s] of g.axis.entries()){
    const k=O.canon[mask(X.map((x,i)=>m(Y[i]-s*x)))];assert(k>=0,"missing axis");
    g.const[a][t].add(k);
   }
  });
  assert(n,"row list empty");rowCount+=n;rowMax=Math.max(rowMax,n);
 }
 for(const R of g.const)for(const v of F.slice(1))if(F.every(t=>R[t].has(T[m(v*t)].k)))high++;
}
assert(rowCount===8462&&rowMax===12&&high===0,"third-high gate");
function low(A){
 const ns=[0,0,0,0],sigs=new Map(),L=[WW,TT];
 function add(Q,i){
  assert(Q.length===136,"shadow mass");for(const s of P){
   const T=chart(Q,s);if(!T)continue;ns[i]++;
   const v=T.map(x=>O.canon[mask(x)]);
   sigs.set(v.join(","),v);
  }
 }
 add(WW,0);add(TT,1);
 function feed(K,index){
  for(const {S,sols} of K)for(const q of sols){
   const B=plane.filter(([x,y])=>{
    let n=0;
    for(const [[h,H],i] of q.map((q,i)=>[q,i])){
     const t=m(y-x*S[i]);
     n+=m(h.reduce((a,b)=>m(a*t+b),0))+17*(H>>t&1);
    }
    const off=9*(S.length-1);assert(n===off||n===off+17,"Boolean parent");
    return n===off;
   });
   add(B,index);
  }
 }
 feed(A.cubic5,2);feed(A.quartic.map(g=>({...g,S:[0,3,4,5,6,9]})),3);
 assert(ns.join()==="14,15,338,5280"&&sigs.size===1191,"raw low-shadow charts");
 const seq=new Map(),post=F.map(()=>new Map());
 for(const p of sigs.values())for(const s of F.slice(1))for(const h of F){
  const v=F.map(x=>p[m(x*s+h)]),k=v.join(",");
  if(seq.has(k))continue;seq.set(k,v);
  v.forEach((x,i)=>{if(!post[i].has(x))post[i].set(x,[]);post[i].get(x).push(v);});
 }
 assert(seq.size===51238,"full affine sequence closure");
 let tested=0,pass=0;
 for(const g of G)for(const d of g.const){
  // Independent full-position index; select the rarest permitted position.
  const P=d.map((q,i)=>[...q].flatMap(t=>post[i].get(t)??[])).sort((a,b)=>a.length-b.length);
  for(const v of P[0]){tested++;if(F.every(t=>d[t].has(v[t])))pass++;}
 }
 assert(!pass,"low shadow escaped");
 return {ns,raw:sigs.size,labelled:seq.size,tested,pass};
}
const report={da,gauges,gaugeNonempty,G:G.map(({i,r,pal})=>[i,r,pal]),cache:cache.size,rowCount,rowMax,high};
if(typeof profileInput!=="undefined")report.low=low(profileInput);
else if(typeof process!=="undefined")report.low=low(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8")));
console.log(JSON.stringify(report));
