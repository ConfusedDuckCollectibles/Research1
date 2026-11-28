"use strict";
// Full planar section test for spectral size 68.
const p=17,I=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(I),m=x=>(x%p+p)%p;
const B=x=>1<<x,U=(1<<p)-1,ux=b=>P.filter(x=>b&B(x)), mask=t=>t.reduce((q,x)=>q|B(x),0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const iv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
const assert=(x,s)=>{if(!x)throw Error(s);};
const permutations=[
 P.map(x=>x===I?I:m(x+1)),P.map(x=>x===I?I:m(x*3)),P.map(x=>x===I?0:x===0?I:iv[x])
];
const gauge=B(0)|B(1)|B(I);
function reps(k){
 const done=new Uint8Array(1<<18),out=[];
 for(let j=0;j<done.length;j++)if(!done[j]&&pop[j]===k){
  const Q=[j];done[j]=1;
  for(let i=0;i<Q.length;i++){
   const S=ux(Q[i]);for(const v of permutations){const n=mask(S.map(x=>v[x]));
     if(!done[n]){done[n]=1;Q.push(n);}}
  }
  const g=Q.filter(q=>(q&gauge)===gauge).sort((a,b)=>a-b)[0];
  assert(g,"projective triple normalization");
  out.push({g,k,rawCount:Q.length,compat:Q.includes(mask([0,3,4,5,6,9]))});
 }
 return out;
}
function gate(g,n,cap,t){
 const allow=F.filter(s=>!(g&B(s))),h=new Int8Array(n).fill(-1);h[0]=0;
 const deltas=t.map(a=>t.map(b=>m(a-b)));
 // Distinct x makes vertical automatically absent. Check all prior pairs.
 const A=F.map(d=>F.map(y=>mask(allow.map(s=>m(y+d*s)))));
 let nodes=0,complete=0,first,heights=[];
 function dfs(filled){
  nodes++;
  if(filled===n){complete++;if(!first)first=Array.from(h);heights.push(Array.from(h));return;}
  let wh=-1,opts=0,best=18;
  for(let i=1;i<n;i++)if(h[i]<0){
   let a=U;
   for(let j=0;j<n&&a;j++)if(h[j]>=0)a&=A[deltas[i][j]][h[j]];
   if(!a)return;
   if(pop[a]<best){best=pop[a];opts=a;wh=i;}
  }
  const tape=new Uint8Array(p);
  for(let a=opts;a;a&=a-1){
   const y=31-Math.clz32(a&-a);let ok=true;
   tape.fill(0);
   for(let j=0;j<n;j++)if(h[j]>=0){
    const s=m((y-h[j])*iv[deltas[wh][j]]);
    if(++tape[s]===cap){ok=false;break;}
   }
   if(!ok)continue;
   h[wh]=y;dfs(filled+1);h[wh]=-1;
  }
 }
 dfs(1);return {g,n,cap,nodes,complete,first,heights};
}


function domains(n){
 const seen=new Set(),out=[];
 for(let s=0;s<=U;s++)if(pop[s]===n&&!seen.has(s)){
  const t=F.filter(x=>s&B(x)),orb=new Set();
  for(let a=1;a<p;a++)for(let b=0;b<p;b++)orb.add(mask(t.map(x=>m(a*x+b))));
  orb.forEach(z=>seen.add(z));out.push({t,sz:orb.size});
 }
 return out;
}
const models=[{"i":14,"g":131391,"T":[0,4,8,9,10,11,14,16],"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"g":132399,"T":[0,1,3,4,8,11,13,16],"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}];
function marks(t){
 let K=U;
 for(let a=1;a<p;a++)for(let b=0;b<p;b++)K=Math.min(K,mask(t.map(x=>m(a*x+b))));
 return K;
}
const dom={10:domains(10),11:domains(11)},cache=new Map();
function shapes(g){
 if(cache.has(g))return cache.get(g);
 const r=[],missing=ux(g),d=F.find(s=>!missing.includes(s));
 for(const n of [10,11])for(const {t} of dom[n])for(const h of gate(g,n,4,t).heights){
  const Q=t.map((x,i)=>[m(h[i]-d*x),x]),proj={};
  for(const s of missing.map(x=>x===I?0:iv[m(x-d)])){
   const L=Q.map(([x,y])=>m(y-s*x));
   if(new Set(L).size!==n)throw Error("marked injection");
   proj[s]=marks(L);
  }
  r.push({n,Q,proj});
 }
 cache.set(g,r);return r;
}

const norm=a=>17*a[0]+a[1], un=d=>[Math.trunc(d/17),d%17], key=(x,y)=>17*x+y;
const pw=F.map(t=>F.map(d=>{let v=1;while(d--)v=v*t%17;return v;}));
const det=(a,b,c,d)=>m(a*d-b*c), minus=(a,b)=>[m(a[0]-b[0]),m(a[1]-b[1])];
function chart(P){
 const u=P[0],x=minus(P[1],u), j=P.findIndex(v=>det(x[0],x[1],...minus(v,u)));
 if(j<2)throw Error("basis");
 const y=minus(P[j],u),inv=iv[det(x[0],x[1],y[0],y[1])];
 const R=P.flatMap((p,i)=>{
  if(i===0||i===1||i===j)return[];
  const [a,b]=minus(p,u);
  return [[m(det(a,b,y[0],y[1])*inv),m(det(x[0],x[1],a,b)*inv)]];
 });
 return {n:P.length,one:[P[0],P[1],P[j]],R};
}
function embeds(P,Q,set,cb){
 const {R}=P;
 for(const [a,b] of Q)for(const [c,d] of Q){
  const u=m(c-a),v=m(d-b);if(!u&&!v)continue;
  next:for(const [e,f] of Q){
   const w=m(e-a),z=m(f-b);if(!det(u,v,w,z))continue;
   const q=[key(a,b),key(c,d),key(e,f)];
   for(const [x,y] of R){
    const k=key((a+u*x+w*y)%17,(b+v*x+z*y)%17);
    if(!set[k])continue next;
    q.push(k);
   }
   if(cb(q.sort((a,b)=>a-b)))return true;
  }
 }
 return false;
}
const qshape=models.map(M=>{
 const S=shapes(M.g).map(t=>t.Q),reps=[];
 for(const P of S){
  const C=chart(P);
  const found=reps.some(r=>r.P.length===P.length&&embeds(C,r.P,r.mask,()=>true));
  if(!found){
   const mask=new Uint8Array(289);P.forEach(p=>mask[norm(p)]=1);
   reps.push({P,mask,C});
  }
 }
 return {S,reps};
});
const toDir=(x,y)=>x?y*iv[x]%17:17;
function D(P){
 const q=P.map(un);let M=0;
 for(let i=0;i<q.length;i++)for(let j=0;j<i;j++)M|=1<<toDir(...minus(q[i],q[j]));
 if(pop[M]!==10)throw Error("shape exact");
 // independently check actual physical line cap in its planar projection.
 for(const [a,b] of q){
  const X=new Uint8Array(18);
  for(const [c,d] of q)if(a!==c||b!==d)
   if(++X[toDir(m(a-c),m(b-d))]>3)throw Error("line cap");
 }
 return M;
}
const Nvec=models.map(G=>P.filter(s=>!G.T.includes(s)).map(s=>s===17?[1,0]:[m(-s),1]));
const mats=[];
for(const a of F)for(const b of F)for(const c of F)for(const d of F)
 if((a||b||c||d)===1&&det(a,b,c,d))mats.push([a,b,c,d]);
if(mats.length!==4896)throw Error("PGL");
const L=models.map((G,i)=>models.map((T,j)=>{
 const Q=G.Q.map(un),S=new Uint8Array(289),idx={};
 G.Q.forEach(t=>S[t]=1);
 let total=0;
 for(const {C} of qshape[j].reps){
  embeds(C,Q,S,P=>{
   const pid=P.join(","),m=D(P);
   (idx[m]??=new Set()).add(pid);total++;return false;
  });
 }
 return {idx,total};
}));
const cases=[], live=models.map(()=>new Set()), row11=models.map(()=>new Set()),bothTen=models.map(()=>new Set()),link=new Map();
for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 const {idx:A}=L[i][j],{idx:B}=L[j][i],left=new Set(),right=new Set(),hist={};let pgl=0;
 for(const [a,b,c,d] of mats){
  const ma=Nvec[j].reduce((s,[u,v])=>s|(1<<toDir(m(d*u-c*v),m(-b*u+a*v))),0);
  const mb=Nvec[i].reduce((s,[u,v])=>s|(1<<toDir(m(d*u-b*v),m(-c*u+a*v))),0);
  if(!A[ma]||!B[mb])continue;pgl++;
  const x={10:0,11:0},y={10:0,11:0};
  for(const p of A[ma]){left.add(p);live[i].add(p);x[p.split(",").length]++;}
  for(const p of B[mb]){right.add(p);live[j].add(p);y[p.split(",").length]++;}
  if(x[11]&&y[11]){for(const p of A[ma])if(p.split(',').length===11)row11[i].add(p);for(const p of B[mb])if(p.split(',').length===11)row11[j].add(p);}
  if(x[10]&&y[10]){
    for(const P of A[ma])if(P.split(",").length===10)for(const Q of B[mb])if(Q.split(",").length===10){
      bothTen[i].add(P);bothTen[j].add(Q);
      const k=i+":"+P+";"+j+":"+Q;link.set(k,(link.get(k)??0)+1);
    }
  }
  for(const n of [10,11])for(const k of [10,11])hist[n+":"+k]=(hist[n+":"+k]??0)+x[n]*y[k];
 }
 cases.push({i:models[i].i,j:models[j].i,pgl,left:left.size,right:right.size,hist});
}
const result={qshape:qshape.map(({S,reps},i)=>({i:models[i].i,S:S.reduce((s,p)=>(s[p.length]=(s[p.length]??0)+1,s),{}),
 reps:reps.map(t=>t.P)})), embeddings:L.map(row=>row.map(({idx,total})=>({total,palettes:Object.keys(idx).length,distinct:Object.values(idx).reduce((s,ps)=>s+ps.size,0)}))),
 cases,row11:row11.map(S=>[...S].map(x=>x.split(',').map(Number))),live:live.map(S=>[...S].map(p=>p.split(",").map(Number)).sort((a,b)=>a.join(",").localeCompare(b.join(","))))};

function pOrbits(Q,Pset){
 const q=Q.Q.map(un), u=q.findIndex(P=>P.some(x=>x!==0));
 if(u<0||u>=q.length-1)throw Error("basis");
 const v=q.findIndex(P=>det(...q[u],...P));
 if(v<0)throw Error("basis");
 const x=q[u],y=q[v],i=iv[det(...x,...y)],S=new Set(Q.Q),auto=[];
 // Q is centrally symmetric and has no full line; any affine stabilizer
 // fixes its unique centre, so the full stabilizer is linear.
 if(q.some(p=>!S.has(key(m(-p[0]),m(-p[1])))))throw Error("centring");
 for(const s of q)for(const t of q){
  if(!det(...s,...t))continue;
  const a=m((s[0]*y[1]-t[0]*x[1])*i),b=m((t[0]*x[0]-s[0]*y[0])*i),
       c=m((s[1]*y[1]-t[1]*x[1])*i),d=m((t[1]*x[0]-s[1]*y[0])*i);
  if(q.every(([x,y])=>S.has(key(m(a*x+b*y),m(c*x+d*y)))))auto.push([a,b,c,d]);
 }
 const form=p=>p.slice().sort((a,b)=>a-b).join(","),seen=new Set(),universe=new Set(Pset.map(form)),orbits=[];
 for(const p of Pset)if(!seen.has(form(p))){
  const is=new Set(auto.map(([a,b,c,d])=>form(p.map(k=>{
   const [x,y]=un(k);return key(m(a*x+b*y),m(c*x+d*y));
  }))));
  if([...is].some(j=>!universe.has(j)||seen.has(j)))throw Error("orbit coverage");
  for(const q of is)seen.add(q);
  orbits.push({p,sz:is.size});
 }
 if(seen.size!==Pset.length)throw Error("size");
 return {auto,orbits};
}
result.orbits11=models.map((M,i)=>pOrbits(M,result.row11[i]));
result.liveOrbits=models.map((M,i)=>pOrbits(M,result.live[i]));

result.liveSizes=result.live.map(t=>t.reduce((s,p)=>(s[p.length]=(s[p.length]??0)+1,s),{}));
delete result.live;

const transform=(p,M)=>p.map(n=>{const [x,y]=un(n),[a,b,c,d]=M;return key(m(a*x+b*y),m(c*x+d*y));}).sort((a,b)=>a-b);
const orbmap=(S,i)=>{
 const auto=result.liveOrbits[i].auto;
 const v=pOrbits(models[i],[...S].map(s=>s.split(",").map(Number)));
 if(JSON.stringify(auto)!==JSON.stringify(v.auto))throw Error("automorphisms");
 const index=new Map();for(let j=0;j<v.orbits.length;j++)for(const g of auto)index.set(transform(v.orbits[j].p,g).join(","),j);
 return {...v,index};
};

const Y=bothTen.map(orbmap), edge=new Map(),raw=link.size;
let mult=0;
for(const [s,n] of link){
 const [u,v]=s.split(";"),[i,P]=u.split(":"),[j,Q]=v.split(":"),
 ai=Y[i].index.get(P),bj=Y[j].index.get(Q);
 if(ai===undefined||bj===undefined)throw Error("missing ten pair");
 const [a,b]=[i+":"+ai,j+":"+bj].sort(), k=a+";"+b;
 edge.set(k,(edge.get(k)??0)+n);mult+=n;
}
const V=Y.flatMap(({auto,orbits},i)=>orbits.map(({p,sz},j)=>{
 const pal=auto.map(g=>D(transform(p,g))).sort((a,b)=>a-b)[0];
 return {i,j,p,sz,pal};
}));
const I0=new Map(V.map(({i,j},k)=>[i+":"+j,k])), E=Array.from(edge.keys(),s=>s.split(";").map(t=>I0.get(t))).map(([a,b])=>a<=b?[a,b]:[b,a]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
const classes=[], idc=new Map();
const G=V.map(({i,pal},k)=>{
 const q=i+":"+pal;
 if(!idc.has(q)){idc.set(q,classes.length);classes.push({i,pal,nodes:[]});}
 const j=idc.get(q);classes[j].nodes.push(k);return j;
});
const HH=new Map();
for(const [j,k] of E){
 const [a,b]=G[j]<=G[k]?[G[j],G[k]]:[G[k],G[j]],u=a+":"+b;
 HH.set(u,(HH.get(u)??0)+1);
}
const CE=[...HH.keys()].map(t=>t.split(":").map(Number));
for(const [a,b] of CE){
 const n=classes[a].nodes.length,m=classes[b].nodes.length,w=a===b?n*(n+1)/2:n*m;
 if(HH.get(a+":"+b)!==w)throw Error("non-complete palette pair");
}
console.log(JSON.stringify({models:models.map(({i,Q})=>({i,Q})),autos:Y.map(x=>x.auto),V,edge36:E.map(W=>W.map(n=>n.toString(36).padStart(2,'0')).join('')).join(''),classes,CE,raw,mult}));
