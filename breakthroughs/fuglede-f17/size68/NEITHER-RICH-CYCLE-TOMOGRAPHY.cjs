"use strict";
const incoming=[{"i":5,"Q":[1,2,15,16,23,27,29,33,35,38,48,50,56,58,62,66,70,74,75,83,86,90,95,101,103,111,112,116,120,122,123,129,144,147,148,149,157,158,159,162,177,183,184,186,190,194,195,203,205,211,216,220,223,231,232,236,240,244,248,250,256,258,268,271,273,277,279,283]},{"i":37,"Q":[2,7,10,15,17,18,20,32,35,39,47,48,51,56,57,66,68,72,73,81,89,93,98,99,104,106,109,114,119,123,128,131,139,141,146,147,159,160,165,167,170,175,178,183,192,197,200,202,207,208,213,217,221,225,233,234,238,240,249,250,258,259,267,271,272,274,286,288]},{"i":41,"Q":[5,6,11,12,23,25,27,29,38,42,43,45,59,60,62,66,74,77,79,83,91,93,96,101,105,111,113,116,123,127,129,133,138,144,147,151,155,159,162,168,173,177,179,183,190,193,195,201,205,210,213,215,223,227,229,232,240,244,246,247,261,263,264,268,277,279,281,283]}];

const F=[...Array(17).keys()],N=F.slice(1),m=x=>(x%17+17)%17,inv=F.map(a=>F.find(v=>a*v%17===1)??0);
const key=(x,y)=>17*x+y, unpack=x=>[Math.floor(x/17),x%17], sorted=a=>a.sort((x,y)=>x-y);
const ev=()=>F.map(x=>F.slice(0,8).reduce((s,j)=>(s.push(j?s[j-1]*x%17:1),s),[]));
const PW=ev(),mons=[];
for(let a=0;a<=7;a++)for(let b=0;a+b<=7;b++)for(let c=0;a+b+c<=7;c++)mons.push([a,b,c]);
if(mons.length!==120)throw Error("moment count");
const A7=mons.map(([a,b,c])=>[a,b,c]);
function canon({i,Q}){
 if(Q.length!==68||new Set(Q).size!==68)throw Error("grid");
 const qs=new Set(Q);
 if(Q.some(n=>{const [x,y]=unpack(n);return !qs.has(key(m(-x),m(-y)));}))throw Error("central Q");
 const ps=F.concat(17).map(s=>F.map(t=>Q.filter(n=>{
  const [x,y]=unpack(n);return (s===17?x:m(y-s*x))===t;
 }).length));
 const s=F.concat(17).filter(s=>Math.max(...ps[s])===10);
 if(s.length!==2||Math.max(...ps.flat())!==10)throw Error("exact high axes");
 const g=ps[s[0]],h=ps[s[1]], multiplicity=s.map(v=>ps[v].filter(h=>h===10).length);
 if(multiplicity[0]!==multiplicity[1])throw Error("axis multiplicities");
 const scale=N.filter(a=>F.every(x=>g[a*x%17]===h[x])), stab=N.flatMap(a=>F.filter(b=>F.every(t=>g[m(a*t+b)]===g[t])).map(b=>[a,b]));
 if(JSON.stringify(stab)!=="[[1,0],[16,0]]"||!scale.length)throw Error("profile symmetries");
 if(s.includes(17))throw Error("finite chosen chart");
 const G=sorted(Q.map(n=>{const [x,y]=unpack(n);return key(m(y-s[0]*x),m(scale[0]*(y-s[1]*x)));}));
 const both=G;
 const maps=new Map();
 for(const a of [1,16])for(const b of [1,16])for(const k of [0,1]){
  const J=sorted(both.map(n=>{let [x,y]=unpack(n);if(k)[x,y]=[y,x];return key(m(a*x),m(b*y));}));
  maps.set(J.join(","),J);
 }
 const L=[...maps.values()];
 if(L.length!==2)throw Error("two phases");
 const sig=(a,b)=>sorted(L[0].map(n=>{const [x,y]=unpack(n);return key(m(a*x),m(b*y));})).join(",");
 if(sig(16,1)!==L[1].join(",")||sig(1,16)!==L[1].join(","))throw Error("phase signs");
 return {i,s,multiplicity,scale,stab,L,g};
}
const U=incoming.map(canon);
const img=sorted(incoming[1].Q.map(n=>{const [x,y]=unpack(n);return key(m(4*x+2*y),m(15*x+13*y));}));
if(img.join(",")!==incoming[2].Q.join(","))throw Error("atlas equivalence");
function exact(A,B,C,fn,cb){
 const ids=[A,B,C].map((a,k)=>new Map(a.map((u,j)=>[u,j+68*k]))),
 adj=Array.from({length:204},()=>[]),tri=[],live=new Uint8Array(204).fill(1),pick=[];
 for(const u of A){
  const [x,y]=unpack(u);
  for(const z of F){
   const [v,w]=fn(x,y,z);
   if(!ids[1].has(v)||!ids[2].has(w))continue;
   const keys=[ids[0].get(u),ids[1].get(v),ids[2].get(w)],j=tri.length;
   tri.push({x,y,z,keys});
   for(const k of keys)adj[k].push(j);
  }
 }
 let nodes=0,covers=0;
 function walk(use){
  nodes++;
  if(use===204){
   const pts=pick.map(x=>tri[x]);covers++;
   const recon=[0,1,2].map((_,j)=>sorted(pts.map(({x,y,z})=>j===0?key(x,y):fn(x,y,z)[j-1])));
   if(pts.length!==68||recon.some((a,i)=>a.join(",")!==[A,B,C][i].join(",")))throw Error("positive exact cover replay");
   cb(pts);return;
  }
  let best=null;
  for(let j=0;j<204;j++)if(live[j]){
   const q=adj[j].filter(k=>tri[k].keys.every(i=>live[i]));
   if(!q.length)return;
   if(!best||q.length<best.length){best=q;if(q.length===1)break;}
  }
  for(const i of best){
   const q=tri[i].keys;for(const j of q)live[j]=0;
   pick.push(i);walk(use+3);pick.pop();for(const j of q)live[j]=1;
  }
 }
 walk(0);
 return {nodes,covers,tri:tri.length,edgeZeros:adj.filter(a=>!a.length).length};
}
function six({i,L}){
 const R=[];
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){
  const record=exact(L[a],L[b],L[c],(x,y,z)=>[key(x,z),key(y,z)],()=>{});
  R.push({a,b,c,...record});
 }
 return {i,R};
}
const normals=F.flatMap(y=>F.map(z=>[1,y,z])).concat(F.map(z=>[0,1,z]),[[0,0,1]]);
function planeMax(pts){
 let mx=0;
 for(const [a,b,c] of normals){
  const f=new Uint8Array(17);
  for(const {x,y,z} of pts){const k=++f[(a*x+b*y+c*z)%17];if(k>mx)mx=k;}
 }
 return mx;
}
function path({i,L}){
 const A=L[0],R=new Set(A),Y=F.map(x=>A.filter(v=>Math.floor(v/17)===x).map(v=>v%17)),pairs=A.map(unpack);
 const C={i,all:0,s1:0,s2:0,s3:0,covers:0,pass7:0,notPlane:[],planePeaks:{},byOffset:[],nodes:0,largest:0};
 for(const d of F){
  const K={d,all:0,s1:0,s2:0,s3:0,covers:0,pass7:0,plane:0};
  for(const a of N)for(const b of N)co:for(const c of N){
   K.all++;
   for(const [x,y] of pairs)if(!Y[y].some(z=>R.has(key(z,(a*x+b*y+c*z+d)%17))))continue co;
   K.s1++;
   for(const [y,z] of pairs)if(!F.some(x=>R.has(key(x,y))&&R.has(key(z,(a*x+b*y+c*z+d)%17))))continue co;
   K.s2++;
   for(const [z,w] of pairs)if(!F.some(y=>R.has(key(y,z))&&R.has(key(m((w-b*y-c*z-d)*inv[a]),y))))continue co;
   K.s3++;
   const V=exact(A,A,A,(x,y,z)=>[key(y,z),key(z,(a*x+b*y+c*z+d)%17)],pts=>{
    const max=planeMax(pts);C.planePeaks[max]=(C.planePeaks[max]??0)+1;
    if(A7.some(([a,b,c])=>pts.reduce((s,r)=>s+PW[r.x][a]*PW[r.y][b]*PW[r.z][c],0)%17))return;
    K.pass7++;
    if(pts.every(({x,z})=>(x+z)%17===0))K.plane++;
    else C.notPlane.push({a,b,c,d,pts});
   });
   K.covers+=V.covers;C.nodes+=V.nodes;C.largest=Math.max(C.largest,V.nodes);
  }
  for(const j of ["all","s1","s2","s3","covers","pass7"])C[j]+=K[j];
  C.byOffset.push(K);
 }
 return C;
}
const S=U.slice(0,2).map(six),P=U.slice(0,2).map(path);
if(S.some(r=>r.R.some(r=>r.covers)))throw Error("six-cycle candidate");
if(P.some(r=>Object.keys(r.planePeaks).some(n=>+n<=11)))throw Error("plane cap survivor");
console.log(JSON.stringify({model:U.map(({L,g,...a})=>({...a,g,phaseCount:L.length})),six:S,path:P}));
