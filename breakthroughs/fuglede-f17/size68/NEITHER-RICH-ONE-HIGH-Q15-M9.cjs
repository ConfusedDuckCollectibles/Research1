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
const models=[{"i":14,"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}];

const outputs=[];
function shape(s,bb,Q){
 const L=F.map(b=>Q.filter(pt=>m(pt%17-s*((pt/17)|0))===b)).filter(r=>r.length>=6);
 const D=L.map(R=>gate(bb|B(17),R.length,4,R.map(pt=>(pt/17)|0)).heights);
 if(D.some(a=>!a.length))throw Error("candidate chart atlas");
 return L.map((R,j)=>({L:R,D:D[j]}));
}
function shared(rows){
 const parent=Array.from({length:289},(_,i)=>i),df=Array(289).fill(0);
 rows.sort((a,b)=>a.D.length-b.D.length||b.L.length-a.L.length);
 let visits=0,sol=0;
 function find(x){let t=0;while(parent[x]!==x){t+=df[x];x=parent[x];}return [x,m(t)];}
 function dfs(j){
  visits++;
  if(j>=rows.length){sol++;return true;}
  const {L,D}=rows[j];
  for(const h of D){
   const tape=[];
   let [p,a]=find(L[0]),ok=true,yes=false;
   for(let t=1;t<L.length;t++){
    const [q,b]=find(L[t]);if(p===q){if(m(b-a)!==h[t]){ok=false;break;}}
    else{tape.push(q);parent[q]=p;df[q]=m(a+h[t]-b);}
   }
   if(ok)yes=dfs(j+1);
   for(const q of tape){parent[q]=q;df[q]=0;}
   if(yes)return true;
  }
  return false;
 }
 dfs(0);
 return {sol,visits};
}

const records=[[0,[1279,1503,1967,2783,4543,4599,6115],[255,447,479,639,735,751,763,765,879,887,943,1151,1215,1247,1263,1271,1275,1277,1343,1375,1391,1405,1439,1455,1463,1487,1495,1499,1501,1511,1523,1631,1659,1695,1711,1719,1723,1743,1767,1839,1871,2175,2271,2295,2299,2399,2427,2429,2547,2655,2679,2903,2987,3027,3043,3167,4287,4319,4595,4597,4733,4957]],[1,[1279,1503,1967,2783,4543,4599,6115],[255,447,479,639,735,751,763,765,879,887,943,1151,1215,1247,1263,1271,1275,1277,1343,1375,1391,1405,1439,1455,1463,1487,1495,1499,1501,1511,1523,1631,1659,1695,1711,1719,1723,1743,1767,1839,1871,2175,2271,2295,2299,2399,2427,2429,2547,2655,2679,2903,2987,3027,3043,3167,4287,4319,4595,4597,4733,4957]],[3,[1279,2783,4543,6115],[255,447,639,735,1151,1215,1247,1263,1271,1275,1277,1375,1391,1439,1463,1487,1511,1659,1695,1719,1723,1767,1871,2271,2295,2399,2547,2655,2679,2903,2987,4287,4597,4733,4957]],[4,[1279,2783,4543,6115],[255,447,639,735,1151,1215,1247,1263,1271,1275,1277,1375,1391,1439,1463,1487,1511,1659,1695,1719,1723,1767,1871,2271,2295,2399,2547,2655,2679,2903,2987,4287,4597,4733,4957]],[8,[1279,1503,1967,2783,4543,4599,6115],[255,447,479,639,735,751,763,765,879,887,943,1151,1215,1247,1263,1271,1275,1277,1343,1375,1391,1405,1439,1455,1463,1487,1495,1499,1501,1511,1523,1631,1659,1695,1711,1719,1723,1743,1767,1839,1871,2175,2271,2295,2299,2399,2427,2429,2547,2655,2679,2903,2987,3027,3043,3167,4287,4319,4595,4597,4733,4957]],[11,[1503,2783,4543],[255,447,479,639,735,751,765,863,879,887,891,943,951,1247,1263,1275,1343,1375,1391,1405,1439,1455,1463,1469,1487,1495,1499,1501,1511,1523,1631,1659,1711,1719,1767,1839,2175,2271,2367,2427,2519,2547,2553,2655,2679,2903,2987,3167,3415,4287,4319,4733]],[13,[1279,1503,1967,2783,4543,4599,6115],[255,447,479,639,735,751,763,765,879,887,943,1151,1215,1247,1263,1271,1275,1277,1343,1375,1391,1405,1439,1455,1463,1487,1495,1499,1501,1511,1523,1631,1659,1695,1711,1719,1723,1743,1767,1839,1871,2175,2271,2295,2299,2399,2427,2429,2547,2655,2679,2903,2987,3027,3043,3167,4287,4319,4595,4597,4733,4957]],[16,[1503,2783,4543],[255,447,479,639,735,751,765,863,879,887,891,943,951,1247,1263,1275,1343,1375,1391,1405,1439,1455,1463,1469,1487,1495,1499,1501,1511,1523,1631,1659,1711,1719,1767,1839,2175,2271,2367,2427,2519,2547,2553,2655,2679,2903,2987,3167,3415,4287,4319,4733]]];
const FQ=models.find(x=>x.i===15).Q;

function marked(s){
 let a=s;const t=F.filter(x=>s&B(x));
 for(let u=1;u<17;u++)for(const v of F)a=Math.min(a,mask(t.map(x=>m(u*x+v))));
 return a;
}
function marks(k){
 const seen=new Set(),out=[];
 for(let s=0;s<=U;s++)if(pop[s]===k&&!seen.has(s)){
  const t=F.filter(x=>s&B(x));
  for(let a=1;a<17;a++)for(const b of F)seen.add(mask(t.map(x=>m(a*x+b))));
  out.push(s);
 }
 return out;
}
function checkPrior(){
 const C=new Map();
 for(const [s,b8,b9] of records){
  const raw=F.map(z=>FQ.filter(t=>m(t%17-s*((t/17)|0))===z).map(t=>(t/17)|0)).filter(L=>L.length>=6);
  const D=[...new Set(raw.map(r=>marked(mask(r))))].map(y=>F.filter(t=>y&B(t)));
  for(const [k,expected] of [[8,b8],[9,b9]]){
   const out=marks(17-k).filter(M=>D.every(L=>{
    const j=M+":"+mask(L);if(!C.has(j))C.set(j,gate(M|B(17),L.length,4,L).complete>0);return C.get(j);
   }));
   if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("row palette census");
  }
 }
 return C.size;
}
const checked=checkPrior();

const cf=(S)=>{let P=[1];for(const t of S){const Q=new Array(P.length+1).fill(0);P.forEach((a,j)=>{Q[j]=m(Q[j]-a*t);Q[j+1]=m(Q[j+1]+a);});P=Q;}return P.reverse().slice(1)};
const xmask=(S)=>mask(S),sm=s=>F.filter(x=>!(s&B(x)));
const transMin=z=>{const a=F.filter(x=>z&B(x));let w=U;for(const t of F)w=Math.min(w,xmask(a.map(x=>m(x+t))));return w;};
function catalog([s,a,b],norm){
 const raw=[...a.flatMap(x=>{const J=sm(x);return J.map(t=>J.concat(t));}),...b.map(sm)];
 const K=new Map();
 for(const R of raw){
  const c=m(R.reduce((a,b)=>a+b,0)*iv[9]);
  let min=null;
  for(let a=1;a<17;a++){
   const S=R.map(t=>m((t-c)*a)).sort((a,b)=>a-b),k=S.toString();
   if(min===null||k<min[0])min=[k,S];
   if(!norm)K.set(k,S);
  }
  if(norm)K.set(...min);
 }
 const ans=[...K.values()].map(S=>({C:cf(S),M:transMin(mask(S)),raw:mask(S)}));
 return ans;
}
const R=records.map(a=>({s:a[0],D:catalog(a,a[0]===3)})),a=R.findIndex(x=>x.s===3),b=R.findIndex(x=>x.s===4);
const X=R[a].D,Y=R[b].D,M=[[],[]];
for (const [j,A,r] of [[0,X,3],[1,Y,4]]){
 const S=[...new Set(A.map(x=>x.M))].sort((a,b)=>a-b);
 M[j]=Object.fromEntries(S.map(m=>[m,shape(r,U^m,FQ)]));
}
const N={};let good=0,visits=0;
for(const x of Object.keys(M[0])){
 N[x]={};
 for(const y of Object.keys(M[1])){
  const p=shared([...M[0][x],...M[1][y]]);
  if(p.sol){N[x][y]=true;good++;}
  visits+=p.visits;
 }
}
const total=X.reduce((n,x)=>n+Y.filter(y=>N[x.M][y.M]).length,0);
console.log(JSON.stringify({k:'pre',checked,domains:R.map(a=>[a.s,a.D.length]),supports:M.map(x=>Object.keys(x).length),good,visits,total}));

const plan=new Map();
function wt(ids,others){
 const k=ids.join(",");
 if(!plan.has(k))plan.set(k,others.map(i=>ids.map(j=>ids.reduce((w,h)=>j===h?w:m(w*(R[i].s-R[h].s)*iv[m(R[j].s-R[h].s)]),1))));
 return plan.get(k);
}
const shapeCache=R.map(()=>new Map());
function getShape(i,p){
 const S=shapeCache[i];
 if(!S.has(p.raw)){
  const r=R[i].s,Q=FQ;
  const L=F.map(t=>Q.filter(pt=>m(pt%17-r*((pt/17)|0))===t)).filter(r=>r.length>=8);
  S.set(p.raw,L.map(P=>({L:P,D:gate((U^p.raw)|B(17),P.length,4,P.map(x=>(x/17)|0)).heights})));
 }
 return S.get(p.raw);
}
const sortKeys=(ids,V)=>ids.sort((x,y)=>V[x].S.length-V[y].S.length||x-y);
const accepted=Array(7).fill(0),tested=Array(7).fill(0);
let full=0,status=0,offset=0,coefs=0,boxes=0,pairs=0,max=0,stop=false,idx=0,fo=null;
const argv=typeof process==='object'?process.argv.slice(2):[];
const lo=+(argv[0]??0),hi=+(argv[1]??total),limit=+(argv[2]??1_000_000_000);
if(![lo,hi,limit].every(Number.isSafeInteger)||!(0<=lo&&lo<hi&&hi<=total&&limit>0))throw Error('range');
const ALL=R.map((_,i)=>i),rest=ALL.filter(i=>i!==a&&i!==b);
function search(j,D){
 if(stop)return;
 if(j===7){
  boxes++;
  const Y=Array(8),ord=ALL.slice().sort((a,b)=>D[a].length-D[b].length||a-b);
  function finish(k){
   if(k===8){
    coefs++;
    const V=Y.flatMap((p,i)=>getShape(i,p));
    const z=shared(V);offset+=z.visits;
    if(z.sol){status++;if(fo===null)fo=Y.map(p=>[p.raw,p.C]);}
    return;
   }
   const i=ord[k];for(const y of D[i]){Y[i]=y;finish(k+1);}
  }
  finish(0);return;
 }
 const V=D.map(t=>{const L=F.map(()=>null);for(const a of t)(L[a.C[j-1]]??=[]).push(a);return {L,S:F.filter(x=>L[x])};});
 const led=sortKeys(rest.slice(),V).slice(0,j-1),ids=[a,b,...led],O=ALL.filter(i=>!ids.includes(i)),W=wt(ids,O);
 const values=ids.map(i=>V[i].S),B=new Uint8Array(8),S=new Uint8Array(ids.length);
 S[0]=values[0][0];S[1]=values[1][0];B[a]=S[0];B[b]=S[1];
 function pick(h){
  if(stop)return;
  if(h<ids.length){const i=ids[h];for(const v of values[h]){S[h]=v;B[i]=v;pick(h+1);}return;}
  tested[j]++;if(++max>limit){stop=true;return;}
  for(let x=0;x<O.length;x++){
   let c=0;for(let i=0;i<S.length;i++)c+=S[i]*W[x][i];
   B[O[x]]=c%17;if(!V[O[x]].L[B[O[x]]])return;
  }
  accepted[j]++;search(j+1,V.map((p,i)=>p.L[B[i]]));
 }
 pick(2);
}
const AR=R.map(x=>x.D),rat=[];
function emit(k){console.log(JSON.stringify({pairCount:total,pairs,idx,lo,hi,limit,stop,max,tested,accepted,boxes,coefs,offset,status,fo,k}));}
all:for(const x of X)for(const y of Y){
 if(!N[x.M][y.M])continue;
 if(idx>=hi)break all;
 const i=idx++;
 if(i<lo)continue;
 const Q=AR.slice();Q[a]=[x];Q[b]=[y];search(2,Q);
 if(stop)break all;
 pairs++;
 if(pairs%100===0)emit("checkpoint");
}
emit("final");
if(!stop&&pairs!==hi-lo)throw Error('shard coverage');
