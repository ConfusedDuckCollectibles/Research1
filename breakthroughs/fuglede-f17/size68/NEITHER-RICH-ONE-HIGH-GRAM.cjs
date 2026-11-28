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

const result=[];
const me=d=>F.slice(0,d+1).flatMap(a=>F.slice(0,d-a+1).map(b=>[a,b]));
const pow=(x,k)=>{let z=1;while(k--)z=z*x%17;return z};
function rank(M){
 let piv=0;
 for(let j=0;j<M[0].length;j++){
  const k=M.findIndex((a,i)=>i>=piv&&a[j]);if(k<0)continue;
  [M[piv],M[k]]=[M[k],M[piv]];
  for(let i=piv+1;i<M.length;i++)if(M[i][j]){const a=m(M[i][j]*iv[M[piv][j]]);for(let l=j;l<M[i].length;l++)M[i][l]=m(M[i][l]-a*M[piv][l]);}
  piv++;
 }
 return piv;
}

function kernel(T,k){
 let A=T.map(([x,y])=>me(k).map(([a,b])=>m(pow(x,a)*pow(y,b)))),c=A[0].length,piv=[];
 for(let i=0;i<c;i++){
  const j=A.findIndex((v,j)=>j>=piv.length&&v[i]);if(j<0)continue;
  const p=piv.length;piv.push(i);[A[p],A[j]]=[A[j],A[p]];
  A[p]=A[p].map(v=>m(v*iv[A[p][i]]));
  for(let j=0;j<A.length;j++)if(j!==p){const t=A[j][i];A[j]=A[j].map((v,k)=>m(v-t*A[p][k]));}
 }
 return [...Array(c).keys()].filter(i=>!piv.includes(i)).map(i=>Array.from({length:c},(_,j)=>j===i?1:piv.includes(j)?m(-A[piv.indexOf(j)][i]):0));
}
function dir([x,y],[u,v]){const d=m(x-u);return d?m((y-v)*iv[d]):17}
function info(t,z){
 const R=t.map((x,i)=>[x,z[i]]),K=kernel(R,3);
 if(K.length!==1)return {K:K.length,R};
 const C=K[0],M=me(3),v=(x,y)=>m(M.reduce((s,[a,b],i)=>s+C[i]*pow(x,a)*pow(y,b),0)),
 V=F.flatMap(x=>F.filter(y=>!v(x,y)).map(y=>[x,y]));
 const fac=P.flatMap(s=>F.filter(z=>F.every(x=>s===17?!v(z,x):!v(x,m(z+s*x)))).map(z=>[s,z]));
 const inf=P.filter(s=>!m(M.reduce((q,[a,b],i)=>a+b===3?q+C[i]*(s===17?(a===0?1:0):pow(s,b)):q,0)));
 const stat={};
 for(const [x,y] of V){
  const dx=m(M.reduce((q,[a,b],i)=>a?q+C[i]*a*pow(x,a-1)*pow(y,b):q,0));
  const dy=m(M.reduce((q,[a,b],i)=>b?q+C[i]*b*pow(x,a)*pow(y,b-1):q,0));
  stat[dx||dy?1:0]=(stat[dx||dy?1:0]??0)+1;
 }
 const cap=P.filter(s=>s!==17).map(s=>Math.max(...F.map(z=>R.filter(([x,y])=>m(y-s*x)===z).length)));
 return {R,C,sz:V.length,inf,fac,stat,cap};
}
function ker(A){
 let w=A[0].length,piv=[];
 for(let j=0;j<w;j++){
  let r=A.findIndex((u,i)=>i>=piv.length&&u[j]);if(r<0)continue;
  let q=piv.length;piv.push(j);[A[q],A[r]]=[A[r],A[q]];A[q]=A[q].map(u=>m(u*iv[A[q][j]]));
  for(let r=0;r<A.length;r++)if(r!==q){let s=A[r][j];A[r]=A[r].map((u,i)=>m(u-s*A[q][i]));}
 }
 return [...Array(w).keys()].filter(i=>!piv.includes(i)).map(i=>Array.from({length:w},(_,j)=>j===i?1:piv.includes(j)?m(-A[piv.indexOf(j)][i]):0));
}


for(const {i,g} of models)for(const n of [10,11]){
 const R={},G={},eta={};
 let N=0;
 for(const {t} of domains(n))for(const h of gate(g,n,4,t).heights){
  N++;
  const H=F.slice(0,5).map(d=>rank(t.map((x,j)=>me(d).map(([a,b])=>m(pow(x,a)*pow(h[j],b))))));
  const k=H.toString();R[k]=(R[k]??0)+1;
  const rr=info(t,h),k2=rr.K!==undefined?"none":[rr.fac.length,rr.inf.length,rr.sz].join();
  G[k2]=(G[k2]??0)+1;
  const W=ker(me(3).map(([a,b])=>t.map((x,j)=>m(pow(x,a)*pow(h[j],b)))));
  if(n===10&&W.length===1){const q=W[0].filter(x=>x).length;eta[q]=(eta[q]??0)+1;}
  const degree=H.reduce((d,r,j)=>d+j*(r-(H[j-1]??0)),0);
  if(H[4]!==n||H[2]!==6||H[3]<9||n===11&&6*n+2*degree>=17*n-68)throw Error("rank budgets");
 }
 result.push({i,n,N,R,G,eta});
}
const es=[0,1,1,2,2,2,3,3,3,4];
const Hd=Array.from({length:11},(_,d)=>es.reduce((v,e)=>v+Math.max(d+1-e,0),0));
const Qd=Array.from({length:11},(_,d)=>es.reduce((v,e)=>v+Math.max(d+e-10,0),0));
const lower=Hd.map((r,d)=>r-Qd[d]);
if(lower.slice(0,10).some((r,d)=>r+lower[9-d]!==68)||lower[10]!==68)throw Error("exact Hilbert values");
console.log(JSON.stringify({atlas:result,es,Hd,Qd,lower}));
