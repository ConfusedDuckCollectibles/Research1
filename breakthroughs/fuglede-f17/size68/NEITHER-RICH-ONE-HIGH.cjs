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
const key=t=>t.join(",");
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
const cells=new Map(),ans=[];
for(const {i,Q} of models){ const T=i===14?[0,4,8,9,10,11,14,16]:[0,1,3,4,8,11,13,16];
 for(const a of T){
  const rows=F.map(b=>Q.filter(pt=>{const x=(pt/17)|0,y=pt%17; return (a===17?x:m(y-a*x))===b;}).map(pt=>a===17?pt%17:(pt/17)|0));
  const profiles=rows.map(r=>r.length);
  const dm=[...new Set(rows.filter(r=>r.length>=6).map(r=>marked(mask(r))))].sort((a,b)=>a-b);
  const limits=[];
  for(const k of [7,8,9]){
   const M=marks(17-k);let pass=0, nodes=0;const allowed=[];const per=dm.map(()=>0);
   for(const s of M){
    let ok=true;
    for(let j=0;j<dm.length;j++){
     const d=dm[j], key=d+":"+s;
     if(!cells.has(key)){
      const rr=gate(s|B(17),pop[d],4,F.filter(x=>d&B(x)));
      cells.set(key,rr.complete>0); nodes+=rr.nodes;
     }
     if(cells.get(key))per[j]++;else ok=false;
    }
    if(ok){pass++;allowed.push(s);}
   }
   limits.push({k,pa:M.length,pass,per,nodes,allowed});
  }
  ans.push({i,a,profiles,dm,limits});
 }
}

if(ans.some(a=>a.limits[0].pass!==0))throw Error("eight-direction minimum");
const data=ans.map(({i,a,limits})=>[i,a,...limits.filter(r=>r.k===8||r.k===9).map(r=>r.allowed)]);
const get=(i,a,k)=>ans.find(r=>r.i===i&&r.a===a).limits.find(z=>z.k===k).allowed;
const twos=[];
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

for(const [ix,k,r,s] of [[14,9,4,10],[15,8,3,4]]){
 const L=get(ix,r,k), R=get(ix,s,k);
 const {Q}=models.find(x=>x.i===ix);
 const norm=(b,u)=>{const C=F.filter(t=>b&B(t)).map(t=>m(u*t));return Math.min(...F.map(v=>mask(C.map(t=>m(t+v)))));};
 const arms=[...new Set(R.flatMap(b=>F.slice(1).map(u=>norm(b,u))))];
 const A=new Map(L.map(b=>[b,shape(r,b,Q)]));
 const C=new Map(arms.map(b=>[b,shape(s,b,Q)]));
 let pass=0,visits=0;
 for(const a of L)for(const b of arms){
  const z=shared([...A.get(a),...C.get(b)]);pass+=z.sol;visits+=z.visits;
 }
 const ctrl=shared([...A.get(L[0]),...A.get(L[0])]).sol;
 if(!ctrl||pass)throw Error("two-axis joint gate");
 twos.push({ix,k,r,s,left:L.length,right:arms.length,total:L.length*arms.length,pass,visits,ctrl});
}
if(get(14,4,8).length||get(14,10,8).length)throw Error("Q14 two 9-directions");
function connected(Q,r,s){
 const l=(k,a)=>m(k%17-a*Math.trunc(k/17));
 const X=[Q[0]],seen=new Set(X);
 for(let i=0;i<X.length;i++)for(const q of Q)
  if(!seen.has(q)&&(l(q,r)===l(X[i],r)||l(q,s)===l(X[i],s))){X.push(q);seen.add(q);}
 return X.length;
}
const conn=models.map(({i,Q})=>({i,L:i===14?[1,2]:[2,5],connected:connected(Q,...(i===14?[1,2]:[2,5]))}));
if(conn.some(x=>x.connected!==68)||conn.some(({i,L})=>L.some(a=>ans.some(r=>r.i===i&&r.a===a))))throw Error("regular directions");
const cf=(roots)=>{let P=[1];for(const t of roots){const Q=new Array(P.length+1).fill(0);P.forEach((a,j)=>{Q[j]=m(Q[j]-a*t);Q[j+1]=m(Q[j+1]+a);});P=Q;}return P.reverse().slice(1);};
const xs=s=>F.filter(x=>!(s&(1<<x)));
function local(a,b,d){
 const sets=d===8?a.map(xs):[...b.map(xs),...a.flatMap(s=>{let S=xs(s);return S.map(t=>S.concat(t));})];
 const lists=new Map(),canon=new Set();
 for(const S of sets){
  const u=m(S.reduce((x,y)=>x+y,0)*iv[d]);
  const Z=S.map(t=>m(t-u));
  let keys=[];
  for(let s=1;s<p;s++){
   const R=Z.map(t=>m(s*t)).sort((a,b)=>a-b),k=R.toString();keys.push(k);if(!lists.has(k))lists.set(k,cf(R));
  }
  keys.sort();canon.add(keys[0]);
 }
 const all=[...lists.values()], reps=[...canon].sort().map(k=>lists.get(k));
 if(all.some(c=>c[0]))throw Error("not centered");
 return {all,reps};
}
function solve(id,d,skip){
 const R=data.filter(r=>r[0]===id&&r[1]!==skip).map(([i,s,a,b])=>({s,...local(a,b,d)}));const k=R.length;
 const gates=R.map(r=>r.all.length),bounds=R.map(r=>r.reps.length);
 const a=R.map((_,i)=>i).sort((a,b)=>bounds[a]-bounds[b]||gates[a]-gates[b]||a-b)[0];R[a].all=R[a].reps;
 const cc=Array(d+1).fill(0),ok=Array(d+1).fill(0),leaves=[];
 let max=0,stop=false,found=0, first=null;
 const lam=new Map();
 function ints(J){
  const key=J.toString();if(lam.has(key))return lam.get(key);
  const A=R.map(({s})=>J.map(j=>J.reduce((u,l)=>j===l?u:m(u*(s-R[l].s)*iv[m(R[j].s-R[l].s)]),1)));
  lam.set(key,A);return A;
 }
 function dfs(j,D,rec){
  if(stop)return;
  if(j>=k-1){found++;if(!first)first={rec,vals:D.map(a=>a[0])};leaves.push(D);return;}
  const V=D.map(arr=>{const L=F.map(()=>null);for(const c of arr)(L[c[j-1]]??=[]).push(c);return {L,S:F.filter(x=>L[x])}});
  const J=R.map((_,i)=>i).sort((a,b)=>V[a].S.length-V[b].S.length||a-b).slice(0,j+1),W=ints(J);
  const C=Array(k).fill(0),I=R.map((_,i)=>i).filter(i=>!J.includes(i));
  const v=Array(j+1).fill(0);
  cc[j]++;
  function choices(h){
   if(stop)return;
   if(h<J.length){for(const x of V[J[h]].S){v[h]=x;C[J[h]]=x;choices(h+1);}return;}
   ++max;
   for(const i of I){
    let z=0;const L=W[i];for(let x=0;x<v.length;x++)z+=L[x]*v[x];
    C[i]=z%17;if(!V[i].L[C[i]])return;
   }
   ok[j]++;dfs(j+1,V.map((r,i)=>r.L[C[i]]),rec.concat([C.slice()]));
  }
  choices(0);
 }
 dfs(2,R.map(r=>r.all),[]);
 return {id,d,skip,axes:R.map(r=>r.s),gates,bounds,normalized:R[a].s,cc,ok,max,stop,found,first,leaves};
}

const O=[];
for(const skip of [null,...data.filter(r=>r[0]===15).map(r=>r[1])]){
 const A=solve(15,8,skip), Q=models.find(r=>r.i===15).Q;
 let N=0,visits=0,pass=0;
 for(const D of A.leaves){
  if(D.some(r=>r.length!==1))throw Error("all residual domains singleton");
  const R=A.axes.flatMap((s,i)=>{
   const c=D[i][0],V=F.filter(t=>c.reduce((a,b)=>m(a*t+b),1)===0);
   if(V.length!==8)throw Error("degree eight root certificate");
   return F.map(b=>Q.filter(pt=>m(pt%17-s*((pt/17)|0))===b))
    .filter(L=>L.length>=8).map(L=>({L,D:gate(B(17)|mask(F.filter(t=>!V.includes(t))),L.length,4,L.map(t=>(t/17)|0)).heights}));
  });
  const x=shared(R);visits+=x.visits;pass+=x.sol;N++;
 }
 if(pass||N!==A.found||A.stop)throw Error("omitted pencil residual");
 O.push({skip,N,visits,pass,coefPrefixes:A.ok,interpTuples:A.max});
}
console.log(JSON.stringify({rowChecks:ans,cache:cells.size,twos,conn,omittedAxes:O}));
