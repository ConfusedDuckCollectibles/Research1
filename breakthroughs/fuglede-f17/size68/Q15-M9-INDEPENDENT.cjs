
"use strict";
// Independent Q15 monic degree-nine audit. Literal 68-site grid is the only mathematical fixture.
const Q=[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285];
const F=Array.from({length:17},(_,i)=>i),N=F.slice(1),m=x=>(x%17+17)%17,inv=F.map(x=>N.find(y=>x*y%17===1)||0);
const bit=x=>1<<x,U=(1<<17)-1,bs=x=>{const a=[];for(;x;x&=x-1)a.push(31-Math.clz32(x&-x));return a;};
const mask=a=>a.reduce((s,x)=>s|bit(x),0),abs=(a,s)=>{if(!a)throw Error(s);};
const pop=new Uint8Array(1<<17);for(let k=1;k<pop.length;k++)pop[k]=pop[k>>1]+(k&1);
const un=z=>[Math.floor(z/17),z%17];
const power=F.map(x=>F.reduce((a,j)=>(a.push(j?a[j-1]*x%17:1),a),[]));
const shifted=F.map(z=>F.map(x=>bit(m(x+z))));
const affine=N.flatMap(a=>F.map(b=>F.map(x=>bit(m(a*x+b)))));
const move=(A,P)=>A.reduce((v,x)=>v|P[x],0);
const orbit=A=>Math.min(...affine.map(P=>move(A,P)));
const tr=A=>Math.min(...shifted.map(P=>move(A,P)));
const ts=F.concat(17),literalRows=ts.map(s=>F.map(y=>Q.filter(z=>{const [a,b]=un(z);return (s===17?a:m(b-s*a))===y;})));
const T=ts.filter(s=>!literalRows[s].every(L=>L.length===4)),xset=R=>R.map(u=>Math.floor(u/17));
abs(T.join()=== "0,1,3,4,8,11,13,16","exceptional profiles of the pinned grid");
abs(Math.max(...literalRows.flat().map(R=>R.length))===9,"literal Q peak");
const A3=T.indexOf(3),A4=T.indexOf(4),all=T.map((_,i)=>i),rest=all.filter(i=>i!==A3&&i!==A4);
// Rebuild independent local row support. Domain uses exact abscissae/differences, not projective slope labels.
const maskTransform=new Uint32Array(1<<17).fill(1<<17);
const mkDom=A=>{
 const key=mask(A);if(maskTransform[key]!==1<<17)return maskTransform[key];
 const O=affine.map(P=>move(A,P)),min=Math.min(...O);for(const z of O)maskTransform[z]=min;return min;
};
const localDomains=T.map(s=>[...new Set(literalRows[s].filter(R=>R.length>=6).map(R=>mkDom(xset(R))))].sort((a,b)=>a-b).map(bs));
const shiftCache=new Map();
function legalTapes(X,allowed,any=false){
 const slopes=bs(allowed),n=X.length;
 // Form exact possible ordinate differences given each ordered abscissa difference.
 if(!shiftCache.has(allowed))shiftCache.set(allowed,F.map(d=>F.map(t=>mask(slopes.map(s=>m(t+d*s))))));
 const y=new Int8Array(n).fill(-1),A=shiftCache.get(allowed),sol=[];
 const diff=X.map((u,i)=>X.map((v,j)=>m(u-v)));
 y[0]=0;
 const rec=d=>{
  if(d===n){sol.push(Array.from(y));return any;}
  let v=-1,L=0,score=18;
  for(let i=n-1;i>=1;i--)if(y[i]<0){
   let cand=U;for(let j=0;j<n&&cand;j++)if(y[j]>=0)cand&=A[diff[i][j]][y[j]];
   if(!cand)return false;if(pop[cand]<score){score=pop[cand];v=i;L=cand;}
  }
  for(;L;L&=L-1){
   const a=31-Math.clz32(L&-L),cnt=new Uint8Array(17);let ok=true;
   for(let j=0;j<n;j++)if(y[j]>=0&&++cnt[m((a-y[j])*inv[diff[v][j]])]===4){ok=false;break;}
   if(ok){y[v]=a;const close=rec(d+1);y[v]=-1;if(close)return true;}
  }
  return false;
 };
 rec(1);return sol;
}
function supportOrbits(k){
 const reps=[],seen=new Uint8Array(1<<17);
 for(let b=0;b<=U;b++)if(pop[b]===k&&!seen[b]){
  const a=bs(b);for(const P of affine)seen[move(a,P)]=1;reps.push(b);
 }
 return reps;
}
const Memo=new Map(),cls=[8,9].map(supportOrbits);
function good(b,dom){
 return dom.every(X=>{const k=b+":"+mask(X);if(!Memo.has(k))Memo.set(k,legalTapes(X,b,true).length===1);return Memo.get(k);});
}
const catDomains=localDomains.map(D=>cls.map(r=>r.filter(b=>good(b,D))));
function cp(R){
 const p=F.map((_,j)=>R.reduce((v,x)=>v+power[x][j],0)%17),c=[1];
 for(let j=1;j<=9;j++)c[j]=m(-inv[j]*c.slice(0,j).reduce((a,k,i)=>a+k*p[j-i],0));
 return c.slice(1);
}
function catalog(A,canonical){
 const R=A[0].flatMap(b=>bs(b).map(x=>bs(b).concat(x))).concat(A[1].map(bs)),res=new Map();
 for(const orig of R){
  const center=m(orig.reduce((a,b)=>a+b,0)*inv[9]),W=N.map(a=>{
   const roots=orig.map(x=>m(a*(x-center))).sort((a,b)=>a-b);return [roots.join(","),roots];
  });
  if(canonical)W.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
  for(const [k,h] of canonical?W.slice(0,1):W)res.set(k,h);
 }
 return [...res.values()].map(h=>{
  const c=cp(h),b=mask(h);
  abs(c[0]===0,"centered counted with multiplicity");
  abs(F.every(t=>((c.reduce((v,a)=>m(v*t+a),1)===0)===Boolean(b&bit(t)))),"exact roots by direct polynomial evaluation");
  if(pop[b]===8){
   const x=h.find((x,i)=>i&&x===h[i-1]);
   abs(F.map((_,j)=>j===0?9:(9-j)*c[j-1]).slice(0,9).reduce((a,b)=>m(a*x+b),0)===0,"formal derivative at repeated root");
  }
  return {c,b,tr:tr(bs(b)),root:h};
 });
}
const R=catDomains.map((z,i)=>catalog(z,i===A3));
const templates=new Map(),cache=new Map();
function bands(s,i,low) {
 const k=s+":"+low;
 if(!templates.has(k))templates.set(k,literalRows[s].map((R,j)=>({keys:R,z:s*17+j,X:xset(R)})).filter(row=>row.keys.length>=low));
 return templates.get(k);
}
function shapes(i,b,low) {
 const k=i+":"+b+":"+low;if(!cache.has(k))cache.set(k,bands(T[i],i,low).map(row=>{
  const v=legalTapes(row.X,b);
  abs(v.length,"local support witness exists for every tested actual long row");return {...row,v};
 }));
 return cache.get(k);
}
// The offset CSP is on row nodes rather than the original point potential forest.
// Growing prefix: at candidate state recompute offset consistency via paths on literal row intersections.
const pairInfo=new Map();
function hasOffset(rows){
 rows=rows.slice().sort((a,b)=>a.v.length-b.v.length||b.keys.length-a.keys.length||a.z-b.z);
 const prec=rows.map((A,i)=>rows.slice(0,i).flatMap((B,j)=>{
  const key=A.z*289+B.z;
  if(!pairInfo.has(key)){
   const k=A.keys.findIndex(p=>B.keys.includes(p));
   pairInfo.set(key,k<0?null:[k,B.keys.indexOf(A.keys[k])]);
  }
  const pos=pairInfo.get(key);return pos?[[j,...pos]]:[];
 }));
 const cur=[],n=rows.length,adj=rows.map(()=>[]);let visits=0;
 const potentials=new Int16Array(n),visited=new Uint8Array(n),q=new Int8Array(n);
 // Offsets of previously independent components may move. BFS recomputes from scratch after each insertion.
 function valid(k){
  visited.fill(0);
  for(let j=0;j<=k;j++)if(!visited[j]){
   let a=0,b=1;q[0]=j;visited[j]=1;potentials[j]=0;
   while(a<b){
    const u=q[a++],h=potentials[u];
    for(const [v,i,j] of adj[u]){
      const need=m(h+cur[u][i]-cur[v][j]);
      if(visited[v]){if(potentials[v]!==need)return false;}
      else{visited[v]=1;potentials[v]=need;q[b++]=v;}
    }
   }
  }
  return true;
 }
 function go(k){
  visits++;
  if(k===n)return true;
  for(const [j,x,y] of prec[k]){adj[k].push([j,x,y]);adj[j].push([k,y,x]);}
  let pass=false;
  for(const v of rows[k].v){cur[k]=v;if(valid(k)&&go(k+1)){pass=true;break;}}
  adj[k].length=0;for(const [j] of prec[k])adj[j].pop();
  return pass;
 }
 return {pass:go(0),visits};
}
function prep(){
 const p3=[...new Set(R[A3].map(x=>x.tr))],p4=[...new Set(R[A4].map(x=>x.tr))],S=new Set();let visits=0;
 for(const a of p3)for(const b of p4){
   const j=hasOffset([...shapes(A3,a,6),...shapes(A4,b,6)]);
   visits+=j.visits;if(j.pass)S.add(a+":"+b);
 }
 const pairs=[];
 for(const a of R[A3])for(const b of R[A4])if(S.has(a.tr+":"+b.tr))pairs.push([a,b]);
 // Positive control: identical row conditions in a single slope are simultaneously feasible.
 const one=shapes(A3,p3[0],6);abs(hasOffset(one).pass,"positive nonempty row offsets");
 return {pairs,visits,supports:[p3.length,p4.length],supportsCompatible:S.size,
  rowLengths:T.map(s=>literalRows[s].filter(a=>a.length>=6).map(a=>a.length)),
  localPaletteOrbits:T.map((t,i)=>[t,...catDomains[i].map(a=>a.length)]),
  tables:R.map((a,i)=>[T[i],a.length,a.filter(v=>pop[v.b]===8).length])};
}

function gaussian(A){
 const n=A.length,H=A.map((a,i)=>[...a,...A.map((_,j)=>Number(i===j))]);
 for(let j=0;j<n;j++){
  const i=H.findIndex((a,k)=>k>=j&&a[j]);abs(i>=0,"exact residual Vandermonde");
  [H[i],H[j]]=[H[j],H[i]];
  const w=inv[H[j][j]];for(let k=0;k<2*n;k++)H[j][k]=m(H[j][k]*w);
  for(let k=0;k<n;k++)if(k!==j){const u=H[k][j];for(let l=0;l<2*n;l++)H[k][l]=m(H[k][l]-u*H[j][l]);}
 }
 return H.map(r=>r.slice(n));
}
const difference=T.map(s=>m((s-3)*(s-4))),Line=T.map(s=>[m(4-s),m(s-3)]);
const weight=T.map(s=>inv[T.reduce((v,u)=>u===s?v:m(v*(s-u)),1)]);
const mapPlans=new Map();
function plan(ids,K){
 const c=ids.join(':');if(mapPlans.has(c))return mapPlans.get(c);
 const n=ids.length,FH=gaussian(ids.map(i=>power[T[i]].slice(0,n))),L=rest.filter(i=>!ids.includes(i));
 const V=ids.map((l,j)=>L.map(i=>m(difference[i]*inv[difference[l]]*FH.reduce((v,A,k)=>v+power[T[i]][k]*A[j],0))));
 const a=V.map((r,j)=>F.map(v=>Uint8Array.from(r,k=>m(v*k))));
 const ret={L,V,a};mapPlans.set(c,ret);return ret;
}
function trie(S,k=1){
 if(k===6)return {p:S};
 const A=Array(17).fill(null);
 for(const o of S)(A[o.c[k]]??=[]).push(o);
 const L=F.filter(x=>A[x]);
 for(const x of L)A[x]=trie(A[x],k+1);
 return {A,L};
}
const tries=R.map(D=>trie(D)),single=R.map(D=>new Map());
function balanced(m,degree){
 for(let k=0;k<=6-degree;k++){
  if(m.reduce((z,p,i)=>z+weight[i]*power[T[i]][k]*p.c[degree-1],0)%17)return false;
 }
 return true;
}
function finish(fixture,lo=0,hi=fixture.pairs.length){
 const counts=new Uint32Array(704), steps=Array(9).fill(0),tests=Array(9).fill(0);
 const supportMemo=new Map();let status=0,terminal=0,before=0;
 let sig=2166136261>>>0;const scatter=s=>{for(let i=0;i<s.length;i++)sig=Math.imul(sig^s.charCodeAt(i),16777619)>>>0;};
 for(let ix=lo;ix<hi;ix++){
  const pair=fixture.pairs[ix],A=tries.slice();
  if(!single[A3].has(pair[0]))single[A3].set(pair[0],trie([pair[0]]));
  if(!single[A4].has(pair[1]))single[A4].set(pair[1],trie([pair[1]]));
  A[A3]=single[A3].get(pair[0]);A[A4]=single[A4].get(pair[1]);
  function search(j,A){
   if(j===7){
    const cand=[],tuple=[];
    function go(i){
     if(i===8){
      abs([2,3,4,5,6].every(j=>balanced(tuple,j)),"independent dual snapshot balances");
      const sig=tuple.map(o=>o.b).join(':');
      if(!supportMemo.has(sig)){
       const rec=hasOffset(tuple.flatMap((x,i)=>shapes(i,x.b,8)));
       supportMemo.set(sig,rec.pass);
      }
      if(supportMemo.get(sig))status++;
      counts[ix]++;terminal++;return;
     }
     for(const x of A[i].p){tuple[i]=x;go(i+1);}
    }
    go(0);return;
   }
   const heavy=[A[A3].L[0],A[A4].L[0]],line=Line.map(([a,b])=>m(a*heavy[0]+b*heavy[1]));
   const piv=rest.slice().sort((a,b)=>A[a].L.length-A[b].L.length||a-b).slice(0,j-1);
   const {L,V,a}=plan(piv,j),U=A.slice(),dim=L.length;
   const aim=L.map((i,k)=>m(line[i]-piv.reduce((c,j,t)=>c+V[t][k]*line[j],0)));
   const partial=piv.map(()=>new Uint8Array(dim));
   function go(i,last){
    if(i===piv.length){
      tests[j]++;
      for(let k=0;k<dim;k++){const u=A[L[k]].A[last[k]];if(!u)return;U[L[k]]=u;}
      steps[j]++;
      U[A3]=A[A3].A[heavy[0]];U[A4]=A[A4].A[heavy[1]];
      search(j+1,U);return;
    }
    const k=piv[i],arr=partial[i],f=a[i];
    for(const u of A[k].L){
     U[k]=A[k].A[u];
     const g=f[u];
     for(let z=0;z<dim;z++){const w=g[z]+last[z];arr[z]=w>=17?w-17:w;}
     go(i+1,arr);
    }
   }
   go(0,aim);
  }
  search(2,A);
  scatter(pair[0].root.join(',')+';'+pair[1].root.join(',')+'='+counts[ix]+'|');
 }
 return {lo,hi,terminal,status,supportTests:supportMemo.size,tests,steps,counts:[...counts].slice(lo,hi),pairCounterFnv1a32:sig.toString(16)};
}
function run(lo,hi){
 const r=prep(),{pairs,...p}=r;const span=finish(r,lo??0,hi??pairs.length);
 return {pre:{...p,pairs:pairs.length},span};
}

function simpler(){
 const catalog8=(S,single)=>{
  const A=new Map();
  for(const m0 of S){
   const bs0=bs(m0),mu=m(bs0.reduce((a,b)=>a+b,0)*inv[8]);
   const Z=N.map(a=>bs0.map(x=>m(a*(x-mu))).sort((a,b)=>a-b));
   for(const z of single?Z.sort((a,b)=>a.join(',')<b.join(',')?-1:a.join(',')>b.join(',')?1:0).slice(0,1):Z){
    A.set(mask(z),{c:cp(z).slice(0,8),b:mask(z)});
   }
  }
  return [...A.values()];
 };
 const rel=(u,SL)=>{
  const invW=gaussian(u.map(i=>power[T[i]].slice(0,u.length)));
  return SL.map(j=>u.map((i,k)=>m(invW.reduce((v,row,l)=>v+row[k]*power[T[j]][l],0))));
 };
 const once=(omit,best)=>{
  const L=all.filter(i=>T[i]!==omit);
  // Normalize just one local scale orbit; no upper cutoff applicable to polynomial gauges at other axes.
  const i0=best?L.slice().sort((i,j)=>catDomains[i][0].length-catDomains[j][0].length||i-j)[0]:L[0],A=L.map(i=>catalog8(catDomains[i][0],i===i0));
  const plans=new Map(),ph=Array(8);let terminal=0,good=0,visits=0;
  function scan(j,U){
   if(j===L.length-1){
    const g=(i)=>{
     if(i===L.length){
      terminal++;
      const out=hasOffset(L.flatMap((j,k)=>shapes(j,ph[k].b,8)));visits+=out.visits;if(out.pass)good++;return;
     }
     for(const x of U[i]){ph[i]=x;g(i+1);}
    };
    g(0);return;
   }
   const buckets=U.map(o=>{
    const A=Array(17).fill(null);for(const p of o)(A[p.c[j-1]]??=[]).push(p);return {A,V:F.filter(x=>A[x])};
   });
   const piv=L.map((_,i)=>i).sort((u,v)=>buckets[u].V.length-buckets[v].V.length||u-v).slice(0,j+1);
   const away=L.map((_,i)=>i).filter(i=>!piv.includes(i));
   const k=string(piv)+';'+string(away),rhs=plans.get(k)??rel(piv.map(i=>L[i]),away.map(i=>L[i]));
   plans.set(k,rhs);
   const T0=U.slice(),v=[];
   function fill(q){
    if(q===piv.length){
     for(let k=0;k<away.length;k++){
      const a=buckets[away[k]].A[m(rhs[k].reduce((r,x,i)=>r+x*v[i],0))];if(!a)return;
      T0[away[k]]=a;
     }
     scan(j+1,T0);return;
    }
    const i=piv[q];for(const t of buckets[i].V){v[q]=t;T0[i]=buckets[i].A[t];fill(q+1);}
   }
   fill(0);
  }
  const string=x=>x.join(',');
  scan(2,A);
  return {omit,normalized:T[i0],counts:A.map(o=>o.length),terminal,offsetVisits:visits,survivors:good};
 };
 const V=[false,true].flatMap(g=>[3,4].map(x=>once(x,g)));
 abs(V.every(x=>x.survivors===0&&x.terminal>0),"inherited simple-root exclusion in necessary pair omissions");
 return V;
}
function connected(a,b){
 const rows=[...literalRows[a],...literalRows[b]],adj=new Map(Q.map(q=>[q,new Set()]));
 for(const r of rows)for(const p of r)for(const q of r)adj.get(p).add(q);
 const S=new Set([Q[0]]),pending=[Q[0]];
 for(let i=0;i<pending.length;i++)for(const j of adj.get(pending[i]))if(!S.has(j)){S.add(j);pending.push(j);}
 abs(S.size===68,"Q15 regular slopes 2,5 connected");return S.size;
}

function gramControls(){
 function rank(a){
  const A=a.map(l=>l.slice());let k=0;
  for(let j=0;j<A[0].length;j++){
   let i=A.findIndex((r,s)=>s>=k&&r[j]);if(i<0)continue;
   [A[i],A[k]]=[A[k],A[i]];const u=inv[A[k][j]];
   for(let h=k+1;h<A.length;h++){
    const z=m(A[h][j]*u);for(let d=j;d<A[h].length;d++)A[h][d]=m(A[h][d]-z*A[k][d]);
   }
   k++;
  }
  return k;
 }
 const palMask=U^(132399&U),mon=F.slice(0,5).map(n=>F.slice(0,n+1).flatMap(i=>F.slice(0,n-i+1).map(j=>[i,j])));
 const out=[];
 for(const n of [10,11]){
  const stats={},four={};
  for(const d of supportOrbits(n)){
   const A=bs(d);
   for(const z of legalTapes(A,palMask)){
    const P=A.map((x,i)=>[x,z[i]]),ranks=mon.map(L=>rank(P.map(([a,b])=>L.map(([i,j])=>power[a][i]*power[b][j]%17))));
    const k=ranks.join(',');stats[k]=(stats[k]??0)+1;
    if(n===10&&ranks[3]===9){
     let c=0;for(const s of F)for(const t of F)if(P.filter(([x,y])=>m(y-s*x)===t).length===4)c++;
     four[c]=(four[c]??0)+1;
    }
   }
  }
  out.push({n,stats,four});
 }
 abs(out[0].stats["1,3,6,9,10"]===24&&out[0].stats["1,3,6,10,10"]===11&&out[1].stats["1,3,6,9,11"]===2,"Q15 local determinant hypotheses");
 return out;
}

const up={simple:simpler(),quotientConnectivity:connected(2,5),gramControls:gramControls()};

if(typeof process==="object"){
 const [u,v]=process.argv.slice(2).map(Number);
 const z=run(u,v);console.log(JSON.stringify({...z,up},null,2));
}
