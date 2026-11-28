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

const R=[[6,6,4],[6,7,4],[11,11,4],[12,11,4]].map(a=>run(...a));
return R;
}

const D=planarCatalog(),J=D.slice(0,3);

const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>m(x*y)===1)??0),mk=A=>A.reduce((s,x)=>s|1<<x,0);
function cn(A){
 let b=1<<17,a0,z0;
 for(const a of F.slice(1))for(const z of F){const q=mk(A.map(x=>m(a*x+z)));if(q<b){b=q;a0=a;z0=z;}}
 return {b,a:a0,z:z0};
}
function bins(X){const n=new Map();
 for(const {M,A} of X.alive){const k=mk(M);if(!n.has(k))n.set(k,new Set());n.get(k).add(mk(A));}
 return n;
}
const doms=[bins(J[0]),bins(J[1])];
function common(Q){
 const {S,grid}=Q,R=P.filter(s=>!S.includes(s));
 return R.map(s=>{
  const D=F.map(t=>F.filter(x=>s===17?grid[17*t+x]==='1':grid[17*x+m(s*x+t)]==='1')).map(X=>{if(X.length!==6)throw Error('regular');return cn(X).b;});
  return {s,k:doms.map(a=>[...a].filter(([,b])=>D.every(x=>b.has(x))).map(([a])=>a))};
 });
}
function lifts(S,X){
 const v=S[0],T=S.filter(a=>a!==v).map(x=>x===17?0:iv[m(x-v)]),{b,a,z}=cn(T);
 return X.alive.filter(A=>mk(A.M)===b).flatMap(({A,forms})=>forms.map(({h})=>
 A.map((u,i)=>{const y=m(iv[a]*(h[i]-z*u));return [y,m(u+v*y)];})));
}
function mkLines(T,h4){
 return P.flatMap(s=>F.flatMap(t=>(T.filter(([x,y])=>(s===17?x:m(y-s*x))===t).length===h4?[s]:[])));
}
function shapes(Q, X){
 const k=common(Q),U=lifts(Q.S,X),allowed=new Set(k.filter(q=>q.k.some(a=>a.length)).map(x=>x.s)),miss6=new Set(k.filter(q=>q.k[0].length).map(x=>x.s));
 const W=U.map(u=>({u,L:mkLines(u,4)}));
 const yes=W.filter(({L})=>L.every(s=>allowed.has(s)));
 return {n:X.n,geo:U.length,has4:W.filter(x=>x.L.length).length,common:k.map(({s,k})=>[s,...k.map(z=>z.length)]),
   survive:yes.length,allMarks:W.map(({L})=>L),hist:yes.map(({L})=>L),sample:yes[0],firstOne:W[0]};
}


const rowDoms=new Set(D[3].alive.map(({A})=>mk(A)));
const fs=require("node:fs"), data=JSON.parse(fs.readFileSync(process.argv[2]||"K11-BOOLEAN-EXPECTED.json","utf8"));
const Qs=data.quintic.flatMap(({S,witness})=>witness.map(x=>({S,...x})));
if(Qs.length!==2)throw Error("two Boolean inputs");
const known=Qs.map(Q=>{
 const grid=Q.grid;if(grid.length!==289||Array.from(grid).filter(x=>x==="1").length!==102)throw Error("grid mass");
 const marked=Q.S.flatMap(s=>F.flatMap(t=>{
  const X=F.filter(x=>grid[17*x+m(s*x+t)]==="1");return X.length===12?[{s,t,mask:cn(X).b}]:[];
 }));
 const miss=[...new Set(marked.map(x=>x.mask).filter(b=>!rowDoms.has(b)))].sort((a,b)=>a-b);
 const [g11,g12]=[shapes(Q,D[2]),shapes(Q,D[3])];
 return {S:Q.S,marked,rejectOnDomain:miss,g11,g12};
});
if(known[0].g12.survive!==0||known[0].g12.geo!==2||known[0].g11.survive!==8||known[0].g11.geo!==14||known[0].rejectOnDomain.length)
 throw Error("remaining K11 shape");
if(known[1].rejectOnDomain.join()!=="12271,23807")throw Error("rejected K11 shape");
const A=D[3];const lines12=A.alive.flatMap(({A,forms})=>forms.map(({h,f})=>{
 if(f.toString(2).replaceAll("0","").length!==8)throw Error("12 directions");
 return mkLines(A.map((x,j)=>[x,h[j]]),4).length;
}));
const hist={};for(const x of lines12)hist[x]=(hist[x]??0)+1;
if(JSON.stringify(hist)!=='{"2":16,"3":74}')throw Error("12 four-line distribution");
console.log(JSON.stringify({catalog:D.map(({alive,forbidden,...x})=>x),rowDomains:[...rowDoms].sort((a,b)=>a-b),fourLinesPer12:hist,models:known},null,2));
