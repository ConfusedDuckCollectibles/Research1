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

const R=[[6,6,4],[6,7,4],[11,11,4],[12,11,4],[11,9,4]].map(a=>run(...a));
return R;
}


const fs=require("node:fs"),Z=JSON.parse(fs.readFileSync(process.argv[2]||"K11-WEIGHTED-EXPECTED.json","utf8"));
const D=planarCatalog(),A12=D[3],J=D.slice(0,3);
if(D[4].shapes!==0)throw Error('11-point minimum ten directions');
const hist=Array(10).fill(0);
for(const q of Z){
 if(q.outer!==4913||q.j<0||q.j>9)throw Error("incomplete weighted catalog");
 hist[q.j]++;
 for(const u of q.witness){
  let dd=0,N=0;
  for(const c of u.grid){const n=+c;if(n<0||n>2)throw Error("grid values");N+=n;dd+=+(n===2);}
  if(N!==102||dd!==u.D)throw Error("grid mass or doubles");
  for(const s of Array.from({length:18},(_,i)=>i)){
   const row=Array(17).fill(0);
   for(let x=0;x<17;x++)for(let y=0;y<17;y++)row[s===17?x:((y-s*x)%17+17)%17]+=+u.grid[x*17+y];
   const i=q.S.indexOf(s),c=u.c[i];
   if(row.some((n,t)=>n!==(i<0?6:((c.reduce((z,a,k)=>z+a*t**k,0)%17+17)%17))))throw Error("profile");
  }
 }
}
if(hist.some(s=>s!==1))throw Error("orbit coverage");

const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17;
const canon=H=> {
 let best=null;for(let a=1;a<17;a++)for(let b=0;b<17;b++){
  const s=F.map(x=>H[m(a*x+b)]).join("");if(best===null||s<best)best=s;
 }
 return best;
};
const db=new Set(),n0=new Set(),n1=new Set(),n2=new Set(),patterns=[];
for(const {A,forms} of A12.alive)for(const {h} of forms){
 const X=A.map((a,i)=>[a,h[i]]);for(const s of P){
  const H=Array(17).fill(0);
  for(const [x,y] of X)H[s===17?x:m(y-s*x)]++;
  if(H.some(x=>x>2))continue;
  const Q=canon(H),d=H.filter(x=>x===2).length;
  db.add(Q);if(d===0)n0.add(Q);if(d===1)n1.add(Q);if(d===2)n2.add(Q);
 }
}
const data=Z.flatMap(({j,S,witness})=>witness.map(p=>({j,S,p}))).map(({j,S,p})=>{
 const bad=[],all=[];
 for(const s of S)for(const t of F){
  const H=F.map(x=>Number(p.grid[17*x+m(s*x+t)]));
  if(H.reduce((t,x)=>t+x,0)!==12)continue;
  const q=canon(H),row={s,t,q,n:H.filter(x=>x===2).length};
  all.push(row);if(!db.has(q))bad.push(row);
 }
 return {j,D:p.D,gauge:p.gauge,rows:all.length,bad,word:all};
});


const sizesXYZ=[db.size,n0.size,n1.size,n2.size];

const A=data.filter(x=>!x.bad.length);
if(A.length!==1||A[0].D!==0||A[0].j!==3||sizesXYZ.toString()!=="12,8,0,0")throw Error("weighted geometric atlas");
const Qs=Z.flatMap(({S,witness})=>witness.filter(x=>x.D===0&&S.join()==="0,1,2,3,4,5,8").map(x=>({S,...x})));
const R=[], G=(new Function('Qs','R','J',"\nconst F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>m(x*y)===1)??0),mk=A=>A.reduce((s,x)=>s|1<<x,0);\nfunction cn(A){\n let b=1<<17,a0,z0;\n for(const a of F.slice(1))for(const z of F){const q=mk(A.map(x=>m(a*x+z)));if(q<b){b=q;a0=a;z0=z;}}\n return {b,a:a0,z:z0};\n}\nfunction bins(X){const n=new Map();\n for(const {M,A} of X.alive){const k=mk(M);if(!n.has(k))n.set(k,new Set());n.get(k).add(mk(A));}\n return n;\n}\nconst doms=[bins(J[0]),bins(J[1])];\nfunction common(Q){\n const {S,grid}=Q,R=P.filter(s=>!S.includes(s));\n return R.map(s=>{\n  const D=F.map(t=>F.filter(x=>s===17?grid[17*t+x]==='1':grid[17*x+m(s*x+t)]==='1')).map(X=>{if(X.length!==6)throw Error('regular');return cn(X).b;});\n  return {s,k:doms.map(a=>[...a].filter(([,b])=>D.every(x=>b.has(x))).map(([a])=>a))};\n });\n}\nfunction lifts(S,X){\n const v=S[0],T=S.filter(a=>a!==v).map(x=>x===17?0:iv[m(x-v)]),{b,a,z}=cn(T);\n return X.alive.filter(A=>mk(A.M)===b).flatMap(({A,forms})=>forms.map(({h})=>\n A.map((u,i)=>{const y=m(iv[a]*(h[i]-z*u));return [y,m(u+v*y)];})));\n}\nfunction mkLines(T,h4){\n return P.flatMap(s=>F.flatMap(t=>(T.filter(([x,y])=>(s===17?x:m(y-s*x))===t).length===h4?[s]:[])));\n}\nfunction shapes(Q, X){\n const k=common(Q),U=lifts(Q.S,X),allowed=new Set(k.filter(q=>q.k.some(a=>a.length)).map(x=>x.s)),miss6=new Set(k.filter(q=>q.k[0].length).map(x=>x.s));\n const W=U.map(u=>({u,L:mkLines(u,4)}));\n const yes=W.filter(({L})=>L.every(s=>allowed.has(s)));\n return {n:X.n,geo:U.length,has4:W.filter(x=>x.L.length).length,common:k.map(({s,k})=>[s,...k.map(z=>z.length)]),\n   survive:yes.length,hist:yes.map(({L})=>L),sample:yes[0],firstOne:W[0]};\n}\n\nconst M=Qs[0],SL=M.S;\nconst good=common(M).filter(x=>x.k.some(y=>y.length)).map(x=>x.s);\nfunction hs(X){const t=new Set();\n for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){const [u,v]=X[i],[a,b]=X[j];t.add(u===a?17:m((v-b)*iv[m(u-a)]));}\n return t.size;\n}\nconst T=lifts(SL,J[2]).filter(P=>mkLines(P,4).every(s=>good.includes(s)));\nconst W=T.map(X=>({d:hs(X),four:mkLines(X,4),marks:SL.map(s=>cn(X.map(([x,y])=>m(y-s*x))).b), ex:P.filter(s=>!SL.includes(s)).flatMap(s=>{const z=X.map(([x,y])=>s===17?x:m(y-s*x));return new Set(z).size===11?[{s,mask:cn(z).b}]:[];})}));\nreturn {W,compatible:W.filter(x=>x.d===11).map(x=>x.marks.flatMap((v,i)=>[6079,7163].includes(v)?[{b:SL[i],m:v}]:[]))};\n"))(Qs,R,J);
if(G.W.length!==8||G.W.some(q=>q.marks.concat(q.ex.map(z=>z.mask)).includes(6079)))throw Error("reciprocal 6079 gate");
const t=G.compatible.flat();
if(t.length!==1||t[0].b!==4||t[0].m!==7163)throw Error("only 7163 reciprocal");
console.log(JSON.stringify({rowAtlas:sizesXYZ,elevenAtMostNine:{shapes:D[4].shapes,visits:D[4].visits},models:data,reciprocal:G},null,2));
