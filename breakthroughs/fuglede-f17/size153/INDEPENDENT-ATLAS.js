"use strict";
// Independent exact nine-point atlas for the full-normal size-153 gate.
// node audit-atlas.cjs [--allowed10]
const p=17, m=x=>((x%p)+p)%p, F=Array.from({length:p},(_,i)=>i), U=(1<<p)-1;
const bit=x=>1<<x, unpack=b=>F.filter(x=>(b&bit(x))!==0);
const pop=new Uint8Array(1<<p);
for(let b=1;b<=U;b++) pop[b]=pop[b>>1]+(b&1);
function assert(q,msg){if(!q)throw Error(msg);}
const inv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
function canon(k){
 const rep=new Int32Array(1<<p).fill(-1), S=[];
 for(let b=0;b<=U;b++) if(pop[b]===k&&rep[b]<0){
   const s=unpack(b); S.push(b);
   for(const a of F.slice(1))for(const c of F){
     let v=0;for(const t of s)v|=bit((a*t+c)%p);
     assert(rep[v]===-1||rep[v]===b,"affine orbit overlap");rep[v]=b;
   }
 }
 return {rep,S,count:rep.reduce((a,x)=>a+(x>=0),0)};
}
const X=canon(9);
function enumerate(allowedN){
 const P=canon(allowedN), atlas=new Map(X.S.map(b=>[b,new Map()]));
 let visits=0, rejectedCollinear=0, cells=0, graphs=0;
 for(const b of P.S){
  const S=unpack(b);
  // Choose fresh heights by intersecting pair-compatibility masks with all
  // assigned values. Check the sole forbidden cap-8 event (all 9 collinear)
  // independently on full assignments, not by maintaining line counters.
  const ok=F.map(d=>F.map(y=>S.reduce((q,r)=>q|bit((y+d*r)%p),0)));
  for(const a of X.S){
   const t=unpack(a), h=new Int8Array(9).fill(-1), G=[]; h[0]=0;
   const D=t.map(x=>t.map(y=>m(x-y)));
   function dfs(filled){
    visits++;
    if(filled===9){
      const c=m((h[1]-h[0])*inv[D[1][0]]);
      if(t.every((v,i)=>m(h[i]-h[0]-c*(v-t[0]))===0)){rejectedCollinear++;return;}
      // A positive independent check of each recorded graph's actual support.
      for(let i=0;i<9;i++)for(let j=0;j<i;j++)
       assert(b&bit(m((h[i]-h[j])*inv[D[i][j]])),"forbidden output slope");
      G.push(Array.from(h));return;
    }
    let best=-1,opts=0,n=18;
    for(let i=1;i<9;i++)if(h[i]<0){
      let B=U;
      for(let j=0;j<9&&B;j++)if(h[j]>=0)B&=ok[D[i][j]][h[j]];
      if(!B)return;
      if(pop[B]<n){best=i;opts=B;n=pop[B];}
    }
    for(let B=opts;B;B&=B-1){
      h[best]=31-Math.clz32(B&-B);
      dfs(filled+1);
    }
    h[best]=-1;
   }
   dfs(1);
   if(G.length){atlas.get(a).set(b,G);cells++;graphs+=G.length;}
  }
 }
 return {allowedN,P,atlas,visits,rejectedCollinear,cells,graphs,viable:[...atlas].filter(([,v])=>v.size).length};
}
function rank(rows,cols){
 const A=rows.map(v=>cols.map(j=>v[j]));let r=0;
 for(let j=0;j<cols.length;j++){
   let a=A.findIndex((v,i)=>i>=r&&v[j]);if(a<0)continue;
   [A[r],A[a]]=[A[a],A[r]];
   const u=inv[A[r][j]];for(let z=j;z<cols.length;z++)A[r][z]=m(u*A[r][z]);
   for(let i=r+1;i<A.length;i++){const c=A[i][j];if(c)for(let z=j;z<cols.length;z++)A[i][z]=m(A[i][z]-c*A[r][z]);}
   r++;
 }
 return r;
}
const A=enumerate(8), B=enumerate(9);
const supports=[];
for(const [x,C] of A.atlas){
 if(!C.size)continue;
 const W=[Array(9).fill(1)];let maxAlphabet=0;
 for(const [,G] of C){
  const v=G[0];
  for(const g of G.slice(1))W.push(g.map((y,i)=>m(y-v[i])));
  maxAlphabet=Math.max(maxAlphabet,new Set(G.map(y=>m(y[1]-y[0]))).size);
 }
 const K=[];
 for(const i of [0,1]){
  let support=0;
  for(let b=1;b<512;b++)if((b&bit(i))&&pop[b]<=4&&(!support||pop[b]<pop[support])){
   const cols=unpack(b);
   if(rank(W,cols)===rank(W,cols.filter(j=>j!==i)))support=b;
  }
  assert(support,"missing relation");K.push(unpack(support));
 }
 assert(maxAlphabet<=8,"9-value cell");
 supports.push([x,C.size,rank(W,[0,1,2,3,4,5,6,7,8]),K,maxAlphabet]);
}
const full=x=>m(x)||17, wang=(x,y)=>m(6-2*x*x)+m(6+y*y)+m(6-2*(y-x)**2)+m(6+(y-2*x)**2)===24;
const tri=(x,y)=>full(x)+full(y)+full(1-x-y)===35;
const chart=(predicate,I)=>{
 const S=F.flatMap(x=>F.filter(y=>predicate(x,y)).map(y=>[x,y]));
 assert(S.length===153,"wrong shadow size");
 const directions=[];
 for(let s=0;s<=17;s++){
  const fibres=F.map(()=>0);
  for(const [x,y] of S){const [row,t]=s===17?[x,y]:[m(y-s*x),x];fibres[row]|=bit(t);}
  if(fibres.some(u=>pop[u]!==9))continue;
  const shapes=fibres.map(u=>X.rep[u]);
  let common=I.P.S.filter(u=>shapes.every(a=>I.atlas.get(a).has(u)));
  directions.push([s,shapes.filter(a=>!I.atlas.get(a).size).length,common.length]);
 }
 return directions;
};
const cubic=F.map(b=>new Set(F.map(x=>m(x*x*x+b*x))).size);
assert(cubic[0]===17&&cubic.slice(1).every(x=>x===11),"cubic image");
function summary(I){const {allowedN,P,visits,rejectedCollinear,cells,graphs,viable}=I;
 const Wang=chart(wang,I),Triangle=chart(tri,I);
 return {allowedN,domainMasks:X.count,domainOrbits:X.S.length,paletteMasks:P.count,paletteOrbits:P.S.length,visits,rejectedCollinear,cells,graphs,viable,Wang,Triangle,
   blocked:[Wang,Triangle].map(D=>D.filter(r=>!r[2]).length)};
}
const k8=summary(A), k9=summary(B);
assert(k8.cells===135&&k8.graphs===286&&k8.viable===23,"k8 atlas");
assert(k9.cells===1957&&k9.graphs===4227,"k9 atlas");
assert(k8.Wang.length===14&&k8.Triangle.length===15&&k8.Wang.concat(k8.Triangle).every(r=>r[1]>0),"k8 chart");
assert(k9.blocked.join(",")==="8,12","k9 chart");
const report={k8,k9,cubic,supports};
if(typeof process!=="undefined"&&process.argv.includes("--allowed10")){
 const C=summary(enumerate(10));
 assert(C.cells===6807&&C.graphs===60201&&C.blocked.join(",")==="0,0","k10 control");
 report.k10=C;
}
console.log(JSON.stringify(report));
