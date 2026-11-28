"use strict";
// Independent exact nine-point atlas for the no-full size-153 gate.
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
function enumerate(allowedN,cap){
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
      const y=31-Math.clz32(B&-B),tape=new Uint8Array(17);
      let good=true;
      for(let j=0;j<9;j++)if(h[j]>=0){
        const s=m((y-h[j])*inv[D[best][j]]);
        if(++tape[s]===cap){good=false;break;}
      }
      if(!good)continue;
      h[best]=y;
      dfs(filled+1);h[best]=-1;
    }
    h[best]=-1;
   }
   dfs(1);
   if(G.length){atlas.get(a).set(b,G);cells++;graphs+=G.length;}
  }
 }
 return {allowedN,cap,P,atlas,visits,rejectedCollinear,cells,graphs,viable:[...atlas].filter(([,v])=>v.size).length};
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


const I=enumerate(10,4);
assert(I.P.S.length===75&&I.graphs===23651,"10-palette atlas");
const hist=new Map();
for(const f of [wang,tri]){
 const G=F.flatMap(x=>F.filter(y=>f(x,y)).map(y=>[x,y]));
 for(let axis=0;axis<=17;axis++){
  const line=F.map(()=>0);
  for(const [x,y] of G){
   const [a,t]=axis===17?[x,y]:[m(y-axis*x),x];line[a]|=bit(t);
  }
  if(line.some(x=>pop[x]!==9))continue;
  const h=line.map(u=>X.rep[u]).sort((a,b)=>a-b);
  hist.set(h.join(","),[...new Set(h)]);
 }
}
const hs=[...hist.values()];
assert(hs.length===6&&hs.map(x=>x.length).join(",")==="8,3,4,6,15,15","shadow multiorbits");
const report={signatures:0,visited:0,attempts:0,valid:0,verticalViable:0};
for(const allowed of I.P.S){
 const forbid=[17,...F.filter(s=>!(allowed&bit(s)))],V=new Map();
 for(const [xb,Ps] of I.atlas)for(const y of Ps.get(allowed)??[]){
  const x=unpack(xb);
  const tok=forbid.map(s=>X.rep[s===17?xb:x.reduce((u,t,i)=>u|bit(m(y[i]-s*t)),0)]);
  assert(tok.every(x=>x>=0),"collision in missing projection");
  V.set(tok.join(","),tok);
 }
 const rows=[...V.values()];
 report.signatures+=rows.length;
 function fit(A,j,h){
   const H=new Set(h), chosen=A.filter(v=>H.has(v[j]));
   if(new Set(chosen.map(v=>v[j])).size!==H.size)return null;
   return chosen;
 }
 if(hs.some(h=>fit(rows,0,h)))report.verticalViable++;
 // Explicitly enumerate the exactly six axes required, then use constraint
 // propagation choosing next axis by the smallest number of choices.
 for(let a=1;a<=7;a++)for(let b=a+1;b<=7;b++){
  const need=[0,1,2,3,4,5,6,7].filter(j=>j!==a&&j!==b);
  report.attempts++;
  function dfs(S,U,prior){
   report.visited++;
   if(!U.length){report.valid++;return;}
   let best=0,opts=null;
   for(const j of U){
    const Z=[];
    for(const h of hs){
      const C=fit(S,j,h);if(!C)continue;
      if(prior.some(([k,c])=>new Set(C.map(r=>r[k])).size!==c.length))continue;
      Z.push([h,C]);
    }
    if(!Z.length)return;
    if(!opts||Z.length<opts.length){best=j;opts=Z;}
   }
   for(const [h,C] of opts)dfs(C,U.filter(j=>j!==best),prior.concat([[best,h]]));
  }
  dfs(rows,need,[]);
 }
}
assert(report.signatures===21941&&report.valid===0&&report.verticalViable===54,"multi-axis consistency");
console.log(JSON.stringify({atlas:[I.visits,I.P.S.length,I.graphs],supportSizes:hs.map(x=>x.length),...report}));
