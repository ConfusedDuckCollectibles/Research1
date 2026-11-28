"use strict";
// Independent exact nine-point atlas for the mixed size-153 gate.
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

const E=[];
for(const [k,c] of [[5,7],[7,4],[8,4],[9,4]]){
  const R=enumerate(k,c);
  R.expected={k,c,visits:R.visits,cells:R.cells,graphs:R.graphs,domains:R.viable,Wang:chart(wang,R),Triangle:chart(tri,R)};
  E.push(R);
}
assert(E[0].cells===0&&E[1].cells===0,"line pencil necessary size");
assert(E[2].cells===25&&E[2].viable===14,"cap4-8");
assert(E.slice(2).every(R=>R.expected.Wang.length===14 && R.expected.Triangle.length===15 && R.expected.Wang.concat(R.expected.Triangle).every(r=>r[2]===0)),"Wang cap4 charts");
function finiteShadows(input,I,key){
 let O=[];
 for(const {S,sols} of input)for(const P of sols){
  const pred=(x,y)=>P.reduce((r,[c,lift],i)=>{
   const t=m(y-S[i]*x);
   return r+m(c.reduce((q,b)=>m(q*t+b),0))+17*(lift>>t&1);
  },0)===9*(S.length-1)+17;
  const s=chart(pred,I);
  assert(s.length===18-S.length&&s.every(r=>r[2]===0),key+" common palette");
  O.push(s);
 }
 return O;
}
function replay(profiles){
 const five=finiteShadows(profiles.cubic5,E[2],"five");
 const six=finiteShadows(profiles.quartic.map(q=>({...q,S:[0,3,4,5,6,9]})),E[2],"six");
 assert(five.length===26&&six.length===440,"shadow input count");
 return {summary:E.map(r=>r.expected),five:{N:five.length,checked:five.reduce((a,s)=>a+s.length,0)},six:{N:six.length,checked:six.reduce((a,s)=>a+s.length,0)}};
}
// Run with the JSON output of the standalone independent profile census.
if(typeof profileInput!=="undefined")console.log(JSON.stringify(replay(profileInput),null,2));
else if(typeof process!=="undefined"){
 const input=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"));
 console.log(JSON.stringify(replay(input),null,2));
}
