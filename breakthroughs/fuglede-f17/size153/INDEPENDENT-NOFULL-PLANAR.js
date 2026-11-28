"use strict";
// Independent planar height enumeration for size-153 no-full gates.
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
function gate(g,n,cap,details=false){
 const t=F.slice(0,n),allow=F.filter(s=>!(g&B(s))),h=new Int8Array(n).fill(-1);h[0]=0;
 const deltas=t.map(a=>t.map(b=>m(a-b)));
 // Distinct x makes vertical automatically absent. Check all prior pairs.
 const A=F.map(d=>F.map(y=>mask(allow.map(s=>m(y+d*s)))));
 const pairs=[];let nodes=0,complete=0,first;
 function dfs(filled){
  nodes++;
  if(filled===n){complete++;if(!first)first=Array.from(h);return;}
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
 dfs(1);return {g,n,cap,nodes,complete,first};
}
const cases=[[7,15,7],[5,16,7],[6,15,4],[5,15,3]];
const out=cases.map(([k,n,c])=>reps(k).map(a=>({...a,...gate(a.g,n,c)})));
assert(out[0].length===10&&out[0].every(x=>!x.complete),"15 cap7");
assert(out[1].length===4&&out[1].every(x=>!x.complete),"16 cap7");
assert(out[2].length===10&&out[2].filter(x=>x.complete).length===1&&out[2].every(x=>Boolean(x.complete)===x.compat),"sole cap4 orbit");
assert(out[3].length===4&&out[3].every(x=>!x.complete),'15 cap3');
console.log(JSON.stringify(out,null,2));
