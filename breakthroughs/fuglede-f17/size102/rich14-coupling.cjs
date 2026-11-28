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
 let nodes=0,complete=0,first,rows=[];
 function dfs(filled){
  nodes++;
  if(filled===n){complete++;if(!first)first=Array.from(h);rows.push(Array.from(h));return;}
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
 dfs(1);return {g,n,cap,nodes,complete,first,rows};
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
const origtriples=[[0,3,5],[0,5,6],[0,6,9],[0,3,9],[3,4,5],[3,4,9],[4,5,6],[4,6,9]];
const g=133171,n=14,D=ux(g);
const out=domains(n).map(r=>({...r,...gate(g,n,6,r.t)}));
const C=(x)=>{let can=Infinity;for(const a of F.slice(1))for(const b of F)can=Math.min(can,mask(x.map(t=>m(a*t+b))));return can;};
const org=[0,3,4,5,6,9], trig=new Set();
const Ms=[]; 
for(const a of F)for(const b of F)for(const c of F)for(const d of F){
 if(!m(a*d-b*c))continue;
 const M=P.map(s=>{const den=s===I?c:m(c*s+d),num=s===I?a:m(a*s+b);return den?m(num*iv[den]):I;});
 if(mask(org.map(s=>M[s]))!==g)continue;
 Ms.push(M);
 for(const S of origtriples)trig.add(mask(S.map(s=>M[s])));
}
const result={n:out.reduce((r,o)=>r+o.complete,0),maps:new Set(Ms.map(x=>x.join(","))).size,trig:Array.from(trig).map(ux),count:{},survive:[]};
for(const {t,rows} of out)for(const h of rows){
 const good=D.filter(s=>{const v=mask(t.map((x,i)=>s===I?x:m(h[i]-s*x)));assert(pop[v]===14,"injectivity");return C(F.filter(x=>!(v&B(x))))===11;});
 const gm=mask(good);result.count[gm]=(result.count[gm]||0)+1;
 for(const a of trig)if((a&gm)===a)result.survive.push({t,h,good,rich:ux(a)});
}
console.log(JSON.stringify(result,null,2));
