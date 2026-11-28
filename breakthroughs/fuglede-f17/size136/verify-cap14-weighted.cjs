
"use strict";
const p=17,F=[...Array(17).keys()],m=x=>(x%17+17)%17, inv=x=>F.find(y=>m(x*y)===1), sum=A=>A.reduce((s,a)=>s+a,0);
const pair=(t)=>t===17?[0,1]:[1,t]; const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
const choose=(A,k)=>k?A.flatMap((a,j)=>choose(A.slice(j+1),k-1).map(T=>[a,...T])):[[]];
const projective=[...F,17];
const pm=t=>1<<t;
function permsOfProjective(){
 const A=[];for(const a of F)for(const b of F)for(const c of F)for(const d of F){
  if(!m(a*d-b*c))continue;
  const key=[a,b,c,d];if(key.find(x=>x)!==1)continue;
  A.push(projective.map(t=>{const [x,y]=pair(t),u=m(a*x+b*y),v=m(c*x+d*y);return u===0?17:m(v*inv(u))}));
 }
 return A;
}
function orbits(k){
 const all=new Map(choose(projective,k).map(T=>[sum(T.map(pm)),T]));
 const G=permsOfProjective(), reps=[];
 for(const [a,T] of all){
   const orbit=new Set(G.map(g=>sum(T.map(x=>pm(g[x])))));
   for(const b of orbit)if(!all.delete(b))throw Error("Orbit");
   reps.push({T,orbit:orbit.size});
 }
 return reps;
}

const xy=F.flatMap(x=>F.map(y=>[x,y]));
function choose2(n,k){if(k<0||k>n)return 0;let q=1;for(let i=1;i<=k;i++)q=q*(n-i+1)/i;return q}
function kernel(T,degree){
 const mat=Array.from({length:degree+1},(_,j)=>T.map(t=>{const [x,y]=pair(t);return m(choose2(degree,j)*x**(degree-j)*y**j)}));
 let pivots=[],i=0;
 for(let j=0;j<T.length&&i<mat.length;j++){
  const k=mat.findIndex((r,idx)=>idx>=i&&r[j]);if(k<0)continue;[mat[i],mat[k]]=[mat[k],mat[i]];
  const u=inv(mat[i][j]);mat[i]=mat[i].map(x=>m(u*x));
  for(let a=0;a<mat.length;a++)if(a!==i){const u=mat[a][j];if(u)mat[a]=mat[a].map((x,b)=>m(x-u*mat[i][b]))}
  pivots.push(j);i++;
 }
 const free=T.map((_,j)=>j).filter(j=>!pivots.includes(j)), out=[], V=T.map(()=>0);
 function go(j){if(j===free.length){for(let h=0;h<pivots.length;h++)V[pivots[h]]=m(-sum(free.map(t=>mat[h][t]*V[t])));out.push(V.slice());return;}
  for(const x of F){V[free[j]]=x;go(j+1)}
 }
 go(0);return out;
}
function solve(k,deg,cap,maxW){
 const out=[], options=F.map(a=>F.flatMap(b=>F.map(c=>{
   const W=F.map(x=>m(a*x**deg+b*x+c));return {a,b,c,W};
  }).filter(({W})=>sum(W)===136&&W.every(x=>x<=cap))));
 for(const {T,orbit} of orbits(k)){
  let Aall=kernel(T,deg).filter(a=>a.every(x=>x));
  let Ball=kernel(T,1);
  if(deg===3){Aall=Aall.filter(a=>a[0]===1);} // common dilation is cube-bijective.
  else {Ball=Ball.filter(b=>!b[0]&&!b[1]);} // two independent coordinate profiles can be centered.
  const TX=xy.map(u=>T.map(t=>m(dot(pair(t),u))));
  const stats={T,orbit,lead:Aall.length,linear:Ball.length,linearOK:0,constOK:0,shadow:[],reconstructOK:0};
  for(const A of Aall)for(const B of Ball){
   const opts=A.map((x,i)=>options[x].filter(o=>o.b===B[i]));if(opts.some(a=>a.length===0))continue;
   stats.linearOK++;const w0=8*(k-1);
   function visit(S,C){
    const i=S.length;
    if(i===k){
     if(m(C-w0))return;stats.constOK++;
     const weights=[];
     for(const z of TX){
      const h=(sum(z.map((t,i)=>S[i].W[t]))-w0)/17;
      if(!Number.isInteger(h)||h<0||h>maxW)return;weights.push(h);
     }
     stats.reconstructOK++;
     if(sum(weights)!==136)throw Error("mass");
     for(const t of projective){const i=T.indexOf(t),W=F.map(()=>0),n=pair(t);
      for(let j=0;j<xy.length;j++)W[m(dot(n,xy[j]))]+=weights[j];
      if(F.some(l=>W[l]!== (i<0?8:S[i].W[l])))throw Error("Radon reprojection");
     }
     const doubled=weights.filter(x=>x===2).length;
     stats.shadow.push({A,B,C:S.map(x=>x.c),doubled,weights:weights.join("")});return;
    }
    for(const a of opts[i])visit([...S,a],C+a.c);
   }
   visit([],0);
  }
  out.push(stats);
 }
 return out;
}
return [solve(4,2,14,1),solve(5,2,14,2),solve(5,3,14,2)];

