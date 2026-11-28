"use strict";
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),mod=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>mod(x*y)===1)??0);
const b=x=>1<<x,pc=new Uint8Array(1<<18);for(let x=1;x<pc.length;x++)pc[x]=pc[x>>1]+(x&1);
const mask=X=>X.reduce((s,x)=>s|b(x),0),values=z=>P.filter(x=>z&b(x)),vec=s=>s===17?[0,1]:[1,s];
const basis=vecs=>vecs.map(([x,y])=>[mod(x*x),mod(x*y),mod(y*y)]);
const det=([x,y],[u,v])=>mod(x*v-y*u);
const gm=[P.map(x=>x===17?17:mod(x+1)),P.map(x=>x===17?17:mod(3*x)),P.map(x=>x===17?0:x===0?17:iv[x])];
function orbits(k){
 const used=new Uint8Array(1<<18),R=[];
 for(let k0=0;k0<used.length;k0++)if(pc[k0]===k&&!used[k0]){
  const tmp=[k0];used[k0]=1;
  for(let i=0;i<tmp.length;i++)for(const a of gm){
   const y=mask(values(tmp[i]).map(x=>a[x]));if(!used[y]){tmp.push(y);used[y]=1;}
  }
  R.push({S:values(k0),size:tmp.length});
 }return R;
}
function polys(A,v){
 const U=A.map((x,i)=>x.concat([v[i]]));
 let i=0;
 for(let j=0;j<3;j++){
  let k=U.findIndex((r,k)=>k>=i&&r[j]);if(k<0)return null;
  [U[i],U[k]]=[U[k],U[i]];
  const q=iv[U[i][j]];for(let u=j;u<=3;u++)U[i][u]=mod(U[i][u]*q);
  for(let k=0;k<U.length;k++)if(k!==i){const q=U[k][j];for(let u=j;u<=3;u++)U[k][u]=mod(U[k][u]-q*U[i][u]);}
  i++;
 }
 if(U.slice(i).some(r=>r[3]))return null;
 return U.slice(0,3).map(r=>r[3]);
}
const hist=[],sol=[];
for(const {S,size} of orbits(6)){
 let nodes=0,pass=0,comp=((1<<18)-1)^mask(S),B=S.map(vec),ks=basis(B);
 for(let q=comp;q;q=(q-1)&comp)if(pc[q]===7){
  nodes++;const R=values(q),V=R.map(vec);
  const y=B.map(v=>{let z=V.reduce((q,u)=>mod(q*det(v,u)),1);return iv[mod(z*z)];});
  const c=polys(ks,y);
  if(c){pass++;sol.push({S,R,c});}
 }
 hist.push({S,size,nodes,pass});
}


function pow(a,e){let p=1;while(e-- >0)p=mod(a*p);return p;}
function mon(v,k){const [x,y]=v;return Array.from({length:k+1},(_,j)=>mod(pow(x,k-j)*pow(y,j)));}
function binary(deg,S,val,values=false){
 const d=deg+1,A=S.map((a,i)=>mon(vec(a),deg).concat([val[i]]));
 const J=[];let t=0;
 for(let j=0;j<d&&t<A.length;j++){
  let k=A.findIndex((r,k)=>k>=t&&r[j]);if(k<0)continue;
  [A[t],A[k]]=[A[k],A[t]];const q=iv[A[t][j]];
  for(let u=j;u<=d;u++)A[t][u]=mod(A[t][u]*q);
  for(let i=0;i<A.length;i++)if(i!==t){const q=A[i][j];for(let u=j;u<=d;u++)A[i][u]=mod(A[i][u]-q*A[t][u]);}
  J.push(j);t++;
 }
 if(A.slice(t).some(r=>r[d]))return [];
 if(!values)return [null];
 const free=Array.from({length:d},(_,i)=>i).filter(z=>!J.includes(z));
 if(free.length!==1)throw Error("expected one free coefficient");
 return F.map(u=>{const c=Array(d).fill(0);c[free[0]]=u;for(const [i,j] of J.entries())c[j]=mod(A[i][d]-A[i][free[0]]*u);return c;});
}
const dot=(a,b)=>a.reduce((s,x,i)=>mod(s+x*b[i]),0);
const path=[],good6=[];
const words=['50000022002200000','50100011111100010','50000201111020000'];
const moment=(w,j)=>[...w].reduce((s,x,i)=>mod(s+Number(x)*pow(i,j)),0);
if(words.map(w=>moment(w,10)).join()!=='0,0,15'||moment(words[2],8)!==13)throw Error('radial word moments');
const M=Array(17).fill(null);
for(const a of F.slice(1)) {
 const z=mod(15*pow(a,10)),v=mod(13*pow(a,8));
 if(M[z]!==null&&M[z]!==v)throw Error("scale square inconsistent");
 M[z]=v;
}
let hit6=0,hit8=0;
for(const {S,R,c} of sol){
 const W=R.map(vec),z=S.map(s=>W.reduce((a,u)=>mod(a*det(vec(s),u)),1));
 const ur=z.map(t=>pow(t,9));
 const v10=ur.map(x=>pow(x,10)),v8=ur.map(x=>pow(x,8));let h6=0,h8=0;
 for(const q of binary(6,S,v10,true)){
  const v=R.map(r=>M[dot(mon(vec(r),6),q)]);
  if(v.some(x=>x===null))continue;
  hit6++; h6++;
  good6.push({S,R,coef6:q,richS8:v});
  if(!binary(8,S.concat(R),v8.concat(v)).length)continue;
  hit8++;h8++;
  path.push({S,R,q,v});
 }
}
if(sol.length!==40||hit6!==42||hit8!==0)throw Error('even moment obstruction');
console.log(JSON.stringify({hist,maskCount:sol.length,hit6,hit8,good6,S10S8:M},null,2));
