
"use strict";
const n=10,d=3,F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17,inv=F.map(x=>F.find(y=>m(x*y)===1)||0);
const vals=Array.from({length:n},(_,i)=>i),C=Array(n).fill(0),left=Array(n).fill(d);
let visits=0,graphs=0, nulls=Array(11).fill(0), flags=[];
function rank(){
 const A=vals.map(i=>vals.map(j=>i===j?2:((C[i]>>j)&1)?16:0)); let r=0, Q=[];
 for(let j=0;j<n;j++){
  const k=A.findIndex((v,i)=>i>=r&&v[j]);if(k<0)continue;
  [A[r],A[k]]=[A[k],A[r]];
  let a=inv[A[r][j]];for(let b=j;b<n;b++)A[r][b]=m(a*A[r][b]);
  for(let i=0;i<n;i++)if(i!==r&&A[i][j]){
   a=A[i][j];for(let b=j;b<n;b++)A[i][b]=m(A[i][b]-a*A[r][b]);
  }
  r++;Q.push(j);
 }
 const free=vals.filter(j=>!Q.includes(j));
 const basis=free.map(j=>vals.map(i=>i===j?1:Q.includes(i)?m(-A[Q.indexOf(i)][j]):0));
 return {r,basis};
}
function rec(i){
 visits++;
 if(i===n){
  graphs++;
  const {r,basis}=rank(),k=n-r;nulls[k]++;
  if(k>=3)flags.push({C:C.slice(),basis});
  return;
 }
 for(let j=i;j<n;j++)if(left[j]>n-i-1)return;
 const a=left[i],X=vals.filter(j=>j>i&&left[j]>0);
 if(X.length<a)return;
 function sub(at,b){
  if(!b){rec(i+1);return;}
  for(let k=at;k<=X.length-b;k++){
   const j=X[k];left[j]--;C[i]|=1<<j;C[j]|=1<<i;
   sub(k+1,b-1);
   left[j]++;C[i]^=1<<j;C[j]^=1<<i;
  }
 }
 left[i]=0; sub(0,a);left[i]=a;
}
for(const i of [1,2,3]){C[0]|=1<<i;C[i]|=1;left[i]--;}
left[0]=0;rec(1);
console.log(JSON.stringify({graphs,visits,nulls,nflags:flags.length,flags:flags.slice(0,3)}));
