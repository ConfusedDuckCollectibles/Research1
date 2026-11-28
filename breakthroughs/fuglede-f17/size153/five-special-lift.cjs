'use strict';
const p=17,M=x=>(x%p+p)%p,deg=18;
const pow=(x,e)=>{let y=1;for(;e;e--)y=M(y*x);return y};
const inv=Array.from({length:p},(_,x)=>pow(x,15));
const permutations=[
 Array.from({length:18},(_,x)=>x===17?17:M(x+1)),
 Array.from({length:18},(_,x)=>x===17?17:M(x*3)),
 Array.from({length:18},(_,x)=>x===17?0:x===0?17:inv[x])];
const slopes=m=>Array.from({length:18},(_,x)=>x).filter(x=>(m>>x)&1);
const visited=new Uint8Array(1<<18), reps=[],orbitSizes=[];
for(let b=0;b<1<<18;b++){if(visited[b]||slopes(b).length!==5)continue;let pool=[b];visited[b]=1;
 for(let i=0;i<pool.length;i++){let S=slopes(pool[i]);for(let P of permutations){let mask=S.reduce((v,s)=>v|(1<<P[s]),0);if(!visited[mask]){pool.push(mask);visited[mask]=1;}}}
 let bmin=Math.min(...pool.filter(v=>v<1<<17));reps.push(slopes(bmin));orbitSizes.push(pool.length);
}
if(orbitSizes.reduce((x,y)=>x+y,0)!==8568)throw Error("orbits");

let C=Array.from({length:17},()=>Array.from({length:17},()=>[]));
let minimum=10000,quadFloor=10000;
for(let a=1;a<17;a++)for(let b=0;b<17;b++)for(let c=0;c<17;c++){
 for(let d of [2,3]){
  if(d===2&&b!==0)continue;
  let vals=Array.from({length:17},(_,x)=>M(a*x**d+b*x+c));
  let need=(153-vals.reduce((a,b)=>a+b,0))/17;
  if(!Number.isInteger(need)||need<0)continue;
  let Z=vals.reduce((m,u,i)=>u===0?m|1<<i:m,0);
  if(slopes(Z).length<need)continue;
  let v=vals.reduce((s,x)=>s+(x-9)**2,0)-17*need;
  if(d===2)quadFloor=Math.min(quadFloor,v);
  if(d===3)minimum=Math.min(minimum,v);
  if(d===3&&v<=408)for(let mask=Z;;mask=(mask-1)&Z){
   if(slopes(mask).length===need)C[a][b].push({c,v,mask});
   if(!mask)break;
  }
 }
}
if(minimum!==204||quadFloor!==272)throw Error('floor');
const out=[];for(let S of reps){
 let A=S.map(s=>inv[S.reduce((u,t)=>t===s?u:M(u*(s-t)),1)]);
 let methods={coeff:0,variance:0,cong:0,booleans:0},shadows=[];
 for(let b0=0;b0<17;b0++)for(let b1=0;b1<17;b1++)for(let b2=0;b2<17;b2++){
  let sum=M(b0+b1+b2),weighted=M(b0*S[0]+b1*S[1]+b2*S[2]),b3=M((S[4]*sum-weighted)*inv[M(S[3]-S[4])]),b4=M(-sum-b3);
  let B=[b0,b1,b2,b3,b4],P=A.map((a,i)=>C[a][B[i]]);if(P.some(p=>!p.length))continue;methods.coeff++;
  for(let s0 of P[0])for(let s1 of P[1])for(let s2 of P[2])if(s0.v+s1.v+s2.v<=816)for(let s3 of P[3])for(let s4 of P[4]){
   let q=[s0,s1,s2,s3,s4];if(q.reduce((m,s)=>m+s.v,0)!==1224)continue;methods.variance++;
   if(M(q.reduce((m,s)=>m+s.c,0)-36))continue;methods.cong++;
   let n=0,bad=false;for(let x=0;x<17&&!bad;x++)for(let y=0;y<17;y++){let v=S.reduce((m,s,i)=>{let t=M(y-s*x);return m+M(A[i]*t**3+B[i]*t+q[i].c)+17*((q[i].mask>>t)&1);},0);if(v===53)n++;else if(v!==36){bad=true;break;}}
   if(n===153&&!bad){methods.booleans++;shadows.push({A,B,q});}
  }
 }
 out.push({S,methods,shadows});
}
console.log(JSON.stringify({minimum,quadFloor,out}));
