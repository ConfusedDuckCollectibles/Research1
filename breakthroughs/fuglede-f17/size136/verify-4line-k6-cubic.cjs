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
for(let b=0;b<1<<18;b++){if(visited[b]||slopes(b).length!==6)continue;let pool=[b];visited[b]=1;
 for(let i=0;i<pool.length;i++){let S=slopes(pool[i]);for(let P of permutations){let mask=S.reduce((v,s)=>v|(1<<P[s]),0);if(!visited[mask]){pool.push(mask);visited[mask]=1;}}}
 let bmin=Math.min(...pool.filter(v=>v<1<<17));reps.push(slopes(bmin));orbitSizes.push(pool.length);
}
if(orbitSizes.reduce((x,y)=>x+y,0)!==18564)throw Error("orbits");
let catalog=Array.from({length:p},()=>[]),mx={};
for(let d=2;d<=3;d++){
 let minimum=10000;
 for(let a=1;a<p;a++)for(let c=0;c<p;c++)for(let b=0;b<(d===2?1:p);b++){
  let t=Array.from({length:p},(_,x)=>M(a*pow(x,d)+b*x+c));let sm=t.reduce((u,v)=>u+v),z=(153-sm)/17;
  let zero=t.reduce((m,u,i)=>u===0?m|(1<<i):m,0);
  if(!Number.isInteger(z)||z<0)continue;
  for(let lift=zero;;lift=(lift-1)&zero){
    if(slopes(lift).length===z){let v=t.reduce((s,v,i)=>s+(v+17*((lift>>i)&1)-9)**2,0);minimum=Math.min(v,minimum); if(d===3&&v===204)catalog[a].push({b,c,lift});}
    if(!lift)break;
  }
 } mx[d]=minimum;
}
if(mx[2]!==272||mx[3]!==204)throw Error("shape profiles");
const out=[];
for(let S of reps.filter(s=>R.some(a=>String(a)===String(s)))){
 let W=S.map(s=>inv[S.reduce((u,t)=>t===s?u:M(u*(s-t)),1)]);
 const Q=[Array(6).fill(1),...Array.from({length:p},(_,r)=>r).filter(r=>!S.includes(r)).map(r=>S.map(s=>M(s-r)))];
 let aQ=0,lower=0,constant=0,booleans=0,solutions=[];
 for(let q of Q)for(let z=0;z<p;z++){
  const A=W.map((w,i)=>M(w*q[i])), H=S.map((s,i)=>M(z*(s-S[0])*(s-S[1])*inv[M(3*q[i])]));
  const choices=A.map((a,i)=>catalog[a].map(({b,c,lift})=>[M(3*a*H[i]**2+b),M(a*H[i]**3+b*H[i]+c),b,c,lift]));
  aQ++;
  for(let m=0;m<choices.reduce((p,q)=>p*q.length,1);m++){let g=m;const P=choices.map(q=>{let r=q[g%q.length];g=Math.floor(g/q.length);return r;});
   if(M(P.reduce((s,v,i)=>s+v[0],0))||M(P.reduce((s,v,i)=>s+S[i]*v[0],0)))continue;
   lower++;if(M(P.reduce((s,v)=>s+v[1],0)-45))continue;constant++;
   let n=0,bad=false;
   for(let x=0;x<p&&!bad;x++)for(let y=0;y<p;y++){
    const a=S.reduce((v,s,i)=>{let h=M(y-s*x+H[i]);return v+M(A[i]*h**3+P[i][2]*h+P[i][3])+17*((P[i][4]>>h)&1);},0)-45;
    if(a===17)n++;else if(a!==0){bad=true;break;}
   }
   if(!bad&&n===153){booleans++;solutions.push({q,z,m,A,H,P});}
  }
 }
 out.push({S,aQ,lower,constant,booleans,solutions});
}
return {orbitSizes,mx,out};

