"use strict";
// Complete exact replay for perpendicular nine-layer systems in F_17^3.
// Visit only affine orbit representatives; enumerate all centered heights.
function planarMin(R, stopAt=1e8) {
const p=17,I=17,MOD=x=>(x%p+p)%p, inv=Array(p).fill(0);
for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(i*j%p===1)inv[i]=j;
const dt=(a,b)=>a===b?0:a===I?1:b===I?p-1:MOD(a-b);
function masks(k){
 const seen=new Set(), M=[];let scanned=0, covered=0;
 function canon(s){
  scanned++;const base=s.reduce((z,t)=>z|1<<t,0);if(seen.has(base))return;
  const orbit=new Set();
  for(const a of s)for(const b of s)for(const c of s){if(a===b||a===c||b===c)continue; const z=dt(b,c)*inv[dt(b,a)]%p, mask=s.reduce((r,d)=>r|(1<<(d===c?I:dt(d,a)*inv[dt(d,c)]*z%p)),0);orbit.add(mask);}
  for(const r of orbit){if(seen.has(r))throw Error("overlap");seen.add(r);}
  covered+=orbit.size;M.push({s:s.slice(),size:orbit.size});
 }
 const s=[0,1,I];
 function go(j){if(s.length===k){canon(s);return;}for(let i=j;i<=p-(k-s.length);i++){s.push(i);go(i+1);s.pop();}}
 go(2);if(covered!==scanned)throw Error("orbit coverage");
 return {M,scanned,covered};
}
const data=masks(R),out=[];
for(const {s,size} of data.M){
 const sMask=s.reduce((a,b)=>a|1<<b,0);
 const forbid=s.filter(a=>a!==I);
 const allow=Array.from({length:p},(_,i)=>i).filter(v=>!(sMask>>v&1));
 const F=new Int8Array(17).fill(-1);
 const Tr=Array.from({length:17},(_,u)=>Array.from({length:17},(_,x)=>x*u%p));
 const tape=allow.map(()=>new Int8Array(p));
 const changed=Array.from({length:17},()=>new Int32Array(p));
 const fbit=Array.from({length:17},(_,d)=>Array.from({length:17},(_,val)=>forbid.reduce((z,s)=>z|1<<(val+Tr[s][d])%17,0)));
 const dom=new Int32Array(p).fill((1<<p)-1);
 let n=0,max=0,wit=null, timeout=false;
 function dfs(unseen,sz){
  n++;if(n>=stopAt){timeout=true;return true;}
  if(sz>max)max=sz;
  if(unseen===0){wit=Array.from(F);return true;}
  let mi=17,sel=-1,list=0;
  for(let m=unseen;m;m&=m-1){const b=m&-m,x=31-Math.clz32(b),d=dom[x];
    let cnt=0;for(let a=d;a;a&=a-1)cnt++;
    if(cnt<mi){mi=cnt;sel=x;list=d;if(mi<=1)break;}}
  if(!mi)return false;
  unseen&=~(1<<sel);
  for(let i=list;i;i&=i-1){
   const y=31-Math.clz32(i&-i);let good=true;
   for(let j=0;j<allow.length;j++)if(tape[j][MOD(y-Tr[allow[j]][sel])]===8){good=false;break;}
   if(!good)continue;
   F[sel]=y;
   for(let j=0;j<allow.length;j++)tape[j][MOD(y-Tr[allow[j]][sel])]++;
   const ch=changed[sz];
   let bad=false;
   for(let t=unseen;t;t&=t-1){const x=31-Math.clz32(t&-t);ch[x]=dom[x];dom[x]&=~fbit[(x-sel+17)%17][y];if(!dom[x])bad=true;}
   if(!bad&&dfs(unseen,sz+1))return true;
   for(let t=unseen;t;t&=t-1){const x=31-Math.clz32(t&-t);dom[x]=ch[x];}
   for(let j=0;j<allow.length;j++)tape[j][MOD(y-Tr[allow[j]][sel])]--;
   F[sel]=-1;
  }
  return false;
 }
 dom[0]=1;dfs((1<<p)-1,0);
 out.push({s,size,n,max,wit,timeout});
}
return {R,data,out};
}



function atlas(n=12, missingN=6, cap=5, limit=2e8){
const p=17, mod=x=>(x%p+p)%p, U=(1<<p)-1;
function domains(k){
 const seen=new Set(), reps=[], s=[];
 function root(){
  const b=s.reduce((z,x)=>z|1<<x,0);if(seen.has(b))return;
  const a=new Set();
  for(let u=1;u<17;u++)for(let v=0;v<17;v++)a.add(s.reduce((z,x)=>z|1<<((u*x+v)%17),0));
  for(const b of a){if(seen.has(b))throw Error("bad orbit");seen.add(b);}
  reps.push(s.slice());
 }
 function go(i){if(s.length===k){root();return;}for(let j=i;j<=17-(k-s.length);j++){s.push(j);go(j+1);s.pop();}}
 go(0);return {n:seen.size,reps};
}
const X=domains(n), M=domains(missingN);
const nodes=Array(X.reps.length).fill(0),all=[];
const F=new Int8Array(17).fill(-1);
const Tr=Array.from({length:17},(_,u)=>Array.from({length:17},(_,x)=>x*u%p));
let N=0;
for(let j=0;j<M.reps.length;j++){
 const miss=M.reps[j],m=miss.reduce((z,x)=>z|1<<x,0), allow=Array.from({length:17},(_,i)=>i).filter(x=>!(m>>x&1));
 const tape=allow.map(()=>new Int8Array(p));
 const changed=Array.from({length:17},()=>new Int32Array(p));
 const fbit=Array.from({length:17},(_,d)=>Array.from({length:17},(_,val)=>miss.reduce((z,s)=>z|1<<(val+Tr[s][d])%17,0)));
 const dom=new Int32Array(p);
 for(let i=0;i<X.reps.length;i++){
  const x=X.reps[i],xm=x.reduce((z,v)=>z|1<<v,0);dom.fill(U);dom[x[0]]=1;
  let cnt=0, vals=[];
  function dfs(unseen,sz){
   if(++N>limit)throw Error("limit "+N);
   nodes[i]++;
   if(!unseen){cnt++;vals.push(x.map(v=>F[v]));return;}
   let mi=17,sel=-1,list=0;
   for(let m=unseen;m;m&=m-1){const b=m&-m,x=31-Math.clz32(b),d=dom[x];
    let cnt=0;for(let a=d;a;a&=a-1)cnt++;
    if(cnt<mi){mi=cnt;sel=x;list=d;if(mi<=1)break;}}
   if(!mi)return;
   unseen&=~(1<<sel);
   for(let i=list;i;i&=i-1){
    const y=31-Math.clz32(i&-i);let good=true;
    for(let j=0;j<allow.length;j++)if(tape[j][mod(y-Tr[allow[j]][sel])]===cap){good=false;break;}
    if(!good)continue;
    F[sel]=y;
    for(let j=0;j<allow.length;j++)tape[j][mod(y-Tr[allow[j]][sel])]++;
    const ch=changed[sz];
    let bad=false;
    for(let t=unseen;t;t&=t-1){const x=31-Math.clz32(t&-t);ch[x]=dom[x];dom[x]&=~fbit[(x-sel+17)%17][y];if(!dom[x])bad=true;}
    if(!bad)dfs(unseen,sz+1);
    for(let t=unseen;t;t&=t-1){const x=31-Math.clz32(t&-t);dom[x]=ch[x];}
    for(let j=0;j<allow.length;j++)tape[j][mod(y-Tr[allow[j]][sel])]--;
    F[sel]=-1;
   }
  }
  dfs(xm,0);
  if(cnt){
   let fixed=[];
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){const v=mod(vals[0][a]-vals[0][b]);if(vals.every(q=>mod(q[a]-q[b])===v))fixed.push([a,b,v]);}
   all.push({i,j,cnt,fixed,vals});
  }
 }
}
return {n,N,nX:X.n,nM:M.n,X:X.reps,M:M.reps,nodes,all};
}

function assert(ok,msg){if(!ok)throw Error(msg||"failed exact certificate");}
function fRank(A,p=17){
 A=A.map(row=>row.slice());const n=A[0]?.length??0;
 let pos=0;
 for(let j=0;j<n && pos<A.length;j++){
  const k=A.findIndex((r,i)=>i>=pos&&r[j]);if(k<0)continue;
  [A[pos],A[k]]=[A[k],A[pos]];
  for(let i=pos+1;i<A.length;i++){
   const a=A[pos][j],b=A[i][j];
   if(b)for(let k=j;k<n;k++) A[i][k]=(a*A[i][k]-b*A[pos][k]+17*17)%17;
  }
  pos++;
 }
 return pos;
}

const mod=x=>(x%17+17)%17;
const S=planarMin(5);
assert(S.out.length===4 && S.out.every(x=>!x.timeout && x.wit===null));

const inData=[{"SP6":[0,1,2,3,4],"coeff":[[5,0,2,0,1],[14,0,1,9,0],[13,0,11,0,1],[14,0,1,9,0],[5,0,2,1,0]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,2,0,1],[14,0,1,9,0],[13,0,11,1,2048],[14,0,1,9,0],[5,0,2,0,1]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,2,1,0],[14,0,1,9,0],[13,0,11,0,1],[14,0,1,9,0],[5,0,2,0,1]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,2,1,0],[14,0,1,9,0],[13,0,11,16,64],[14,0,1,9,0],[5,0,2,1,0]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,12,9,0],[14,0,8,0,1],[13,0,11,0,1],[14,0,8,1,0],[5,0,12,9,0]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,12,9,0],[14,0,8,0,1],[13,0,11,1,2048],[14,0,8,0,1],[5,0,12,9,0]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,12,9,0],[14,0,8,1,0],[13,0,11,0,1],[14,0,8,0,1],[5,0,12,9,0]]},{"SP6":[0,1,2,3,4],"coeff":[[5,0,12,9,0],[14,0,8,1,0],[13,0,11,16,64],[14,0,8,1,0],[5,0,12,9,0]]},{"SP6":[0,1,2,3,5],"coeff":[[4,0,9,9,0],[2,0,16,9,0],[3,0,5,0,32772],[7,0,6,9,0],[1,0,15,9,0]]},{"SP6":[0,1,2,3,5],"coeff":[[4,0,9,9,0],[2,0,16,9,0],[3,0,5,0,32769],[7,0,6,9,0],[1,0,15,9,0]]},{"SP6":[0,1,2,3,5],"coeff":[[4,0,9,9,0],[2,0,16,9,0],[3,0,5,0,5],[7,0,6,9,0],[1,0,15,9,0]]},{"SP6":[0,1,2,3,5],"coeff":[[4,0,9,9,0],[2,0,16,10,0],[3,0,5,16,0],[7,0,6,9,0],[1,0,15,9,0]]},{"SP6":[0,1,2,3,5],"coeff":[[4,0,9,10,0],[2,0,16,9,0],[3,0,5,16,0],[7,0,6,9,0],[1,0,15,9,0]]},{"SP6":[0,1,2,4,5],"coeff":[[3,0,8,9,0],[7,0,11,9,0],[10,0,1,9,0],[12,0,15,0,1],[2,0,16,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,4,9,0],[5,0,2,0,1],[15,0,7,8,128],[16,0,2,9,0],[6,0,2,10,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,4,9,0],[5,0,2,0,1],[15,0,7,9,1024],[16,0,2,9,0],[6,0,2,9,2]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,4,9,0],[5,0,2,0,1],[15,0,7,10,0],[16,0,2,9,0],[6,0,2,8,65536]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,4,9,0],[5,0,2,1,0],[15,0,7,8,128],[16,0,2,9,0],[6,0,2,9,2]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,4,9,0],[5,0,2,1,0],[15,0,7,9,1024],[16,0,2,9,0],[6,0,2,8,65536]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,6,8,2048],[5,0,2,0,1],[15,0,16,9,0],[16,0,3,10,0],[6,0,7,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,6,8,2048],[5,0,2,1,0],[15,0,16,9,0],[16,0,3,9,4096],[6,0,7,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,6,9,64],[5,0,2,0,1],[15,0,16,9,0],[16,0,3,9,4096],[6,0,7,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,6,9,64],[5,0,2,1,0],[15,0,16,9,0],[16,0,3,8,32],[6,0,7,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,6,10,0],[5,0,2,0,1],[15,0,16,9,0],[16,0,3,8,32],[6,0,7,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,10,9,0],[5,0,8,0,1],[15,0,1,9,0],[16,0,5,9,0],[6,0,10,9,0]]},{"SP6":[0,1,2,3,6],"coeff":[[9,0,13,9,0],[5,0,8,0,1],[15,0,6,9,0],[16,0,15,9,0],[6,0,9,9,0]]}];
function mod17(x){return ((x%17)+17)%17}
const alpha=(T)=>{let z=1<<17;for(let a=1;a<17;a++)for(let b=0;b<17;b++){let w=0;for(let x of T)w|=1<<mod17(a*x+b);if(w<z)z=w;}return z;};
const K=atlas(9,9,4), MAP=new Map();
for(let row of K.all){let mask=alpha(K.X[row.i]);if(!MAP.has(mask))MAP.set(mask,new Set());MAP.get(mask).add(row.j);}
const distinct=new Set(), h={}, goodrow=[], detail=[];
for(let {coeff,SP6} of inData){
 const grid=[];for(let x=0;x<17;x++)for(let y=0;y<17;y++){
   let L=0;for(let [i,[a,b,c,d,lift]] of coeff.entries()){let t=mod17(y-SP6[i]*x);L+=mod17(a*t**3+c*t+d)+17*((lift>>t)&1);}
   if(L===53)grid.push([x,y]);else if(L!==36)throw Error('bool');
 }
 let key=grid.map(([x,y])=>17*x+y).join(',');if(distinct.has(key))throw Error('duplicate');distinct.add(key);
 let gRegular=0,families=[];
 for(let d=0;d<18;d++){
  let T=Array.from({length:17},()=>[]);for(let [x,y] of grid){let line=d===17?x:mod17(y-d*x);T[line].push(d===17?y:x)}
  if(SP6.includes(d)){if(T.every(a=>a.length===9))throw Error('wrong exceptional');continue;}
  if(!T.every(a=>a.length===9))throw Error('wrong regular');
  let candidates=null;for(let t of T){let k=MAP.get(alpha(t))??new Set();candidates=candidates?new Set([...candidates].filter(v=>k.has(v))):k;}
  if(candidates?.size){gRegular++;families.push([d,[...candidates]]);}
 }
 h[gRegular]=(h[gRegular]??0)+1;if(gRegular)goodrow.push({coeff,families});
}
console.log(JSON.stringify({input:inData.length,cells:K.all.length,domains:MAP.size,h,goodrow}));
