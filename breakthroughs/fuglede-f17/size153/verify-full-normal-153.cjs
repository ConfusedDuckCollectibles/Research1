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
const A=atlas(9,9,8);
assert(A.nX===24310 && A.nM===24310 && A.X.length===95 && A.M.length===95);
assert(A.N===620695 && A.all.length===135);
let nGraphs=0;
for(const row of A.all){
 const T=A.X[row.i], F=new Set(A.M[row.j]);
 assert(row.vals.length===row.cnt);
 for(const y of row.vals){
  assert(y.length===9 && y[0]===0);
  const lines=new Map();
  for(let i=0;i<9;i++)for(let j=0;j<i;j++){
   let m=0;while(mod(m*(T[i]-T[j]))!==mod(y[i]-y[j]))m++;
   assert(!F.has(m));
   const key=17*m+mod(y[i]-m*T[i]);
   lines.set(key,(lines.get(key)??0)+1);
  }
  assert([...lines.values()].every(k=>k<=28)); // binom(8,2)
  nGraphs++;
 }
}
const out=[];
for(const i of [...new Set(A.all.map(c=>c.i))].sort((a,b)=>a-b)){
 const C=A.all.filter(c=>c.i===i);
 const W=[Array(9).fill(1),...C.flatMap(c=>c.vals.slice(1).map(y=>y.map((v,t)=>mod(v-c.vals[0][t]))))];
 const found=[];
 for(const anchor of [0,1]){
  let J=null;
  for(let m=0;m<(1<<9);m++){
   if(!(m>>anchor&1))continue;
   const I=A.X[i].map((_,k)=>k).filter(k=>m>>k&1);
   if(I.length>4 || (J && I.length>=J.length))continue;
   const full=fRank(W.map(x=>I.map(k=>x[k])));
   const omit=fRank(W.map(x=>I.filter(k=>k!==anchor).map(k=>x[k])));
   if(full===omit)J=I; // column anchor is a combination of the others in I.
  }
  assert(J && J.length<=4);found.push(J);
 }
 const alphabet=Math.max(...C.map(c=>new Set(c.vals.map(y=>mod(y[1]-y[0]))).size));
 assert(alphabet<=8);
 out.push({i,T:A.X[i],cells:C.length,supports:found,alphabet});
}
const cubic=Array.from({length:17},(_,b)=>new Set(Array.from({length:17},(_,x)=>mod(x*x*x+b*x))).size);
assert(cubic[0]===17 && cubic.slice(1).every(n=>n===11));
assert(out.length===23);
console.log(JSON.stringify({minimumGate:S.out,atlas:{nodes:A.N,nGraphs,cells:A.all.length,T:A.X.length,palettes:A.M.length},cubic,out}));


// Complement of Wang's 136-point example and the three-exception 153 triangle.
const F=Array.from({length:17},(_,x)=>x);
const one=x=>mod(x)||17;
function shadow(rule){
 return F.flatMap(x=>F.filter(y=>rule(x,y)).map(y=>[x,y]));
}
const Wang=shadow((x,y)=>mod(-2*x*x+6)+mod(y*y+6)+
                           mod(-2*(y-x)**2+6)+mod((y-2*x)**2+6)===24);
const Triangle=shadow((x,y)=>one(x)+one(y)+one(1-x-y)===35);
assert(Wang.length===153 && Triangle.length===153);
const mask=T=>T.reduce((acc,x)=>acc|1<<x,0);
const orbits=new Map();
for(let i=0;i<A.X.length;i++)
 for(let a=1;a<17;a++)for(let b=0;b<17;b++){
  const k=mask(A.X[i].map(x=>mod(a*x+b)));
  assert(!orbits.has(k)||orbits.get(k)===i);
  orbits.set(k,i);
 }
assert(orbits.size===24310);
function comb(A,S){
 const compat=A.X.map(()=>new Set());
 for(const c of A.all)compat[c.i].add(c.j);
 const out=[];
 for(let d=0;d<=17;d++){
  const fibres=F.map(()=>[]);
  for(const [x,y] of S)fibres[d===17?x:mod(y-d*x)].push(d===17?y:x);
  if(fibres.some(t=>t.length!==9))continue;
  const ts=[...new Set(fibres.map(t=>orbits.get(mask(t))))].sort((a,b)=>a-b);
  assert(A.X.every((t,i)=>orbits.get(mask(t))===i)); // same lex x-reps
  const palettes=A.M.map((m,j)=>j).filter(j=>ts.every(i=>compat[i].has(j)));
  out.push({d,distinct:ts.length,palettes:palettes.length,
     firstInadmissibleDomain:fibres.findIndex(t=>compat[orbits.get(mask(t))].size===0)});
 }
 return out;
}
const B=atlas(9,8,8);
assert(B.N===967359&&B.all.length===1957&&B.X.length===95&&B.M.length===95);
const w8=comb(A,Wang),t8=comb(A,Triangle),w9=comb(B,Wang),t9=comb(B,Triangle);
assert(w8.length===14&&t8.length===15);
assert(w8.concat(t8).every(x=>x.firstInadmissibleDomain>=0&&x.palettes===0));
assert(w9.filter(x=>!x.palettes).length===8&&t9.filter(x=>!x.palettes).length===12);
console.log(JSON.stringify({
 allowed8:{Wang:w8,Triangle:t8},
 allowed9:{nodes:B.N,nGraphs:B.all.reduce((s,c)=>s+c.cnt,0),cells:B.all.length,Wang:w9,Triangle:t9}
}));
if(typeof process!=="undefined"&&process.argv.includes("--optional-allowed10")){
 const C=atlas(9,7,8),w=comb(C,Wang),t=comb(C,Triangle);
 assert(C.N===1884026&&C.all.length===6807&&C.X.length===95&&C.M.length===75);
 assert(w.concat(t).every(x=>x.palettes>0));
 console.log(JSON.stringify({allowed10:{nodes:C.N,nGraphs:C.all.reduce((s,c)=>s+c.cnt,0),cells:C.all.length,Wang:w,Triangle:t}}));
}
