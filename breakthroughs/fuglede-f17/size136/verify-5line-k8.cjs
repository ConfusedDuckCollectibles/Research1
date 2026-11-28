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

const F=Array.from({length:17},(_,i)=>i);
const Wang=F.flatMap(x=>F.filter(y=>mod(-2*x*x+6)+mod(y*y+6)+mod((y-x)**2*(-2)+6)+mod((y-2*x)**2+6)===41).map(y=>[x,y]));
const Triangle=F.flatMap(x=>F.filter(y=>x+y>=17).map(y=>[x,y]));
const mask=t=>t.reduce((s,x)=>s|1<<x,0);
function charts(a,Q){
 let IDs=new Map();a.X.forEach((T,i)=>{for(let b=0;b<17;b++)for(let c=1;c<17;c++)IDs.set(mask(T.map(x=>mod(c*x+b))),i)});
 const allows=a.X.map((_,i)=>new Set(a.all.filter(c=>c.i===i).map(x=>x.j)));
 return F.concat(17).map(d=>{
  const Qs=F.map(()=>[]);Q.forEach(([x,y])=>Qs[d===17?x:mod(y-d*x)].push(d===17?y:x));
  if(Qs.some(t=>t.length!==8))return null;
  const domains=Qs.map(t=>IDs.get(mask(t)));
  const choices=a.M.map((_,j)=>j).filter(j=>domains.every(i=>allows[i].has(j)));
  return [d,choices];
 }).filter(x=>x);
}

const inv=F.map(x=>F.find(y=>x*y%17===1));const P=F.concat(17);
const orbits=Function("\"use strict\";\n// Independent planar height enumeration for size-153 no-full gates.\nconst p=17,I=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(I),m=x=>(x%p+p)%p;\nconst B=x=>1<<x,U=(1<<p)-1,ux=b=>P.filter(x=>b&B(x)), mask=t=>t.reduce((q,x)=>q|B(x),0);\nconst pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);\nconst iv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));\nconst assert=(x,s)=>{if(!x)throw Error(s);};\nconst permutations=[\n P.map(x=>x===I?I:m(x+1)),P.map(x=>x===I?I:m(x*3)),P.map(x=>x===I?0:x===0?I:iv[x])\n];\nconst gauge=B(0)|B(1)|B(I);\nfunction reps(k){\n const done=new Uint8Array(1<<18),out=[];\n for(let j=0;j<done.length;j++)if(!done[j]&&pop[j]===k){\n  const Q=[j];done[j]=1;\n  for(let i=0;i<Q.length;i++){\n   const S=ux(Q[i]);for(const v of permutations){const n=mask(S.map(x=>v[x]));\n     if(!done[n]){done[n]=1;Q.push(n);}}\n  }\n  const g=Q.filter(q=>(q&gauge)===gauge).sort((a,b)=>a-b)[0];\n  assert(g,\"projective triple normalization\");\n  out.push({g,k,rawCount:Q.length,compat:Q.includes(mask([0,3,4,5,6,9]))});\n }\n return out;\n}\nreturn reps;")();
function gate(k){
 const a=atlas(8,17-k,5);
 const B=[...new Set([Wang,Triangle].flatMap(Q=>charts(a,Q).flatMap(row=>row[1])))];
 const IDs=new Map();
 for(const j of B)for(const u of F.slice(1))for(const d of F){
  IDs.set(mask(a.M[j].map(x=>mod(u*x+d))),j);
 }
 const threshold=k===8?4:7,out=[];
 for(const orb of orbits(k)){
  const S=P.filter(x=>orb.g>>x&1);
  const good=P.filter(x=>!(orb.g>>x&1)).filter(v=>{
   const T=v===17?S:S.map(t=>t===17?0:inv[mod(t-v)]);
   const ex=F.filter(x=>!T.includes(x));
   return IDs.has(mask(ex));
  });
  out.push({S,good,orbit:orb.rawCount});
 }
 return {k,palettes:a.M.length,allowed:B.length,count:out.length,hist:out.map(r=>r.good.length).sort((a,b)=>a-b),survive:out.filter(x=>x.good.length>=threshold)};
}

const chosen=gate(8).survive;
if(chosen.length!==1||chosen[0].good.length!==4)throw Error("unique S");
const {S,good}=chosen[0];
const a=atlas(8,9,5);
const domId=new Map(),palId=new Map();
for(const [arr,IDs] of [[a.X,domId],[a.M,palId]])arr.forEach((T,i)=>{
 for(const b of F)for(const c of F.slice(1))IDs.set(mask(T.map(x=>mod(c*x+b))),i);
});
function mob(v,t){return v===17?t:t===v?17:t===17?0:inv[mod(t-v)]}
function atlasChart(Q,k){
 const allows=a.X.map((_,i)=>new Set(a.all.filter(c=>c.i===i).map(x=>x.j)));
 return F.concat(17).map(d=>{
  const Qs=F.map(()=>[]);Q.forEach(([x,y])=>Qs[d===17?x:mod(y-d*x)].push(d===17?y:x));
  if(Qs.some(t=>t.length!==8))return null;
  const domain=Qs.map(t=>domId.get(mask(t)));
  if(!domain.every(i=>allows[i].has(k)))return null;
  const h=Array(a.X.length).fill(0);domain.forEach(d=>h[d]++);return {d,h};
 }).filter(x=>x);
}
const axes=good.map(v=>{
 const allowed=S.map(t=>mob(v,t));const missing=F.filter(t=>!allowed.includes(t));return {v,i:palId.get(mask(missing)),allowed};
});
const [ax]=axes;
let gauge=null;for(const c of F.slice(1))for(const d of F){
 const allowed=ax.allowed.map(t=>mod(c*t+d));
 if(mask(F.filter(t=>!allowed.includes(t)))===mask(a.M[ax.i]))gauge=[c,d]
}
if(!gauge)throw Error("gauge");
const newAxes=axes.map(({v})=>{const w=mob(ax.v,v);return w===17?17:mod(gauge[0]*w+gauge[1])});
const shape=[];
for(const r of a.all.filter(q=>q.j===ax.i))for(const y of r.vals){
 const T=a.X[r.i];
 const v=newAxes.map(s=>domId.get(mask(s===17?T:y.map((z,j)=>mod(z-s*T[j])))));
 if(v.some(x=>x===undefined))throw Error("axis missing");
 shape.push(v);
}
const tuples=[...new Map(shape.map(v=>[v.join(","),v])).values()];
const rules=axes.map(x=>atlasChart(Wang,x.i));
let combos=0,margPass=0,boundedPass=0,visits=0,passed=null;
const tailIds=[];
function visit(R){
 if(R.length<4){for(const b of rules[R.length])visit([...R,b]);return;}
 combos++;
 let keep=tuples.filter(v=>v.every((x,j)=>R[j].h[x]));
 if(R.some(({h},j)=>h.some((x,i)=>x&&!keep.some(v=>v[j]===i))))return;
 margPass++;
 const d=R.map(r=>r.h.slice());
 function integer(){
  if(++visits>200000)throw Error("integer branch bound");
  let p=-1,z=-1,B=null;
  for(let j=0;j<4;j++)for(let i=0;i<d[j].length;i++)if(d[j][i]){
   const C=keep.filter(x=>x[j]===i&&x.every((t,q)=>d[q][t]));
   if(!C.length)return false;
   if(!B||C.length<B.length){p=j;z=i;B=C;}
  }
  if(!B)return true;
  for(const w of B){w.forEach((x,j)=>d[j][x]--);if(integer())return true;w.forEach((x,j)=>d[j][x]++);}
  return false;
 }
 if(integer()){boundedPass++;passed={R,keep};}
}
visit([]);
return {S,good,axes,chosen:ax.i,newAxes,nShapes:shape.length,tuples:tuples.length,nRules:rules.map(a=>a.length),combos,margPass,boundedPass,visits,passed};

