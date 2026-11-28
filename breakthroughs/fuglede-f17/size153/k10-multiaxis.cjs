const mod=x=>(x%17+17)%17;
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
const A=atlas(9,7,4); const orbits=new Map();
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
     palList:palettes,firstInadmissibleDomain:fibres.findIndex(t=>compat[orbits.get(mask(t))].size===0)});
 }
 return out;
}



const hist=new Map();
function charts(S,name){
 for(let d=0;d<18;d++){
  const G=F.map(()=>[]);
  for(const [x,y] of S)G[d===17?x:mod(y-d*x)].push(d===17?y:x);
  if(G.some(T=>T.length!==9))continue;
  const D=G.map(T=>orbits.get(mask(T)));
  const c=[...D].sort((a,b)=>a-b);
  const k=c.join(",");
  if(!hist.has(k))hist.set(k,{name,d,c,need:[...new Set(c)]});
 }
}
charts(Wang,"W");charts(Triangle,"T");
const H=[...hist.values()];
const stats=[];
for(let j=0;j<A.M.length;j++){
 const Z=[17,...A.M[j]], T=[];
 const orig=A.all.filter(x=>x.j===j);
 for(const q of orig)for(const y of q.vals){
  const x=A.X[q.i];
  const D=Z.map(d=>orbits.get(mask(x.map((t,h)=>d===17?t:mod(y[h]-d*t)))));
  if(D.some(x=>x===undefined))throw Error("pair lost missing direction");
  T.push(D);
 }
 const U=[...new Map(T.map(q=>[q.join(","),q])).values()];
 let nodes=0, leaves=0;let first=null;
 function rec(bags,pos,opts,skips){
   nodes++;
   if(pos===8||opts.filter(x=>x>=0).length>=6){
    leaves++;
    if(!first)first=[opts.slice(),bags.length,bags.slice(0,3)];
    return;
   }
   for(let s=0;s<H.length;s++){
    const C=H[s], B=bags.filter(b=>C.need.includes(b[pos]));
    if(!C.need.every(q=>B.some(b=>b[pos]===q)))continue;
    if(opts.some((h,a)=>h>=0&&!H[h].need.every(q=>B.some(b=>b[a]===q))))continue;
    rec(B,pos+1,[...opts,s],skips);
   }
   if(pos>0&&skips<2)rec(bags,pos+1,[...opts,-1],skips+1);
 }
 rec(U,0,[],0);
 stats.push({j,n:U.length,nodes,leaves,first});
}

const out={hist:H.map(({name,d,need})=>[name,d,need.length]),
 atlas:[A.N,A.M.length,A.all.reduce((b,c)=>b+c.cnt,0)],
 sumSignatures:stats.reduce((b,c)=>b+c.n,0),
 initiallyViable:stats.filter(x=>x.nodes>1).length,
 dfs:stats.reduce((b,c)=>b+c.nodes,0),
 leaves:stats.reduce((b,c)=>b+c.leaves,0)};
assert(JSON.stringify(out)===JSON.stringify({
hist:[["W",3,8],["W",5,3],["W",6,4],["T",1,6],["T",2,15],["T",3,15]],
atlas:[1509227,75,23651],sumSignatures:21941,initiallyViable:54,dfs:535,leaves:0}),"joint palette gate");
console.log(JSON.stringify(out));

