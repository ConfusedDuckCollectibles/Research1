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
const A=atlas(9,8,4); const orbits=new Map();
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


const F5=JSON.parse(typeof suppliedFive==="string" ? suppliedFive :
  require("node:fs").readFileSync(process.argv[2]||"FIVE-SPECIAL-EXPECTED.json","utf8"));
const stat=X=>[X.N,X.X.length,X.M.length,X.all.length,X.all.reduce((s,c)=>s+c.cnt,0)];
const shape=[];
for(const [v,e,c] of [[9,12,7],[9,10,4],[15,5,4],[15,4,3]]){
 const X=atlas(v,e,c);
 shape.push([v,17-e,c,...stat(X),X.all.map(z=>X.M[z.j])]);
}
const K8=atlas(9,9,4);
const w9=comb(A,Wang), t9=comb(A,Triangle), w8=comb(K8,Wang);
const five=F5.flatMap(x=>x.shadow).map(q=>comb(K8,F.flatMap(x=>F.filter(y=>q.W[17*x+y]==="1").map(y=>[x,y]))));
assert(w9.length===14&&w9.every(x=>!x.palettes),"Wang cap4 <=9");
assert(w8.length===14&&w8.every(x=>!x.palettes),"Wang cap4 <=8");
assert(t9.length===15&&t9.every(x=>!x.palettes),"Triangle cap4 <=9");
assert(five.length===2&&five.every(P=>P.length===13&&P.every(x=>!x.palettes)),"5-special cap4 <=8");
assert(JSON.stringify(shape)===JSON.stringify([
 [9,5,7,76000,95,25,0,0,[]], [9,7,4,176800,95,75,0,0,[]],
 [15,12,4,43888,1,25,1,8,[[0,1,2,5,14]]], [15,13,3,158621,1,11,0,0,[]]
]),"finite shape controls");
assert(JSON.stringify(stat(K8))===JSON.stringify([331300,95,95,25,36]),"cap4 <=8 atlas");
assert(JSON.stringify(stat(A))===JSON.stringify([634165,95,95,605,862]),"cap4 <=9 atlas");
const ctr=[];
for(const a of [1,3])for(const c of F){
 const values=F.map(x=>mod(a*x*x+c));
 if(values.reduce((r,v)=>r+v,0)===153&&Math.max(...values)<=15) {
  assert(Math.max(...values)===15,"quadratic peak");
  ctr.push([a,c,values.reduce((r,v)=>r+(v-9)**2,0)]);
 }
}
const wangHist=Array.from(new Set(F.flatMap(d=>[d,17]))).flatMap(d=>{
 const c=F.map(t=>Wang.filter(([x,y])=>(d===17?x:mod(y-d*x))===t).length);
 return c.every(v=>v===9)?[]:[c.sort((a,b)=>a-b)];
});
const q=W=>W.reduce((r,v)=>r+(v-9)**2,0);
assert(wangHist.length===4&&wangHist.every(v=>v[16]===15&&q(v)===306),"Wang richness/profile variance");
const s2=307*153+18*153*152-307*17*9**2;
const rich=s2/306, nlines=307-rich, rest=rich*(18-4), lo=Math.floor(rest/nlines), nh=rest-lo*nlines;
const C=n=>n*(n-1)/2;
assert(rich===140&&(nlines-nh)*C(lo)+nh*C(lo+1)+rich*C(4)>C(rich),"projective incidence contradiction");
console.log(JSON.stringify({shape,cap4:[stat(K8),stat(A)],
 chart:{Wang8:w8.length,Wang9:w9.length,Triangle9:t9.length,five8:five.map(x=>x.length)},
 quadratics:ctr,wangHist:wangHist[0],rich,doubleCount:[s2,nlines,rest,lo,nh,(nlines-nh)*C(lo)+nh*C(lo+1)+rich*C(4),C(rich)]}));
