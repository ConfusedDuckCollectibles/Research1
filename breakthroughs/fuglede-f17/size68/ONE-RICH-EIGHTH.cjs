'use strict';
// Exact F17 size68 one-rich moment/height gates. Default is complete degree six
// inferred from every actual exterior configuration; optional --degree7-preflight
// returns an explicitly inconclusive higher-degree stage.
const Q=[[0,5],[0,7],[0,10],[0,12],[1,1],[1,3],[1,4],[1,16],[2,3],[2,10],[2,13],[2,15],[3,1],[3,2],[3,7],[3,14],[4,1],[4,11],[4,13],[4,16],[5,6],[5,10],[5,13],[5,16],[6,4],[6,7],[6,10],[6,14],[7,1],[7,4],[7,7],[7,14],[8,1],[8,5],[8,12],[8,13],[9,4],[9,5],[9,12],[9,16],[10,3],[10,10],[10,13],[10,16],[11,3],[11,7],[11,10],[11,13],[12,1],[12,4],[12,7],[12,11],[13,1],[13,4],[13,6],[13,16],[14,3],[14,10],[14,15],[14,16],[15,2],[15,4],[15,7],[15,14],[16,1],[16,13],[16,14],[16,16]];
const P=[[1,16],[2,13],[3,7],[4,13],[5,6],[8,1],[9,16],[12,11],[13,4],[14,10],[15,4],[16,1]];

function setup(P,d){
 const p=17,F=[...Array(p).keys()],m=x=>(x%p+p)%p,inv=F.map(x=>F.find(y=>m(x*y)===1)??0);
 const pow=(x,k)=>{let y=1;while(k--)y=m(x*y);return y;};
 const mon=[];for(let a=0;a<=d;a++)for(let b=0;a+b<=d;b++)mon.push([a,b]);
 const vals=[];for(let x of F)for(let y of F)vals.push(mon.map(([a,b])=>m(pow(x,a)*pow(y,b))));
 const idx=([x,y])=>p*x+y;
 function reduce(A,n){
  let piv=[];A=A.map(r=>r.slice());
  for(let j=0;j<n;j++){
   let i=A.findIndex((r,i)=>i>=piv.length&&r[j]!==0);if(i<0)continue;
   let k=piv.length;piv.push(j);[A[i],A[k]]=[A[k],A[i]];
   let u=inv[A[k][j]];A[k]=A[k].map(x=>m(x*u));for(let i=0;i<A.length;i++)if(i!==k&&A[i][j]){
    let u=A[i][j];A[i]=A[i].map((x,c)=>m(x-u*A[k][c]));
   }
  }
  let non=Array.from({length:n},(_,i)=>i).filter(c=>!piv.includes(c));
  return non.map(j=>Array.from({length:n},(_,i)=>i===j?1:piv.includes(i)?m(-A[piv.indexOf(i)][j]):0));
 }
 let B=reduce(P.map(t=>vals[idx(t)]),mon.length);
 let V=vals.map(v=>B.map(b=>m(b.reduce((s,c,i)=>s+c*v[i],0))));
 let patches=[];
 for(let x of F)for(let y of F)for(let s=1;s<=8;s++) patches.push({x,y,s,L:P.map(([u,v])=>17*m(x+s*u)+m(y+s*v))});
 return {p,F,m,inv,reduce,patches,V,B,mon};
}

const {F,m,inv,reduce,B,V,mon}=setup(P,7), idx=(x,y)=>17*x+y;
let PS=new Set(P.map(([x,y])=>idx(x,y))), mult=F.map(x=>F.map(y=>m(x*y)));
const patches=[];
for(let c=0;c<289;c++)for(let s=1;s<=8;s++)patches.push(P.map(([a,b])=>idx(m((c/17|0)+s*a),m(c%17+s*b))));
const patch=(c,s)=>patches[c*8+Math.min(s,17-s)-1];
const pairs=[];
for(let x=0;x<17;x++)for(let y=0;y<17;y++){const q=idx(x,y);if(!q)continue;pairs.push(q);}
const [a,b]=(()=>{for(let a of P)for(let b of P)if(m(a[0]*b[1]-a[1]*b[0]))return [a,b]})();
const D=inv[m(a[0]*b[1]-a[1]*b[0])],G=[];
for(let c of P)for(let e of P)if(m(c[0]*e[1]-c[1]*e[0])){
 const T=[m((c[0]*b[1]-e[0]*a[1])*D),m((-c[0]*b[0]+e[0]*a[0])*D),m((c[1]*b[1]-e[1]*a[1])*D),m((-c[1]*b[0]+e[1]*a[0])*D)];
 if(P.every(([x,y])=>PS.has(idx(m(T[0]*x+T[1]*y),m(T[2]*x+T[3]*y)))))G.push(T);
}
const reps=pairs.filter(q=>G.every(T=>idx(m(T[0]*(q/17|0)+T[1]*(q%17)),m(T[2]*(q/17|0)+T[3]*(q%17)))>=q));
function add(R,x,d){
 let v=Uint8Array.from(x);
 for(let j=0;j<d;j++)if(v[j]){
  if(!R[j]){const t=mult[inv[v[j]]];for(let k=j;k<d;k++)v[k]=t[v[k]];R[j]=v;return true;}
  const r=R[j],t=mult[v[j]];for(let k=j;k<d;k++){let s=v[k]-t[r[k]];v[k]=s<0?s+17:s;}
 }return false;
}
function rrank(rows,W,n,min=n){
 const R=Array(n);let k=0;
 for(const t of rows)if(add(R,W[t],n)&&++k>=min)return [k,R];
 return [k,R];
}
function subst(W,H){return W.map(r=>Uint8Array.from(H,g=>m(g.reduce((s,t,i)=>s+t*r[i],0))));}
function linear(rankR,d){
 const R=rankR[1],free=F.slice(0,d).filter(i=>!R[i]);
 if(d>17)throw Error('dimension');
 return free.map(v=>{
   let x=Array(d).fill(0);x[v]=1;
   for(let j=d-1;j>=0;j--)if(R[j]){let z=0;for(let k=j+1;k<d;k++)z+=R[j][k]*x[k];x[j]=m(-z);}
   return x;
 });
}

const canon=new Int16Array(289);for(let c=0;c<289;c++){const x=c/17|0,y=c%17;canon[c]=Math.min(...G.map(T=>idx(m(T[0]*x+T[1]*y),m(T[2]*x+T[3]*y))));}
const dif=(a,b)=>idx(m((a/17|0)-(b/17|0)),m(a%17-b%17));
function canonical(set,q,r,s){
 const target=[q,r,s];
 for(const z of set)for(const T of G){
   const L=set.filter(a=>a!==z).map(a=>{const x=m((a/17|0)-(z/17|0)), y=m(a%17-z%17);return idx(m(T[0]*x+T[1]*y),m(T[2]*x+T[3]*y));}).sort((a,b)=>a-b);
   for(let i=0;i<3;i++){if(L[i]<target[i])return false;if(L[i]>target[i])break;}
 }
 return true;
}
const atlasStats=[],live=[];
for(const q of reps){
 const H=reduce(patch(q,1).map(i=>V[i]),B.length), d=H.length, W=subst(V,H);
 const hist=Array(d+1).fill(0);
 for(let r=q+1;r<289;r++){
 if(canon[r]<q||canon[dif(r,q)]<q)continue;
 const A=rrank(patch(r,1),W,d), h=d-A[0]; 
 if(!h) {
   for(let s=r+1;s<289;s++)if(canon[s]>=q&&canon[dif(s,q)]>=q&&canon[dif(s,r)]>=q&&canonical([0,q,r,s],q,r,s))hist[0]++;
   continue;
 }
 const M=linear(A,d), T=subst(W,M);
 for(let s=r+1;s<289;s++){
  if(canon[s]<q||canon[dif(s,q)]<q||canon[dif(s,r)]<q||!canonical([0,q,r,s],q,r,s))continue;
  const C=rrank(patch(s,1),T,h), w=h-C[0];hist[w]++;
  if(w){
   const L=linear(C,h);
   const basis=L.map(v=>Array.from({length:d},(_,j)=>m(v.reduce((u,z,i)=>u+z*M[i][j],0))));
   live.push({q,r,s,h:w,basis});
  }
 }
 }
 atlasStats.push([q,...hist]); 
}
const X=Array.from({length:289},(_,c)=>c/17|0),Y=Array.from({length:289},(_,c)=>c%17);
const difSite=(a,b)=>idx(m(X[a]-X[b]),m(Y[a]-Y[b]));
const sub=Array.from({length:289},(_,a)=>Uint16Array.from(X,(_,b)=>difSite(a,b)));
const path=[];for(let c=0;c<289;c++)for(let s=1;s<17;s++){
 const v=inv[m(1-s)], d0=s===1?0:idx(m(X[c]*v),m(Y[c]*v));
 const sc=m(s*v);
 path.push({c,s,d0, arr:patch(c,s), sh:Uint16Array.from(X,(_,b)=>idx(m(X[b]*sc),m(Y[b]*sc)))});
}
function test(H,K,anchor){
 const d=K.length,W=subst(subst(V,H),K);
 const n=path.length, C=[],nC=new Uint16Array(289),nL=new Uint16Array(17), tallC=new Uint16Array(289), tallL=new Uint16Array(17);
 const hist=Array(d+1).fill(0),nA=anchor.length;
 for(let i=0;i<n;i++){
  const u=path[i], s=u.s,c=u.c;if(s===1&&anchor.includes(c))continue;
  let rows=u.arr;
  if(s!==1){rows=rows.concat(anchor.map(a=>sub[u.d0][u.sh[a]]));}
  const r=rrank(rows,W,d);const h=d-r[0];hist[h]++;
  if(!h)continue;
  nC[c]++; nL[s]++;
  if(h>2){ tallC[c]++;tallL[s]++; }
  C.push([i,h,r[1]]);
 }
 function cap(cnt,level){
  let v=0;for(let i=0;i<cnt.length;i++){let k=cnt[i];if(!k)continue;const a=(level?(i===1?nA:0):+anchor.includes(i));v+=Math.min(k,(level?12:4)-a);}return v;
 }
 return {d, W,C,hist,bound:Math.min(cap(nC,false),cap(nL,true)), tall:Math.min(cap(tallC,false),cap(tallL,true))};
}
function fits(D,x){
  const d=x.length;for(const r of D)if(r){let t=0;for(let j=0;j<d;j++)t+=r[j]*x[j];if(t%17)return false;}
  return true;
}
function dot(u,v){let s=0;for(let i=0;i<u.length;i++)s+=u[i]*v[i];return s%17;}
const encode=u=>u.reduce((s,x)=>17*s+x,0);
function formgen(d,h,R,forms){
 const L=linear([d-h,R],d);
 if(h===1){const x=L[0].map(v=>m(v*inv[L[0].find(u=>u)]));forms.set(encode(x),x);return;}
 const vs=F.map(i=>L[0].map((x,j)=>m(x+i*L[1][j]))).concat([L[1]]);
 for(const y of vs){const a=inv[y.find(t=>t)];const x=y.map(t=>m(t*a));forms.set(encode(x),x);}
}
function bounds(N,a){
 const C=new Uint16Array(289),D=new Uint16Array(17);
 for(const i of N){const u=path[i];C[u.c]++;D[u.s]++;}
 const rad=C.reduce((s,k,c)=>s+Math.min(4-(a.includes(c)?1:0),k),0);
 const lev=D.reduce((s,k,z)=>s+Math.min(z===1?12-a.length:12,k),0);
 return Math.min(rad,lev);
}
function core(N,zero){
 const L=N.length;
 const adj=Array.from({length:L},()=>[]);
 const ok=(p,q)=>{
   if(p.s===q.s)return true;
   const t=inv[m(q.s-p.s)];
   return zero[idx(m(t*(q.s*X[p.c]-p.s*X[q.c])),m(t*(q.s*Y[p.c]-p.s*Y[q.c])))];
 };
 for(let i=0;i<L;i++)for(let j=0;j<i;j++)if(ok(path[N[i]],path[N[j]])){adj[i].push(j);adj[j].push(i);}
 const deg=adj.map(x=>x.length),out=[];
 for(let i=0;i<L;i++)if(deg[i]<51)out.push(i);
 for(let j=0;j<out.length;j++)for(const k of adj[out[j]])if(deg[k]>=51&&--deg[k]===50)out.push(k);
 const use=[];for(let j=0;j<L;j++)if(deg[j]>=51)use.push(j);
 return {N:use.map(t=>N[t]),adj:use.map(t=>adj[t].filter(j=>deg[j]>=51)),ix:use};
}

function check(ok,desc){if(!ok)throw Error(desc);}
const total=Array(17).fill(0);
for(const rr of atlasStats)for(let k=1;k<rr.length;k++)total[k-1]+=rr[k];
check(B.length===24&&G.length===8&&reps.length===40,"fixture/stabilizer");
const hor=[];for(let d=0;d<18;d++){const v=Q.map(([x,y])=>d===17?x:m(y-d*x));let prev=v.map(()=>1);for(let j=0;j<=9;j++){check(m(prev.reduce((s,a)=>s+a,0))===0,"horizontal moment");prev=prev.map((z,k)=>m(z*v[k]));}}
let burn=0;
for(const T of G)for(let c=0;c<289;c++){
 const seen=new Uint8Array(289),n=Array(290).fill(0);
 const u=X[c],v=Y[c];
 for(let a=0;a<289;a++)if(!seen[a]){let k=a,d=0;do{seen[k]=1;d++;k=idx(m(T[0]*X[k]+T[1]*Y[k]+u),m(T[2]*X[k]+T[3]*Y[k]+v));}while(k!==a);n[d]++;}
 let D=[1,0,0,0,0];for(let z=1;z<=4;z++)for(let k=0;k<n[z];k++)for(let i=4;i>=z;i--)D[i]+=D[i-z];
 burn+=D[4];
}
check(burn===G.length*289*total.reduce((s,k)=>s+k,0),"Burnside disagree");

const axisLines=[];
for(let d=0;d<18;d++)for(let t=0;t<17;t++){
 const row=[];for(let q=0;q<289;q++)if((d===17?X[q]:m(Y[q]-d*X[q]))===t)row.push(q);
 axisLines.push([d,t,row]);
}
function factorFinal(A,N,zero){
 const found=axisLines.filter(([,t,row])=>row.every(i=>zero[i]));
 check(found.length===7,"residual form did not have seven factors");
 const groups={};for(const [d,t] of found)(groups[d]??=[]).push(t);
 const top=Object.entries(groups).sort((a,b)=>b[1].length-a[1].length)[0];
 const d=+top[0],T=top[1], ell=q=>d===17?X[q]:m(Y[q]-d*X[q]);
 const Pprofile=F.map(t=>P.filter(([x,y])=>(d===17?x:m(y-d*x))===t).length);
 if(T.length===7){
  check(Pprofile.some(k=>k>0&&k<4),"parallel factors need short rich quota");
  return ["parallel7",0];
 }
 if(T.length===5){
  const anchors=new Map(),cnt=new Map();
  for(const q of A){const k=17+ell(q);anchors.set(k,(anchors.get(k)??0)+1);}
  for(const i of N){const w=path[i],z=inv[w.s],k=17*z+m(ell(w.c)*z);cnt.set(k,(cnt.get(k)??0)+1);}
  for(const k of anchors.keys())if(!cnt.has(k))cnt.set(k,0);
  let bound=0;
  for(const [k,n] of cnt){
    const z=k/17|0,w=k%17,a=anchors.get(k)??0;
    const cap=Pprofile.every((v,t)=>v<2||T.includes(m((w-t)*inv[z])))?4:1;
    check(a<=cap,"known anchor violates projected weight");
    bound+=Math.min(cap-a,n);
  }
  check(bound<52,"projection capacity failed");
  return ["parallel5",bound];
 }
 check(T.length===1,"unrecognized factor palette");
 const c0=A[0],c1=A[1];
 const onLine=q=>m((X[c1]-X[c0])*(Y[q]-Y[c0])-(Y[c1]-Y[c0])*(X[q]-X[c0]))===0;
 check(A.every(onLine)&&N.every(i=>onLine(path[i].c)),"not one physical plane");
 return ["onePlane",8];
}

const proof={}, high={}, gateStats={}, factors={};
for(const L of live){
 const A=[0,L.q,L.r,L.s],d=L.h;
 if(d===10){
  const axis=m(Y[L.q]*inv[X[L.q]]);
  const weights=F.map(t=>P.filter(([x,y])=>m(y-axis*x)===t).length);
  const levels=F.filter(t=>weights[t]);
  check((axis===4||axis===10)&&levels.length===4&&levels.every(t=>weights[t]===3),"high sharp line anchor");
  check(A.every(t=>m(Y[t]-axis*X[t])===0),"high anchors not collinear");
  const anchorUnion=new Set(A.flatMap(c=>patch(c,1)));
  check(levels.every(t=>[...anchorUnion].filter(x=>m(Y[x]-axis*X[x])===t).length>7),"high missing line factor");
  high[axis]=(high[axis]??0)+1;continue;
 }
 const H=reduce(patch(L.q,1).map(i=>V[i]),B.length),v=test(H,L.basis,A);
 const Z=gateStats[d]??(gateStats[d]={anchors:0,possibleFifths:0,allCap:0,tallCap:0,maxAll:0,maxTall:0});Z.anchors++;Z.possibleFifths+=v.C.length;
 Z.maxAll=Math.max(Z.maxAll,v.bound);Z.maxTall=Math.max(Z.maxTall,v.tall);
 if(v.bound<52){Z.allCap++;continue;}
 if(v.tall>=52)throw Error("unclosed tall branch");
 Z.tallCap++;
 const S=proof[d]??(proof[d]={anchors:0,forms:0,cap:0,kcore:0,maxCap:0,maxCore:0,fit:0});S.anchors++;
 const forms=new Map();
 for(const [i,h,R] of v.C)if(h<=2)formgen(d,h,R,forms);
 S.forms+=forms.size;
 for(const x of forms.values()){
   const N=v.C.filter(([,h,R])=>fits(R,x)).map(([i])=>i);
   S.fit=Math.max(S.fit,N.length);
   let z=bounds(N,A);S.maxCap=Math.max(S.maxCap,z);
   if(z<52){S.cap++;continue;}
   const zero=v.W.map(r=>dot(r,x)===0);const M=core(N,zero).N;
   z=bounds(M,A);S.maxCore=Math.max(S.maxCore,z);
   if(z<52){S.kcore++;continue;}
   const [kind,cap]=factorFinal(A,M,zero); const rec=factors[kind]??(factors[kind]={count:0,max:0});rec.count++;rec.max=Math.max(rec.max,cap);
 }
}
console.log(JSON.stringify({atlas:total,burn,high,gateStats,proof,factors}));

