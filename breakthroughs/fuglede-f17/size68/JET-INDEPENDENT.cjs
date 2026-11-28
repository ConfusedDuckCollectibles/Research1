"use strict";
// Independent jet audit: x-ordered literal atlas plus direct two-sided frame change.
const P=17,F=Array.from({length:P},(_,i)=>i),FF=F.concat(17),m=x=>(x%17+17)%17,U=(1<<17)-1;
const inv=F.map(x=>x?F.find(y=>x*y%17===1):0);
const check=(b,s)=>{if(!b)throw Error(s)};
const rg=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const pw=F.map(x=>Array.from({length:11},(_,d)=>{let r=1;for(let i=0;i<d;i++)r=r*x%17;return r;}));
const mon=d=>rg(d+1,i=>[d-i,i]);
const upto=d=>rg(d+1,i=>mon(i)).flat();
const evalMon=(v,t)=>pw[v[0]][t[0]]*pw[v[1]][t[1]]%17;
function schur(A){
 const n=A.length,I=A.map((r,i)=>r.concat(rg(n,j=>+(i===j))));
 for(let j=0;j<n;j++){
  const q=I.findIndex((r,i)=>i>=j&&r[j]);check(q>=0,"singular interpolation frame");
  [I[j],I[q]]=[I[q],I[j]];const s=inv[I[j][j]];I[j]=I[j].map(a=>m(a*s));
  for(let r=0;r<n;r++)if(r!==j&&I[r][j]){
   const z=I[r][j];for(let k=j;k<2*n;k++)I[r][k]=m(I[r][k]-z*I[j][k]);
  }
 }return I.map(x=>x.slice(n));
}
function columns(){
 const p=[];
 return {p,add(input){
  const v=Int32Array.from(input,m);
  for(let i=0;i<v.length;i++)if(v[i]){
   if(!p[i]){let a=inv[v[i]];for(let j=i;j<v.length;j++)v[j]=m(v[j]*a);p[i]=v;return true;}
   let a=v[i];for(let j=i;j<v.length;j++)v[j]=m(v[j]-a*p[i][j]);
  }
  return false;
 }};
}
const bm=A=>A.reduce((k,x)=>k|(1<<x),0),keys=A=>A.toString();
function choose(n,k){
 let a=[],out=[];function rec(i){
  if(a.length===k){out.push(a.slice());return}
  for(let j=i;j<=n-k+a.length;j++){a.push(j);rec(j+1);a.pop();}
 }rec(0);return out;
}
// Canonicalize using only affine maps sending a chosen ordered domain pair to 0,1.
function canonDomain(xs){
 let best=1<<17;
 for(let a of xs)for(let b of xs)if(a!==b){
  const r=inv[m(b-a)];let code=0;for(let x of xs)code|=1<<m((x-a)*r);
  best=Math.min(best,code);
 }return best;
}
const domains=new Map();
for(let xs of choose(17,10)){
 let c=canonDomain(xs);domains.set(c,(domains.get(c)??0)+1);
}
check(Array.from(domains.values()).reduce((s,a)=>s+a,0)===19448,"affine census");
const points=FF.map(x=>x===17?[1,0]:[x,1]);
const det=(a,b)=>m(points[a][0]*points[b][1]-points[a][1]*points[b][0]);
function canonPalette(S){
 let best=1<<18,witness=null;
 for(let a of S)for(let b of S)if(a!==b)for(let c of S)if(a!==c&&b!==c){
  const A=det(b,c),B=det(b,a),tmp=S.map(x=>{
   let z=m(det(x,c)*B);return z?m(det(x,a)*A*inv[z]):17;
  });
  let k=bm(tmp);if(k<best){best=k;witness=[a,b,c]};
 }return {best,witness};
}
const models=[{"i":14,"g":131391,"T":[0,4,8,9,10,11,14,16],"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"g":132399,"T":[0,1,3,4,8,11,13,16],"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}];
function shapeKey(A){
 let best=null;
 for(let s=1;s<17;s++)for(let [a,b] of A){
  const ids=A.map(([x,y])=>17*m(s*(x-a))+m(s*(y-b))).sort((u,v)=>u-v);
  const key=ids.map(x=>String(x).padStart(3,"0")).join(".");
  if(best===null||key<best)best=key;
 }
 return best;
}
const report=[];
for(let {i,g,Q} of models){
 const T=F.filter(s=>!(g&(1<<s)));
 const M=Q.map(q=>[Math.floor(q/17),q%17]);
 const horizontal=FF.map(s=>rg(11,d=>m(M.reduce((a,[x,y])=>a+pw[s===17?y:m(x+s*y)][d],0))));
 check(horizontal.every(H=>H.slice(0,10).every(q=>!q)),"nonzero lower horizontal moment");
 const roots=FF.filter(s=>horizontal[s][10]===0);
 const rootOrbit=canonPalette(roots),markOrbit=canonPalette(T);
 check(roots.length===10&&rootOrbit.best===markOrbit.best,"marked root transfer");
 const H=F.map(d=>F.map(y=>bm(T.map(s=>m(y+d*s)))));
 const lifts=[],raw={nodes:0,total:0,directionHist:{},fitRank:{},fourLines:{},dims:{}},known=[];
 for(let mask of domains.keys()){
  const X=F.filter(a=>mask&(1<<a)),Y=new Int8Array(10);
  const C=rg(T.length,()=>new Uint8Array(17));
  for(let q=0;q<T.length;q++)C[q][0]=1; // X[0]=Y[0]=0.
  check(X[0]===0,"domain zero");
  const intercept=rg(10,j=>F.map(y=>T.map(s=>m(y-s*X[j]))));
  function insert(t){
   ++raw.nodes;
   if(t===10){
    ++raw.total;
    const A=X.map((x,j)=>[x,Y[j]]),E=columns(),k=[],ranks=[];
    for(let d=0;d<=4;d++){
     for(let z of mon(d))if(E.add(A.map(a=>evalMon(a,z))))k.push(z);
     ranks.push(k.length);
    }
    const rk=String(ranks);raw.fitRank[rk]=(raw.fitRank[rk]??0)+1;
    if(ranks[3]!==9)return;
    const four=C.reduce((n,a)=>n+a.reduce((s,q)=>s+Number(q===4),0),0);
    check(four>=1,"marked four-line");
    raw.fourLines[four]=(raw.fourLines[four]??0)+1;
    const D=new Set();
    for(let a=0;a<10;a++)for(let b=0;b<a;b++)D.add(m((Y[a]-Y[b])*inv[m(X[a]-X[b])]));
    raw.directionHist[D.size]=(raw.directionHist[D.size]??0)+1;
    lifts.push({A,k});return;
   }
   let values=U;
   for(let a=0;a<t&&values;a++)values&=H[m(X[t]-X[a])][Y[a]];
   for(;values;values&=values-1){
    const y=31-Math.clz32(values&-values),L=intercept[t][y];
    if(L.some((b,q)=>C[q][b]===4))continue;
    Y[t]=y;L.forEach((b,q)=>C[q][b]++);insert(t+1);L.forEach((b,q)=>C[q][b]--);
   }
  }
  insert(1);
 }
 for(const {A,k} of lifts){
  const ed=k.map(v=>v[0]+v[1]);
  check(keys(ed)==="0,1,1,2,2,2,3,3,3,4","filtered ranks");
  // Physical evaluation E whose rows are points; use the transposed frame for the right argument.
  const E=k.map(z=>A.map(a=>evalMon(a,z))),Einv=schur(E);
  const D=A.map(([x,y],a)=>A.map(([u,v],b)=>{
   let X=m(x-u),Y=m(y-v);
   if(a===b)return {X,Y,du:0,dv:0};
   const s=m(Y*inv[X]);check(T.includes(s)&&X,"actual pair direction");
   // At a simple root only one factor contributes to the formal gradient.
   const z=T.reduce((r,x)=>x===s?r:m(r*(Y-x*X)),1);
   return {X,Y,du:m(-s*z),dv:z};
  }));
  let result=[];
  for(let r=1;r<=3;r++){
   const allowed=[],forbidden=[];
   for(let a=0;a<10;a++)for(let b=0;b<10;b++)(ed[b]+r<=ed[a]?allowed:forbidden).push([a,b]);
   const J=columns(),degrees=mon(10-r);
   function quotient(P){ // Entry of E^T J E^{-T} for each forbidden position.
    return forbidden.map(([a,b])=>{
     let z=0;for(let p=0;p<10;p++)for(let q=0;q<10;q++)z+=E[a][p]*P[p][q]*Einv[q][b];
     return m(z);
    });
   }
   let shear=rg(forbidden.length,()=>0).map(z=>[z,z]);
   for(let a=0;a<10;a++)for(let h=0;h<2;h++){
    const qa=quotient(rg(10,p=>D[p].map(v=>p===a?(h===0?v.du:v.dv):0)));
    J.add(qa);if(r===1)qa.forEach((v,i)=>shear[i][h]+=v);
   }
   const gradControl=[rg(10,a=>D[a].map(d=>d.du)),rg(10,a=>D[a].map(d=>d.dv))].map(quotient);
   if(r===1)check(shear.every((row,i)=>row.every((v,h)=>m(v-gradControl[h][i])===0)),"two common shear kernel controls");
   // Compute and verify the full explicit polynomial coefficients of the two degree-nine shear forms.
   const unipoly=T.reduce((a,s)=>{
    const b=rg(a.length+1,()=>0);
    a.forEach((v,j)=>{b[j]=m(b[j]-s*v);b[j+1]=m(b[j+1]+v);});return b;
   },[1]);
   const S=[rg(10,k=>m(-(10-k)*unipoly[k])),rg(10,k=>m(-(k+1)*unipoly[k+1]))];
   const Q=[];
   for(let j=0;j<degrees.length;j++){
    const p=quotient(D.map(row=>row.map(v=>evalMon([v.X,v.Y],degrees[j]))));J.add(p);Q.push(p);
   }
   if(r===1)for(let h=0;h<2;h++)for(let i=0;i<forbidden.length;i++)
     check(m(shear[i][h]+Q.reduce((a,v,j)=>a+v[i]*S[h][j],0))===0,"shear coefficient kernel witness");
   const rank=J.p.filter(x=>x).length,remaining=31-r-rank;
   result.push([allowed.length,rank,remaining]);
  }
  const signature=JSON.stringify(result);raw.dims[signature]=(raw.dims[signature]??0)+1;
  if(known.length===0)known.push(A);
 }
 check(raw.dims["[[38,28,2],[18,29,0],[6,28,0]]"]===(i===14?43:24)&&Object.keys(raw.dims).length===1,"jet atlas");
 report.push({i,roots,T,rootOrbit,markOrbit,...raw,known,shapeIDs:lifts.map(({A})=>shapeKey(A)).sort()});
}
console.log(JSON.stringify({domains:domains.size,domainSizes:Array.from(domains.values()).reduce((a,x)=>(a[x]=(a[x]??0)+1,a),{}),report},null,2));
