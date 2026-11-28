"use strict";
// Run with modes q5B,q4B,q3W,etc. Num operations in Z17; 289 sites exact integers.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>{const a=x%17;return a<0?a+17:a;};
const iv=F.map(i=>F.find(x=>m(x*i)===1)??0),arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const pop=new Uint8Array(1<<18);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);
const mask=A=>A.reduce((v,t)=>v|1<<t,0),vals=(b,V=F)=>V.filter(x=>b&(1<<x)),sum=a=>a.reduce((x,y)=>x+y,0);
const CK=(b,s)=>{if(!b)throw Error(s);};
function pgl(){
 const g=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:iv[x])],seen=new Uint8Array(1<<18),out=[];
 for(let b=0;b<seen.length;b++)if(pop[b]===7&&!seen[b]){
  const Q=[b];seen[b]=1;
  for(let i=0;i<Q.length;i++)for(const f of g){const z=mask(vals(Q[i],P).map(x=>f[x]));if(!seen[z]){seen[z]=1;Q.push(z);}}
  out.push({S:vals(Math.min(...Q.filter(x=>x<1<<17))),size:Q.length});
 }
 CK(sum(out.map(x=>x.size))===31824,"PGL gen");
 return out;
}
const Pw=F.map(x=>arr(6,i=>m(x**i)));
function profs(D){
 const R=arr(17,()=>[]);let least=1e9,ct=0;
 for(let lead=1;lead<17;lead++){
  const c=Array(6).fill(0);c[D]=lead;
  function rec(j){
   if(j===D-1){
    const g=Pw.map(a=>m(a.reduce((s,x,i)=>s+x*c[i],0)));
    if(g.some(x=>x>10)||sum(g)!==102)return;
    const q=sum(g.map(x=>(x-6)**2));CK(q%34===0,"q units");
    R[lead].push({c:c.slice(),g,q:q/34});ct++;least=Math.min(least,q/34);return;
   }
   for(const k of F){c[j]=k;rec(j+1);}
  }
  rec(0);
 }
 return {R,least,ct};
}
const W=S=>S.map(s=>iv[S.reduce((a,t)=>s===t?a:m(a*(s-t)),1)]);
function mon(s,r){return arr(r+1,k=>m(s**k));}
function interpolation(piv,t){
 return piv.map((p,i)=>m(piv.reduce((a,q,j)=>i===j?a:m(a*(t-q)*iv[m(p-q)]),1)));
}


function allMasks8(){
 const g=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:iv[x])],seen=new Uint8Array(1<<18),out=[];
 for(let b=0;b<seen.length;b++)if(pop[b]===8&&!seen[b]){
  const Q=[b];seen[b]=1;
  for(let i=0;i<Q.length;i++)for(const f of g){const z=mask(vals(Q[i],P).map(x=>f[x]));if(!seen[z]){seen[z]=1;Q.push(z);}}
  out.push({S:vals(Math.min(...Q.filter(x=>x<1<<17))),size:Q.length});
 }
 CK(sum(out.map(x=>x.size))===43758,"PGL8 coverage");
 return out;
}
const masks=allMasks8();
function roots(S){
 const src=mask(S),G=[];
 for(const a of F)for(const b of F)for(const c of F)for(const d of F){
  if((a||b||c||d)!==1||m(a*d-b*c)===0)continue;
  const q=P.map(s=>s===17?(c?m(a*iv[c]):17):m(c*s+d)?m((a*s+b)*iv[m(c*s+d)]):17);
  if(mask(S.map(t=>q[t]))===src)G.push(q);
 }
 const seen=new Set(),out=[];
 for(const s of P)if(!seen.has(s)){
  const B=[...new Set(G.map(g=>g[s]))].sort((a,b)=>a-b);
  B.forEach(t=>seen.add(t));out.push({r:s,ro:B});
 }
 return {G:G.length,out};
}
function stat(){return {gauges:0,d3:0,d2:0,mod:0,exactEnergy:0,yes:0,controls:[]};}
const tab3=profs(3),tab4=profs(4),tab5=profs(5);
CK([tab3.ct,tab4.ct,tab5.ct].join()==="0,28,224","local profiles");
const pc0=P.map(x=>Array.from({length:6},(_,d)=>m(x**d)));
function originalShift(z,u,deg){
 const c=z.c;
 const bin=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1],[1,5,10,10,5,1]];
 return {q:z.q,g:F.map(t=>z.g[m(t+u)]),c:Array.from({length:6},(_,d)=>m(c.slice(d).reduce((s,a,j)=>s+a*bin[d+j][d]*pc0[u][j],0)))};
}
const shiftCache=arr(6,()=>arr(17,()=>arr(17,()=>null)));
function getShift(deg,a,u){
 const R=shiftCache[deg][a];
 if(!R[u])R[u]=(deg===3?tab3:deg===4?tab4:tab5).R[a].map(z=>originalShift(z,u,deg));
 return R[u];
}
function makeLayer(X,num,source) {
 const D=arr(17,()=>null),V=[];
 for(const r of X){
  const u=source(r);let b=D[u];
  if(!b){b=D[u]={at:u,q:100,list:[]};V.push(b);}
  b.list.push(r);if(b.q>r.q)b.q=r.q;
 }
 V.sort((a,b)=>a.q-b.q);
 return {D,V,q:V[0]?.q??100};
}
function profileBins(S,A,B,d) {
 const W0=W(S),H=[];
 const floor=d===5?3:4,lim=40-(S.length-1)*floor;
 for(let i=0;i<S.length;i++){
  const a=m(A[i]*W0[i]),b=m(B[i]*W0[i]),ivw=iv[W0[i]];
  let opts=[];
  if(a)opts=getShift(d,a,m(b*iv[m(d*a)])).filter(z=>z.q<=lim);
  else if(d===5&&b)for(const u of F)opts.push(...getShift(4,b,u).filter(z=>z.q<=lim));
  else if(d===5&&!b)for(const l of F.slice(1))for(const u of F)opts.push(...getShift(3,l,u).filter(z=>z.q<=lim));
  // Quartic callers only use top-nonzero.
  const data=makeLayer(opts,0,z=>m(z.c[3]*ivw));
  for(const t of data.V){
   t.child=makeLayer(t.list,0,z=>m(z.c[2]*ivw));
   for(const u of t.child.V){
    u.by=arr(17,()=>[]);
    for(const z of u.list)u.by[z.c[1]].push(z);
   }
  }
  H.push(data);
 }
 return H;
}
function interCache(S,k){
 const C=new Map();
 return function(ord){
  const h=ord.join();
  if(!C.has(h)){
   const tab=ord.slice(k).map(j=>interpolation(ord.slice(0,k).map(i=>S[i]),S[j]));
   C.set(h,arr(k,i=>F.map(x=>tab.map(B=>m(x*B[i])))));
  }
  return C.get(h);
 };
}
function evalpoly(B,k,tab,fn) {
 // Inputs in the original order. Last coordinates are determined by interpolation.
 const total=sum(B.map(x=>x.q));if(total>40)return;
 const A=B.map(b=>b.V.filter(u=>total-b.q+u.q<=40));
 const o=Array.from({length:B.length},(_,i)=>i).sort((a,b)=>A[a].length-A[b].length);
 const G=tab(o),N=B.length-k,sel=Array(B.length),L=arr(k+1,()=>Array(N).fill(0));
 const Z=o.slice(k).map(i=>B[i].D),min=arr(k+1,j=>sum(o.slice(j).map(i=>B[i].q)));
 function go(j,q) {
  if(j===k){
   for(let i=0;i<N;i++){const u=Z[i][L[k][i]%17];if(!u)return;sel[o[k+i]]=u;q+=u.q;if(q>40)return;}
   fn(sel);return;
  }
  const x=o[j],u=L[j],v=L[j+1],f=G[j];
  for(const a of A[x]){
   if(q+a.q+min[j+1]>40)break;
   const C=f[a.at];for(let i=0;i<N;i++)v[i]=u[i]+C[i];
   sel[x]=a;go(j+1,q+a.q);
  }
 }
 go(0,0);
}
function direct(S,lines,D,H,gauge) {
 H.exactEnergy++;
 const grid=[];
 for(const I of lines){
  let t=0;for(let j=0;j<8;j++)t+=D[j].g[I[j]];
  if(t!==42&&t!==59&&t!==76)return;
  grid.push((t-42)/17);
 }
 CK(sum(grid)===102,"weighted mass");
 const Dbl=grid.filter(a=>a===2).length;CK(Dbl<=7,"doubles cap");
 for(const s of P){
  const B=Array(17).fill(0);
  for(const x of F)for(const y of F)B[s===17?x:m(y-s*x)]+=grid[17*x+y];
  const i=S.indexOf(s);CK(B.every((t,j)=>t===(i<0?6:D[i].g[j])),"exact reprojection");
 }
 H.yes++;H.controls.push({gauge,Dbl,grid:grid.join(""),profiles:D.map(z=>z.c),Peaks:D.map(z=>Math.max(...z.g))});
}
function lin(S,H,B,T,gauge){
 const o=F.slice(0,8).sort((a,b)=>B[a].list.length-B[b].list.length);
 const U=o.slice(0,6).map(i=>B[i].list),tail=arr(7,i=>sum(o.slice(i).map(j=>B[j].q)));
 const j=o[6],k=o[7],v=iv[m(S[j]-S[k])],D=Array(8);
 function walk(i,A,C,E,q){
  if(q+tail[i]>40)return;
  if(i===6){
   const u=m(v*(S[k]*A-C)),w=m(-A-u);
   for(const x of B[j].by[u])for(const y of B[k].by[w])if(m(E+x.c[0]+y.c[0])===8){
    H.mod++;if(q+x.q+y.q<33)continue;
    D[j]=x;D[k]=y;direct(S,T,D,H,gauge);
   }
   return;
  }
  for(const a of U[i]){
   D[o[i]]=a;const d=a.c[1];
   walk(i+1,A+d,C+S[o[i]]*d,E+a.c[0],q+a.q);
  }
 }
 walk(0,0,0,0,0);
}
function planeLines(S){return F.flatMap(x=>F.map(y=>S.map(s=>m(y-s*x))));}
function quintic(S,j0=0,j1=1000){
 const H=stat(),root=roots(S),G=interCache(S,4),V=interCache(S,5),T=planeLines(S);
 const cells=root.out.flatMap(({r})=>F.map(f=>[r,f]));
 for(let j=j0;j<Math.min(j1,cells.length);j++){
  const [r,f]=cells[j],A=S.map(s=>r===17?1:m(s-r)),q=S.filter((_,i)=>A[i]).slice(0,2);
  const B=S.map(s=>m(f*(s-q[0])*(s-q[1])));
  const C=profileBins(S,A,B,5);H.gauges++;
  evalpoly(C,4,G,x=>{
   H.d3++;
   evalpoly(x.map(t=>t.child),5,V,y=>{H.d2++;lin(S,H,y,T,[r,f]);});
  });
 }
 return {S,j0,j1:Math.min(j1,cells.length),root,...H};
}
function quartic(S){
 const H=stat(),V=interCache(S,5),T=planeLines(S),W0=W(S);
 for(const a of F)for(const b of F)for(const c of F){
  if(![1,3,9,10].includes(a||b||c))continue;
  const A=S.map(s=>m(a+b*s+c*s*s));
  if(A.some(t=>!t))continue;
  const B0=A.map((t,i)=>Math.min(...tab4.R[m(t*W0[i])].map(x=>x.q),100));
  if(sum(B0)>40)continue;
  for(const d of F)for(const e of F){
   H.gauges++;
   const B=S.map(s=>m((s-S[0])*(s-S[1])*(d+e*s)));
   const C=profileBins(S,A,B,4);if(C.some(c=>c.V.length!==1))continue;
   evalpoly(C.map(r=>r.V[0].child),5,V,y=>{H.d2++;lin(S,H,y,T,[a,b,c,d,e]);});
  }
 }
 return {S,...H};
}

const arg=process.argv[2]??"all",I=arg==="all"?masks.map((_,i)=>i):[Number(arg)];
const out=I.map(j=>{
 const {S,size}=masks[j],q4=quartic(S),q5=quintic(S);
 return {j,S,size,q4,q5};
});
console.log(JSON.stringify(out,null,2));
