"use strict";
// Independent rich13 atlas, Boolean reconstruction, and reciprocal domain pruning.
function planarCatalog(){
"use strict";
// Independent partial planar graph census by exact domain recomputation.
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17;
const inv=F.map(x=>F.find(y=>m(x*y)===1)??0),bit=x=>1<<x,idx=x=>31-Math.clz32(x);
const u=(1<<17)-1,pc=new Uint8Array(1<<18);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const mask=a=>a.reduce((h,x)=>h|bit(x),0),values=(b,R=F)=>R.filter(x=>b&bit(x));
const assert=(x,s)=>{if(!x)throw Error(s);};
function agl(k){
 const seen=new Uint8Array(1<<17),A=[];let N=0;
 for(let b=0;b<=u;b++)if(pc[b]===k&&!seen[b]){
  const X=values(b);A.push(X);
  for(const a of F.slice(1))for(const c of F){
   const b=mask(X.map(x=>m(a*x+c)));
   if(!seen[b]){seen[b]=1;N++;}
  }
 }
 return {A,N};
}
function pgl(k){
 const used=new Int32Array(1<<18).fill(-1),results=[];
 const gens=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:inv[x])];
 for(let b=0;b<used.length;b++)if(pc[b]===k&&used[b]===-1){
  const R=[b],id=results.length;used[b]=id;
  for(let i=0;i<R.length;i++)for(const a of gens){
   const v=mask(values(R[i],P).map(x=>a[x]));
   if(used[v]===-1){used[v]=id;R.push(v);}
  }
  const finite=Math.min(...R.filter(x=>x<bit(17)));
  results.push({finite:values(finite),size:R.length});
 }
 return {used,results};
}
function run(n,k,cap){
 const X=agl(n),D=agl(17-k),G=pgl(18-k);let visits=0,cells=0,shapes=0;
 const forbid=new Set(),actual=new Set(),alive=[];
 for(const M of D.A){
  const b=mask(M), allowed=F.filter(x=>!(b&bit(x)));
  const fit=F.map(d=>F.map(y=>mask(allowed.map(s=>m(y+d*s)))));
  for(const A of X.A){
   const h=new Int8Array(n).fill(-1),D=A.map(x=>A.map(y=>m(x-y))),seen=[];
   h[0]=0;
   function go(j){
    visits++;
    if(j===n){
     let f=bit(17);
     for(let i=0;i<n;i++)for(let j=0;j<i;j++)f|=bit(m((h[i]-h[j])*inv[D[i][j]]));
     // Vertically forbidden; determine projective orbit of actual missing directions.
     f=(u^(f&u))|bit(17);
     actual.add(pc[f]);shapes++;seen.push({f,h:Array.from(h)});return;
    }
    let i=-1,Q=0,z=18;
    for(let a=1;a<n;a++)if(h[a]===-1){
     let s=u;
     for(let c=0;c<n&&s;c++)if(h[c]>=0)s&=fit[D[a][c]][h[c]];
     if(!s)return;
     if(pc[s]<z){z=pc[s];i=a;Q=s;}
    }
    for(let t=Q;t;t&=t-1){
     const y=idx(t&-t),count=new Uint8Array(17);let good=true;
     for(let j=0;j<n;j++)if(h[j]>=0){
      if(++count[m((y-h[j])*inv[D[i][j]])]===cap){good=false;break;}
     }
     if(good){h[i]=y;go(j+1);h[i]=-1;}
    }
   }
   go(1);
   if(seen.length){
    cells++;alive.push({A,M,forms:seen});
    forbid.add(G.used[b|bit(17)]);
   }
  }
 }
 return {alive,n,k,cap,X:[X.N,X.A.length],D:[D.N,D.A.length],visits,cells,shapes,
  missingSizes:[...actual].sort((a,b)=>a-b),forbidden:[...forbid].map(x=>G.results[x]).sort((a,b)=>a.finite.join(",").localeCompare(b.finite.join(",")))};
}

const R=[[6,6,4],[6,7,4],[11,10,4],[12,10,4],[12,11,4]].map(a=>run(...a));
return R;
}

const K=planarCatalog(),J=K.slice(0,2);

const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>m(x*y)===1)??0),mk=A=>A.reduce((s,x)=>s|1<<x,0);
function cn(A){
 let b=1<<17,a0,z0;
 for(const a of F.slice(1))for(const z of F){const q=mk(A.map(x=>m(a*x+z)));if(q<b){b=q;a0=a;z0=z;}}
 return {b,a:a0,z:z0};
}
function bins(X){const n=new Map();
 for(const {M,A} of X.alive){const k=mk(M);if(!n.has(k))n.set(k,new Set());n.get(k).add(mk(A));}
 return n;
}
const doms=[bins(J[0]),bins(J[1])];
function common(Q){
 const {S,grid}=Q,R=P.filter(s=>!S.includes(s));
 return R.map(s=>{
  const D=F.map(t=>F.filter(x=>s===17?grid[17*t+x]==='1':grid[17*x+m(s*x+t)]==='1')).map(X=>{if(X.length!==6)throw Error('regular');return cn(X).b;});
  return {s,k:doms.map(a=>[...a].filter(([,b])=>D.every(x=>b.has(x))).map(([a])=>a))};
 });
}
function lifts(S,X){
 const v=S[0],T=S.filter(a=>a!==v).map(x=>x===17?0:iv[m(x-v)]),{b,a,z}=cn(T);
 return X.alive.filter(A=>mk(A.M)===b).flatMap(({A,forms})=>forms.map(({h})=>
 A.map((u,i)=>{const y=m(iv[a]*(h[i]-z*u));return [y,m(u+v*y)];})));
}
function mkLines(T,h4){
 return P.flatMap(s=>F.flatMap(t=>(T.filter(([x,y])=>(s===17?x:m(y-s*x))===t).length===h4?[s]:[])));
}

const fs=require("node:fs"),D=JSON.parse(fs.readFileSync(process.argv[2]||"K10-MARKED-EXPECTED.json","utf8"));
const verify=(x,s)=>{if(!x)throw Error(s);};
const A11=K[2],A12=K[3];
const missing=(f)=>f.toString(2).replaceAll("0","").length;
verify(K[4].shapes===90&&K[4].missingSizes.join()==="8"&&A12.shapes===14,"all 12 charts exact 10");
verify(A11.shapes===138&&A11.missingSizes.join()==="8","11 at most ten");
const all4=A11.alive.flatMap(({A,forms})=>forms.map(({h})=>mkLines(A.map((x,i)=>[x,h[i]]),4).length));
verify(all4.length===138&&all4.every(x=>x>0),"no cap3 11-set with at most ten dirs");
const perms=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:iv[x])];
const bP=I=>P.filter(x=>I&(1<<x));
function orbit(I){
 const V=[I],seen=new Set(V);
 for(let i=0;i<V.length;i++)for(const p of perms){
  const Z=mk(bP(V[i]).map(x=>p[x]));if(!seen.has(Z)){seen.add(Z);V.push(Z);}
 }
 return {S:bP(Math.min(...V.filter(x=>x<(1<<17)))),size:V.length};
}
const W11=A11.alive.filter(({A})=>mk(A)===6079).map(({M,forms})=>({M,shapes:forms.length,orb:orbit(mk(M)|1<<17)}));
const W12=[...new Set(A12.alive.map(({M})=>mk(M)|1<<17))].map(orbit);
const hyper11=[...new Set(W11.map(z=>z.orb.size))].sort((a,b)=>a-b),hyper12=[...new Set(W12.map(z=>z.size))].sort((a,b)=>a-b);
verify(hyper11.join()==="306,612"&&hyper12.join()==="306,612,2448"&&W11.reduce((v,x)=>v+x.shapes,0)===3,"driver masks");
const rowSet=new Set(A12.alive.map(({A})=>mk(A)));
const proj=(X,s)=>X.map(([x,y])=>s===17?x:m(y-s*x));
const Qs=D.models.map(({j,S,control})=>({j,S,...control}));
verify(Qs.length===18,"eighteen exact grids");
for(const Q of Qs){
 verify(Q.grid.length===289&&Array.from(Q.grid).filter(x=>x==="1").length===102,"literal grid mass");
 for(const s of P){
  const h=F.map(t=>F.filter(x=>s===17?Q.grid[17*t+x]==='1':Q.grid[17*x+m(s*x+t)]==='1').length);
  const q=Q.S.indexOf(s),C=Q.profiles[q];
  verify(h.every((x,t)=>x===(q<0?6:m(C.reduce((n,v,i)=>n+v*t**i,0)))),"literal profile replay");
 }
}
const info=Qs.map(Q=>{
 const rich=Q.S.flatMap(s=>F.flatMap(t=>{
  const X=F.filter(x=>Q.grid[17*x+m(s*x+t)]==='1');return X.length===12?[{s,t,b:cn(X).b}]:[];
 }));
 const bad=rich.filter(x=>!rowSet.has(x.b));
 return {Q,rich,bad};
});
verify(info.filter(x=>!x.bad.length).length===1&&info.filter(x=>x.Q.j<2).every(x=>x.bad.length),"only one possible chart");
const {Q,rich}=info.find(x=>!x.bad.length);
verify(Q.j===2&&Q.gauge.join()==="1,13","survivor identity");
const C=common(Q),allow=new Set(C.filter(x=>x.k.some(t=>t.length)).map(x=>x.s));
const raw=lifts(Q.S,A12),live=raw.filter(A=>mkLines(A,4).every(s=>allow.has(s)));
verify(raw.length===1&&live.length===1,"single 12 precursor");
const A=live[0],word=rich.map(r=>({s:r.s,b:cn(proj(A,r.s)).b}));
verify(rich.map(x=>x.b).join()==="8063,4095"&&word.every(x=>x.b===14331)&&word.length===2,"no recursive rich row domains");
const cap3=all4.filter(n=>!n).length;
console.log(JSON.stringify({W11,orbits12:[...new Map(W12.map(y=>[y.size,y])).values()],
 rowDomains:[...rowSet].sort((a,b)=>a-b),allModels:info.map(({Q,rich,bad})=>({j:Q.j,gauge:Q.gauge,rich:rich.length,bad})),
 last:{S:Q.S,gauge:Q.gauge,rich,A,four:mkLines(A,4),word},n11cap3:cap3},null,2));
