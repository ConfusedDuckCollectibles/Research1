"use strict";
// Direct meet-in-the-middle exact reconstruction. No author fixtures used.
const p=17,F=Array.from({length:p},(_,i)=>i),M=x=>(x%p+p)%p;
const inv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
const assert=(x,s)=>{if(!x)throw Error(s);};
const sq=x=>x*x, pw=(x,j)=>j===0?1:M(x*pw(x,j-1));
function cat(d,maxV){
 const C=F.map(()=>F.map(()=>[]));let least=1e5, raw=0;
 for(const a of F.slice(1))for(const b of (d===4?F:[0]))for(const c of (d===2?[0]:F))for(const t of F){
  const g=F.map(x=>M(a*pw(x,d)+b*pw(x,2)+c*x+t));
  const Z=g.reduce((h,z,i)=>z===0?h|1<<i:h,0);
  for(let H=Z;;H=(H-1)&Z){
   const f=g.map((z,i)=>z+17*(H>>i&1));
   if(f.reduce((s,z)=>s+z,0)===153){
    const v=f.reduce((s,z)=>s+sq(z-9),0);
    least=Math.min(least,v);if(v<=maxV){raw++;C[a][b].push([c,t,v,H]);}
   }
   if(!H)break;
  }
 }
 for(const a of C)for(const b of a)b.sort((x,y)=>x[2]-y[2]);
 return {C,least,raw};
}
const C2=cat(2,1224),C3=cat(3,544),C4=cat(4,544);
assert([C2.least,C3.least,C4.least].join(",")==="272,204,136","variance minima");
const ws=S=>S.map(x=>inv[S.reduce((v,y)=>y===x?v:M(v*(x-y)),1)]);
const feasible=(S,H)=>F.every(x=>F.every(y=>{
 let q=0;for(let i=0;i<S.length;i++){
  const t=M(y-S[i]*x);
  const [b,h]=H[i];
  q+=M(b.reduce((s,a)=>M(s*t+a),0))+17*(h>>t&1);
 }
 return q===9*(S.length-1)||q===9*(S.length-1)+17;
}));
function split(options,S,callback){
 // Each option [coefficient vector, integer variance]. Its linear
 // and constant coefficients are the last two entries.
 const n=S.length,k=Math.floor(n/2);
 const minimum=options.map(R=>R[0]?.[1]??1e5);
 if(minimum.reduce((u,v)=>u+v,0)>1224)return;
 const code=(v,a,b,c)=>((v*17+M(a))*17+M(b))*17+M(c);
 function table(lo,hi,target){
  const H=[];const spare=Array(hi+1).fill(0);
  for(let i=hi-1;i>=lo;i--)spare[i]=minimum[i]+spare[i+1];
  const budget=1224-minimum.reduce((z,v,j)=>z+(j<lo||j>=hi?v:0),0);
  function go(i,v,a,b,c){
   if(i===hi){target(v,a,b,c,H);return;}
   for(const [P,var0,lift] of options[i]){
     if(v+var0+spare[i+1]>budget)break; // Options ordered by exact variance.
     H.push([P,lift]);const s=P[P.length-2];go(i+1,v+var0,a+s,b+s*S[i],c+P[P.length-1]);H.pop();
   }
  }
  go(lo,0,0,0,0);
 }
 const T=new Map();
 table(0,k,(v,a,b,c,H)=>{const x=code(v,a,b,c);if(!T.has(x))T.set(x,[]);T.get(x).push(H.slice());});
 table(k,n,(v,a,b,c,H)=>{for(const R of T.get(code(1224-v,-a,-b,9*(n-1)-c))??[])callback(R.concat(H));});
}
"use strict";
// Independent partial planar graph census by exact domain recomputation.
const P=F.concat(17),m=M;
const bit=x=>1<<x,idx=x=>31-Math.clz32(x);
const u=(1<<17)-1,pc=new Uint8Array(1<<18);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const mask=a=>a.reduce((h,x)=>h|bit(x),0),values=(b,R=F)=>R.filter(x=>b&bit(x));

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
 const forbid=new Set(),actual=new Set(),domain=new Set();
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
     actual.add(pc[f]);shapes++;seen.push(f);return;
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
    cells++;domain.add(mask(A));
    forbid.add(G.used[b|bit(17)]);
   }
  }
 }
 return {domain:[...domain],n,k,cap,X:[X.N,X.A.length],D:[D.N,D.A.length],visits,cells,shapes,
  missingSizes:[...actual].sort((a,b)=>a-b),forbidden:[...forbid].map(x=>G.results[x]).sort((a,b)=>a.finite.join(",").localeCompare(b.finite.join(",")))};
}

const reps=[[0,1,3,4,5,7],[0,1,2,3,4,5],[0,3,4,5,6,9],[0,1,2,4,6,8]];
const atlas=run(8,6,4);assert(atlas.shapes===4&&atlas.domain.length===2,"local domain gate");
const allowed=new Set(atlas.domain.flatMap(b=>F.slice(1).flatMap(a=>F.map(t=>mask(values(b).map(x=>M(a*x+t)))))));
const all=[];
for(const S of reps){
 const W=ws(S), phases=[];let B=0,blocked=0;
 for(const L of [1,3,9,10]){
  let ct=0, bp=0;
  for(const q0 of F)for(const q1 of F)for(const q2 of F){
   const options=S.map((s,i)=>{
    const a=M(W[i]*L),b=M(W[i]*(q0+q1*s+q2*s*s));
    return C4.C[a][b].map(([c,d,v,H])=>[[a,0,b,c,d],v,H]);
   });
   split(options,S,R=>{
    if(!feasible(S,R))return;
    ct++;
    const Q=F.flatMap(x=>F.filter(y=>{
     let sum=0;
     for(const [i,[p,H]] of R.entries()){
      const t=M(y-S[i]*x);sum+=M(p.reduce((v,c)=>M(v*t+c),0))+17*(H>>t&1);
     }
     return sum===45;
    }).map(y=>[x,y]));
    assert(Q.length===136,"Boolean mass");
    for(const d of P){
     const T=F.map(()=>[]);
     for(const [x,y] of Q){const [t,s]=d===17?[x,y]:[M(y-d*x),x];T[t].push(s);}
     if(T.some(a=>a.length!==8))continue;
     assert(T.some(a=>!allowed.has(mask(a))),"potential cap4 at-most-six chart");
     bp++;
    }
   });
  }
  assert(bp===12*ct,"regular chart count");
  phases.push({L,ct,bp}); B+=ct;blocked+=bp;
 }
 all.push({S,B,blocked,phases});
}
assert(all.map(x=>x.B).join()==="166,65,440,100","4-orbit census");
console.log(JSON.stringify({atlas,all}));
