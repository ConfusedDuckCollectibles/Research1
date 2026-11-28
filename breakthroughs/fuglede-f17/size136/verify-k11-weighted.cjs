const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17;
const inv=F.map(x=>x?F.find(y=>x*y%17===1):0);
const bit=x=>1<<x,mask=T=>T.reduce((s,x)=>s|bit(x),0),parts=q=>P.filter(x=>q&bit(x));
const choose=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(z=>[x,...z]));
const assert=(x,s)=>{if(!x)throw Error(s)};
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
function pgl(k){
 const perms=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:inv[x])];
 const used=new Uint8Array(1<<18),out=[];
 for(let a=0;a<1<<18;a++)if(!used[a]&&pop[a]===k){
  const Q=[a];used[a]=1;for(let j=0;j<Q.length;j++)for(const g of perms){
   const r=mask(parts(Q[j]).map(x=>g[x]));if(!used[r]){used[r]=1;Q.push(r);}
  }
  const b=Math.min(...Q.filter(x=>!(x>>17)));out.push({S:parts(b),count:Q.length});
 }
 return out;
}
const FULL=new Map();
for(const {coeff} of five)for(const [a,b,c,d,L] of coeff){
 const v=F.map(t=>17-m(a*t**3+b*t*t+c*t+d)-17*(L>>t&1));
 if(Math.max(...v)!==17)continue;
 assert(v.filter(x=>x===17).length===1,"two full sections same norm");
 for(const h of F)for(const c of F.slice(1)){
  const u=F.map(t=>v[m(c*t+h)]);FULL.set(u.join(","),u);
 }
}
assert(five.length===26&&FULL.size===1088,"full-profile orbit catalog");
function entry(A,B,C,D,L){
 const V=F.map(t=>m(A*t**3+B*t*t+C*t+D)+17*(L>>t&1));
 return {A,B,C,D,L,V};
}
const cat=[0,1,2,3].map(delta=>F.map(A=>new Map()));
let counts=[];
for(const d of [0,1,2,3]){
 const D=m(-d);let c=0;
 for(const A of F)for(const B of F)for(const C of F){
  const p=F.map(t=>m(A*t**3+B*t*t+C*t+D));
  let sm=0,Z=0;for(const x of F){sm+=p[x];if(!p[x])Z|=bit(x);}const z=(136-sm)/17;
  if(!Number.isInteger(z)||z<0||z>pop[Z])continue;
  for(let L=Z;;L=(L-1)&Z){
   if(pop[L]===z&&(d?true:Boolean(L&1))){
    const e=entry(A,B,C,D,L);
    if(z&&!FULL.has(e.V.join(","))){if(!L)break;continue;}
    let mm=cat[d][A].get(B);
    if(!mm){mm=new Map();cat[d][A].set(B,mm);}
    if(!mm.has(C))mm.set(C,[]);mm.get(C).push(e);c++;
   }
   if(!L)break;
  }
 }
 counts.push(c);
}
function coeffEvalFrame(S,I){
 const W=S.map(s=>inv[S.reduce((z,t)=>s===t?z:m(z*(s-t)),1)]);
 return S.map((s,i)=>I.map(j=>m(W[i]*inv[W[j]]*I.reduce((z,h)=>h===j?z:m(z*m(s-S[h])*inv[m(S[j]-S[h])]),1))));
}
function project(matrix,v){return matrix.map(row=>m(row.reduce((s,x,j)=>s+x*v[j],0)))}
function configs(N,deficit){
 const out=[], A=[];
 function go(i,rem){
  if(i===N){if(rem===0)out.push(A.slice());return;}
  for(let d=0;d<=rem;d++){A[i]=d;go(i+1,rem-d);}
 }
 go(0,deficit);return out;
}

const patterns=new Set(markings);
assert(patterns.size===48 && [...patterns].every(s=>s.length===17&&s[0]==="4"&&[...s].reduce((z,c)=>z+Number(c),0)===17),"full mark input");
assert(JSON.stringify(counts)===JSON.stringify([64,1904,1888,1904])&&cat[0].every((B,A)=>A===0?B.size===0:B.size===4&&[...B.values()].every(c=>c.size===1&&[...c.values()].every(x=>x.length===1))),"four full values per cubic lead");
const convert=cat.map(da=>da.map(A=>Array.from({length:17},(_,B)=>{
 const M=A.get(B);if(!M)return null;
 const R=[];for(const [C,e] of M)R[C]=e;
 return {R,c:[...M.keys()]};
})));
function dot(a,b){assert(b.length<=a.length,"partial interpolation dimensions");let n=0;for(let k=0;k<b.length;k++)n+=a[k]*b[k];return n%17}
const defs=configs(7,3);
const orbits=pgl(7),out=[];
for(const jOrbit of ids){
 const {S,count}=orbits[jOrbit];
 const Wi=S.map(s=>inv[S.reduce((z,t)=>t===s?z:m(z*(s-t)),1)]);
 const PX=F.flatMap(x=>F.map(y=>S.map(s=>m(y-s*x))));
 const rays=S.map(s=>F.map(x=>17*x+s*x%17));
 const C=new Map(), key=I=>I.join();
 function M(I){
  const k=key(I);if(!C.has(k)){
   const P=coeffEvalFrame(S,I);
   for(let e=0;e<I.length;e++){
    const X=S.map((s,j)=>m(Wi[j]*s**e));
    assert(JSON.stringify(project(P,I.map(j=>X[j])))===JSON.stringify(X),"weighted interpolation monomial control");
   }
   C.set(k,P);
  }
  return C.get(k);
 }
 let p3=0,btries=0,p2=0,ct=0,p1=0,mark=0,correct=0,zero=0,kept=[];
 for(const delta of defs){
  if(wantFull&&delta.filter(u=>!u).length!==wantFull)continue;
  const W=delta.map((u,i)=>u?-1:i).filter(i=>i>=0);
  const X=W.slice(0,3),Y=W.slice(0,4),R3=M(X),R2=M(Y);
  const other=S.map((_,i)=>i).filter(i=>!Y.includes(i));
  const C1=other.map(x=>M(Y.concat(x)));
  const idx=Y.slice();
  const ifull=new Set(W);
  for(let a=1;a<17;a++)for(let b=1;b<17;b++){
   const A=project(R3,[1,a,b]);
   if(A.some((u,i)=>!cat[delta[i]][u].size))continue;p3++;
   const D=A.map((u,i)=>convert[delta[i]][u]);
   const opt=Y.map(i=>[...cat[0][A[i]].keys()]);
   const B=Array(7);
   for(const v0 of opt[0])for(const v1 of opt[1])for(const v2 of opt[2])for(const v3 of opt[3]){
    if(++btries>budget){zero=1;break;}
    const V4=[v0,v1,v2,v3];
    let good=true;
    for(const i of other){B[i]=D[i][dot(R2[i],V4)];if(!B[i]){good=false;break;}}
    if(!good)continue;p2++;
    for(let i=0;i<4;i++)B[Y[i]]=D[Y[i]][V4[i]];
    const C4=Y.map(i=>B[i].c[0]);
    let k=0;for(let j=1;j<3;j++)if(B[other[j]].c.length<B[other[k]].c.length)k=j;
    const e=other[k], rem=other.filter(i=>i!==e), d0=rem[0],d1=rem[1],
          r0=C1[k][d0],r1=C1[k][d1], u0=dot(r0,C4),u1=dot(r1,C4);
    for(const c of B[e].c){
     ct++;const p0=(u0+r0[4]*c)%17,p1s=(u1+r1[4]*c)%17;
     const f0=B[d0].R[p0],f1=B[d1].R[p1s];if(!f0||!f1)continue;p1++;
     const opts=Y.map((z,j)=>B[z].R[C4[j]]).concat([B[e].R[c],f0,f1]), ord=Y.concat([e,d0,d1]), g=Array(7);
     function point(i){
      if(i===7){
       correct++;
       function check(o){let uu=0; const T=PX[o];for(let j=0;j<7;j++)uu+=g[j].V[T[j]];return (uu-48)/17}
       for(const i of W){
        const row=[];
        for(const r of rays[i]){const v=check(r);if(v<0||v>4||!Number.isInteger(v))return;row.push(v);}
        if(!patterns.has(row.join("")))return;
       }
       mark++;const s=PX.map((_,i)=>check(i));
       if(s.some(v=>v<0||v>4||!Number.isInteger(v)))return;
       assert(s[0]===4&&s.reduce((a,b)=>a+b,0)===136,"global");
       if(kept.length<10)kept.push({delta,g:g.map(({A,B,C,D,L})=>[A,B,C,D,L]),w:s.join("")});
       return;
      }
      for(const z of opts[i]){g[ord[i]]=z;point(i+1);}
     }
     point(0);
    }
   }
   if(zero)break;
  }
  if(zero)break;
 }
 out.push({S,count,zero,p3,btries,p2,ct,p1,profileTuples:correct,markerPass:mark,kept});
}
return {counts,orbits:orbits.length,out};

