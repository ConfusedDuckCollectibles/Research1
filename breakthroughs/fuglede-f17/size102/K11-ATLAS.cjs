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
    if(g.some(x=>x>12)||sum(g)!==102)return;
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
function stabilize(s){return {S:s,W:W(s),eta:F.flatMap(x=>F.map(y=>s.map(t=>m(y-t*x))))};}
function mkStat(){return {outer:0,prefix:0,local:0,quadratic:0,modular:0,energy:0,positive:0,energyPeak:{},witness:[]};}
function trygrid(P,C,Q,H,gauge,onlyB){
 H.modular++;
 if(onlyB&&Q!==33)return;
 H.energy++;
 const data=[];
 for(const a of P.eta){
  const z=C[0].g[a[0]]+C[1].g[a[1]]+C[2].g[a[2]]+C[3].g[a[3]]+C[4].g[a[4]]+C[5].g[a[5]]+C[6].g[a[6]];
  if(z!==36&&z!==53&&z!==70)return;
  data.push((z-36)/17);
 }
 CK(sum(data)===102,"total");
 let D=0;for(const x of data)if(x===2)D++;
 CK(Q===33+D,"variance");
 for(const s of F.concat(17)){
  let B=Array(17).fill(0);
  for(const x of F)for(const y of F) B[s===17?x:m(y-s*x)]+=data[17*x+y];
  const p=P.S.indexOf(s);CK(B.every((x,i)=>x===(p<0?6:C[p].g[i])),"row replay");
 }
 H.positive++;H.energyPeak[D]=(H.energyPeak[D]??0)+1;
 H.witness.push({gauge,D,grid:data.join(""),c:C.map(q=>q.c),Peaks:C.map(q=>Math.max(...q.g))});
}
function cubic(P,cat,H) {
 const S=P.S,W=P.W,quadEval=S.map(s=>mon(s,2));
 for(const c of F)for(const b of F)for(const a of F){
  if((a||b||c)!==1)continue; // first nonzero coefficient in order a,b,c
  const A=S.map(s=>m(a+b*s+c*s*s));if(A.some(t=>!t))continue;
  H.outer++;
  for(const d of F)for(const e of F){
   const B=S.map(s=>m((s-S[0])*(s-S[1])*(d+e*s)));
   const tab=S.map((s,i)=>{
    const sh=m(B[i]*iv[m(3*A[i])]);
    return cat.R[m(W[i]*A[i])].map(z=>{
     const aa=z.c[3],bb=z.c[1],cc=z.c[0];
     return {...z,g:F.map(t=>z.g[m(t+sh)]),d:m(bb+3*aa*sh*sh),e:m(cc+bb*sh+aa*sh**3)};
    });
   });
   const Z=tab.map(h=>arr(17,k=>h.filter(p=>p.d===k)));
   H.prefix++;H.local+=128;
   const C=[],K=iv[m(S[5]-S[6])];
   function visit(i,u,v,w,q){
    if(i===5){
     const ek=m(K*(-v+S[6]*u)),fk=m(-u-ek);
     for(const x of Z[5][ek])for(const y of Z[6][fk])if(m(w+x.e+y.e)===2)
      trygrid(P,[...C,x,y],q+x.q+y.q,H,[a,b,c,d,e],false);
     return;
    }
    for(const x of tab[i]){C.push(x);visit(i+1,m(u+x.d),m(v+S[i]*x.d),m(w+x.e),q+x.q);C.pop();}
   }
   visit(0,0,0,0,0);
  }
 }
}

function makeBucket(choices,W){
 const bucket=arr(17,()=>null);
 const invW=iv[W];
 for(const z of choices){
  const t=m(z.c2*invW);
  if(!bucket[t])bucket[t]={t,list:[],by:arr(17,()=>[]),q:100};
  const B=bucket[t];B.list.push(z);B.by[z.d].push(z);B.q=Math.min(B.q,z.q);
 }
 const options=bucket.filter(Boolean).sort((a,b)=>a.q-b.q);
 return {bucket,options,q:options[0]?.q??100};
}
function branch(P,H,B,opt,gauge,order){
 const S=P.S;
 const C=Array(7),ix=order.slice(0,5),j=order[5],k=order[6],K=iv[m(S[j]-S[k])];
 const list=ix.map(i=>B[i].list),r=opt?ix.map(i=>B[i].q):null;
 const tail=opt?Array.from({length:6},(_,i)=>sum(r.slice(i))+B[j].q+B[k].q):null;
 function go(i,u,v,w,q){
  if(opt&&q+tail[i]>33)return;
  if(i===5){
   const a=m(K*(-v+S[k]*u)),b=m(-u-a),t=B[j].by[a],r=B[k].by[b];
   for(const x of t)for(const y of r){
    if(m(w+x.e+y.e)!==2)continue;
    C[j]=x;C[k]=y;trygrid(P,C,q+x.q+y.q,H,gauge,opt);
   }
   return;
  }
  for(const x of list[i]){C[ix[i]]=x;go(i+1,u+x.d,v+S[ix[i]]*x.d,w+x.e,q+x.q);}
 }
 go(0,0,0,0,0);
}
function quadPrep(P){
 // For each pivot order (the set of first four), cache four evaluation functions at last labels.
 const S=P.S,cache=new Map();
 return function(order){
  const order4=order.slice(0,4),key=order.join();
  if(cache.has(key))return cache.get(key);
  const cv=order.slice(4).map(i=>interpolation(order4.map(j=>S[j]),S[i]));
  const data=arr(4,j=>F.map(t=>cv.map(c=>m(c[j]*t))));
  cache.set(key,data);return data;
 };
}
function quads(P,H,slots,onlyB,prep,gauge) {
 let cos=0;for(let i=0;i<7;i++)cos+=slots[i].q;
 if(cos>700||slots.some(a=>a.q===100)||(onlyB&&cos>33))return;
 H.prefix++;
 // Pick most restrictive four. For Boolean trimming the size estimate uses all other minima.
 const budget=onlyB?33:10000;
 const A=slots.map(s=>s.options.filter(q=>q.q+cos-s.q<=budget));
 const order=[0,1,2,3,4,5,6].sort((a,b)=>A[a].length-A[b].length);
 const [j0,j1,j2,j3,j4,j5,j6]=order,L=prep(order);
 const u=slots[j4].bucket,v=slots[j5].bucket,w=slots[j6].bucket;
 const R=A[j0],T=A[j1],X=A[j2],Y=A[j3],sel=Array(7);
 const rem=slots[j4].q+slots[j5].q+slots[j6].q;
 const localMin=rem+slots[j3].q;
 const stageMin=localMin+slots[j2].q;
 for(const p of R){
  const [a,b,c]=L[0][p.t];sel[j0]=p;
  const q0=p.q;
  for(const q of T){
   const q1=q0+q.q;if(q1+stageMin>budget)break;
   const Lt=L[1][q.t],d=a+Lt[0],e=b+Lt[1],f=c+Lt[2];sel[j1]=q;
   for(const r of X){
    const q2=q1+r.q;if(q2+localMin>budget)break;
    const Lr=L[2][r.t],j=d+Lr[0],k=e+Lr[1],l=f+Lr[2];sel[j2]=r;
    for(const s of Y){
     const q3=q2+s.q;if(q3+rem>budget)break;
     const Ls=L[3][s.t],ll=u[(j+Ls[0])%17];if(!ll)continue;
     const mm=v[(k+Ls[1])%17];if(!mm)continue;
     const nn=w[(l+Ls[2])%17];if(!nn||q3+ll.q+mm.q+nn.q>budget)continue;
     sel[j3]=s;sel[j4]=ll;sel[j5]=mm;sel[j6]=nn;
     H.quadratic++;
     // Last two largest buckets are solved directly via sum and first moment.
     const ix=[0,1,2,3,4,5,6].sort((a,b)=>sel[a].list.length-sel[b].list.length);
     branch(P,H,sel,onlyB,gauge,ix);
    }
   }
  }
 }
}
function quintic(P,H,C,onlyB,indexStart=0,indexEnd=4913){
 const S=P.S,W=P.W,F3=quadPrep(P);
 const tab=S.map((s,i)=>F.map(t=>makeBucket(C.R[W[i]].filter(z=>z.c[3]===m(W[i]*t)).map(z=>({...z,c2:z.c[2],d:z.c[1],e:z.c[0]})),W[i])));
 for(let idx=indexStart;idx<indexEnd;idx++){
  const a=idx%17,b=Math.floor(idx/17)%17,c=Math.floor(idx/289);
  const q=S.map((s,i)=>tab[i][m(a+b*s+c*s*s)]);
  H.outer++;quads(P,H,q,onlyB,F3,[a,b,c]);
 }
}
function quartic(P,H,C,D,onlyB){
 const S=P.S,Ws=P.W,F3=quadPrep(P);
 for(const r of PGlobal)for(const lead of [1,3,9,10]){
  const A=S.map(s=>r===17?lead:m(lead*(s-r)));
  const ss=S.filter((s,i)=>A[i]).slice(0,2);
  const bcache=arr(7,()=>arr(17,()=>null));
  for(const c of F){
   const B=S.map(s=>m(c*(s-ss[0])*(s-ss[1])));
   if(B.some((b,i)=>!b&&!A[i]))continue;
   H.outer++;
   const tab=S.map((s,i)=>{
    if(bcache[i][B[i]])return bcache[i][B[i]];
    const z=A[i],W0=Ws[i],a=m(z*W0);
    let candidates;
    if(z){
     const h=m(B[i]*iv[m(4*z)]);
     candidates=C.R[a].map(p=>{
      const b=p.c[2],c=p.c[1],d=p.c[0];
      return {...p,g:F.map(t=>p.g[m(t+h)]),c2:m(b+6*a*h*h),d:m(c+2*b*h+4*a*h**3),e:m(d+c*h+b*h*h+a*h**4)};
     });
    }else{
     const A=m(B[i]*W0),inv3=iv[m(3*A)];
     candidates=D.R[A].flatMap(p=>F.map(t=>{
      const h=m(t*inv3),b=p.c[1],c=p.c[0];
      return {...p,g:F.map(x=>p.g[m(x+h)]),c2:t,d:m(b+3*A*h*h),e:m(c+b*h+A*h**3)};
     }));
    }
    const E=makeBucket(candidates,W0);
    bcache[i][B[i]]=E;return E;
   });
   quads(P,H,tab,onlyB,F3,[r,lead,c]);
  }
 }
}
const PGlobal=F.concat(17);

function quinticFast(P,H,C,indexStart=0,indexEnd=4913) {
 const S=P.S,Ws=P.W,X=iv[m(S[5]-S[6])];
 const cv=S.slice(4).map(s=>interpolation(S.slice(0,4),s));
 const L=arr(4,i=>F.map(t=>cv.map(r=>m(t*r[i]))));
 const tab=S.map((s,i)=>F.map(t=>{
  const idx=m(Ws[i]*t),B=Array(17).fill(null),opt=[];
  for(const p of C.R[Ws[i]])if(p.c[3]===idx){
   const y=m(iv[Ws[i]]*p.c[2]),d=p.c[1],e=p.c[0];
   if(!B[y]){B[y]={t:y,m:0,list:[],by:arr(17,()=>[])};opt.push(B[y]);}
   const r={...p,d,e,a:m(X*(S[6]-s)*d),b:m(X*(s-S[5])*d)};
   B[y].m|=1<<d;B[y].list.push(r);B[y].by[d].push(r);
  }
  return {B,opt};
 }));
 for(let idx=indexStart;idx<indexEnd;idx++){
  const a=idx%17,b=Math.floor(idx/17)%17,c=Math.floor(idx/289);
  const T=S.map((s,i)=>tab[i][m(a+b*s+c*s*s)]);
  H.outer++;H.prefix++;
  const U0=T[0].opt,U1=T[1].opt,U2=T[2].opt,U3=T[3].opt,b4=T[4].B,b5=T[5].B,b6=T[6].B;
  for(const a0 of U0){
   const L0=L[0][a0.t];
   for(const a1 of U1){
    const L1=L[1][a1.t],x=L0[0]+L1[0],y=L0[1]+L1[1],z=L0[2]+L1[2];
    for(const a2 of U2){
     const L2=L[2][a2.t],x2=x+L2[0],y2=y+L2[1],z2=z+L2[2];
     for(const a3 of U3){
      const L3=L[3][a3.t],a4=b4[(x2+L3[0])%17];if(!a4)continue;
      const a5=b5[(y2+L3[1])%17];if(!a5)continue;
      const a6=b6[(z2+L3[2])%17];if(!a6)continue;
      H.quadratic++;
      for(const p0 of a0.list)for(const p1 of a1.list){
       const c01=p0.a+p1.a,d01=p0.b+p1.b,e01=p0.e+p1.e;
       for(const p2 of a2.list){
        const c02=c01+p2.a,d02=d01+p2.b,e02=e01+p2.e;
        for(const p3 of a3.list){
         const c03=c02+p3.a,d03=d02+p3.b,e03=e02+p3.e;
         for(const p4 of a4.list){
          const d5=(c03+p4.a)%17;if(!(a5.m&(1<<d5)))continue;
          const d6=(d03+p4.b)%17;if(!(a6.m&(1<<d6)))continue;
          const con=e03+p4.e;
          for(const p5 of a5.by[d5])for(const p6 of a6.by[d6]){
           if((con+p5.e+p6.e)%17!==2)continue;
           trygrid(P,[p0,p1,p2,p3,p4,p5,p6],p0.q+p1.q+p2.q+p3.q+p4.q+p5.q+p6.q,H,[a,b,c],false);
          }
         }
        }
       }
      }
     }
    }
   }
  }
 }
}

const mode=process.argv[2]??"boolean",O=pgl();
const stage=(name,C,D,onlyB,fn)=>O.map(({S,size})=>{const H=mkStat(),P=stabilize(S);fn(P,H,C,D,onlyB);return {S,size,...H};});
let out;
if(mode==="boolean"){
 const C=profs(5),D=profs(3),E=profs(4);
 out={centered:[D.ct,E.ct,C.ct],floors:[D.least,E.least,C.least],
  cubicEnergyExceptionalFloors:7*D.least,
  quartic:stage("q4",E,D,true,(P,H,C,D,x)=>quartic(P,H,C,D,x)),
  quintic:stage("q5",C,null,true,(P,H,C,D,x)=>quintic(P,H,C,x))};
 CK(out.centered.join()==="32,368,6304"&&out.floors.join()==="7,4,3","local profile catalog");
 CK(out.quartic.every(x=>!x.positive)&&sum(out.quintic.map(x=>x.positive))===2,"Boolean atlas");
}else if(mode==="cubic"){
 const D=profs(3);
 out=stage("q3",D,null,false,(P,H,C)=>cubic(P,C,H));
 CK(out.every(x=>!x.positive),"weighted cubic models");
}else if(mode==="quartic"){
 const D=profs(3),E=profs(4);
 out=stage("q4",E,D,false,(P,H,C,D)=>quartic(P,H,C,D,false));
}else if(mode==="quintic"){
 const j=Number(process.argv[3]??"0"),a=Number(process.argv[4]??"0"),b=Number(process.argv[5]??"4913");
 CK(Number.isInteger(j)&&j>=0&&j<10&&Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<=b&&b<=4913,"weighted quintic shard range");
 const H=mkStat(),{S,size}=O[j];quinticFast(stabilize(S),H,profs(5),a,b);
 out={j,S,size,a,b,...H};
}else throw Error("expected boolean, cubic, quartic, or quintic ORBIT START END");
console.log(JSON.stringify(out,null,2));
