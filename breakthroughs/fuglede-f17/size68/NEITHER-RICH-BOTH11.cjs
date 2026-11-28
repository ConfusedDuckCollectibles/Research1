"use strict";
const models=[{"i":14,"g":131391,"T":[0,4,8,9,10,11,14,16],"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"g":132399,"T":[0,1,3,4,8,11,13,16],"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}];
const cases=[{"i":0,"p":[33,47,58,81,91,137,169,215,225,248,259],"sz":4},{"i":0,"p":[33,47,58,81,91,137,169,215,248,259,273],"sz":4},{"i":0,"p":[33,47,58,81,91,137,169,215,225,248,273],"sz":4},{"i":1,"p":[8,28,77,97,117,166,186,189,209,257,277],"sz":8}];

const F=[...Array(17).keys()],N=F.slice(1),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(t=>x*t%17===1)??0);
const un=i=>[Math.floor(i/17),i%17],key=(x,y)=>17*x+y;
const PW=F.map(x=>F.map(k=>{let v=1;while(k--)v=v*x%17;return v;}));
const E=[];for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)E.push([a,b]);
const dim=E.length;if(dim!==45)throw Error("dimensions");
const sites=F.flatMap(x=>F.map(y=>Uint8Array.from(E,([a,b])=>PW[x][a]*PW[y][b]%17)));
const mt=new Uint8Array(17*17*17);
for(let c=0;c<17;c++)for(let b=0;b<17;b++)for(let a=0;a<17;a++)mt[289*c+17*b+a]=(a+272-c*b)%17;
function patch({i,p,sz},order=[0,6,12,18,24,30,36,42,48,54],limit=400000){
 const P=p.map(un),R=models[i].Q.filter(t=>!p.includes(t)).map(un);
 const V=R.map(([x,y])=>N.map(h=>P.map(([a,b])=>key(m((x-a)*iv[h]),m((y-b)*iv[h])))));
 const q=order.map(j=>V[j]),st=order.map(j=>({n:0,nonzero:0,ranklo:45,rankhi:0})),path=[];
 let visits=0,cut=false,good=null;
 function add(old,B){
  const rows=old.rows.slice();let rank=old.rank;
  for(const k of B){
   const r=sites[k].slice();
   for(let i=0;i<dim;i++)if(r[i]){
    const z=r[i],old=rows[i];
    if(old){const w=289*z;for(let j=i+1;j<dim;j++)r[j]=mt[w+17*old[j]+r[j]];}
    else{
     const s=iv[z];r[i]=1;
     for(let j=i+1;j<dim;j++)r[j]=r[j]*s%17;
     rows[i]=r;rank++;if(rank===dim)return null;break;
    }
   }
  }
  return {rows,rank};
 }
 function go(k,S){
  if(k===q.length){good=path.slice();return;}
  for(let j=0;j<(k?16:1)&&!cut&&!good;j++){
   if(visits===limit){cut=true;return;}
   visits++;st[k].n++;
   const T=add(S,q[k][j]);if(!T)continue;
   st[k].nonzero++;st[k].ranklo=Math.min(st[k].ranklo,T.rank);st[k].rankhi=Math.max(st[k].rankhi,T.rank);
   path.push(j+1);go(k+1,T);path.pop();
  }
 }
 go(0,{rows:Array(dim),rank:0});
 return {i,p,sz,anchors:order.map(i=>R[i]),N:dim,visits,cut,good,st,R};
}

function special(case0,order,limit=500000){
 const P=case0.p.map(un),R=models[case0.i].Q.filter(t=>!case0.p.includes(t)).map(un),q=order.map(j=>R[j]);
 const s=R.length;
 const V=R.map(([x,y])=>N.map(h=>P.map(([a,b])=>key(m((x-a)*iv[h]),m((y-b)*iv[h])))));
 const ro=R.map(([x,y])=>R.map(([a,b])=>F.map(k=>k?key(m((x-a)*iv[k]),m((y-b)*iv[k])):-1)));
 const st=order.map(j=>({n:0,low:0,rank44:0,rank45:0,maxRank:0,minRank:45})),memo=new Set();
 const F0=Array.from({length:45},(_,i)=>i);
 let visits=0,cut=false,good=null,domainsFail=0,arcFail=0,g7=null;
 const hb=mask=>31-Math.clz32(mask&-mask);

 function allKernel(rows){
  const free=F0.filter(i=>!rows[i]);if(free.length>3||!free.length)throw Error("kernel dimension");
  const f=new Uint8Array(45);
  function emit(){
   for(let i=44;i>=0;i--)if(rows[i]){
    const r=rows[i];let t=0;for(let j=i+1;j<45;j++)t+=f[j]*r[j];f[i]=m(-t);
   }
   formTest(f);
  }
  for(let k=0;k<free.length&&!good&&!cut;k++){
   f.fill(0);f[free[k]]=1;
   function go(j){if(good||cut)return;if(j===free.length){emit();return;}
    for(const t of F){f[free[j]]=t;go(j+1);if(good||cut)break;}
   }
   go(k+1);
  }
 }
 function formTest(coeff){
  const k=coeff.join(",");if(memo.has(k))return;
  memo.add(k);
  const arr=sites.map(A=>A.reduce((s,c,j)=>s+c*coeff[j],0)%17);
  const D=V.map(z=>z.reduce((s,q,j)=>q.every(p=>!arr[p])?s|1<<j:s,0));
  D[order[0]]&=1;
  if(D.some(t=>!t)){domainsFail++;return;}
  const S=R.map((_,i)=>R.map((_,j)=>N.map(a=>N.reduce((u,b,q)=>a===b||!arr[ro[i][j][m(a-b)]]?u|1<<q:u,0))));
  function prop(D){
   let changed=true;
   while(changed){
    changed=false;
    for(let i=0;i<s;i++){
     let a=D[i],b=a;
     for(;a;a&=a-1){const h=hb(a);
      for(let j=0;j<s;j++)if(j!==i&&!(S[i][j][h]&D[j])){b&=~(1<<h);break;}
     }
     if(!b)return false;
     if(b!==D[i]){D[i]=b;changed=true;}
    }
   }
   return true;
  }
  if(!prop(D)){arcFail++;return;}
  good={coeff:Array.from(coeff),D};

 }
 function add(old,B){
  const rows=old.rows.slice();let rank=old.rank;
  for(const k of B){
   const r=sites[k].slice();
   for(let i=0;i<dim;i++)if(r[i]){
    const z=r[i],old=rows[i];
    if(old){
     const w=289*z;for(let j=i+1;j<dim;j++)r[j]=mt[w+17*old[j]+r[j]];
    }else{
     const s=iv[z];r[i]=1;for(let j=i+1;j<dim;j++)r[j]=r[j]*s%17;
     rows[i]=r;rank++;if(rank===dim)return {rank};break;
    }
   }
  }
  return {rows,rank};
 }
 function walk(k,S){
  if(k>=order.length){if(S.rank>=42)allKernel(S.rows);else g7=S.rank;return;}
  for(let j=0;j<(k===0?1:16)&&!good&&!cut&&g7===null;j++){
   if(visits===limit){cut=true;return;}
   visits++;st[k].n++;
   const q=add(S,V[order[k]][j]);st[k].minRank=Math.min(st[k].minRank,q.rank);st[k].maxRank=Math.max(st[k].maxRank,q.rank);
   if(q.rank===45){st[k].rank45++;continue;}
   if(q.rank===44){st[k].rank44++;allKernel(q.rows);}
   else{st[k].low++;walk(k+1,q);}
  }
 }
 walk(0,{rows:Array(45),rank:0});
 return {i:case0.i,sz:case0.sz,order,visits,st,forms:memo.size,domainsFail,arcFail,good,cut,g7};
}
function linearBasis(R){
 const F=[...Array(17).keys()],mod=x=>(x%17+17)%17,inv=F.map(x=>F.find(y=>mod(x*y)===1)??0);
 const pow=(x,n)=>{let s=1;while(n--)s=mod(s*x);return s};
 const A=[];for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)A.push(R.map(([x,y])=>mod(pow(x,a)*pow(y,b))));
 const piv=[];for(let j=0;j<R.length;j++){
  const k=A.findIndex((a,i)=>i>=piv.length&&a[j]!==0);if(k<0)continue;
  const i=piv.length;piv.push(j);[A[i],A[k]]=[A[k],A[i]];
  const u=inv[A[i][j]];A[i]=A[i].map(x=>mod(x*u));
  for(let k=0;k<A.length;k++)if(k!==i){const q=A[k][j];A[k]=A[k].map((x,l)=>mod(x-q*A[i][l]));}
 }
 const free=R.map((_,j)=>j).filter(j=>!piv.includes(j));
 const H=free.map(j=>R.map((_,i)=>i===j?1:piv.includes(i)?mod(-A[piv.indexOf(i)][j]):0));
 return {rank:piv.length,free,H};
}
function mac(R,H,ds=[3,4]){
 const F=[...Array(17).keys()],p=17,m=x=>(x%p+p)%p,inv=F.map(x=>F.find(y=>m(x*y)===1)??0),n=H.length;
 const pw=(t,k)=>{let v=1;while(k--)v=m(v*t);return v},xy=d=>{let a=[];for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++)a.push([i,j]);return a};
 const radix=8,coord=H.map((_,i)=>radix**i), all=[[0]];
 for(let d=1;d<=Math.max(...ds);d++){let a=new Set();for(let u of all[d-1])for(let k of coord)a.add(u+k);all.push([...a].sort((a,b)=>a-b))}
 const polys=all.map((d,i)=>i<2?null:R.map((_,u)=>{
  let t=new Map([[0,1]]);for(let a=0;a<i;a++){
   let s=new Map();for(let [c,v] of t)for(let k=0;k<n;k++)s.set(c+coord[k],m((s.get(c+coord[k])??0)+v*H[k][u]));t=s;
  }
  return d.map(c=>t.get(c)??0);
 }));
 const Q=all.map((d,i)=>i<2?null:xy(9-i).map(([a,b])=>{
  let z=new Uint16Array(d.length);for(let u=0;u<R.length;u++){let c=m(pw(R[u][0],a)*pw(R[u][1],b));for(let j=0;j<d.length;j++)z[j]+=c*polys[i][u][j]}
  return z.map(m);
 }));
 const out=[];
 for(let d of ds){
  const K=new Map(all[d].map((x,i)=>[x,i])),N=all[d].length,B=Array(N);let count=0,rank=0;
  function add(a,rep){
   for(let j=0;j<N;j++){
    let c=a[j];if(!c)continue;
    if(B[j]){
     let b=B[j];for(let k=j+1;k<N;k++)a[k]=m(a[k]-c*b[k]);a[j]=0;
    }else{if(rep)return false;let u=inv[c];for(let k=j+1;k<N;k++)a[k]=m(a[k]*u);a[j]=1;B[j]=a;rank++;return true;}
   }return true;
  }
  for(let i=2;i<=d;i++){
   for(let t of all[d-i]){
    const idx=all[i].map(t0=>K.get(t+t0));for(let q of Q[i]){
     let a=new Uint8Array(N);idx.forEach((s,j)=>a[s]=q[j]);count++;add(a,false);
    }
   }
  }
  let force=[];for(let u=0;u<R.length;u++){let ok=add(Uint8Array.from(polys[d][u]),true);if(ok)force.push(u)}
  out.push({d,N,count,rank,force});
 }
 return out;
}


if(cases.length!==4||JSON.stringify(cases.map(c=>c.sz))!=="[4,4,4,8]")throw Error("fixture classes");
for(const c of cases){
 const M=models[c.i],set=new Set(M.Q);
 if(c.p.length!==11||!c.p.every(t=>set.has(t)))throw Error("actual zero mask");
}
for(const {Q} of models)for(let a=0;a<=9;a++)for(let b=0;a+b<=9;b++)
 if(Q.reduce((s,t)=>{const [x,y]=un(t);return s+PW[x][a]*PW[y][b];},0)%17)throw Error("horizontal moment degree9");
const short=cases.slice(0,3).map(c=>{
 const {R,...r}=patch(c,[0,6,12,18,24,30],100000);
 if(r.cut||r.good||r.st.at(-1).nonzero)throw Error("simple patch not closed");
 return r;
});
const long=special(cases[3],[0,6,12,18,24,30,36,42,48,54,1,7,13,19,25,31,37,43,49,55],100000);
if(long.cut||long.good||long.g7!==null||long.forms!==long.domainsFail+long.arcFail)throw Error("signed patch not closed");
const linearAndMac=cases.map(c=>{
 const R=models[c.i].Q.filter(t=>!c.p.includes(t)).map(un),lin=linearBasis(R),a=mac(R,lin.H,[2,3]);
 if(lin.rank!==45||lin.free.length!==12||a[1].force.length!==R.length)throw Error("height Macaulay");
 return {i:c.i,p:c.p,rank:lin.rank,free:lin.free,mac:a};
});
console.log(JSON.stringify({short,long,linearAndMac}));
