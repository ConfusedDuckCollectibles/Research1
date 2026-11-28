const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>x?F.find(y=>x*y%17===1):0);
const pop=new Uint8Array(1<<18);for(let i=1;i<1<<18;i++)pop[i]=pop[i>>1]+(i&1);
const bit=x=>1<<x, mask=A=>A.reduce((s,x)=>s|bit(x),0), V=a=>P.filter(x=>a&bit(x));
function req(x,s){if(!x)throw Error(s);}
function orbits(k){
 const G=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:3*x%17),P.map(x=>x===17?0:x===0?17:iv[x])];
 const out=[],known=new Uint8Array(1<<18);
 for(let r=0;r<1<<18;r++)if(!known[r]&&pop[r]===k){
  const S=[r];known[r]=1;
  for(let i=0;i<S.length;i++)for(const g of G){
   const q=mask(V(S[i]).map(x=>g[x]));if(!known[q]){known[q]=1;S.push(q);}
  }
  const rep=Math.min(...S.filter(x=>x<1<<17));out.push({T:V(rep),size:S.length});
 }
 return out;
}
function local(d,a=null,cap=17){
 const out=[];let min=10000,seen=0;
 const A=a===null?(d===1?[1]:d===2?[1,3]:[1]):[a];
 for(const c of A){
  let P=[c,0];
  function go(j){
   if(j<d){for(const v of F){P[j+1]=v;go(j+1);}return;}
   seen++;const L=F.map(t=>m(P.reduce((s,a)=>s*t+a,0))),mass=L.reduce((s,u)=>s+u,0);
   min=Math.min(min,mass);
   const D=(68-mass)/17, Z=mask(F.filter(t=>L[t]===0));
   if(mass>68||!Number.isInteger(D)||D>pop[Z]||L.some(x=>x>cap))return;
   for(let b=Z;;b=(b-1)&Z){
    if(pop[b]===D&&(!b||cap===17)){
     const Q=L.map((u,t)=>u+17*Number(Boolean(b&bit(t))));
     out.push({P:P.slice(),b,Q,max:Math.max(...Q),q:Q.reduce((s,x)=>s+(x-4)**2,0)});
    }
    if(!b)break;
   }
  }
  go(1);
 }
 return {seen,min,out};
}
const small=[1,2,3].map(d=>{const {out,...s}=local(d);req(!out.length,"low degrees");return {...s,d};});
const caps=F.map(a=>a?local(4,a).out:[]);
const out=[];let num=0;
for(const {T,size} of orbits(6))for(const lam of [1,3,9,10]){
 const W=T.map(s=>iv[T.reduce((z,t)=>s===t?z:m(z*(s-t)),1)]), A=W.map(w=>m(w*lam));
 const V=A.map(a=>caps[a]);
 const X=F.flatMap(x=>F.map(y=>T.map(t=>m(y-t*x))));
 let n=0,c=0,lin=0,constant=0,radon=0,good=[];
 const Q=[];
 function dfs(i){
  if(i===6){
   n++;
   if([0,1,2].some(k=>m(Q.reduce((s,r,i)=>s+r.P[2]*T[i]**k,0))))return;c++;
   if([0,1].some(k=>m(Q.reduce((s,r,i)=>s+r.P[3]*T[i]**k,0))))return;lin++;
   if(m(Q.reduce((s,r)=>s+r.P[4],0)-20))return;constant++;
   const g=[];
   for(const a of X){const L=a.reduce((s,u,i)=>s+Q[i].Q[u],0);
    if(L<20||L>88||(L-20)%17)return;
    g.push((L-20)/17);
   }
   req(g.reduce((s,z)=>s+z,0)===68,"mass");
   for(const s of P){
    const G=Array(17).fill(0);for(let x=0;x<17;x++)for(let y=0;y<17;y++)G[s===17?x:m(y-s*x)]+=g[17*x+y];
    const pos=T.indexOf(s);req(G.every((v,j)=>v===(pos===-1?4:Q[pos].Q[j])),"reproject");
   }
   radon++;num++;good.push({g:g.join(""),P:Q.map(x=>x.P),B:Q.map(x=>x.b)});return;
  }
  for(const r of V[i]){Q[i]=r;dfs(i+1);}
 }
 dfs(0);
 out.push({T,size,lam,n,c,lin,constant,radon,good});
}

const total=out.reduce((s,x)=>s+x.size,0)/4;
req(out.length===40&&total===18564&&num===24,"orbit/model totals");
const positive=out.filter(row=>row.radon);
req(positive.length===1&&positive[0].T.join(",")==="0,3,4,5,6,9"&&positive[0].lam===9,"only one positive row");
for(const Q of positive[0].good){
 const atoms=Array.from(Q.g,Number),peaks=[],variances=[],marks=[];
 for(let i=0;i<Q.P.length;i++){
  const pp=Q.P[i], L=F.map(t=>m(pp.reduce((s,a)=>s*t+a,0))+17*Number(Boolean(Q.B[i]&bit(t))));
  peaks.push(Math.max(...L));variances.push(L.reduce((s,x)=>s+(x-4)**2,0));marks.push(L[0]);
 }
 req(atoms.filter(z=>z===3).length===1&&atoms[0]===3&&atoms.filter(z=>z===1).length===65&&atoms.filter(z=>z).length===66,"weight counts");
 req(peaks.sort((a,b)=>a-b).join(",")==="12,12,12,12,12,17","five capped and one full");
 req(variances.sort((a,b)=>a-b).join(",")==="136,136,136,136,136,306","variances");
 req(marks.sort((a,b)=>a-b).join(",")==="11,12,12,12,12,12","marked values");
}
console.log(JSON.stringify({small,counts:caps.map(x=>x.length),orbits:out.length/4,total,num,
  rows:out.filter(r=>r.c).map(({good,...r})=>r),positive:positive.map(x=>x.good.length)},null,2));
