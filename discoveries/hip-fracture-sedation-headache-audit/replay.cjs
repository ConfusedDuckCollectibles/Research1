"use strict";
const erf=x=>{
 const sign=Math.sign(x); x=Math.abs(x);
 const t=1/(1+0.3275911*x);
 return sign*(1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-0.284496736)*t+0.254829592)*t*Math.exp(-x*x));
};
const lc=(n,k)=>{if(k<0||k>n)return -Infinity;k=Math.min(k,n-k);let o=0;for(let i=1;i<=k;i++)o+=Math.log((n-i+1)/i);return o;};
const contrast=(a,n,b,m)=>{
 const E=a+b, N=n+m, pooled=E/N;
 const x=(a/n-b/m)/Math.sqrt(pooled*(1-pooled)*(1/n+1/m)); 
 const w=(a*m-b*n), pearson=N*w*w/(n*m*E*(N-E));
 if(Math.abs(x*x-pearson)>1e-10)throw Error("Pearson mismatch");
 const logp=k=>lc(n,k)+lc(m,E-k)-lc(N,E), observed=logp(a);
 let fisher=0;for(let k=Math.max(0,E-m);k<=Math.min(E,n);k++){const p=logp(k);if(p<=observed+1e-11)fisher+=Math.exp(p);}
 const se=Math.sqrt(a/n*(1-a/n)/n+b/m*(1-b/m)/m);
 return{n:[n,m],events:[a,b],rd:a/n-b/m,ci:[a/n-b/m-1.96*se,a/n-b/m+1.96*se],rr:(a/n)/(b/m),
  pPearson:1-erf(Math.sqrt(pearson/2)),pFisher:fisher};
};

const choose=(n,k)=>{if(k<0||k>n)return 0n;let c=1n;k=Math.min(k,n-k);
 for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c;};
const exact=(a,n,b,m)=>{
 const k=a+b, raw=x=>choose(n,x)*choose(m,k-x), h=raw(a);
 let w=0n,total=0n;for(let x=0;x<=k;x++){const q=raw(x);total+=q;if(q<=h)w+=q;}
 if(total!==choose(n+m,k))throw Error("fixed margins failed");
 return Number(w)/Number(total);
};
const result={headache:contrast(7,422,14,412),primaryDelirium:contrast(17,422,32,412)};
for(const row of Object.values(result)){
 const p=exact(row.events[0],row.n[0],row.events[1],row.n[1]);
 if(Math.abs(row.pFisher-p)>1e-10)throw Error("exact mismatch");
 row.pFisherCrossCheck=p;
}
console.log(JSON.stringify(result,null,2));
