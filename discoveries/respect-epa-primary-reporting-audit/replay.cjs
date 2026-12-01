const assert=require("node:assert/strict");
function choose(n,k){
 if(k<0 || k>n)return 0n;
 k=Math.min(k,n-k);let z=1n;
 for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);
 return z;
}
function fisher(a,b,n,m){
 const t=a+b,l=Math.max(0,t-m),h=Math.min(t,n),obs=choose(n,a)*choose(m,b);
 let w=choose(n,l)*choose(m,t-l),selected=0n,total=0n;
 for(let k=l;k<=h;k++){
   total+=w;if(w<=obs)selected+=w;
   if(k<h)w=w*BigInt(n-k)*BigInt(t-k)/(BigInt(k+1)*BigInt(m-t+k+1));
 }
 assert(total===choose(n+m,t));
 return Number(selected*10n**17n/total)*1e-17;
}
const a=112,b=155,n=1225,m=1235;
const ps=Array.from({length:50},(_,j)=>fisher(a+j,b,n,m));
const j=ps.findIndex(p=>p>=.05);
assert(ps[0]<.01 && j>0&&j<49);
// Cross-check the recurrence using fresh log-factorial evaluation for every table.
const lf=[0];
for(let k=1;k<=n+m;k++)lf[k]=lf[k-1]+Math.log(k);
const logC=(N,k)=>lf[N]-lf[k]-lf[N-k];
function byLogs(a,b){
 const t=a+b;
 const obs=logC(n,a)+logC(m,b),norm=logC(n+m,t);
 let sum=0;
 for(let k=Math.max(0,t-m);k<=Math.min(t,n);k++){
   const h=logC(n,k)+logC(m,t-k);
   if(h<=obs+1e-8)sum+=Math.exp(h-norm);
 }
 return sum;
}
ps.forEach((p,i)=>assert(Math.abs(p-byLogs(a+i,b))<1e-9));
assert(j===11);
console.log(JSON.stringify({counts:[a,b,n,m],binary:{p:ps[0],fragility:j,before:ps[j-1],after:ps[j],p49:ps[49],riskRatio:(a/n)/(b/m),oddsRatio:a*(m-b)/(b*(n-a))}},null,2));
