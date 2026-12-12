// Different generator: enumerate cell overlap and use scaled-integer count thresholds.
const choose=(n,k)=>{if(k<0||k>n)return 0n;let c=1n;k=Math.min(k,n-k);for(let j=0;j<k;j++)c=c*BigInt(n-j)/BigInt(j+1);return c};
function cases(N,end){
 const a=[];
 for(let n=1;n<=N;n++) for(let k=0;k<=n;k++) for(let m=0;m<=n;m++){
  if(Math.abs(200*k-100*n)>n || Math.abs(200*m-2*end*n)>n)continue;
  for(let cross=Math.max(0,k+m-n);cross<=Math.min(k,m);cross++)a.push([n,m-cross,k-cross]);
 }
 return a;
}
let min=1,max=0,num=0,arg;
for(const [n,g,l] of cases(25,75))for(const [m,h,k] of cases(24,59)){
 num++;const p=g+h,q=l+k,t=n+m-p-q,T=n+m,threshold=Math.abs(m*(g-l)-n*(h-k));
 let v=0n;
 for(let i=0;i<=p;i++)for(let j=0;j<=q;j++){
  if(Math.abs(T*(i-j)-n*(p-q))>=threshold)v+=choose(p,i)*choose(q,j)*choose(t,n-i-j);
 }
 const den=choose(T,n),r=Number(v)/Number(den);
 if(r<min){min=r;arg=[[n,g,l],[m,h,k],String(v),String(den)];}
 max=Math.max(max,r);
}
if(num!==270||Math.abs(min-.22886770447746058)>1e-14||Math.abs(max-.8289744016880448)>1e-14)throw Error('verification failed');
console.log(JSON.stringify({num,min,max,arg}));
