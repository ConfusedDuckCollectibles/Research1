const p=101, q=x=>((x%p)+p)%p, ns=p*p*p;
const chi=Int8Array.from({length:p},(_,i)=>i?-1:0);
for(let i=1;i<p;i++)chi[i*i%p]=1;
const red=new Uint8Array(ns);
for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let x=0;x<p;x++)
 red[(a*p+b)*p+q(-((x+a)*x+b)*x)]=1;
let hits=[], N=0, hold=Int8Array.from(chi,(_,x)=>chi[(x*x*x+x+1)%p]);
for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
 if(red[(a*p+b)*p+c] || (a==0&&b==1&&c==1))continue;
 N++;let s=1;
 for(let x=0;x<p;x++)s+=hold[x]*chi[(((x+a)*x+b)*x+c)%p];
 if(Math.abs(s)==38)hits.push([a,b,c,s]);
}
const expected=[[3,5,33,38],[6,18,88,38],[25,45,66,38],[36,56,47,38],[37,53,32,-38],[41,71,60,-38],[41,98,44,38],[49,35,59,-38],[95,54,86,38]];
if(N!==343399||JSON.stringify(hits)!==JSON.stringify(expected))throw Error("genus two");
const roots=Array.from({length:p},(_,v)=>Array.from({length:p},(_,z)=>z).filter(z=>z*z%p==v).length);
let best=0;
for(let a=1;a<p;a++)for(let b=0;b<p;b++){
 if(a==1&&b==0)continue;
 let n=roots[a**3%p];
 for(let x=0;x<p;x++){
  let t=(a*x+b)%p;
  n+=roots[(x*x*x+x+35)%p]*roots[(t*t*t+t+35)%p];
 }
 best=Math.max(n,best);
}
if(best!==174)throw Error("V4 fiber count");
console.log({N,hits,best});
