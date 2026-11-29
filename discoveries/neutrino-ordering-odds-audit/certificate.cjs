
'use strict';
const SCALE=10n**12n, MASS2=SCALE*SCALE/10n**7n;
const no=[753n,25290n],io31=[25150n,25903n],io32=[24087n,24840n];
function sqrtFloor(v){
  if(v<2n)return v;
  let q=1n<<BigInt(Math.ceil(v.toString(2).length/2));
  for(;;){let g=(q+v/q)>>1n;if(g>=q)return q;q=g;}
}
const sqrtPair=(m,c,up)=>sqrtFloor(m*m+c*MASS2)+(up?1n:0n);
const ceilDiv=(n,d)=>(n+d-1n)/d;
function bound(mu_meV,sigma_meV,hi1000,out=[no,io31],stepIn100k=1n){
 const [a,b]=out, twoMu=2n*BigInt(mu_meV)*SCALE/1000n,sigma=BigInt(sigma_meV)*SCALE/1000n;
 const den=2n*sigma*sigma;
 let max=0n,at=0n;const H=BigInt(hi1000)*SCALE/1000n,inc=stepIn100k*SCALE/100000n;
 for(let l=0n;l<H;l+=inc){
  const u=l+inc<H?l+inc:H;
  let d=0n,h=2n*u-twoMu;
  for(let i=0;i<2;i++){
    const diff=(b[i]-a[i])*MASS2;
    if(diff>=0n)d+=ceilDiv(diff,sqrtPair(l,a[i],false)+sqrtPair(l,b[i],false));
    else d+=diff/(sqrtPair(u,a[i],true)+sqrtPair(u,b[i],true)); // signed BigInt division rounds up here
    h+=sqrtPair(u,a[i],true)+sqrtPair(u,b[i],true);
  }
  if(d>0n&&h>0n&&d*h>max){max=d*h;at=l;}
 }
 return {num:max.toString(),den:den.toString(),log_upper:Number(max)/Number(den),ratio_upper:Math.exp(Number(max)/Number(den)),anchor:Number(at)/Number(SCALE)};
}
const results={
 eq4:bound(-36,43,497),eq5:bound(32,51,497),
 eq4_io32:bound(-36,43,497,[no,io32]),eq5_io32:bound(32,51,497,[no,io32]),
 chebat_evolving:bound(24,78,497),chebat_evolving_sn:bound(-7,68,497)
};

function logIsBelow(x, thousandths){
 if(BigInt(x.num)*1000n>=BigInt(thousandths)*BigInt(x.den))throw Error('certificate failed');
}
logIsBelow(results.eq4,2710); logIsBelow(results.eq5,1412);
logIsBelow(results.eq4_io32,2547); logIsBelow(results.eq5_io32,1292);
logIsBelow(results.chebat_evolving,607);logIsBelow(results.chebat_evolving_sn,846);

console.log(JSON.stringify(results,null,2));
