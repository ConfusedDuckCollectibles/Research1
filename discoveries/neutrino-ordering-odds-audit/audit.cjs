'use strict';
const sol=7.53e-5;
const no=[sol,2.529e-3],ioLiteral31=[2.515e-3,2.515e-3+sol],ioLiteral32=[2.484e-3-sol,2.484e-3];
const profiles=[
 ["Jimenez-v1 Eq.4",-.036,.043],
 ["Jimenez-v1 Eq.5",.032,.051],
 ["Chebat Table 2 flat LCDM, same parabola",-.036,.043],
 ["Chebat Table 2 curved LCDM",-.044,.064],
 ["Chebat Table 2 w0waCDM",.024,.078],
 ["Chebat Table 2 w0waCDM plus DES-Y5",-.007,.068],
 ["Chebat Table 2 Planck PR4 without DESI",-.067,.130],
];
const LO=1e-13,HI=.497;
const M=(m,a)=>m+Math.sqrt(m*m+a[0])+Math.sqrt(m*m+a[1]);
const D=(m,a,b)=>(b[0]-a[0])/(Math.sqrt(m*m+b[0])+Math.sqrt(m*m+a[0]))+(b[1]-a[1])/(Math.sqrt(m*m+b[1])+Math.sqrt(m*m+a[1]));
function mid(f,a,b,n=1<<18){let h=(b-a)/n,s=0;for(let i=0;i<n;i++)s+=f(a+(i+.5)*h);return s*h;}
function sim(f,a,b,eps=1e-13){
  const evalS=(a,b,fa,fm,fb)=>(b-a)*(fa+4*fm+fb)/6;
  const fa=f(a), fb=f(b), fm=f((a+b)/2);
  function step(a,b,fa,fm,fb,S,eps,n){
    const m=(a+b)/2, fd=f((a+m)/2),fe=f((m+b)/2), l=evalS(a,m,fa,fd,fm),r=evalS(m,b,fm,fe,fb),d=l+r-S;
    if(Math.abs(d)<15*eps||n===0)return l+r+d/15;
    return step(a,m,fa,fd,fm,l,eps/2,n-1)+step(m,b,fm,fe,fb,r,eps/2,n-1);
  }
  return step(a,b,fa,fm,fb,evalS(a,b,fa,fm,fb),eps,32);
}
function intervalRoof(mu,sig,a,b,N=49700){
  // Both root differences decrease, and the sum of the two total-mass curves increases.
  // Endpoint product encloses their product on each interval whenever the latter is positive.
  let bound=-Infinity,best=-Infinity,at=0;
  for(let j=0;j<=N;j++){
    const l=HI*j/N,u=HI*Math.min(N,j+1)/N;
    const v=(M(l,a)+M(l,b)-2*mu)*D(l,a,b)/(2*sig*sig);
    const dHi=b.reduce((z,x,i)=>{
      const t=x>=a[i]?l:u;
      return z+(x-a[i])/(Math.sqrt(t*t+x)+Math.sqrt(t*t+a[i]));
    },0);
    const ub=Math.max(0,M(u,a)+M(u,b)-2*mu)*Math.max(0,dHi)/(2*sig*sig);
    if(v>best){best=v;at=l;}bound=Math.max(bound,ub);
  }
  return {largest_grid_ratio:Math.exp(best),at_eV:at,upper_enclosure:Math.exp(bound+1e-10)};
}
function testProfile([name,mu,sig],io,roof=true){
 const L=x=>Math.exp(-.5*((x-mu)/sig)**2);
 const ff=[no,io];
 function run(q){
   return {
    flatLight:ff.map(a=>q(m=>L(M(m,a)),LO,HI)),
    logLight:ff.map(a=>q(t=>L(M(Math.exp(t),a)),Math.log(LO),Math.log(HI))),
    flatSumTail:ff.map(a=>q(L,M(0,a),1)),
   };
 }
 const a=run(mid),b=run(sim),both={};
 for(const k in a){
   both[k]=b[k][0]/b[k][1];
   if(Math.abs(a[k][0]/a[k][1]-both[k])>7e-7)throw Error('quadrature disagreement '+k);
 }
 // The matched flat-sum ratio is the likelihood-tail ratio times a small support-normalization
 // factor if finite uniform intervals are separately normalized. We report the tail ratio only.
 function p(x){return sim(L,0,x)/sim(L,0,1);}
 let low=0,high=1;for(let i=0;i<48;i++){let m=(low+high)/2;p(m)>.95?high=m:low=m;}
 return {name,mu,sig,likelihood95:(low+high)/2,...both,floorRatio:L(M(0,no))/L(M(0,io)),...(roof?intervalRoof(mu,sig,no,io):{})};
}
const result={oscillatorMultipliers:[1.5,4.6,5.9,6.1,9.4].map(d=>[d,Math.exp(d/2)]),cosmologyIfDivideByPrintedFormula:[6.23,7.75,9.32,9.34].map(x=>Math.exp(x-9.4/2)),cosmologyIfDivideByPrintedNumber:[6.23,7.75,9.32,9.34].map(x=>Math.exp(x)/21),floorNo_eV:M(0,no),floorIo_eV:[M(0,ioLiteral31),M(0,ioLiteral32)],equalLightMassSupport_eV:[LO,HI],rows:profiles.map(p=>testProfile(p,ioLiteral31)),reinterpretedIO:profiles.slice(0,2).map(p=>testProfile(p,ioLiteral32))};

console.log(JSON.stringify(result,null,2));
