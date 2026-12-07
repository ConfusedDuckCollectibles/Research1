// Enumerate ordinal risk-set histories, not participant records.
const specs = [
  {name:'BMT ITT', n:27, p:87.4, lo:65.7, hi:95.8},
  {name:'IST ITT', n:26, p:39.1, lo:19.9, hi:58},
  {name:'BMT AT', n:23, p:95.7, lo:72.3, hi:99.4},
  {name:'IST AT', n:25, p:36, lo:18.2, hi:54.2}
];
const z = 1.959963984540054;
const CI = (s,g) => {
  const t=Math.log(-Math.log(s)), k=z*Math.sqrt(g)/(-Math.log(s));
  return [100*Math.exp(-Math.exp(t+k)),100*Math.exp(-Math.exp(t-k))];
};
function fit(spec,start=0,whole=false) {
  const {name,n,p,lo,hi}=spec;
  const points=whole && name==='IST AT' ? .5 : .05;
  const upper=whole && name==='IST ITT' ? .5 : .05;
  const result=[];
  function go(r,s,g,path,last) {
    if (s*100 < p-points-1e-10) return;
    if (last && s*100 <= p+points+1e-10) {
      const [l,u]=CI(s,g);
      if(Math.abs(l-lo)<=.05+1e-10 && Math.abs(u-hi)<=upper+1e-10)
        result.push({path,events:path.split('E').length-1,riskAfter:r,estimate:100*s,l,u});
    }
    if(r>1 && s*100 > p+points+1e-10) {
      go(r-1,s*(r-1)/r,g+1/(r*(r-1)),path+'E',true);
      go(r-1,s,g,path+'C',false);
    }
  }
  go(n-start,1,0,'C'.repeat(start),false);
  return result.map(x=>x.path).sort();
}
for (const spec of specs) for(const whole of [false,true]) {
  const both=spec.name.endsWith('ITT') ? [0,2] : [0];
  for(const start of both)
    console.log(spec.name,whole?'integer display allowed':'all decimal',start,JSON.stringify(fit(spec,start,whole)));
}
console.log('BMT AT one event in 23:',100*22/23,CI(22/23,1/(23*22)));
console.log('Two withdrawals: worst gap pp',100*((25/27)*(23/25)*(19/20)-11/25));
console.log('All through-last-event censors: worst gap pp',100*(19/27-12/26));
console.log('Six or seven further BMT failures: gaps pp',...[6,7].map(x=>100*((19-x)/27-12/26)));
