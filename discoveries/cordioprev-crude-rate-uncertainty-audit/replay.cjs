const assert=require("node:assert/strict");
function pcdf(k,mean){let term=Math.exp(-mean),s=term;for(let i=1;i<=k;i++){term*=mean/i;s+=term;}return s;}
function bracket(k,p){let lo=0,hi=500;for(let i=0;i<70;i++){let z=(lo+hi)/2;if(pcdf(k,z)>p)lo=z;else hi=z;}return (lo+hi)/2;}
function gammaCdf(x,k){
 let logF=0;for(let i=1;i<k;i++)logF+=Math.log(i);
 const dens=s=>s===0?0:Math.exp((k-1)*Math.log(s)-s-logF);
 const n=10000,h=x/n;let areas=dens(x);
 for(let j=1;j<n;j++)areas+=(j%2?4:2)*dens(j*h);
 return h*areas/3;
}
function run(D,R,shown){
 const low=bracket(D-1,.975),hi=bracket(D,.025);
 assert(Math.abs(gammaCdf(low,D)-.025)<1e-10);
 assert(Math.abs(gammaCdf(hi,D+1)-.975)<1e-10);
 const band=[low*R/D,hi*R/D];
 return {D,R,impliedPersonYears:1000*D/R,published:shown,countModelCI:band,roundingEnvelope:[low*(R-.05)/D,hi*(R+.05)/D],widthRatio:(band[1]-band[0])/(shown[1]-shown[0])};
}
console.log(JSON.stringify([run(87,28.1,[27.9,28.3]),run(111,37.7,[37.5,37.9])],null,2));
