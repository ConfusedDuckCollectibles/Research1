import fs from "node:fs";
const D=process.argv[2]??".";
const c=299792.458, y=[67.5,33.4,15.7,24.7,23.6,33.6,8.3,1.9,15.1,30.6,43.6,6.7], sigma=[15.9,13.9,12.5,12.5,14.3,15.2,10.6,14.7,15.5,14.9,16.8,11.0], gamma=[3.24,2.87,2.40,4.00,3.20,3.16,2.07,4.00,3.15,4.00,3.48,3.83];
const z=[.0038,.0033,.0163,.0037,.0136,.0294,.0561,.0370,.0251,.0548,.0140,.0327], flux=[7.72,18.09,2.69,3.33,3.87,1.77,4.93,1.61,2.34,1.86,4.32,1.73], dec=[-.01,39.41,8.87,55.68,-1.10,4.06,40.73,54.70,11.63,51.78,25.73,22.96], ra=[40.67,182.64,345.82,150.49,45.95,73.36,299.87,42.68,197.27,247.02,307.15,162.38];
const measured={1:17.4,2:58.2,3:16.7}, rad=z=>z*Math.PI/180;
function read(path){return fs.readFileSync(path,"utf8").split(/\r?\n/).map(x=>x.trim()).filter(x=>x&&!x.startsWith("#")).map(x=>x.replace(/"/g,"").trim().split(/[,\s]+/).map(Number));}
const T={}, files=fs.readdirSync(D+"/uptime");
for(const file of files){const k=file.slice(0,4);T[k]=(T[k]??0)+read(D+"/uptime/"+file).reduce((s,[a,b])=>s+86400*(b-a),0);}
const bins=Object.fromEntries(Object.keys(T).map(k=>[k,read(D+"/irfs/"+k+"_effectiveArea.tab")]));
function integrate(a,b,n,fn){const d=(b-a)/n;let s=fn(a)+fn(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*fn(a+i*d);return s*d/3;}
function response(a,b){return gamma.map((g,i)=>{
 const energy=integrate(Math.log(a),Math.log(b),1024,t=>Math.exp((2-g)*t));
 let counts=0;
 for(const k of Object.keys(T))for(const [e1,e2,l,h,value] of bins[k]){
   if(dec[i]<l||dec[i]>=h||!value)continue;
   const lo=Math.max(a,10**e1),hi=Math.min(b,10**e2);
   if(hi>lo)counts+=T[k]*value*integrate(Math.log(lo),Math.log(hi),128,t=>Math.exp((1-g)*t));
 }
 return counts/energy;
});}
function vCmb(i){return c*z[i]+369.82*(Math.sin(rad(dec[i]))*Math.sin(rad(-6.944))+Math.cos(rad(dec[i]))*Math.cos(rad(-6.944))*Math.cos(rad(ra[i]-167.942)));}
function dist(redshift){return c*(1+redshift)*integrate(0,redshift,64,z=>1/Math.sqrt(.315*(1+z)**3+.685));}
function argmin(fn,left,right){
  let a=left,b=right;
  for(let i=0;i<135;i++){const m=(a*2+b)/3,n=(a+b*2)/3;if(fn(m)<fn(n))b=n;else a=m;}
  return (a+b)/2;
}
for(const lo of [300,1000,3000,10000]){
 const raw=response(lo,1e6),C=raw.map(x=>x/raw[0]), values=[];
 for(const hRef of [50,67.4,70,73,90]){
   const b=.67,alpha=2*(1-b);
   const vv=y.map((_,i)=>i in measured?hRef*measured[i]:vCmb(i));
   const x=y.map((_,i)=>i===0?1:C[i]*(flux[i]/flux[0])**b*(dist(vv[i]/c)/10.93)**(-alpha));
   const noise=y.map((_,i)=>.25**2+(i===0||i in measured?0:(alpha*250/vv[i])**2));
   function loss(l,source){
     return source.reduce((s,i)=>{const m=Math.exp(l)*x[i],v=sigma[i]**2+m*m*noise[i];return s+.5*(Math.log(v)+(y[i]-m)**2/v);},0);
   }
   const a=argmin(l=>loss(l,[0]),-7,10);
   const f=argmin(l=>loss(l,[1,2,3,4,5,6,7,8,9,10,11]),-7,10);
   values.push([hRef,Math.exp((f-a)/alpha)]);
 }
 console.log(JSON.stringify({lo_GeV:lo,ratio_to_1068:C,"fixed_beta_0.67":values}));
}
