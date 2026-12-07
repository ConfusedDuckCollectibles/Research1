// Independent enumeration on the joint integer-mass lattice.
// For every possible q, place events into the overlap by counting free slots.
const T=244,C=243,N=T*C;
function exact(n,p){
 return Array.from({length:n+1},(_,x)=>x).filter(x=>Math.floor(100*x/n+.5)===p);
}
function make(n,s,which){
 const S=new Map();
 for(const r of exact(n,s[0]))for(const l of exact(r,s[1]))for(const d of exact(r,s[2])){
  const L=which===0?l:which===1?d:Math.max(l,d), H=which===2?l+d:L;
  for(let e=L;e<=H;e++)S.set([r,e].join(),[r,e].map(x=>x*(N/n)));
 }
 return [...S.values()];
}
function bound(which,mon,extra){
 let lo=1,hi=-1;
 for(const [a,u] of make(T,[88,7,10],which))for(const [b,v] of make(C,[76,33,14],which)){
  const e=u+extra*C;
  for(let q=mon?b:a+b-N;q<=b;q++){
   const min=(Math.max(0,e-(a-q))-Math.min(q,v))/q;
   const max=(Math.min(q,e)-Math.max(0,v-(b-q)))/q;
   lo=Math.min(lo,min); hi=Math.max(hi,max);
  }
 }
 return [lo,hi].map(x=>+(100*x).toFixed(6));
}
for(let k=0;k<3;k++)for(const mon of [false,true])console.log(k,mon,bound(k,mon,0));
const checks=[[-39.578791,-9.205978],[-33.152174,-23.948681],[-16.869648,14.215817],[-14.130435,-1.670359],[-56.448439,5.009839],[-47.282609,-12.041162]];
for(let k=0;k<6;k++)if(JSON.stringify(bound(k>>1,Boolean(k%2),0))!==JSON.stringify(checks[k]))throw Error(k);
if(!(bound(0,false,14)[1]<0&&bound(0,false,15)[1]>0))throw Error("tipping point");
console.log("Tipping point verified");
