"use strict";
const F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17;
const rows=[];
for(const a of [1,3])for(const c of F){
 const v=F.map(t=>m(a*t*t+c));if(v.reduce((s,x)=>s+x,0)!==136)continue;
 rows.push({a,c,max:Math.max(...v),min:Math.min(...v),var:v.reduce((s,x)=>s+(x-8)**2,0)});
}
const low=rows.filter(a=>a.max<15);
if(JSON.stringify(low)!==JSON.stringify([{a:1,c:10,max:14,min:1,var:306},{a:3,c:0,max:14,min:0,var:272}]))throw Error("cap14");
const sum=307*136+18*136*135-307*17*8**2;
if(sum!==38216||sum%102!==68)throw Error("variance remainder");
return {rows,low,total:sum,remainder:sum%102};
