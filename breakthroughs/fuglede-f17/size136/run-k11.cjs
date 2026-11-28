"use strict";
const fs=require("fs");
const read=p=>fs.readFileSync(p,"utf8");
const five=JSON.parse(read("five-special-lift-chart.cjs").split("inData=")[1].split(";\nfunction mod17")[0]);
const R=JSON.parse(read("MIXED-SECTION-EXPECTED.jsonl").trim().split("\n")[1]).orbits;
const marks=Function("R",read("verify-k11-marked-planes.cjs"))(R);
const markerExpected=JSON.parse(read("K11-MARKED-PLANES-EXPECTED.json"));
if(JSON.stringify(marks)!==JSON.stringify(markerExpected))throw Error("marked catalogue");
const ids=process.argv.length>2?process.argv.slice(2).map(Number):[...Array(10).keys()];
if(!ids.length||ids.some(i=>!Number.isInteger(i)||i<0||i>9)||new Set(ids).size!==ids.length)throw Error("orbit ids");
const proj=Function("five","markings","ids","wantFull","budget",read("verify-k11-weighted.cjs"));
const E=JSON.parse(read("K11-WEIGHTED-EXPECTED.json")),O=[];
for(const i of ids){
 const row=proj(five,marks.mark17.map(x=>x.p),[i],0,25000000).out[0];
 if(JSON.stringify(row)!==JSON.stringify(E.orbits[i])||row.zero||row.markerPass)throw Error("orbit "+i);
 O.push(row);
}
const fields=Object.keys(E.totals), totals=Object.fromEntries(fields.map(k=>[k,O.reduce((s,x)=>s+x[k],0)]));
if(ids.length===10&&JSON.stringify(totals)!==JSON.stringify(E.totals))throw Error("totals");
console.log(JSON.stringify({ids,totals,orbits:O},null,2));

