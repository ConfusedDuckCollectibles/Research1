"use strict";
const fs=require("fs");
const read=f=>fs.readFileSync(f,"utf8"),extract=f=>JSON.parse(read(f).split("inData=")[1].split(";\nfunction mod17")[0]);
const five=extract("five-special-lift-chart.cjs");
const six=extract("six-special-lift-chart.cjs").map(coeff=>({coeff,SP6:[0,3,4,5,6,9]}));
const x=Function(read("verify-k10-joined-pairs.cjs"))();
const L=Function("raw","data",read("verify-k10-low-shadows.cjs"))([five,six],x);
const {G,...y}=x,{result,...low}=L;
const observed={pair:{...y,triples:G.map(({i,r,S})=>[i,r,S])},low};
const expected=JSON.parse(read("K10-EXPECTED.json"));
if(JSON.stringify(observed)!==JSON.stringify(expected)||result.some(x=>x.cap.some(Boolean)))throw Error("exact output mismatch");
console.log(JSON.stringify(observed,null,2));

