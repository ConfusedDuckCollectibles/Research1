"use strict";
// Public aggregate arithmetic. No packages or participant records required.
const assert = (v, msg) => { if (!v) throw Error(msg); };
const riskAll = [532,487,435,404,357,315,274,248,164,82];
const riskCVHospital = [385,314,259,219,185,152,123,98,57,19];
const revascMax = 119 + 50; // At most this many distinct patients; don't assume overlap.
const revascFirstYearMax = 66 + 50;
const revascRisk = riskAll.map((n,i) => Math.max(0,n-(i===0?revascFirstYearMax:revascMax)));
const floor = r => r.reduce((a,b)=>a+b,0)*365/602; // conservative lower annual length
const tauMax=3653; // generous upper horizon for a common ten-year calculation
function endpoint(name,d,r,risk){
  const d2=2*d-1, r200=2*r-1; // D at lower half-day boundary, ratio at lower 0.005 boundary
  const den=200-r200;
  const comparatorUpper=tauMax-(100*d2)/den;
  const riskSum=risk.reduce((a,b)=>a+b,0);
  const min=floor(risk);
  const gap=min-comparatorUpper;
  // Compare exact integer expressions, without sensitivity to float rounding.
  const excluded=BigInt(riskSum*365)*BigInt(den)>602n*BigInt(tauMax*den-100*d2);
  assert(excluded===(gap>0),"integer and decimal inequality disagree");
  return {name,reportDifference:d,reportRatio:r/100,riskSum,floorDays:min,impliedUpperDays:comparatorUpper,gapDays:gap,excluded};
}
const rows=[
 endpoint("all-cause mortality",213,90,riskAll),
 endpoint("cardiovascular mortality",276,84,riskAll),
 endpoint("death or revascularization",662,76,revascRisk),
 endpoint("death or cardiovascular hospitalization",222,91,riskCVHospital)
];
assert(rows.map(r=>r.excluded).join()==="true,true,true,false","unexpected result");
assert(floor(riskAll.map(n=>Math.max(0,n-revascMax)))>rows[2].impliedUpperDays,"revascularization bound depends on first-year timing unexpectedly");
// The two separately rounded means and the rounded difference make a hexagon.
const cornerMeans=[[2500.5,2713.5],[2501,2713.5],[2501.5,2714],[2501.5,2714.5],[2501,2714.5],[2500.5,2714]];
const horizons=cornerMeans.flatMap(([b,a])=>[.895,.905].map(r=>b+(a-b)/(1-r)));
const implied=[Math.min(...horizons),Math.max(...horizons)];
assert(implied[0]>4500&&implied[1]<4800,"rounding polygon");
const reportedPairImplied=2501+213/(1-.90);
const ratioAt3653=1-(2714-2501)/(3653-2501);
// Independent synthetic check: revisit every censor/failure arrangement for n=8
// with exits at times 1,...,8. Right rectangles of counts cannot exceed KM.
let tested=0;
for(let v=0;v<256;v++){
 let at=8,km=1,rm=0,lower=0;
 for(let i=0;i<8;i++){
  rm+=km;lower+=(at-1)/8;
  if(v&(1<<i))km*=(at-1)/at;
  at--;
 }
 assert(lower<=rm+1e-12,"KM lower bound control");
 tested++;
}
console.log(JSON.stringify({rows,reportedPairImplied,roundingCompatibleHorizonDays:implied,ratioAt3653,empiricalMedicalTenYearDays:6.11*365.25,syntheticKMHistories:tested},null,2));
