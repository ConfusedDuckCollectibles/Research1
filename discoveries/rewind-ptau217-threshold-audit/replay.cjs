'use strict';
const N=7368n, highD=1063n, highP=1042n;
// Express every concentration in units of 1/10000 pg/mL.
const study=2500n, abstract=25n*10000n;
const highlight=study*1000000000n/100n, fig2=study/100n;
const q3=2600n, halfLastDigit=50n;
const high=highD+highP, cap=(N+3n)/4n+1n;
if(!(abstract>q3+halfLastDigit && highlight>q3+halfLastDigit && high>cap)) throw Error('inconsistency not certified');
if(abstract%study || highlight%study || study%fig2) throw Error('unexpected non-integral ratio');
const result={
 cohort:Number(N), highGroup:Number(high),
 highGroupPercent:(Number(high)*100/Number(N)).toFixed(3),
 ratiosToMethods:{abstract:String(abstract/study),highlights:String(highlight/study),figure2Low:'1/'+String(study/fig2)},
 conservativeCapAboveQuartile:Number(cap), minimumCountMismatch:Number(high-cap)
};
module.exports=result;
if(require.main===module) console.log(JSON.stringify(result,null,2));
