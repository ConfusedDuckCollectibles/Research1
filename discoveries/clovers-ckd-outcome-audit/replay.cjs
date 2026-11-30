'use strict';
// Replays only arithmetic on published aggregate values. No patient records.
const fs=require('node:fs');
function check(ok,label){if(!ok)throw new Error(label);}
function roundPct1(n,d){
  // tenths of a percentage point; nearest, ties to even
  const a=1000*n, q=Math.floor(a/d), r=a%d;
  return q+Number(2*r>d||(2*r===d&&q%2===1));
}
const rd=(a,b,c,d)=>+((100*(a*d-c*b))/(b*d)).toFixed(6);
const trend={meanTenths:[197,154],reportedDifferenceTenths:43,reported95CITenths:[10,75]};
check(trend.meanTenths[0]-trend.meanTenths[1]===trend.reportedDifferenceTenths,'Table 2 direction');
check(trend.reported95CITenths.every(x=>x>0),'Table 2 confidence interval sign');
const arms={restrictive:{group:48,stageCounts:[11,3,0],total:14},liberal:{group:59,stageCounts:[9,1,1],total:11}};
for(const a of Object.values(arms))check(a.stageCounts.reduce((s,x)=>s+x,0)===a.total,'stage sum');
const candidates={resultsDenominator58:roundPct1(11,58),tableS5Denominator59:roundPct1(11,59)};
check(candidates.resultsDenominator58===190&&candidates.tableS5Denominator59===186,'denominator comparison');
const libStageTenths=arms.liberal.stageCounts.map(x=>roundPct1(x,arms.liberal.group));
check(JSON.stringify(libStageTenths)==='[153,17,17]','liberal stage rates');
check(arms.liberal.group+arms.restrictive.group===107,'total group size');
check(arms.liberal.total+arms.restrictive.total===25,'total events');
const tableGap=rd(14,48,11,59);
const result={contrastOrientation:'restrictive minus liberal',daysByDay28:trend,first24hUse:{restrictive:[68,92],liberal:[52,104],meanDurationTenthsHoursAmongUsers:[138,74]},akiUntilDay7:{armCounts:arms,resultsDenominator58TenthsPct:candidates.resultsDenominator58,supplementDenominator59TenthsPct:candidates.tableS5Denominator59,supplementLiberalStageTenthsPct:libStageTenths,discussionPercent:[29,14],tableCrudeRiskDifferencePercentagePoints:tableGap,discussionPrintedGapPercentagePoints:15,gapExcessVersusTablePercentagePoints:+(15-tableGap).toFixed(6)}};
if(require.main===module){
  const expected=JSON.parse(fs.readFileSync(process.argv[2]||__dirname+'/expected.json','utf8'));
  check(JSON.stringify(result)===JSON.stringify(expected),'expected output mismatch');
  console.log(JSON.stringify(result,null,2));
}
module.exports=result;
