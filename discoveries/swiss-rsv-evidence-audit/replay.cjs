'use strict';
const assert = require('node:assert/strict');
// Arm order: nirsevimab, comparator. Euro trial registry full-cohort rows.
const N=[2009,1003];
const cases=[
  {endpoint:'RSV-related lower respiratory tract infection with hospitalization',events:[9,20],imputation:[31,18],observedWithoutEvent:[1969,965],hta:[40,38]},
  {endpoint:'Medically attended RSV-related lower respiratory tract infection',events:[24,54],imputation:[31,17],observedWithoutEvent:[1954,932],hta:[55,71]}
];
const rd=(e,n)=>1000*(e[1]/n[1]-e[0]/n[0]);
const reduction=e=>100*(1-e[0]*N[1]/(e[1]*N[0]));
const fix=x=>Number(x.toFixed(6));
const melody=cases.map(({endpoint,events,imputation,observedWithoutEvent,hta})=>{
  assert.deepEqual(events.map((x,i)=>x+imputation[i]),hta);
  assert.deepEqual(hta.map((x,i)=>x+observedWithoutEvent[i]),N);
  return {endpoint,hta,events,imputation,crudeObservedRelativeReductionPercent:fix(reduction(events)),ifHTACountsWereUsedAsObservedPercent:fix(reduction(hta))};
});
const harmony=[
  {endpoint:'RSV hospitalization',season:[11,60],day180:[12,68]},
  {endpoint:'Very severe RSV hospitalization',season:[5,19],day180:[6,24]}
].map(({endpoint,season,day180})=>({endpoint,season,day180,
  observedPer1000DifferenceSeason:fix(rd(season,[4037,4021])),
  observedPer1000DifferenceDay180:fix(rd(day180,[4038,4019]))}));
const firstSeason=104/1000, day180=97/1000, covered=846/1000;
const mix=h=>1-covered+covered*h;
console.log(JSON.stringify({melody,harmony,
  illustrativeInputOnly:{firstSeasonIRR:firstSeason,day180IRR:day180,relativeChangePct:fix(100*(day180/firstSeason-1)),
  fixedCoverageBlendBeforeWaning:[fix(mix(firstSeason)),fix(mix(day180))]}},null,2)+'\n');
