// Independently forward-mix actual (14N, 15N) atom inventories and solve by bisection.
import fs from "node:fs";
const N14and15=(N,R)=>[(N*R)/(1+R),N/(1+R)];
function forward(f,j,c){
  const [_c14,_c15]=N14and15(f,c);
  const [_j14,_j15]=N14and15(1-f,j);
  return (_c14+_j14)/(_c15+_j15);
}
function solve(obs,j,c){
  if(!(c<obs&&obs<j))throw Error("Model input not bracketed by reservoirs");
  let a=0,b=1;
  for(let i=0;i<55;i++){
    const f=(a+b)*.5;
    if(forward(f,j,c)>obs)a=f;else b=f;
  }
  return (a+b)*.5;
}
const y=JSON.parse(fs.readFileSync(process.argv[2]??"replay-output.json","utf8"));
function expect(a,b){if(Math.abs(a-b)>2e-12)throw Error(`${a} != ${b}`);}
const low=Math.min(...[216,274].flatMap(o=>[378.1,491.5].flatMap(j=>[136,144].map(c=>solve(o,j,c)))));
const high=Math.max(...[216,274].flatMap(o=>[378.1,491.5].flatMap(j=>[136,144].map(c=>solve(o,j,c)))));
const p = solve(245,434.8,140);
expect(p,y["2017_comet_nitrogen_fraction"]);
expect(low,y["2017_corner_range_not_a_confidence_interval"][0]);
expect(high,y["2017_corner_range_not_a_confidence_interval"][1]);
for(const rec of y.early_total_growth_cases){
  const n=rec.n_total;
  expect(p*n,rec.central_initial_fraction_if_equal_retention);
  expect(low*n,rec.one_error_input_box_implied_fractions[0]);
  expect(high*n,rec.one_error_input_box_implied_fractions[1]);
  expect(forward(1/n,434.8,140),rec.minimum_2017_ratio_for_physical_central_endmembers);
  expect((1+(n-1)*rec.minimum_comet_fraction_of_new_HCN_given_equal_later_survival)/n,p);
}
for(const rec of y.illustrative_differential_retention_same_2017_ratio){
  const k=rec.initial_comet_fraction;
  const c=N14and15(k*rec.comet_retention,140);
  const j=N14and15((rec.n-k)*rec.jovian_retention,434.8);
  expect((c[0]+j[0])/(c[1]+j[1]),245);
  expect((c[0]+c[1]+j[0]+j[1])/rec.n,rec["2017_total_fraction_of_early_peak"]);
}
console.log("Independent forward atom-count checks passed.");
