"use strict";
const assert=require("node:assert/strict");
// Numeric inputs in Montiel & De Toffoli (2026), Zenodo v2, Resurfacing Ages.
const rows=[
 {setting:"younger lobate plains",row:2, ageMyr:345,areaKm2:124281167.60475072,
  nativeAreaRate:0.3602352684195673,nativeVolumeRate:0.03134046835250236,articleAreaRate:0.15},
 {setting:"older regional plains",row:3,ageMyr:832.5,areaKm2:124281167.60475072,
  nativeAreaRate:0.14928668781351434,nativeVolumeRate:0.012987941839775748,articleAreaRate:0.36},
 {setting:"global",row:6,ageMyr:750,areaKm2:219874302.42925435,
  nativeAreaRate:0.29316573657233913,nativeVolumeRate:0.025505419081793504,articleAreaRate:0.29}
];
const results=rows.map(r=>{
 const derivedAreaRate=r.areaKm2/(r.ageMyr*1e6);
 const correctedVolumeRate=derivedAreaRate*0.87;
 assert.ok(Math.abs(derivedAreaRate-r.nativeAreaRate)<1e-12);
 assert.ok(Math.abs(correctedVolumeRate-10*r.nativeVolumeRate)<1e-12);
 return{...r, derivedAreaRate,correctedVolumeRate,lowerAbstractScaleMultiple:100/derivedAreaRate};
});
assert.equal(results[0].derivedAreaRate.toFixed(2),String(results[1].articleAreaRate));
assert.equal(results[1].derivedAreaRate.toFixed(2),String(results[0].articleAreaRate));
console.log(JSON.stringify(results,null,2));
