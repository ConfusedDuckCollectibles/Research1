#!/usr/bin/env node
"use strict";
const assert = require("node:assert/strict");
const counts = [[301,18],[15,62]]; // Duffy et al., 2021, NIHR HTA Table 5.
const [a,b,c,d] = counts.flat();
const n = a+b+c+d;
const rows = [a+b,c+d], cols = [a+c,b+d];
const observedAgreement = (a+d)/n;
const chanceAgreement = (rows[0]*cols[0]+rows[1]*cols[1])/n**2;
const kappa = (observedAgreement-chanceAgreement)/(1-chanceAgreement);
// Independent exact 2x2 determinant form, not obtained by rounding percentages.
const num = 2n*(BigInt(a)*BigInt(d)-BigInt(b)*BigInt(c));
const den = BigInt(rows[0])*BigInt(cols[1])+BigInt(rows[1])*BigInt(cols[0]);
assert.equal(num*103n,den*76n);
assert.ok(Math.abs(kappa-Number(num)/Number(den))<1e-14);
const kappaRoundCandidates=[];
for(let aa=Math.max(0,rows[0]+cols[0]-n);aa<=Math.min(rows[0],cols[0]);aa++){
  const dd=n-rows[0]-cols[0]+aa;
  const k=((aa+dd)/n-chanceAgreement)/(1-chanceAgreement);
  if(k.toFixed(2)==="0.84")kappaRoundCandidates.push(aa);
}
assert.deepEqual(kappaRoundCandidates,[]);
const overallCrudeDifference = 135/240-92/238;
const minimumDiscontinuationLabelsToReverseIfOnlyFalsePositives = Array.from({length:136},(_,i)=>i).find(i=>(135-i)/240<=92/238);
const result={counts,n,observedAgreement,chanceAgreement,kappa,kappaExact:"76/103",discordant:b+c,positiveAgreement:2*d/(2*d+b+c),kappaRoundCandidates,overallCrudeDifference,minimumDiscontinuationLabelsToReverseIfOnlyFalsePositives};
console.log(JSON.stringify(result,null,2));
