const assert=require('node:assert/strict');
const A=.614,E=.692,D=.078,sA=.012,sE=.014,sD=.018;
const cov=(sA*sA+sE*sE-sD*sD)/2, rho=cov/(sA*sE);
function quad(gA,gE){return 100*Math.sqrt(gA*gA*sA*sA+gE*gE*sE*sE+2*gA*gE*cov)}
const inPP=quad(-E/(A**2),1/A),outPP=quad(-1/E,A/E**2);
// Independent propagation using (D,A) and (D,E), not (A,E).
function alternative(base,sBase,covDbase){
 return 100*Math.sqrt((sD/base)**2+(D*sBase/base**2)**2-2*D*covDbase/base**3);
}
assert(Math.abs(inPP-alternative(A,sA,cov-sA*sA))<1e-12);
assert(Math.abs(outPP-alternative(E,sE,sE*sE-cov))<1e-12);
const minimumPP=[100*Math.abs(sD/A-D*sA/A**2),100*Math.abs(sD/E-D*sE/E**2)];
assert(minimumPP[0]>2.6 && minimumPP[1]>2.3);
// Independent conservative lower bounds if every printed flux/SD was rounded to .001.
const roundingPP=[100*(.0175/.6145-.0785*.0125/.6135**2),100*(.0175/.6925-.0785*.0145/.6915**2)];
const reportedEmittedOverAbsorbed=[1.13,.03], R=reportedEmittedOverAbsorbed[0], sR=reportedEmittedOverAbsorbed[1];
const ratioTransform={absorbedPct:100*(R-1),absorbedPP:100*sR,emittedPct:100*(1-1/R),emittedApproxPP:100*sR/R**2,emittedEndpointsPct:[R-sR,R+sR].map(r=>100*(1-1/r))};
console.log(JSON.stringify({fromFlux:{absorbedPct:100*D/A,emittedPct:100*D/E,rho,absorbedPP:inPP,emittedPP:outPP,minimumPP,roundingPP},ratioTransform},null,2));
