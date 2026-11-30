"use strict";
// Inputs in README.md. Exact SI h (J s), c (m/s) and e (J/eV).
const c=299792458, h=6.62607015e-34, e=1.602176634e-19;
const kg=5.3e-42, pdgEr=3e-9, publishedLow=400, bands=[[400.2,550.7],[400.2,545.7]];
const expectedFrequency=kg*c*c/(h*1e6);
const massAt=fMHz=>h*fMHz*1e6/(c*c);
const round=(x,n=9)=>Number(x.toPrecision(n));
// Independent integer-rational exact-SI check on 5.3e-42 kg -> eV/c².
const c2=299792458n**2n, numerator=53n*c2, denominator=1602176634n*10n**15n;
const exactFractionConvertedEv=Number(numerator)/Number(denominator);
const fromSI=kg*c*c/e, withPdgFactor=kg/1.783e-36;
if(Math.abs(exactFractionConvertedEv-fromSI)>1e-19||Math.abs(withPdgFactor/fromSI-1)>.0002)throw Error("conversion disagreement");
const pdgMass=pdgEr*e/(c*c);
const ratio=fromSI/pdgEr, maxFrequency=Math.max(...bands.flat());
if(ratio<990||ratio>1000||expectedFrequency<=maxFrequency||kg<=massAt(maxFrequency))throw Error("not the claimed source mismatch");
const GM_sun=1.3271244e20, Mz=4277, shear=.01, observedDelay=.00885;
const eps=observedDelay*c**3/(8*GM_sun*Mz*shear)-2;
const endpoint=massAt(publishedLow)*Math.sqrt(eps);
if(eps<=1||Math.abs(endpoint/kg-1)>.01)throw Error("manuscript endpoint");
const result={publishedKg:kg,studyEvPerC2:round(fromSI),studyEvRoundedPdgFactor:round(withPdgFactor),listedEvPerC2:pdgEr,
 listedEquivalentKg:round(pdgMass),mismatchFactor:round(ratio),studyEndpointCutoffMHz:round(expectedFrequency),
 frequencyCeilingsKg:{manuscript400MHz:round(massAt(publishedLow)),catalogLow400p2MHz:round(massAt(400.2)),catalogMax550p7MHz:round(massAt(maxFrequency))},
 catalogFittedBandsMHz:bands,acceptedManuscriptEq14Kg:round(endpoint),acceptedManuscriptEq14Epsilon:round(eps)};
if(typeof module==="object"){if(require.main===module)process.stdout.write(JSON.stringify(result,null,2)+"\n");module.exports=result;}
