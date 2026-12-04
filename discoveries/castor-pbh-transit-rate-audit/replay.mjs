// Zero-dependency numerical replay. Run: node replay.mjs
const pi = Math.PI;
const pc = 3.085677581491367e16, yr = 31557600;
const c = 299792458, G = 6.67430e-11, msun = 1.98847e30;
const hbarEVs = 6.582119569e-16;
const massSolar = 3.5e-12, sourcePc = 1000, v0 = 240000;
const sourceRadiusM = 13000, galaxySunPc = 8330;
const energyMaxEV = 8.3, targetMagnification = 1.7;
const lenM = Math.sqrt(4*G*msun*massSolar*sourcePc*pc/c**2);
const density = r => 6.2e10/(4*pi*3860**3)*Math.exp(-((r/3860)**.91));
const rhoMax = density(galaxySunPc-sourcePc);
const kMax = 2*G*msun*massSolar*energyMaxEV/(hbarEVs*c**3);
const A2 = k => 2*pi*k/(-Math.expm1(-2*pi*k));
const C = (1+kMax)*Math.sqrt(Math.sinh(pi*kMax)/(pi*kMax));
const muOutside3 = (1+C/9)**2;
const muGlobal = Math.max((1+C)**2, A2(kMax)*Math.exp(2*kMax));
const anyWidthOutside13 = muOutside3+(muGlobal-muOutside3)*9/(Math.E*10**2);
const width025Outside4 = muOutside3+(muGlobal-muOutside3)*Math.exp(-8);
const xs = 1/(1+(sourceRadiusM/(0.25*lenM))**2);
// Unfiltered transit rate at f=1, 1 year, unit u; constant maximal density.
const norm = Math.sqrt(pi)*v0*yr/pc * (sourcePc/massSolar) * (lenM/pc);
const oneRadiusAllDirectionsBound = norm*rhoMax*pi/8;
const tailUpper = norm*rhoMax*(2/3)*(1-xs)**1.5;
const generousAllDirectionsBound = 4*oneRadiusAllDirectionsBound+9*tailUpper;
const targetEvents = -Math.log(0.1)/0.35;
// An independent unit and integration path: R_E from solar Schwarzschild
// radius in km, velocities sampled from their normalized 2-D speed law.
function simpson(fun, a, b, n=20000) {
  const h = (b-a)/n;
  let sum = fun(a)+fun(b);
  for(let j=1;j<n;j++) sum+=(j%2 ? 4 : 2)*fun(a+j*h);
  return sum*h/3;
}
const meanSpeedNumerical = simpson(s => 2*s*s*Math.exp(-s*s),0,14)*240;
const kmPerPc = 3.085677581491367e13;
const r0Km = Math.sqrt(2*2.95333938*massSolar*sourcePc*kmPerPc);
const xIntegrand = phi => {
  const s=Math.sin(phi), co=Math.cos(phi), x=s*s;
  return 2*s*s*co*co*density(galaxySunPc-sourcePc*x);
};
const upperProfileIntegral = simpson(xIntegrand,0,pi/2);
const independentPerU = 2*(meanSpeedNumerical*365.25*86400/kmPerPc)*
  (r0Km/kmPerPc)*(sourcePc/massSolar)*upperProfileIntegral;
const tailProfile = simpson(xIntegrand,Math.asin(Math.sqrt(xs)),pi/2);
const integratedCut = independentPerU*(4+9*tailProfile/upperProfileIntegral);
// Cross-check the envelope on point-source magnifications without the
// Tricomi representation: direct complex 1F1 power series. These tests
// are not used as a proof of the global bound.
function magSeries(k, y) {
  const t=k*y*y;
  let sr=1, si=0, r=1, i=0;
  for(let n=1;n<200;n++){
    const a=-k*t/(n*n), b=(n-1)*t/(n*n);
    const rr=r*a-i*b, ii=r*b+i*a;
    r=rr; i=ii; sr+=r; si+=i;
    if(n>t+12 && Math.hypot(r,i)<1e-16) break;
  }
  return A2(k)*(sr*sr+si*si);
}
let checks=0, maxOutside3=0;
for(let i=1;i<=35;i++) for(let j=0;j<=160;j++){
  const k=kMax*i/35, y=j/20, m=magSeries(k,y);
  if(!(m<=muGlobal+1e-5 && (!y || m<=(1+C/(y*y))**2+1e-5))) throw Error('point envelope cross-check failed');
  if(y>=3)maxOutside3=Math.max(maxOutside3,m);
  checks++;
}
if(!(anyWidthOutside13<targetMagnification && width025Outside4<targetMagnification &&
  generousAllDirectionsBound<0.073 && targetEvents>6.57 &&
  independentPerU>0.01618 && independentPerU<0.01619 &&
  integratedCut>0.06480 && integratedCut<0.06482)) throw Error('rate cross-check failed');
const result={kMax,C,muGlobal,anyWidthOutside13,width025Outside4,xs,
 oneRadiusAllDirectionsBound,generousAllDirectionsBound,independentPerU,integratedCut,
 minF90:-Math.log(0.1)/generousAllDirectionsBound,targetEvents,
 minimumConstantUNeeded:targetEvents/oneRadiusAllDirectionsBound,checks,maxOutside3};
console.log(JSON.stringify(result,null,2));
