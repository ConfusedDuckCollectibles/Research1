// Independent closed-form replay: two disks give necessity, their tangent point
// establishes sufficiency for all five at the reported thresholds.
import assert from "node:assert/strict";
const g=4.30091727003628e-3, scale=5430/206264.806;
const A=[-0.260,-0.051,113], C=[-0.476,+0.728,94.9];
const all=[A,C,[.003,.886,77.9],[1.155,-.666,Math.hypot(69.6,28.9)],[2.139,1.105,Math.hypot(67.4,.3)]];
const d=Math.hypot(C[0]-A[0],C[1]-A[1])*scale;
const floor=v=>d/(2*g*(1/(A[2]**2-v**2)+1/(C[2]**2-v**2)));
const ratio=2*g*6000/d, S=A[2]**2+C[2]**2, P=A[2]**2*C[2]**2;
const b=Math.sqrt((S-2*ratio-Math.sqrt((S-2*ratio)**2-4*(P-ratio*S)))/2);
function check(v,M){
  const a=2*g*M/(A[2]**2-v**2);
  const t=a/d, x=A[0]+t*(C[0]-A[0]),y=A[1]+t*(C[1]-A[1]);
  const ratios=all.map(([ra,dec,s])=>scale*Math.hypot(x-ra,y-dec)*Math.max(0,s*s-v*v)/(2*g*M));
  assert(Math.abs(ratios[0]-1)<1e-12 && Math.abs(ratios[1]-1)<1e-12);
  assert(Math.max(...ratios)<1+1e-12);
  console.log({background:v,mass:M,separation_pc:d,x,y,ratios});
}
check(68.2,floor(68.2));
check(b,6000);
assert(Math.abs(floor(68.2)-7012.16754)<1e-4);
assert(Math.abs(b-73.436072)<1e-5);
