
"use strict";
// Aggregate-only arithmetic on values disclosed by Clarity AD's sponsors.
// All classification boundaries and contrast checks use integer arithmetic.
const assert = (ok, label) => { if (!ok) throw Error(label); };
const percent = (n, d) => (100 * n / d).toFixed(4) + "%";
const fromDisplay = (p, n) => {
  const feasible = [];
  for (let k=0; k<=n; k++)
    if ((2*p-1)*n <= 200*k && 200*k < (2*p+1)*n) feasible.push(k);
  assert(feasible.length===1, "nonunique displayed count");
  return feasible[0];
};
const category = (n, improve, noDecline) => {
  const i = fromDisplay(improve,n), nd = fromDisplay(noDecline,n);
  assert(i <= nd, "improvement must be a subset of no decline");
  return [i, nd-i, n-nd];
};
// Each row includes the entire group shown at baseline for this figure, not the trial-wide ITT group.
const treatedN = 70, placeboN = 71;
const t18 = category(50,60,76), p18 = category(58,28,55);
const t48 = category(36,56,69), t60 = category(29,62,66);
assert(String(t18)==="30,8,12" && String(p18)==="16,16,26", "18-month counts");
assert(String(t48)==="20,5,11" && String(t60)==="18,1,10", "48/60-month counts");
console.log({t18,p18,t48,t60});
const tMinMax = (k, n, full) => [k, k+full-n];
for (const [label, kt, kc] of [["improvement", t18[0], p18[0]], ["no decline", t18[0]+t18[1], p18[0]+p18[1]]]) {
  const [t0,t1] = tMinMax(kt,50,treatedN), [p0,p1] = tMinMax(kc,58,placeboN);
  const d = treatedN*placeboN;
  const endpoints = [t0*placeboN-p1*treatedN, t1*placeboN-p0*treatedN];
  const reachable = [];
  for (let a=t0; a<=t1; a++) for (let b=p0; b<=p1; b++) reachable.push(a*placeboN-b*treatedN);
  assert(Math.min(...reachable)===endpoints[0] && Math.max(...reachable)===endpoints[1], "18-month extrema");
  assert((endpoints[0]>0)===(label==="improvement"), "sign check");
  console.log("18-month treated − placebo, percentage points:", label, endpoints.map(x => (100*x/d).toFixed(4)));
}
for (const [label,k] of [["improvement",t60[0]],["no decline",t60[0]+t60[1]]]) {
  const [a,b]=tMinMax(k,29,70);
  console.log("60-month low-tau baseline-group range:",label,percent(a,70),percent(b,70),"strict majority needs unobserved:",36-k);
}
const removed = t48.map((k,j)=>k-t60[j]);
assert(removed.every(k=>k>=0) && removed.reduce((x,y)=>x+y,0)===7, "invalid attrition witness");
const synthetic48 = t48.flatMap((k,j)=>Array(k).fill(j));
const remainingRemovals = removed.slice();
const synthetic60 = synthetic48.filter((c) => {
  if (!remainingRemovals[c]) return true;
  remainingRemovals[c]--;
  return false;
});
assert(synthetic60.length===29 && t60.every((k,j)=>synthetic60.filter(x=>x===j).length===k), "no-change witness");
console.log("48-to-60 month no-change witness: remove", t48.map((k,j)=>k-t60[j]));
// Use unit = 0.01 percentage points for the displayed population risks.
const risk = (tx, ctl, tHalf, cHalf, advertised) => {
  const corners = [
    [ctl-cHalf-tx-tHalf,ctl-cHalf],
    [ctl+cHalf-tx+tHalf,ctl+cHalf],
  ];
  assert(corners[1][0]*100 < advertised*corners[1][1], "rounding can reach headline");
  return {absolutePercentagePoints:(ctl-tx)/100,relative:percent(ctl-tx,ctl),displayRounding:corners.map(q=>percent(...q))};
};
console.log(risk(6190,7750,5,5,36));
console.log(risk(3100,4870,5,5,49)); // 31.0% shown by Eisai global.
console.log(risk(3100,4870,50,5,49)); // Also allow U.S. whole-percent display.
