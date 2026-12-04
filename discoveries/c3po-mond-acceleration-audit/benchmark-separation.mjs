import assert from 'node:assert/strict';
import fs from 'node:fs';
import {createHash} from 'node:crypto';

const src = fs.readFileSync(process.argv[2]);
const sha = createHash('sha256').update(src).digest('hex');
assert.equal(sha,'a8e11e16ef33f01b90bd95bc6f323c03d57334d092d809811be3b10b8d46c64c');
const rows = src.toString('utf8').trimEnd().split(/\r?\n/);
assert(rows.every(r=>!r.includes('"')), 'Pinned input uses unquoted records');
const keys = rows.shift().split(',');
const table = rows.map(line=>Object.fromEntries(line.split(',').map((v,i)=>[keys[i],v.trim()===''?NaN:Number(v)])));
const G=6.67430e-11, msol=1.98847e30, pc=3.085677581e16, rad=Math.PI/180, k=4.74047;
let selected=[];
for(const r of table) {
  if (![r.mass_flame_a,r.mass_flame_b].every(Number.isFinite)) continue;
  const {ra_a,ra_b,dec_a,dec_b,parallax_a:p,parallax_b:q}=r;
  const da=1000/p, db=1000/q;
  // Haversine distance independent of spherical-vector and tangent-plane code.
  const h=Math.sin((dec_b-dec_a)*rad/2)**2+
    Math.cos(dec_a*rad)*Math.cos(dec_b*rad)*Math.sin((ra_b-ra_a)*rad/2)**2;
  const sep=2*Math.asin(Math.sqrt(Math.min(1,h)));
  const dd=2000/(p+q);
  const vsky=k*dd*Math.hypot(r.pmra_a-r.pmra_b,r.pmdec_a-r.pmdec_b);
  if (!(vsky/Math.sqrt(G*msol*r.mass_total_flame/(sep*dd*pc))<2.5)) continue;
  const dmean=(da+db)/2, projected=sep*dmean;
  const distanceErr=Math.hypot(500*r.parallax_error_a/p**2,500*r.parallax_error_b/q**2);
  const s=(a,b)=>sep*(500/a+500/b);
  // Finite-difference derivatives; 0.001 of a formal standard error.
  const dp=.001*r.parallax_error_a, dq=.001*r.parallax_error_b;
  const pred=Math.hypot((s(p+dp,q)-s(p-dp,q))/.002,(s(p,q+dq)-s(p,q-dq))/.002);
  assert(Math.abs(pred/(sep*distanceErr)-1)<1e-7);
  const sigAngle=rad*(r.ra_error_a+r.ra_error_b+r.dec_error_a+r.dec_error_b)/3.6e6;
  const anyCov=sep*500*(r.parallax_error_a/p**2+r.parallax_error_b/q**2)+dmean*sigAngle;
  assert(anyCov/projected<.05);
  selected.push({observed:distanceErr/projected,relative:distanceErr/Math.max(pred,.05*projected)});
}
const sorted=key=>selected.map(r=>r[key]).sort((a,b)=>a-b);
const slots=key=>{const s=sorted(key); return [s[0],s[28],s[56]]};
assert.equal(selected.length,57);
assert(Math.abs(slots('relative')[1]-356.979)<.002);
console.log('57 retained; min/median/max released sigma / observed separation:',slots('observed'));
console.log('57 retained; min/median/max released sigma / corrected sigma:',slots('relative'));
