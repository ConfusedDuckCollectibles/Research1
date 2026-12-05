// Independent arithmetic cross-check. Run on the CSV extracted from the cited ZIP.
import fs from 'node:fs';
import { createHash } from 'node:crypto';
const bytes = fs.readFileSync(process.argv[2]);
if (createHash('sha256').update(bytes).digest('hex') !==
  'f471f15598dbcac0e449543e34ded9b1ab2e2a78d27b1760579a830af7a6fcae')
  throw Error('Unexpected CSV fingerprint');
const data = bytes.toString().trimEnd().split(/\r?\n/).slice(1)
  .map(l=>l.split(','));
const rows = data.filter(r=>r[0]>='2015-08-13' && +r[8]>120);
if (data.length!==4236 || rows.length!==442) throw Error('Unexpected counts');
for(const [i, scale, target, step] of [[2,1e4,2.59,.01],[4,1,2214,1],[6,1,392,1]]) {
  let sx=0, ee=0, s0=0, s1=0, s2=0;
  for(const r of rows) {
    const x=Number(r[i])*scale, e=Number(r[i+1])*scale, h=1/(e*e);
    sx+=x; ee+=e*e; s0+=h; s1+=h*x; s2+=h*x*x;
  }
  const mu=Math.min(Math.max(s1/s0,target-step/2),target+step/2);
  const bound=Math.sqrt((s2-2*mu*s1+mu*mu*s0)/(s0*s2-s1*s1));
  console.log({column:i,mean:sx/rows.length,se:Math.sqrt(ee)/rows.length,lowerBound:bound});
}
