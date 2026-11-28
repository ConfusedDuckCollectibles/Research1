'use strict';
// Usage: node compare.cjs ORIGINAL.cjs INDEPENDENT.cjs
const fs=require('node:fs'),[a,b]=process.argv.slice(2).map(p=>fs.readFileSync(p,'utf8'));
const old=a.slice(0,a.indexOf("console.log(JSON.stringify({k:'pre'"));
const A=Function(old+"\nreturn {Q:FQ,cnt:checked,records,pairs:X.flatMap(x=>Y.filter(y=>N[x.M][y.M]).map(y=>x.C.join(',')+';'+y.C.join(',')))};")();
const fresh=b.slice(0,b.indexOf("function gaussian("));
const B=Function(fresh+"\nreturn {Q,orbits:catDomains,affineCheck:(g)=>orbit(bs(U^g)),pair:prep().pairs.map(([x,y])=>x.c.join(',')+';'+y.c.join(','))};")();
const equal=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
if(!equal(A.Q,B.Q))throw Error('literal Q15 differs');
let count=0;
for(let i=0;i<A.records.length;i++)for(let j=0;j<2;j++){
 const x=A.records[i][j+1].map(B.affineCheck).sort((a,b)=>a-b),y=B.orbits[i][j].slice().sort((a,b)=>a-b);
 if(!equal(x,y))throw Error('exact local support orbits differ');count+=x.length;
}
if(!equal(A.pairs.sort(),B.pair.sort()))throw Error('exact heavy profile pairs differ');
console.log(JSON.stringify({exactLocalAllowedOrbits:count,exactHeavyPolyPairs:A.pairs.length,sourceLocalRowMemoCells:A.cnt}));
