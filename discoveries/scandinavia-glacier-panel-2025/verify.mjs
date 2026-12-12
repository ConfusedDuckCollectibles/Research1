// Independent integer-mm check. Run: node verify.mjs
import fs from 'node:fs';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
const id=[317,290,2296,302,300,299,298,342,334,332,1461,323];
const mm=s=>Math.round(Number(s)*1000);
const sum=x=>x.reduce((a,b)=>a+b,0);
const raw=execFileSync('unzip',['-p','wgms.zip','data/mass_balance.csv'],{encoding:'utf8',maxBuffer:64*1024*1024});
const map=new Map(raw.trim().split(/\r?\n/).slice(1).map(l=>l.split(',',17)).filter(a=>id.includes(+a[2])&&+a[4]>=2015&&a[16]).map(a=>[a[4]+'-'+a[2],mm(a[16])]));
const yearly=[];
for(let y=2015;y<=2025;y++){
 const r=id.map(i=>map.get(y+'-'+i));
 assert(r.every(Number.isInteger));
 yearly.push(sum(r.slice(6))-sum(r.slice(0,6))); // six-glacier-sum difference, integer mm
}
assert.equal(sum(yearly.slice(0,9)),3606);
assert.equal(sum(yearly.slice(0,10)),-8415);
assert.deepEqual(yearly.slice(0,10).map((x,i)=>[x,i+2015]).filter(([x])=>-8415-x>0).map(([,y])=>y),[2024]);
assert.equal(yearly[9],-12021);
assert.equal(yearly[10],2971);
const norway=[-2400,60,-330,-470,-850,-1540,640,-1230];
const ntext=fs.readFileSync('nve25.txt','utf8').replaceAll('−','-');
const lines=ntext.slice(ntext.indexOf('Summary of results from mass balance measurements performed in Norway in 2025')).split('\n').slice(0,28);
const nveTest=/^(Ålfotbreen|Nigardsbreen|Rembesdalskåka|Storbreen|Hellstugubreen|Gråsubreen|Engabreen|1996-25)\s/;
assert.deepEqual(lines.map(l=>l.trim()).filter(l=>nveTest.test(l)).map(l=>{
 const t=l.replace(/\d+\)/g,'').split(/\s+/); return mm(t[t[0]==='1996-25'?7:9]);
}),norway);
const sw=[];
for(const s of ['rivgojiehkki','rabot','storglaciaren','marma']){
 const f=fs.readFileSync(s+'.csv','utf8').trim().split(/\r?\n/);
 const [a,b]=f.slice(-2).map(l=>l.split(','));
 assert.equal(b[0],'2025');
 const [w,su,reported,total]=b.slice(1).map(mm);
 if(s==='rivgojiehkki'){assert.equal(w+su,-reported); assert.equal(total-mm(a[4]),w+su);}
 else assert.equal(w+su,reported);
 if(s==='marma')assert.equal(-total-mm(a[4]),reported);
 sw.push(w+su);
}
assert.equal(sum([...norway.slice(6),...sw])-sum(norway.slice(0,6)),3031);
console.log('Separate mm replay: 2024 gap -2.0035 m, updated 2025 gap +0.5051667 m; both Swedish sign checks passed.');
