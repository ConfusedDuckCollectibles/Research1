
"use strict";
const p=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(p),m=x=>(x%p+p)%p;
const bs=x=>1<<x, FULL=(1<<17)-1, mask=S=>S.reduce((z,t)=>z|bs(t),0), un=b=>P.filter(x=>b&bs(x));
const iv=F.map(x=>x?F.find(y=>x*y%p===1):0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
function req(t,s){if(!t)throw Error(s)}
const canv=new Int32Array(1<<17);
const theta=[];
for(let a=1;a<=16;a++)for(const b of F)theta.push(F.map(x=>m(a*x+b)));
const n=12;
for(let u=0;u<=FULL;u++)if(pop[u]===n&&!canv[u]) {
 const D=un(u);
 const o=new Set(theta.map(A=>mask(D.map(x=>A[x])))),c=Math.min(...o);
 o.forEach(x=>canv[x]=c);
}
const domains=Array.from(new Set(canv)).filter(Boolean).sort((a,b)=>a-b);
req(canv.reduce((a,r)=>a+(r!==0),0)===6188&&domains.length===25,"all 12 domains");
const masks=[131391,131543,131943],rows=[];
for(const Q of masks){
 req(pop[Q]===8&&Q&bs(p),"marked mask with infinity");
 const forbid=un(Q),allowed=F.filter(s=>!(Q&bs(s)));
 let visits=0;
 const out=[];
 for(const dom of domains){
  const x=un(dom),ys=[0];
  const slope=(k,a,i,b)=>m((b-a)*iv[m(x[i]-x[k])]);
  const pad=x.map((u,i)=>x.map((v,j)=>F.map(yy=>mask(allowed.map(t=>m(yy+t*(u-v)))))));
  function go(i) {
   visits++;
   if(i===n){
    const actual=mask(x.flatMap((a,l)=>x.slice(l+1).map((b,s)=>slope(l,ys[l],l+s+1,ys[l+s+1]))));
    req(actual===mask(allowed),"shape realizes all ten allowed slopes");
    const marks=forbid.map(s=>{
     const Z=mask(x.map((u,i)=>s===p?u:m(ys[i]-s*u)));
     req(pop[Z]===12&&canv[Z],"projection must be 12 distinct values");
     return [s,canv[Z], FULL^canv[Z]];
    });
    out.push({dom,x,y:ys.slice(),marks});
    return;
   }
   let t=FULL;
   for(let j=0;j<i;j++)t&=pad[i][j][ys[j]];
   for(const y of un(t)){
    const counts=new Uint8Array(17);
    if(ys.some((v,j)=>++counts[slope(j,v,i,y)]>=4)) continue;
    ys.push(y);go(i+1);ys.pop();
   }
  }
  go(1);
 }
 rows.push({Q,forbid,allowed,visits,out});
}
req(rows.map(r=>r.out.length).join(",")==="1,4,6","all 11 shapes");
const count={};
for(const g of rows)for(const s of g.out)for(const [, , z] of s.marks)count[z]=(count[z]||0)+1;
req(JSON.stringify(count)==='{"115456":8,"115720":16,"116740":8,"116744":8,"122944":24,"123008":8,"123136":8,"126976":8}',"all 88 marks");
globalThis.result={rawDomains:6188,orbitDomains:domains.length,markedHistogram:count,rows};
console.log(JSON.stringify(globalThis.result,null,2));
