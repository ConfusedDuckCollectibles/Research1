"use strict";
const F=Array.from({length:17},(_,i)=>i),P=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>m(x*y)===1)??0);
const mask=A=>A.reduce((z,x)=>z|1<<x,0), vals=(b,S=F)=>S.filter(x=>b&(1<<x)),sum=A=>A.reduce((a,b)=>a+b,0);
const pop=new Uint8Array(1<<18);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);
const check=(x,s)=>{if(!x)throw Error(s);};
function projective(){
 const g=[P.map(x=>x===17?17:m(x+1)),P.map(x=>x===17?17:m(3*x)),P.map(x=>x===17?0:x===0?17:iv[x])];
 const used=new Uint8Array(1<<18),R=[];
 for(let x=0;x<used.length;x++)if(pop[x]===6&&!used[x]){
  const line=[x];used[x]=1;
  for(let i=0;i<line.length;i++)for(const p of g){
   const t=mask(vals(line[i],P).map(s=>p[s]));if(!used[t]){used[t]=1;line.push(t);}
  }
  R.push({S:vals(Math.min(...line.filter(t=>t<1<<17))),size:line.length});
 }
 check(R.length===10&&sum(R.map(x=>x.size))===18564,"PGL coverage");
 return R;
}
function affine(){
 const U=(1<<17)-1,seen=new Uint8Array(1<<17),R=[];
 for(let b=0;b<=U;b++)if(pop[b]===6&&!seen[b]){
  const Z=vals(b);R.push(Z);
  for(const a of F.slice(1))for(const c of F)seen[mask(Z.map(x=>m(a*x+c)))]=1;
 }
 check(R.length===49,"marked root orbit");
 return R;
}
const M=F.map(t=>F.slice(0,5).map(i=>m(t**i)));
function profiles(){
 const C3=Array.from({length:17},()=>[]),C4=Array.from({length:17},()=>Array.from({length:17},()=>[]));
 let n2=0,n3=0,n4=0;
 for(const a of F.slice(1))for(const c of F){
  const g=M.map(t=>m(a*t[2]+c));
  if(g.every(x=>x<=12)&&sum(g)===102)n2++;
 }
 for(const a of F.slice(1))for(const b of F)for(const c of F){
  const g=M.map(t=>m(a*t[3]+b*t[1]+c));
  if(g.every(x=>x<=12)&&sum(g)===102){n3++;C3[a].push({a,b,c,g});}
 }
 for(const a of F.slice(1))for(const b of F)for(const c of F)for(const d of F){
  const g=M.map(t=>m(a*t[4]+b*t[2]+c*t[1]+d));
  if(g.every(x=>x<=12)&&sum(g)===102){n4++;C4[a][b].push({a,b,c,d,g});}
 }
 check(n2===0&&n3===32&&n4===368,"centered profile census");
 return {C3,C4,n2,n3,n4};
}
const {C3,C4,n2,n3,n4}=profiles();
const sizes={cubic:{prefix:0,local:0,modular:0,positive:0},quartic:{prefix:0,local:0,modular:0,positive:0}},pos=[];
const W=S=>S.map(s=>iv[S.reduce((q,t)=>s===t?q:m(q*(s-t)),1)]);
const key=(a,b,c)=>289*m(a)+17*m(b)+m(c);
function test(S,R,stage,gauge){
 sizes[stage].modular++;
 const I=[];
 for(const x of F)for(const y of F){
  const z=sum(R.map((p,i)=>p.g[m(y-S[i]*x)]))-30;
  if(z!==0&&z!==17&&z!==34)return;
  I.push(z/17);
 }
 check(sum(I)===102,"mass");
 for(const s of P){
  const g=Array(17).fill(0);
  for(const x of F)for(const y of F)g[s===17?x:m(y-s*x)]+=I[17*x+y];
  const i=S.indexOf(s);
  check(i<0?g.every(v=>v===6):g.every((v,j)=>v===R[i].g[j]),"reprojection");
 }
 sizes[stage].positive++;
 pos.push({S,stage,gauge,doubles:I.filter(x=>x===2).length,word:I.join(""),peaks:R.map(p=>Math.max(...p.g))});
}
function join(S,A,stage,gauge){
 if(A.some(z=>!z.length))return;
 sizes[stage].prefix++;
 const H=new Map(),t=[];
 function run(i,end,aa,bb,cc,fn){
  if(i===end){fn(aa,bb,cc,t);return;}
  for(const p of A[i]){t.push(p);run(i+1,end,aa+p.c1,bb+S[i]*p.c1,cc+p.c0,fn);t.pop();}
 }
 run(0,3,0,0,0,(a,b,c,R)=>{
  const id=key(a,b,c);if(!H.has(id))H.set(id,[]);H.get(id).push(R.slice());
 });
 sizes[stage].local+=A.reduce((p,q)=>p*q.length,1);
 run(3,6,0,0,0,(a,b,c,R)=>{
  for(const L of H.get(key(-a,-b,30-c))??[])test(S,L.concat(R),stage,gauge);
 });
}
for(const {S} of projective())for(const l of [1,3,9,10]){
 const p=W(S);
 for(const a of F)for(const b of F)for(const c of F){
  const A=S.map((s,i)=>C4[m(l*p[i])][m(p[i]*(a+b*s+c*s*s))]);
  if(A.some(x=>!x.length))continue;
  join(S,A.map(x=>x.map(g=>({...g,c1:g.c,c0:g.d}))),"quartic",[l,a,b,c]);
 }
}
for(const S of affine()){
 const p=W(S);
 for(const l of F){
  const A=S.map((s,i)=>{
   const u=m(l*s*s*iv[3]);
   return C3[p[i]].map(g=>({g:F.map(t=>g.g[m(t+u)]),
    c1:m(g.b+3*g.a*u*u),c0:m(g.c+g.b*u+g.a*u*u*u)}));
  });
  join(S,A,"cubic",[l]);
 }
}
console.log(JSON.stringify({n2,n3,n4,sizes,pos},null,2));
