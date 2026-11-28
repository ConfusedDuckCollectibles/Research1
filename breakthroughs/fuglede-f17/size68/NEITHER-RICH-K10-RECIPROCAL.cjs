"use strict";
// Full planar section test for spectral size 68.
const p=17,I=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(I),m=x=>(x%p+p)%p;
const B=x=>1<<x,U=(1<<p)-1,ux=b=>P.filter(x=>b&B(x)), mask=t=>t.reduce((q,x)=>q|B(x),0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const iv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
const assert=(x,s)=>{if(!x)throw Error(s);};
const permutations=[
 P.map(x=>x===I?I:m(x+1)),P.map(x=>x===I?I:m(x*3)),P.map(x=>x===I?0:x===0?I:iv[x])
];
const gauge=B(0)|B(1)|B(I);
function reps(k){
 const done=new Uint8Array(1<<18),out=[];
 for(let j=0;j<done.length;j++)if(!done[j]&&pop[j]===k){
  const Q=[j];done[j]=1;
  for(let i=0;i<Q.length;i++){
   const S=ux(Q[i]);for(const v of permutations){const n=mask(S.map(x=>v[x]));
     if(!done[n]){done[n]=1;Q.push(n);}}
  }
  const g=Q.filter(q=>(q&gauge)===gauge).sort((a,b)=>a-b)[0];
  assert(g,"projective triple normalization");
  out.push({g,k,rawCount:Q.length,compat:Q.includes(mask([0,3,4,5,6,9]))});
 }
 return out;
}
function gate(g,n,cap,t){
 const allow=F.filter(s=>!(g&B(s))),h=new Int8Array(n).fill(-1);h[0]=0;
 const deltas=t.map(a=>t.map(b=>m(a-b)));
 // Distinct x makes vertical automatically absent. Check all prior pairs.
 const A=F.map(d=>F.map(y=>mask(allow.map(s=>m(y+d*s)))));
 let nodes=0,complete=0,first,heights=[];
 function dfs(filled){
  nodes++;
  if(filled===n){complete++;if(!first)first=Array.from(h);heights.push(Array.from(h));return;}
  let wh=-1,opts=0,best=18;
  for(let i=1;i<n;i++)if(h[i]<0){
   let a=U;
   for(let j=0;j<n&&a;j++)if(h[j]>=0)a&=A[deltas[i][j]][h[j]];
   if(!a)return;
   if(pop[a]<best){best=pop[a];opts=a;wh=i;}
  }
  const tape=new Uint8Array(p);
  for(let a=opts;a;a&=a-1){
   const y=31-Math.clz32(a&-a);let ok=true;
   tape.fill(0);
   for(let j=0;j<n;j++)if(h[j]>=0){
    const s=m((y-h[j])*iv[deltas[wh][j]]);
    if(++tape[s]===cap){ok=false;break;}
   }
   if(!ok)continue;
   h[wh]=y;dfs(filled+1);h[wh]=-1;
  }
 }
 dfs(1);return {g,n,cap,nodes,complete,first,heights};
}


function domains(n){
 const seen=new Set(),out=[];
 for(let s=0;s<=U;s++)if(pop[s]===n&&!seen.has(s)){
  const t=F.filter(x=>s&B(x)),orb=new Set();
  for(let a=1;a<p;a++)for(let b=0;b<p;b++)orb.add(mask(t.map(x=>m(a*x+b))));
  orb.forEach(z=>seen.add(z));out.push({t,sz:orb.size});
 }
 return out;
}
const models=[{"g":131263,"s":3,"peak":10,"T":[0,1,4,8,10,11,14,16],"Q":[1,2,15,16,23,27,29,33,35,38,48,50,56,58,62,66,70,74,75,83,86,90,95,101,103,111,112,116,120,122,123,129,144,147,148,149,157,158,159,162,177,183,184,186,190,194,195,203,205,211,216,220,223,231,232,236,240,244,248,250,256,258,268,271,273,277,279,283],"i":5,"rows":[{"u":8,"a":0,"n":10,"C":3951,"valid":true},{"u":10,"a":0,"n":10,"C":3951,"valid":true}]},{"g":131311,"s":1,"peak":10,"T":[0,1,4,6,8,9,11,16],"Q":[2,6,11,15,18,19,27,31,35,37,38,40,54,56,60,65,70,71,72,81,86,89,90,91,106,107,110,116,122,126,132,135,138,139,142,145,161,164,167,168,171,174,180,184,190,196,199,200,215,216,217,220,225,234,235,236,241,246,250,252,266,268,269,271,275,279,287,288],"i":7,"rows":[{"u":1,"a":0,"n":10,"C":7855,"valid":true},{"u":16,"a":6,"n":10,"C":5103,"valid":true},{"u":16,"a":11,"n":10,"C":5103,"valid":true}]},{"g":131295,"s":1,"peak":10,"T":[0,1,4,8,9,10,11,16],"Q":[3,7,10,14,22,26,29,30,35,39,42,43,51,54,61,65,75,76,77,84,86,87,93,100,102,109,114,118,122,123,131,135,139,141,150,151,155,156,165,167,171,175,183,184,187,188,192,197,206,213,219,220,222,229,230,231,238,241,245,252,263,264,267,271,276,277,280,284],"i":10,"rows":[{"u":16,"a":6,"n":10,"C":9471,"valid":true},{"u":16,"a":11,"n":10,"C":9471,"valid":true}]},{"g":131295,"s":3,"peak":10,"T":[0,1,4,8,9,10,11,16],"Q":[3,7,10,14,20,24,29,30,34,35,42,45,54,61,62,63,71,74,77,84,95,96,98,99,106,108,109,116,124,131,132,133,141,142,143,150,156,163,164,165,173,174,175,182,190,197,198,200,207,208,210,211,222,229,232,235,243,244,245,252,255,261,264,271,276,277,282,286],"i":11,"rows":[{"u":10,"a":3,"n":10,"C":9471,"valid":true},{"u":10,"a":14,"n":10,"C":9471,"valid":true}]},{"g":131391,"s":3,"peak":9,"T":[0,4,8,9,10,11,14,16],"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288],"i":14,"rows":[]},{"g":132399,"s":1,"peak":9,"T":[0,1,3,4,8,11,13,16],"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285],"i":15,"rows":[]},{"g":131707,"s":1,"peak":11,"T":[0,1,5,6,8,9,13,16],"Q":[1,6,11,16,19,27,29,33,35,36,42,45,54,60,62,65,70,71,77,80,93,96,97,101,106,109,110,114,126,128,131,132,139,141,144,145,161,162,165,167,174,175,178,180,192,196,197,200,205,209,210,213,226,229,235,236,241,244,246,252,261,264,270,271,273,277,279,287],"i":27,"rows":[{"u":9,"a":1,"n":11,"C":5119,"valid":true},{"u":9,"a":16,"n":11,"C":5119,"valid":true}]},{"g":131707,"s":1,"peak":10,"T":[0,1,5,6,8,9,13,16],"Q":[4,7,10,13,19,25,27,30,36,41,45,47,54,58,62,63,71,79,80,81,86,89,95,97,106,112,115,116,121,123,129,132,139,145,149,151,155,157,161,167,174,177,183,185,190,191,194,200,209,211,217,220,225,226,227,235,243,244,248,252,259,261,265,270,276,279,281,287],"i":28,"rows":[{"u":0,"a":4,"n":10,"C":6651,"valid":true},{"u":0,"a":13,"n":10,"C":6651,"valid":true},{"u":9,"a":1,"n":10,"C":7359,"valid":true},{"u":9,"a":7,"n":10,"C":5629,"valid":true},{"u":9,"a":10,"n":10,"C":5629,"valid":true},{"u":9,"a":16,"n":10,"C":7359,"valid":true}]},{"g":131707,"s":1,"peak":10,"T":[0,1,5,6,8,9,13,16],"Q":[1,7,10,16,20,23,24,26,39,42,45,50,51,55,57,63,68,72,74,76,89,90,92,98,103,105,111,118,119,124,126,135,136,137,144,147,153,159,162,169,170,171,180,182,188,195,201,203,208,214,216,217,221,230,232,234,238,243,249,251,256,261,264,267,280,282,283,286],"i":29,"rows":[{"u":13,"a":1,"n":10,"C":7359,"valid":true},{"u":13,"a":7,"n":10,"C":5629,"valid":true},{"u":13,"a":10,"n":10,"C":5629,"valid":true},{"u":13,"a":16,"n":10,"C":7359,"valid":true},{"u":16,"a":7,"n":10,"C":6651,"valid":true},{"u":16,"a":10,"n":10,"C":6651,"valid":true}]},{"g":131707,"s":1,"peak":11,"T":[0,1,5,6,8,9,13,16],"Q":[1,3,14,16,17,20,25,29,42,43,46,50,51,55,63,67,68,69,73,76,94,98,99,100,102,107,111,116,124,125,132,133,137,139,141,148,158,165,167,169,173,174,181,182,187,190,195,199,206,207,208,212,221,230,233,237,238,239,243,251,256,260,263,264,272,277,281,286],"i":30,"rows":[{"u":13,"a":1,"n":11,"C":5119,"valid":true},{"u":13,"a":16,"n":11,"C":5119,"valid":true}]},{"g":131707,"s":3,"peak":10,"T":[0,1,5,6,8,9,13,16],"Q":[3,4,13,14,21,25,26,27,40,47,48,50,59,62,63,65,68,75,81,82,91,94,96,98,102,111,116,117,123,129,133,134,139,145,146,152,154,160,161,167,172,173,177,183,187,189,190,195,208,210,212,215,221,224,225,231,241,243,244,247,256,258,259,266,279,280,281,285],"i":31,"rows":[{"u":1,"a":8,"n":10,"C":6651,"valid":true},{"u":1,"a":9,"n":10,"C":6651,"valid":true},{"u":5,"a":3,"n":10,"C":7359,"valid":true},{"u":5,"a":4,"n":10,"C":5629,"valid":true},{"u":5,"a":13,"n":10,"C":5629,"valid":true},{"u":5,"a":14,"n":10,"C":7359,"valid":true}]},{"g":131707,"s":3,"peak":11,"T":[0,1,5,6,8,9,13,16],"Q":[1,7,10,16,18,23,28,33,36,43,45,47,52,53,60,65,74,76,79,82,92,97,99,101,108,109,114,118,126,127,128,134,143,145,150,151,155,156,161,163,172,178,179,180,188,192,197,198,205,207,209,214,224,227,230,232,241,246,253,254,259,261,263,270,273,278,283,288],"i":32,"rows":[{"u":6,"a":1,"n":11,"C":5119,"valid":true},{"u":6,"a":16,"n":11,"C":5119,"valid":true}]},{"g":131707,"s":3,"peak":11,"T":[0,1,5,6,8,9,13,16],"Q":[2,3,14,15,17,19,22,25,35,40,47,48,51,53,63,66,68,73,74,83,89,91,96,100,102,107,115,118,121,124,133,134,139,142,147,151,155,159,164,167,172,173,182,185,187,188,191,199,206,210,215,217,221,223,232,233,238,240,243,253,258,259,266,271,272,281,284,287],"i":33,"rows":[{"u":5,"a":3,"n":11,"C":5119,"valid":true},{"u":5,"a":14,"n":11,"C":5119,"valid":true}]},{"g":131707,"s":3,"peak":10,"T":[0,1,5,6,8,9,13,16],"Q":[1,5,12,16,17,18,30,33,38,39,45,48,51,53,54,62,71,74,82,84,87,88,97,99,103,110,111,114,119,120,126,128,136,137,143,144,153,162,163,169,170,178,180,186,192,195,196,203,207,209,218,219,222,224,232,235,238,244,252,253,258,261,267,268,272,273,276,288],"i":34,"rows":[{"u":6,"a":1,"n":10,"C":7359,"valid":true},{"u":6,"a":7,"n":10,"C":5629,"valid":true},{"u":6,"a":10,"n":10,"C":5629,"valid":true},{"u":6,"a":16,"n":10,"C":7359,"valid":true},{"u":8,"a":5,"n":10,"C":6651,"valid":true},{"u":8,"a":12,"n":10,"C":6651,"valid":true}]},{"g":132191,"s":1,"peak":10,"T":[0,1,4,7,8,10,11,16],"Q":[2,7,10,15,17,18,20,32,35,39,47,48,51,56,57,66,68,72,73,81,89,93,98,99,104,106,109,114,119,123,128,131,139,141,146,147,159,160,165,167,170,175,178,183,192,197,200,202,207,208,213,217,221,225,233,234,238,240,249,250,258,259,267,271,272,274,286,288],"i":37,"rows":[{"u":8,"a":2,"n":10,"C":12199,"valid":true},{"u":8,"a":7,"n":10,"C":12199,"valid":true},{"u":8,"a":10,"n":10,"C":12199,"valid":true},{"u":8,"a":15,"n":10,"C":12199,"valid":true},{"u":10,"a":2,"n":10,"C":12199,"valid":true},{"u":10,"a":7,"n":10,"C":12199,"valid":true},{"u":10,"a":10,"n":10,"C":12199,"valid":true},{"u":10,"a":15,"n":10,"C":12199,"valid":true}]},{"g":132191,"s":3,"peak":10,"T":[0,1,4,7,8,10,11,16],"Q":[5,6,11,12,23,25,27,29,38,42,43,45,59,60,62,66,74,77,79,83,91,93,96,101,105,111,113,116,123,127,129,133,138,144,147,151,155,159,162,168,173,177,179,183,190,193,195,201,205,210,213,215,223,227,229,232,240,244,246,247,261,263,264,268,277,279,281,283],"i":41,"rows":[{"u":0,"a":6,"n":10,"C":12199,"valid":true},{"u":0,"a":8,"n":10,"C":12199,"valid":true},{"u":0,"a":9,"n":10,"C":12199,"valid":true},{"u":0,"a":11,"n":10,"C":12199,"valid":true},{"u":11,"a":1,"n":10,"C":12199,"valid":true},{"u":11,"a":5,"n":10,"C":12199,"valid":true},{"u":11,"a":12,"n":10,"C":12199,"valid":true},{"u":11,"a":16,"n":10,"C":12199,"valid":true}]}];

function marks(t){
 let K=U;
 for(let a=1;a<p;a++)for(let b=0;b<p;b++)K=Math.min(K,mask(t.map(x=>m(a*x+b))));
 return K;
}
const dom={10:domains(10),11:domains(11)},cache=new Map();
function shapes(g){
 if(cache.has(g))return cache.get(g);
 const r=[],missing=ux(g),d=F.find(s=>!missing.includes(s));
 for(const n of [10,11])for(const {t} of dom[n])for(const h of gate(g,n,4,t).heights){
  const Q=t.map((x,i)=>[m(h[i]-d*x),x]),proj={};
  for(const s of missing.map(x=>x===I?0:iv[m(x-d)])){
   const L=Q.map(([x,y])=>m(y-s*x));
   if(new Set(L).size!==n)throw Error("marked injection");
   proj[s]=marks(L);
  }
  r.push({n,Q,proj});
 }
 cache.set(g,r);return r;
}
const states=models.flatMap((r,i)=>shapes(r.g).map((P,j)=>({i,j,n:P.n,proj:P.proj})));
let live=new Set(states.map((_,i)=>i));const sizes=[live.size], hist=[];
function support(st,s,targets,index){
 const m0=models[st.i],pc=st.proj[s];
 if(pc===undefined)throw Error("unknown mark");
 const allow=targets.map(r=>index.get(r.n+":"+r.C)??new Set());
 if(allow.some(a=>!a.size))return false;
 for(const key of allow[0])if(allow.every(a=>a.has(key))){
  const r=index.get(key);
  if(r.n===st.n&&r.C===pc)return true;
 }
 return false;
}
for(;;){
 const index=new Map();
 for(const stid of live){
  const st=states[stid],r=models[st.i];
  for(let j=0;j<r.rows.length;j++){
   const row=r.rows[j],id="q:"+st.i+":"+j;
   index.set(id,row);
   const k=st.n+":"+st.proj[row.u];
   if(!index.has(k))index.set(k,new Set());
   index.get(k).add(id);
  }
 }
 const next=new Set();
 for(const i of live){
  const st=states[i],r=models[st.i],dirs=[...new Set(r.rows.map(t=>t.u))];
  if(dirs.every(s=>support(st,s,r.rows.filter(t=>t.u===s),index)))next.add(i);
 }
 if(next.size===live.size)break;
 sizes.push(next.size);live=next;
}
for(const q of models){
 const group=[...live].map(u=>states[u]).filter(u=>models[u.i].i===q.i);
 hist.push({i:q.i,mask:q.g,peak:q.peak,initial:shapes(q.g).length,n10:group.filter(v=>v.n===10).length,
     n11:group.filter(v=>v.n===11).length,shapeIds:group.map(v=>v.j)});
}

for(const M of models){
 const rec=[];
 if(M.Q.length!==68||new Set(M.Q).size!==68)throw Error("bad grid");
 for(const s of P)for(const a of F){
  const t=M.Q.flatMap(id=>{
   const x=Math.trunc(id/17),y=id%17;return (s===I?x:m(y-s*x))===a?[s===I?y:x]:[];
  });
  if(t.length>=10)rec.push({u:s,a,n:t.length,C:marks(t),valid:true});
 }
 if(JSON.stringify(rec)!==JSON.stringify(M.rows))throw Error("marked input");
}
const good=hist.filter(h=>h.n10+h.n11);
const Y=models.find(t=>t.i===37),Z=models.find(t=>t.i===41);
const tt=Y.Q.map(id=>{const x=Math.trunc(id/17),y=id%17;return 17*m(4*x+2*y)+m(15*x+13*y);}).sort((a,b)=>a-b);
if(JSON.stringify(tt)!==JSON.stringify(Z.Q))throw Error("linear equivalent pair");
const orth=good.map(v=>({...v,deg:[...new Set(models.find(t=>t.i===v.i).rows.map(r=>r.u))].length}));
if(orth.some(v=>v.deg!==0&&v.deg!==2))throw Error("orthogonal degree");
console.log(JSON.stringify({sizes,hist,orth}));
