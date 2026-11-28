"use strict";
// Direct meet-in-the-middle exact reconstruction. No author fixtures used.
const p=17,F=Array.from({length:p},(_,i)=>i),M=x=>(x%p+p)%p;
const inv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
const assert=(x,s)=>{if(!x)throw Error(s);};
const sq=x=>x*x, pw=(x,j)=>j===0?1:M(x*pw(x,j-1));
function cat(d,maxV){
 const C=F.map(()=>F.map(()=>[]));let least=1e5, raw=0;
 for(const a of F.slice(1))for(const b of (d===4?F:[0]))for(const c of (d===2?[0]:F))for(const t of F){
  let pop=0,v=0,g=F.map(x=>M(a*pw(x,d)+b*pw(x,2)+c*x+t));
  for(const z of g){pop+=z;v+=sq(z-9);}if(pop!==153)continue;
  least=Math.min(least,v);if(v>maxV)continue;
  raw++;C[a][b].push([c,t,v]);
 }
 return {C,least,raw};
}
const C2=cat(2,1224),C3=cat(3,544),C4=cat(4,544);
assert([C2.least,C3.least,C4.least].join(",")==="272,204,136","variance minima");
const ws=S=>S.map(x=>inv[S.reduce((v,y)=>y===x?v:M(v*(x-y)),1)]);
const feasible=(S,H)=>F.every(x=>F.every(y=>{
 let q=0;for(let i=0;i<S.length;i++){
  const t=M(y-S[i]*x);
  const b=H[i];
  q+=M(b.reduce((s,a,j)=>M(s*t+a),0));
 }
 return q===9*(S.length-1)||q===9*(S.length-1)+17;
}));
function split(options,S,callback){
 // Each option [coefficient vector, integer variance]. Its linear
 // and constant coefficients are the last two entries.
 const n=S.length,k=Math.floor(n/2);
 const minimum=options.map(R=>R.reduce((s,x)=>Math.min(s,x[1]),1e5));
 if(minimum.reduce((u,v)=>u+v,0)>1224)return;
 const code=(v,a,b,c)=>((v*17+M(a))*17+M(b))*17+M(c);
 function table(lo,hi,target){
  const H=[];const spare=Array(hi+1).fill(0);
  for(let i=hi-1;i>=lo;i--)spare[i]=minimum[i]+spare[i+1];
  function go(i,v,a,b,c){
   if(i===hi){target(v,a,b,c,H);return;}
   for(const [P,var0] of options[i])if(v+var0+spare[i+1] <=1224-(minimum.reduce((z,v,j)=>z+(j<lo||j>=hi?v:0),0))){
     H.push(P);const s=P[P.length-2];go(i+1,v+var0,a+s,b+s*S[i],c+P[P.length-1]);H.pop();
   }
  }
  go(lo,0,0,0,0);
 }
 const T=new Map();
 table(0,k,(v,a,b,c,H)=>{const x=code(v,a,b,c);if(!T.has(x))T.set(x,[]);T.get(x).push(H.slice());});
 table(k,n,(v,a,b,c,H)=>{for(const R of T.get(code(1224-v,-a,-b,9*(n-1)-c))??[])callback(R.concat(H));});
}
const S6=[0,3,4,5,6,9],W6=ws(S6), quartic=[];
for(const L of [1,3,9,10]){
 const sols=[];let even=0;
 const lead=W6.map(w=>M(w*L));
 for(const q0 of F)for(const q1 of F)for(const q2 of F){
  const lists=S6.map((s,i)=>{
   const A=lead[i],B=M(W6[i]*(q0+q1*s+q2*s*s));
   return C4.C[A][B].map(([C,D,v])=>[[A,0,B,C,D],v]);
  });
  split(lists,S6,P=>{even++;if(feasible(S6,P))sols.push(P);});
 }
 quartic.push({L,even,sols});
}
assert(quartic.map(r=>r.sols.length).join(",")==="72,24,32,48","quartic counts");
const cubic5=[];
for(const s of [4,5,6,10]){
 const S=[0,1,2,3,s],W=ws(S),lead=W.map(w=>M(w*inv[W[0]])),sols=[];
 const lists=lead.map(a=>C3.C[a][0].filter(x=>x[2]<=408).map(([c,d,v])=>[[a,0,c,d],v]));
 let even=0;
 // Independent 2+3 join enforces the two linear coefficient constraints
 // and directly selects centered constant ties of the needed variance.
 split(lists,S,P=>{even++;if(feasible(S,P))sols.push(P);});
 cubic5.push({S,even,sols});
}
assert(cubic5.map(r=>r.sols.length).join(",")==="0,2,0,0","cubic five counts");
console.log(JSON.stringify({minimum:[C2.least,C3.least,C4.least], quartic,cubic5},null,2));
