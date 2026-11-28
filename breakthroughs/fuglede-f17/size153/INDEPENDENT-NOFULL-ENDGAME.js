"use strict";
const F=Array.from({length:17},(_,i)=>i), m=x=>(x%17+17)%17;
const G=[];
for(let a=1;a<17;a++)for(const c of F){
 const f=F.map(x=>m(a*x*x+c));
 if(f.reduce((a,b)=>a+b)!==153||f.some(x=>x>15))continue;
 G.push([a,c,Math.max(...f),f.reduce((u,v)=>u+(v-9)**2,0)]);
}
if(G.length!==32||G.some(v=>v[2]!==15))throw Error("quadratic endgame");
// Variance 306 derives from the opposite Wang shadow, not from an arbitrary cap-15 quadratic.
const C=(a,b)=>b===2?a*(a-1)/2:a;
const rv=42840/306,N=307,used=rv*4,rest=rv*18-used,n=N-rv,x=rest%n,y=n-x,t=(rest-x)/n;
const lower=rv*C(4,2)+x*C(t+1,2)+y*C(t,2), actual=C(rv,2);
if(rv!==140||t!==11||lower!==11378||actual!==9730||lower<=actual)throw Error("projective obstruction");
console.log(JSON.stringify({G,rv,n,t,x,y,lower,actual}));
