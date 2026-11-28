'use strict';const C=(n)=>n*(n-1)/2;
function f(n,a,b){let m=307-a-b,I=18*n-3*a-4*b,j=Math.floor(I/m),r=I-m*j;return 3*a+6*b+(m-r)*C(j)+r*C(j+1)-C(n);}
let cases=0, min=Infinity;
for(let p=0;p<=35;p++)for(let q=0;q<=35-p;q++)for(let x=0;x<=140-4*(p+q);x++){
 let y=(420-12*(p+q)-3*x)/4;if(!Number.isInteger(y)||y<0)continue;
 cases++; min=Math.min(min,Math.max(f(x+y+4*p+3*q,y+4*q,x+3*p),f(x+y+3*p+4*q,y+4*p,x+3*q)));
}
if(cases!==8436||min!==224)throw Error("pairs");
const caps=[1,3].map(a=>Array.from({length:17},(_,c)=>Array.from({length:17},(_,x)=>(a*x*x+c)%17)).filter(P=>P.reduce((s,x)=>s+x,0)===153).map(P=>Math.max(...P)));
if(caps.flat().some(x=>x<=14))throw Error("quadratic");
console.log(JSON.stringify({cases,min,caps}));
