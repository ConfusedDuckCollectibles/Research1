"use strict";
const C=n=>n*(n-1)/2;
function bound(n,a,b){
 const m=307-a-b,I=18*n-3*a-4*b, f=Math.floor(I/m), z=I-f*m;
 if(!(m>0&&I>=0&&0<=z&&z<m))throw Error("invalid balanced inputs");
 return 3*a+6*b+(m-z)*C(f)+z*C(f+1)-C(n);
}
let seen=0, min=Infinity, examples=[];
for(let P=0;P<=35;P++)for(let Q=0;P+Q<=35;Q++)for(let X=0;3*X+12*(P+Q)<=420;X++){
 const t=420-3*X-12*(P+Q);
 if(t%4)continue;
 const Y=t/4;
 const E=bound(X+Y+4*P+3*Q,Y+4*Q,X+3*P),A=bound(X+Y+4*Q+3*P,Y+4*P,X+3*Q);
 ++seen;
 if(Math.max(E,A)<min){min=Math.max(E,A);examples=[];}
 if(Math.max(E,A)===min)examples.push([X,Y,P,Q,E,A]);
}
if(seen!==8436||min!==224)throw Error("joint pair census");
console.log(JSON.stringify({seen,min,examples}));
