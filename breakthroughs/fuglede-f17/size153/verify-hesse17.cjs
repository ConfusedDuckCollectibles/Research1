'use strict';
const M=x=>(x%17+17)%17,zero=[0,0,0];
const cross=(a,b)=>[M(a[1]*b[2]-a[2]*b[1]),M(a[2]*b[0]-a[0]*b[2]),M(a[0]*b[1]-a[1]*b[0])];
const scale=v=>{let a=v.find(x=>x);if(a===undefined)return null;let q=1;while(M(q*a)!==1)q++;return v.map(x=>M(x*q));};
const col=(a,b,c)=>M(cross(a,b).reduce((s,v,i)=>s+v*c[i],0))===0;
let F=[0,1,2],mod3=x=>(x%3+3)%3,t=[];
for(let a of F){t.push(F.map(b=>3*a+b));t.push(F.map(b=>3*b+a));for(let s of [1,2])t.push(F.map(b=>3*b+mod3(a+s*b)));}
if(t.length!==12||new Set(t.flatMap(v=>[[v[0],v[1]],[v[0],v[2]],[v[1],v[2]]].map(x=>x.sort((a,b)=>a-b).join(',')))).size!==36)throw Error("STS");
let all=[...Array.from({length:17},(_,i)=>[i,0,1]),[1,0,0]].slice(2);
let bet=[...Array.from({length:17},(_,i)=>[0,i,1]),[0,1,0]].slice(2);
const a=[0,0,1],b=[1,0,1],c=[0,1,1],d=[1,1,1],e=scale(cross(cross(a,d),cross(b,c)));
const yc=cross(c,d),xb=cross(b,d);
let cases=0,distinct=0,zeros=0,hist={};
for(let f of all)for(let g of bet){
 cases++;let h=scale(cross(cross(f,e),yc)),i=scale(cross(cross(g,e),xb));
 if(!h||!i)continue;
 let P=[a,c,g,b,d,i,f,h,e];if(new Set(P.map(x=>scale(x).join(','))).size!==9)continue;
 distinct++;const k=t.reduce((a,[i,j,k])=>a+col(P[i],P[j],P[k]),0);hist[k]=(hist[k]||0)+1;
 if(k===12)zeros++;
}
if(zeros)throw Error("Hesse");
console.log(JSON.stringify({cases,distinct,hist,embeddings:zeros}));
