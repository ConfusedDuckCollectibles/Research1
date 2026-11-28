"use strict";
const F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17;
const requireTruth=(q,msg)=>{if(!q)throw Error(msg);};
// Conventions the accompanying proof establishes: after a PGL frame and
// excluding the two points at infinity by distinctness, u,v in F17\{0,1}.
const U=F.slice(2), hist={};let distinct=0;
for(const u of U)for(const v of U){
 const q=[m(u*v-1),m(u*v-u-v)];
 // The other two not-automatic transversals duplicate these determinants.
 const k=8+2*q.filter(x=>!x).length;hist[k]=(hist[k]??0)+1;distinct++;
}
const roots=F.filter(u=>!m(u*u-u+1));
requireTruth(distinct===225&&hist[8]===195&&hist[10]===30&&roots.length===0,"Hesse obstruction");
// At k>=4, the degree-j moment factor argument gives degree<=1 profiles.
const rq=42840/408, right=4*rq/3;
const nLines=307-right, incidence=rq*18-right*3;
const low=Math.floor(incidence/nLines), up=incidence-low*nLines;
const bin=x=>x*(x-1)/2;
const highPairs=(nLines-up)*bin(low)+up*bin(low+1);
requireTruth(rq===105&&right===140&&incidence===1470&&highPairs===5748&&bin(rq)===5460,"pair bound");
const product=Array.from({length:15},(_,k)=>Array.from({length:17},(_,j)=>m(F.reduce((s,t)=>{let p=1;for(let i=0;i<j+k;i++)p=p*t%17;return s+p;},0))));
requireTruth(product.every((row,k)=>row.every((x,j)=>x===(j+k===16?16:0))),"population moments");
console.log(JSON.stringify({hesse:{distinct,hist,roots},incidence:{rq,right,incidence,low,lowN:nLines-up,highN:up,highPairs,total:bin(rq)},momentDegrees:{min:0,max:14,profile:1}}));
