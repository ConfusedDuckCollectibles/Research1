'use strict';
const {readFileSync}=require('node:fs');
const read=p=>readFileSync(p,'utf8');
const rows=p=>read(p).trim().split(/\r?\n/);
const c=299792.458;
const tab=read('2509.09665v3.html').split('<table id="A4.T4.3"')[1].split('</table>')[0].split('<tbody')[1];
const hosts=new Map();
for(const m of tab.matchAll(/<tr\b[^>]*>([\s\S]*?)<\/tr>/g)){
 const cells=[...m[1].matchAll(/<t[dh]\b[^>]*>([\s\S]*?)<\/t[dh]>/g)].map(x=>x[1]);
 const val=x=>cells[x].replace(/<[^>]+>/g,'').trim();
 const v=x=>Number(cells[x].match(/alttext="([+-]?\d+)_/)[1]);
 hosts.set(val(0),[+val(3),v(5),v(6)]);
}
if(hosts.size!==35)throw Error('Unexpected host table');
const ids=new Map(rows('calib.dat').slice(1,43).map(l=>{const [,host,sn]=l.trim().split(/\s+/);return[sn.toLowerCase(),host]}));
const [header,...body]=rows('file-4');
const keys=header.split(/\s+/);
const col=Object.fromEntries(keys.map((a,i)=>[a,i]));
const all=body.map((a,i)=>({a:a.trim().split(/\s+/),i}));
const field=(o,k)=>o.a[col[k]];
const locals=[],hf=[];
for(const o of all){
 const id=field(o,'CID').toLowerCase().replace(/_(anu|comb)$/,'');
 if(+field(o,'IS_CALIBRATOR')){
  const n=ids.get(id);if(hosts.has(n))locals.push({...o,host:n});
 }else if(+field(o,'USED_IN_SH0ES_HF'))hf.push(o);
}
if(locals.length!==73||hf.length!==277||new Set(locals.map(o=>o.host)).size!==35)throw Error('Unexpected cohort');
const flat=Float64Array.from(read('Pantheon%2BSH0ES_STAT%2BSYS.cov').trim().split(/\s+/),Number);
const N=flat[0],sel=[...locals,...hf],B=locals.length;
if(N!==all.length||flat.length!==1+N*N)throw Error('Unexpected covariance');
const integrate=z=>{
 const f=x=>1/Math.sqrt(.3153*(1+x)**3+.6847), n=32;
 let r=f(0)+f(z);for(let i=1;i<n;i++)r+=(i%2?4:2)*f(z*i/n);return r*z/(3*n);
};
function solve(A,Y){
 A=A.map((row,i)=>[...row,...Y[i]]);
 const n=A.length;
 for(let i=0;i<n;i++){
  const div=A[i][i]; if(!(div>0))throw Error('bad pivot');
  for(let j=i+1;j<n;j++){
   let q=A[j][i]/div;
   for(let k=i+1;k<A[j].length;k++)A[j][k]-=q*A[i][k];
   A[j][i]=0;
  }
 }
 const x=Array(n);
 for(let i=n-1;i>=0;i--){
  x[i]=A[i].slice(n);
  for(let j=i+1;j<n;j++)for(let k=0;k<x[i].length;k++)x[i][k]-=A[i][j]*x[j][k];
  x[i]=x[i].map(v=>v/A[i][i]);
 }
 return x;
}
function run(sigma,model){
 const zs=sel.map(o=>{
  if(!o.host)return +field(o,'zHD');
  const [cz,mc,c15]=hosts.get(o.host);return (cz-(model===1?mc:c15))/(c+(model===1?mc:c15));
 });
 const b=zs.map((z,i)=>+field(sel[i],'m_b_corr')-5*Math.log10(integrate(z)*(1+ +field(sel[i],'zHEL'))));
 const J=zs.map(z=>5*sigma/(Math.log(10)*c*z));
 const CC=sel.map((o,i)=>sel.map((r,j)=>flat[1+o.i*N+r.i]+(o.host&&o.host===r.host?J[i]*J[j]:0)));
 const Y=b.map((v,i)=>[v,+(i<B),+(i>=B)]);
 const X=solve(CC,Y), U=[X.slice(0,B),X.slice(B)].map(xx=>xx.reduce((a,b)=>a.map((v,j)=>v+b[j]),[0,0,0]));
 const [a,bh]=solve(U.map(r=>r.slice(1)),U.map((r,i)=>[r[0],i===0?1:-1]));
 const delta=a[0]-bh[0],se=Math.sqrt(a[1]-bh[1]);
 return {sigma,model,delta,se,Z:delta/se};
}
const results=[run(0,1),run(172.5,1),run(216.6,2)];
for(const [i,z] of results.entries()){
 const t=[3.872981,1.142586,0.68282958][i]; if(Math.abs(z.Z-t)>5e-6)throw Error('Primary replay mismatch '+JSON.stringify(z));
}
console.log(JSON.stringify(results,null,2));
