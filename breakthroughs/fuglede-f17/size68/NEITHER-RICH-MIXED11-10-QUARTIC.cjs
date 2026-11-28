"use strict";
const models=[{"i":14,"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}],case4=[{"i":0,"j":4,"p":[33,47,58,81,137,169,225,248,259,273],"sz":2},{"i":0,"j":5,"p":[33,47,81,91,137,169,215,225,259,273],"sz":2},{"i":0,"j":20,"p":[33,47,58,81,91,215,225,248,259,273],"sz":2},{"i":1,"j":7,"p":[63,80,97,130,143,163,176,209,226,243],"sz":2},{"i":1,"j":8,"p":[40,80,88,113,130,176,193,218,226,266],"sz":2}];
const mt=new Uint8Array(4913);
for(let c=0;c<17;c++)for(let b=0;b<17;b++)for(let a=0;a<17;a++)mt[289*c+17*b+a]=(a+272-c*b)%17;
const un=t=>[Math.floor(t/17),t%17];
function linearBasis(R){
 const F=[...Array(17).keys()],mod=x=>(x%17+17)%17,inv=F.map(x=>F.find(y=>mod(x*y)===1)??0);
 const pow=(x,n)=>{let s=1;while(n--)s=mod(s*x);return s};
 const A=[];for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)A.push(R.map(([x,y])=>mod(pow(x,a)*pow(y,b))));
 const piv=[];for(let j=0;j<R.length;j++){
  const k=A.findIndex((a,i)=>i>=piv.length&&a[j]!==0);if(k<0)continue;
  const i=piv.length;piv.push(j);[A[i],A[k]]=[A[k],A[i]];
  const u=inv[A[i][j]];A[i]=A[i].map(x=>mod(x*u));
  for(let k=0;k<A.length;k++)if(k!==i){const q=A[k][j];A[k]=A[k].map((x,l)=>mod(x-q*A[i][l]));}
 }
 const free=R.map((_,j)=>j).filter(j=>!piv.includes(j));
 const H=free.map(j=>R.map((_,i)=>i===j?1:piv.includes(i)?mod(-A[piv.indexOf(i)][j]):0));
 return {rank:piv.length,free,H};
}

function quarticHeight(R,H){
 const F=[...Array(17).keys()],m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>x*y%17===1)??0),n=H.length,coord=H.map((_,i)=>8**i);
 const P=F.map(x=>F.reduce((s,i)=>(s.push(i?s[i-1]*x%17:1),s),[]));
 const M=[[0]],maps=[new Map([[0,0]])];
 for(let d=1;d<=4;d++){
  M[d]=[...new Set(M[d-1].flatMap(t=>coord.map(q=>t+q)))].sort((a,b)=>a-b);
  maps[d]=new Map(M[d].map((q,i)=>[q,i]));
 }
 const powers=[R.map(()=>Uint8Array.of(1))];
 for(let d=1;d<=4;d++)powers[d]=R.map((_,i)=>{
  const ans=new Uint16Array(M[d].length);
  for(let q=0;q<M[d-1].length;q++)for(let k=0;k<n;k++)
   ans[maps[d].get(M[d-1][q]+coord[k])]+=powers[d-1][i][q]*H[k][i];
  return Uint8Array.from(ans,v=>v%17);
 });
 const eqs=[];
 for(let d=2;d<=4;d++){
  eqs[d]=[];
  for(let a=0;a+d<=9;a++)for(let b=0;a+b+d<=9;b++){
   const row=new Uint32Array(M[d].length);
   for(let i=0;i<R.length;i++){
    const [x,y]=R[i],q=P[x][a]*P[y][b]%17;
    for(let z=0;z<row.length;z++)row[z]+=q*powers[d][i][z];
   }
   eqs[d].push(Uint8Array.from(row,v=>v%17));
  }
 }
 function rowadd(rows,r,readOnly=false){
  for(let j=0;j<r.length;j++){
   const c=r[j];if(!c)continue;const s=rows[j];
   if(!s){
    if(readOnly)return false;
    r[j]=1;const inv=iv[c];for(let k=j+1;k<r.length;k++)r[k]=r[k]*inv%17;
    rows[j]=r;return true;
   }
   const a=c*289;
   for(let k=j+1;k<r.length;k++)r[k]=mt[a+17*s[k]+r[k]];
   r[j]=0;
  }
  return readOnly;
 }
 const B3=Array(M[3].length).fill(null);
 for(const row of eqs[3])rowadd(B3,row.slice());
 for(const v of coord){
  const idx=M[2].map(x=>maps[3].get(x+v));
  for(const row of eqs[2]){
   const u=new Uint8Array(M[3].length);for(let j=0;j<idx.length;j++)u[idx[j]]=row[j];rowadd(B3,u);
  }
 }
 const standard=[], red=Array(M[4].length),todo=M[4].map((w,i)=>{
  for(const v of coord){
   const j=maps[3].get(w-v);if(j!==undefined&&B3[j])return [v,j];
  }
  standard.push(i);return null;
 });
 const n4=standard.length;
 // Exact triangular rewriting: each chosen multiple of a cubic pivot
 // moves this monomial only to later monomials in the fixed order.
 for(let i=M[4].length-1;i>=0;i--){
  const r=new Uint8Array(n4);red[i]=r;
  if(!todo[i]){r[standard.indexOf(i)]=1;continue;}
  const [v,j]=todo[i],s=B3[j];
  for(let k=j+1;k<s.length;k++)if(s[k]){
   const q=maps[4].get(v+M[3][k]);
   if(q<=i)throw Error("nontriangular rewrite");
   const u=red[q],a=289*s[k];
   for(let k=0;k<n4;k++)r[k]=mt[a+17*u[k]+r[k]];
  }
 }
 function reduced(row,deg,shift=0){
  const r=new Uint32Array(n4);
  for(let i=0;i<row.length;i++)if(row[i]){
   const v=red[maps[4].get(M[deg][i]+shift)],w=row[i];
   for(let j=0;j<n4;j++)r[j]+=w*v[j];
  }
  return Uint8Array.from(r,w=>w%17);
 }
 const B=Array(n4).fill(null);
 for(const row of eqs[4])rowadd(B,reduced(row,4));
 for(const c of coord)for(const r of B3)if(r)rowadd(B,reduced(r,3,c));
 const force=[];
 for(let i=0;i<R.length;i++)if(rowadd(B,reduced(powers[4][i],4),true))force.push(i);
 return {n,quarticMonomials:M[4].length,cubicRank:B3.filter(Boolean).length,
  standard:n4,residualRank:B.filter(Boolean).length,force};
}
const results=case4.map(c=>{
 const R=models[c.i].Q.filter(t=>!c.p.includes(t)).map(un),v=linearBasis(R);
 return {...c,rankLinear:v.rank,...quarticHeight(R,v.H)};
});
console.log(JSON.stringify(results));
