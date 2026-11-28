
"use strict";
const p=17,F=[...Array(17).keys()],m=x=>(x%17+17)%17, inv=x=>F.find(y=>m(x*y)===1), sum=A=>A.reduce((s,a)=>s+a,0);
const pair=(t)=>t===17?[0,1]:[1,t]; const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
const choose=(A,k)=>k?A.flatMap((a,j)=>choose(A.slice(j+1),k-1).map(T=>[a,...T])):[[]];
const projective=[...F,17];
const pm=t=>1<<t;
function permsOfProjective(){
 const A=[];for(const a of F)for(const b of F)for(const c of F)for(const d of F){
  if(!m(a*d-b*c))continue;
  const key=[a,b,c,d];if(key.find(x=>x)!==1)continue;
  A.push(projective.map(t=>{const [x,y]=pair(t),u=m(a*x+b*y),v=m(c*x+d*y);return u===0?17:m(v*inv(u))}));
 }
 return A;
}
function orbits(k){
 const all=new Map(choose(projective,k).map(T=>[sum(T.map(pm)),T]));
 const G=permsOfProjective(), reps=[];
 for(const [a,T] of all){
   const orbit=new Set(G.map(g=>sum(T.map(x=>pm(g[x])))));
   for(const b of orbit)if(!all.delete(b))throw Error("Orbit");
   reps.push({T,orbit:orbit.size});
 }
 return reps;
}
const sets=orbits(5), consts=[];
for(const a of F) {
 const list=[];
 for(const b of F){
  const B=[];
  for(const c of F){
   const W=F.map(x=>m((a*x*x+b)*x+c)); if(sum(W)!==153)continue;
   const V=sum(W.map(x=>(x-9)**2)); if(V>408)continue;
   B.push({b,c,V,W});
  }
  list.push(B);
 }
 consts.push(list);
}
function polys(T,k){
 const bin=[1];for(let j=1;j<=k;j++)bin.push(bin[j-1]*(k+1-j)/j);
 const C=T.map(t=>{const [a,b]=pair(t);return bin.map((c,i)=>m(c*a**(k-i)*b**i))});
 const out=[],A=[];
 function scan(i){
   if(i===T.length){if(bin.every((_,j)=>!m(sum(A.map((c,i)=>c*C[i][j])))))out.push(A.slice());return}
   for(const x of F){A[i]=x;scan(i+1)}
 }
 scan(0);return out;
}
const xy=F.flatMap(x=>F.map(y=>[x,y]));
const out=[];
for(const {T,orbit} of sets){
 const A=polys(T,3).find(a=>a[0]===1), L=polys(T,1);
 if(!A||A.some(x=>!x)||L.length!==17**3)throw Error("kernel");
 const X=xy.map(v=>T.map(t=>m(dot(pair(t),v))));
 let constOK=0,varOK=0,prune=0,shadow=[];
 for(const B of L){
   const opts=A.map((a,i)=>consts[a][B[i]]);
   if(opts.some(s=>s.length===0))continue;
   const tail=[0]; for(let i=4;i>=0;i--)tail.unshift(tail[0]+Math.min(...opts[i].map(c=>c.V)));
   if(tail[0]>1224)continue;
   prune++;
   function mult(R,C,V){
    const i=R.length;
    if(i===5){if(V!==1224)return;varOK++;
      if(m(C-36))return;constOK++;
      if(X.every(row=>{const q=sum(R.map((c,i)=>c.W[row[i]]));return q===36||q===53}))
        shadow.push({A,B,C:R.map(c=>c.c),W:X.map(row=>(sum(R.map((c,i)=>c.W[row[i]]))-36)/17).join("")});
      return;
    }
    for(const q of opts[i])if(V+q.V+tail[i+1]<=1224)mult([...R,q],C+q.c,V+q.V);
   }
   mult([],0,0);
 }
 out.push({T,orbit,A,varOK,constOK,prune,shadow});
}

const ref=[[148,0,0],[226,2,2],[188,0,0],[156,0,0]];
if(JSON.stringify(out.map(q=>[q.varOK,q.constOK,q.shadow.length]))!==JSON.stringify(ref))
 throw Error("normalized counts");
for(const r of out)for(const a of r.shadow) {
 const W=xy.filter((_,i)=>a.W[i]==="1");
 if(W.length!==153)throw Error("Boolean mass");
 let n16=0;
 for(const t of projective){
  const c=F.map(u=>W.filter(x=>m(dot(x,pair(t)))===u).length), i=r.T.indexOf(t);
  if(c.some(v=>v>16))throw Error("profile cap");
  if(i<0){if(c.some(v=>v!==9))throw Error("extra exceptional profile");}
  else if(c.some((v,x)=>v!==m((a.A[i]*x*x+a.B[i])*x+a.C[i])))
     throw Error("profile re-projection");
  n16+=c.filter(x=>x===16).length;
 }
 if(n16!==4)throw Error("control: two axes reach peak16, four lines total");
}
console.log(JSON.stringify(out));

