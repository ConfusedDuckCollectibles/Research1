'use strict';
// Exact F17 size68 one-rich moment/height gates. Default is complete degree six
// inferred from every actual exterior configuration; optional --degree7-preflight
// returns an explicitly inconclusive higher-degree stage.
const Q=[[0,5],[0,7],[0,10],[0,12],[1,1],[1,3],[1,4],[1,16],[2,3],[2,10],[2,13],[2,15],[3,1],[3,2],[3,7],[3,14],[4,1],[4,11],[4,13],[4,16],[5,6],[5,10],[5,13],[5,16],[6,4],[6,7],[6,10],[6,14],[7,1],[7,4],[7,7],[7,14],[8,1],[8,5],[8,12],[8,13],[9,4],[9,5],[9,12],[9,16],[10,3],[10,10],[10,13],[10,16],[11,3],[11,7],[11,10],[11,13],[12,1],[12,4],[12,7],[12,11],[13,1],[13,4],[13,6],[13,16],[14,3],[14,10],[14,15],[14,16],[15,2],[15,4],[15,7],[15,14],[16,1],[16,13],[16,14],[16,16]];
const P=[[1,16],[2,13],[3,7],[4,13],[5,6],[8,1],[9,16],[12,11],[13,4],[14,10],[15,4],[16,1]];

function setup(P,d){
 const p=17,F=[...Array(p).keys()],m=x=>(x%p+p)%p,inv=F.map(x=>F.find(y=>m(x*y)===1)??0);
 const pow=(x,k)=>{let y=1;while(k--)y=m(x*y);return y;};
 const mon=[];for(let a=0;a<=d;a++)for(let b=0;a+b<=d;b++)mon.push([a,b]);
 const vals=[];for(let x of F)for(let y of F)vals.push(mon.map(([a,b])=>m(pow(x,a)*pow(y,b))));
 const idx=([x,y])=>p*x+y;
 function reduce(A,n){
  let piv=[];A=A.map(r=>r.slice());
  for(let j=0;j<n;j++){
   let i=A.findIndex((r,i)=>i>=piv.length&&r[j]!==0);if(i<0)continue;
   let k=piv.length;piv.push(j);[A[i],A[k]]=[A[k],A[i]];
   let u=inv[A[k][j]];A[k]=A[k].map(x=>m(x*u));for(let i=0;i<A.length;i++)if(i!==k&&A[i][j]){
    let u=A[i][j];A[i]=A[i].map((x,c)=>m(x-u*A[k][c]));
   }
  }
  let non=Array.from({length:n},(_,i)=>i).filter(c=>!piv.includes(c));
  return non.map(j=>Array.from({length:n},(_,i)=>i===j?1:piv.includes(i)?m(-A[piv.indexOf(i)][j]):0));
 }
 let B=reduce(P.map(t=>vals[idx(t)]),mon.length);
 let V=vals.map(v=>B.map(b=>m(b.reduce((s,c,i)=>s+c*v[i],0))));
 let patches=[];
 for(let x of F)for(let y of F)for(let s=1;s<=8;s++) patches.push({x,y,s,L:P.map(([u,v])=>17*m(x+s*u)+m(y+s*v))});
 return {p,F,m,inv,reduce,patches,V,B,mon};
}


function atlas(P,d,setup,cut=2){
 const {patches,V,reduce,B,F,inv,m}=setup(P,d);const idx=([x,y])=>17*x+y,PS=new Set(P.map(idx));
 const [a,b]=(()=>{for(let a of P)for(let b of P)if(m(a[0]*b[1]-a[1]*b[0]))return [a,b]})();
 const D=inv[m(a[0]*b[1]-a[1]*b[0])],G=[];
 for(let c of P)for(let e of P)if(m(c[0]*e[1]-c[1]*e[0])){
  const T=[m((c[0]*b[1]-e[0]*a[1])*D),m((-c[0]*b[0]+e[0]*a[0])*D),m((c[1]*b[1]-e[1]*a[1])*D),m((-c[1]*b[0]+e[1]*a[0])*D)];
  if(P.every(([x,y])=>PS.has(idx([m(T[0]*x+T[1]*y),m(T[2]*x+T[3]*y)]))))G.push(T);
 }
 const seen=new Set(),stats={},forms=new Map(),unresolved=[],line=[];
 for(let s=0;s<=17;s++)for(let b of F){let L=[];for(let c of [...Array(289).keys()]){let x=c/17|0,y=c%17;if((s===17?x:m(y-s*x))===b)L.push(c);}line.push(L)}
 const cover=(W)=>{
   let left=new Set(W);for(let i=0;i<4&&left.size;i++){
    let best=[],high=0;for(let L of line){let a=L.filter(x=>left.has(x));if(a.length>high){best=a;high=a.length}}
    for(let c of best)left.delete(c);
   }return !left.size;
 };
 const fieldLines=[];
 for(let d=1;d<=cut;d++){
   let out=[];function e(a){if(a.length===d){out.push(a);return;}for(let t of F)e(a.concat(t));}
   for(let k=0;k<d;k++)e(Array(k).fill(0).concat(1));fieldLines[d]=out;
 }
 const compact=(row,k)=> {
  // projective kernel form rank. exact all rows of each candidate patch.
  return reduce(row,k);
 };
 let n2=0,n3=0,nontriv=0;
 for(let si=0;si<patches.length;si++){
  let q=patches[si];if(seen.has(si))continue;
  for(let T of G){let x=m(T[0]*q.x+T[1]*q.y),y=m(T[2]*q.x+T[3]*q.y);seen.add((17*x+y)*8+q.s-1);}
  if(!q.x&&!q.y)continue;
  n2++;
  const H=reduce(q.L.map(t=>V[t]),B.length);if(!H.length)continue;
  const W=V.map(u=>H.map(e=>m(e.reduce((c,x,i)=>c+x*u[i],0))));
  const tall=[],shorts=[], weights=new Uint8Array(289);let c3hist={};
  for(let z of patches){
   const s=17*z.x+z.y;
   // No need to impose any collinearity restriction. A patch in the same radial
   // slope may still give an independent condition.
   let M=compact(z.L.map(t=>W[t]),H.length);n3++;c3hist[M.length]=(c3hist[M.length]??0)+1;
   if(M.length>cut){tall.push(s);weights[s]++;}
   else if(M.length)shorts.push(M);
  }
  const tallBound=weights.reduce((c,a)=>c+Math.min(4,2*a),0);
  const cert=tallBound<56?"count":cover(tall)?"cover":null;
  if(!cert){unresolved.push({q:[q.x,q.y,q.s],tallBound,c3hist});continue;}
  stats[cert]=(stats[cert]??0)+1;
  for(let M of shorts)for(let v of fieldLines[M.length]){
   const t=H.map((_,j)=>m(M.reduce((s,u,k)=>s+v[k]*u[j],0)));
   let e=B.map((_,i)=>m(H.reduce((s,u,j)=>s+t[j]*u[i],0))),a=inv[e.find(x=>x)];
   e=e.map(x=>m(x*a));forms.set(e.join(),e);nontriv++;
  }
 }
 let outcome={},bad=[];
 for(let t of forms.values()){
  let z=V.map(u=>m(t.reduce((s,c,i)=>s+c*u[i],0))===0),w=new Uint8Array(289);
  for(let q of patches)if(q.L.every(i=>z[i]))w[17*q.x+q.y]++;
  let b=w.reduce((c,a)=>c+Math.min(4,2*a),0);
  const k=b<56?'count':cover([...w.keys()].filter(i=>w[i]))?'cover':'fail';
  outcome[k]=(outcome[k]??0)+1;
  if(k==='fail')bad.push({t,b});
 }
 return {d,cut,stabilizer:G.length,seen:seen.size,n2,n3,stats,unresolved,forms:forms.size,nontriv,outcome,bad};
}


const check=(x,s)=>{if(!x)throw Error(s);};
const F=[...Array(17).keys()],m=x=>(x%17+17)%17;
const pw=(x,n)=>{let a=1;while(n--)a=m(a*x);return a;};
const key=([x,y])=>17*x+y;
const PS=new Set(P.map(key)),QS=new Set(Q.map(key));
check(PS.size===12&&QS.size===68&&P.every(a=>PS.has(key(a.map(t=>m(-t)))))&&
      Q.every(a=>QS.has(key(a.map(t=>m(-t))))),'fixture symmetry or size');
const hor=[];
for(let s=0;s<=17;s++){
 const g=Array(17).fill(0);for(let [x,y] of Q)g[s===17?x:m(y-s*x)]++;
 for(let j=0;j<=9;j++)check(F.reduce((u,t)=>m(u+g[t]*pw(t,j)),0)===0,'horizontal moment');
 hor.push(Math.max(...g));
}
const high=typeof process!=='undefined'&&process.argv.includes('--degree7-preflight');
const raw=atlas(P,high?7:6,setup,2);
const {unresolved,bad,...gate}=raw;
if(high){
  check(unresolved.length===320&&!raw.forms,'preflight scope');
  const caps=unresolved.map(a=>a.tallBound);
  console.log(JSON.stringify({...gate,unresolved:unresolved.length,tallBound:[Math.min(...caps),Math.max(...caps)]}));
}else{
  check(!unresolved.length&&!bad.length&&gate.stabilizer===8&&gate.seen===2312,'gate did not close');
  const S=Array.from({length:11},(_,i)=>Q.reduce((a,[x,y])=>m(a+pw(x,10-i)*pw(y,i)),0));
  const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=m(c[i+j]+a[i]*b[j]);return c;};
  const apolar=(w,deg)=>Array.from({length:deg+1},(_,i)=>m(w.reduce((s,c,j)=>s+c*S[i+j],0))).every(x=>!x);
  const forms=n=>{let out=[];function e(a){if(a.length===n){out.push(a);return;}for(let t of F)e(a.concat(t));}
    for(let k=0;k<n;k++)e(Array(k).fill(0).concat(1));return out;};
  const pows=Q.map(([x,y])=>[F.map(i=>pw(x,i)),F.map(i=>pw(y,i))]);
  const heights=(r2,r3)=>pows.map(([X,Y])=>m(r2.reduce((a,c,i)=>a+c*X[2-i]*Y[i],0)+r3.reduce((a,c,i)=>a+c*X[3-i]*Y[i],0)));
  const mixed=(h,a,b,j)=>m(pows.reduce((s,[X,Y],i)=>s+X[a]*Y[b]*pw(h[i],j),0));
  const all7=h=>{for(let j=1;j<=7;j++)for(let a=0;a<=7-j;a++)for(let b=0;a+b<=7-j;b++)if(mixed(h,a,b,j))return false;return true;};
  const fours= forms(3), threes=forms(4);
  const qm=fours.filter(u=>apolar(mul(mul(u,u),u),4));
  const cm=threes.filter(u=>apolar(mul(u,u),4));
  const cases=cm.map(u=>{let allowed=0,live=0;for(const a of F)for(const b of F)for(const c of F){
    const v=[a,b,c];if(!apolar(mul(u,v),5))continue;allowed++;
    if(all7(heights(v,u)))live++;
   }return {u,allowed,live};});
  check(qm.length===1&&cm.length===18&&cases.every(o=>o.allowed===17&&o.live===0),'small polynomial height gate');
  const h=heights(qm[0],[]);check(all7(h),'positive quadratic moment control');
  const discr=m(qm[0][1]**2-4*qm[0][0]*qm[0][2]);
  check(!F.some(x=>m(x*x)===discr),'control quadratic not anisotropic');
  let nonHorizontalUniform=0,peaks={};
  for(let a of F)for(let b of F){
   let g=Array(17).fill(0);for(let i=0;i<Q.length;i++)g[m(a*Q[i][0]+b*Q[i][1]+h[i])]++;
   if(g.every(x=>x===4))nonHorizontalUniform++;
   let k=Math.max(...g);peaks[k]=(peaks[k]??0)+1;
  }
  check(!nonHorizontalUniform,'quadratic spectral blocker');
  console.log(JSON.stringify({gate:{...gate,unresolved:0,bad:0},heightGate:{M10:S,quadratics:fours.length,
   quadraticSurvivor:qm[0],cubics:threes.length,cases,quadraticControl:{discriminant:discr,
    allMomentsThrough7:true,pureEighth:mixed(h,0,0,8),horizontalPeak:Math.max(...hor),nonHorizontalUniform,peaks}}}));
}
