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

const p=17,m=x=>(x%17+17)%17,F=Array.from({length:17},(_,i)=>i),inv=F.map(x=>F.find(y=>m(x*y)===1)||0);

let out=[];
for(const d of [4,10]){
 const p0=F.map(q=>P.filter(([x,y])=>m(y-d*x)===q).length);
 const ff=F.filter(i=>p0[i]>0);
 let cases=0,large=0,hit=0,maxZ=0,maxClique=0,example=null,hist={};
 function run(extra){
  cases++;
  const D=new Set([...ff,...extra]);
  const pts=[];for(let z=1;z<17;z++)for(let w=0;w<17;w++)if(ff.every(b=>D.has(m((w-b)*inv[z]))))pts.push([w,z]); 
  const levels=new Set(pts.map(x=>x[1])).size;
  maxZ=Math.max(maxZ,levels);
  if(levels<8)return;large++;
  const ok=(a,b)=>a[1]!==b[1]&&D.has(m((a[0]-b[0])*inv[m(a[1]-b[1])]));
  const anchor=pts.findIndex(([w,z])=>w===0&&z===1);
  if(anchor<0)throw Error("missing anchor");
  let max=1,repr=null;
  function dfs(seen,k0){
   if(seen.length>max){max=seen.length;repr=seen.slice();}
   for(let k=k0;k<pts.length;k++){
    if(k===anchor||!seen.every(j=>ok(pts[j],pts[k]))) continue;
    if(seen.length>=3&&seen.some((a,i)=>seen.some((b,j)=>j>i&&seen.some((c,l)=>l>j&&(()=>{
     const [x,y]=pts[a],A=pts[b],B=pts[c],C=pts[k];const line=(Q)=>m((A[0]-x)*(Q[1]-y)-(A[1]-y)*(Q[0]-x))===0;
     return line(B)&&line(C);
    })()))))continue;
    dfs([...seen,k],k+1);
   }
  }
  dfs([anchor],0);
  maxClique=Math.max(maxClique,max);hist[max]=(hist[max]??0)+1;
  if(max>=8){hit++;example??={extra,pts,repr};}
 }
 const g=F.filter(i=>!ff.includes(i));run([]);
 for(let i=0;i<g.length;i++){run([g[i]]);for(let j=i+1;j<g.length;j++){run([g[i],g[j]]);for(let k=j+1;k<g.length;k++)run([g[i],g[j],g[k]]);}}
 out.push({d,ff,cases,large,hit,maxZ,maxClique,hist,example});
}
console.log(JSON.stringify(out));
