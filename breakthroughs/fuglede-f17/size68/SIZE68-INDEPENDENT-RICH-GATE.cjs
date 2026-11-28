"use strict";
const QY=[[0,5],[0,7],[0,10],[0,12],[1,1],[1,3],[1,4],[1,16],[2,3],[2,10],[2,13],[2,15],[3,1],[3,2],[3,7],[3,14],[4,1],[4,11],[4,13],[4,16],[5,6],[5,10],[5,13],[5,16],[6,4],[6,7],[6,10],[6,14],[7,1],[7,4],[7,7],[7,14],[8,1],[8,5],[8,12],[8,13],[9,4],[9,5],[9,12],[9,16],[10,3],[10,10],[10,13],[10,16],[11,3],[11,7],[11,10],[11,13],[12,1],[12,4],[12,7],[12,11],[13,1],[13,4],[13,6],[13,16],[14,3],[14,10],[14,15],[14,16],[15,2],[15,4],[15,7],[15,14],[16,1],[16,13],[16,14],[16,16]], P=[[1,16],[2,13],[3,7],[4,13],[5,6],[8,1],[9,16],[12,11],[13,4],[14,10],[15,4],[16,1]];
function main(atlas){
 const p=17,F=Array.from({length:17},(_,i)=>i),L=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>x?F.find(y=>x*y%17===1):0);
 const check=(b,t)=>{if(!b)throw Error(t)};
 const code=(x,y)=>m(x)*17+m(y),un=q=>[Math.floor(q/17),q%17];
 const bit=s=>1<<s,mask=A=>A.reduce((r,q)=>r|bit(q),0);
 const point=(s)=>s===17?[0,1]:[1,s],norm=(u,v)=>m(u)?m(v*iv[m(u)]):17;
 const mm=([a,b,c,d],[x,y,z,w])=>[m(a*x+b*z),m(a*y+b*w),m(c*x+d*z),m(c*y+d*w)];
 const adj=([a,b,c,d])=>[d,m(-b),m(-c),a],transpose=([a,b,c,d])=>[a,c,b,d];
 const wedge=([a,b],[c,d])=>m(a*d-b*c);
 function projectiveFrame(a,b,c){
  const A=point(a),B=point(b),C=point(c),q=wedge(B,A),r=wedge(B,C);
  return [m(q*C[1]),m(-q*C[0]),m(r*A[1]),m(-r*A[0])];
 }
 function img(s,[a,b,c,d]){
  let [x,y]=point(s);return norm(a*x+b*y,c*x+d*y);
 }
 const pv=F.map(x=>Array.from({length:11},(_,j)=>{let z=1;for(let k=0;k<j;k++)z=z*x%17;return z}));
 const dir=(a,b)=>norm(a[0]-b[0],a[1]-b[1]);
 const D=R=>mask(R.flatMap((a,i)=>R.slice(0,i).map(b=>dir(a,b))));
 function stats(Q){
  check(Q.length===68&&new Set(Q.map(([x,y])=>code(x,y))).size===68,"literal grid");
  const rows=L.map(s=>{
   const [a,b]=point(s),g=new Uint8Array(17);
   for(let [x,y] of Q)g[m(a*x+b*y)]++;
   return g;
  });
  return {U:mask(L.filter(s=>rows[s].every(x=>x===4))),cap:Math.max(...rows.map(g=>Math.max(...g))),rows};
 }
 const t=stats(QY),T=L.filter(s=>t.U&bit(s));
 check(t.cap===9&&T.length===10,"Y chart");
 check(t.rows.every(H=>F.slice(0,10).every(j=>m(H.reduce((z,q,x)=>z+q*pv[x][j],0))===0)),"horizontal through9");
 check(P.every(([x,y])=>P.some(([a,b])=>m(x+a)===0&&m(y+b)===0))&&P.length===12,"P central symmetry");
 const v=P[0],w=P.find(j=>wedge(v,j)),r=iv[wedge(v,w)],coords=P.map(a=>[m(r*wedge(a,w)),m(r*wedge(v,a))]);
 const grids=atlas.out.flatMap(({mask,...t})=>t.models.map(z=>({...z,mask})));
 check(grids.length===45,"all atlas fixtures");
 function images(Q){
  const K=new Set(Q.map(([x,y])=>code(x,y))),all=new Map();
  let emb=0;
  for(let x of F)for(let y of F){
   const S=Q.filter(([a,b])=>K.has(code(2*x-a,2*y-b))).map(([a,b])=>[m(a-x),m(b-y)]);
   if(S.length<12)continue;
   for(let a of S)for(let b of S)if(wedge(a,b)){
    const R=coords.map(([s,t])=>code(x+s*a[0]+t*b[0],y+s*a[1]+t*b[1]));
    if(R.every(q=>K.has(q))){emb++;R.sort((a,b)=>a-b);all.set(R.toString(),R);}
   }
  }
  return [emb,Array.from(all.values())];
 }
 const frames=[];
 for(let a of T)for(let b of T)if(a!==b)for(let c of T)if(c!==a&&c!==b)frames.push(adj(projectiveFrame(a,b,c)));
 const bbits=QY.map((_,i)=>1n<<BigInt(i)),Lones=(1n<<68n)-1n,bindex=new Map(bbits.map((b,i)=>[b,i]));
 const size=b=>{let n=0;while(b){b&=b-1n;n++;}return n;};
 const cache=new Map();
 function maximalClq(allow){
  if(cache.has(allow))return cache.get(allow);
  const A=QY.map((u,i)=>QY.reduce((r,v,j)=>i!==j&&(allow&bit(dir(u,v)))?r|bbits[j]:r,0n));
  const maximal=[];let visits=0;
  function scan(C,P,X,n){
   visits++;
   if(n+size(P)<11)return;
   if(!P&&!X){if(n>=11)maximal.push(C);return;}
   let piv=-1,best=-1;
   for(let B=P|X;B;B&=B-1n){let q=bindex.get(B&-B),a=size(P&A[q]);if(a>best){best=a;piv=q;}}
   for(let E=P&~A[piv];E;E&=E-1n){
    let b=E&-E,q=bindex.get(b);scan(C|b,P&A[q],X&A[q],n+1);P^=b;X|=b;
   }
  }
  scan(0n,Lones,0n,0);
  const sizes={};for(let c of maximal){let n=size(c);sizes[n]=(sizes[n]??0)+1}
  const out={visits,sizes,maximal:maximal.map(c=>bbits.flatMap((b,i)=>b&c?[i]:[]))};cache.set(allow,out);return out;
 }
 const embeds=[],keep=[];
 for(let k=0;k<grids.length;k++){
  const {Q,peak}=grids[k],R=Q.map(un),ss=stats(R);
  const allowed=L.filter(s=>ss.U&bit(s));
  check(allowed.length===10&&ss.cap===peak&&peak<=11,"original atlas grid norms");
  const [numimg,all]=images(R);if(!all.length)continue;
  let matches=0;
  for(let S of all){
   const DF=D(S.map(un)),T0=L.filter(s=>DF&bit(s));
   check(T0.length===10,"Type A directions");
   const C=projectiveFrame(...T0.slice(0,3)),mmasks=new Set();
   for(let K of frames){
    const A=mm(K,C);
    if(mask(T0.map(s=>img(s,A)))!==t.U)continue;
    matches++;const Btinv=transpose(adj(A));
    mmasks.add(mask(allowed.map(s=>img(s,Btinv))));
   }
   for(let mm of mmasks){const z=maximalClq(mm);if(z.maximal.length)keep.push({k,S,mm,maximal:z.maximal});}
  }
  embeds.push([k,peak,all.length,numimg,matches]);
 }
 check(cache.size===38&&keep.length===1&&keep[0].k===14&&keep[0].mm===118609&&keep[0].maximal.length===1&&keep[0].maximal[0].length===12,"high-specific grid/clique");
 const cand=keep[0],X=grids[cand.k].Q,ms=new Set(cand.S),heavy=X.filter(x=>!ms.has(x)).map(un);
 const five=[0,6,12,18,24].map(j=>heavy[j]),mark=cand.S.map(un);
 function mon(n){return F.slice(0,n+1).flatMap(i=>F.slice(0,n+1-i).map(j=>[i,j]));}
 const M=mon(8),E=F.flatMap(x=>F.map(y=>M.map(([a,b])=>pv[x][a]*pv[y][b]%17)));
 const patches=five.map(([x,y])=>F.slice(1).map(s=>mark.map(([a,b])=>E[code(s*(x-a),s*(y-b))])));
 // Propagate an exact basis of the annihilator, not the span of evaluation rows.
 function intersect(K,A){
  let S=K.slice();
  for(let a of A){
   let v=S.map(r=>m(r.reduce((t,x,i)=>t+x*a[i],0))),i=v.findIndex(x=>x);
   if(i<0)continue;
   const r=S[i],c=iv[v[i]];
   S=S.flatMap((z,j)=>j===i?[]:[v[j]?z.map((x,k)=>m(x-v[j]*c*r[k])):z]);
   if(!S.length)break;
  }
  return S;
 }
 const visits=F.slice(0,5).map(()=>({tried:0,live:0,min:46,max:-1}));let first=null;
 function patch(j,K,l){
  if(j===5){first=l.slice();return;}
  for(let k=0;k<(j?16:1);k++){
   let c=visits[j];c.tried++;
   const S=intersect(K,patches[j][k]);if(!S.length)continue;
   c.live++;c.min=Math.min(c.min,45-S.length);c.max=Math.max(c.max,45-S.length);
   patch(j+1,S,l.concat([k+1]));
  }
 }
 patch(0,M.map((_,i)=>M.map((_,j)=>+(i===j))),[]);
 const total=visits.reduce((n,a)=>n+a.tried,0);
 check(!first&&total===25025,"signed depth kernel");
 return {embeds,clique:{tested:cache.size,keep,work:[...cache.values()].reduce((a,x)=>a+x.visits,0)},patch:{five,total,visits}};
}
if(typeof process!=="undefined"&&process.argv[2]){
 let src=require("node:fs").readFileSync(process.argv[2],"utf8").split(/\r?\n/).filter(t=>!t.startsWith(String.fromCharCode(96,96,96))).join("\n");
 console.log(JSON.stringify(main(JSON.parse(src)),null,2));
}
