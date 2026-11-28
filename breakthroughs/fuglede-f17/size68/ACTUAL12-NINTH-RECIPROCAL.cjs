'use strict';
const QY=[[0,5],[0,7],[0,10],[0,12],[1,1],[1,3],[1,4],[1,16],[2,3],[2,10],[2,13],[2,15],[3,1],[3,2],[3,7],[3,14],[4,1],[4,11],[4,13],[4,16],[5,6],[5,10],[5,13],[5,16],[6,4],[6,7],[6,10],[6,14],[7,1],[7,4],[7,7],[7,14],[8,1],[8,5],[8,12],[8,13],[9,4],[9,5],[9,12],[9,16],[10,3],[10,10],[10,13],[10,16],[11,3],[11,7],[11,10],[11,13],[12,1],[12,4],[12,7],[12,11],[13,1],[13,4],[13,6],[13,16],[14,3],[14,10],[14,15],[14,16],[15,2],[15,4],[15,7],[15,14],[16,1],[16,13],[16,14],[16,16]], P=[[1,16],[2,13],[3,7],[4,13],[5,6],[8,1],[9,16],[12,11],[13,4],[14,10],[15,4],[16,1]];
function imageCopies(P,grids){

const p=17,F=[...Array(p).keys()],m=x=>(x%p+p)%p,inv=F.map(s=>F.find(x=>x*s%p===1)??0);
const dif=(a,b)=>[m(a[0]-b[0]),m(a[1]-b[1])];
const det=([x,y],[u,v])=>m(x*v-y*u);
const A=P[0],B=P[1],C=P.find(c=>det(dif(B,A),dif(c,A)));
const [u,v]=dif(B,A),[r,s]=dif(C,A),z=inv[det([u,v],[r,s])];
const tail=P.filter(d=>d!==A&&d!==B&&d!==C).map(d=>{const [x,y]=dif(d,A);return [m(z*(s*x-r*y)),m(z*(u*y-v*x))];});
const results=[];
for(let i=0;i<grids.length;i++){
 const G=grids[i], Q=G.Q.map(c=>[c/17|0,c%17]),has=new Uint8Array(289);G.Q.forEach(t=>has[t]=1);
 let noncol=0,embeds=0;const imgs=new Set();
 for(const [a,b] of Q)for(const [q,r] of Q)if(a!==q||b!==r)for(const [u,v] of Q){
  const x=q-a,y=r-b,dx=u-a,dy=v-b;if(!m(x*dy-y*dx))continue;noncol++;
  if(!tail.every(([s,t])=>has[17*m(a+s*x+t*dx)+m(b+s*y+t*dy)]))continue;
  embeds++;imgs.add([17*a+b,17*q+r,17*u+v,...tail.map(([s,t])=>17*m(a+s*x+t*dx)+m(b+s*y+t*dy))].sort((a,b)=>a-b).join(","));
 }
 if(imgs.size)results.push({i,peak:G.peak,mask:G.mask,T:G.T,matches:imgs.size,embeds,noncol,images:[...imgs].map(s=>s.split(",").map(Number))});
}
return results;
}
function reciprocal(QY,grids,copies){

const F=[...Array(17).keys()],m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>m(x*y)===1)??0), labels=F.concat(17);
const pp=c=>[c/17|0,c%17],d=(x,y)=>x?m(y*iv[x]):17,b=s=>1<<s;
const V=s=>s===17?[0,1]:[1,s];
function D(Q){let S=0;for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)S|=b(d(m(Q[i][0]-Q[j][0]),m(Q[i][1]-Q[j][1])));return S;}
function U(Q){let S=0;for(const s of labels){const [x,y]=V(s),g=new Uint8Array(17);Q.forEach(([u,v])=>g[m(x*u+y*v)]++);if(g.every(t=>t===4))S|=b(s);}return S;}
const T=U(QY),mat=[];
for(const a of F)for(const c of F)for(const e of F)for(const f of F){
 if((a||c||e||f)!==1||!m(a*f-c*e))continue;const A=labels.map(s=>{const [u,v]=V(s);return d(m(a*u+e*v),m(c*u+f*v));});
 const Bi=labels.map(s=>{const [u,v]=V(s);return d(m(f*u-c*v),m(-e*u+a*v));});
 mat.push([A,Bi]);
}
if(mat.length!==4896)throw Error("matrices");
const bit=i=>1n<<BigInt(i),vbit=QY.map((_,i)=>bit(i)),bitIndex=new Map(vbit.map((v,i)=>[v,i]));
const transform=(S,Z)=>labels.reduce((w,s)=>w|(S&b(s)?b(Z[s]):0),0);
const masks=new Map();
function scan(S){
 if(masks.has(S))return masks.get(S);
 const adj=QY.map(([x,y],i)=>QY.reduce((w,[u,v],j)=>i!==j&&(S&b(d(m(x-u),m(y-v))))?w+vbit[j]:w,0n));
 let nodes=0,hist={},leaves=[];
 function rec(A,H){
  nodes++;
  if(H.length>=11){hist[H.length]=(hist[H.length]??0)+1;leaves.push(H.slice());}
  if(H.length+cnt(A)<11)return;
  while(A){const q=A&-A;A-=q;const i=bitIndex.get(q);H.push(i);rec(A&adj[i],H);H.pop();}
 }
 function cnt(A){let n=0;while(A){A&=A-1n;n++;}return n;}
 rec((1n<<68n)-1n,[]);
 const out={nodes,hist,leaves};masks.set(S,out);return out;
}
const results=[];
for(const o of copies){const V=U(grids[o.i].Q.map(pp));let passes=0,max=0,P=[];
 for (let j=0;j<o.images.length;j++){
  const W=D(o.images[j].map(pp)),list=new Set();
  for(const [A,Bi] of mat)if(transform(W,A)===T){passes++;list.add(transform(V,Bi));}
  for(const S of list){const r=scan(S);if(r.leaves.length){max=Math.max(max,...r.leaves.map(v=>v.length));P.push([j,S,r.hist]);}}
 }
 results.push([o.i,o.images.length,passes,max,P]);
}
return {results,computed:masks.size,nodes:[...masks.values()].reduce((r,a)=>r+a.nodes,0),controls:[...masks.entries()].filter(([s,r])=>r.leaves.length).map(([s,r])=>[s,r.hist])};
}
function trial(Q,P,order,d,limit=100_000){
 const p=17,m=x=>(x%p+p)%p,F=[...Array(p).keys()],inv=F.map(x=>F.find(y=>m(x*y)===1)??0);
 const key=([x,y])=>p*x+y, PS=new Set(P.map(key)),R=Q.filter(x=>!PS.has(key(x)));
 const Pmon=[];for(let a=0;a<=d;a++)for(let b=0;b<=d-a;b++)Pmon.push([a,b]);
 const N=Pmon.length,V=[];
 const pow=(x,d)=>{let v=1;while(d--)v=m(v*x);return v};
 for(let x of F)for(let y of F){
  V.push(Pmon.map(([a,b])=>m(pow(x,a)*pow(y,b))));
 
 }
 const Ap=order.map(i=>F.slice(1).map(h=>P.map(([u,v])=>key([m((R[i][0]-u)*inv[h]),m((R[i][1]-v)*inv[h])]))));
 const count=Array.from({length:order.length},()=>({tried:0,live:0,min:999,max:-1}));
 const log=[];
 let visits=0,timeout=false,finished=null;
 function add(parent,ids){
  let B=parent.B.slice(),rank=parent.rank;
  for(const k of ids){
   const a=V[k].slice();
   for(let j=0;j<N;j++){
    let c=a[j];if(!c)continue;
    if(B[j]){
     let b=B[j];for(let v=j+1;v<N;v++)a[v]=m(a[v]-c*b[v]);
    }else{
     const t=inv[c];for(let v=j+1;v<N;v++)a[v]=m(a[v]*t);a[j]=1;B[j]=a;
     rank++;break;
    }
   }
   if(rank===N)return null;
  }
  return {B,rank};
 }
 function dfs(j,old){
  if(j===order.length){finished=log.slice();return;}
  const c=count[j],bound=j?16:1;
  for(let i=0;i<bound&&!timeout&&!finished;i++){
   if(++visits>limit){timeout=true;break}
   c.tried++;let st=add(old,Ap[j][i]);if(!st)continue;
   c.live++;c.min=Math.min(c.min,st.rank);c.max=Math.max(c.max,st.rank);
   log.push(i+1);dfs(j+1,st);log.pop();
  }
 }
 dfs(0,{B:Array(N),rank:0});
 return {order,anchors:order.map(i=>R[i]),d,N,visits,timeout,firstSurvivor:finished,count};
}


function main(atlas){
 const grids=atlas.out.flatMap(({mask,T,phase,models})=>models.map(x=>({...x,mask,T,phase})));
 const mod=x=>(x%17+17)%17,F=[...Array(17).keys()],pt=c=>[c/17|0,c%17];
 const assert=(x,s)=>{if(!x)throw Error(s);};
 assert(grids.length===45&&new Set(QY.map(([x,y])=>17*x+y)).size===68,"atlas mass");
 let reg=[];
 for(let s of F.concat(17)){
  const H=new Uint8Array(17);QY.forEach(([x,y])=>H[s===17?x:mod(y-s*x)]++);
  assert(Math.max(...H)<=9,"opposite Q cap");
  if(H.every(x=>x===4))reg.push(s);
  const pw=(t,j)=>{let a=1;while(j--)a=a*t%17;return a;};
  for(let j=0;j<=9;j++)assert(F.reduce((sum,t)=>mod(sum+H[t]*pw(t,j)),0)===0,"opposite Q horizontal moments");
 }
 assert(reg.length===10,"opposite Q regular");
 for(const g of grids){
  assert(g.Q.length===68&&new Set(g.Q).size===68,"set grid");
  let peak=0,un=0;for(let s of F.concat(17)){
    const H=new Uint8Array(17);g.Q.map(pt).forEach(([x,y])=>H[s===17?x:mod(y-s*x)]++);
    peak=Math.max(peak,...H);if(H.every(x=>x===4))un++;
  }
  assert(peak===g.peak&&peak<=11&&un===10,"grid direct check");
 }
 const copies=imageCopies(P,grids), out=reciprocal(QY,grids,copies);
 const chosen=out.results.flatMap(([i,n,p,top,rows])=>rows.map(([j,mask,hist])=>[i,j,mask,hist]));
 assert(chosen.length===1&&chosen[0][0]===14&&chosen[0][1]===1&&chosen[0][3][11]===12&&chosen[0][3][12]===1,"reciprocal eleven-plus closure prefilter");
 const [i,j]=chosen[0],mark=copies.find(r=>r.i===i).images[j].map(pt);
 const linear=trial(grids[i].Q.map(pt),mark,[0,6,12,18,24],8,100000);
 assert(!linear.timeout&&!linear.firstSurvivor&&linear.visits===25025&&linear.count.at(-1).live===0,"five patch exact closure");
 return {reg,embedding:copies.map(({i,peak,matches,embeds})=>[i,peak,matches,embeds]), reciprocal:out,chosen,mark,linear};
}
if(typeof process!=="undefined"&&process.argv[2]){
 const txt=require("node:fs").readFileSync(process.argv[2],"utf8").split(/\r?\n/).filter(t=>!t.startsWith("\x60\x60\x60")).join("\n");
 console.log(JSON.stringify(main(JSON.parse(txt))));
}
