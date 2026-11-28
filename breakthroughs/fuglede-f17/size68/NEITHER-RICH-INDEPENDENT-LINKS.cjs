
"use strict";
// Independent cross-artifact endpoint, transport and direct Macaulay witnesses.
const p=17,F=[...Array(p).keys()],m=x=>(x%p+p)%p,inv=F.map(a=>F.find(b=>m(a*b)===1)??0);
const assert=(c,s)=>{if(!c)throw Error(s);},srt=(a,b)=>a-b, stringify=a=>a.join(','),eq=(a,b)=>stringify(a)===stringify(b),
 compare=(a,b)=>a.length===b.length&&eq(a.slice().sort(),b.slice().sort());
const XY=j=>[Math.floor(j/p),j%p],K=(x,y)=>17*x+y,det=([x,y],[u,v])=>m(x*v-y*u);
const sub=([x,y],[u,v])=>[m(x-u),m(y-v)];
const move=([a,b,c,d],q)=>{const [x,y]=XY(q);return K(m(a*x+b*y),m(c*x+d*y));};
const orbit=(as,q)=>as.map(A=>q.map(x=>move(A,x)).sort(srt).join(',')).sort()[0];
const power=F.map(x=>{const a=[1];for(let k=1;k<=16;k++)a.push(a[k-1]*x%17);return a;});
function moments(q){
 let t=0;const Q=q.map(XY);
 for(let a=0;a<=9;a++)for(let b=0;a+b<=9;b++){
  assert(Q.reduce((r,[x,y])=>r+power[x][a]*power[y][b],0)%17===0,"horizontal moment");
  t++;
 }
 return t;
}
function link(read){
 const A=read("BOTH10-ATLAS"),G=read("BOTH10-GEOMETRY"),S=read("BOTH10-HEIGHT"),
       F0=read("BOTH10-GEOMETRY-FIXTURES",true),M=read("MIXED11-10-ATLAS"),P=read("MIXED11-10-PATCH"),
       C=read("MIXED11-10-CUBIC"),Q4=read("MIXED11-10-QUARTIC"),B=read("BOTH11"),I=read("ISOLATED-COPIES"),J=read("K10-ATLAS"),
       mk=read("K10-MARKED"),r=read("K10-RECIPROCAL");
 const Jmod=J.out.flatMap((o,j)=>o.models.map(x=>({Q:x.Q,g:o.mask,T:o.T})));
 assert(Jmod.length===45,"literal K10 atlas high copy scope");
 const tests=[];for(const i of [14,15]){
  assert(eq(A.models.find(M=>M.i===i).Q,Jmod[i].Q),"cap-eleven retained literal grid");
 }
 assert(compare(r.orth.map(x=>x.i),[5,14,15,37,41]),"retained id range");
 assert(mk.pair.length===45,"marked sweep rows");
 assert(eq(A.models.map(M=>M.i),[14,15]),"chart ordering");
 assert([M,F0].every(T=>T.models.every((y,k)=>y.i===A.models[k].i&&eq(y.Q,A.models[k].Q))),"canonical model data before linkage");
 const left=M.l.flatMap((z,i)=>z.orbits.map((o,j)=>({i,j,p:o.p}))),right=M.r.flatMap((z,i)=>z.orbits.map((o,j)=>({i,j,p:o.p})));
 const tag=z=>z.i+":"+z.j+":"+stringify(z.p);
 assert(compare(left.map(tag),P.map(tag))&&compare(right.map(tag),C.out.map(tag)),"all mixed endpoints match the source support");
 const c4=new Set(Q4.filter(x=>x.force.length===58).map(tag)), old=C.out.filter(x=>x.force.length===58||c4.has(tag(x)));
 assert(old.length===66&&Q4.length===5&&C.out.every(x=>x.force.length===58||c4.has(tag(x))),"all mixed targets closed");
 const all11=I.orbits11.flatMap((z,i)=>z.orbits.map(u=>i+":"+orbit(z.auto,u.p)));
 assert(compare(all11,B.linearAndMac.map(u=>u.i+":"+orbit(I.orbits11[u.i].auto,u.p))),"both11 marked closures spliced by orbit");
 assert(B.linearAndMac.every(u=>u.mac.at(-1).force.length===57),"all 11-case heights killed");
 assert(P.filter(x=>x.inherited).length===4&&P.every(x=>x.inherited||(!x.cut&&!x.good&&x.st.at(-1).nonzero===0)),"mixed inherited and new rank transcripts");
 for(const x of P.filter(x=>x.inherited)){
  const z=x.inherited,A0=z.map,grid=A.models[x.i].Q;
  assert(det(A0.slice(0,2),A0.slice(2))!==0&&grid.every(y=>grid.includes(move(A0,y))),"inherited full grid map");
  assert(B.linearAndMac.some(y=>y.i===x.i&&eq(y.p,z.from))&&eq(z.from.map(y=>move(A0,y)).sort(srt),x.p),"inherited actual 11 marks map");
 }
 const cent=A.autos.map((a,i)=>{const Q=A.models[i].Q;return a.every(B=>Q.every(U=>Q.includes(move(B,U))));});
 assert(cent.every(Boolean),"cover automorphisms");
 let source=new Set(),fresh=new Set(),heights=new Set(),anchorChecks=0,markedChecks=0;
 const vp=i=>A.V[i];
 const sibling=obj=>obj.i===vp(obj.id).i&&eq(obj.p,vp(obj.id).p);
 const edges=A.edge36.match(/.{4}/g).map(s=>[parseInt(s.slice(0,2),36),parseInt(s.slice(2),36)]);
 const row=G.rows.map((u,i)=> {
  assert(u.index===i,"geometry bundle alignment");
  assert(u.rankClosed||u.fallback?.check.every(x=>x.forms===x.domainsFail+x.arcFail),"geometry reported closure");
  return u;
 });
 assert(F0.plan.length===row.length,"all transport bundles");
 for(const [j,T] of F0.plan.entries()){
  const Pp=T.P,orig=Pp[0],u=sub(Pp[1],orig),v=sub(Pp.find(q=>det(u,sub(q,orig))),orig),d=inv[det(u,v)];
  assert(d!==0&&new Set(T.anchors).size===T.anchors.length,"canonical basis and distinct anchors");
  if(!row[j].rankClosed)assert(compare(row[j].fallback.check.map(x=>x.id),T.selected.map(x=>x.id)),"every fallback actual target");
  for(const t of T.selected){
   assert(sibling(t)&&!source.has(t.id),"source exact identity/no duplicate");
   source.add(t.id);
   assert(t.p.length===10&&det(t.u,t.v)!==0,"proper actual image basis");
   const image=point=>{
    const q=sub(point,orig),a=m(d*det(q,v)),b=m(d*det(u,q));
    return K(m(t.a[0]+a*t.u[0]+b*t.v[0]),m(t.a[1]+a*t.u[1]+b*t.v[1]));
   };
   assert(eq(Pp.map(image).sort(srt),t.p),"all 10 marked points transport");markedChecks+=Pp.length;
   const Q=A.models[t.i].Q;
   for(const a of T.anchors){const z=image(XY(a));assert(Q.includes(z)&&!t.p.includes(z),"all actual outside anchors transport");anchorChecks++;}
   // A nonzero offset cancels in signed differences with a different second height.
   const x=XY(T.anchors[0]),y=XY(T.anchors[1]),s=inv[m(2-5)],delta=sub(x,y),[a,b]=delta.map(x=>m(x*s));
   const o=XY(image([0,0])),w=sub(XY(image([a,b])),o),w0=sub(XY(image(x)),XY(image(y))).map(j=>m(j*s));
   assert(eq(w,w0),"affine transport commutes with signed normalization");
  }
 }
 assert(compare([...source],G.maps.map(x=>x.id)),"exact correspondence between geometry sums and support");
 for(const u of G.maps)assert(sibling(u),"geometry frozen representative");
 for(const u of S.H){
  assert(sibling(u)&&u.rankLinear===45&&u.closed&&u.stats.at(-1).at(-1)===58&&!fresh.has(u.id),"all new algebra certs correspond to their exact targets");
  fresh.add(u.id);heights.add(u.id);
 }
 const oldKeys=new Set(old.map(t=>t.i+':'+orbit(A.autos[t.i],t.p)));
 const uncovered=edges.filter(([u,v])=>!(source.has(u)&&heights.has(v)||source.has(v)&&heights.has(u)));
 for(const [u,v] of uncovered){
  if(source.has(u)&&oldKeys.has(vp(v).i+':'+orbit(A.autos[vp(v).i],vp(v).p)))heights.add(v);
  if(source.has(v)&&oldKeys.has(vp(u).i+':'+orbit(A.autos[vp(u).i],vp(u).p)))heights.add(u);
 }
 // Compute the designated maximal algebra side from palette classes too, recheck all exact edges.
 const designated=new Set(),designS=new Set();
 for(const [c,d] of A.CE){
  let x=A.classes[c].nodes,y=A.classes[d].nodes;if(x.length>y.length)[x,y]=[y,x];
  x.forEach(i=>designS.add(i));y.forEach(i=>designated.add(i));
 }
 assert(compare([...designS],[...source]),"source cover plan matches actual vertices");
 for(const v of designated)if(!heights.has(v)&&oldKeys.has(vp(v).i+':'+orbit(A.autos[vp(v).i],vp(v).p)))heights.add(v);
 assert(compare([...heights],[...designated]),"target cover including inherited algebra only");
 assert(edges.every(([u,v])=>source.has(u)&&heights.has(v)||source.has(v)&&heights.has(u)),"all graph edges covered including self-loops");
 return {ed:edges.length,vertices:A.V.length,loops:edges.filter(([u,v])=>u===v).length,markedChecks,anchorChecks,
  bundles:row.length,geometry:source.size,algebra:heights.size,inherited:heights.size-fresh.size,mixedLeft:left.length,mixedRight:right.length,
  horizontal:A.models.map(x=>moments(x.Q))};
}
function cg(N,k,min=0){
 if(!k)return [[]];
 const a=[];for(let j=min;j<N;j++)for(const u of cg(N,k-1,j))a.push([j,...u]);return a;
}
const RED=new Uint8Array(17**3);
for(let x=0;x<17;x++)for(let y=0;y<17;y++)for(let z=0;z<17;z++)RED[(x*17+y)*17+z]=m(z-x*y);
function rowSpace(w){
 const rows=Array(w).fill(null);let rk=0;
 const operation=(A,B,s,j)=>{
  const x=s*289;
  for(let k=0;k<j;k++)A[k]=RED[x+17*B[k]+A[k]];
  A[j]=0;
 };
 const reduce=a=>{for(let j=w-1;j>=0;j--)if(a[j]&&rows[j])operation(a,rows[j],a[j],j);return a;};
 const append=a=>{
  for(let j=w-1;j>=0;j--)if(a[j]){
   const r=rows[j],u=a[j],i=inv[u];
   if(r)operation(a,r,u,j);
   else{for(let k=0;k<j;k++)a[k]=a[k]*i%17;a[j]=1;rows[j]=a;rk++;return true;}
  }
  return false;
 };
 return {rows,append,reduce,rank:()=>rk,contains:a=>reduce(a.slice()).every(t=>t===0)};
}
function Hnull(R){
 const A=rowSpace(R.length);
 for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)A.append(Uint8Array.from(R,([x,y])=>power[x][a]*power[y][b]%17));
 const free=R.map((_,i)=>i).filter(i=>!A.rows[i]),H=R.map(()=>new Uint8Array(free.length));
 for(let j=0;j<free.length;j++){
  H[free[j]][j]=1;
  for(let k=0;k<R.length;k++)if(A.rows[k])H[k][j]=m(-A.rows[k].reduce((t,a,i)=>i<k?t+a*H[i][j]:t,0));
 }
 for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)for(let j=0;j<free.length;j++)
  assert(R.reduce((t,[x,y],i)=>t+power[x][a]*power[y][b]*H[i][j],0)%17===0,"direct nullspace dot controls");
 return H;
}
const smallFact=[1,1,2,6,24];
function weightedMoments(R,ps,d){
 const row=[];
 for(let a=0;a+d<=9;a++)for(let b=0;a+b+d<=9;b++){
  const w=R.map(([x,y])=>power[x][a]*power[y][b]%17);
  row.push(Uint8Array.from(ps[0],(_,j)=>w.reduce((z,s,i)=>z+s*ps[i][j],0)%17));
 }
 return row;
}
function checkPower(Q,P,qu){
 const R=Q.filter(x=>!P.includes(x)).map(XY),H=Hnull(R),n=H[0].length;
 const recKey=a=>a.reduce((z,v)=>z+8**v,0),ms=[[],[],...Array.from({length:3},(_,i)=>cg(n,i+2).sort((a,b)=>recKey(a)-recKey(b)))];
 const maps=ms.map(a=>new Map(a.map((b,j)=>[recKey(b),j]))), dP=[];
 for(let d=2;d<=4;d++){
  const mk=ms[d].map(t=>{
   const j=Array.from({length:n},(_,i)=>t.filter(x=>x===i).length);
   return smallFact[d]/j.reduce((z,a)=>z*smallFact[a],1);
  });
  dP[d]=H.map(L=>Uint8Array.from(ms[d],(a,i)=>a.reduce((r,v)=>r*L[v]%17,mk[i])%17));
 }
 const C=rowSpace(ms[3].length),cube=weightedMoments(R,dP[3],3),quad=weightedMoments(R,dP[2],2);
 for(const row of cube)C.append(row);
 for(let j=0;j<n;j++)for(const row of quad){
  const w=new Uint8Array(ms[3].length);
  for(let i=0;i<row.length;i++)w[maps[3].get(recKey(ms[2][i])+8**j)]=row[i];
  C.append(w);
 }
 const cu=dP[3].filter(a=>C.contains(a)).length;
 if(!qu)return {free:n,cubicRank:C.rank(),cubes:cu};
 // Descending-leading cubic basis, hence reverse order relative to source.
 const lifts=ms[4].map(t=>{const k=recKey(t);
  for(const x of new Set(t)){const j=maps[3].get(k-8**x);if(C.rows[j])return [x,C.rows[j]];}
  return null;
 });
 const free=ms[4].map((_,i)=>i).filter(i=>!lifts[i]),fidx=new Map(free.map((a,i)=>[a,i])),red=Array(ms[4].length);
 for(let j=0;j<lifts.length;j++){
  const r=red[j]=new Uint8Array(free.length);
  if(!lifts[j]){r[fidx.get(j)]=1;continue;}
  const [x,a]=lifts[j];
  for(let i=0;i<a.length;i++)if(a[i]){
   const k=maps[4].get(recKey(ms[3][i])+8**x);
   if(k===j)continue;
   assert(k<j,'independent opposite triangular order');for(let h=0;h<r.length;h++)r[h]=m(r[h]-a[i]*red[k][h]);
  }
 }
 function normal(a,d=4,x=0){
  const r=new Uint8Array(free.length);
  for(let i=0;i<a.length;i++)if(a[i]){
   const j=(d===4?i:maps[4].get(recKey(ms[3][i])+8**x)),z=red[j];
   for(let h=0;h<r.length;h++)r[h]=(r[h]+a[i]*z[h])%17;
  }
  return r;
 }
 const D=rowSpace(free.length);
 for(const a of weightedMoments(R,dP[4],4))D.append(normal(a));
 for(let j=0;j<n;j++)for(const a of C.rows)if(a)D.append(normal(a,3,j));
 return {free:n,cubicRank:C.rank(),cubes:cu,quarticStd:free.length,quarticRank:ms[4].length-free.length+D.rank(),quartics:dP[4].filter(a=>D.contains(normal(a))).length};
}
function algebra(read){
 const I=read("BOTH11"),M=read("MIXED11-10-CUBIC"),A=read("BOTH10-ATLAS"),T=read("BOTH10-HEIGHT");
 const G=A.models.map(q=>q.Q), control=[];
 for(const [name,x,qu] of [["both11-363",I.linearAndMac[0],false],["both11-364",I.linearAndMac.at(-1),false],
  ["mixed-454",M.out.find(x=>x.rank===454),false],["mixed-451",M.out.find(x=>x.rank===451),false],
  ["mixed-quartic",M.out.find(x=>x.rank===432),true],["both10-new-454",T.H[0],false],
  ["both10-new-quartic",T.H.find(x=>x.stats.at(-1)[0]===4),true]]){
  const z=checkPower(G[x.i],x.p,qu),expectedForced=x.p.length===11?57:58;
  assert((qu?z.quartics:z.cubes)===expectedForced,"independent necessity of zero actual height");
  control.push({name,...z});
 }
 return control;
}
function verify(read){return {links:link(read),algebra:algebra(read)};}
if(typeof process==="object"){
 const fs=require("node:fs");
 const read=(n,fixture)=>JSON.parse(fs.readFileSync("NEITHER-RICH-"+n+(fixture?"":"-EXPECTED")+".jsonl","utf8"));
 console.log(JSON.stringify(verify(read),null,2));
}
