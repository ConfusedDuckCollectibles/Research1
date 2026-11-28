
"use strict"; 
// Independent actual-grid marked copy enumeration, no source shapes or affine transports.
const Q=[[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288],[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]];
const F=Array.from({length:17},(_,i)=>i),f18=F.concat(17),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(y=>x*y%17===1)||0);
const assert=(v,s)=>{if(!v)throw Error(s);},dir=(x,y)=>x?m(y*iv[x]):17;
const un=p=>[Math.floor(p/17),p%17],bit=i=>1n<<BigInt(i),bits=Q[0].map((_,i)=>bit(i));
const D=f18.map(i=>i===17?[0,1]:[1,i]);
function profile(Q,s){const c=F.map(()=>0);for(const p of Q){const [x,y]=un(p);c[s===17?x:m(y-s*x)]++;}return c;}
const normal=Q.map(u=>f18.filter(s=>profile(u,s).every(x=>x===4)).map(s=>s===17?0:dir(m(-s),1)));
for(const A of normal)assert(A.length===10,"ten exact normals");
const encode=arr=>arr.reduce((v,d)=>v|(1<<d),0);
const moved=(A,B)=>encode(A.map(s=>{const [x,y]=D[s];return dir(m(B[0]*x+B[1]*y),m(B[2]*x+B[3]*y));}));
const pal=normal.map(()=>new Set()),Mats=[],req=[];
for(const a of F)for(const b of F)for(const c of F)for(const d of F)if((a||b||c||d)===1&&m(a*d-b*c)){
 // Let C=B^{-T}. Required E directions C U_A; A directions C^T U_E.
 Mats.push([a,b,c,d]);
 const L=normal.map(t=>moved(t,[a,b,c,d])),R=normal.map(t=>moved(t,[a,c,b,d]));
 for(let i=0;i<2;i++){pal[i].add(L[i]);pal[i].add(R[i]);}
 req.push([L,R]);
}
assert(Mats.length===4896,"PGL completeness");
function make(i){
 const E=Q[i].map(un);
 const slope=E.map(([a,b],j)=>E.map(([x,y],k)=>j===k?-1:dir(m(a-x),m(b-y))));
 return {slope};
}
const mod=Q.map((_,i)=>make(i));
const L32=0xffffffffn,S32=32n,S64=64n;
const pop32=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const pop=x=>pop32(Number(x&L32))+pop32(Number((x>>S32)&L32))+pop32(Number(x>>S64));
function lsb(x){
 let a=Number(x&L32);if(a)return 31-Math.clz32(a&-a);
 a=Number((x>>S32)&L32);return a?63-Math.clz32(a&-a):95-Math.clz32(Number(x>>S64)&-Number(x>>S64));
}
const full=bit(68)-1n;
function census(i,p){
 const {slope}=mod[i],A=slope.map(R=>R.reduce((w,s,j)=>s>=0&&(p&(1<<s))?w|bits[j]:w,0n));
 const out={10:[],11:[]},L=[],colors=[],Vs=[],lev=[];let nodes=0;
 const go=(P,need)=>{
  nodes++;
  if(!need || need<0){
    if(L.length>11)throw Error("depth");
    let used=0;for(let j=0;j<L.length;j++)for(let k=0;k<j;k++)used|=1<<slope[L[j]][L[k]];
    assert(used===p,"separate planar bound check");
    out[L.length].push(L.map(t=>Q[i][t]).sort((a,b)=>a-b).join(','));
    if(need<0)return;
  }
  if(pop(P)<Math.max(1,need))return;
  const vs=Vs[L.length]??(Vs[L.length]=new Uint8Array(68)),cs=colors[L.length]??(colors[L.length]=new Uint8Array(68));
  let c=0,h=0;
  for(let R=P;R;){
   c++;let S=R;
   while(S){
    const x=lsb(S),b=bits[x];R^=b;S=(S^b)&~A[x];vs[h]=x;cs[h++]=c;
   }
  }
  const look=lev[L.length]??(lev[L.length]=new Uint8Array(18));
  for(let j=h-1;j>=0;j--){
   if(cs[j]<Math.max(1,need))return;
   const v=vs[j];P^=bits[v];
   look.fill(0);
   if(!L.every(x=>++look[slope[x][v]]<=3))continue;
   L.push(v);go(P&A[v],need-1);L.pop();
  }
 };
 go(full,10);
 return {out,nodes};
}
function runShard(i,start,end){
 const all=[...new Set([...pal[0],...pal[1]])].sort((a,b)=>a-b);
 let tally=0,alive=0,nodes=0,S=[];
 for(let j=start;j<Math.min(end,all.length);j++){
   const {out:o,nodes:n}=census(i,all[j]);nodes+=n;
   if(o[10].length||o[11].length){alive++;tally+=o[10].length+o[11].length;S.push([all[j],o]);}
 }
 return {i,start,end,all:all.length,nodes,alive,tally,S};
}
function auto(i){
 const Qq=Q[i],S=new Set(Qq),[x,y]=un(Qq[0]);
 const k=Qq.findIndex(t=>{const [a,b]=un(t);return m(x*b-y*a);});
 const [u,v]=un(Qq[k]),det=iv[m(x*v-y*u)],out=[];
 assert(Qq.every(t=>{const [a,b]=un(t);return S.has(17*m(-a)+m(-b));}),"center");
 assert(f18.every(s=>profile(Qq,s).every(z=>z<=9)),"no translation centre");
 const image=(a,b)=>[m((a*v-b*y)*det),m((b*x-a*u)*det)];
 for(const t of Qq)for(const w of Qq){
  const [a,c]=un(t),[b,d]=un(w);if(!m(a*d-b*c))continue;
  const B=[...image(a,b),...image(c,d)];
  if(Qq.every(U=>S.has(loc(B,U))))out.push(B);
 }
 return out;
}
function loc([a,b,c,d],p){const [x,y]=un(p);return 17*m(a*x+b*y)+m(c*x+d*y);}
const canon=(A,s)=>{const P=s.split(',').map(Number);return A.map(B=>P.map(p=>loc(B,p)).sort((a,b)=>a-b).join(',')).sort()[0];};
function join(S, frozen=null){
 const maps=S.map(z=>new Map(z.flatMap(sh=>sh.S)));
 const A=Q.map((_,i)=>auto(i)),stats=[],edges=new Set(),vs=new Set(), rawSets=[],mixedPairs=new Map(),M11=Q.map(()=>new Set());
 let mult=0,mixedMult=0;const counts={};
 for(let i=0;i<2;i++)for(let j=0;j<2;j++){
  let b=0;const hist={10:{10:0,11:0},11:{10:0,11:0}},seen=new Set();
  for(const [L,R] of req){
    const E=maps[i].get(L[j]),T=maps[j].get(R[i]);if(!E||!T)continue;b++;
    for(const k of [10,11])for(const l of [10,11])hist[k][l]+=E[k].length*T[l].length;
    for(const p of E[10])for(const q of T[10]){
     const s=p+';'+q;seen.add(s);
     let x=i+':'+canon(A[i],p),y=j+':'+canon(A[j],q); vs.add(x);vs.add(y);
     if(x>y)[x,y]=[y,x];edges.add(x+';'+y);
    }
    for(const p of E[11])for(const q of T[11]){M11[i].add(canon(A[i],p));M11[j].add(canon(A[j],q));}
    for(const p of E[11])for(const q of T[10]){
      const x=i+':'+canon(A[i],p),y=j+':'+canon(A[j],q),t=i+':'+p+';'+j+':'+q;
      if(!mixedPairs.has(t))mixedPairs.set(t,[x,y,0]);mixedPairs.get(t)[2]++;mixedMult++;
    }
  }
  mult+=hist[10][10];rawSets.push(seen.size);stats.push({i,j,b,hist,tenRaw:seen.size}); 
 }
 if(frozen){
  const {ten,mix,eleven}=frozen;
  const ns=ten.V.map(({i,p})=>i+':'+canon(A[i],p.join(',')));
  const e=ten.edge36.match(/.{4}/g).map(s=>{let a=ns[parseInt(s.slice(0,2),36)],b=ns[parseInt(s.slice(2),36)];return a<=b?a+';'+b:b+';'+a;});
  assert(vs.size===ns.length&&ns.every(v=>vs.has(v)),'every exact orbit identity');
  assert(e.length===edges.size&&e.every(t=>edges.has(t)),'every exact orbit edge identity');
  const record=new Map();
  for(const [u,v,n] of mixedPairs.values()){
   const tag=u+';'+v,W=record.get(tag)??[0,0];W[0]++;W[1]+=n;record.set(tag,W);
  }
  for(const [key,counts] of Object.entries(mix.edges)){
   const [i,j,k,l]=key.split(':').map(Number);
   const x=i+':'+canon(A[i],mix.l[i].orbits[j].p.join(','));
   const y=k+':'+canon(A[k],mix.r[k].orbits[l].p.join(','));
   assert(record.has(x+';'+y)&&record.get(x+';'+y).join(',')===counts.join(','),'mixed orbit exact support and both multiplicities');
  }
  assert(record.size===Object.keys(mix.edges).length,'all mixed edge identities');
  for(const [i,r] of eleven.orbits11.entries()){
   const keys=r.orbits.map(o=>canon(A[i],o.p.join(',')));
   assert(M11[i].size===keys.length&&keys.every(s=>M11[i].has(s)),'both11 exact orbit IDs');
  }
 }
 return {stats,mult,raw:rawSets.reduce((a,b)=>a+b,0),orbits:vs.size,edges:edges.size,loops:[...edges].filter(t=>{const [a,b]=t.split(';');return a===b;}).length,
  both11:M11.map(s=>[...s].sort()),mixed:{raw:mixedPairs.size,mult:mixedMult,orbit:[[...new Set([...mixedPairs.values()].map(x=>x[0]))].length,[...new Set([...mixedPairs.values()].map(x=>x[1]))].length],edges:new Set([...mixedPairs.values()].map(x=>x.slice(0,2).join(';'))).size},
  autSizes:A.map(a=>a.length),palettes:[...new Set([...pal[0],...pal[1]])].length};
}
if(typeof process==="object"){
 const st=process.argv[2];
 if(st==="join"){const file=require("node:fs");const S=process.argv.slice(3).map(x=>JSON.parse(file.readFileSync(x,"utf8")));console.log(JSON.stringify(join([S.filter(x=>x.i===0),S.filter(x=>x.i===1)]),null,2));}
 else if(st==="full"){
  const fs=require("node:fs"),[ten,mix,eleven]=["BOTH10-ATLAS","MIXED11-10-ATLAS","ISOLATED-COPIES"].map(n=>JSON.parse(fs.readFileSync("NEITHER-RICH-"+n+"-EXPECTED.jsonl","utf8")));
  console.log(JSON.stringify(join([0,1].map(i=>[runShard(i,0,4096)]),{ten,mix,eleven}),null,2));
 }
 else console.log(JSON.stringify(runShard(+st||0,+(process.argv[3]||0),+(process.argv[4]||32))));
}
