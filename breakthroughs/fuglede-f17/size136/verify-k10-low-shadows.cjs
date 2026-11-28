const F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17,P=F.concat(17),I=F.map(x=>F.find(y=>m(x*y)===1));
const W=F.flatMap(x=>F.filter(y=>m(-2*x*x+6)+m(y*y+6)+m(-2*(y-x)**2+6)+m((y-2*x)**2+6)===41).map(y=>[x,y]));
const bad=[0,1,2,17];const mask=T=>T.reduce((s,v)=>s|1<<v,0);
function project(d){const G=F.map(()=>[]);for(const[x,y]of W)G[d===17?x:m(y-d*x)].push(d===17?y:x);return G;}
function canon(A){let b=1<<17;for(const c of F.slice(1))for(const d of F)b=Math.min(b,mask(A.map(x=>m(c*x+d))));return b;}
const wset=new Set(W.map(([x,y])=>17*x+y)),aut=[];
for(const a of F)for(const b of F)for(const c of F)for(const d of F){
 if(m(a*d-b*c)===0)continue;
 if(!bad.every(t=>{const x=t===17?b:m(a+b*t),y=t===17?d:m(c+d*t);return bad.includes(x?m(y*I[x]):17)}))continue;
 for(const u of F)for(const v of F)if(W.every(([x,y])=>wset.has(17*m(a*x+b*y+u)+m(c*x+d*y+v))))aut.push([a,b,c,d,u,v]);
}
function autDir([a,b,c,d],t){const x=t===17?b:m(a+b*t),y=t===17?d:m(c+d*t);return x?m(y*I[x]):17;}
const seen=new Set();let charts=[];
for(const d of P)if(!bad.includes(d)&&!seen.has(d)){
 const orbit=[...new Set(aut.map(g=>autDir(g,d)))].sort((a,b)=>a-b);orbit.forEach(s=>seen.add(s));
 const T=project(d).map(A=>({A,b:canon(A)}));charts.push({d,orbit,T,h:T.reduce((o,x)=>(o[x.b]=(o[x.b]??0)+1,o),{})});
}

const req=(ok,msg)=>{if(!ok)throw Error(msg);};
const tcan=new Uint32Array(1<<17), rep=[];
for(let b=0;b<1<<17;b++)if(!tcan[b]&&F.filter(x=>b>>x&1).length===8){
 const D=F.filter(x=>b>>x&1);rep.push(b);
 for(const a of F.slice(1))for(const c of F){const g=mask(D.map(x=>m(a*x+c)));if(tcan[g]&&tcan[g]!==b)throw Error("AGL orbit");tcan[g]=b}
}
req(rep.length===95,"domain orbit count");
const ID=new Map(rep.map((a,i)=>[a,i]));
const xy=F.flatMap(x=>F.map(y=>[x,y])), B=new Map(), Bs={W:0,T:0,five:0,six:0};
req(raw.length===2&&raw[0].length===26&&raw[1].length===440,"catalogue input scope");
function feed(Q,tag){
 req(Q.length===136,"mass");
 for(const d of P){
  const L=F.map(()=>[]);for(const [x,y]of Q)L[d===17?x:m(y-d*x)].push(d===17?y:x);
  if(L.some(x=>x.length!==8))continue;
  const S=L.map(p=>ID.get(tcan[mask(p)]));if(S.some(x=>x===undefined))throw Error("canon");
  Bs[tag]++;
  B.set(String.fromCharCode(...S),S);
 }
}
feed(W,"W");feed(xy.filter(([x,y])=>x+y>=17),"T");
for(const {SP6,coeff} of raw.flat()){
 const n=SP6.length,off=9*(n-1);
 const V=coeff.map(([a,b,c,d,l])=>F.map(t=>m(a*t**(n-2)+b*t*t+c*t+d)+17*(l>>t&1)));
 const Q=xy.filter(([x,y])=>{
  let g=0;for(let i=0;i<n;i++)g+=V[i][m(y-SP6[i]*x)];
  if(g!==off&&g!==off+17)throw Error("nonboolean");return g===off;
 });
 feed(Q,n===5?"five":"six");
}
const perm=new Map();
for(const q of B.values())for(const a of F.slice(1))for(const c of F){
 const v=F.map(t=>q[(a*t+c)%17]);const key=String.fromCharCode(...v);
 if(!perm.has(key))perm.set(key,Uint8Array.from(v));
}
const ind=Array.from({length:95},()=>Array.from({length:95},()=>[]));
for(const p of perm.values())ind[p[0]][p[1]].push(p);
const result=[];
let tests=0,accept=0;
req(data.G.length===242&&data.G.every(g=>!g.highs),"two-high input scope");
for(const g of data.G){
 const row=g.M.map(T=>T.map(X=>X.map(i=>ID.get(i))));
 req(row.every(T=>T.length&&T.every(X=>X.length===6&&X.every(i=>i!==undefined))),"shape domain data");
 const cap=[];
 for(let j=0;j<g.axes.length;j++){
  const allow=row.map(T=>new Set(T.map(X=>X[j])));
  const starts=[...allow[0]].flatMap(a=>[...allow[1]].map(b=>ind[a][b]));
  let stage=0;
  for(const L of starts)for(const p of L){
   tests++;
   if(F.every(t=>allow[t].has(p[t])))stage++;
  }
  if(stage)accept++;
  cap.push(stage);
 }
 result.push({i:g.i,r:g.r,S:g.S,cap});
}
return {Bs,baseSequences:B.size,labelledSequences:perm.size,initial:result.length,tests,accept,result};
