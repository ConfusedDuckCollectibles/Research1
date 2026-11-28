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

const req=(z,s)=>{if(!z)throw Error(s)};
req(W.length===136&&aut.length===16&&charts.length===3,"Wang");
const pop=new Uint8Array(1<<16);for(let i=1;i<1<<16;i++)pop[i]=pop[i>>1]+(i&1);
const canonMask=[...new Set(charts.flatMap(c=>c.T.map(x=>x.b)))].sort((a,b)=>a-b),
 D=canonMask.map(b=>F.filter(x=>b>>x&1));
for(const C of charts)for(const q of C.T){
 q.i=canonMask.indexOf(q.b);q.sc=F.slice(1).find(a=>F.some(b=>mask(q.A.map(t=>m(a*t+b)))===q.b));
 if(!q.sc)throw Error("domain gauge");
}
const exact=new Map();let nodes=0,terms=0,maskCount=0;
const SList=Array.from({length:1<<16},(_,i)=>i).filter(i=>pop[i]===10);
const nword=(SList.length+31)>>5, FULL=(1<<16)-1;
const enc=s=>1<<(s-1);
const slopeMap=F.map(()=>new Uint16Array(1<<16));
for(const a of F.slice(1))for(let i=1;i<1<<16;i++){
 const lead=i&(-i), b=32-Math.clz32(lead);slopeMap[a][i]=slopeMap[a][i^lead]|enc(m(a*b));
}
function table(i,j){
 const key=17*i+j;if(exact.has(key))return exact.get(key);
 const X=D[i],Y=D[j], rev=X.map((a,i)=>X.map((b,j)=>i===j?0:I[m(a-b)]));
 const use=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>Y.map(c=>Y.map(d=>m((c-d)*rev[i][j])))));
 const y=new Uint8Array(8);
 let good=new Set();
 function step(i,unused,S){
  nodes++;
  if(i===8){good.add(S);terms++;return;}
  for(let U=unused;U;U&=U-1){
   let b=U&-U,z=31-Math.clz32(b);let M=S,n0=0,n1=0,n2=0;
   for(let j=0;j<i;j++){
    const s=use[i][j][z][y[j]], bit=enc(s);
    if(n2&bit){M=-1;break;}
    n2|=n1&bit;n1|=n0&bit;n0|=bit;
    M|=bit;
   }
   if(M<0||pop[M]>10)continue;y[i]=z;step(i+1,unused^b,M);
  }
 }
 step(0,255,0);
 // Quantify existence. For expansion row data store one bit per feasible 10-palette.
 const B=new Uint8Array(1<<16);
 for(const p of good){
  function more(s,A,d){
   if(!d){B[s]=1;return;}
   for(let q=A;q&&pop[q]>=d;q&=q-1){const v=q&-q;more(s|v,q^v,d-1);}
  }
  more(p,FULL^p,10-pop[p]);
 }
 maskCount+=good.size;exact.set(key,B);return B;
}
const fast=new Map();
function compatible(x,y){
  const a=m(y.sc*I[x.sc]), key=65536*x.i+256*y.i+a;
  if(!fast.has(key)){
   const B=table(x.i,y.i),Z=new Uint32Array(nword);
   for(let j=0;j<SList.length;j++)if(B[slopeMap[a][SList[j]]])Z[j>>5]|=1<<(j&31);
   fast.set(key,Z);
  }
  return fast.get(key);
}
let configs=0,gaps=0,passCount=0,minRecords=[],empties={};
for(const [i,u] of charts.entries())for(const [j,v] of charts.entries())for(const r of F.slice(1))for(const c of F){
 configs++;
 const L=F.map(t=>compatible(u.T[t],v.T[m(r*t+c)]));let score=0,first=[];
 for(let s=0;s<nword;s++){
  let ok=0xffffffff;for(const B of L)ok&=B[s];
  if(!ok)continue;
  score+=pop[ok&65535]+pop[(ok>>>16)&65535];
  for(let w=ok;w&&first.length<4;w&=w-1)first.push(SList[32*s+31-Math.clz32(w&-w)]);
 }
 if(score){gaps++;passCount+=score;
  const all=[];for(let w=0;w<nword;w++) {let v=0xffffffff;for(const B of L)v&=B[w];for(;v;v&=v-1)all.push(SList[32*w+31-Math.clz32(v&-v)]);}
  minRecords.push({i,j,r,c,score,all});}
 else empties[i+","+j]=(empties[i+","+j]??0)+1;
}

const cmap=new Uint32Array(1<<17);
for(let b=0;b<1<<17;b++)if(!cmap[b]&&F.filter(x=>b>>x&1).length===8){
 const D=F.filter(x=>b>>x&1);
 for(const a of F.slice(1))for(const c of F){const g=mask(D.map(x=>m(a*x+c)));if(cmap[g]&&cmap[g]!==b)throw Error("AGL orbit");cmap[g]=b}
}
function matchRows(X,Y,S){
 const A=[],Q=new Int8Array(8),ig=X.map((a,i)=>X.map((b,j)=>i===j?0:I[m(a-b)]));
 function D($i,U){
  if($i===8){A.push(Array.from(Q));return;}
  for(let k=U;k;k&=k-1){
   const bit=k&-k,j=31-Math.clz32(bit),y=Y[j];
   let c=0,d=0,e=0,good=true;
   for(let l=0;l<$i;l++){
    const s=m((y-Q[l])*ig[$i][l]), b=enc(s);
    if(!s||!(S&b)||(e&b)){good=false;break;}
    e|=d&b;d|=c&b;c|=b;
   }
   if(good){Q[$i]=y;D($i+1,U^bit);}
  }
 }
 D(0,255);return A;
}
const G=[];
let totalRows=0,maxRows=0,hiStats={};
for(const {i,j,r,c,all} of minRecords)for(const S of all){
 const u=charts[i],v=charts[j];
 if(i!==j||c)throw Error("pair result normalization");
 const axes=F.slice(1).filter(d=>!(S&enc(d)));
 const M=F.map(t=>{
  const X=u.T[t].A,Y=v.T[m(r*t+c)].A,R=matchRows(X,Y,S);
  req(R.length,"pair comparison");
  totalRows+=R.length;maxRows=Math.max(maxRows,R.length);
  return R.map(y=>axes.map(d=>cmap[mask(X.map((x,a)=>m(y[a]-d*x)))]));
 });
 const allowed=axes.map((d,k)=>F.slice(1).filter(r1=>F.every(t=>M[t].some(u1=>u1[k]===u.T[m(r1*t)].b))));
 const highs=allowed.filter(q=>q.length).length;
 hiStats[i+","+highs]=(hiStats[i+","+highs]??0)+1;
 G.push({i,r,S,axes,M,allowed,highs});
}
return {configs,gaps,passCount,empties,nodes,terms,maskCount,hiStats,totalRows,maxRows,G};
