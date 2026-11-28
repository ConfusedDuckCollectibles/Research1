'use strict';

const p=17,F=Array.from({length:p},(_,i)=>i),m=x=>(x%p+p)%p, phase={1:[1],2:[1,3],3:[1],4:[1,3,9,10],5:[1],6:[1,3]};
const result={};
for(const cap of [9,10,11,12]){
 let bins=[];
 for(let d=1;d<=6;d++){
  let B={},count=0;
  for(let lead of phase[d])for(let j=0;j<p**(d-1);j++){
   let k=j,a=Array.from({length:d-1},()=>{let v=k%p;k=k/p|0;return v});
   a.push(0,lead);let g=[],q=0,S=0;
   for(let x of F){let r=0;for(let i=d;i>=0;i--)r=(r*x+a[i])%p;if(r>cap){q=-1;break;}g.push(r);S+=r;q+=(r-4)**2;}
   if(q<0||S!==68)continue;
   B[q]=(B[q]??0)+1;count++;
  }
  bins.push({d,count,bins:B});
 }
 const all=bins.flatMap(z=>Object.keys(z.bins).map(Number));
 result[cap]={extrema:[Math.min(...all),Math.max(...all)],bins};
}

function cap10Septic(){const sq=Array.from({length:8},(_,i)=>(i+1)**2%17),pos=F.slice(1,9),iv=F.map(x=>F.find(y=>y*x%17===1)??0);const cap=10,top=7;
 const d=top===8?4:2, no=top===8?3:4;
 const vals=F.map(o=>F.map(e=>[m(e+o),m(e-o)]).map(([a,b],e)=>[a,b,e]).filter(([a,b])=>a<=cap&&b<=cap).map(([a,b,e])=>[e,a+b,(a-4)**2+(b-4)**2]));
 const cache=new Map(),stats={},ex={}; let nodes=0,oddTight=0,leaf=0,sum=0;
 function make(T){
  const zs=[0,...T.map(i=>sq[i])];return sq.map(a=>zs.map((r,i)=>zs.reduce((k,s,j)=>i===j?k:m(k*(a-s)*iv[m(r-s)]),1)));
 }
 function oddEnumerate(code){
  let a=Array.from({length:no},()=>{const t=code%p;code=code/p|0;return t;});
  if(top===7&&a[3]===0)return;
  const odd=pos.map(x=>{let y=0;for(let k=no-1;k>=0;k--)y=(y*x*x+a[k])%p;return y*x%p;});
  const opt=odd.map(x=>vals[x]);if(opt.some(t=>!t.length))return;oddTight++;
  const order=F.slice(0,8).sort((i,j)=>opt[i].length-opt[j].length||i-j),T=order.slice(0,d).sort((i,j)=>i-j),rest=order.slice(d),key=T.join(',');
  if(!cache.has(key))cache.set(key,make(T));
  const L=cache.get(key),co=[],newSum=new Uint8Array(9),qA=new Int16Array(9),v=new Uint8Array(8);
  function dfs(dep,raw,q){
   nodes++;
   if(raw>68)return;
   if(dep===d+1){
    leaf++;let score=q, mass=raw;
    for(let e=0;e<rest.length;e++){
     const i=rest[e],l=L[i];let w=0;for(let j=0;j<=d;j++)w+=l[j]*co[j];
     w%=p;const z=m(w+odd[i]),u=m(w-odd[i]);if(z>cap||u>cap)return;v[i]=w;mass+=z+u;if(mass>68)return;score+=(z-4)**2+(u-4)**2;
    }
    if(mass!==68)return;
    const topc=a[3];
    const deg=top===8?(topc?8:6):7;
    const k=deg+":"+score;
    stats[k]=(stats[k]??0)+1;
    if(!ex[k])ex[k]=F.map(x=>x===0?co[0]:x<=8?m(v[x-1]+odd[x-1]):m(v[16-x]-odd[16-x]));
    return;
   }
   if(dep===0){for(let q=0;q<=cap;q++){co[0]=q;dfs(1,q,(q-4)**2);}return;}
   const i=T[dep-1];for(const [e,s,vq] of opt[i]){co[dep]=e;v[i]=e;dfs(dep+1,raw+s,q+vq);}
  }
  dfs(0,0,0);
 }
 for(let i=p**3;i<2*p**3;i++)oddEnumerate(i); // normalized leading coefficient 1; seventh powers are bijective
 return {stats,ex,nodes,oddTight,leaf};
}


const P=[[1,16],[2,13],[3,7],[4,13],[5,6],[8,1],[9,16],[12,11],[13,4],[14,10],[15,4],[16,1]],iv=F.map(x=>F.find(y=>m(x*y)===1)??0);
const assert=(b,s)=>{if(!b)throw Error(s);};
const power=(x,e)=>{let q=1;while(e--)q=q*x%p;return q;};
const rows=[],basis=[],ranks=[];
for(let e=0;e<=5;e++){
 for(let i=0;i<=e;i++){
  let a=P.map(([x,y])=>m(power(x,i)*power(y,e-i)));
  for(const [r,j] of rows){const v=a[j];a=a.map((u,k)=>m(u-v*r[k]));}
  const j=a.findIndex(Boolean);if(j<0)continue;
  const k=iv[a[j]];rows.push([a.map(v=>m(k*v)),j]);basis.push([i,e-i]);
 }
 ranks.push(rows.length);
}
const degreeSum=basis.reduce((z,[a,b])=>z+a+b,0),detDegrees=[6*12+2*degreeSum,17*12-68];
assert(ranks.join()==="1,3,6,9,11,12"&&degreeSum===30&&detDegrees.join()==="132,136","Gram basis");
const cap10=cap10Septic(),septice=Object.keys(cap10.stats).map(x=>+x.split(":")[1]),septicExtrema=[Math.min(...septice),Math.max(...septice)];
assert(result[10].extrema.join()==="68,272"&&result[11].extrema.join()==="68,272"&&result[12].extrema.join()==="68,340"&&septicExtrema.join()==="34,272","variance");
const Q=19380,R=884,N=2278,subtract=73984;
function bound(H,L,C,e){
 const sq=(L+204)*Q-L*204*H+e*(C-L)*(C-204), energy=Math.floor((sq-subtract)/68);
 return {sq,energy,n:Math.ceil(N*N/energy)};
}
const maxU=C=>Math.floor((9*Q+9*C-34*N)/R);
const up12=maxU(340),up10=maxU(272),upY=maxU(512),hi=bound(176,68,340,9),zero=bound(176,68,272,9),initial=bound(193,34,272,9),refined=bound(193,34,272,5);
assert([up12,up10,upY,hi.n,zero.n,initial.n,refined.n].join()==="113,112,114,115,123,106,108","energy");
const factors=Array.from({length:4},(_,i)=>{const M=6+i,d=9-M;return [M,11*M+(d>=2?1+18*(d-1):0)];});
assert(Math.max(...factors.map(z=>z[1]))===103,"factor bound");
const deficit=[];
for(let u=108;u<=112;u++){
 const g=Math.floor((u*u-145*u+6140)/20), need=R*u-(9*Q-34*N), can=5*272-34*(193-g);
 assert(need>can,"final deficit");
 deficit.push([u,g,need,can]);
}
console.log(JSON.stringify({catalogueDegree6:result,septicCap10:{stats:cap10.stats,extrema:septicExtrema},gram:{P,basis,ranks,degreeSum,detDegrees},energy:{up12,up10,upY,hi,zero,initial,refined,factors,deficit}}));
