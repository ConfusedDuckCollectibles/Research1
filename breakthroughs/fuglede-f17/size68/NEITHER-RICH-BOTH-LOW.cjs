"use strict";
const p=17,F=Array.from({length:p},(_,i)=>i), m=x=>(x%p+p)%p, pos=F.slice(1,9), iv=F.map(x=>F.find(y=>y*x%p===1)??0), pow=(x,j)=>{let y=1;while(j--)y=y*x%p;return y};
const sq=pos.map(x=>x*x%p);
const caps=[9], out={};
function cat(cap,top){
 const d=top===8?4:2, no=top===8?3:4;
 const vals=F.map(o=>F.map(e=>[m(e+o),m(e-o)]).map(([a,b],e)=>[a,b,e]).filter(([a,b])=>a<=cap&&b<=cap).map(([a,b,e])=>[e,a+b,(a-4)**2+(b-4)**2]));
 const cache=new Map(),stats={}; let nodes=0,oddTight=0,leaf=0;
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
  const L=cache.get(key),co=[],v=new Uint8Array(8);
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
    let topc;if(top===8)topc=m(-pos.reduce((r,x,i)=>r+(m(v[i]+odd[i])+m(v[i]-odd[i]))*pow(x,8),0));
    else topc=a[3];
    const deg=top===8?(topc?8:6):7; // Bin 6 means all degrees <=6, not just 6.
    const k=deg+":"+score;
    stats[k]=(stats[k]??0)+1;
    return;
   }
   if(dep===0){for(let q=0;q<=cap;q++){co[0]=q;dfs(1,q,(q-4)**2);}return;}
   const i=T[dep-1];for(const [e,s,vq] of opt[i]){co[dep]=e;v[i]=e;dfs(dep+1,raw+s,q+vq);}
  }
  dfs(0,0,0);
 }
 for(let i=0;i<p**no;i++)oddEnumerate(i);
 return {stats,nodes,oddTight,leaf};
}
for(const cap of caps){
 const A=cat(cap,8),B=cat(cap,7);
 out[cap]={bins:[A.stats,B.stats],count:[A.nodes,A.oddTight,A.leaf,B.nodes,B.oddTight,B.leaf],
 max:[6,7,8].map(j=>Math.max(0,...Object.keys(j===7?B.stats:A.stats).filter(k=>+k.split(":")[0]===j).map(k=>+k.split(":")[1])))};

}

const stat=out[9].bins, allowed=(i,j)=>Object.keys(stat[i]).filter(k=>+k.split(":")[0]<=j&&+k.split(":")[1]>0).map(k=>+k.split(":")[1]);
const a6=allowed(0,6),a7=[...a6,...allowed(1,7)],a8=[...a7,...allowed(0,8)];
const extrema=[a6,a7,a8].map(a=>[Math.min(...a),Math.max(...a)]);
if(JSON.stringify(extrema)!=="[[68,204],[34,204],[16,276]]")throw Error("profile extrema");
const assert=(b,e)=>{if(!b)throw Error(e);};
const n0=2278,Q=19380,R=884;
assert(Q===2*(18*n0-307*102),"global energy");
const constant=n0*n0-2*102*18*n0+307*102**2;
assert(constant===18496,"second energy");
function lower(L,C,H){const sq=(L+C)*Q-L*C*H,w=Math.floor((sq-4*constant)/68);return {sq,w,n:Math.ceil(n0*n0/w)};}
const regimes={maxU:Math.floor((10*Q-34*n0)/R),firstLower:lower(34,204,176),maxU8:Math.floor((8*Q+16*276-34*n0)/R),m8Both:[],m9ZeroLower:lower(68,204,176),m9Zero:[],maxU9:Math.floor((9*Q+9*204-34*n0)/R),finalLower:lower(34,204,196)};
for(let u=69;u<=92;u++){
 const h=Math.ceil((u*u-217*u+12200)/4),need=R*u-77588,upper=16*276-64*(h-92);
 assert(h>92&&need>upper,"both M8 nonzero");
 regimes.m8Both.push([u,h,need,upper]);
}
for(let u=129;u<=131;u++){
 const low=176-Math.floor((116348-R*u)/68);
 const upper=Math.floor((u*u-181*u+9210)/20);
 assert(low>upper,"M9 zero");
 regimes.m9Zero.push([u,low,upper]);
}
assert(regimes.maxU===131&&regimes.firstLower.n===107&&regimes.maxU8===92&&regimes.m9ZeroLower.n===129&&regimes.maxU9===111&&regimes.finalLower.n===112,"bounds");
console.log(JSON.stringify({out,extrema,regimes}));
