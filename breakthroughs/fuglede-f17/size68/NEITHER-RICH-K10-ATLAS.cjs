"use strict";
// Full planar section test for spectral size 68.
const p=17,I=17,F=Array.from({length:p},(_,i)=>i),P=F.concat(I),m=x=>(x%p+p)%p;
const B=x=>1<<x,U=(1<<p)-1,ux=b=>P.filter(x=>b&B(x)), mask=t=>t.reduce((q,x)=>q|B(x),0);
const pop=new Uint8Array(1<<18);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
const iv=F.map(x=>x===0?0:F.find(y=>x*y%p===1));
const assert=(x,s)=>{if(!x)throw Error(s);};
const permutations=[
 P.map(x=>x===I?I:m(x+1)),P.map(x=>x===I?I:m(x*3)),P.map(x=>x===I?0:x===0?I:iv[x])
];
const gauge=B(0)|B(1)|B(I);
function reps(k){
 const done=new Uint8Array(1<<18),out=[];
 for(let j=0;j<done.length;j++)if(!done[j]&&pop[j]===k){
  const Q=[j];done[j]=1;
  for(let i=0;i<Q.length;i++){
   const S=ux(Q[i]);for(const v of permutations){const n=mask(S.map(x=>v[x]));
     if(!done[n]){done[n]=1;Q.push(n);}}
  }
  const g=Q.filter(q=>(q&gauge)===gauge).sort((a,b)=>a-b)[0];
  assert(g,"projective triple normalization");
  out.push({g,k,rawCount:Q.length,compat:Q.includes(mask([0,3,4,5,6,9]))});
 }
 return out;
}

const R=8, MAX=26,BAD=40,M=17**3;
const pw=F.map(x=>F.map(d=>{let v=1;while(d--)v=v*x%17;return v;}));
const pot=new Uint8Array(17*17*17);for(let v=0;v<pot.length;v++)pot[v]=v%17;
const choose=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1],[1,5,10,10,5,1],[1,6,15,20,15,6,1]];
const cl={4:[1,3,9,10],5:[1],6:[1,3]}, cat={};
function mk(a){let g=[],q=0,b=0;for(let t of F){const x=a.reduceRight((z,u)=>(z*t+u)%17,0);if(x>11)return null;g.push(x);q+=(x-4)**2;b+=x;}if(b!==68)return null;if(q%34)throw Error("variance");return {a:a.slice(),g,q:q/34};}
for(const d of [4,5,6])for(const z of cl[d]){
 const out=[], a=new Uint8Array(d+1);a[d]=z;
 function dfs(i){
  if(i===d-1){const A=mk(Array.from(a));if(A&&(d===6||A.q<=5))out.push(A);return;}
  for(let t=0;t<17;t++){a[i]=t;dfs(i+1);}
 }
 dfs(0);cat[d+":"+z]=out;
}
const local={};
for(const d of [4,5,6])for(let z=1;z<17;z++){
 let k=false;
 for(const c of cl[d])for(let r=1;r<17;r++)if(!k&&c*pw[r][d]%17===z)k=[c,r];
 if(!k)throw Error("power phases");
 const [c,r]=k;
 // In the sextic branch the next-to-leading term has been killed globally.
 const L=cat[d+":"+c].map(X=>({a:X.a.map((t,j)=>t*pw[r][j]%17),g:F.map(t=>X.g[t*r%17]),q:X.q}));
 if(d===6)local[d+":"+z]=L;
 else{
  const out=[];
  for(const v of L)for(const h of F){
   const a=Array(d+1).fill(0);
   for(let i=0;i<=d;i++)for(let j=0;j<=i;j++)a[j]=(a[j]+v.a[i]*choose[i][j]*pw[h][i-j])%17;
   out.push({a,g:F.map(t=>v.g[(t+h)%17]),q:v.q});
  }
  local[d+":"+z]=out;
 }
}
const packing=gs=>gs.map((r,i)=>[i,r]);
const min=x=>x.reduce((a,v)=>Math.min(a,v.q),BAD);
function profiles(x,w){
 const mins=new Uint8Array(17).fill(BAD),n2=Array.from({length:17},()=>new Uint8Array(17).fill(BAD)),
 opts=Array.from({length:17},()=>Array.from({length:17},()=>[]));
 for(const u of x){const b=u.a[3]*iv[w]%17,c=u.a[2]*iv[w]%17,q=u.q;
  mins[b]=Math.min(mins[b],q);n2[b][c]=Math.min(n2[b][c],q);opts[b][c].push(u);
 }
 return {mins,n2,opts};
}
function one(T,mask,mode,phase){
 const W=T.map(s=>iv[T.reduce((z,t)=>t===s?z:m(z*(s-t)),1)]);
 const C={mask,T,mode,phase,shell:0,cubic:0,quad:0,variance:0,line:0,constant:0,good:0,models:[]};
 const lagcache=new Map(), tab=T.map(t=>F.map(y=>m(y-t)));
 function join(K,blocked,callback){
  const best=blocked.map(a=>Math.min(...a)),base=best.reduce((a,b)=>a+b,0);
  if(base>MAX)return;
  const L=blocked.map((v,i)=>F.filter(t=>base+v[t]-best[i]<=MAX));
  const order=[0,1,2,3,4,5,6,7].sort((a,b)=>L[a].length-L[b].length||a-b);
  const key=K+":"+order.join("");let weights=lagcache.get(key);
  if(!weights){
   const p=order.slice(0,K).map(i=>T[i]);
   weights=order.slice(K).map(j=>p.map((s,i)=>p.reduce((z,t,k)=>i===k?z:m(z*(T[j]-t)*iv[m(s-t)]),1)));
   lagcache.set(key,weights);
  }
  const H=new Uint8Array(8),vals=Array.from({length:K+1},()=>new Uint8Array(R-K));
  function go(k,cost){
   if(k===K){
    for(let i=K;i<R;i++){const a=order[i],t=vals[k][i-K];H[a]=t;cost+=blocked[a][t]-best[a];if(cost>MAX)return;}
    callback(H,cost);return;
   }
   const i=order[k],from=vals[k],to=vals[k+1];
   for(const a of L[i]){
    const c=cost+blocked[i][a]-best[i];if(c>MAX)continue;H[i]=a;
    // At most three or four interpolation targets; small integer lookup mod.
    for(let j=0;j<R-K;j++)to[j]=pot[from[j]+weights[j][k]*a];
    go(k+1,c);
   }
  }
  go(0,base);
 }
 function shell(x){
  if(x.some(u=>!u))return;
  const bMin=x.map(u=>Math.min(...u.mins));if(bMin.reduce((a,b)=>a+b,0)>MAX)return;
  C.shell++;
  join(4,x.map(u=>u.mins),(b)=>{
   C.cubic++;
   const pp=x.map((u,i)=>u.n2[b[i]]);
   join(5,pp,(c,cost)=>{
    C.quad++;
    const L=x.map((u,i)=>u.opts[b[i]][c[i]]),tail=Array(9).fill(0),t=[];
    for(let i=7;i>=0;i--)tail[i]=tail[i+1]+min(L[i]);
    if(tail[0]!==cost)throw Error("cost");
    function dfs(i,qq,a0,a1,a1s){
     if(i<8){for(const u of L[i])if(qq+u.q+tail[i+1]<=MAX){
      t[i]=u;dfs(i+1,qq+u.q,a0+u.a[0],a1+u.a[1],a1s+u.a[1]*T[i]);
     }return;}
     if(qq!==MAX)return;C.variance++;
     if(a1%17||a1s%17)return;C.line++;
     if(a0%17!==11)return;C.constant++;
     let n=0;const Q=[];
     for(const x of F)for(const y of F){
      let v=-28;for(let i=0;i<8;i++)v+=t[i].g[m(y-T[i]*x)];
      if(v!==0&&v!==17)return;
      if(v){n++;Q.push(17*x+y);}
     }
     if(n!==68)throw Error("mass");
     const profile=P.map(s=>F.map(v=>Q.filter(Pt=>{const x=Math.floor(Pt/17),y=Pt%17;
      return (s===17?x:m(y-s*x))===v;}).length));
     for(const s of P)if(profile[s].some((v,z)=>v!==(T.includes(s)?t[T.indexOf(s)].g[z]:4)))throw Error("Radon");
     C.good++;C.models.push({a:t.map(z=>z.a),Q,peak:Math.max(...profile.flat())});
    }
    dfs(0,0,0,0,0);
   });
  });
 }
 if(mode===6){
  const axis=W.map(w=>{
   const by=Array.from({length:17},()=>[]);
   for(const f of local["6:"+(phase*w%17)])by[f.a[4]*iv[w]%17].push(f);
   return by.map(L=>L.length?profiles(L,w):null);
  });
  for(const a of F)for(const b of F)for(const c of F)
   shell(T.map((s,i)=>axis[i][m(a+b*s+c*s*s)]));
 }else{
  const axis=W.map(w=>{
   const L=Array.from({length:17},()=>new Array(17).fill(null));
   for(const n of F){
    for(const k of F){
     const all=n?local["5:"+(n*w%17)]:k?local["4:"+(k*w%17)]:[];
     const z=n?all.filter(v=>v.a[4]===k*w%17):all;
     if(z.length)L[n][k]=profiles(z,w);
    }
   }return L;
  });
  for(const [a,b] of [[1,0],...F.map(v=>[v,1])])for(const c of F)
   shell(T.map((s,i)=>axis[i][m(a+b*s)][m(b?c:c*s*s)]));
 }
 return C;
}
const ts=reps(8).map(({g,rawCount})=>{
 const xo=ux(g),d=F.find(s=>!xo.includes(s));
 const T=xo.map(s=>s===17?0:iv[m(s-d)]).sort((a,b)=>a-b);
 return {g,T,rawCount};
});
if(ts.length!==17||ts.reduce((s,v)=>s+v.rawCount,0)!==43758)throw Error("orbit count");
const ops=typeof process==="object"?process.argv.slice(2):[],start=+(ops[0]??0),end=+(ops[1]??17);
const out=[];
for(let i=start;i<end;i++){
 const {g,T}=ts[i];out.push(one(T,g,5,0),one(T,g,6,1),one(T,g,6,3));
}
console.log(JSON.stringify({start,end,orbits:ts,catalogSizes:Object.fromEntries(Object.entries(cat).map(([k,v])=>[k,v.length])),out}));
