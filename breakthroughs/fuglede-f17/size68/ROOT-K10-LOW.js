// Boolean cardinality 68, K=10, three 12-rich PGL orbits, degree<=5 profiles only.
const p=17,F=Array.from({length:17},(_,i)=>i),m=x=>(x%17+17)%17,iv=F.map(v=>v?F.find(w=>v*w%17===1):0);
const S=Array.from({length:6},(_,r)=>F.map(s=>s**r%17));
const pows=(x,d)=>{let n=1;for(let i=0;i<d;i++)n=n*x%17;return n;};
const mk=(co)=>{let g=[],q=0,b=0;for(let t of F){const a=co.reduceRight((x,y)=>(t*x+y)%17,0);if(a>12)return null;g.push(a);q+=(a-4)**2;b+=a;}return b===68?{co,g,q}:null;};
const local4=Array.from({length:17},()=>[]),local5=Array.from({length:17},()=>Array.from({length:17},()=>[]));
for(let a=1;a<17;a++)for(let b of F)for(let c of F)for(let d of F){
 const f=mk([d,c,b,0,a]);if(f&&f.q<=170)local4[a].push(f);
}
for(let z=1;z<17;z++){
 let fac=pows(z,13);
 for(let b of F)for(let c of F)for(let d of F)for(let e of F){
   const q=mk([e,d,c,b,0,z]);if(!q||q.q>170)continue;
   for(let sh of F){
    const cs=Array.from({length:6},()=>0);let comb=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1],[1,5,10,10,5,1]];
    for(let j=0;j<=5;j++)for(let d=0;d<=j;d++)cs[d]=m(cs[d]+q.co[j]*comb[j][d]*pows(sh,j-d));
    local5[z][cs[4]].push({co:cs,q:q.q,g:F.map(t=>q.g[m(t+sh)])});
   }
 }
}
function allShifts(f){
 const out=[];for(let sh of F){let cs=Array(6).fill(0);let comb=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
 for(let j=0;j<=4;j++)for(let d=0;d<=j;d++)cs[d]=m(cs[d]+f.co[j]*comb[j][d]*pows(sh,j-d));
 out.push({co:cs,q:f.q,g:F.map(t=>f.g[m(t+sh)])});}return out;
}
for(let z=1;z<17;z++)local4[z]=local4[z].flatMap(allShifts);
const raw=[131391,131543,131943];
const out=[];
for(const mask of raw){
 let T=Array.from({length:18},(_,x)=>x).filter(x=>(mask>>x)&1);const c=F.find(x=>!T.includes(x));T=T.map(x=>x===17?0:iv[m(x-c)]).sort((a,b)=>a-b);
 const W=T.map(s=>iv[T.reduce((z,t)=>t===s?z:m(z*(s-t)),1)]);
 let viable=0,variance=0,c3=0,c2=0,c1=0,c0=0,good=0;
 for(const [a,b] of [[1,0],...F.map(a=>[a,1])])for(const w of F){
  const L=T.map((t,i)=>{const a5=m(W[i]*(a+b*t)),a4=m(W[i]*(b?w:w*t*t));return a5?local5[a5][a4]:local4[a4];});
  if(L.some(x=>!x.length))continue;
  const minima=L.map(xs=>Math.min(...xs.map(x=>x.q))),tail=[0];for(let i=7;i>=0;i--)tail.unshift(tail[0]+minima[i]);
  if(tail[0]>884)continue;viable++;
  let pick=[];
  const chk=(d)=>{for(let j=0;j<=d;j++)if(m(pick.reduce((z,x,i)=>z+x.co[d]*S[j][T[i]],0)))return false;return true;};
  function walk(i,q){
    if(i<8){for(const x of L[i])if(q+x.q+tail[i+1]<=884){pick[i]=x;walk(i+1,q+x.q);}return;}
    if(q!==884)return;variance++;
    if(!chk(3))return;c3++;
    if(!chk(2))return;c2++;
    if(!chk(1))return;c1++;
    if(m(pick.reduce((z,x)=>z+x.co[0],0)-28))return;c0++;
    const G=F.flatMap(x=>F.map(y=>(pick.reduce((z,r,i)=>z+r.g[m(y-T[i]*x)],0)-28)/17));
    if(G.some(x=>x!==0&&x!==1)||G.reduce((z,x)=>z+x,0)!==68)return;good++;
  }
  walk(0,0);
 }
 out.push({mask,T,viable,variance,c3,c2,c1,c0,good});
}
console.log(JSON.stringify(out));
