import fs from 'node:fs';
const START=Number(process.argv[3]??0),STOP=Number(process.argv[4]??10000);

const M=x=>((x%19)+19)%19;
const add=(a,b)=>M(a%19+b%19)+19*M((a/19|0)+(b/19|0));
const neg=a=>M(-(a%19))+19*M(-(a/19|0));
const mul=(a,b)=>{const x=a%19,y=a/19|0,z=b%19,t=b/19|0;return M(x*z+2*y*t)+19*M(x*t+y*z)};
const pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1;}return a};
const inv=Array.from({length:361},(_,i)=>pow(i,359));
const sq=Array.from({length:361},()=>[]);for(let i=0;i<361;i++)sq[mul(i,i)].push(i);
const conj=x=>x%19+19*M(-(x/19|0));
const chi=Array.from({length:361},(_,i)=>{const q=pow(i,120);return q===1?0:q===7?1:q===11?2:-1;});
if(pow(7,3)!==1||pow(11,3)!==1)throw Error("cubic units");
const mod=x=>((x%3)+3)%3;
function geom(a,b){
 const pts=[];for(let x=0;x<361;x++){const x2=mul(x,x),v=add(add(mul(x2,x),mul(a,x)),b);
  for(const y of sq[v]){if(x*361+y>conj(x)*361+conj(y))continue;pts.push({x,y,x2,d:x<19&&y<19?1:2});}}
 return pts;
}
function rx(P,v,w){return add(mul(v,P.x),mul(w,P.y));}
function build(pts,c,e){
 const [u,v,w,z]=c,ns=e===1?1:2;
 const rows=Array.from({length:6859},()=>[]),ct=new Uint8Array(6859);
 const vars=[];
 for(const P of pts){
   const f=mul(ns,add(add(add(u,mul(v,P.x)),mul(w,P.y)),mul(z,P.x2)));
   const zs=sq[f];if(zs.length===0||(P.d===1&&f&&zs[0]>=19))continue;
   let j=f?vars.push({...P,z:zs[0]})-1:-1;
   for(let k=0;k<zs.length;k++){
    const Z=zs[k];
    for(let w=1;w<19;w++){
     const R=add(Z,neg(mul(w,P.y)));
     if(P.x<19){
      if(R>=19)continue;
      for(let v=0;v<19;v++){const u=M(R-v*P.x),i=u+19*v+361*w;ct[i]+=P.d;if(f)rows[i].push([j,k?2:1]);}
     }else{
      const v=M((R/19|0)*inv[P.x/19|0]),u=M(R%19-v*(P.x%19));
      const i=u+19*v+361*w;ct[i]+=P.d;if(f)rows[i].push([j,k?2:1]);
     }
    }
   }
 }
 return {vars,rows:rows.flatMap((R,i)=>ct[i]===6?[{R,i}]:[])};
}

function allsolve(vars,rows,a,n1){
 const n=vars.length, R=vars.filter(p=>p.d===1).length, B=vars.map((P,j)=>P.d===2?j:-1).filter(j=>j>=0),m=B.length;
 const basis=Array(n);let rank=0, needs=0; let conflict=0n; const bb=Array.from({length:n+m},(_,i)=>1n<<BigInt(i)), map=new Map(bb.map((v,i)=>[v,i])), mask=(1n<<BigInt(n))-1n; const plus=(A,B)=>{let [a,b]=A,[c,d]=B;return [(~(a|b)&c)|(a&~(c|d))|(b&d),(~(a|b)&d)|(b&~(c|d))|(a&c)]};
 const dl=vars.map(P=>{const y1=mul(add(mul(3,P.x2),a),inv[mul(2,P.y)]);return y1});
 const coeffs=vars.f_dummy;
 const [c0,cx,cy,cz]=current;
 const zs=vars.map((P,k)=>mul(mul(twist,add(add(cx,mul(cy,dl[k])),mul(mul(2,cz),P.x))),inv[mul(2,P.z)]));
 for(const {R: row,i} of rows){
   const u=i%19,v=(i/19|0)%19,w=i/361|0;
   let x=[0n,0n];
   for(const [k,k0] of row)x[k0-1]|=bb[k];
   for(let k=0;k<m;k++){
     const j=B[k];
     const P=vars[j],h=add(u,rx(P,v,w)),z1=add(P.z,neg(h)),z2=add(neg(P.z),neg(h));
     let q=1;
     if(!z1||!z2){
       const h1=add(v,mul(w,dl[j])); const f=!z1?add(zs[j],neg(h1)):add(neg(zs[j]),neg(h1));
       if(!f)throw Error("multiple zero");
       q=!z1?mul(f,inv[z2]):mul(z1,inv[f]);
     }else q=mul(z1,inv[z2]);
     const a=chi[q];if(a<0)throw Error('zero unit');if(a)x[a-1]|=bb[n+k];
   }

   for(;;){
     let u=(x[0]|x[1])&mask;
     if(!u){conflict|=x[0]|x[1];break;}
     const at=u&(-u),k=map.get(at),s1=(x[0]&at)!==0n;
     if(!basis[k]){basis[k]=s1?x:[x[1],x[0]];rank++;break;}
     const y=basis[k]; x=plus(x,s1?[y[1],y[0]]:y);
   }
 }
 const tally=Array(m).fill(0),spl=Array(m).fill(0);let forced=0;
 for(let k=n-1;k>=0;k--){
   if(!basis[k])continue;
   let b=basis[k],toDo=(b[0]|b[1])&mask&~((bb[k]<<1n)-1n);
   while(toDo){
       const at=toDo&(-toDo),j=map.get(at);toDo^=at;
       if(basis[j]){const y=basis[j],s1=(b[0]&at)!==0n;b=plus(b,s1?[y[1],y[0]]:y);
         toDo=(b[0]|b[1])&mask&~((at<<1n)-1n);}
   }
   basis[k]=b;
   if(vars[k].d===1&&((b[0]|b[1])&mask)===bb[k]){
      forced++;for(let i=0;i<m;i++)if(B[i]!==k){if((b[0]|b[1])&bb[n+i])tally[i]++;else spl[i]++;}
   }
 }

 const free=[],rat=[];
 for(let j=0;j<n;j++)if(vars[j].d===1)rat.push(j);
 for(let j=0;j<n;j++)if(!basis[j]&&rat.some(p=>p===j||(basis[p]&&((basis[p][0]|basis[p][1])&bb[j]))))free.push(j);
 const min=Array(m).fill(Infinity);
 const coeff=(b,j)=>!b?0:(b[0]&bb[j])?1:(b[1]&bb[j])?2:0;
 if(free.length>9)throw Error("too many free rational variables: "+free.length);
 for(let s=0;s<3**free.length;s++){
   let f=s,values=free.map(()=>{let t=f%3;f=f/3|0;return t;});
   const ex=rat.map(p=>!basis[p]?values[free.indexOf(p)]:free.reduce((t,j,k)=>t-coeff(basis[p],j)*values[k],0));
   for(let k=0;k<m;k++) {
      if((conflict&bb[n+k])||tally[k]>(n1-32)/3)continue;
      const num=rat.reduce((t,p,i)=>t+Number((ex[i]+coeff(basis[p],n+k))%3!==0),0);
      min[k]=Math.min(min[k],num);
   }
 }
 return B.map((j,k)=>({j,rank,n,countRat:R,forced,nonsplit:min[k],split:spl[k],conflict:Boolean(conflict&bb[n+k])}));

}
let current,twist;
const data=fs.readFileSync(process.argv[2],"utf8").trim().split(/\n/).map(l=>{const [a,b,e,n1,n2,n3,...c]=l.trim().split(/\s+/).map(Number);return {a,b,e,n1,n2,n3,c:c.slice(0,4)};}); const out=[],stats={},short={};let tested=0;
for(const [a,b] of [[1,14],[2,11]]){
 const pts=geom(a,b);
 for(const x of data.filter(v=>v.a===a&&v.b===b).slice(START,STOP)){
   current=x.c;twist=x.e===1?1:2;
   const q=build(pts,x.c,x.e);
   for(const S of allsolve(q.vars,q.rows,a,x.n1)){
     tested++;const margin=S.nonsplit-(x.n1-32)/3;let mkey=[x.n1,Number.isFinite(margin)?margin:"forced"].join(":");short[mkey]=(short[mkey]??0)+1;
     if(margin>0)continue;
     out.push({a,b,c:x.c,e:x.e,n1:x.n1,n2:x.n2,n3:x.n3,P:q.vars[S.j],...S});
   }
   const key=[q.rows.length,q.vars.length].join(":");stats[key]=(stats[key]??0)+1;
 }
}
const res={tested,out,stats,short};console.log({tested,kept:out.length,examples:out.slice(0,8),short,models:Object.values(stats).reduce((a,b)=>a+b,0)});
