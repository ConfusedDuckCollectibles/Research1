
const w=[-8,1],Z=[0,0],I=[1,0];
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-a,-b],mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d],bar=([a,b])=>[a+b,-b],norm=([a,b])=>a*a+a*b-b*b,sc=(x,[a,b])=>[x*a,x*b],tr=([a,b])=>2*a+b;
const pos=a=>tr(a)>0&&norm(a)>0;
function div(x,a){const p=mul(x,bar(a)),d=norm(a);return p.some(k=>k%d)?null:p.map(k=>k/d);}
const N=([a,b])=>add(add(mul(a,a),mul(w,mul(a,b))),sc(19,mul(b,b)));
const conj=([a,b])=>[add(a,mul(w,b)),neg(b)];
const km=([a,b],[c,d])=>[add(mul(a,c),sc(-19,mul(b,d))),add(add(mul(a,d),mul(b,c)),mul(w,mul(b,d)))];
const TrK=([a,b])=>add(sc(2,a),mul(w,b));
const H=(a,b,c,x,y)=>add(add(mul(a,N(x)),mul(c,N(y))),TrK(km(km(conj(x),b),y)));
const elems=[];
for(let a=-11;a<=11;a++)for(let b=-11;b<=11;b++)for(let c=-2;c<=2;c++)for(let d=-2;d<=2;d++){const k=[[a,b],[c,d]],h=N(k);if(tr(h)<=36)elems.push(k);}
const out=[];
const split=[];
outer:for(let a0=-6;a0<=6;a0++)for(let a1=-9;a1<=9;a1++){const a=[a0,a1],d=norm(a);if(!pos(a)||tr(a)>6||d===1)continue;
 const R={},mod=v=>(v%d+d)%d;
 for(let i=-d;i<=d;i++)for(let j=-d;j<=d;j++){const v=[i,j],k=mul(v,bar(a)).map(mod).join(),cost=i*i+j*j;
 if(!(k in R)||cost<R[k][0])R[k]=[cost,v];}
 const V=Object.values(R).map(z=>z[1]);if(V.length!==d)throw Error("bad");
 let forms=0,known=0,unk=[];
 const Ys=elems.filter(y=>{const L=add(a,neg(N(y)));return (L[0]===0&&L[1]===0)||pos(L);});
 for(const b0 of V)for(const b1 of V){
  const b=[b0,b1],c=div(add(I,N(b)),a);if(!c)continue;forms++;
  let ok=false;
  for(const y of Ys){for(const x of elems){const h=H(a,b,c,x,y);if(h[0]===1&&!h[1]){split.push({a,b,c,q:{x,y,value:h}});ok=true;break;}}if(ok)break;}
  if(ok)known++;else unk.push({b,c});
 }
 out.push({a,d,forms,known,unk});
}

const cert=require('./cm-witness.json');
require("fs").writeFileSync("cm-split.json",JSON.stringify(split,null,2)+"\n");
let matched=0;
for(const {a,d,forms,known,unk} of out) {
 console.log(a,d,forms,known,unk.length);
 for(const {b,c} of unk) {
  const W=cert.filter(o=>JSON.stringify([o.a,o.b,o.c])===JSON.stringify([a,b,c]));
  if(W.length!==1)throw Error('Missing/duplicate reflection witness');
  const {x,y,value}=W[0].q,h=H(a,b,c,x,y);
  if(!h.every((z,i)=>z===value[i] && z%2===0)||!pos(h)||norm(h)!==4)throw Error('Not twice a positive unit');
  ++matched;
 }
}
if(matched!==cert.length)throw Error('Extra reflection witnesses');
console.log('Verified reflection witnesses:', matched);
