"use strict";
const {models,autos,known,cases}={"models":[{"i":14,"Q":[5,7,10,12,18,20,21,33,37,44,47,49,52,53,58,65,69,79,81,84,91,95,98,101,106,109,112,116,120,123,126,133,137,141,148,149,157,158,165,169,173,180,183,186,190,194,197,200,205,208,211,215,222,225,227,237,241,248,253,254,257,259,262,269,273,285,286,288]},{"i":15,"Q":[4,8,9,13,21,24,28,29,37,40,47,49,57,60,63,67,76,77,79,80,88,93,96,97,104,113,117,118,120,121,127,130,140,143,146,147,159,160,163,166,176,179,185,186,188,189,193,202,209,210,213,218,226,227,229,230,239,243,246,249,257,259,266,269,277,278,282,285]}],"autos":[[[1,0,0,1],[16,0,0,16],[15,1,12,2],[2,16,5,15]],[[1,0,0,1],[16,0,0,16],[1,9,13,16],[15,14,1,2],[10,2,10,7],[7,15,7,10],[2,3,16,15],[16,8,4,1]]],"known":[{"i":0,"p":[33,47,58,81,91,137,169,215,225,248,259],"sz":4},{"i":0,"p":[33,47,58,81,91,137,169,215,248,259,273],"sz":4},{"i":0,"p":[33,47,58,81,91,137,169,215,225,248,273],"sz":4},{"i":1,"p":[8,28,77,97,117,166,186,189,209,257,277],"sz":8}],"cases":[{"i":0,"j":0,"p":[21,33,47,81,84,137,169,222,225,259,285],"sz":4},{"i":0,"j":1,"p":[21,33,47,81,84,137,169,222,225,273,285],"sz":4},{"i":0,"j":2,"p":[21,33,47,81,84,137,169,222,259,273,285],"sz":4},{"i":0,"j":3,"p":[21,33,47,81,84,137,222,225,259,273,285],"sz":4},{"i":0,"j":4,"p":[21,33,47,81,84,137,169,222,225,259,273],"sz":4},{"i":0,"j":5,"p":[21,33,47,81,84,137,169,225,259,273,285],"sz":4},{"i":0,"j":6,"p":[33,47,58,81,91,137,169,215,225,248,259],"sz":4},{"i":0,"j":7,"p":[33,47,58,81,91,137,169,215,248,259,273],"sz":4},{"i":0,"j":8,"p":[33,47,58,81,91,137,169,215,225,248,273],"sz":4},{"i":0,"j":9,"p":[7,10,58,98,101,106,109,149,197,200,248],"sz":4},{"i":0,"j":10,"p":[5,37,44,69,133,158,165,197,205,254,286],"sz":4},{"i":0,"j":11,"p":[5,12,44,52,101,133,141,173,180,205,269],"sz":4},{"i":1,"j":0,"p":[8,28,77,97,117,166,186,189,209,257,277],"sz":8}]};
const F=[...Array(17).keys()],N=F.slice(1),m=x=>(x%17+17)%17,iv=F.map(x=>F.find(t=>x*t%17===1)??0);
const un=i=>[Math.floor(i/17),i%17],key=(x,y)=>17*x+y;
const PW=F.map(x=>F.map(k=>{let v=1;while(k--)v=v*x%17;return v;}));
const E=[];for(let a=0;a<=8;a++)for(let b=0;a+b<=8;b++)E.push([a,b]);
const dim=E.length;if(dim!==45)throw Error("dimensions");
const sites=F.flatMap(x=>F.map(y=>Uint8Array.from(E,([a,b])=>PW[x][a]*PW[y][b]%17)));
const mt=new Uint8Array(17*17*17);
for(let c=0;c<17;c++)for(let b=0;b<17;b++)for(let a=0;a<17;a++)mt[289*c+17*b+a]=(a+272-c*b)%17;
function patch({i,p,sz},order=[0,6,12,18,24,30,36,42,48,54],limit=400000){
 const P=p.map(un),R=models[i].Q.filter(t=>!p.includes(t)).map(un);
 const V=R.map(([x,y])=>N.map(h=>P.map(([a,b])=>key(m((x-a)*iv[h]),m((y-b)*iv[h])))));
 const q=order.map(j=>V[j]),st=order.map(j=>({n:0,nonzero:0,ranklo:45,rankhi:0})),path=[];
 let visits=0,cut=false,good=null;
 function add(old,B){
  const rows=old.rows.slice();let rank=old.rank;
  for(const k of B){
   const r=sites[k].slice();
   for(let i=0;i<dim;i++)if(r[i]){
    const z=r[i],old=rows[i];
    if(old){const w=289*z;for(let j=i+1;j<dim;j++)r[j]=mt[w+17*old[j]+r[j]];}
    else{
     const s=iv[z];r[i]=1;
     for(let j=i+1;j<dim;j++)r[j]=r[j]*s%17;
     rows[i]=r;rank++;if(rank===dim)return null;break;
    }
   }
  }
  return {rows,rank};
 }
 function go(k,S){
  if(k===q.length){good=path.slice();return;}
  for(let j=0;j<(k?16:1)&&!cut&&!good;j++){
   if(visits===limit){cut=true;return;}
   visits++;st[k].n++;
   
   const points=q[k][j].slice(), [x,y]=R[order[k]],h=j+1;
   for(let u=0;u<k;u++)if(path[u]!==h){
    const a=iv[m(h-path[u])], [r,s]=R[order[u]];
    points.push(key(m((x-r)*a),m((y-s)*a)));
   }
   const T=add(S,points);if(!T)continue;
   st[k].nonzero++;st[k].ranklo=Math.min(st[k].ranklo,T.rank);st[k].rankhi=Math.max(st[k].rankhi,T.rank);
   path.push(j+1);go(k+1,T);path.pop();
  }
 }
 go(0,{rows:Array(dim),rank:0});
 return {i,p,sz,anchors:order.map(i=>R[i]),N:dim,visits,cut,good,st,R};
}


const sorted=P=>P.slice().sort((a,b)=>a-b).join(",");
function inherited(c){
 for(const s of known)if(s.i===c.i)for(const g of autos[c.i]){
   const [a,b,c0,d]=g,x=s.p.map(z=>{const [u,v]=un(z);return key(m(a*u+b*v),m(c0*u+d*v));});
   if(sorted(x)===sorted(c.p))return {map:g,from:s.p};
 }
 return null;
}
const order=[0,6,12,18,24,30,36,42,48,54];
const out=cases.map(c=>{
 const k=inherited(c);
 if(k)return {...c,inherited:k};
 const {R,...v}=patch(c,order,200000);
 return {...c,...v};
});
console.log(JSON.stringify(out));