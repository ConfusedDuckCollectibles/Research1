"use strict";
const P=17,F=Array.from({length:P},(_,i)=>i),mod=x=>(x%17+17)%17;
const check=(b,t)=>{if(!b)throw Error(t)};
const inv=F.map(x=>x?F.find(y=>x*y%17===1):0);
const power=F.map(x=>{let z=[1];for(let j=1;j<=16;j++)z[j]=z[j-1]*x%17;return z});
const R={};
function catalog(d,cap){
 const n=d-1,domain=F.slice(0,n),c=[];
 for(let a=1;a<17;a++)if(!c.some(b=>F.slice(1).some(v=>b*power[v][d]%17===a)))c.push(a);
 const row=F.slice(n).map(x=>domain.map(a=>domain.reduce((v,b)=>b===a?v:mod(v*(x-b)*inv[mod(a-b)]),1)));
 const linear=F.slice(n).map((x,i)=>mod(power[x][d]-domain.reduce((a,t,j)=>a+row[i][j]*power[t][d],0)));
 const h=[],out={},counts={},examples={};
 for(let j=9;j<=cap;j++){out[j]={};counts[j]=0;examples[j]={};}
 const place=new Int32Array(n);let leaves=0;
 function enumerate(lead){
  const r=linear.map(x=>x*lead%17),terms=row.map(v=>v.map(x=>F.map(t=>t*x%17)));
  function visit(j,S,q,peak){
   if(S>68)return;
   if(j<n){
    for(let v=0;v<=cap;v++){place[j]=v;visit(j+1,S+v,q+(v-4)*(v-4),Math.max(peak,v));}
    return;
   }
   leaves++;
   for(let i=0;i<r.length;i++){
    let z=r[i];for(let k=0;k<n;k++)z+=terms[i][k][place[k]];
    z%=17;if(z>cap||S+z>68)return;
    S+=z;q+=(z-4)*(z-4);peak=Math.max(peak,z);h[i]=z;
   }
   if(S!==68)return;
   for(let j=Math.max(peak,9);j<=cap;j++){out[j][q]=(out[j][q]??0)+1;counts[j]++;examples[j][q]??=Array.from(place).concat(h.slice(0,r.length));}
  }
  visit(0,0,0,0);
 }
 for(let lead of c)enumerate(lead);
 const extrema={};
 for(let j=9;j<=cap;j++){
  const qs=Object.keys(out[j]).map(Number);
  if(qs.length)extrema[j]=[Math.min(...qs),Math.max(...qs)];
 }
 return {phases:c,leaves,out,counts,extrema,exampleExtrema:Object.fromEntries(Object.entries(extrema).map(([k,v])=>[k,v.map(q=>examples[k][q])]))};
}
for(let d=1;d<=8;d++)R[d]=catalog(d,d<=6?12:d===7?10:9);
let intervals={}, weights={};
for(let d=6;d<=8;d++)for(let c=9;c<=(d===6?12:d===7?10:9);c++){
 let V=[];for(let j=1;j<=d;j++)if(R[j].extrema[c])V.push(...R[j].extrema[c]);
 intervals[d+":"+c]=[Math.min(...V),Math.max(...V)];
}
check(JSON.stringify(intervals)==='{"6:9":[68,204],"6:10":[68,272],"6:11":[68,272],"6:12":[68,340],"7:9":[34,204],"7:10":[34,272],"8:9":[16,276]}',"extrema");
const n=307,line=18,pair=2278,q=2*(line*pair-n*102),bias=pair**2-204*line*pair+n*102**2;
const u=(a,m,C)=>Math.floor((a*q+m*C-34*pair)/884);
const D=(H,L,C,e=0,C0=C)=>{const B=(L+C0)*q-L*C0*H+e*(C-L)*(C-C0),ww=Math.floor((B-4*bias)/68);return [B,ww,Math.ceil(pair*pair/ww)]};
const c131=u(10,0,0),c92=u(8,16,276),c111=u(9,9,204);
check([q,bias,c131,c92,c111].join()==="19380,18496,131,92,111","design values");
const both8=F.slice(0,0),both9=[];
for(let b=0;b<=92;b++){
 const h=Math.ceil((b*b-217*b+12200)/4),target=884*b-77588;
 const ub=16*276-64*(h-92);
 check(h>92&&target>ub,"both8");
 both8.push(target-ub);
}
for(let b=129;b<=131;b++){
 const r=176-Math.floor((116348-884*b)/68),s=Math.floor((b*b-181*b+9210)/20);
 check(r>s,"both9 zero");both9.push([b,r,s]);
}
const high={u:[u(9,9,272),u(9,9,340),u(9,9,512)],D:[D(176,68,272,9,204),D(176,68,340,9,204),D(193,34,272,9,204),D(193,34,272,5,204)],deficit:[]};
for(let b=108;b<=112;b++){
 const g=Math.floor((b*b-145*b+6140)/20),t=884*b-96968,s=5*272-34*(193-g);
 check(t>s,"cap10 pinch");
 high.deficit.push([b,g,t,s,t-s]);
}
check([high.u.join(),high.D.map(v=>v[2]).join()].join(";")==="112,113,114;123,115,106,108","high");
let low={both8gap:Math.min(...both8),both9,D:[D(176,34,204),D(176,68,204),D(196,34,204)]};
console.log(JSON.stringify({R,intervals,low,high}));
