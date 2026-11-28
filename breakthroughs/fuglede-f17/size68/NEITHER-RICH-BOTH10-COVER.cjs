
"use strict";
function verify(A,M,G,H){
 const mod=x=>(x%17+17)%17, sort=(a,b)=>a-b;
 const cover=new Set(),targets=new Set(),EDGE=[];
 for(let i=0;i<A.edge36.length;i+=4)EDGE.push([parseInt(A.edge36.slice(i,i+2),36),parseInt(A.edge36.slice(i+2,i+4),36)]);
 if(EDGE.length!==1673||A.V.length!==384)throw Error("graph size");
 const k=new Set(),f=new Set();
 for(const [a,b] of A.CE){
  const L=A.classes[a].nodes,R=A.classes[b].nodes;
  const [U,V]=L.length<=R.length?[L,R]:[R,L];
  U.forEach(i=>f.add(i));V.forEach(j=>k.add(j));
 }
 const eq=(U,V)=>[...U].sort(sort).join(",")===[...V].sort(sort).join(",");
 const has=(x)=>{
  const a=A.V[x.id];return a&&x.i===a.i&&x.p.join(",")===a.p.join(",");
 };
 for(const a of G.maps){if(!has(a)||cover.has(a.id))throw Error("geometry key");cover.add(a.id);}
 if(!eq(cover,f))throw Error("source cover");
 const old=new Set(),bySite=new Map();
 for(const r of A.V)bySite.set(r.i+":"+r.p.join(","),A.V.indexOf(r));
 for(let i=0;i<2;i++)for(const {p} of M.r[i].orbits)for(const [a,b,c,d] of M.r[i].auto){
  const z=p.map(k=>{const x=Math.floor(k/17),y=k%17;return 17*mod(a*x+b*y)+mod(c*x+d*y);}).sort(sort);
  const v=bySite.get(i+":"+z.join(","));
  if(v!==undefined&&k.has(v))old.add(v);
 }
 for(const i of old)targets.add(i);
 for(const a of H.H){
  if(!has(a)||targets.has(a.id)||!a.closed||a.stats.at(-1)[4]!==58)throw Error("height key");
  targets.add(a.id);
 }
 if(!eq(targets,k))throw Error("target cover");
 const bad=EDGE.filter(([u,v])=>!(cover.has(u)&&targets.has(v)||cover.has(v)&&targets.has(u)));
 if(bad.length)throw Error("uncovered edge");
 return {edges:EDGE.length,source:cover.size,target:targets.size,inherited:old.size,newAlgebra:H.H.length,uncovered:bad.length};
}
if(typeof process==="object"){
 const rd=p=>JSON.parse(require("node:fs").readFileSync(p,"utf8"));
 const p="NEITHER-RICH-BOTH10-",m="NEITHER-RICH-MIXED11-10-ATLAS-EXPECTED.jsonl";
 const names=[p+"ATLAS-EXPECTED.jsonl",m,p+"GEOMETRY-EXPECTED.jsonl",p+"HEIGHT-EXPECTED.jsonl"];
 console.log(JSON.stringify(verify(...names.map((f,i)=>rd(process.argv[i+2]??f)))));
}
