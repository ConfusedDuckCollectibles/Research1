"use strict";
// Cross-check the C++ rich K10 census using the separately coded cap-eleven JS atlas.
function cross(standard,fixture){
 const old="if(x>11)return null;", bottom="const {g,T}=ts[i];out.push";
 if(standard.split(old).length!==2||standard.split(bottom).length!==2)throw Error("Unexpected pinned source");
 standard=standard.replace(old,"if(x>12)return null;").replace(bottom,"const {g,T}=ts[i];if(![131391,131543,131943].includes(g))continue;out.push");
 const logs=[];Function("console","process",standard)({log:s=>logs.push(JSON.parse(s))},{argv:[]});
 if(logs.length!==1||logs[0].orbits.length!==17)throw Error("Complete orbit build not verified");
 const out=logs[0].out;
 const counts=out.map(z=>[z.mask,z.mode,z.phase,z.models.length]);
 const models=out.flatMap(z=>z.models.map(a=>a.Q));
 const oldModels=fixture.map(e=>e.P.map(([x,y])=>17*x+y).sort((a,b)=>a-b));
 const indices=models.map(Q=>oldModels.findIndex(P=>P.join()===Q.join()));
 if(counts.map(a=>a[3]).join()!=="0,0,1,0,8,0,0,0,0"||oldModels.length!==9||indices.join()!=="0,1,2,3,4,5,6,7,8")throw Error("Independent cap12 mismatch");
 return {orbits:logs[0].orbits.length,counts,indices};
}
if(typeof process!=="undefined"&&process.argv[2]){
 const fs=require("node:fs"),source=fs.readFileSync(process.argv[2],"utf8");
 const fixture=fs.readFileSync(process.argv[3],"utf8");
 const strip=s=>s.split(/\r?\n/).filter(t=>!t.startsWith(String.fromCharCode(96,96,96))).join("\n");
 console.log(JSON.stringify(cross(strip(source),JSON.parse(strip(fixture)))));
}
