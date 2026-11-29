'use strict';
const arms = [
 {name:"early TAVR", n:455, death:38, stroke:19, disabling:8, deathOrDisabling:44, primary:122, broadHospital:95, hf:15, strict:62},
 {name:"surveillance", n:446, death:41, stroke:30, disabling:13, deathOrDisabling:50, primary:202, broadHospital:186, hf:44, strict:95},
];
const strata = [
 {name:"no Class II indication", n:636, d:49,s:25,f:33,b:11, dfUnion:71, dsfUnion:92},
 {name:"any Class II indication", n:265, d:30,s:24,f:26,b:10, dfUnion:48, dsfUnion:65},
];
const sum=(xs)=>xs.reduce((a,b)=>a+b,0);
const D=arms.map(a=>a.death),S=arms.map(a=>a.stroke),B=arms.map(a=>a.disabling);
const overlapB=arms.map(a=>a.death+a.disabling-a.deathOrDisabling);
const strokeOverlaps=strata.map(x=>x.s+x.dfUnion-x.dsfUnion);
const b0=sum(overlapB), maxExtra=sum(strokeOverlaps)-b0;
function rd(count){return count[1]/arms[1].n-count[0]/arms[0].n;}
const pRD=rd(arms.map(a=>a.primary));
const hard=[(D[1]+S[1]-overlapB[1]-maxExtra)/arms[1].n-(D[0]+S[0]-overlapB[0])/arms[0].n,
 (D[1]+S[1]-overlapB[1])/arms[1].n-(D[0]+S[0]-overlapB[0]-maxExtra)/arms[0].n];
// Independent integer-table check. Enumerate joint observed death/stroke counts by
// arm (category 0: both, 1: death only, 2: stroke only), pair with the pooled
// guideline strata, and require explicit room for the published HF and disability
// counts. Synthetic counts are only mathematical witnesses, not patient data.
function feasible(i,c){
 const totals=[i+c,sum(D)-i-c,sum(S)-i-c];
 const firstArm=[i,D[0]-i,S[0]-i];
 const mustDis=[[overlapB[0],overlapB[1]],[B[0]-overlapB[0],B[1]-overlapB[1]]];
 for(let q0=0;q0<=Math.min(strokeOverlaps[0],totals[0]);q0++){
   const q1=totals[0]-q0;
   if(q1>strokeOverlaps[1])continue;
   const ds0=[q0,strata[0].d-q0,strata[0].s-q0];
   const ds1=totals.map((z,k)=>z-ds0[k]);
   const cap0=ds0.map((n,k)=>[Math.max(0,firstArm[k]-ds1[k]),Math.min(n,firstArm[k])]);
   if(cap0.some(([l,h])=>l>h))continue;
   // A constructive placement of HF records: select all D∩F within D-only,
   // and the remaining S∩(D∪F) within stroke-only.
   const q=[q0,q1];

   const fProfile=strata.map((z,k)=>{
      const df=z.d+z.f-z.dfUnion, sf=strokeOverlaps[k]-q[k], neither=z.f-df-sf;
      return {df,sf,neither};
   });
   const decisive=arms.map((arm,g)=>arm.death+arm.stroke-(g===0?i:c));
   const requiredOnly=arms.map((arm,g)=>arm.strict-decisive[g]);
   if(requiredOnly.some((v,g)=>v<0||v>arms[g].hf)||sum(requiredOnly)!==sum(fProfile.map(v=>v.neither)))continue;
   function fitHF(firstByStratum){
     const fCount=arms[0].hf-requiredOnly[0];
     for(let t0=0;t0<=q[0];t0++)for(let t1=0;t1<=q[1];t1++){
       let lower=0,upper=0,valid=true;
       for(const [w,t] of [[0,t0],[1,t1]]){
          const types=(w===0?ds0:ds1), eCount=firstByStratum[w], {df,sf}=fProfile[w];
          const hh=[t,df-t,sf];
          for(let k=0;k<3;k++){
             if(hh[k]<0||hh[k]>types[k]){valid=false;break;}
             lower+=Math.max(0,hh[k]-(types[k]-eCount[k]));
             upper+=Math.min(hh[k],eCount[k]);
          }
       }
       if(valid&&fCount>=lower&&fCount<=upper)return true;
     }
     return false;
   }
   for(let a=cap0[0][0];a<=cap0[0][1];a++)
   for(let z=cap0[2][0];z<=cap0[2][1];z++)for(let d=cap0[1][0];d<=cap0[1][1];d++){
     const noGrCaps=[[a,ds0[0]-a],[z,ds0[2]-z]], min=[], max=[];
     for(const [k,j] of [[0,0],[2,1]])for(let g=0;g<2;g++){
       const n=g===0?firstArm[k]:totals[k]-firstArm[k], cap=noGrCaps[j][g], dis=mustDis[j][g];
       min.push(Math.max(0,dis-(n-cap))); max.push(Math.min(dis,cap));
     }
     if(min.some((v,k)=>v>max[k])||strata[0].b<sum(min)||strata[0].b>sum(max))continue;
     if(!fitHF([[a,d,z],firstArm.map((v,k)=>v-[a,d,z][k])]))continue;
     const bothBroad=arms.map((arm,g)=>arm.broadHospital+decisive[g]-arm.primary);
     if(bothBroad.some((n,g)=>n<0||n>Math.min(arms[g].broadHospital,decisive[g])))continue;
     return {inBoth:[i,c], hardCounts:decisive, pooledOverlapByBaseline:[q0,q1], earlyNoClassCounts:[a,d,z]};
   }
 }
}
const compatible=[];
for(let i=0;i<=Math.min(D[0],S[0]);i++)for(let c=0;c<=Math.min(D[1],S[1]);c++){
 const x=feasible(i,c);if(x){x.rd=rd(x.hardCounts);compatible.push(x);}
}
compatible.sort((a,b)=>a.rd-b.rd);
if(compatible.length!==21||Math.abs(compatible[0].rd-hard[0])>1e-15||Math.abs(compatible.at(-1).rd-hard[1])>1e-15)
 throw new Error("independent table check does not match the algebraic bounds");
const result={arms,strata, strokesAlsoDeathOrHF:sum(strokeOverlaps), deathAndDisablingPerArm:overlapB,
  extraNonDisablingOverlapsAtMost:maxExtra, feasibleJointOverlapTableCount:compatible.length,
  hardEndpointRD:hard,
  strictCompositeRD:rd(arms.map(a=>a.strict)),
  broadMinusStrictDifference:pRD-rd(arms.map(a=>a.strict)),
  allCompositeRD:pRD, broadOnlyDisjointRD:[pRD-hard[1],pRD-hard[0]],
  broadOnlyShareOfObservedDifference:[(pRD-hard[1])/pRD,(pRD-hard[0])/pRD],
  minWitness:compatible[0], maxWitness:compatible.at(-1),
};
console.log(JSON.stringify(result,null,2));
