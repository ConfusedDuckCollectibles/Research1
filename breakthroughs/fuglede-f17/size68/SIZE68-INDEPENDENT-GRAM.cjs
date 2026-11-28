/* Independent exact Gram interpolation degree baseline for F17^3 size 68. */
const P=[[1,16],[2,13],[3,7],[4,13],[5,6],[8,1],[9,16],[12,11],[13,4],[14,10],[15,4],[16,1]];
const m=x=>(x%17+17)%17;
function rank(a){
  a=a.map(r=>r.slice());let k=0;
  for(let j=0;j<a[0].length&&k<a.length;j++){
    let h=k;while(h<a.length&&!a[h][j])h++;
    if(h===a.length)continue;
    [a[k],a[h]]=[a[h],a[k]];
    const v=a[k][j];
    // Fraction-free row equivalence over F17; valid as each pivot is nonzero.
    for(let i=k+1;i<a.length;i++)if(a[i][j]){
      const w=a[i][j];
      for(let q=j;q<a[0].length;q++)a[i][q]=m(v*a[i][q]-w*a[k][q]);
    }
    k++;
  }
  return k;
}
const es=[];
const ranks=Array.from({length:6},(_,d)=>{
  const e=[];for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++)e.push([i,j]);
  const r=rank(P.map(([x,y])=>e.map(([i,j])=>m((m(x**i))*(m(y**j))))));
  while(es.length<r)es.push(d);
  return r;
});
const degreeSum=es.reduce((a,b)=>a+b,0);
const result={ranks,es,degreeSum,numRows:P.length,maxDetDegree:6*P.length+2*degreeSum,forcedMultiplicity:17*P.length-68};
if(ranks.join()!=="1,3,6,9,11,12"||result.maxDetDegree!==132||result.forcedMultiplicity!==136)throw Error("Gram gate");
console.log(JSON.stringify(result));
