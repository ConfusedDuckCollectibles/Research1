// Independent exact integer cross-multiplication, including attainable extremes.
const A=171*2060-110*2074;
const P=82*2060-33*2074, N=2060*2074;
if(A!==P+(171-82)*2060-(110-33)*2074)throw Error('partition');
const pc=(p,q)=>String((100*p/q).toFixed(4));
console.log('Safety differences',pc(A,N),pc(P,N),pc(A-P,N),pc(P,A));
for(const [label,x,y,mg,ms] of [
 ['Severe joint pain/all outside item unknown',17,22,37,51],
 ['Severe joint pain/only questionnaire noncompletion',17,22,28,45],
 ['Very much bothered/only questionnaire noncompletion',6,11,28,45]]) {
 let lo=Infinity, hi=-Infinity, f=null;
 for(let i=0;i<=mg;i++)for(let j=0;j<=ms;j++){
   const d=110*(x+i)-96*(y+j);
   lo=Math.min(lo,d);hi=Math.max(hi,d);
   if(j===0&&d>0&&f===null)f=i;
 }
 if(!(lo<0&&hi>0)||f!==(x===17?3:4))throw Error(label);
 console.log(label,pc(lo,96*110),pc(hi,96*110),f);
}
for(const [arm,a] of [["Giredestrant",[16,28,38,45]],["SOC",[28,48,60,71]]]){
 const early=[2*a[0]-1,2*a[0]+1],end=[2*a[3]-1,2*a[3]+1];
 let lo=1,hi=0;
 for(const x of early)for(const y of end){
   lo=Math.min(lo,x/y);hi=Math.max(hi,x/y);
 }
 if(hi>=0.5 || a.slice(1).some((v,i)=>2*v-2*a[i]+2>=early[0]))throw Error('majority possible');
 console.log(arm+' timing',pc(early[0],end[1]),pc(early[1],end[0]));
}
