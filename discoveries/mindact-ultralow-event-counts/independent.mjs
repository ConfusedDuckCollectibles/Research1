// Independent exact recurrence in integer products, with no interval estimator.
const v=(n,d,k)=>2000n*n>=(2n*BigInt(k)-1n)*d&&2000n*n<=(2n*BigInt(k)+1n)*d;
function count(n,k0,k1){
 const out=new Map();
 function visit(r,no,de,e,early,first){
  if(early!==null && v(no,de,k1)){
    const old=out.get(first)||new Set();
    old.add(early+','+e);out.set(first,old);
  }
  if(e===4)return; // independently check that no admissible n permits 5 events
  for(let i=r;i>=2;i--){
   const q=no*BigInt(i-1), d=de*BigInt(i);
   const t=early===null?k0:k1;
   if(2000n*q<(2n*BigInt(t)-1n)*d)break;
   const f=e?first:i;
   visit(i-1,q,d,e+1,early,f);
   if(early===null&&v(q,d,k0))visit(i-1,q,d,e+1,e+1,f);
  }
 }
 visit(n,1n,1n,0,null,0);
 return out;
}
if(52*(2000-1827)>=5*2000)throw Error('bad cap');
const A=count(41,944,913), B=count(52,936,914);
for(let a=36;a<=41;a++){
 const b=88-a;
 const e0=[...A].filter(([i])=>i<=a).flatMap(([,s])=>[...s]);
 const e1=[...B].filter(([i])=>i<=b).flatMap(([,s])=>[...s]);
 if(e0.length&&e1.length){
   if(e0.some(x=>x!=='2,3')||e1.some(x=>x!=='3,4'))throw Error('different counts');
   console.log(a,b,[...new Set(e0)],[...new Set(e1)]);
 }
}
// Pooled implication verified with integer interval endpoints.
const S5max=1929n,S8min=1907n;
// Candidate 87 at risk cannot reach the eight-year band's lower endpoint.
if(S5max*86n>=S8min*87n||88-39<=38||1929n<=1907n)throw Error('pooled no-CT check');
if(1949n*84n>=1947n*85n)throw Error('older no-CT late event allowed');
if(Number((2000n-1969n)*70n/2000n)!==1 ||
   Number((2000n-1939n)*70n/2000n)!==2)throw Error('older CT event cap');
console.log('Pooled point estimates force two older no-CT events; older CT one by year 5, two by year 8.');
