// Independent exact fixed-point rational algebra for the same synthetic fixture.
const mul=(x,y)=>[x[0]*y[0],x[1]*y[1]];
const div=(x,y)=>[x[0]*y[1],x[1]*y[0]];
const sub=(x,y)=>[x[0]*y[1]-x[1]*y[0],x[1]*y[1]];
const eq=(x,y)=>x[0]*y[1]===x[1]*y[0];
const one=[1n,1n], K=[3n,5n], r=[1n,2n];
for(const [gamma,posted,physical] of [
 [[2n,25n],[1n,10n],[2n,35n]],[[1n,25n],[1n,20n],[1n,35n]]]){
 const a=mul(r,div(gamma,sub(one,K)));
 const b=div(mul(r,gamma),sub(one,mul(r,K)));
 if(!eq(a,posted)||!eq(b,physical)||!eq(div(a,b),[7n,4n]))throw Error("identity");
}
console.log("Exact fractions: posted 1/10 and 1/20; physical 2/35 and 1/35; ratio 7/4.");
