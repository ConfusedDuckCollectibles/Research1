const M=2.435e27, q0=2.1331197e-33, T0=2.7255*8.617333262e-5, R=Math.pow(4/11,1/3), Tn=T0*R;
const wc=.120,wb=.02237, wr=wb+wc, cp=3*(M*q0)**2, mass=.5, xi=.9, lam=3e-92, beta=Math.exp(7.8), bar=xi*M/beta;
function integrate(y,step){
 let En=0,Tr=0, nn=Math.round(42/step);
 for(let j=0;j<=nn;j++){const q=j*step, e=Math.hypot(q,y), w=(j===0||j===nn?1:j%2?4:2)*q*q/(Math.exp(q)+1); if(e){En+=w*e;Tr+=w*y*y/e;}}
 return [En*step/3,Tr*step/3]
}
function table(dt,dq){const m=Array.from({length:Math.ceil(12/dt)+1},(_,j)=>integrate(j*dt,dq));
 return y=>{const v=y/dt,j=Math.floor(v),t=v-j;if(j+1>=m.length)return integrate(y,dq);return m[j].map((a,k)=>a+(m[j+1][k]-a)*t)}
}
function replay(step,dt,dq,z0=1e6){
 const f=table(dt,dq);
 function fluid(N,u,w){
  const a=Math.exp(N),g=Math.PI**2/15*(T0/a)**4;
  const r=wr*cp/a**3,rel=g*(1+2.046*7/8*R**4), C=(Tn/a)**4/Math.PI**2;
  const A=1-xi*u+xi*u*u/2, y=mass*A*a/Tn;
  const [En,Tr]=f(y), [En0]=f(mass*a/Tn);
  const ep=C*En,tr=C*Tr,ref=r+rel+C*En0,V=lam*(bar*u)**4/4;
  const hub=(r+rel+ep+V)/(3*M*M-bar*bar*w*w/2);
  const K=bar*bar*w*w*hub/2;
  const slope=-(r+4/3*rel+(4*ep-tr)/3+2*K)/(2*M*M*hub);
  const force=(lam*bar**4*u**3+xi*(u-1)*tr/A)/(bar*bar*hub);
  const cs=1/Math.sqrt(3*(1+3*wb*cp/a**3/(4*g)));
  return [w,-(3+slope)*w-force,cs/a/Math.sqrt(hub),cs/a/Math.sqrt(ref/(3*M*M)),cs/a/Math.sqrt((ref+V+K)/(3*M*M)),(V+K)/(ref+V+K+ep-C*En0),(ep-C*En0+V+K)/ref, K/(V+K)];
 }
 const N0=-Math.log(z0+1),N1=-Math.log(1060+1),L=Math.ceil((N1-N0)/step),h=(N1-N0)/L;
 let u=1,w=0,s=[0,0,0],p=[0,0],min=0,max=0,kfrac=0, rows={};
 for(let j=0;j<L;j++){
  const N=N0+j*h, a=fluid(N,u,w),b=fluid(N+h/2,u+h*a[0]/2,w+h*a[1]/2),c=fluid(N+h/2,u+h*b[0]/2,w+h*b[1]/2),d=fluid(N+h,u+h*c[0],w+h*c[1]);
  function r(i){return h*(a[i]+2*b[i]+2*c[i]+d[i])/6}
  if(a[5]>p[0]){p=[a[5],Math.exp(-N)-1];kfrac=a[7]}
  min=Math.min(min,a[6]);max=Math.max(max,a[6]);
  for(const check of [5000,3400,2000,1061]) if(!rows[check]&&Math.exp(-N)-1<check)rows[check]=[u,a[5],a[6]];
  u+=r(0);w+=r(1);s=s.map((v,i)=>v+r(i+2));
  if(!Number.isFinite(w))throw Error('integration unstable at '+(Math.exp(-N)-1)+' u '+u);
 }
 // Early missing tail: radiation domination, same limit in all three cases.
 const e=Math.exp(N0),rad=Math.PI**2/15*(T0/e)**4*(1+3.046*7/8*R**4);
 const tail=1/e/Math.sqrt(rad/(M*M));s=s.map(v=>v+tail);
 return {z0,step,dt,dq,peak:p,kineticAtPeak:kfrac,min,max,rows,rRatio:s[0]/s[1],naiveRatio:s[2]/s[1]};
}
function equilibrium(){
 const f=x=>integrate(x,.10), results=[];
 for(const z of [1000,1060,3000,3400]){
  let a=1/(1+z),g=Math.PI**2/15*(T0/a)**4,rel=g*(1+2.046*7/8*R**4), C=(Tn/a)**4/Math.PI**2,bg=wr*cp/a**3+rel;
  for(const X of [.9,1]){
   const nu0=C*f(mass*a/Tn)[0];
   let best=[0,0,0], maxTr=0;
   for(let j=0;j<=2000;j++){
    const u=j/2000,A=1-X*u+X*u*u/2;
    const [E,T]=f(mass*A*a/Tn),nu=C*E,tr=C*T;
    const v=X*u*(1-u)*tr/A;
    const loss=nu0-nu;
    if(v>loss+1e-11*nu0)throw Error('convex deficit inequality failed');
    const r=v/(bg+nu+v);if(r>best[0])best=[r,u,(v-loss)/(bg+nu0)];
    maxTr=Math.max(maxTr,tr/(bg+nu));
   }
   results.push({z,xi:X,best,maxTr});
  }
 }return results;
}

const e=equilibrium();
for(const x of e) console.log('equilibrium', JSON.stringify(x));
for (const p of [[.0000125,.004,.10,1e7],[.00000625,.002,.07,1e7],[.0000125,.004,.10,3e6],[.0000125,.004,.10,1e5]]) {
  const x=replay(...p);
  if (p[3]>=3e6 && !(x.rRatio>1 && x.naiveRatio<1)) throw Error('unexpected acoustic-horizon signs');
  console.log('dynamical', JSON.stringify(x));
}
