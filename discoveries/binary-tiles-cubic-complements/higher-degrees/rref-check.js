function analyze(n,polar) {
  const q=1<<n;
  function mul(a,b){let z=0;for(;b;b>>>=1){if(b&1)z^=a;a<<=1;if(a&q)a^=polar;}return z}
  function pow(a,k){let z=1;while(k){if(k&1)z=mul(z,a);a=mul(a,a);k>>>=1;}return z;}
  const phi=[0],inv=new Int32Array(q);
  for(let x=1;x<q;x++){const y=pow(x,q-4);if(!y||inv[y])throw Error("not perm "+x);phi.push(y);inv[y]=x;}
  let checks=0;
  let data=[];
  for(let k=2;k<n;k++){ let ct=0,st=0,pass=[];
    function rankOk(X,x){const b=new Int32Array(n);let rank=0;
      for(const y of X){let z=phi[x^y];while(z){const j=31-Math.clz32(z);if(!b[j]){b[j]=z;if(++rank>k)return false;break;}z^=b[j];}}
      return true;
    }
    const dim=k-1, ambient=n-1;
    function withpiv(piv,last){
      if(piv.length<dim){ for(let j=last+1;j<=ambient-dim+piv.length;j++){piv.push(j);withpiv(piv,j);piv.pop();}return;}
      const free=piv.map((v)=>Array.from({length:ambient-v-1},(_,j)=>j+v+1).filter(j=>!piv.includes(j)));
      function assign(index,sp){
        if(index===dim){
          ct++;const X=sp.flatMap(t=>[inv[t<<1],inv[(t<<1)|1]]);
          if(!rankOk(X,1))return;
          st++;
          if(X.every(x=>rankOk(X,x)))pass.push(X.slice().sort((a,b)=>a-b));
          return;
        }
        for(let mask=0;mask<(1<<free[index].length);mask++){
          let a=1<<piv[index];for(let j=0;j<free[index].length;j++)if((mask>>j)&1)a^=1<<free[index][j];
          assign(index+1,sp.concat(sp.map(x=>a^x)));
        }
      }
      assign(0,[0]);
    }
    withpiv([],-1);
    data.push({k,ct,st,pass});
  }
  return {n,data};
}
const r=analyze(9,529);
const actual=r.data.map(o=>[o.k,o.ct,o.st,o.pass.length]);
const expected=[[2,255,3,3],[3,10795,7,1],[4,97155,0,0],[5,200787,0,0],[6,97155,0,0],[7,10795,0,0],[8,255,0,0]];
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error(JSON.stringify(actual));
console.log("Independent degree-nine RREF:", JSON.stringify(actual));
