using Pol=vector<int>;
Pol trim(Pol a){while(!a.empty()&&!a.back())a.pop_back();return a;}
Pol addp(Pol a,const Pol&b){a.resize(max(a.size(),b.size()));for(int i=0;i<(int)b.size();i++)a[i]=k.A[a[i]][b[i]];return trim(a);}
Pol scale(Pol a,int c){for(int&v:a)v=k.M[v][c];return trim(a);}
Pol mulp(const Pol&a,const Pol&b){
 if(a.empty()||b.empty())return {};
 Pol c(a.size()+b.size()-1);for(int i=0;i<(int)a.size();i++)for(int j=0;j<(int)b.size();j++)c[i+j]=k.A[c[i+j]][k.M[a[i]][b[j]]];return trim(c);
}
Pol deriv(const Pol&a){Pol b;for(int i=1;i<(int)a.size();i++)b.push_back(k.M[a[i]][i%5]);return trim(b);}
pair<Pol,Pol> divp(Pol a,const Pol&b){
 assert(!b.empty()); Pol q(a.size());int m=k.inv[b.back()];
 while(a.size()>=b.size()){
  int i=a.size()-b.size(),u=k.M[a.back()][m];q[i]=u;
  for(int j=0;j<(int)b.size();j++)a[i+j]=k.A[a[i+j]][k.N[k.M[b[j]][u]]];
  a=trim(a);
 }
 return {trim(q),a};
}
Pol gcdp(Pol a,Pol b){while(!b.empty()){auto r=divp(a,b).second;a=b;b=r;}return a.empty()?a:scale(a,k.inv[a.back()]);}
Pol strip(Pol a,Pol fac){assert(!a.empty());while(true){auto [q,r]=divp(a,fac);if(!r.empty())return a;a=q;}}
