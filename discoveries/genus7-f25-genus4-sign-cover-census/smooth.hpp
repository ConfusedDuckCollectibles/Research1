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
bool smooth(Pt p,Row r){
 Pol A,B,G{1,0,0,1},exclude;
 if(p==O){
  if(!r[5]&&!r[4])return false;
  A=trim({r[0],r[1],r[3],r[5]});B=trim({r[2],r[4]});
 }else{
  if((!r[3]&&!r[2])||(!r[5]&&!r[4]))return false;
  auto [u,v]=p; int yy=k.N[v];
  int q0=k.M[k.M[3][k.M[u][u]]][k.inv[k.M[2][yy]]];
  int q1=k.M[k.A[k.M[3][u]][k.N[k.M[q0][q0]]]][k.inv[k.M[2][yy]]];
  int v0[6]={1,u,yy,k.M[u][u],q0,k.M[q0][q0]};
  int v1[6]={0,1,q0,k.M[2][u],q1,k.M[2][k.M[q0][q1]]};
  int a=0,b=0;for(int j=0;j<6;j++){a=k.A[a][k.M[r[j]][v0[j]]];b=k.A[b][k.M[r[j]][v1[j]]];}
  if(!a&&!b)return false;
  exclude={k.N[u],1}; auto w=mulp(exclude,exclude);
  A=addp(addp(mulp(trim({r[0],r[1],r[3]}),w),scale(exclude,k.M[r[4]][v])),scale(addp(G,Pol{k.M[v][v]}),r[5]));
  B=addp(addp(scale(w,r[2]),scale(exclude,r[4])),trim({k.M[2][k.M[r[5]][v]]}));
 }
 Pol d=gcdp(A,B);assert(!d.empty());
 A=divp(A,d).first;B=divp(B,d).first;
 Pol N=addp(mulp(A,A),scale(mulp(G,mulp(B,B)),4));
 assert(!N.empty());
 if(!exclude.empty()){d=strip(d,exclude);N=strip(N,exclude);}
 for(auto [v,w]:vector<pair<Pol,Pol>>{{d,deriv(d)},{d,G},{d,N},{N,deriv(N)}})
  if(gcdp(v,w).size()>1)return false;
 return true;
}
