int idx(int x,int y){for(int i=0;i<(int)p.size();i++)if(p[i].x==x&&p[i].y==y)return i;abort();}

int sub(int a,int b){return A[a][N[b]];}
struct Line{ int kind=0, a=0,b=0; }; // one, vertical x-a, y-a*x-b
struct Add {int r; Line l;};
Add ell(int u,int v){
 if(u==O||v==O)return {u==O?v:u,{}};
 auto [x,y]=p[u];auto [w,z]=p[v];
 if(x==w&&A[y][z]==0)return {O,{1,x,0}};
 int m= x==w ? M[der(x)][I[A[y][y]]] : M[sub(z,y)][I[sub(w,x)]];
 int q=sub(sub(M[m][m],x),w),s=sub(M[m][sub(x,q)],y);
 return {idx(q,s),{2,m,sub(y,M[m][x])}};
}
pair<int,int> lead(Line l,int u){
 if(l.kind==0)return {0,1};
 if(u==O)return l.kind==1?pair{-2,1}:pair{-3,4};
 auto [x,y]=p[u];
 if(l.kind==1){int v=sub(x,l.a); if(v)return {0,v};return y?pair{1,1}:pair{2,int(I[der(x)])};}
 int v=sub(sub(y,M[l.a][x]),l.b);if(v)return {0,v};
 if(!y)return {1,1};
 int inv=I[A[y][y]],d1=M[der(x)][inv],d2=M[sub(M[3][x],M[d1][d1])][inv];
 if(d1!=l.a)return {1,sub(d1,l.a)};
 if(d2)return {2,d2};
 int d3=M[sub(1,M[2][M[d1][d2]])][inv];
 assert(d3);return {3,d3};
}
pair<int,int> phi(Add add,int i){
 auto [m,v]=lead(add.l,i);
 if(add.l.kind!=2)return {m,v};
 auto [n,w]=lead({1,p[add.r].x,0},i);
 return {m-n,M[v][I[w]]};
}
void twisted(){
 vector<int> three;
 for(int i=0;i<(int)p.size();i++){
  int j=ell(ell(i,i).r,i).r;
  if(find(three.begin(),three.end(),j)==three.end())three.push_back(j);
 }
 
 bool used[36]{};
 vector<int> reps;
 for(int i=0;i<(int)p.size();i++)if(!used[i]){
  reps.push_back(i);
  for(int j:three)used[ell(i,j).r]=true;
 }
 assert(reps.size()*three.size()==p.size());
 vector<vector<Mask>> all;
 for(auto q:p)all.push_back(masks(q));
 long long pairs=0, disjoint=0, high=0, excluded=0;
 int best=0;
 array<long long,109> hist{};
 for(int u:reps)for(int q=0;q<(int)p.size();q++){
  Add x=ell(q,q),y=ell(x.r,q),z=ell(u,y.r);
  int r=z.r;
  B phase[3]{};
  for(int i=0;i<(int)p.size();i++){
   auto [a,A0]=phi(x,i);auto [b,B0]=phi(y,i);auto [c,C0]=phi(z,i);
   int expected=(i==u)-(i==r)+3*((i==q)-(i==O));
   assert(a+b+c==expected);
   phase[C[M[M[A0][B0]][C0]]]|=B(1)<<i;
  }
  for(const auto &a:all[u]){
   B acl[3]{};
   for(int k=0;k<3;k++)for(int h=0;h<3;h++)acl[k]|=a.cl[(k-h+3)%3]&phase[h];
   for(const auto &b:all[r]){
    pairs++;
    if(a.cl[3]&b.cl[3])continue;
    if(u==r&&a.coeff==b.coeff)continue;
    disjoint++;
    int zz=popcount(a.cl[3]|b.cl[3]);
    for(int c=0;c<3;c++){
     int n=zz;
     for(int k=0;k<3;k++)n+=3*popcount(acl[(k+c)%3]&b.cl[k]);
     hist[n]++;best=max(best,n);
     if(n>=85 && n<=96){
      if(a.malformed||b.malformed){++excluded;continue;}
      high++;
      cout<<"twisted "<<u<<","<<r<<","<<q<<" z "<<zz<<" residue "<<c<<" n "<<n<<" :";
      for(int x:a.coeff)cout<<" "<<x;
      cout<<" /";for(int x:b.coeff)cout<<" "<<x;cout<<"\n";
     }
    }
   }
  }
 }
 best=0;for(int n=0;n<=96;n++)if(hist[n])best=n;
 cout<<"mixed summary reps "<<reps.size()<<" pairs "<<pairs<<" disjoint "<<disjoint<<" best "<<best<<" surviving high "<<high<<" repeated-rational-zero high "<<excluded;
 for(int n=81;n<=108;n++)if(hist[n])cout<<" "<<n<<":"<<hist[n];
 cout<<"\n";
}
