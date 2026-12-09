#define main cover_main
#include "cover.cpp"
#undef main

// Multiplicative logs modulo cubes.
int lg[25],zet,ns;
int mod(int x){return (x%3+3)%3;}
struct Rel{vector<int> a,b; array<int,3> g;};
int gauss(vector<Rel>& rows,vector<int> banned){
 int len=rows.at(0).a.size(),r=0;
 for(int p=0;p<len;p++){
  if(find(banned.begin(),banned.end(),p)!=banned.end())continue;
  int j=r;for(;j<(int)rows.size()&&!rows[j].a[p];j++);
  if(j==(int)rows.size())continue;
  swap(rows[j],rows[r]);int c=rows[r].a[p];
  for(int i=0;i<len;i++)rows[r].a[i]=mod(rows[r].a[i]*c),rows[r].b[i]=mod(rows[r].b[i]*c);
  for(int z=0;z<(int)rows.size();z++)if(z!=r&&rows[z].a[p]){
    c=rows[z].a[p];for(int i=0;i<len;i++)rows[z].a[i]=mod(rows[z].a[i]-c*rows[r].a[i]),rows[z].b[i]=mod(rows[z].b[i]-c*rows[r].b[i]);
  }
  r++;
 }
 return r;
}
int main(int argc,char**){
 Ext e(1),e3(3);
 for(ns=2;k.chi[ns]!=-1;ns++);
 for(zet=2;k.power(zet,3)!=1;zet++);
 for(int x=1;x<25;x++){int l=k.power(x,8);lg[x]= l==1?0:l==zet?1:2;}
 auto pp=points(e);array<Pt,3> supports{O,Pt{0,4},Pt{1,20}};
 auto pp3=points(e3);
 array<vector<Row>,3> m1a,m3a;for(int z=0;z<3;z++){m1a[z]=mat(supports[z],e);m3a[z]=mat(supports[z],e3);}
 vector<int> reps,fr(e3.size),log3(e3.size);
 for(int j=0;j<e3.size;j++){
  fr[j]=e3.pow(j,25);int z=e3.pow(j,5208);assert(j==0||z==1||z==zet||z==k.M[zet][zet]);
  log3[j]=z==1?0:z==zet?1:2;
 }
 for(int j=1;j<(int)pp3.size();j++){
  auto [x,y]=pp3[j];Pt q1{fr[x],fr[y]},q2{fr[q1.first],fr[q1.second]};
  if(pp3[j]<q1&&pp3[j]<q2)reps.push_back(j);
 }
 assert(reps.size()==5280);
 int id,x,y,s,n1,n2,n3,z1,z2,z3;
 while(cin>>id>>x>>y>>s>>n1>>n2>>n3>>z1>>z2>>z3){
  assert(n1==56 || n1==59);
  auto p=supports.at(id);auto& m=m1a[id];auto& m3=m3a[id];
  Row v{x/625,(x/25)%25,x%25,y/625,(y/25)%25,y%25};
  vector<int> w(36,-1),split;
  for(int i=0;i<36;i++){
   w[i]=k.root[k.M[s?ns:1][eval(m[i],v,e)]];
   if(w[i]>0)split.push_back(i);
  }
  int L=split.size();assert(2*L+z1==n1);
  vector<Rel> rows;
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++){
   vector<int> gv(36);
   for(int i=0;i<36;i++){
     if(pp[i]==O)gv[i]=p==O?c:b;
     else if(pp[i]==p)gv[i]=c;
     else gv[i]=k.A[a][k.A[k.M[b][m[i][1]]][k.M[c][m[i][p==O?2:4]]]];
   }
   int zeros=0;
   for(int i=0;i<36;i++)zeros+=(w[i]!=-1 && (gv[i]==w[i]||gv[i]==k.N[w[i]]));
   if(zeros!=6)continue;
   Rel r{vector<int>(L),vector<int>(L),{a,b,c}};
   for(int j=0;j<L;j++){
    int i=split[j], num=k.A[gv[i]][w[i]], den=k.A[gv[i]][k.N[w[i]]];
    r.a[j]=!num?1:!den?2:0;
    if(num&&den)r.b[j]=mod(lg[num]-lg[den]);
   }
   rows.push_back(r);
  }
  if(argc>1)reverse(rows.begin(),rows.end());
  auto rr=rows;int r0=gauss(rr,{}); map<int,int> counts;int solved=0, hit=0;
  for(int a=0;a<L;a++)for(int b=a+1;b<L;b++)for(int c=b+1;c<L;c++){
   if(n1==56){
    for(int u:{1,2})for(int v:{1,2}) {
     bool ok=true;
     for(auto& r:rows)if(!r.a[a]&&!r.a[b]&&!r.a[c]&&mod(r.b[a]+u*r.b[b]+v*r.b[c])){ok=false;break;}
     hit+=ok;
    }
    continue;
   }
   vector<Rel> use;
   for(auto& r:rows)if(!r.a[a]&&!r.a[b]&&!r.a[c])use.push_back(r);
   if(use.empty()){counts[0]++;continue;}
   int t=gauss(use,{a,b,c});counts[t]++;
   if(t!=L-3)continue;solved++;
   for(int u:{1,2})for(int v:{1,2}){
    int nz=0;
    for(int j=0;j<t;j++)nz+=mod(use[j].b[a]+u*use[j].b[b]+v*use[j].b[c])!=0;
    // 3 ramified rational places and one rational 3-cycle required at N_D=59.
    hit+=(nz==1);
   }
  }
  // Choose independent original rows and invert their rational valuation matrix.
  vector<int> chosen;
  vector<vector<int>> pivot(L);
  for(int j=0;j<(int)rows.size() && (int)chosen.size()<L;j++){
   auto aa=rows[j].a;
   for(int z=0;z<L;z++)if(aa[z]){
    if(pivot[z].empty()){pivot[z]=aa;chosen.push_back(j);break;}
    int l=mod(aa[z]*pivot[z][z]);
    for(int i=z;i<L;i++)aa[i]=mod(aa[i]-l*pivot[z][i]);
   }
  }
  if((int)chosen.size()!=L){cout<<"RANKFAIL "<<id<<" "<<x<<" "<<y<<" "<<n1<<" "<<r0<<"/"<<L<<endl;continue;}assert(r0==L);
  vector<Rel> inv;
  for(int i=0;i<L;i++){auto a=rows[chosen[i]];fill(a.b.begin(),a.b.end(),0);a.b[i]=1;inv.push_back(a);}
  int ri=gauss(inv,{});assert(ri==L);
  int split3=0,hit3=0,mnz=L;
  for(int j:reps){
   auto w=e3.sgn[e3.scalar(eval(m3[j],v,e3),s?ns:1)];
   if(w<=0)continue;
   split3++;vector<int> rhs;
   for(int i:chosen){
    auto [a,b,c]=rows[i].g;
    int gv=e3.add(a,e3.add(e3.scalar(m3[j][1],b),e3.scalar(m3[j][p==O?2:4],c)));
    int num=e3.add(gv,w),den=e3.add(gv,e3.neg[w]); assert(num&&den);
    rhs.push_back(mod(log3[num]-log3[den]));
   }
   int nz=0;
   for(auto& row:inv){int dot=0;for(int i=0;i<L;i++)dot+=row.b[i]*rhs[i];nz+=(dot%3!=0);if(n1==56&&nz>2)break;}
   mnz=min(mnz,nz); hit3+=(nz==(n1-50)/3);
  }
  cout<<"cubic "<<split3<<" hit3 "<<hit3<<" min "<<mnz<<"; ";
  cout<<id<<" "<<x<<" "<<y<<" N "<<n1<<" "<<rows.size()<<" rank "<<r0<<" solved "<<solved<<" hit "<<hit<<" hist";
  for(auto [r,c]:counts)cout<<" "<<r<<":"<<c;
  cout<<endl;
 }
}
