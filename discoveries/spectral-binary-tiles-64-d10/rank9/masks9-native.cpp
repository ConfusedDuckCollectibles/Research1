#define main maskoldmain
#include "support9.cpp"
#undef main
bool subm(M const&A,M const&B){for(int i=0;i<8;i++)if(A[i]&~B[i])return false;return true;}
struct Row{M m; vector<int> C;int p;};
int main(int c,char** v){
  int id=stoi(v[1]);string base=to_string(id);ifstream f("cover9-"+base+".txt");
  vector<Row> R;string l;
  while(getline(f,l)){
    istringstream a(l);Row q{};q.C.resize(32);int D[512]{};
    for(int&x:q.C){a>>x;assert(x>=0&&x<512&&!D[x]);D[x]=1;}
    for(int h=1;h<512;h*=2)for(int i=0;i<512;i+=2*h)for(int j=i;j<i+h;j++){
       int x=D[j],y=D[j+h];D[j]=x+y;D[j+h]=x-y;
    }
    for(int j=0;j<512;j++)if(!D[j])q.m[j>>6]|=1ULL<<(j&63);
    q.p=pop(q.m);R.push_back(move(q));
  }
  stable_sort(R.begin(),R.end(),[](Row const&a,Row const&b){return a.p<b.p;});
  vector<Row>Mins;
  for(auto&q:R)if(none_of(Mins.begin(),Mins.end(),[&](Row const&t){return subm(t.m,q.m);}))Mins.push_back(move(q));
  ofstream o(base+".masks"),r(base+".representatives");
  for(auto& q:Mins){
    for(int k=7;k>=0;k--)o<<hex<<setw(16)<<setfill('0')<<q.m[k];
    o<<"\n";for(int x:q.C)r<<x<<" ";r<<"\n";
  }
  cerr<<id<<" total "<<R.size()<<" minimal "<<Mins.size()<<endl;
}
