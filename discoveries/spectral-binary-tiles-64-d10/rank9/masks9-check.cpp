#define main smallmain
#include "support9.cpp"
#undef main
M parse(string const&s){M m{};for(int i=0;i<8;i++)m[i]=stoull(s.substr((7-i)*16,16),0,16);return m;}
bool subm(M const&A,M const&B){for(int i=0;i<8;i++)if(A[i]&~B[i])return false;return true;}
int main(int argc,char**argv){
   string root=argv[1];cutoff=stoi(argv[2]);ifstream f(root+".masks");vector<M>A;string l;while(f>>l)A.push_back(parse(l));
   int lo=argc>3?stoi(argv[3]):0,up=argc>4?min(int(A.size()),stoi(argv[4])):int(A.size());
   stable_sort(A.begin(),A.end(),[](M const&a,M const&b){return pop(a)<pop(b);});
   cerr<<root<<" masks "<<A.size()<<endl;
   for(int i=lo;i<up;i++){
      vector<int> pend(A.size()-i);iota(pend.begin(),pend.end(),i);
      int nc=0;
      while(!pend.empty()){
          int j=pend.front();M U=band(A[i],A[j]);
          for(int a=0;a<N;a++)goods[a]=(U[a>>6]>>(a&63))&1;
          int r=solve();
          if(r!=1){cerr<<"CANDIDATE "<<i<<" "<<j<<" status "<<r<<" visits "<<clnodes<<endl;return 1;}
          M dif{};for(int a:spectrum)for(int b:spectrum)if(a!=b)dif[(a^b)>>6]|=1ULL<<((a^b)&63);
          assert(subm(dif,U));
          cout<<i<<" "<<j;for(int a:spectrum)cout<<" "<<a;cout<<"\n";
          pend.erase(remove_if(pend.begin(),pend.end(),[&](int k){return subm(dif,A[k]);}),pend.end());
          ++nc;
      }
      if(i%50==0)cerr<<i<<" "<<nc<<" witnesses"<<endl;
   }
   cerr<<"ALL CHECKED "<<lo<<" "<<up<<endl;
}
