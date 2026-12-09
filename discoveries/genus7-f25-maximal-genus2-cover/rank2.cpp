#define VERIFY_AS_LIB
#include "../genus7-f25-87-exclusion/verify.cpp"
int main(){
 ifstream f("principal.txt");int k=0;f>>k;assert(k==8);
 vector<int> has_two;
 for(int h=0;h<k;h++){
   auto P=load(f);auto v=exact_vectors(P,2);
   int n=v.size();
   cout<<h<<" "<<n<<endl;
   if(n>=12)has_two.push_back(h);
 }
 assert((has_two==vector<int>{0,2}));
}
