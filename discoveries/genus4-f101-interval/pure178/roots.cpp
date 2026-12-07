#include <array>
#include <cstdio>
using A=std::array<int,3>;
int p(int n){return (n%101+101)%101;}
A mul(A x,A y){int z[5]={};for(int i=0;i<3;++i)for(int j=0;j<3;++j)z[i+j]+=x[i]*y[j];for(int i=4;i>=3;--i){z[i-2]-=z[i];z[i-3]-=z[i];}return {p(z[0]),p(z[1]),p(z[2])};}
int main(){
 for(int a,b,c,t;scanf("%d%d%d%d",&a,&b,&c,&t)==4;){
  bool found=false;
  for(int x=0;x<101&&!found;++x)for(int y=0;y<101&&!found;++y)for(int z=0;z<101&&!found;++z){
    A u={x,y,z},v={p(x+a),y,z};v=mul(u,v);v[0]=p(v[0]+b);v=mul(u,v);
    if(!p(v[0]+c)&&!v[1]&&!v[2]){printf("%d %d %d %d %d %d\n",a,b,c,x,y,z);found=true;}
  }
  if(!found)return 1;
 }
}
