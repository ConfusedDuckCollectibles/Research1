#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define K 286
extern int nc_open(const char*,int,int*);
extern int nc_inq_varid(int,const char*,int*);
extern int nc_get_var_string(int,int,char**);
extern int nc_get_var_double(int,int,double*);
extern int nc_free_string(size_t,char**);
int comp(const void *a,const void *b){double x=*(const double*)a,y=*(const double*)b;return (x>y)-(x<y);}
int main(void){
 int f,a,b,n=0,m=0,k=0;
 char *s[490]={0};double *v=malloc(490*5*K*sizeof(double)),u[244],d[244];
 if(!v||nc_open("2300_GMSL.nc",0,&f)||nc_inq_varid(f,"filenames",&a)||nc_inq_varid(f,"gmsl",&b)||nc_get_var_string(f,a,s)||nc_get_var_double(f,b,v))return 1;
 for(int i=0;i<490;i++){
  const char *p=strstr(s[i],"_expAE");if(!p)continue;
  int j=atoi(p+6);if(!(j>=2&&j<=5)&&!(j>=11&&j<=14))continue;
  u[n++]=v[(i*5+1)*K+285]+v[(i*5+2)*K+285]+v[(i*5+3)*K+285];
  if(strncmp(s[i],"IMAU_UFEMISM",12)||strstr(s[i],"_AIS_IMAU_"))d[m++]=u[n-1];
  else k++;
 }
 qsort(u,n,sizeof(double),comp);qsort(d,m,sizeof(double),comp);
 printf("native independent %d %d %d %.14f %.14f\n",n,m,k,(u[n/2]+u[(n-1)/2])/2,(d[m/2]+d[(m-1)/2])/2);
 nc_free_string(490,s);free(v);
 return (n!=244||m!=228||k!=16);
}
