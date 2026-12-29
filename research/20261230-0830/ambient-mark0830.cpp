#include <cmath>
#include <algorithm>
#include <cstdint>
extern "C" int mark(const double* v,const uint32_t* f,long nf,double ox,double oy,double oz,double h,int nx,int ny,int nz,uint8_t* out){
 long count=0; double o[3]={ox,oy,oz};int n[3]={nx,ny,nz};
 for(long i=0;i<nf;++i){
  int l[3],u[3];bool keep=true;
  for(int j=0;j<3;++j){
   double a=v[3*f[3*i]+j],b=v[3*f[3*i+1]+j],c=v[3*f[3*i+2]+j];
   l[j]=(int)floor((std::min(a,std::min(b,c))-o[j])/h);u[j]=(int)floor((std::max(a,std::max(b,c))-o[j])/h)+1;
   if(u[j]<0||l[j]>=n[j]){keep=false;break;}
   l[j]=std::max(0,l[j]);u[j]=std::min(n[j]-1,u[j]);
  }
  if(!keep)continue; ++count;
  for(int a=l[0];a<=u[0];++a)for(int b=l[1];b<=u[1];++b)for(int c=l[2];c<=u[2];++c)out[(a*ny+b)*nz+c]=1;
 }
 return (int)count;
}
