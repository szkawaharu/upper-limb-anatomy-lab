// Independent orthographic CPU triangle-depth diagnostic. No production use.
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <limits>
extern "C" void raster(const double* v,const uint32_t* f,int nf,int x0,int y0,int w,int h,double* z,int32_t* face,double* bary){
 for(int i=0;i<w*h;i++){z[i]=-std::numeric_limits<double>::infinity();face[i]=-1; bary[3*i]=bary[3*i+1]=bary[3*i+2]=0;}
 for(int fi=0;fi<nf;fi++){
  const double *a=v+3*f[3*fi], *b=v+3*f[3*fi+1], *c=v+3*f[3*fi+2];
  double ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2],vx=c[0]-a[0],vy=c[1]-a[1],vz=c[2]-a[2],det=ux*vy-uy*vx;if(det==0) continue;
  int lx=std::max(x0,(int)std::floor(std::min({a[0],b[0],c[0]}))),hx=std::min(x0+w-1,(int)std::ceil(std::max({a[0],b[0],c[0]})));
  int ly=std::max(y0,(int)std::floor(std::min({a[1],b[1],c[1]}))),hy=std::min(y0+h-1,(int)std::ceil(std::max({a[1],b[1],c[1]})));
  for(int y=ly;y<=hy;y++)for(int x=lx;x<=hx;x++){
   double dx=x+.5-a[0],dy=y+.5-a[1],s=(dx*vy-dy*vx)/det,t=(ux*dy-uy*dx)/det;if(s < -1e-12 || t < -1e-12 || s+t>1+1e-12)continue;
   double d=a[2]+s*uz+t*vz;int idx=(y-y0)*w+x-x0;
   if(d>z[idx]){z[idx]=d;face[idx]=fi;bary[3*idx]=1-s-t;bary[3*idx+1]=s;bary[3*idx+2]=t;}
  }
 }
}
