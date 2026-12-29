#include <cmath>
#include <cstdint>
#include <algorithm>
// CPU orthographic projected triangles, pixel center sampling. Stores nearest
// positive-camera-depth object and face ID, barycentric coordinates. Diagnostic only.
extern "C" void raster(const double* v,const uint32_t* f,int64_t nf,int W,int H,int id,double* z,int32_t* lab,int32_t* face,float* bu,float* bv){
 for(int64_t j=0;j<nf;j++){
  auto a=v+3*f[3*j];auto b=v+3*f[3*j+1];auto c=v+3*f[3*j+2];
  int x0=std::max(0,(int)std::floor(std::min({a[0],b[0],c[0]}))),x1=std::min(W-1,(int)std::ceil(std::max({a[0],b[0],c[0]})));
  int y0=std::max(0,(int)std::floor(std::min({a[1],b[1],c[1]}))),y1=std::min(H-1,(int)std::ceil(std::max({a[1],b[1],c[1]})));
  if(x0>x1||y0>y1)continue;
  double ex=b[0]-a[0],ey=b[1]-a[1],fx=c[0]-a[0],fy=c[1]-a[1],den=ex*fy-ey*fx;if(std::abs(den)<1e-12)continue;
  for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
   double dx=x+.5-a[0],dy=y+.5-a[1],u=(dx*fy-dy*fx)/den,w=(ex*dy-ey*dx)/den,t=1-u-w;
   if(t>=-1e-10&&u>=-1e-10&&w>=-1e-10){double q=t*a[2]+u*b[2]+w*c[2];int k=y*W+x;if(q>z[k]){z[k]=q;lab[k]=id;face[k]=j;bu[k]=u;bv[k]=w;}}
  }
 }
}
