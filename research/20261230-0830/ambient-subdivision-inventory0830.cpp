#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
#include <cstdint>
using V=std::array<double,3>;
using B=std::array<double,3>;
V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V sub(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V mul(V a,double s){return {a[0]*s,a[1]*s,a[2]*s};}
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double norm(V a){return std::sqrt(dot(a,a));}
V interp(const V *p,B a){return add(add(mul(p[0],a[0]),mul(p[1],a[1])),mul(p[2],a[2]));}
V read(const double* p,uint32_t i){return {p[3*i],p[3*i+1],p[3*i+2]};}
std::vector<B> clip(const std::vector<B>& poly,V a,double c){
 std::vector<B> out;if(poly.size()<3)return out;
 for(size_t i=0;i<poly.size();++i){B p=poly[i],q=poly[(i+1)%poly.size()];double ap=dot(a,p)+c,aq=dot(a,q)+c;bool ip=ap>=-1e-11,iq=aq>=-1e-11;if(ip)out.push_back(p);if(ip!=iq){double t=std::clamp(ap/(ap-aq),0.,1.);out.push_back(add(p,mul(sub(q,p),t)));}}
 return out;
}
double area(const V *p){return norm(cross(sub(p[1],p[0]),sub(p[2],p[0])))*.5;}
V f32(V p,double scale){return {double(float(p[0]*scale))/scale,double(float(p[1]*scale))/scale,double(float(p[2]*scale))/scale};}
double vol(const V*p){return dot(p[0],cross(p[1],p[2]))/6.;}
struct M {bool edgeBad,areaBad,collapsed;};
M metric(const V *x,const V*y){
 double ar=area(x),ay=area(y);if(ar<1e-22||ay<1e-22)return {false,false,true};bool e=false;
 for(int j=0;j<3;++j){double l=norm(sub(x[j],x[(j+1)%3]));double m=norm(sub(y[j],y[(j+1)%3]));if(l<1e-16||m<1e-16)return {false,false,true};double r=m/l;e|=(r<.5||r>2);}
 return {e,ay/ar<.5||ay/ar>2,false};
}
extern "C" void inventory(const double* x,const double* y,const uint32_t* faces,long nf,const int32_t* label,const double* grid,const int32_t* sh,const double* origin,double h,double S,double* output,double* diagnostics){
 int nx=sh[0],ny=sh[1],nz=sh[2]; int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
 auto has=[&](int i,int j,int k){if(i<0||j<0||k<0||i>=nx||j>=ny||k>=nz)return false;long a=((long)i*ny+j)*nz+k;return grid[a*3]!=0||grid[a*3+1]!=0||grid[a*3+2]!=0;};
 auto node=[&](int i,int j,int k){if(i<0||j<0||k<0||i>=nx||j>=ny||k>=nz)return V{0,0,0};long a=((long)i*ny+j)*nz+k;return read(grid,a);};
 auto field=[&](V p){V g={(p[0]-origin[0])/h,(p[1]-origin[1])/h,(p[2]-origin[2])/h};int c[3]={(int)floor(g[0]),(int)floor(g[1]),(int)floor(g[2])};if(c[0]<0||c[1]<0||c[2]<0||c[0]+1>=nx||c[1]+1>=ny||c[2]+1>=nz)return V{0,0,0};V f={g[0]-c[0],g[1]-c[1],g[2]-c[2]};int o[3]={0,1,2};std::sort(o,o+3,[&](int a,int b){return f[a]>f[b];});double w[4]={1-f[o[0]],f[o[0]]-f[o[1]],f[o[1]]-f[o[2]],f[o[2]]};V d=mul(node(c[0],c[1],c[2]),w[0]);for(int j=0;j<3;++j){++c[o[j]];d=add(d,mul(node(c[0],c[1],c[2]),w[j+1]));}return d;};
 // rows 11 labels, 18 columns:
 // orig faces, touched faces, pieces, split faces, failed cover, max closure,
 // old edge/area/collapse, new edge/area/collapse, newly violating (edge/area),
 // old/new volume, max chord error, max added pieces per face, F32 collapse.
 for(long fi=0;fi<nf;++fi){
  const uint32_t *f=faces+3*fi;int k=label[f[0]];double *o=output+18*k;V xx[3]={read(x,f[0]),read(x,f[1]),read(x,f[2])};V yy[3]={read(y,f[0]),read(y,f[1]),read(y,f[2])};V gg[3];V zz[3];int lo[3],hi[3];
  for(int j=0;j<3;++j){for(int i=0;i<3;++i)gg[i][j]=(yy[i][j]-origin[j])/h;lo[j]=(int)floor(std::min({gg[0][j],gg[1][j],gg[2][j]}));hi[j]=(int)floor(std::max({gg[0][j],gg[1][j],gg[2][j]}));}
  double *diag=diagnostics+4*fi;o[0]++;bool touch=false;
  for(int i=std::max(lo[0],0);i<=std::min(hi[0]+1,nx-1)&&!touch;++i)for(int j=std::max(lo[1],0);j<=std::min(hi[1]+1,ny-1)&&!touch;++j)for(int l=std::max(lo[2],0);l<=std::min(hi[2]+1,nz-1)&&!touch;++l)touch=has(i,j,l);
  if(!touch){diag[1]=1;o[2]++;o[13]+=vol(yy);o[14]+=vol(yy);continue;}
  o[1]++;for(int j=0;j<3;++j)zz[j]=add(yy[j],field(yy[j]));double ar0=area(yy), cover=0.;int ct=0;
  for(int a=lo[0];a<=hi[0];++a)for(int b=lo[1];b<=hi[1];++b)for(int c=lo[2];c<=hi[2];++c){
   int cell[3]={a,b,c};V g0[3];for(int i=0;i<3;++i)g0[i]={gg[i][0]-a,gg[i][1]-b,gg[i][2]-c};
   std::vector<B> cube={{1,0,0},{0,1,0},{0,0,1}};
   for(int j=0;j<3&&cube.size()>=3;++j){V q={g0[0][j],g0[1][j],g0[2][j]};cube=clip(cube,q,0);cube=clip(cube,mul(q,-1),1);}
   if(cube.size()<3)continue;
   for(auto &p:perm){
    auto poly=clip(cube,{g0[0][p[0]]-g0[0][p[1]],g0[1][p[0]]-g0[1][p[1]],g0[2][p[0]]-g0[2][p[1]]},0);
    poly=clip(poly,{g0[0][p[1]]-g0[0][p[2]],g0[1][p[1]]-g0[1][p[2]],g0[2][p[1]]-g0[2][p[2]]},0);
    if(poly.size()<3)continue;
    for(size_t i=1;i+1<poly.size();++i){
     B bs[3]={poly[0],poly[i],poly[i+1]};V q0[3],r0[3],s0[3],rf[3],sf[3];for(int j=0;j<3;++j){
      q0[j]=interp(xx,bs[j]);r0[j]=interp(yy,bs[j]);s0[j]=add(r0[j],field(r0[j]));rf[j]=f32(r0[j],S);sf[j]=f32(s0[j],S);
      double err=norm(sub(s0[j],interp(zz,bs[j])));o[15]=std::max(o[15],err);diag[0]=std::max(diag[0],err);}
     double ar=area(r0);if(ar<std::max(ar0*1e-12,1e-15))continue;cover+=ar;ct++;
     M old=metric(q0,r0),now=metric(q0,s0),r=metric(q0,sf);o[6]+=old.edgeBad;o[7]+=old.areaBad;o[8]+=old.collapsed;o[9]+=now.edgeBad;o[10]+=now.areaBad;o[11]+=now.collapsed;bool badnew=(now.edgeBad&&!old.edgeBad)||(now.areaBad&&!old.areaBad);o[12]+=badnew;diag[2]+=badnew;o[17]+=r.collapsed;diag[3]+=r.collapsed;
     o[13]+=vol(r0);o[14]+=vol(s0);
    }
   }
  }
  diag[1]=ct;o[2]+=ct;o[3]+=ct>1;o[4]+=fabs(cover-ar0)>std::max(ar0*1e-7,1e-10);o[5]=std::max(o[5],fabs(cover-ar0));o[16]=std::max(o[16],double(ct));
 }
}
