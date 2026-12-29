// Exact Euclidean nearest distance to union of closed triangular faces,
// explicitly retained fixed edges, and isolated fixed vertices.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>
using V=std::array<double,3>;
V add(V a,V b){for(int i=0;i<3;i++)a[i]+=b[i];return a;}
V sub(V a,V b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
V mul(V a,double t){for(int i=0;i<3;i++)a[i]*=t;return a;}
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double sq(V a){return dot(a,a);}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double seg(V p,V a,V b){
 V d=sub(b,a),r=sub(p,a);double q=sq(d);if(q<1e-30)return sq(r);
 double t=std::clamp(dot(r,d)/q,0.,1.);return sq(sub(r,mul(d,t)));
}
double tri(V p,V a,V b,V c){
 V ab=sub(b,a),ac=sub(c,a),r=sub(p,a),n=cross(ab,ac);
 double nn=sq(n);
 if(nn>1e-28){
  // Barycentric coefficients from oriented cross products, no subtractive Gram determinant.
  double u=dot(cross(r,ac),n)/nn,v=dot(cross(ab,r),n)/nn;
  if(u>=0.&&v>=0.&&u+v<=1.){double h=dot(r,n);return h*h/nn;}
 }
 return std::min({seg(p,a,b),seg(p,b,c),seg(p,c,a)});
}
V closest_seg(V p,V a,V b){
 V d=sub(b,a),r=sub(p,a);double q=sq(d);if(q<1e-30)return a;
 return add(a,mul(d,std::clamp(dot(r,d)/q,0.,1.)));
}
V closest_tri(V p,V a,V b,V c){
 V ab=sub(b,a),ac=sub(c,a),r=sub(p,a),n=cross(ab,ac);
 double nn=sq(n);
 if(nn>1e-28){double u=dot(cross(r,ac),n)/nn,v=dot(cross(ab,r),n)/nn;
  if(u>=0.&&v>=0.&&u+v<=1.)return sub(p,mul(n,dot(r,n)/nn));}
 V x=closest_seg(p,a,b),y=closest_seg(p,b,c),z=closest_seg(p,c,a);
 double dx=sq(sub(p,x)),dy=sq(sub(p,y)),dz=sq(sub(p,z));
 return dx<=dy&&dx<=dz?x:dy<=dz?y:z;
}
struct P{V a,b,c,lo,hi,mid;int type;};
struct Node{V lo,hi;int l=-1,r=-1,first=0,last=0;};
struct Tree{
 std::vector<P> p;std::vector<int> ix;std::vector<Node> nodes;
 Tree(const double* data,const int* kinds,int n){
  p.resize(n);ix.resize(n);std::iota(ix.begin(),ix.end(),0);
  for(int i=0;i<n;++i){P& z=p[i];for(int j=0;j<3;++j){
   z.a[j]=data[i*9+j];z.b[j]=data[i*9+3+j];z.c[j]=data[i*9+6+j];
   z.lo[j]=std::min({z.a[j],z.b[j],z.c[j]});z.hi[j]=std::max({z.a[j],z.b[j],z.c[j]});z.mid[j]=(z.lo[j]+z.hi[j])*.5;
  }z.type=kinds[i];}nodes.reserve(2*n);build(0,n);
 }
 int build(int first,int last){
  int k=nodes.size();nodes.push_back({});
  Node n;n.first=first;n.last=last;n.lo.fill(std::numeric_limits<double>::infinity());n.hi.fill(-std::numeric_limits<double>::infinity());
  for(int j=first;j<last;j++){P& z=p[ix[j]];for(int t=0;t<3;t++){n.lo[t]=std::min(n.lo[t],z.lo[t]);n.hi[t]=std::max(n.hi[t],z.hi[t]);}}
  if(last-first>8){int axis=0;for(int j=1;j<3;j++)if(n.hi[j]-n.lo[j]>n.hi[axis]-n.lo[axis])axis=j;
   int m=(first+last)/2;std::nth_element(ix.begin()+first,ix.begin()+m,ix.begin()+last,[&](int a,int b){return p[a].mid[axis]<p[b].mid[axis];});
   n.l=build(first,m);n.r=build(m,last);
  }nodes[k]=n;return k;
 }
 double lb(const Node& n,const V& q)const{double d=0.;for(int j=0;j<3;j++){double v=std::max({n.lo[j]-q[j],0.,q[j]-n.hi[j]});d+=v*v;}return d;}
 void find(int k,V q,double& best)const{
  const Node& n=nodes[k];if(lb(n,q)>best)return;
  if(n.l<0){for(int i=n.first;i<n.last;i++){const P& z=p[ix[i]];double d=z.type==3?tri(q,z.a,z.b,z.c):z.type==2?seg(q,z.a,z.b):sq(sub(q,z.a));if(d<best)best=d;}return;}
  double a=lb(nodes[n.l],q),b=lb(nodes[n.r],q);
  if(a<b){if(a<=best)find(n.l,q,best);if(b<=best)find(n.r,q,best);}
  else{if(b<=best)find(n.r,q,best);if(a<=best)find(n.l,q,best);}
 }
 void witness(int k,V q,double& best,int& winner)const{
  const Node& n=nodes[k];if(lb(n,q)>best)return;
  if(n.l<0){for(int i=n.first;i<n.last;i++){const P& z=p[ix[i]];double d=z.type==3?tri(q,z.a,z.b,z.c):z.type==2?seg(q,z.a,z.b):sq(sub(q,z.a));if(d<best){best=d;winner=ix[i];}}return;}
  double a=lb(nodes[n.l],q),b=lb(nodes[n.r],q);
  if(a<b){if(a<=best)witness(n.l,q,best,winner);if(b<=best)witness(n.r,q,best,winner);}
  else{if(b<=best)witness(n.r,q,best,winner);if(a<=best)witness(n.l,q,best,winner);}
 }
};
extern "C"{
void* support_create(const double* x,const int* kind,int n){return new Tree(x,kind,n);}
void support_free(void* t){delete static_cast<Tree*>(t);}
void support_query(const void* ptr,const double* x,int n,double* out){
 const Tree& t=*static_cast<const Tree*>(ptr);
 #pragma omp parallel for schedule(static) if(n>512)
 for(int i=0;i<n;i++){V q={x[3*i],x[3*i+1],x[3*i+2]};double b=std::numeric_limits<double>::infinity();t.find(0,q,b);out[i]=std::sqrt(b);}
}
void support_witness(const void* ptr,const double* x,int n,double* dist,double* out,int* faces){
 const Tree& t=*static_cast<const Tree*>(ptr);
 #pragma omp parallel for schedule(static) if(n>512)
 for(int i=0;i<n;i++){V q={x[3*i],x[3*i+1],x[3*i+2]};double b=std::numeric_limits<double>::infinity();int win=-1;t.witness(0,q,b,win);faces[i]=win;dist[i]=std::sqrt(b);
  const P& p=t.p[win];V c=p.type==3?closest_tri(q,p.a,p.b,p.c):p.type==2?closest_seg(q,p.a,p.b):p.a;
  for(int j=0;j<3;j++)out[3*i+j]=c[j];
 }
}
}
