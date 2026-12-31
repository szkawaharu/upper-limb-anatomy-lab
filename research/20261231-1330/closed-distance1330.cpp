// Independent unsigned closest-point + oriented ray winding for closed triangle
// research meshes. Multiple ray directions, explicit edge ambiguity, no
// assumption that a pseudonormal sign is a volume sign. Not exact predicates;
// unresolved or inconsistent rays remain flagged and must not qualify a model.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>
#include <cstdio>
using I=uint32_t;
struct V{double x,y,z;double& operator[](int i){return (&x)[i];}double operator[](int i)const{return (&x)[i];}};
V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}V operator*(V a,double z){return {a.x*z,a.y*z,a.z*z};}double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
V mn(V a,V b){return {std::min(a.x,b.x),std::min(a.y,b.y),std::min(a.z,b.z)};}V mx(V a,V b){return {std::max(a.x,b.x),std::max(a.y,b.y),std::max(a.z,b.z)};}
struct Box{V lo{1e100,1e100,1e100},hi{-1e100,-1e100,-1e100};void add(V a){lo=mn(lo,a);hi=mx(hi,a);}void add(Box b){add(b.lo);add(b.hi);}
 double distance2(V a)const{double d=0;for(int i=0;i<3;i++){double u=std::max({lo[i]-a[i],a[i]-hi[i],0.});d+=u*u;}return d;}
 bool ray(V a,V inv)const{double l=0,h=1e100;for(int i=0;i<3;i++){double t=(lo[i]-a[i])*inv[i],s=(hi[i]-a[i])*inv[i]; l=std::max(l,std::min(t,s));h=std::min(h,std::max(t,s));if(l>h)return false;}return h>0;}
};
struct T{V a,b,c,cent;Box box;};
struct Node{Box box;I start=0,end=0,left=0,right=0;};
struct Hit{double d2=1e100;I face=UINT32_MAX;V point{};V bary{};};
V closest(V p,const T& t,V& w){V a=t.a,b=t.b,c=t.c,ab=b-a,ac=c-a,ap=p-a;double d1=dot(ab,ap),d2=dot(ac,ap);
 if(d1<=0&&d2<=0){w={1,0,0};return a;}
 V bp=p-b;double d3=dot(ab,bp),d4=dot(ac,bp);if(d3>=0&&d4<=d3){w={0,1,0};return b;}
 double vc=d1*d4-d3*d2;if(vc<=0&&d1>=0&&d3<=0){double v=d1/(d1-d3);w={1-v,v,0};return a+ab*v;}
 V cp=p-c;double d5=dot(ab,cp),d6=dot(ac,cp);if(d6>=0&&d5<=d6){w={0,0,1};return c;}
 double vb=d5*d2-d1*d6;if(vb<=0&&d2>=0&&d6<=0){double v=d2/(d2-d6);w={1-v,0,v};return a+ac*v;}
 double va=d3*d6-d5*d4;if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0){double v=(d4-d3)/((d4-d3)+(d5-d6));w={0,1-v,v};return b+(c-b)*v;}
 double den=va+vb+vc;
 if(!std::isfinite(den)||std::abs(den)<1e-35){ // conservative closest edge fallback
  double best=1e100;V q{};std::array<V,3> vv{a,b,c};
  for(int i=0;i<3;i++){V e=vv[(i+1)%3]-vv[i];double z=dot(e,e);double l=z>0?std::clamp(dot(p-vv[i],e)/z,0.,1.):0.;V c0=vv[i]+e*l;double ds=dot(p-c0,p-c0);if(ds<best){best=ds;q=c0;w={0,0,0};w[i]=1-l;w[(i+1)%3]=l;}}return q;
 }
 double v=vb/den,u=vc/den;w={1-v-u,v,u};return a+ab*v+ac*u;
}
struct Ray{int winding=0,n=0,near=0;};
struct Mesh{
 std::vector<T> tri;std::vector<I> ids;std::vector<Node> nodes;
 Mesh(const double* v,const I*f,I n){tri.resize(n);ids.resize(n);std::iota(ids.begin(),ids.end(),0);for(I i=0;i<n;i++){T&t=tri[i];auto at=[&](I j){const double*p=v+3*j;return V{p[0],p[1],p[2]};};t.a=at(f[3*i]);t.b=at(f[3*i+1]);t.c=at(f[3*i+2]);t.cent=(t.a+t.b+t.c)*(1./3);t.box.add(t.a);t.box.add(t.b);t.box.add(t.c);}nodes.reserve(n/2);build(0,n);}
 I build(I a,I b){I i=nodes.size();nodes.emplace_back();Box box,cent;for(I j=a;j<b;j++){box.add(tri[ids[j]].box);cent.add(tri[ids[j]].cent);}nodes[i].box=box;nodes[i].start=a;nodes[i].end=b;if(b-a<=8)return i;V e=cent.hi-cent.lo;int k=e.x>e.y?(e.x>e.z?0:2):(e.y>e.z?1:2);I m=(a+b)/2;std::nth_element(ids.begin()+a,ids.begin()+m,ids.begin()+b,[&](I l,I r){return tri[l].cent[k]<tri[r].cent[k];});I l=build(a,m),r=build(m,b);nodes[i].left=l;nodes[i].right=r;return i;}
 void nearest(I i,V p,Hit&h)const{const auto&n=nodes[i];if(n.box.distance2(p)>h.d2)return;if(!n.left){for(I j=n.start;j<n.end;j++){I f=ids[j];V w;V a=closest(p,tri[f],w);double d=dot(p-a,p-a);if(d<h.d2){h={d,f,a,w};}}return;}double l=nodes[n.left].box.distance2(p),r=nodes[n.right].box.distance2(p);if(l<=r){if(l<=h.d2)nearest(n.left,p,h);if(r<=h.d2)nearest(n.right,p,h);}else{if(r<=h.d2)nearest(n.right,p,h);if(l<=h.d2)nearest(n.left,p,h);}}
 void ray(I i,V o,V d,V inv,Ray&r)const{const auto&n=nodes[i];if(!n.box.ray(o,inv))return;if(n.left){ray(n.left,o,d,inv,r);ray(n.right,o,d,inv,r);return;}for(I j=n.start;j<n.end;j++){
  const T&t=tri[ids[j]];if(!t.box.ray(o,inv))continue;V e=t.b-t.a,f=t.c-t.a,p=cross(d,f);double det=dot(e,p);double scale=std::sqrt(dot(e,e)*dot(f,f)*dot(d,d));if(std::abs(det)<=1e-13*scale)continue;V s=o-t.a;double u=dot(s,p)/det;V q=cross(s,e);double w=dot(d,q)/det,tt=dot(f,q)/det;
  if(tt<0||u< -1e-10||w< -1e-10||u+w>1+1e-10)continue;
  if(std::min({u,w,1-u-w})<1e-10||tt<1e-9){r.near++;continue;}
  r.n++;r.winding+=(det<0?1:-1); // dot(outward normal,d)=-det
 }}
};
extern "C" void* build_mesh(const double*v,const I*f,I n){return new Mesh(v,f,n);}
extern "C" void free_mesh(void*p){delete static_cast<Mesh*>(p);}
extern "C" void query_mesh(void* p,const double*x,I n,double*out,I*face,double*bary,int*flags,int*wind,int threads){
 const Mesh&m=*static_cast<Mesh*>(p);
 const V dirs[5]={{1,.3713906763541037,.719422737},{-.475139,1,.293377},{.278917,-.641772,1},{1,-.816217,-.431179},{-.182323,-1,.591831}};
 #pragma omp parallel for schedule(dynamic,128) num_threads(threads)
 for(int64_t i=0;i<n;i++){
  V o{x[3*i],x[3*i+1],x[3*i+2]};Hit h;m.nearest(0,o,h);double dist=std::sqrt(h.d2);face[i]=h.face;bary[3*i]=h.bary.x;bary[3*i+1]=h.bary.y;bary[3*i+2]=h.bary.z;
  int nvalid=0,ww=0,par=0,bad=0; if(dist<1e-9){flags[i]=4;wind[i]=0;out[i]=0;continue;}
  if(m.nodes[0].box.distance2(o)>0){flags[i]=0;wind[i]=0;out[i]=dist;continue;}
  for(V d:dirs){Ray r;m.ray(0,o,d,{1/d.x,1/d.y,1/d.z},r);if(r.near)continue;if(nvalid==0){ww=r.winding;par=r.n%2;}else if(ww!=r.winding||par!=r.n%2)bad=1;nvalid++;if(nvalid==3)break;}
  flags[i]=nvalid<2?1:bad?2:ww<0?8:0;wind[i]=ww;out[i]=ww>0?-dist:dist;
 }
}
