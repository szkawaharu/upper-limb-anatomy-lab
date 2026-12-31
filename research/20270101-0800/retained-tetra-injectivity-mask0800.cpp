// Independent retained-domain pair certificate. All source cells are
// complete regular Freudenthal tetrahedra; local strong monotonic
// certificate is independently required by the Python driver. Pair boxes
// fully tiled by retained cells are convex, so integration of that exact
// derivative certificate proves injectivity for all points in such pairs.
// Other mapped tetra pairs are screened via outward interval SAT and
// exact integer dyadic SAT; shared-simplex ambiguous cases are checked
// by exact vertices of the convex halfspace intersection. No release claim.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
template<class T> using V=std::array<T,3>;
template<class T> V<T> sub(const V<T>&a,const V<T>&b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
template<class T> V<T> cross(const V<T>&a,const V<T>&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
template<class T> T dot(const V<T>&a,const V<T>&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
bool zero(const V<Z>&a){return a[0]==0&&a[1]==0&&a[2]==0;}
struct Intv{double l,u;};
double dn(double x){return std::nextafter(x,-std::numeric_limits<double>::infinity());}
double up(double x){return std::nextafter(x,std::numeric_limits<double>::infinity());}
Intv operator+(Intv a,Intv b){return {dn(a.l+b.l),up(a.u+b.u)};}
Intv operator-(Intv a,Intv b){return {dn(a.l-b.u),up(a.u-b.l)};}
Intv operator*(Intv a,Intv b){double w[]={a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u};return {dn(*std::min_element(w,w+4)),up(*std::max_element(w,w+4))};}
struct Tet{std::array<uint32_t,4> v;V<int> c;V<double> lo,hi;};
struct KeyHash{size_t operator()(const V<int>&x)const{size_t z=0;for(int v:x)z=z*1000003u+static_cast<uint32_t>(v);return z;}};
struct Plane{V<Z> n;Z c;};
const int face[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
const int edge[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
template<class T> std::vector<V<T>> axes(const std::array<V<T>,4>&a,const std::array<V<T>,4>&b){
 std::vector<V<T>> z;z.reserve(44);
 for(const auto *p:{&a,&b})for(auto &f:face)z.push_back(cross(sub((*p)[f[1]],(*p)[f[0]]),sub((*p)[f[2]],(*p)[f[0]])));
 for(auto&e:edge)for(auto&f:edge)z.push_back(cross(sub(a[e[1]],a[e[0]]),sub(b[f[1]],b[f[0]])));
 return z;
}
bool strictInterval(const std::array<V<Intv>,4>&a,const std::array<V<Intv>,4>&b){
 for(auto&n:axes(a,b)){
  double alo=INFINITY,ahi=-INFINITY,blo=INFINITY,bhi=-INFINITY;
  for(int k=0;k<4;k++){auto s=dot(n,a[k]);auto t=dot(n,b[k]);alo=std::min(alo,s.l);ahi=std::max(ahi,s.u);blo=std::min(blo,t.l);bhi=std::max(bhi,t.u);}
  if(ahi<blo||bhi<alo)return true;
 }
 return false;
}
std::vector<Plane> planes(const std::array<V<Z>,4>&a){
 std::vector<Plane> p;
 for(int k=0;k<4;k++){auto &f=face[k];auto n=cross(sub(a[f[1]],a[f[0]]),sub(a[f[2]],a[f[0]]));assert(!zero(n));Z c=dot(n,a[f[0]]);
  if(dot(n,a[k])>c){for(auto&i:n)i=-i;c=-c;}assert(dot(n,a[k])<c);p.push_back({n,c});}
 return p;
}
bool inShared(const V<Z>&x,const Z&d,const std::vector<V<Z>>&v){
 if(v.empty())return false;
 V<Z> a={x[0]-d*v[0][0],x[1]-d*v[0][1],x[2]-d*v[0][2]};
 if(v.size()==1)return zero(a);
 V<Z> b=sub(v[1],v[0]);if(v.size()==2){if(!zero(cross(a,b)))return false;Z u=dot(a,b);return u>=0&&u<=d*dot(b,b);}
 // Source face sharing is already covered by convex-cell certificate, but
 // use exact triangle barycentric check as a conservative fallback.
 V<Z> c=sub(v[2],v[0]);auto n=cross(b,c);if(dot(a,n)!=0)return false;
 Z bb=dot(b,b),cc=dot(c,c),bc=dot(b,c),ab=dot(a,b),ac=dot(a,c),den=bb*cc-bc*bc;
 if(den<=0)return false;Z u=ab*cc-ac*bc,vv=ac*bb-ab*bc;return u>=0&&vv>=0&&u+vv<=d*den;
}
// 0 strict/allowed shared, 1 actual extra contact (including positive
// volume), 2 unresolved degenerate intersection.
int exactPair(const Tet&A,const Tet&B,const std::vector<V<Z>>&pts, bool&fallback){
 std::array<V<Z>,4>a,b;std::array<bool,4>sa{},sb{};std::vector<V<Z>>shared;
 for(int k=0;k<4;k++){a[k]=pts[A.v[k]];b[k]=pts[B.v[k]];for(int j=0;j<4;j++)if(A.v[k]==B.v[j]){sa[k]=true;sb[j]=true;shared.push_back(a[k]);}}
 bool equality=false;
 for(auto&n:axes(a,b)){
  if(zero(n))continue;std::array<Z,4>p,q;
  for(int k=0;k<4;k++){p[k]=dot(n,a[k]);q[k]=dot(n,b[k]);}
  auto am=std::minmax_element(p.begin(),p.end());auto bm=std::minmax_element(q.begin(),q.end());
  if(*am.second<*bm.first||*bm.second<*am.first){assert(shared.empty());return 0;}
  if(*am.second==*bm.first){equality=true;bool x=true,y=true;for(int k=0;k<4;k++){if(p[k]==*am.second&&!sa[k])x=false;if(q[k]==*bm.first&&!sb[k])y=false;}if(x||y)return 0;}
  if(*bm.second==*am.first){equality=true;bool x=true,y=true;for(int k=0;k<4;k++){if(p[k]==*am.first&&!sa[k])x=false;if(q[k]==*bm.second&&!sb[k])y=false;}if(x||y)return 0;}
 }
 if(!equality||shared.empty())return 1;
 fallback=true;auto P=planes(a);auto Q=planes(b);P.insert(P.end(),Q.begin(),Q.end());int count=0;
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){
  auto u=cross(P[j].n,P[k].n),v=cross(P[k].n,P[i].n),w=cross(P[i].n,P[j].n);Z d=dot(P[i].n,u);if(d==0)continue;
  V<Z> x;for(int l=0;l<3;l++)x[l]=P[i].c*u[l]+P[j].c*v[l]+P[k].c*w[l];if(d<0){d=-d;for(auto&t:x)t=-t;}
  bool in=true;for(auto&p:P)if(dot(p.n,x)>p.c*d){in=false;break;}if(!in)continue;count++;if(!inShared(x,d,shared))return 1;
 }
 return count?0:2;
}
template<class T> std::vector<T> read(const char*path,size_t n){std::vector<T>a(n);std::ifstream f(path,std::ios::binary);assert(f);f.read(reinterpret_cast<char*>(a.data()),n*sizeof(T));assert(f.gcount()==(long)(n*sizeof(T)));char c;assert(!f.get(c));return a;}
int main(int argc,char**argv){
 assert(argc==6||argc==7);V<int> n{std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5])};V<int> nc{n[0]-1,n[1]-1,n[2]-1};size_t N=size_t(n[0])*n[1]*n[2],C=size_t(nc[0])*nc[1]*nc[2];
 auto flat=read<double>(argv[1],N*3);auto occ=read<uint8_t>(argv[2],C);auto good=argc==7?read<uint8_t>(argv[6],C):occ;for(size_t i=0;i<C;i++)assert(!good[i]||occ[i]);std::vector<V<double>> Y(N);int expMin=0;for(size_t i=0;i<N;i++)for(int k=0;k<3;k++){double v=flat[3*i+k];assert(std::isfinite(v));Y[i][k]=v;if(v){int e;std::frexp(v,&e);expMin=std::min(expMin,e-53);}}
 std::vector<V<Z>> exact(N);std::vector<bool>converted(N,false);
 auto convert=[&](uint32_t i){if(converted[i])return;for(int k=0;k<3;k++){double v=Y[i][k];if(v==0)exact[i][k]=0;else{int e;double m=std::frexp(v,&e);int64_t w=static_cast<int64_t>(std::ldexp(m,53));assert(std::ldexp(double(w),e-53)==v);exact[i][k]=Z(w)<<unsigned(e-53-expMin);}}converted[i]=true;};
 auto cellIdx=[&](int x,int y,int z){return size_t(x)*nc[1]*nc[2]+size_t(y)*nc[2]+z;};
 auto nodeIdx=[&](int x,int y,int z){return uint32_t(size_t(x)*n[1]*n[2]+size_t(y)*n[2]+z);};
 std::vector<int> pref(N,0);auto px=[&](int x,int y,int z){return size_t(x)*n[1]*n[2]+size_t(y)*n[2]+z;};
 for(int x=1;x<n[0];x++)for(int y=1;y<n[1];y++)for(int z=1;z<n[2];z++){auto at=[&](int a,int b,int c){return pref[px(a,b,c)];};pref[px(x,y,z)]=good[cellIdx(x-1,y-1,z-1)]+at(x-1,y,z)+at(x,y-1,z)+at(x,y,z-1)-at(x-1,y-1,z)-at(x-1,y,z-1)-at(x,y-1,z-1)+at(x-1,y-1,z-1);}
 auto rectFull=[&](const V<int>&a,const V<int>&b){V<int>l,h;for(int k=0;k<3;k++){l[k]=std::min(a[k],b[k]);h[k]=std::max(a[k],b[k])+1;}int sum=0;for(int k=0;k<8;k++){V<int>x;int s=0;for(int j=0;j<3;j++){int d=(k>>j)&1;x[j]=d?h[j]:l[j];s+=d;}sum+=(s%2?1:-1)*pref[px(x[0],x[1],x[2])];}return sum==(h[0]-l[0])*(h[1]-l[1])*(h[2]-l[2]);};
 std::vector<Tet> T;T.reserve(std::accumulate(occ.begin(),occ.end(),0ULL)*6);V<uint32_t> stride{uint32_t(n[1]*n[2]),uint32_t(n[2]),1};
 for(int x=0;x<nc[0];x++)for(int y=0;y<nc[1];y++)for(int z=0;z<nc[2];z++){if(!occ[cellIdx(x,y,z)])continue;V<int>p{0,1,2};do{Tet t;t.c={x,y,z};t.v[0]=nodeIdx(x,y,z);for(int k=0;k<3;k++)t.v[k+1]=t.v[k]+stride[p[k]];t.lo={INFINITY,INFINITY,INFINITY};t.hi={-INFINITY,-INFINITY,-INFINITY};for(auto id:t.v)for(int k=0;k<3;k++){t.lo[k]=std::min(t.lo[k],Y[id][k]);t.hi[k]=std::max(t.hi[k],Y[id][k]);}T.push_back(t);}while(std::next_permutation(p.begin(),p.end()));}
 auto bin=[](double x){return int(std::floor(x/8.0));};std::unordered_map<V<int>,std::vector<uint32_t>,KeyHash> bins;
 for(uint32_t i=0;i<T.size();i++){auto&t=T[i];for(int x=bin(t.lo[0]);x<=bin(t.hi[0]);x++)for(int y=bin(t.lo[1]);y<=bin(t.hi[1]);y++)for(int z=bin(t.lo[2]);z<=bin(t.hi[2]);z++)bins[{x,y,z}].push_back(i);}
 uint64_t bbox=0,mono=0,interval=0,ex=0,exactGood=0,fall=0,fail=0,unresolved=0;std::vector<std::array<uint32_t,3>>examples;
 for(auto&kv:bins){auto&key=kv.first;auto&id=kv.second;for(size_t i=0;i<id.size();i++)for(size_t j=i+1;j<id.size();j++){auto&a=T[id[i]],&b=T[id[j]];bool ok=true;V<int> canon;for(int k=0;k<3;k++){double l=std::max(a.lo[k],b.lo[k]),h=std::min(a.hi[k],b.hi[k]);if(l>h){ok=false;break;}canon[k]=bin(l);}if(!ok||canon!=key)continue;bbox++;
   if(rectFull(a.c,b.c)){mono++;continue;}
   std::array<V<Intv>,4>ai,bi;for(int k=0;k<4;k++)for(int l=0;l<3;l++){double x=Y[a.v[k]][l],y=Y[b.v[k]][l];ai[k][l]={x,x};bi[k][l]={y,y};}
   if(strictInterval(ai,bi)){interval++;continue;}
   for(auto k:a.v)convert(k);for(auto k:b.v)convert(k);ex++;bool used=false;int r=exactPair(a,b,exact,used);fall+=used;if(r==0)exactGood++;else{if(r==1)fail++;else unresolved++;if(examples.size()<50)examples.push_back({id[i],id[j],uint32_t(r)});}
 }}
 std::cout<<"{\"retainedTets\":"<<T.size()<<",\"bins\":"<<bins.size()<<",\"mappedAabbPairs\":"<<bbox<<",\"convexRetainedMonotonePairs\":"<<mono<<",\"strictIntervalSeparated\":"<<interval<<",\"exactDyadicPairs\":"<<ex<<",\"exactAllowedPairs\":"<<exactGood<<",\"exactHalfspaceFallbacks\":"<<fall<<",\"extraIntersectionPairs\":"<<fail<<",\"unresolvedPairs\":"<<unresolved<<",\"examples\":[";
 for(size_t i=0;i<examples.size();i++){if(i)std::cout<<",";auto e=examples[i];std::cout<<"["<<e[0]<<","<<e[1]<<","<<e[2]<<"]";}std::cout<<"]}\n";assert(bbox==mono+interval+ex&&ex==exactGood+fail+unresolved);
}
