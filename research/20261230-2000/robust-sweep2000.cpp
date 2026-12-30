// Conservative test of linearly interpolated endpoint triangles at SAME time.
// This is not a nonlinear rig trajectory. Exact endpoint AABB; floating
// projection candidates are arbitrary directions, with conservative
// arithmetic error. Any unresolved pair must be independently classified.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
static double extraRadius=0.;
using V=std::array<double,3>; using Tri=std::array<V,3>;
struct Box {V lo,hi;Box():lo{INFINITY,INFINITY,INFINITY},hi{-INFINITY,-INFINITY,-INFINITY}{}};
V sub(const V&a,const V&b){return{a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V cross(const V&a,const V&b){return{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(const V&a,const V&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
void expand(Box&b,const Box&c){for(int i=0;i<3;i++){b.lo[i]=std::min(b.lo[i],c.lo[i]);b.hi[i]=std::max(b.hi[i],c.hi[i]);}}
bool overlap(const Box&a,const Box&b){for(int i=0;i<3;i++)if(a.hi[i]<b.lo[i]||b.hi[i]<a.lo[i])return false;return true;}
template<class T>std::vector<T> read(const std::string&p){std::ifstream f(p,std::ios::ate|std::ios::binary);if(!f)throw std::runtime_error(p);auto n=f.tellg();assert(n>=0&&size_t(n)%sizeof(T)==0);std::vector<T>v(size_t(n)/sizeof(T));f.seekg(0);f.read(reinterpret_cast<char*>(v.data()),n);assert(f);return v;}
struct Mesh{
 std::vector<V>v[2];std::vector<std::array<uint32_t,3>>f;std::vector<Box>box;
 Mesh(const std::string&p0,const std::string&p1,const std::string&fp,bool f64){for(int t=0;t<2;t++){std::vector<double>a;if(f64)a=read<double>(t?p1:p0);else{auto b=read<float>(t?p1:p0);a.assign(b.begin(),b.end());}assert(a.size()%3==0);v[t].resize(a.size()/3);for(size_t i=0;i<v[t].size();i++)for(int k=0;k<3;k++){v[t][i][k]=a[3*i+k];assert(std::isfinite(a[3*i+k]));}}assert(v[0].size()==v[1].size());auto g=read<uint32_t>(fp);assert(g.size()%3==0);f.resize(g.size()/3);box.resize(f.size());for(size_t i=0;i<f.size();i++)for(int j=0;j<3;j++){auto x=g[3*i+j];assert(x<v[0].size());f[i][j]=x;for(int t=0;t<2;t++)for(int k=0;k<3;k++){box[i].lo[k]=std::min(box[i].lo[k],v[t][x][k]);box[i].hi[k]=std::max(box[i].hi[k],v[t][x][k]);}}}
};
struct Node{Box b;uint32_t begin,end;int l=-1,r=-1;bool leaf()const{return l<0;}uint32_t size()const{return end-begin;}};
struct Tree{const Mesh&m;std::vector<uint32_t>ids;std::vector<Node>nodes;Tree(const Mesh&x):m(x){ids.resize(m.f.size());std::iota(ids.begin(),ids.end(),0);nodes.reserve(2*ids.size()/8+16);if(!ids.empty())build(0,ids.size());}
 int build(uint32_t b,uint32_t e){int i=nodes.size();nodes.push_back(Node{});Node a;a.begin=b;a.end=e;for(uint32_t j=b;j<e;j++)expand(a.b,m.box[ids[j]]);if(e-b>12){int k=0;for(int j=1;j<3;j++)if(a.b.hi[j]-a.b.lo[j]>a.b.hi[k]-a.b.lo[k])k=j;uint32_t c=b+(e-b)/2;std::nth_element(ids.begin()+b,ids.begin()+c,ids.begin()+e,[&](uint32_t x,uint32_t y){return m.box[x].lo[k]+m.box[x].hi[k]<m.box[y].lo[k]+m.box[y].hi[k];});a.l=build(b,c);a.r=build(c,e);}nodes[i]=a;return i;}
};
using PairTri=std::array<Tri,2>;
PairTri endpoint(const Mesh&m,uint32_t i){PairTri A;for(int t=0;t<2;t++)for(int j=0;j<3;j++)A[t][j]=m.v[t][m.f[i][j]];return A;}
bool sep(const PairTri&A,const PairTri&B,V w,double mag){
 double s=0;for(double x:w)s=std::max(s,std::abs(x));if(!(s>0)||!std::isfinite(s))return false;for(auto&x:w)x/=s;
 // Any finite direction is valid. Bound projection error plus dyadic
 // endpoint interpolation rounding (depth <= 16). Using endpoint magnitudes
 // of original triangles, not possibly cancelled intermediate values.
 double er=extraRadius*(std::abs(w[0])+std::abs(w[1])+std::abs(w[2]))+4096*std::numeric_limits<double>::epsilon()*mag*(std::abs(w[0])+std::abs(w[1])+std::abs(w[2]))+1e-300;
 bool ab=true,ba=true;
 for(int t=0;t<2;t++){double a0=INFINITY,a1=-INFINITY,b0=INFINITY,b1=-INFINITY;for(int i=0;i<3;i++){double x=dot(A[t][i],w),y=dot(B[t][i],w);a0=std::min(a0,x);a1=std::max(a1,x);b0=std::min(b0,y);b1=std::max(b1,y);}ab&=b0-a1>er;ba&=a0-b1>er;}
 return ab||ba;
}
bool certify(const PairTri&A,const PairTri&B,double mag){
 for(int k=0;k<3;k++){V a={0,0,0};a[k]=1;if(sep(A,B,a,mag))return true;}
 for(int t=0;t<2;t++){V ea[3],eb[3];for(int i=0;i<3;i++){ea[i]=sub(A[t][(i+1)%3],A[t][i]);eb[i]=sub(B[t][(i+1)%3],B[t][i]);}
  V na=cross(ea[0],ea[1]),nb=cross(eb[0],eb[1]);if(sep(A,B,na,mag)||sep(A,B,nb,mag))return true;
  for(auto&x:ea)for(auto&y:eb)if(sep(A,B,cross(x,y),mag))return true;
  for(auto&x:ea)if(sep(A,B,cross(na,x),mag))return true;
  for(auto&x:eb)if(sep(A,B,cross(nb,x),mag))return true;
 }return false;
}
double magnitude(const PairTri&A,const PairTri&B){double m=0;for(auto&t:A)for(auto&v:t)for(auto x:v)m=std::max(m,std::abs(x));for(auto&t:B)for(auto&v:t)for(auto x:v)m=std::max(m,std::abs(x));return m;}
struct Scan{const Tree&a;const Tree&b;std::ofstream out;uint64_t aabb=0,cert=0,unresolved=0,node=0;Scan(const Tree&A,const Tree&B,const std::string&o):a(A),b(B),out(o,std::ios::binary){assert(out);}
 void pair(uint32_t i,uint32_t j){if(!overlap(a.m.box[i],b.m.box[j]))return;aabb++;auto A=endpoint(a.m,i),B=endpoint(b.m,j);if(certify(A,B,magnitude(A,B))){cert++;return;}uint32_t q[2]={i,j};out.write(reinterpret_cast<char*>(q),sizeof(q));unresolved++;}
 void walk(int x,int y){node++;const Node&A=a.nodes[x],&B=b.nodes[y];if(!overlap(A.b,B.b))return;if(A.leaf()&&B.leaf()){for(uint32_t i=A.begin;i<A.end;i++)for(uint32_t j=B.begin;j<B.end;j++)pair(a.ids[i],b.ids[j]);return;}if(B.leaf()||(!A.leaf()&&A.size()>=B.size())){walk(A.l,y);walk(A.r,y);}else{walk(x,B.l);walk(x,B.r);}}
 void report(){out.flush();assert(out);std::cout<<"{\"sweptAabbPairs\":"<<aabb<<",\"fixedAxisCertified\":"<<cert<<",\"unresolved\":"<<unresolved<<",\"nodeVisits\":"<<node<<"}\n";}};
bool rec(const PairTri&A,const PairTri&B,double mag,int depth,uint64_t&calls){calls++;if(certify(A,B,mag))return true;if(depth<=0)return false;PairTri L=A,R=A,M=B,N=B;for(int j=0;j<3;j++)for(int k=0;k<3;k++){L[1][j][k]=R[0][j][k]=A[0][j][k]*.5+A[1][j][k]*.5;M[1][j][k]=N[0][j][k]=B[0][j][k]*.5+B[1][j][k]*.5;}return rec(L,M,mag,depth-1,calls)&&rec(R,N,mag,depth-1,calls);}
int main(int argc,char**argv){assert(argc==9||argc==11);extraRadius=std::stod(argv[argc-1]);assert(extraRadius>=0&&std::isfinite(extraRadius));Mesh A(argv[1],argv[2],argv[3],true),B(argv[4],argv[5],argv[6],false);for(auto &box:A.box)for(int k=0;k<3;k++){box.lo[k]=std::nextafter(box.lo[k]-extraRadius,-INFINITY);box.hi[k]=std::nextafter(box.hi[k]+extraRadius,INFINITY);}if(argc==9){Tree a(A),b(B);Scan s(a,b,argv[7]);if(!a.nodes.empty()&&!b.nodes.empty())s.walk(0,0);s.report();return 0;}auto pairs=read<uint32_t>(argv[7]);assert(pairs.size()%2==0);std::ofstream out(argv[8],std::ios::binary);int depth=std::stoi(argv[9]);assert(depth<=16&&depth>=0);uint64_t calls=0,failed=0,good=0;for(size_t x=0;x<pairs.size();x+=2){auto i=pairs[x],j=pairs[x+1];auto a=endpoint(A,i),b=endpoint(B,j);if(rec(a,b,magnitude(a,b),depth,calls))good++;else{uint32_t q[2]={i,j};out.write(reinterpret_cast<char*>(q),sizeof(q));failed++;}}std::cout<<"{\"subdivCertified\":"<<good<<",\"unresolved\":"<<failed<<",\"calls\":"<<calls<<"}\n";}
