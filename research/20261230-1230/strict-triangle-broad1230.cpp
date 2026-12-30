// Independent exact-Float32 AABB BVH + conservative projection filter.
// Any finite double direction is a legitimate separating axis. Projection
// intervals use padded arithmetic error; ambiguous pairs sent to the exact
// rational classifier. No tolerance waiver, no clinical acceptance.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using V=std::array<double,3>;
struct Box { V lo,hi; Box():lo{INFINITY,INFINITY,INFINITY},hi{-INFINITY,-INFINITY,-INFINITY}{} };
V sub(const V&a,const V&b){return{a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V cross(const V&a,const V&b){return{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(const V&a,const V&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
void expand(Box&b,const Box&c){for(int i=0;i<3;i++){b.lo[i]=std::min(b.lo[i],c.lo[i]);b.hi[i]=std::max(b.hi[i],c.hi[i]);}}
bool overlap(const Box&a,const Box&b){for(int k=0;k<3;k++)if(a.hi[k]<b.lo[k]||b.hi[k]<a.lo[k])return false;return true;}
template<class T>std::vector<T> read(const std::string&p){std::ifstream f(p,std::ios::ate|std::ios::binary);if(!f)throw std::runtime_error(p);auto n=f.tellg();if(n<0||size_t(n)%sizeof(T))throw std::runtime_error("size "+p);std::vector<T>v(size_t(n)/sizeof(T));f.seekg(0);f.read(reinterpret_cast<char*>(v.data()),n);if(!f)throw std::runtime_error("read "+p);return v;}
struct Mesh{
 std::vector<V>v;std::vector<std::array<uint32_t,3>>f;std::vector<Box>box;
 Mesh(const std::string&vp,const std::string&fp){auto a=read<float>(vp);auto g=read<uint32_t>(fp);assert(a.size()%3==0&&g.size()%3==0);v.resize(a.size()/3);f.resize(g.size()/3);box.resize(f.size());for(size_t i=0;i<v.size();i++)for(int k=0;k<3;k++){v[i][k]=a[3*i+k];assert(std::isfinite(v[i][k]));}for(size_t i=0;i<f.size();i++)for(int j=0;j<3;j++){uint32_t x=g[3*i+j];assert(x<v.size());f[i][j]=x;for(int k=0;k<3;k++){box[i].lo[k]=std::min(box[i].lo[k],v[x][k]);box[i].hi[k]=std::max(box[i].hi[k],v[x][k]);}}}
};
struct Node{Box b;uint32_t begin,end;int l=-1,r=-1;bool leaf()const{return l<0;}uint32_t size()const{return end-begin;}};
struct Tree{const Mesh&m;std::vector<uint32_t>ids;std::vector<Node>nodes;
 Tree(const Mesh&x):m(x){ids.resize(m.f.size());std::iota(ids.begin(),ids.end(),0);nodes.reserve(2*ids.size()/8+16);if(!ids.empty())build(0,ids.size());}
 int build(uint32_t b,uint32_t e){int i=nodes.size();nodes.push_back(Node{});Node a;a.begin=b;a.end=e;for(uint32_t j=b;j<e;j++)expand(a.b,m.box[ids[j]]);if(e-b>12){int k=0;for(int j=1;j<3;j++)if(a.b.hi[j]-a.b.lo[j]>a.b.hi[k]-a.b.lo[k])k=j;uint32_t c=b+(e-b)/2;std::nth_element(ids.begin()+b,ids.begin()+c,ids.begin()+e,[&](uint32_t x,uint32_t y){return m.box[x].lo[k]+m.box[x].hi[k]<m.box[y].lo[k]+m.box[y].hi[k];});a.l=build(b,c);a.r=build(c,e);}nodes[i]=a;return i;}
};
using Tri=std::array<V,3>;
bool sep_axis(const Tri&a,const Tri&b,V w){
 double s=0;for(double t:w)s=std::max(s,std::abs(t));if(!(s>0)||!std::isfinite(s))return false;for(double&t:w)t/=s;
 // Dot products on exact binary32 input represented as binary64.
 // Axis itself may be approximate: any finite direction with strictly
 // disjoint exact projections certifies separation. Padding includes all
 // mul/add/subtract roundoff and subnormal product absolute tail.
 double a0=INFINITY,a1=-INFINITY,b0=INFINITY,b1=-INFINITY,mag=0;
 for(int i=0;i<3;i++){double u=dot(a[i],w),v=dot(b[i],w);a0=std::min(a0,u);a1=std::max(a1,u);b0=std::min(b0,v);b1=std::max(b1,v);for(int k=0;k<3;k++){mag=std::max(mag,std::abs(a[i][k]));mag=std::max(mag,std::abs(b[i][k]));}}
 double er=128*std::numeric_limits<double>::epsilon()*mag*(std::abs(w[0])+std::abs(w[1])+std::abs(w[2]))+1e-300;
 return a0-b1>er||b0-a1>er;
}
bool certified_separate(const Mesh&a,uint32_t ia,const Mesh&b,uint32_t ib){
 Tri A,B;for(int i=0;i<3;i++){A[i]=a.v[a.f[ia][i]];B[i]=b.v[b.f[ib][i]];}
 V ea[3],eb[3];for(int i=0;i<3;i++){ea[i]=sub(A[(i+1)%3],A[i]);eb[i]=sub(B[(i+1)%3],B[i]);}
 V na=cross(ea[0],ea[1]),nb=cross(eb[0],eb[1]);
 if(sep_axis(A,B,na)||sep_axis(A,B,nb))return true;
 for(auto&x:ea)for(auto&y:eb)if(sep_axis(A,B,cross(x,y)))return true;
 for(auto&x:ea)if(sep_axis(A,B,cross(na,x)))return true;
 for(auto&x:eb)if(sep_axis(A,B,cross(nb,x)))return true;
 return false;
}
struct Scan {
 const Tree&a;const Tree&b;bool same;std::ofstream out;uint64_t aabb=0,shared=0,cert=0,unresolved=0,node=0;
 Scan(const Tree&x,const Tree&y,bool s,const std::string&o):a(x),b(y),same(s),out(o,std::ios::binary){assert(out);}
 void pair(uint32_t i,uint32_t j){if(!overlap(a.m.box[i],b.m.box[j]))return;if(same&&i==j)return;if(same&&i>j)std::swap(i,j);aabb++;
 if(same){for(auto x:a.m.f[i])for(auto y:b.m.f[j])if(x==y){shared++;return;}}
 if(certified_separate(a.m,i,b.m,j)){cert++;return;}
 uint32_t q[2]={i,j};out.write(reinterpret_cast<char*>(q),sizeof(q));unresolved++;
 }
 void walk(int x,int y){node++;const Node&A=a.nodes[x],&B=b.nodes[y];if(!overlap(A.b,B.b))return;
 if(same&&x==y){if(A.leaf()){for(uint32_t i=A.begin;i<A.end;i++)for(uint32_t j=i+1;j<A.end;j++)pair(a.ids[i],a.ids[j]);}else{walk(A.l,A.l);walk(A.l,A.r);walk(A.r,A.r);}return;}
 if(A.leaf()&&B.leaf()){for(uint32_t i=A.begin;i<A.end;i++)for(uint32_t j=B.begin;j<B.end;j++)pair(a.ids[i],b.ids[j]);return;}
 if(B.leaf()||(!A.leaf()&&A.size()>=B.size())){walk(A.l,y);walk(A.r,y);}else{walk(x,B.l);walk(x,B.r);}
 }
 void report(){out.flush();if(!out)throw std::runtime_error("write failed");std::cout<<"{\"aabbPairs\":"<<aabb<<",\"sharedExcluded\":"<<shared<<",\"projectionCertifiedSeparated\":"<<cert<<",\"exactCandidates\":"<<unresolved<<",\"nodeVisits\":"<<node<<"}\n";}
};
int main(int argc,char**argv){if(argc!=5&&argc!=6){std::cerr<<"usage: prog vertices faces self output OR prog vertices faces vertices2 faces2 output\n";return 2;}
 Mesh A(argv[1],argv[2]);Tree ta(A);
 if(argc==5){assert(std::string(argv[3])=="self");Scan s(ta,ta,true,argv[4]);if(!ta.nodes.empty())s.walk(0,0);s.report();}
 else{Mesh B(argv[3],argv[4]);Tree tb(B);Scan s(ta,tb,false,argv[5]);if(!ta.nodes.empty()&&!tb.nodes.empty())s.walk(0,0);s.report();}
}
