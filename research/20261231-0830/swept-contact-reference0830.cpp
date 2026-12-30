// Swept AABB BVH + conservative projection interval certificate for linear interpolation of exact Float32 endpoints. Fixed poses only; already intersecting pairs excluded. No angle-continuity proof.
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
#include <unordered_set>
using V=std::array<double,3>;
struct Box { V lo,hi; Box():lo{INFINITY,INFINITY,INFINITY},hi{-INFINITY,-INFINITY,-INFINITY}{} };
V sub(const V&a,const V&b){return{a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V cross(const V&a,const V&b){return{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(const V&a,const V&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
void expand(Box&b,const Box&c){for(int i=0;i<3;i++){b.lo[i]=std::min(b.lo[i],c.lo[i]);b.hi[i]=std::max(b.hi[i],c.hi[i]);}}
bool overlap(const Box&a,const Box&b){for(int k=0;k<3;k++)if(a.hi[k]<b.lo[k]||b.hi[k]<a.lo[k])return false;return true;}
template<class T>std::vector<T> read(const std::string&p){std::ifstream f(p,std::ios::ate|std::ios::binary);if(!f)throw std::runtime_error(p);auto n=f.tellg();if(n<0||size_t(n)%sizeof(T))throw std::runtime_error("size "+p);std::vector<T>v(size_t(n)/sizeof(T));f.seekg(0);f.read(reinterpret_cast<char*>(v.data()),n);if(!f)throw std::runtime_error("read "+p);return v;}
struct Mesh{
 std::vector<V>v,v2;std::vector<std::array<uint32_t,3>>f;std::vector<Box>box;std::vector<bool>changed;
 Mesh(const std::string&vp,const std::string&vp2,const std::string&fp){auto a=read<float>(vp);auto b=read<float>(vp2);assert(a.size()==b.size());auto g=read<uint32_t>(fp);assert(a.size()%3==0&&g.size()%3==0);v.resize(a.size()/3);v2.resize(a.size()/3);f.resize(g.size()/3);box.resize(f.size());changed.resize(f.size());for(size_t i=0;i<v.size();i++)for(int k=0;k<3;k++){v[i][k]=a[3*i+k];v2[i][k]=b[3*i+k];assert(std::isfinite(v[i][k])&&std::isfinite(v2[i][k]));}for(size_t i=0;i<f.size();i++)for(int j=0;j<3;j++){uint32_t x=g[3*i+j];assert(x<v.size());f[i][j]=x;changed[i]=changed[i]||v[x]!=v2[x];for(int k=0;k<3;k++){box[i].lo[k]=std::min({box[i].lo[k],v[x][k],v2[x][k]});box[i].hi[k]=std::max({box[i].hi[k],v[x][k],v2[x][k]});}}}
};
struct Node{Box b;uint32_t begin,end;int l=-1,r=-1;bool leaf()const{return l<0;}uint32_t size()const{return end-begin;}};
struct Tree{const Mesh&m;std::vector<uint32_t>ids;std::vector<Node>nodes;
 Tree(const Mesh&x):m(x){ids.resize(m.f.size());std::iota(ids.begin(),ids.end(),0);nodes.reserve(2*ids.size()/8+16);if(!ids.empty())build(0,ids.size());}
 int build(uint32_t b,uint32_t e){int i=nodes.size();nodes.push_back(Node{});Node a;a.begin=b;a.end=e;for(uint32_t j=b;j<e;j++)expand(a.b,m.box[ids[j]]);if(e-b>12){int k=0;for(int j=1;j<3;j++)if(a.b.hi[j]-a.b.lo[j]>a.b.hi[k]-a.b.lo[k])k=j;uint32_t c=b+(e-b)/2;std::nth_element(ids.begin()+b,ids.begin()+c,ids.begin()+e,[&](uint32_t x,uint32_t y){return m.box[x].lo[k]+m.box[x].hi[k]<m.box[y].lo[k]+m.box[y].hi[k];});a.l=build(b,c);a.r=build(c,e);}nodes[i]=a;return i;}
};
using Tri=std::array<V,3>;

V lerp(const V&a,const V&b,double t){return{a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t};}
Tri at(const Mesh&m,uint32_t i,double t){Tri A;for(int j=0;j<3;j++)A[j]=lerp(m.v[m.f[i][j]],m.v2[m.f[i][j]],t);return A;}
std::array<double,2> gaps(const Tri&A,const Tri&B,const V&w){double a0=INFINITY,a1=-INFINITY,b0=INFINITY,b1=-INFINITY,mag=0;
 for(int j=0;j<3;j++){double x=dot(A[j],w),y=dot(B[j],w);a0=std::min(a0,x);a1=std::max(a1,x);b0=std::min(b0,y);b1=std::max(b1,y);for(int k=0;k<3;k++)mag=std::max({mag,std::abs(A[j][k]),std::abs(B[j][k])});}
 double er=256*std::numeric_limits<double>::epsilon()*std::max(1.,mag)*(std::abs(w[0])+std::abs(w[1])+std::abs(w[2]));return {a0-b1-er,b0-a1-er};}
bool axis(const Tri&A0,const Tri&B0,const Tri&A1,const Tri&B1,V w){
 double s=std::max({std::abs(w[0]),std::abs(w[1]),std::abs(w[2])});if(!(s>0)||!std::isfinite(s))return false;for(auto&v:w)v/=s;
 auto a=gaps(A0,B0,w),b=gaps(A1,B1,w);return (a[0]>0&&b[0]>0)||(a[1]>0&&b[1]>0);}
bool axes(const Tri&A,const Tri&B,const Tri&A0,const Tri&B0,const Tri&A1,const Tri&B1){
 V ea[3],eb[3];for(int i=0;i<3;i++){ea[i]=sub(A[(i+1)%3],A[i]);eb[i]=sub(B[(i+1)%3],B[i]);}
 V na=cross(ea[0],ea[1]),nb=cross(eb[0],eb[1]);auto test=[&](V w){return axis(A0,B0,A1,B1,w);};
 if(test(na)||test(nb))return true;for(auto&x:ea)for(auto&y:eb)if(test(cross(x,y)))return true;for(auto&x:ea)if(test(cross(na,x)))return true;for(auto&x:eb)if(test(cross(nb,x)))return true;return false;}
bool sweep(const Mesh&a,uint32_t i,const Mesh&b,uint32_t j,double l,double h,int depth){
 Tri A=at(a,i,l),B=at(b,j,l),C=at(a,i,h),D=at(b,j,h);double m=(l+h)*.5;
 if(axis(A,B,C,D,{1,0,0})||axis(A,B,C,D,{0,1,0})||axis(A,B,C,D,{0,0,1})||axes(A,B,A,B,C,D)||axes(C,D,A,B,C,D)||axes(at(a,i,m),at(b,j,m),A,B,C,D))return true;
 if(depth>=10)return false;return sweep(a,i,b,j,l,m,depth+1)&&sweep(a,i,b,j,m,h,depth+1);}
struct Scan {
 const Tree&a;const Tree&b;bool same;std::ofstream out;uint64_t aabb=0,shared=0,cert=0,unresolved=0,node=0,unchanged=0,existing=0;std::unordered_set<uint64_t>base;
 Scan(const Tree&x,const Tree&y,bool s,const std::string&o,const std::string&prior):a(x),b(y),same(s),out(o,std::ios::binary){assert(out);auto q=read<uint32_t>(prior);assert(q.size()%2==0);for(size_t i=0;i<q.size();i+=2)base.insert(((uint64_t)q[i]<<32)|q[i+1]);}
 void pair(uint32_t i,uint32_t j){if(!overlap(a.m.box[i],b.m.box[j]))return;if(same&&i==j)return;if(same&&i>j)std::swap(i,j);aabb++;
 if(same){for(auto x:a.m.f[i])for(auto y:b.m.f[j])if(x==y){shared++;return;}}
 if(!a.m.changed[i]&&!b.m.changed[j]){unchanged++;return;}if(base.count(((uint64_t)i<<32)|j)){existing++;return;}if(sweep(a.m,i,b.m,j,0,1,0)){cert++;return;}
 uint32_t q[2]={i,j};out.write(reinterpret_cast<char*>(q),sizeof(q));unresolved++;
 }
 void walk(int x,int y){node++;const Node&A=a.nodes[x],&B=b.nodes[y];if(!overlap(A.b,B.b))return;
 if(same&&x==y){if(A.leaf()){for(uint32_t i=A.begin;i<A.end;i++)for(uint32_t j=i+1;j<A.end;j++)pair(a.ids[i],a.ids[j]);}else{walk(A.l,A.l);walk(A.l,A.r);walk(A.r,A.r);}return;}
 if(A.leaf()&&B.leaf()){for(uint32_t i=A.begin;i<A.end;i++)for(uint32_t j=B.begin;j<B.end;j++)pair(a.ids[i],b.ids[j]);return;}
 if(B.leaf()||(!A.leaf()&&A.size()>=B.size())){walk(A.l,y);walk(A.r,y);}else{walk(x,B.l);walk(x,B.r);}
 }
 void report(){out.flush();if(!out)throw std::runtime_error("write failed");std::cout<<"{\"aabbPairs\":"<<aabb<<",\"sharedExcluded\":"<<shared<<",\"projectionCertifiedSeparated\":"<<cert<<",\"exactCandidates\":"<<unresolved<<",\"existing\":"<<existing<<",\"unchanged\":"<<unchanged<<",\"nodeVisits\":"<<node<<"}\n";}
};
int main(int argc,char**argv){
 if(argc!=7&&argc!=9){std::cerr<<"usage: prog old new faces self output prior OR prog old new faces old2 new2 faces2 output prior\n";return 2;}
 Mesh A(argv[1],argv[2],argv[3]);Tree ta(A);
 if(argc==7){assert(std::string(argv[4])=="self");Scan s(ta,ta,true,argv[5],argv[6]);if(!ta.nodes.empty())s.walk(0,0);s.report();}
 else{Mesh B(argv[4],argv[5],argv[6]);Tree tb(B);Scan s(ta,tb,false,argv[7],argv[8]);if(!ta.nodes.empty()&&!tb.nodes.empty())s.walk(0,0);s.report();}
}