// Exact GMP rational source-only Freudenthal polygon partition.
// Original vertices retained in order, source edge keyed by original
// endpoint identity, parent interiors keyed by original parent. Each
// parent checks oriented area and exact boundary edge partition. No
// geometry/owner reassignment; no anatomical or release claim.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
using Q=mpq_class; using P=std::array<Q,3>; using Poly=std::vector<P>; using E=std::pair<uint32_t,uint32_t>;
P add(const P&a,const P&b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
P sub(const P&a,const P&b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
P sc(const P&a,const Q&b){return {a[0]*b,a[1]*b,a[2]*b};}
P cross(const P&a,const P&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
P area(const P&a,const P&b,const P&c){return cross(sub(b,a),sub(c,a));}
bool nz(const P&a){return a[0]!=0||a[1]!=0||a[2]!=0;}
long fl(const Q&x){mpz_class q;mpz_fdiv_q(q.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());return q.get_si();}
bool between(const P&x,const P&a,const P&b){auto v=sub(b,a);int k=0;while(k<3&&v[k]==0)k++;assert(k<3);Q t=(x[k]-a[k])/v[k];return t>=0&&t<=1&&add(a,sc(v,t))==x;}
template<class Fn> Poly clip(const Poly&v,Fn fn){
 if(v.empty())return {};Poly r;P a=v.back();Q da=fn(a);
 for(auto &b:v){Q db=fn(b);if((da<0)!=(db<0))r.push_back(add(a,sc(sub(b,a),da/(da-db))));if(db>=0)r.push_back(b);a=b;da=db;}
 Poly q;for(auto &x:r)if(q.empty()||q.back()!=x)q.push_back(x);if(q.size()>1&&q.front()==q.back())q.pop_back();if(q.size()<3)return {};
 bool good=false;for(size_t i=1;i+1<q.size();i++)if(nz(area(q[0],q[i],q[i+1]))){good=true;break;}return good?q:Poly{};
}
Poly key(Poly p){bool changed=true;while(changed&&p.size()>3){changed=false;for(size_t i=0;i<p.size();i++)if(!nz(area(p[(i+p.size()-1)%p.size()],p[i],p[(i+1)%p.size()]))){p.erase(p.begin()+i);changed=true;break;}}std::sort(p.begin(),p.end());return p;}
struct Piece{Poly p;std::array<int32_t,4>tet;};
template<class T> std::vector<T> read(const char*path,size_t n){std::vector<T>a(n);std::ifstream f(path,std::ios::binary);assert(f);f.read(reinterpret_cast<char*>(a.data()),n*sizeof(T));assert(f.gcount()==(long)(n*sizeof(T)));char c;assert(!f.get(c));return a;}
template<class T> void wr(std::ofstream&f,const T&x){f.write(reinterpret_cast<const char*>(&x),sizeof(x));assert(f);}
int main(int argc,char**argv){
 // source.bin faces.bin N F originX originY originZ h nX nY nZ outputPrefix [start end]
 assert(argc==13||argc==15);size_t N=std::stoull(argv[3]),M=std::stoull(argv[4]);P lo{Q(argv[5]),Q(argv[6]),Q(argv[7])};Q h(argv[8]);std::array<int,3> n{std::stoi(argv[9]),std::stoi(argv[10]),std::stoi(argv[11])};P hi;for(int k=0;k<3;k++)hi[k]=lo[k]+h*(n[k]-1);
 auto xb=read<double>(argv[1],N*3);auto fb=read<uint32_t>(argv[2],M*3);std::vector<P>X(N);Q S(111,20000);for(size_t i=0;i<N;i++){Q a(xb[3*i]),b(xb[3*i+1]),c(xb[3*i+2]);X[i]={-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S};for(int k=0;k<3;k++)assert(X[i][k]>=lo[k]&&X[i][k]<=hi[k]);}
 std::string out=argv[12];size_t start=argc==15?std::stoull(argv[13]):0,end=argc==15?std::stoull(argv[14]):M;assert(start<end&&end<=M);
 std::map<E,Poly> edgeCache;auto edgePoints=[&](uint32_t i,uint32_t j)->const Poly&{
  assert(i<j);E k{i,j};auto z=edgeCache.find(k);if(z!=edgeCache.end())return z->second;P a=X[i],b=X[j],d=sub(b,a);std::array<Q,6>u,v;
  for(int l=0;l<3;l++){u[l]=(a[l]-lo[l])/h;v[l]=(b[l]-lo[l])/h;}u[3]=u[0]-u[1];u[4]=u[0]-u[2];u[5]=u[1]-u[2];v[3]=v[0]-v[1];v[4]=v[0]-v[2];v[5]=v[1]-v[2];std::set<Q>cuts{Q(0),Q(1)};
  for(int l=0;l<6;l++){if(u[l]==v[l])continue;Q mn=std::min(u[l],v[l]),mx=std::max(u[l],v[l]);for(long k=fl(mn)+1;k<=fl(mx);k++){Q t=(Q(k)-u[l])/(v[l]-u[l]);if(t>0&&t<1)cuts.insert(t);}}
  Poly p;for(auto&t:cuts)p.push_back(add(a,sc(d,t)));return edgeCache.emplace(k,std::move(p)).first->second;
 };
 std::map<std::tuple<uint32_t,uint32_t,P>,uint32_t> edgeIds;std::map<std::pair<uint32_t,P>,uint32_t> parentIds;std::map<E,int> edges;std::ofstream f(out+"-faces.bin",std::ios::binary),pa(out+"-parents.bin",std::ios::binary),te(out+"-tet.bin",std::ios::binary),coords(out+"-coords.txt");assert(f&&pa&&te&&coords);
 uint32_t next=N;uint64_t children=0,simple=0,cut=0,deg=0;
 auto addCoord=[&](const P&p){for(int k=0;k<3;k++)coords<<p[k].get_str()<<(k==2?'\n':'\t');assert(coords);return next++;};
 for(uint32_t id=start;id<end;id++){
  std::array<uint32_t,3> I{fb[3*id],fb[3*id+1],fb[3*id+2]};auto A=area(X[I[0]],X[I[1]],X[I[2]]);assert(nz(A));std::array<int,3>cl{},ord{};bool isSimple=true;
  for(int j=0;j<3;j++){std::array<int,3>c{},o{0,1,2};P u;for(int k=0;k<3;k++){Q a=(X[I[j]][k]-lo[k])/h;c[k]=fl(a);u[k]=a-c[k];if(u[k]==0||c[k]<0||c[k]>=n[k]-1)isSimple=false;}
   std::sort(o.begin(),o.end(),[&](int a,int b){return u[a]>u[b];});if(u[o[0]]==u[o[1]]||u[o[1]]==u[o[2]])isSimple=false;if(j==0){cl=c;ord=o;}else if(c!=cl||o!=ord)isSimple=false;}
  auto emit=[&](std::array<uint32_t,3> v,std::array<int32_t,4> tt){wr(f,v);wr(pa,id);wr(te,tt);for(int k=0;k<3;k++){auto a=v[k],b=v[(k+1)%3];edges[std::minmax(a,b)]++;}children++;};
  if(isSimple){simple++;emit(I,{cl[0],cl[1],cl[2],ord[0]*9+ord[1]*3+ord[2]});continue;}
  cut++;Poly poly;std::array<Poly,3> ep;
  for(int j=0;j<3;j++){uint32_t i=I[j],k=I[(j+1)%3];ep[j]=edgePoints(std::min(i,k),std::max(i,k));if(i>k)std::reverse(ep[j].begin(),ep[j].end());assert(ep[j].front()==X[i]&&ep[j].back()==X[k]);poly.insert(poly.end(),ep[j].begin(),ep[j].end()-1);}
  std::array<int,3>low{},high{};for(int k=0;k<3;k++){Q mn=poly[0][k],mx=mn;for(auto&p:poly){mn=std::min(mn,p[k]);mx=std::max(mx,p[k]);}low[k]=std::clamp(int(fl((mn-lo[k])/h)),0,n[k]-2);high[k]=std::clamp(int(fl((mx-lo[k])/h)),0,n[k]-2);}
  std::vector<Piece> pieces;std::map<Poly,Poly>seen;
  for(int x=low[0];x<=high[0];x++)for(int y=low[1];y<=high[1];y++)for(int z=low[2];z<=high[2];z++){
   std::array<int,3>c{x,y,z};P b;for(int k=0;k<3;k++)b[k]=lo[k]+h*c[k];Poly q=poly;
   for(int k=0;k<3&&!q.empty();k++){q=clip(q,[&](const P&p)->Q{return p[k]-b[k];});q=clip(q,[&](const P&p)->Q{return b[k]+h-p[k];});}if(q.empty())continue;
   std::array<int,3>o{0,1,2};do{int a=o[0],d=o[1],e=o[2];Poly p=clip(q,[&](const P&v)->Q{return v[a]-b[a]-v[d]+b[d];});p=clip(p,[&](const P&v)->Q{return v[d]-b[d]-v[e]+b[e];});if(p.empty())continue;Poly k=key(p);auto j=seen.find(k);
    if(j!=seen.end()){assert(std::set<P>(p.begin(),p.end())==std::set<P>(j->second.begin(),j->second.end()));continue;}seen.emplace(k,p);pieces.push_back({p,{x,y,z,a*9+d*3+e}});
   }while(std::next_permutation(o.begin(),o.end()));
  }assert(!pieces.empty());std::set<P> points(poly.begin(),poly.end());for(auto&q:pieces)for(auto&v:q.p)points.insert(v);
  auto getId=[&](const P&p)->uint32_t{for(int j=0;j<3;j++)if(p==X[I[j]])return I[j];for(int j=0;j<3;j++){uint32_t a=I[j],b=I[(j+1)%3];if(between(p,X[a],X[b])){auto k=std::make_tuple(std::min(a,b),std::max(a,b),p);auto f=edgeIds.find(k);if(f!=edgeIds.end())return f->second;uint32_t x=addCoord(p);edgeIds.emplace(k,x);return x;}}auto k=std::make_pair(id,p);auto f=parentIds.find(k);if(f!=parentIds.end())return f->second;uint32_t x=addCoord(p);parentIds.emplace(k,x);return x;};
  P total{};std::map<E,int>local;std::set<E>expected;for(auto&p:ep)for(size_t j=0;j+1<p.size();j++)expected.insert(std::minmax(getId(p[j]),getId(p[j+1])));
  for(auto&piece:pieces){auto&p=piece.p;Poly q;
   for(size_t j=0;j<p.size();j++){auto&a=p[j],&b=p[(j+1)%p.size()];P v=sub(b,a);int axis=0;while(axis<3&&v[axis]==0)axis++;assert(axis<3);Poly l;for(auto&x:points)if(between(x,a,b))l.push_back(x);std::sort(l.begin(),l.end(),[&](const P&x,const P&y){return v[axis]>0?x[axis]<y[axis]:x[axis]>y[axis];});assert(l.front()==a&&l.back()==b);q.insert(q.end(),l.begin(),l.end()-1);}
   auto emitLocal=[&](const P&a,const P&b,const P&c){auto v=area(a,b,c);assert(nz(v));total=add(total,v);std::array<uint32_t,3>ids{getId(a),getId(b),getId(c)};for(int j=0;j<3;j++)local[std::minmax(ids[j],ids[(j+1)%3])]++;emit(ids,piece.tet);};
   if(q.size()==3)emitLocal(q[0],q[1],q[2]);else{P mid{};for(auto&p:q)mid=add(mid,p);mid=sc(mid,Q(1,static_cast<unsigned long>(q.size())));for(size_t j=0;j<q.size();j++)emitLocal(mid,q[j],q[(j+1)%q.size()]);}
  }assert(total==A);
  for(auto&x:local)assert(x.second==(expected.count(x.first)?1:2));for(auto&e:expected)assert(local[e]==1);
  if((id-start+1)%10000==0)std::cerr<<"parents "<<id-start+1<<" children "<<children<<"\n";
 }
 if(start==0&&end==M)for(auto&x:edges)assert(x.second==2);
 std::cout<<"{\"begin\":"<<start<<",\"end\":"<<end<<",\"sourceParents\":"<<M<<",\"simple\":"<<simple<<",\"cutParents\":"<<cut<<",\"children\":"<<children<<",\"newVertices\":"<<(next-N)<<",\"sourceEdgeVertices\":"<<edgeIds.size()<<",\"newInteriorVertices\":"<<parentIds.size()<<",\"exactParentAreaAndEdgeSchedule\":true,\"closedIncidence2\":"<<(start==0&&end==M?"true":"false")<<"}\n";
}
