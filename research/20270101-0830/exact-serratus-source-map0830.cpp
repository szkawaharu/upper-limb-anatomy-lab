// Independent exact source-barycentric map with GMP rationals. Verify
// every conforming child vertex against its claimed exact source tetra,
// map original source coords and all generated rational vertices, then
// round exact dyadic/rational result to nearest-even binary64 before
// splitting into Float32 hi/residual. No anatomical/contact claim.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <vector>
using Q=mpq_class;using P=std::array<Q,3>;
long fl(const Q&x){mpz_class q;mpz_fdiv_q(q.get_mpz_t(),x.get_num_mpz_t(),x.get_den_mpz_t());return q.get_si();}
double nearest(const Q&x){double a=x.get_d();Q A(a);if(A==x)return a;double b=std::nextafter(a,x>A?INFINITY:-INFINITY);Q B(b),da=x-A,db=B-x;if(da<0)da=-da;if(db<0)db=-db;if(da<db)return a;if(db<da)return b;uint64_t u;std::memcpy(&u,&a,sizeof u);return (u&1)?b:a;}
template<class T> std::vector<T> read(const char*path,size_t n){std::vector<T>a(n);std::ifstream f(path,std::ios::binary);assert(f);f.read(reinterpret_cast<char*>(a.data()),n*sizeof(T));assert(f.gcount()==(long)(n*sizeof(T)));char c;assert(!f.get(c));return a;}
template<class T> void wr(std::ofstream&f,const T&x){f.write(reinterpret_cast<const char*>(&x),sizeof(x));assert(f);}
int main(int argc,char**argv){
 // original.bin coords.txt childFaces.bin tet.bin field.bin
 // N0 Nnew Nfaces loX loY loZ h nX nY nZ out
 assert(argc==17);size_t N0=std::stoull(argv[6]),NN=std::stoull(argv[7]),NF=std::stoull(argv[8]);P lo{Q(argv[9]),Q(argv[10]),Q(argv[11])};Q h(argv[12]),S(111,20000);std::array<int,3>n{std::stoi(argv[13]),std::stoi(argv[14]),std::stoi(argv[15])};std::string out=argv[16];size_t N=size_t(n[0])*n[1]*n[2];
 auto x=read<double>(argv[1],N0*3);auto F=read<uint32_t>(argv[3],NF*3);auto T=read<int32_t>(argv[4],NF*4);auto field=read<double>(argv[5],N*3);
 std::vector<P>X(N0+NN),Y(N);for(size_t i=0;i<N0;i++){Q a(x[3*i]),b(x[3*i+1]),c(x[3*i+2]);X[i]={-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S};}
 std::ifstream c(argv[2]);assert(c);for(size_t i=N0;i<X.size();i++)for(int k=0;k<3;k++){std::string a;assert(bool(c>>a));X[i][k]=Q(a);}std::string rest;assert(!(c>>rest));
 for(size_t i=0;i<N;i++)for(int k=0;k<3;k++){assert(std::isfinite(field[3*i+k]));Y[i][k]=Q(field[3*i+k]);}
 // Cache dimensionless exact source lattice coords.
 std::vector<P>U(X.size());for(size_t i=0;i<X.size();i++)for(int k=0;k<3;k++)U[i][k]=(X[i][k]-lo[k])/h;
 uint64_t check=0;
 for(size_t f=0;f<NF;f++){
  std::array<int,3>c{T[4*f],T[4*f+1],T[4*f+2]},o{T[4*f+3]/9,(T[4*f+3]/3)%3,T[4*f+3]%3},p=o;std::sort(p.begin(),p.end());assert((p==std::array<int,3>{0,1,2}));for(int k=0;k<3;k++)assert(c[k]>=0&&c[k]<n[k]-1);
  for(int k=0;k<3;k++){uint32_t j=F[3*f+k];assert(j<U.size());P u;for(int a=0;a<3;a++){u[a]=U[j][a]-c[a];assert(u[a]>=0&&u[a]<=1);}assert(u[o[0]]>=u[o[1]]&&u[o[1]]>=u[o[2]]);check++;}
 }
 std::ofstream source(out+"-source-mm.bin",std::ios::binary),high(out+"-hi.bin",std::ios::binary),low(out+"-lo.bin",std::ios::binary),decoded(out+"-decoded.bin",std::ios::binary);assert(source&&high&&low&&decoded);std::array<size_t,3>stride{size_t(n[1])*n[2],size_t(n[2]),1};uint64_t bad=0;
 for(size_t i=0;i<X.size();i++){
  std::array<int,3>c{},o{0,1,2};P u;for(int k=0;k<3;k++){c[k]=std::min(n[k]-2,int(fl(U[i][k])));u[k]=U[i][k]-c[k];assert(c[k]>=0&&u[k]>=0&&u[k]<=1);}
  std::stable_sort(o.begin(),o.end(),[&](int a,int b){return u[a]>u[b];});std::array<Q,4>w{1-u[o[0]],u[o[0]]-u[o[1]],u[o[1]]-u[o[2]],u[o[2]]};std::array<size_t,4>nn;nn[0]=size_t(c[0])*stride[0]+size_t(c[1])*stride[1]+c[2];for(int k=0;k<3;k++)nn[k+1]=nn[k]+stride[o[k]];
  for(int k=0;k<3;k++){
   Q a;for(int j=0;j<4;j++)a+=w[j]*Y[nn[j]][k];a*=S;double y=nearest(a),sx=nearest(X[i][k]);float hi=y,lo=y-double(hi);double dec=double(hi)+double(lo);if(double(lo)!=dec-double(hi))bad++;
   wr(source,sx);wr(high,hi);wr(low,lo);wr(decoded,dec);
  }
 }
 std::cout<<"{\"sourceVertices\":"<<X.size()<<",\"childFaces\":"<<NF<<",\"exactChildVertexTetraChecks\":"<<check<<",\"splitEncodingMismatches\":"<<bad<<"}\n";assert(!bad);
}
