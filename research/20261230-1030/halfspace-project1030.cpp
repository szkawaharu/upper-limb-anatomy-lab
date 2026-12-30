#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>
using V=std::vector<double>;
static double dot(const double*a,const double*b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static bool solve(double G[3][3],double b[3],double c[3],int n){
 double A[3][4]={{0}};for(int i=0;i<n;i++){for(int j=0;j<n;j++)A[i][j]=G[i][j];A[i][n]=b[i];}
 for(int j=0;j<n;j++){int k=j;for(int i=j+1;i<n;i++)if(fabs(A[i][j])>fabs(A[k][j]))k=i;if(fabs(A[k][j])<1e-12)return false;for(int l=j;l<=n;l++)std::swap(A[k][l],A[j][l]);double x=A[j][j];for(int l=j;l<=n;l++)A[j][l]/=x;for(int i=0;i<n;i++)if(i!=j){x=A[i][j];for(int l=j;l<=n;l++)A[i][l]-=x*A[j][l];}}
 for(int i=0;i<n;i++)c[i]=A[i][n];return true;
}
static bool feasible(const double*x,const double*N,const double*b,int k,double tol=1e-9){for(int i=0;i<k;i++)if(dot(x,N+3*i)<b[i]-tol)return false;return true;}
static bool active_project(const double*d,const double*N,const double*b,int k,double*x){
 x[0]=x[1]=x[2]=0.;if(feasible(d,N,b,k)){for(int a=0;a<3;a++)x[a]=d[a];return true;}
 int ac[3],na=0;
 for(int it=0;it<80;it++){
  double p[3]={d[0]-x[0],d[1]-x[1],d[2]-x[2]},c[3]={0,0,0};
  if(na){double G[3][3],rhs[3];for(int i=0;i<na;i++){rhs[i]=dot(N+3*ac[i],p);for(int j=0;j<na;j++)G[i][j]=dot(N+3*ac[i],N+3*ac[j]);}if(!solve(G,rhs,c,na))return false;for(int i=0;i<na;i++)for(int a=0;a<3;a++)p[a]-=c[i]*N[3*ac[i]+a];}
  double pn=dot(p,p);
  if(pn<1e-18){int bad=-1;for(int i=0;i<na;i++)if(c[i]>1e-8&&(bad<0||c[i]>c[bad]))bad=i;if(bad<0)return feasible(x,N,b,k);for(int i=bad;i+1<na;i++)ac[i]=ac[i+1];na--;continue;}
  double alpha=1.;int blocker=-1;
  for(int i=0;i<k;i++){
   bool in=false;for(int j=0;j<na;j++)in|=ac[j]==i;if(in)continue;
   double np=dot(N+3*i,p);if(np>=-1e-12)continue;double slack=dot(N+3*i,x)-b[i];double t=std::max(0.,slack)/(-np);
   if(t<alpha-1e-12){alpha=t;blocker=i;}
  }
  for(int a=0;a<3;a++)x[a]+=alpha*p[a];
  if(blocker<0){if(feasible(x,N,b,k))return true;return false;}
  if(na>=3)return false;
  ac[na++]=blocker;
 }
 return false;
}
static void fallback(const double*d,const double*N,const double*b,int k,double*x){
 for(int a=0;a<3;a++)x[a]=d[a];
 V du(k,0.);
 for(int t=0;t<100;t++){
  for(int i=0;i<k;i++){double v[3];for(int a=0;a<3;a++)v[a]=x[a]+du[i]*N[3*i+a];double h=std::max(0.,b[i]-dot(v,N+3*i));for(int a=0;a<3;a++)x[a]=v[a]+h*N[3*i+a];du[i]=-h;}
  if(feasible(x,N,b,k))return;
 }
 // Feasible baseline is 0. Scale towards it if nearly dependent planes
 // obstruct a high-accuracy Euclidean projection. Never return violation.
 double scale=1.;
 for(int i=0;i<k;i++){double v=dot(x,N+3*i);if(v<b[i]-1e-10&&v<0)scale=std::min(scale,std::max(0.,b[i]/v));}
 for(int a=0;a<3;a++)x[a]*=scale;
 if(!feasible(x,N,b,k,1e-8))x[0]=x[1]=x[2]=0.;
}
extern "C" int project(const double*d,const int32_t* verts,const int32_t* offsets,int count,const double*N,const double*b,double*out){
 int fall=0;
 for(int i=0;i<count;i++){int v=verts[i],st=offsets[i],end=offsets[i+1];double *x=out+3*v;const double *a=d+3*v,*nn=N+3*st,*bb=b+st;int k=end-st;if(!active_project(a,nn,bb,k,x)){fallback(a,nn,bb,k,x);fall++;}double l=sqrt(dot(x,x));if(l>55)for(int j=0;j<3;j++)x[j]*=55/l;}
 return fall;
}
