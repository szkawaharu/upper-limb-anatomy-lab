#include <cmath>
#include <algorithm>
#include <cstdint>
// Curl of 0.5 phi(r) (a x r), with compact C2 plateau at .4r.
// Entire velocity is exactly zero outside support; all components get
// the same continuous velocity. Candidate list constructed conservatively.
static inline void vel(const double *x,const double *cent,const double *rad,const double *coef,const int32_t *ids,int m,double *u){
 u[0]=u[1]=u[2]=0;
 for(int j=0;j<m;j++){
  int k=ids[j];double dx[3]={x[0]-cent[3*k],x[1]-cent[3*k+1],x[2]-cent[3*k+2]};
  double r=sqrt(dx[0]*dx[0]+dx[1]*dx[1]+dx[2]*dx[2]),t=r/rad[k];if(t>=1)continue;
  double ph=1.,dp=0.;
  if(t>.4){double s=(t-.4)/.6,s2=s*s,s3=s2*s;ph=1.-s3*(10.-15.*s+6.*s2);dp=-30.*s2*(1.-s)*(1.-s)/.6/rad[k];}
  const double *a=coef+3*k;double g=ph+.5*dp*r, c=r>0?.5*dp/r*(dx[0]*a[0]+dx[1]*a[1]+dx[2]*a[2]):0.;
  for(int i=0;i<3;i++)u[i]+=g*a[i]-c*dx[i];
 }
}
extern "C" void integrate(const double *p,int n,const double *cent,const double *rad,const double *coef,const int32_t *start,const int32_t *ids,int steps,double amp,double *out){
 double h=amp/steps;
 for(int i=0;i<n;i++){
  double x[3]={p[3*i],p[3*i+1],p[3*i+2]},k1[3],k2[3],k3[3],k4[3],t[3];int a=start[i],m=start[i+1]-a;
  for(int s=0;s<steps;s++){
   vel(x,cent,rad,coef,ids+a,m,k1);
   for(int j=0;j<3;j++)t[j]=x[j]+h*.5*k1[j];
   vel(t,cent,rad,coef,ids+a,m,k2);
   for(int j=0;j<3;j++)t[j]=x[j]+h*.5*k2[j];
   vel(t,cent,rad,coef,ids+a,m,k3);
   for(int j=0;j<3;j++)t[j]=x[j]+h*k3[j];
   vel(t,cent,rad,coef,ids+a,m,k4);
   for(int j=0;j<3;j++)x[j]+=h*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6.;
  }
  for(int j=0;j<3;j++)out[3*i+j]=x[j];
 }
}
static inline void gridvel(const double *x,const double *cent,const double *rad,const double *coef,const double *org,double spacing,const int32_t *shape,const int32_t *starts,const int32_t *ids,double *u){
 int i=int(floor((x[0]-org[0])/spacing)),j=int(floor((x[1]-org[1])/spacing)),k=int(floor((x[2]-org[2])/spacing));
 if(i<0||j<0||k<0||i>=shape[0]||j>=shape[1]||k>=shape[2]){u[0]=u[1]=u[2]=0;return;}
 int g=(i*shape[1]+j)*shape[2]+k;vel(x,cent,rad,coef,ids+starts[g],starts[g+1]-starts[g],u);
}
extern "C" void grid_integrate(const double *p,int n,const double *cent,const double *rad,const double *coef,const double *org,double spacing,const int32_t *shape,const int32_t *starts,const int32_t *ids,int steps,double amp,double *out){
 double h=amp/steps;
 for(int i=0;i<n;i++){
  double x[3]={p[3*i],p[3*i+1],p[3*i+2]},k1[3],k2[3],k3[3],k4[3],t[3]; 
  for(int s=0;s<steps;s++){
   gridvel(x,cent,rad,coef,org,spacing,shape,starts,ids,k1);
   for(int j=0;j<3;j++)t[j]=x[j]+h*.5*k1[j];
   gridvel(t,cent,rad,coef,org,spacing,shape,starts,ids,k2);
   for(int j=0;j<3;j++)t[j]=x[j]+h*.5*k2[j];
   gridvel(t,cent,rad,coef,org,spacing,shape,starts,ids,k3);
   for(int j=0;j<3;j++)t[j]=x[j]+h*k3[j];
   gridvel(t,cent,rad,coef,org,spacing,shape,starts,ids,k4);
   for(int j=0;j<3;j++)x[j]+=h*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6.;
  }
  for(int j=0;j<3;j++)out[3*i+j]=x[j];
 }
}
