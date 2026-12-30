#include <cmath>
#include <algorithm>
#include <vector>
#include <cstdint>
#include <cstdio>
// Project one vector of node displacements onto the intersection of sparse
// scalar halfspaces via dual coordinate ascent (Hildreth/Dykstra).
// W is diagonal per node; every row has at most four vertex terms.
// Constraints with no free endpoint are filtered by caller.
extern "C" int project(double *d,const int32_t *ix,const double *coef,
 const double *normal,const double *bound,const double *invW,int nr,
 double *dual,int rounds,double tol,double *summary){
 std::vector<double> den(nr);
 for(int r=0;r<nr;++r){double ss=0;for(int j=0;j<4;j++){int i=ix[4*r+j];if(i>=0)ss+=coef[4*r+j]*coef[4*r+j]*invW[i];}den[r]=ss;}
 int k;
 for(k=0;k<rounds;k++){
  for(int r=0;r<nr;r++){
   if(den[r]<=0)continue;
   double v=0;
   const double *n=normal+3*r;
   for(int j=0;j<4;j++){int i=ix[4*r+j];if(i<0)continue;const double *p=d+3*i;v+=coef[4*r+j]*(p[0]*n[0]+p[1]*n[1]+p[2]*n[2]);}
   double nd=std::max(0.,dual[r]+(bound[r]-v)/den[r]);double delta=nd-dual[r];dual[r]=nd;
   if(delta==0)continue;
   for(int j=0;j<4;j++){int i=ix[4*r+j];if(i<0)continue;double *p=d+3*i;const double c=delta*coef[4*r+j]*invW[i];for(int a=0;a<3;a++)p[a]+=c*n[a];}
  }
  if(k%10==9||k+1==rounds){
   double maxv=0,sumv=0;int ct=0;
   for(int r=0;r<nr;r++){
    double v=0;const double *n=normal+3*r;
    for(int j=0;j<4;j++){int i=ix[4*r+j];if(i>=0){const double *p=d+3*i;v+=coef[4*r+j]*(p[0]*n[0]+p[1]*n[1]+p[2]*n[2]);}}
    double err=std::max(0.,bound[r]-v);maxv=std::max(maxv,err);sumv+=err;ct+=err>tol;
   }
   summary[0]=maxv;summary[1]=sumv;summary[2]=ct;
   if(maxv<=tol)break;
  }
 }
 return k+1;
}
