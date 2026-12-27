// Project Genome Grid's four real carrier magnitudes. No sequence-specific rules.
#include <cmath>
#include <algorithm>
#include <cstdint>
using namespace std;
using V=double __attribute__((ext_vector_type(4)));
inline double sum(V v){return (v[0]+v[1])+(v[2]+v[3]);}
extern "C" void sound(const uint8_t *x,int n,int start,const double *tap,double *out){
 int run=0;
 for(int i=0;i<n;i++){
   V a={},b={};
   if(x[i]>3)run=0;
   else {
    for(int k=0;k<=min(run,11);k++){
     int j=i-k;
     auto q=tap+((((j+start)&3)*4+x[j])*12+k)*8;
     a+=V{q[0],q[2],q[4],q[6]};b+=V{q[1],q[3],q[5],q[7]};
    }
    ++run;
   }
   V z=a*a+b*b;
   for(int c=0;c<4;c++)out[i*4+c]=sqrt(z[c]);
 }
}
extern "C" void project(const double* in,int n,int m,int maxp,float* out){
 for(int i=0;i<m;i++){
  const V* x=(const V*)(in+i*n*4);
  V s={},sq={};
  for(int j=0;j<n;j++){s+=x[j];sq+=x[j]*x[j];}
  double dc=sum(s*s)/n,den=sum(sq)-dc;
  for(int p=2;p<=maxp;p++){
   V col[129]={};
   for(int j=0;j<n;j+=p)for(int k=0;k<min(p,n-j);k++)col[k]+=x[j+k];
   V a={},b={};int rem=n%p;
   for(int j=0;j<rem;j++)a+=col[j]*col[j];
   for(int j=rem;j<p;j++)b+=col[j]*col[j];
   double e=sum(a)/(n/p+1)+sum(b)/(n/p);
   out[i*(maxp-1)+p-2]=den>1e-12?clamp((e-dc)/den,0.,1.):0.;
  }
 }
}
extern "C" void composition(const uint8_t*in,int n,int m,int maxp,float *out,float *kmer){
 for(int i=0;i<m;i++){
  auto x=in+i*n;auto k=kmer+20*i; int kx[20]={};
  for(int j=0;j<n;j++){kx[x[j]]++;if(j)kx[4+4*x[j-1]+x[j]]++;}
  for(int j=0;j<20;j++)k[j]=double(kx[j])/(j<4?n:n-1);
  for(int p=2;p<=maxp;p++){
   int eq=0;
   for(int j=p;j<n;j++)eq+=int(x[j]==x[j-p]);
   out[i*(maxp-1)+p-2]=double(eq)/(n-p);
  }
 }
}
