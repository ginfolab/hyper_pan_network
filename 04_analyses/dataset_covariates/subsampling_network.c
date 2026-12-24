/* Pearson correlations of all gene pairs (rows of Z are centred and scaled to unit length): histogram of |r|, and the sums over the pairs with |r| >= cut.
   gcc -O3 -march=native -ffast-math -shared -fPIC -o subsampling_network.so subsampling_network.c -lm */
#include <math.h>
static inline float dot(const float*a,const float*b,int n){float s=0;for(int k=0;k<n;k++)s+=a[k]*b[k];return s;}
void hist(const float*Z,int G,int n,int B,long long*h){
  for(int i=0;i<G;i++)for(int j=i+1;j<G;j++){float r=fabsf(dot(Z+(long)i*n,Z+(long)j*n,n));int b=(int)(r*B);if(b>B)b=B;h[b]++;}}
/* returns the total edge weight; E: weight inside each unit, S: strength of each gene (u: unit of a gene, -1 = none) */
double net(const float*Z,int G,int n,float cut,const int*u,double*E,double*S){double m=0;
  for(int i=0;i<G;i++)for(int j=i+1;j<G;j++){float r=fabsf(dot(Z+(long)i*n,Z+(long)j*n,n));if(r>=cut){m+=r;S[i]+=r;S[j]+=r;if(u[i]>=0&&u[i]==u[j])E[u[i]]+=r;}}
  return m;}
