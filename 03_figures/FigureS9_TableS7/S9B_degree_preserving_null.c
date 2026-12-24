
// Nulls for the Figure S9B edge-type comparison.
// mode D: degree-preserving rewiring of each dataset's top-5% network (double edge swaps; the weight stays with the edge record)
// mode L: unit labels permuted among the unit genes (unit sizes kept)
// mode O: observed network and labels
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef struct{uint64_t s[4];}rng; 
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(rng*r){uint64_t*s=r->s,q=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return q;}
static void seed(rng*r,uint64_t x){for(int i=0;i<4;i++){x+=0x9E3779B97f4A7C15ULL;uint64_t z=x;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;r->s[i]=z^(z>>31);}}
static inline uint32_t below(rng*r,uint32_t n){return (uint32_t)(((nx(r)>>32)*(uint64_t)n)>>32);}
typedef struct{int n,E;int*gene;int*a,*b;float*w;}net;
static int ND,NG,NU,NEV,NP;static int*gu0,*ug,*ev,*pool;
static void rd(void*p,size_t s,size_t n,FILE*f){if(fread(p,s,n,f)!=n){fprintf(stderr,"read\n");exit(1);}}
#define BIT(A,W,i,j) ((A[(size_t)(i)*W+((j)>>6)]>>((j)&63))&1)
#define FLIP(A,W,i,j) (A[(size_t)(i)*W+((j)>>6)]^=1ULL<<((j)&63))
static void stats(net*N,int*a,int*b,int*gu,float*out,double*buf){ // out: NEV x 6 (V,K,IM,IG,CG,Acc)
  double*V=buf,*K=buf+NU,*IM=buf+2*NU,*IG=buf+3*NU,*CG=buf+4*NU,*AC=buf+5*NU;memset(buf,0,sizeof(double)*6*NU);
  int*nu=malloc(sizeof(int)*N->n);for(int i=0;i<N->n;i++){nu[i]=gu[N->gene[i]];if(nu[i]>=0)V[nu[i]]++;}
  for(int e=0;e<N->E;e++){int p=nu[a[e]],q=nu[b[e]];double w=N->w[e];if(p>=0)K[p]+=w;if(q>=0)K[q]+=w;
    if(p<0&&q<0)continue;if(p<0){AC[q]+=w;continue;}if(q<0){AC[p]+=w;continue;}
    if(p==q)IM[p]+=w;else if(ug[p]==ug[q]){IG[p]+=.5*w;IG[q]+=.5*w;}else{CG[p]+=.5*w;CG[q]+=.5*w;}}
  for(int i=0;i<NEV;i++){int u=ev[i];float*o=out+6*i;o[0]=V[u];o[1]=K[u];o[2]=IM[u];o[3]=IG[u];o[4]=CG[u];o[5]=AC[u];}free(nu);}
int main(int c,char**v){ // data mode r0 r1 swaps_per_edge out log
  FILE*f=fopen(v[1],"rb");char mode=v[2][0];int r0=atoi(v[3]),r1=atoi(v[4]);double Q=atof(v[5]);int h[5];rd(h,4,5,f);ND=h[0];NG=h[1];NU=h[2];NEV=h[3];NP=h[4];
  gu0=malloc(4*NG);rd(gu0,4,NG,f);ug=malloc(4*NU);rd(ug,4,NU,f);ev=malloc(4*NEV);rd(ev,4,NEV,f);pool=malloc(4*NP);rd(pool,4,NP,f);
  net*N=malloc(sizeof(net)*ND);int mn=0,mE=0;for(int d=0;d<ND;d++){int q[2];rd(q,4,2,f);N[d].n=q[0];N[d].E=q[1];if(q[0]>mn)mn=q[0];if(q[1]>mE)mE=q[1];
    N[d].gene=malloc(4*q[0]);rd(N[d].gene,4,q[0],f);N[d].a=malloc(4*q[1]);rd(N[d].a,4,q[1],f);N[d].b=malloc(4*q[1]);rd(N[d].b,4,q[1],f);N[d].w=malloc(4*q[1]);rd(N[d].w,4,q[1],f);}fclose(f);
  FILE*o=fopen(v[6],"wb"),*lg=fopen(v[7],"w");size_t W0=(mn+63)/64;uint64_t*A=malloc(8*W0*mn);int*a=malloc(4*mE),*b=malloc(4*mE);int*dg=malloc(4*mn);
  double*buf=malloc(sizeof(double)*6*NU);float*out=malloc(4*6*NEV);int*gu=malloc(4*NG);int*lab=malloc(4*NP);
  for(int r=r0;r<r1;r++){clock_t t0=clock();double acc=0,att=0;memcpy(gu,gu0,4*NG);rng R;
    if(mode=='L'){seed(&R,2026000000ULL+r);for(int i=0;i<NP;i++)lab[i]=gu0[pool[i]];for(int i=NP-1;i>0;i--){int j=below(&R,i+1);int t=lab[i];lab[i]=lab[j];lab[j]=t;}for(int i=0;i<NP;i++)gu[pool[i]]=lab[i];}
    for(int d=0;d<ND;d++){net*M=N+d;int E=M->E,n=M->n;int*pa=M->a,*pb=M->b;
      if(mode=='D'){seed(&R,2026ULL*1000003ULL+(uint64_t)r*1009ULL+d);memcpy(a,M->a,4*E);memcpy(b,M->b,4*E);size_t W=(n+63)/64;memset(A,0,8*W*n);
        for(int e=0;e<E;e++){FLIP(A,W,a[e],b[e]);FLIP(A,W,b[e],a[e]);}
        long T=(long)(Q*E),ok=0;for(long i=0;i<T;i++){uint32_t e=below(&R,E),g=below(&R,E);if(e==g)continue;int u=a[e],q=b[e],x=a[g],y=b[g];if(nx(&R)>>63){int z=x;x=y;y=z;}
          if(u==x||u==y||q==x||q==y||BIT(A,W,u,y)||BIT(A,W,x,q))continue;
          FLIP(A,W,u,q);FLIP(A,W,q,u);FLIP(A,W,x,y);FLIP(A,W,y,x);FLIP(A,W,u,y);FLIP(A,W,y,u);FLIP(A,W,x,q);FLIP(A,W,q,x);a[e]=u;b[e]=y;a[g]=x;b[g]=q;ok++;}
        acc+=ok;att+=T;
        if(r==r0){memset(dg,0,4*n);for(int e=0;e<E;e++){dg[M->a[e]]++;dg[M->b[e]]++;dg[a[e]]--;dg[b[e]]--;}int bad=0;for(int i=0;i<n;i++)bad+=dg[i]!=0;
          long pc=0;for(size_t i=0;i<W*n;i++)pc+=__builtin_popcountll(A[i]);int self=0;for(int e=0;e<E;e++)self+=a[e]==b[e];
          long same=0;memset(A,0,8*W*n);for(int e=0;e<E;e++){FLIP(A,W,M->a[e],M->b[e]);FLIP(A,W,M->b[e],M->a[e]);}for(int e=0;e<E;e++)same+=BIT(A,W,a[e],b[e]);
          fprintf(lg,"check ds %d n %d E %d degree_changed %d simple_edges %ld self %d accept %.3f overlap_with_original %.3f density %.3f\n",d,n,E,bad,pc/2,self,(double)ok/T,(double)same/E,2.0*E/n/(n-1.0));}
        pa=a;pb=b;}
      stats(M,pa,pb,gu,out,buf);fwrite(out,4,6*NEV,o);}
    fflush(o);fprintf(lg,"rep %d sec %.2f accept %.3f\n",r,(double)(clock()-t0)/CLOCKS_PER_SEC,att?acc/att:0);fflush(lg);}
  fclose(o);fclose(lg);return 0;}
