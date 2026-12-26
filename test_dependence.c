/* test_dependence.c - the seven statistics of the paper on pairs of uniform 512 x 512 images.
 * Writes, for each pair, chi-square, correlations H, V, D, NPCR, UACI and local entropy as
 * doubles. Built and evaluated by test_dependence.py.
 *   gcc -O3 -march=native -o test_dependence test_dependence.c -lm
 *   ./test_dependence seed pairs output.bin
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 512
#define NN (N*N)
static uint64_t s[4][8];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static void fill(uint64_t*o,int n){ for(int i=0;i<n;i+=8) for(int j=0;j<8;j++){            /* 8 xoshiro256++ streams */
  uint64_t r=rotl(s[0][j]+s[3][j],23)+s[0][j],t=s[1][j]<<17; s[2][j]^=s[0][j]; s[3][j]^=s[1][j]; s[1][j]^=s[2][j]; s[0][j]^=s[3][j]; s[2][j]^=t; s[3][j]=rotl(s[3][j],45); o[i+j]=r; } }
static double corr(const uint8_t*a,int dr,int dc){ int64_t sx=0,sy=0,sxx=0,syy=0,sxy=0,m=0;
  for(int c=0;c<N-dc;c++){ const uint8_t*p=a+c*N,*q=a+(c+dc)*N+dr; int x=0,y=0; int64_t xx=0,yy=0,xy=0;
    for(int r=0;r<N-dr;r++){int u=p[r],v=q[r]; x+=u;y+=v;xx+=u*u;yy+=v*v;xy+=u*v;} sx+=x;sy+=y;sxx+=xx;syy+=yy;sxy+=xy;m+=N-dr;}
  double M=m; return (M*sxy-(double)sx*sy)/sqrt((M*sxx-(double)sx*sx)*(M*syy-(double)sy*sy)); }
int main(int ac,char**av){ uint64_t z=strtoull(av[1],0,10); long T=atol(av[2]); FILE*f=fopen(av[3],"wb");
  for(int i=0;i<4;i++)for(int j=0;j<8;j++){ z+=0x9E3779B97F4A7C15ull; uint64_t y=z; y=(y^(y>>30))*0xBF58476D1CE4E5B9ull; y=(y^(y>>27))*0x94D049BB133111EBull; s[i][j]=y^(y>>31);} 
  static uint64_t A[NN/8],B[NN/8]; uint8_t*a=(uint8_t*)A,*b=(uint8_t*)B; double g[1937]; g[0]=0; for(int k=1;k<=1936;k++) g[k]=-(k/1936.0)*log2(k/1936.0);
  for(long t=0;t<T;t++){ fill(A,NN/8); fill(B,NN/8); double v[7]; int h[256]={0};
    for(int i=0;i<NN;i++)h[a[i]]++; double c2=0; for(int i=0;i<256;i++){double e=h[i]-1024.0;c2+=e*e/1024.0;} v[0]=c2;
    v[1]=corr(a,0,1); v[2]=corr(a,1,0); v[3]=corr(a,1,1);
    int ne=0; int64_t ad=0; for(int i=0;i<NN;i++){int e=a[i]-b[i]; ne+=e!=0; ad+=e<0?-e:e;} v[4]=100.0*ne/NN; v[5]=100.0*ad/255.0/NN;
    double H=0; for(int k=0;k<30;k++){int q[256]={0}; int r0=44*(k%11),c0=44*(k/11); for(int c=0;c<44;c++)for(int r=0;r<44;r++)q[a[(c0+c)*N+r0+r]]++; for(int i=0;i<256;i++)H+=g[q[i]];} v[6]=H/30;
    fwrite(v,8,7,f);} fclose(f); return 0;}
