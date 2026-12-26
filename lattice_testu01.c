/* lattice_testu01.c - the lattice of the paper as a generator for TestU01 (Section VI-E).
 * On Debian and Ubuntu (package libtestu01-0-dev):
 *   gcc -O3 -march=native -ffp-contract=off -o lattice_testu01 lattice_testu01.c -ltestu01 -ltestu01probdist -ltestu01mylib -lm
 *   ./lattice_testu01 small|crush KEY f|r     KEY: 64 hexadecimal digits; f: bits in order, r: reversed
 *   ./lattice_testu01 dump KEY BYTES          writes lattice output
 * The paper used the key SHA-256("testu01 1").
 */
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <TestU01.h>
#define LL 512
#define HH 256
static double x[LL],c[LL],w[LL],P[LL],Q[LL],bp[LL]; static long it=0;
static const double M32=4294967296.0,T20=1048576.0;
static uint16_t out[LL]; static int pos=LL;
static uint32_t rotl(uint32_t a,int n){return (a<<n)|(a>>(32-n));}
#define QR(a,b,c,d) a+=b;d=rotl(d^a,16);c+=d;b=rotl(b^c,12);a+=b;d=rotl(d^a,8);c+=d;b=rotl(b^c,7);
static void chacha(const uint8_t*key,uint32_t ctr,uint8_t*o){uint32_t s[16]={1634760805u,857760878u,2036477234u,1797285236u},z[16];
 memcpy(s+4,key,32); s[12]=ctr;s[13]=s[14]=s[15]=0; memcpy(z,s,64);
 for(int r=0;r<10;r++){QR(z[0],z[4],z[8],z[12])QR(z[1],z[5],z[9],z[13])QR(z[2],z[6],z[10],z[14])QR(z[3],z[7],z[11],z[15])
 QR(z[0],z[5],z[10],z[15])QR(z[1],z[6],z[11],z[12])QR(z[2],z[7],z[8],z[13])QR(z[3],z[4],z[9],z[14])}
 for(int i=0;i<16;i++)z[i]+=s[i]; memcpy(o,z,64);}
static inline double md(double v){return v>=M32? v-M32: v;}
static void step(void){ double y[LL]; 
 for(int i=0;i<LL;i++){c[i]=md(c[i]+w[i]); y[i]=md(x[i]+c[i]);}
 for(int r=0;r<2;r++) for(int i=0;i<LL;i++){ int up=y[i]>=bp[i]; double v=up? M32-1-y[i]:y[i]; double d=up?Q[i]:P[i]; y[i]=(double)(int64_t)(v*T20/d);}
 int sh=1<<(it%8); double a[HH];
 for(int i=0;i<HH;i++) a[i]=md(y[i]+y[i+HH]);
 for(int i=0;i<HH;i++){ x[i]=a[i]; x[i+HH]=md(y[i+HH]+a[(i+sh)&(HH-1)]);}
 it++; }
static void gen(void){ step(); for(int i=0;i<LL;i++) out[i]=(uint16_t)((uint32_t)x[i]) ^ (uint16_t)((uint32_t)x[(i+LL/4)&(LL-1)]>>16); pos=0;}
static void seed(const uint8_t*key){ uint8_t b[16*LL]; for(int i=0;i<16*LL/64;i++)chacha(key,i,b+64*i); uint32_t*s=(uint32_t*)b;
 for(int i=0;i<LL;i++){x[i]=s[i];c[i]=s[LL+i];w[i]=2*(double)(s[2*LL+i]/2)+1;P[i]=262144+s[3*LL+i]%524288;Q[i]=T20-P[i];bp[i]=4096*P[i];}
 it=0;pos=LL; for(int k=0;k<64;k++)step(); }
unsigned int next32(void){ if(pos>=LL)gen(); unsigned int v=out[pos]|((unsigned)out[pos+1]<<16); pos+=2; return v;}
unsigned int rev32(void){ unsigned int v=next32(); v=__builtin_bswap32(v); v=((v&0x0f0f0f0fu)<<4)|((v>>4)&0x0f0f0f0fu); v=((v&0x33333333u)<<2)|((v>>2)&0x33333333u); v=((v&0x55555555u)<<1)|((v>>1)&0x55555555u); return v;}
int main(int argc,char**argv){ uint8_t key[32]; for(int i=0;i<32;i++){unsigned t;sscanf(argv[2]+2*i,"%2x",&t);key[i]=t;} seed(key);
 if(!strcmp(argv[1],"dump")){ size_t n=atol(argv[3])/1024; for(size_t k=0;k<n;k++){gen();fwrite(out,2,LL,stdout);} return 0;}
 swrite_Basic=FALSE; unif01_Gen*g=unif01_CreateExternGenBits(argv[3][0]=='r'?"lattice-bitreversed":"lattice",argv[3][0]=='r'?rev32:next32);
 if(!strcmp(argv[1],"small"))bbattery_SmallCrush(g); else if(!strcmp(argv[1],"crush"))bbattery_Crush(g); return 0;}
