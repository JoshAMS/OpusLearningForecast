/* Opus Core: a global weather model. Hydrostatic primitive equations on sigma levels, spectral in the horizontal
   (triangular truncation), semi-implicit leapfrog in time, with simple physics for rain, convection, surface exchange,
   mixing, radiation and the daily cycle. Usage: core in.bin out_prefix start_epoch_hours hours out_every [dtmin]
   Built for speed: transforms in single precision, Legendre sums as blocked matrix products over all fields and layers at once
   with the north-south symmetry, 32 real fields per Fourier transform, one row of latitude at a time in the cache.
   Resolution: -DNT=170 -DNLON=512 -DNLAT=256 -DL=24 (NLON of 2s, 3s and 5s; NLAT a multiple of 16; L 15 or 24; gcc -O3 -march=native -mprefer-vector-width=512 -ffast-math -fopenmp). Env: IAU, IAUH, OFF, and tuning numbers read in physset() and main() */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#ifndef NT
#define NT 85
#define NLON 256
#define NLAT 128
#endif
#ifndef L
#define L 15
#endif
#define NM (NT+1)
#define NS ((NT+1)*(NT+2)/2)
#define G2 (NLAT*NLON)
#define JH (NLAT/2)
#define LL ((L+1)/2*2) /* layers rounded up to an even number: two layers of the same quantity share one complex transform, so that rounding never leaks from big quantities into small ones */
#define UP(n,k) (((n)+(k)-1)/(k)*(k))
typedef float v16 __attribute__((vector_size(64)));
static const double A=6.371e6,OM=7.292e-5,R=287.04,CP=1004.6,GR=9.80665,LV=2.5e6,RV=461.5,T0=350.;
#define KAP (R/CP)
static double SH[L+1]=
#if L==15
{0,.02,.06,.11,.17,.24,.32,.41,.51,.61,.71,.80,.87,.93,.975,1};
#elif L==24
{0,.012,.035,.065,.10,.135,.17,.205,.24,.28,.325,.375,.43,.49,.55,.61,.67,.73,.79,.845,.89,.93,.962,.985,1};
#elif L==40
{0,0.004,0.01,0.018,0.028,0.04,0.054,0.07,0.088,0.108,0.13,0.154,0.18,0.208,0.238,0.27,0.304,0.34,0.378,0.418,0.46,0.503,0.547,0.591,0.635,0.678,0.719,0.758,0.795,0.829,0.86,0.888,0.913,0.933,0.949,0.962,0.973,0.9815,0.9885,0.9945,1};
#endif
static double SF[L],DS[L],AL[L],LR[L];
static double mu[NLAT],wt[NLAT],c2[NLAT],cs[NLAT];static int ix0[NM+1];/* index of (m,n=m) */
#define ID(m,n) (ix0[m]+(n)-(m))
static void*al(size_t n){void*p;if(posix_memalign(&p,64,n+64))exit(9);memset(p,0,n+64);return p;}
/* ---- Fourier transform of 16 complex rows at once (Stockham, radix 4 2 3 5), forward; swap re and im for the inverse ---- */
static int nst,rad[20];static float*TWR[20],*TWI[20];
static void fftset(void){int n=NLON;while(n>1){int p=n%4==0?4:n%2==0?2:n%3==0?3:5;int m=n/p;TWR[nst]=al(4*m*p);TWI[nst]=al(4*m*p);for(int k=0;k<m;k++)for(int r=0;r<p;r++){TWR[nst][k*p+r]=cos(2*M_PI*k*r/n);TWI[nst][k*p+r]=-sin(2*M_PI*k*r/n);}rad[nst++]=p;n=m;}}
static void fft(v16*restrict*xr,v16*restrict*xi,v16*restrict*yr,v16*restrict*yi){int n=NLON,s=1;v16*ar=*xr,*ai=*xi,*br=*yr,*bi=*yi;
  for(int t=0;t<nst;t++){int p=rad[t],m=n/p;for(int k=0;k<m;k++){const float*wr=TWR[t]+k*p,*wi=TWI[t]+k*p;const v16*restrict a=ar+s*k,*restrict b=ai+s*k;v16*restrict c=br+s*p*k,*restrict d=bi+s*p*k;int q=s*m;
#define W(r,x,y) {c[j+s*r]=(x)*wr[r]-(y)*wi[r];d[j+s*r]=(x)*wi[r]+(y)*wr[r];}
    if(p==4)for(int j=0;j<s;j++){v16 r0=a[j]+a[j+2*q],i0=b[j]+b[j+2*q],r1=a[j]-a[j+2*q],i1=b[j]-b[j+2*q],r2=a[j+q]+a[j+3*q],i2=b[j+q]+b[j+3*q],r3=a[j+q]-a[j+3*q],i3=b[j+q]-b[j+3*q];c[j]=r0+r2;d[j]=i0+i2;W(1,r1+i3,i1-r3)W(2,r0-r2,i0-i2)W(3,r1-i3,i1+r3)}
    else if(p==2)for(int j=0;j<s;j++){v16 r1=a[j]-a[j+q],i1=b[j]-b[j+q];c[j]=a[j]+a[j+q];d[j]=b[j]+b[j+q];W(1,r1,i1)}
    else if(p==3)for(int j=0;j<s;j++){v16 rs=a[j+q]+a[j+2*q],is=b[j+q]+b[j+2*q],rd=(a[j+q]-a[j+2*q])*.866025403784f,id=(b[j+q]-b[j+2*q])*.866025403784f,rm=a[j]-rs*.5f,im=b[j]-is*.5f;c[j]=a[j]+rs;d[j]=b[j]+is;W(1,rm+id,im-rd)W(2,rm-id,im+rd)}
    else for(int j=0;j<s;j++){v16 r1=a[j+q]+a[j+4*q],i1=b[j+q]+b[j+4*q],r4=a[j+q]-a[j+4*q],i4=b[j+q]-b[j+4*q],r2=a[j+2*q]+a[j+3*q],i2=b[j+2*q]+b[j+3*q],r3=a[j+2*q]-a[j+3*q],i3=b[j+2*q]-b[j+3*q];
      const float C1=.309016994375f,C2=-.809016994375f,S1=.951056516295f,S2=.587785252292f;v16 pr=a[j]+r1*C1+r2*C2,pi=b[j]+i1*C1+i2*C2,qr=r4*S1+r3*S2,qi=i4*S1+i3*S2,sr=a[j]+r1*C2+r2*C1,si=b[j]+i1*C2+i2*C1,tr=r4*S2-r3*S1,ti=i4*S2-i3*S1;
      c[j]=a[j]+r1+r2;d[j]=b[j]+i1+i2;W(1,pr+qi,pi-qr)W(4,pr-qi,pi+qr)W(2,sr+ti,si-tr)W(3,sr-ti,si+tr)}}
    v16*z=ar;ar=br;br=z;z=ai;ai=bi;bi=z;n=m;s*=p;}
  *xr=ar;*xi=ai;*yr=br;*yi=bi;}
typedef int i16 __attribute__((vector_size(64)));
static inline void tr16(v16*restrict r){ /* 16x16 transpose */
  const i16 l1={0,16,2,18,4,20,6,22,8,24,10,26,12,28,14,30},h1={1,17,3,19,5,21,7,23,9,25,11,27,13,29,15,31},l2={0,1,16,17,4,5,20,21,8,9,24,25,12,13,28,29},h2={2,3,18,19,6,7,22,23,10,11,26,27,14,15,30,31},l3={0,1,2,3,16,17,18,19,8,9,10,11,24,25,26,27},h3={4,5,6,7,20,21,22,23,12,13,14,15,28,29,30,31},l4={0,1,2,3,4,5,6,7,16,17,18,19,20,21,22,23},h4={8,9,10,11,12,13,14,15,24,25,26,27,28,29,30,31};
#define ST(d,l,h) for(int i=0;i<16;i++)if(!(i&d)){v16 a=r[i],b=r[i+d];r[i]=__builtin_shuffle(a,b,l);r[i+d]=__builtin_shuffle(a,b,h);}
  ST(1,l1,h1)ST(2,l2,h2)ST(4,l3,h3)ST(8,l4,h4)}
static const i16 ev={0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30},od={1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,31},lo={0,16,1,17,2,18,3,19,4,20,5,21,6,22,7,23},hi={8,24,9,25,10,26,11,27,12,28,13,29,14,30,15,31};
#define EVEN(a,b) __builtin_shuffle(a,b,ev)
#define ODD(a,b) __builtin_shuffle(a,b,od)
#define LOW(a,b) __builtin_shuffle(a,b,lo)
#define HIGH(a,b) __builtin_shuffle(a,b,hi)
/* Fourier rows [m][re FP | im FP] <-> grid rows [field][lon], FP a multiple of 32 */
static void rowinv(const float*restrict f,int FP,float*restrict g,int nf){static __thread v16*w[4];if(!w[0])for(int i=0;i<4;i++)w[i]=al(64*NLON);
  for(int b=0;b<nf;b+=32){v16*re=w[0],*im=w[1];memset(re,0,64*NLON);memset(im,0,64*NLON);
    for(int m=0;m<=NT;m++){const v16*p=(const v16*)(f+(size_t)m*2*FP+b),*q=(const v16*)(f+(size_t)m*2*FP+FP+b);v16 Ar=EVEN(p[0],p[1]),Br=ODD(p[0],p[1]),Ai=EVEN(q[0],q[1]),Bi=ODD(q[0],q[1]);if(m){re[NLON-m]=Ar+Bi;im[NLON-m]=Br-Ai;re[m]=Ar-Bi;im[m]=Ai+Br;}else{re[0]=Ar;im[0]=Br;}}
    fft(&w[1],&w[0],&w[3],&w[2]);re=w[0];im=w[1];
    for(int i=0;i<NLON;i+=16){tr16(re+i);tr16(im+i);for(int v=0;v<16;v++){*(v16*)(g+(size_t)(b+2*v)*NLON+i)=re[i+v];*(v16*)(g+(size_t)(b+2*v+1)*NLON+i)=im[i+v];}}}}
static void rowfwd(const float*restrict g,float*restrict f,int FP,int nf){static __thread v16*w[4];if(!w[0])for(int i=0;i<4;i++)w[i]=al(64*NLON);
  for(int b=0;b<nf;b+=32){v16*re=w[0],*im=w[1];for(int i=0;i<NLON;i+=16){for(int v=0;v<16;v++){re[i+v]=*(const v16*)(g+(size_t)(b+2*v)*NLON+i);im[i+v]=*(const v16*)(g+(size_t)(b+2*v+1)*NLON+i);}tr16(re+i);tr16(im+i);}
    fft(&w[0],&w[1],&w[2],&w[3]);re=w[0];im=w[1];
    for(int m=0;m<=NT;m++){int c=(NLON-m)%NLON;v16*p=(v16*)(f+(size_t)m*2*FP+b),*q=(v16*)(f+(size_t)m*2*FP+FP+b);v16 Ar=(re[m]+re[c])*.5f,Ai=(im[m]-im[c])*.5f,Br=(im[m]+im[c])*.5f,Bi=(re[c]-re[m])*.5f;p[0]=LOW(Ar,Br);p[1]=HIGH(Ar,Br);q[0]=LOW(Ai,Bi);q[1]=HIGH(Ai,Bi);}}}
/* ---- Legendre functions, packed for the matrix products: groups of 8 rows (latitudes or wavenumbers) ---- */
static float*PI_[NM][2],*PF_[NM][2];static int J0[NM];static double EP[NM][NT+4];/* EP: recurrence factors e(m,n) */
static void setup(void){int k=0;fftset();for(int m=0;m<=NT;m++){ix0[m]=k;k+=NT+1-m;}ix0[NM]=k;
  for(int j=0;j<NLAT;j++){double x=cos(M_PI*(j+.75)/(NLAT+.5)),pp=1;for(int it=0;it<50;it++){double p0=1,p1=x;for(int n=2;n<=NLAT;n++){double p2=((2*n-1)*x*p1-(n-1)*p0)/n;p0=p1;p1=p2;}pp=NLAT*(x*p1-p0)/(x*x-1);double dx=p1/pp;x-=dx;if(fabs(dx)<1e-15)break;}
    mu[j]=x;wt[j]=2/((1-x*x)*pp*pp);c2[j]=1-x*x;cs[j]=sqrt(c2[j]);}
  for(int m=0;m<=NT;m++)for(int n=m;n<=NT+2;n++)EP[m][n]=n>m?sqrt((n*n-(double)m*m)/(4.*n*n-1)):0;
  for(int k=0;k<L;k++){DS[k]=SH[k+1]-SH[k];SF[k]=(SH[k]+SH[k+1])/2;LR[k]=k?log(SH[k+1]/SH[k]):0;AL[k]=k?1-SH[k]/DS[k]*LR[k]:log(2.);}}
static void legendre(void){double*q=al(8*(size_t)JH*(NT+3)),*pm=al(8*JH);for(int j=0;j<JH;j++)pm[j]=sqrt(.5);/* normalised so that sum w P^2 = 1 */
  for(int m=0;m<=NT;m++){int N=NT+2-m;J0[m]=JH;for(int j=0;j<JH;j++){double*p=q+(size_t)j*(NT+3);if(m)pm[j]*=cs[j]*sqrt((2*m+1.)/(2*m));double mx=0;for(int i=0;i<N;i++){int n=m+i;p[i]=i==0?pm[j]:(mu[j]*p[i-1]-(i>1?EP[m][n-1]*p[i-2]:0))/EP[m][n];mx=fmax(mx,fabs(p[i]));}if(mx>1e-9&&j<J0[m])J0[m]=j;}
    J0[m]=J0[m]/8*8;int j0=J0[m];for(int r=0;r<2;r++){int nn=(N+1-r)/2;float*a=PI_[m][r]=al(4*(size_t)nn*(JH-j0)),*b=PF_[m][r]=al(4*(size_t)UP(nn,8)*(JH-j0));
      for(int j=j0;j<JH;j++)for(int i=0;i<nn;i++){double x=q[(size_t)j*(NT+3)+2*i+r];int g=(j-j0)/8;a[(g*nn+i)*8+(j&7)]=x;b[((i/8)*(JH-j0)+(j-j0))*8+(i&7)]=x*wt[j]/NLON;}}}
  free(q);free(pm);}
static inline __attribute__((always_inline)) void kern(int n,const float*restrict p,const v16*restrict s,v16*restrict c){v16 a[16];for(int r=0;r<16;r++)a[r]=(v16){0};
  for(int i=0;i<n;i++,p+=8,s+=2){
#pragma GCC unroll 8
    for(int r=0;r<8;r++){v16 b=p[r]-(v16){0};a[2*r]+=b*s[0];a[2*r+1]+=b*s[1];}}
#pragma GCC unroll 16
  for(int r=0;r<16;r++)c[r]=a[r];}
/* one wavenumber m: coefficients S[n-m][2*FP] (n to NT+1) -> Fourier rows F[lat][m][2*FP] */
static void leginv(int m,const float*restrict S,int FP,float*restrict F){static __thread v16*pk;if(!pk)pk=al(4*32*(NT+4));int N=NT+2-m,j0=J0[m];size_t rw=(size_t)NM*2*FP;
  for(int j=0;j<j0;j++){memset(F+j*rw+(size_t)m*2*FP,0,8*FP);memset(F+(NLAT-1-j)*rw+(size_t)m*2*FP,0,8*FP);}
  for(int c=0;c<2*FP;c+=32){int ne=(N+1)/2,no=N/2;v16*pe=pk,*po=pk+2*ne;for(int i=0;i<N;i++){const v16*s=(const v16*)(S+(size_t)i*2*FP+c);v16*d=(i&1?po:pe)+(i/2)*2;d[0]=s[0];d[1]=s[1];}
    for(int j=j0;j<JH;j+=8){v16 e[16],o[16];kern(ne,PI_[m][0]+(size_t)(j-j0)*ne,pe,e);kern(no,PI_[m][1]+(size_t)(j-j0)*no,po,o);for(int r=0;r<8;r++){v16*n=(v16*)(F+(j+r)*rw+(size_t)m*2*FP+c),*s=(v16*)(F+(NLAT-1-j-r)*rw+(size_t)m*2*FP+c);n[0]=e[2*r]+o[2*r];n[1]=e[2*r+1]+o[2*r+1];s[0]=e[2*r]-o[2*r];s[1]=e[2*r+1]-o[2*r+1];}}}}
static void legfwd(int m,const float*restrict F,int FP,float*restrict S){static __thread v16*pk;if(!pk)pk=al(4*32*2*JH);int N=NT+2-m,j0=J0[m];size_t rw=(size_t)NM*2*FP;
  for(int c=0;c<2*FP;c+=32){v16*pe=pk,*po=pk+2*JH;for(int j=j0;j<JH;j++){const v16*n=(const v16*)(F+j*rw+(size_t)m*2*FP+c),*s=(const v16*)(F+(NLAT-1-j)*rw+(size_t)m*2*FP+c);int i=2*(j-j0);pe[i]=n[0]+s[0];pe[i+1]=n[1]+s[1];po[i]=n[0]-s[0];po[i+1]=n[1]-s[1];}
    for(int r=0;r<2;r++){int nn=(N+1-r)/2;for(int i=0;i<nn;i+=8){v16 e[16];kern(JH-j0,PF_[m][r]+(size_t)i*(JH-j0),r?po:pe,e);for(int q=0;q<8&&i+q<nn;q++){v16*d=(v16*)(S+(size_t)(2*(i+q)+r)*2*FP+c);d[0]=e[2*q];d[1]=e[2*q+1];}}}}}
/* ---- state: for every (m,n) the real and imaginary parts of vorticity, divergence, temperature, humidity on all layers, then log surface pressure ---- */
#define NV (4*L+1)
typedef double St[NS][2][NV];
#define Z_ 0
#define D_ L
#define T_ (2*L)
#define Q_ (3*L)
#define P_ (4*L)
static St *X0,*X1,*X2;/* t-dt, t, t+dt */
static float PHs[G2],SST[G2],LAND[G2],ICE[G2],TDEEP[G2],TS[G2],ALB[G2],(*TCL)[L][NLON],ZOROG[G2];
static double phs[NS][2];
static double GM[L][L],TAU[L][L],*INV;static double dt,K8,DK4;
static void semi(void){for(int k=0;k<L;k++)for(int j=0;j<L;j++){GM[k][j]=j<k?0:j==k?R*AL[k]:R*LR[j];TAU[k][j]=j<k?KAP*T0*LR[k]*DS[j]/DS[k]:j==k?KAP*T0*AL[k]:0;}
  if(!INV)INV=al(sizeof(double)*(NT+1)*L*L);
#pragma omp parallel for schedule(static)
  for(int n=0;n<=NT;n++){double a[L][2*L];double c=n*(n+1.)/A/A;for(int i=0;i<L;i++)for(int j=0;j<L;j++){double s=0;for(int q=0;q<L;q++)s+=GM[i][q]*TAU[q][j];a[i][j]=(i==j)+dt*dt*c*(s+R*T0*DS[j]);a[i][j+L]=i==j;}
    for(int i=0;i<L;i++){int pv=i;for(int r=i+1;r<L;r++)if(fabs(a[r][i])>fabs(a[pv][i]))pv=r;if(pv!=i)for(int j=0;j<2*L;j++){double t=a[i][j];a[i][j]=a[pv][j];a[pv][j]=t;}double d=a[i][i];for(int j=0;j<2*L;j++)a[i][j]/=d;for(int r=0;r<L;r++)if(r!=i){double f=a[r][i];if(f)for(int j=0;j<2*L;j++)a[r][j]-=f*a[i][j];}}
    for(int i=0;i<L;i++)for(int j=0;j<L;j++)INV[(n*L+j)*L+i]=a[i][j+L];}} /* stored by columns */
static float RAIN[G2],T2[G2],Q2[G2],U10[G2],V10[G2],RACC[G2];
static double hourUTC,doy;static int physOn=1;
static double EV(const char*n,double d){return getenv(n)?atof(getenv(n)):d;}
/* physics of NC columns side by side; everything is written so that the compiler can work on 16 columns at a time */
#define NC 64
#define EACHC _Pragma("omp simd") for(int c=0;c<NC;c++)
#define MAXF(a,b) ((a)>(b)?(a):(b))
#define MINF(a,b) ((a)<(b)?(a):(b))
#define qsf(T,p) ({float T_1=(T),p_1=(p),t_1=T_1-273.15f,x_1=T_1>=258.f?17.67f*t_1/(t_1+243.5f):22.46f*t_1/(t_1+272.6f),e_1=611.2f*expf(x_1);e_1=MINF(e_1,.4f*p_1);.622f*e_1/(p_1-.378f*e_1);})
static double QRAD=1.62,GSN=.5556,CSN=5e4;
static float RHC,EVR,RHB,CLA,SWC,SWA,EA0,CHS,CHK,ASN,ICK,LEA,CHI,ENT,SHC,CMT,Z0X,SHH,ORG; /* pieces that the search for causes (why.py) may change */
static double CHL,Z0L,Z0S,BETL,CGL,CLIM,LTAIL,RIC,LAM,KBG,CGR,T2L,TID1,TID2,GWD,BLK,TRF;
#define cbrtx(x) powf((x)+1e-12f,.33333333f)
#define pk1(p) expf(kap*logf((p)*1e-5f)) /* Exner function at the ground */
static float CEX[L],SDZ[G2];
static int KR,KC,KB,KM;/* first layers of: rain, cloud, the search for the parcel, mixing */
static float LSF[L],PIK[L],LG[L],GDRY[L],TRX[L],CLD[L];/* log sigma, sigma^kappa, log(sigma ratio to the layer below) ... */
/* drag of mountains too small for the grid: blocked air low down, and waves that break where the wind is weak or the air thin (after Palmer 1986, Lott and Miller 1997) */
static float BLF[G2];/* ice sheets are smooth */static float GLM=150,BLC=0,SDS=2,HNC=.5;
static void gwave(const float*restrict p0,float(*restrict z)[NC],float(*restrict T)[NC],float(*restrict u)[NC],float(*restrict v)[NC],const float*restrict sd,const float*restrict fl_,float tst){
  float us[NC],ub[NC],vb[NC],nb[NC],tau[NC],w[NC],rb[NC];const float g_=GR,r_=R,cp=CP,gw=GWD*1e-5,blk=BLK;EACHC{ub[c]=vb[c]=nb[c]=w[c]=rb[c]=0;}
  for(int k=L-1;k>L-9&&k>1;k--){float ds=DS[k];EACHC{float hh=2*MINF(sd[c],600.f)+50,a=z[k][c]<hh||k==L-1?ds:0,n2=g_/T[k][c]*((T[k-1][c]-T[k][c])/(z[k-1][c]-z[k][c])+g_/cp);ub[c]+=a*u[k][c];vb[c]+=a*v[k][c];nb[c]+=a*MAXF(n2,1e-5f);w[c]+=a;}}
  EACHC{ub[c]/=w[c];vb[c]/=w[c];nb[c]=sqrtf(nb[c]/w[c]);us[c]=sqrtf(ub[c]*ub[c]+vb[c]*vb[c])+.1f;float rho=.95f*p0[c]/(r_*T[L-1][c]),h=MINF(MINF(sd[c],500.f),us[c]/nb[c]*.7f);rb[c]=nb[c]*sd[c]/us[c];tau[c]=sd[c]>30?gw*rho*nb[c]*us[c]*h*h:0;ub[c]/=us[c];vb[c]/=us[c];}
  /* air that cannot climb the mountains inside a cell flows around them (Lott and Miller 1997): below zb, where the air is too stable and too slow to rise over the crests, they stand in the way */
  float zbl[NC],bcf[NC];{const float sds=SDS,hnc=HNC,blc=BLC*1e-4f*tst;float s_[NC];EACHC{s_[c]=0;zbl[c]=0;bcf[c]=sd[c]>10?blc*fl_[c]:0;}
    if(BLC>0)for(int k=2;k<L;k++)if(SF[k]>.3)EACHC{float mu_=sds*sd[c],zt=3*mu_,z1=k<L-1?.5f*(z[k][c]+z[k+1][c]):0,z2=MINF(.5f*(z[k][c]+z[k-1][c]),zt),dz=MAXF(z2-z1,0.f),n2=g_/T[k][c]*((T[k-1][c]-T[k][c])/(z[k-1][c]-z[k][c])+g_/cp),w_=sqrtf(u[k][c]*u[k][c]+v[k][c]*v[k][c])+.5f,nu=sqrtf(MAXF(n2,1e-6f))/w_,a=s_[c]+nu*dz;int hit=zbl[c]<=0&&a>=hnc;zbl[c]=hit?z2-(hnc-s_[c])/nu:zbl[c];s_[c]=a;}}
  for(int k=L-1;k>=1;k--){float ds=DS[k],sf=SF[k];EACHC{float up=u[k][c]*ub[c]+v[k][c]*vb[c],rho=sf*p0[c]/(r_*T[k][c]),n2=g_/T[k][c]*((T[k-1][c]-T[k][c])/(z[k-1][c]-z[k][c])+g_/cp),n=sqrtf(MAXF(n2,1e-5f)),sat=up>0?gw*rho*up*up*up/n*.5f:0,lim=z[k][c]<2*sd[c]+300?tau[c]:sat,tn=MINF(tau[c],lim),m=ds*p0[c]/g_,du=(tau[c]-tn)*tst/m;du=MINF(du,MAXF(.5f*up,0.f));du=MINF(du,GLM*tst/86400*(sf>.25f?1.f:sf*4));tau[c]-=du*m/tst;
      /* blocked flow below the crests: stronger drag the more stable the air and the weaker the wind */
      float zb=2*sd[c]*MAXF(1-.7f/MAXF(rb[c],.1f),0.f),x=MAXF(1-z[k][c]/(zb+1),0.f),sp=sqrtf(u[k][c]*u[k][c]+v[k][c]*v[k][c]),y_=MAXF(zbl[c]-z[k][c],0.f),dg=bcf[c]>0?1/(1+bcf[c]*sp*sqrtf(y_/(z[k][c]+SDS*sd[c]))):1/(1+blk*tst*x*sp*1e-5f*MINF(sd[c]/100,3.f));u[k][c]=(u[k][c]-du*ub[c])*dg;v[k][c]=(v[k][c]-du*vb[c])*dg;}}}
static float HCAP,TCV;static int LEI;
static void physset(void){GLM=EV("GLM",150);SDS=EV("SDS",NT>300?2.8:NT>200?1.9:NT>100?1.6:1.2);HNC=EV("HNC",.5);RHC=EV("RHC",.97);EVR=EV("EVR",.35);RHB=EV("RHB",0.77945);CLA=EV("CLA",1);SWC=EV("SWC",.50);SWA=EV("SWA",.76);EA0=EV("EA0",1.2);CHS=EV("CHS",0.90);CHK=EV("CHK",0.0098252);ASN=EV("ASN",1.0394);ICK=EV("ICK",0.59096);LEA=EV("LEA",5.9542);CHI=EV("CHI",0.78781);ENT=EV("ENT",1.1e-4);SHC=EV("SHC",6.3309);CMT=EV("CMT",0.076529);SHH=EV("SHH",.3);ORG=EV("ORG",0);Z0X=EV("Z0X",2.8e-3);LEI=EV("LEI",1);HCAP=EV("HCAP",NT>200?12:60);TCV=EV("TCV",NT>200?4630:6170);CHL=EV("CHL",1);Z0L=EV("Z0L",.25);Z0S=EV("Z0S",.002);BETL=EV("BETL",.35);CGL=EV("CGL",2.5);CLIM=EV("CLIM",.8);LTAIL=EV("LTAIL",.2);RIC=EV("RIC",.3);LAM=EV("LAM",150);KBG=EV("KBG",0.11911);CGR=EV("CGR",3.4291);T2L=EV("T2L",.5);GWD=EV("GWD",1.1865);TID1=EV("TID1",1);TID2=EV("TID2",1);BLK=EV("BLK",1.2725);BLC=EV("BLC",.289*BLK);TRF=EV("TRF",1);
  static const double so[16]={0,.02,.06,.11,.17,.24,.32,.41,.51,.61,.71,.80,.87,.93,.975,1};for(int k=0;k<L;k++)for(int i=0;i<15;i++)if(SF[k]>so[i]&&SF[k]<=so[i+1])CEX[k]=DS[k]/(so[i+1]-so[i]);/* thinner layers: less cloud each */
  for(int k=L-1;k>=0;k--){if(SF[k]>.08)KR=k;if(SF[k]>.27)KC=k;if(SF[k]>.83)KB=k;if(SF[k]>EV("SMIX",.2))KM=k;LSF[k]=log(SF[k]);PIK[k]=pow(SF[k],KAP);LG[k]=k<L-1?log(SF[k]/SF[k+1]):0;GDRY[k]=k?pow(SF[k-1]/SF[k],KAP):0;TRX[k]=(SF[k]<.11?10.:SF[k]<.61?25.:18.)*86400*TRF;CLD[k]=SF[k]<.5?.35:.6;}}
static void phys(int j,int i0,float(*restrict o)[NLON],float*restrict pt,double tst_){const float tst=tst_,r_=R,cp=CP,lv=LV,g_=GR,kap=KAP,rcs=1/cs[j];size_t o0=(size_t)j*NLON+i0;
  const float de=-23.44*M_PI/180*cos(2*M_PI*(doy+10)/365.25),la=asin(mu[j]);double h0_=-tan(la)*tan(de);h0_=h0_>1?0:h0_<-1?M_PI:acos(h0_);const float sday=(h0_*mu[j]*sin(de)+cs[j]*cos(de)*sin(h0_))/M_PI;/* mean sun over the day */
  int shb[NC],sht[NC];float deep[NC];float p0[NC],t[L][NC],h[L][NC],uu[L][NC],vv[L][NC],z[L][NC],t1[L][NC],h1[L][NC],u1[L][NC],v1[L][NC],qh[L][NC],rain[NC],fall[NC],ph[NC],pk0[NC];const float*ps=o[4*L]+i0;
  EACHC{p0[c]=expf(ps[c]);pk0[c]=expf(kap*(ps[c]-11.512925465f));rain[c]=fall[c]=ph[c]=0;} /* pk0*PIK: Exner function */
  for(int k=L-1;k>=0;k--){const float*T=o[2*L+k]+i0,*q=o[3*L+k]+i0,*u=o[k]+i0,*v=o[L+k]+i0;float a=AL[k]*R,b=LR[k]*R;EACHC{t1[k][c]=t[k][c]=T[c];h1[k][c]=h[k][c]=q[c]<0?0:q[c];u1[k][c]=uu[k][c]=u[c]*rcs;v1[k][c]=vv[k][c]=v[c]*rcs;z[k][c]=(ph[c]+a*T[c]*(1+.608f*h[k][c]))/g_;ph[c]+=b*T[c];}}
  /* 1 large-scale rain: anything above about 97% humidity falls out and heats the air; some evaporates below */
  {const float xm=HCAP/3600*tst*cp/lv,rhc=RHC,evr=EVR;/* no more than this much heating by rain in a layer, so that a single column cannot run away */for(int k=KR;k<L;k++){float sf=SF[k],ds=DS[k]/GR;EACHC{float m=ds*p0[c],T=t1[k][c],Q=qsf(T,sf*p0[c]),lim=rhc*Q,q=h1[k][c],g=lv*lv*Q/(cp*(float)RV*T*T),x=(q-lim)/(1+g),y=(.85f*Q-q)*tst/14400,ym=evr*fall[c]/m;y=MINF(y,ym);y=fall[c]>0&&q<.85f*Q?y:0;x=q>lim?MINF(x,xm):-y;h1[k][c]=q-x;t1[k][c]=T+lv/cp*x;fall[c]+=x*m;}}}
  EACHC rain[c]=fall[c];
  /* 2 deep convection: relax toward a moist adiabat where the column is unstable (after Betts, Miller and Frierson) */
  {const float ent=ENT,cmt=CMT;float tc[NC],hp[NC],sb[NC],cape[NC],tm[L][NC];int b[NC],top[NC],sat[NC],dn[NC];
    EACHC{sb[c]=-1;b[c]=L-1;}
    for(int k=L-1;k>=KB;k--){float pi=1/PIK[k];EACHC{float s=t1[k][c]*pi/pk0[c]*expf(lv*h1[k][c]/(cp*t1[k][c]));int y=s>sb[c];sb[c]=y?s:sb[c];b[c]=y?k:b[c];tc[c]=y?t1[k][c]:tc[c];hp[c]=y?h1[k][c]:hp[c];}}
    EACHC{top[c]=b[c];cape[c]=0;sat[c]=dn[c]=0;}
    memcpy(tm,t1,sizeof tm);
    for(int k=L-2;k>=KR;k--){float lnp=LG[k],pf=SF[k],pb=SF[k+1],dry=exp(KAP*LG[k]),st[3]={pb*exp(lnp/6),pb*exp(lnp/2),pb*exp(lnp*5/6)};
      EACHC{int on=k<b[c]&&!dn[c];float td=tc[c]*dry,p=pf*p0[c];int s=sat[c]|(hp[c]>qsf(td,p));float x=tc[c];
        
#pragma GCC unroll 3
        for(int n=0;n<3;n++){float Q=qsf(x,st[n]*p0[c]);x+=(r_*x/cp+lv*Q/cp)/(1+lv*lv*Q/(cp*(float)RV*x*x))*lnp/3;}
        {float dz=z[k][c]-z[k+1][c],Q=qsf(x,p),gm=lv*lv*Q/(cp*(float)RV*x*x),mix_=1-expf(-ent*dz);x-=s?mix_*((x-t1[k][c])+lv/cp*MAXF(Q-h1[k][c],0.f))/(1+gm):0;}x=s?x:td;int up=s&&x>t1[k][c],stop=s&&!up&&top[c]<b[c]&&k<top[c]-1;
        tm[k][c]=on?x:tm[k][c];tc[c]=on?x:tc[c];sat[c]=on?s:sat[c];top[c]=on&&up?k:top[c];dn[c]|=on&&stop;cape[c]+=on&&!stop?r_*(x-t1[k][c])*-lnp:0;}}
    float Pq[NC],Pt[NC],dq[L][NC],dt_[L][NC],fq[NC],ft[NC];int go[NC],any=0;EACHC{shb[c]=sat[c]&&top[c]<b[c]&&cape[c]>5?b[c]:-1;sht[c]=top[c];deep[c]=0;}EACHC{go[c]=sat[c]&&top[c]<b[c]-1&&cape[c]>40;Pq[c]=Pt[c]=0;}for(int c=0;c<NC;c++)any|=go[c];
    if(any){const float tcv=TCV,rhb0=RHB,org=ORG;float rhb[NC];/* where the column is moist already, storms are organized and leave it moist: the core of a cyclone does not dry out */{float a[NC],b_[NC];EACHC a[c]=b_[c]=0;for(int k=KR;k<L;k++){float ds=DS[k],sf=SF[k];if(sf<.35f||sf>.9f)continue;EACHC{float Q=qsf(t1[k][c],sf*p0[c]);a[c]+=ds*MINF(h1[k][c],Q);b_[c]+=ds*Q;}}EACHC{float x=(a[c]/b_[c]-.72f)/.18f;x=x<0?0:x>1?1:x;rhb[c]=rhb0+(1.02f-rhb0)*org*x*x*(3-2*x);}}for(int k=KR;k<L;k++){float ds=DS[k]/GR,sf=SF[k];EACHC{int in=k>=top[c]&&k<=b[c]&&go[c];float m=ds*p0[c],Q=rhb[c]*qsf(tm[k][c],sf*p0[c]);dq[k][c]=in?-(h1[k][c]-Q)/tcv*tst:0;dt_[k][c]=in?-(t1[k][c]-tm[k][c])/tcv*tst:0;Pq[c]-=dq[k][c]*m;Pt[c]+=cp/lv*dt_[k][c]*m;}}
      EACHC{int y=Pq[c]>0&&Pt[c]>0;ft[c]=y?(Pt[c]>Pq[c]?Pq[c]/Pt[c]:1):0;fq[c]=y?(Pt[c]>Pq[c]?1:Pt[c]/Pq[c]):0;rain[c]+=y?MINF(Pt[c],Pq[c]):0;deep[c]=y?MINF(Pt[c],Pq[c])/tst*86400:0;}
      for(int k=KR;k<L;k++)EACHC{t1[k][c]+=dt_[k][c]*ft[c];h1[k][c]+=dq[k][c]*fq[c];}
      if(cmt>0){float mu_[NC],mv[NC],mw[NC];EACHC mu_[c]=mv[c]=mw[c]=0;for(int k=KR;k<L;k++){float ds=DS[k];EACHC{int in=k>=top[c]&&k<=b[c]&&deep[c]>0;float a=in?ds:0;mu_[c]+=a*u1[k][c];mv[c]+=a*v1[k][c];mw[c]+=a;}}for(int k=KR;k<L;k++)EACHC{int in=k>=top[c]&&k<=b[c]&&deep[c]>0;float w=in?cmt*tst/tcv*MINF(deep[c]/20,1.f):0,m=mw[c]>0?1/mw[c]:0;u1[k][c]+=w*(mu_[c]*m-u1[k][c]);v1[k][c]+=w*(mv[c]*m-v1[k][c]);}}}}
  /* 3 dry adjustment */
  for(int it=0;it<2;it++)for(int k=L-1;k>0;k--){float g=GDRY[k],a=DS[k],b=DS[k-1];EACHC{float x=t1[k][c],y=t1[k-1][c],e=(a*x+b*y)/(a+b*g);int m=x*g>y+.01f;t1[k][c]=m?e:x;t1[k-1][c]=m?e*g:y;}}
  /* 4 surface: sun, heat radiation, exchange of heat, moisture and momentum */
  float sun[NC],fh[NC],fm[NC],fq[NC],ths[NC],qss[NC],us3[NC],wb[NC],ustar[NC];/* exchange speeds times air density, surface values, and what drives the mixing above */
  {float cl[NC];EACHC cl[c]=0;
    for(int k=0;k<L;k++){float sf=SF[k];EACHC qh[k][c]=qsf(t1[k][c],sf*p0[c]);}
    for(int k=KC;k<L-1;k++){float w=CLD[k],ex=CEX[k]*CLA;EACHC{float r=(h1[k][c]/qh[k][c]-.65f)/.35f;r=r<0?0:r;r=r>.97f?.97f:r;cl[c]+=logf(1-r*r*w)*ex;}} /* cloud cover from the humidity of each layer, overlapping at random */
    const int k=L-1;const float ha0=(hourUTC/24+(double)i0/NLON)*2*M_PI-M_PI,dha=2*M_PI/NLON,sl=mu[j]*sin(de),cl_=cs[j]*cos(de),sfk=SF[k],pki=1/PIK[k],csn=CSN,gsn=GSN,chl=CHL,zol=Z0L,zos=Z0S,betl=BETL,cgl=CGL,clim=CLIM,swc=SWC,swa=SWA,ea0=EA0,chs=CHS,chk=CHK,asn=ASN,z0x=Z0X,ick=ICK,lea=LEA,chi=CHI;float*ts_=TS+o0,*sst=SST+o0,*land=LAND+o0,*ice=ICE+o0,*zg=ZOROG+o0,*alb=ALB+o0,*tdp=TDEEP+o0,*sdz=SDZ+o0,*o2=T2+o0,*oq=Q2+o0,*ou=U10+o0,*ov=V10+o0;
    EACHC{float cz=sl+cl_*cosf(ha0+dha*c);cz=cz<0?0:cz;sun[c]=cz;float cloud=1-expf(cl[c]),uw=u1[k][c],vw=v1[k][c],T=t1[k][c],q=h1[k][c],w2=uw*uw+vw*vw,zz=MAXF(z[k][c],5.f),thv=T*pki;int ld=land[c]>.5f,ic=ice[c]>.4f&&!ld;float ts=ld||ic?ts_[c]:sst[c],dth=ts-thv;
      /* gusts of a warm surface: half a metre a second at least, more when the air above is unstable */
      float gu=dth>0?1.2f*cbrtx(g_/thv*dth*.006f*1000):0,wind=sqrtf(w2+gu*gu+.25f),rho=p0[c]/(r_*T);
      float usg=.036f*wind+.0004f*w2,z0=ld?zol+zos*sdz[c]:ic?.001f:MINF(chk*usg*usg/g_,z0x)+1.6e-6f/usg,z0h=ld?z0*.1f:ic?.0005f:2e-4f/(1+usg*usg*2),l0=logf(zz/z0+1),lh=logf(zz/z0h+1),cdn=.16f/(l0*l0),chn=.16f/(l0*lh),ri=-g_*zz*dth/(thv*wind*wind);
      float ff=1/((1+5*ri)*(1+5*ri)),fl=1/(1+10*ri*(1+8*ri)),fst=ld?ff*(1-LTAIL)+LTAIL*fl:ff,s1=sqrtf(MAXF(-ri,0.f)),fum=1+10*(-ri)/(1+75*cdn*s1*sqrtf(zz/z0+1)),fuh=1+15*(-ri)/(1+75*chn*s1*sqrtf(zz/z0h+1)),f1=ri>0?fst:fum,f2=ri>0?fst:fuh;f1=MAXF(f1,.02f);f2=MAXF(f2,.02f);
      float cd=cdn*f1,ch=chn*f2*(ld?chl:ic?chi:chs),Qs=qsf(ts,p0[c])*(ld||ic?1:.98f),dry=(.33f-alb[c])*7,bet=ld?(Qs>q&&alb[c]<.5f?betl*(dry>1?1:dry<.1f?.1f:dry):1):1;/* bright ground without snow is desert: little water to evaporate */
     
      float SH_=rho*cp*ch*wind*dth,LE=rho*lv*bet*ch*wind*(Qs-q);
      float sw=1361*cz*(1-(alb[c]>.5f?MINF(alb[c]*asn,.9f):alb[c]))*(swa-swc*cloud);int snw=alb[c]>.5f;float wp=46.5f*(q*p0[c]/62.2f)/T,ea=1-(1+wp)*expf(-sqrtf(ea0+3*wp)),em=ea+(1-ea)*clim*cloud,/* clear-sky heat radiation from vapour (Prata 1996), more under cloud */
        ts2=ts*ts,T22=T*T,lw=5.67e-8f*(ts2*ts2-em*T22*T22),Cg=snw?csn:1.4e5f,/* snow holds little heat and insulates the ground */ cg=ic?gsn*ick:snw?gsn:cgl,lk=ic?lea*(1.02f-MINF(ice[c],1.f)):0,gd=cg*(tdp[c]-ts)+lk*(271.35f-ts),/* sea ice: some heat comes through it, more through its cracks and thin spots */net=sw-lw-SH_-LE+gd,der=4*5.67e-8f*ts2*ts+rho*cp*ch*wind+cg+lk+(LEI?rho*lv*lv*bet*ch*wind*Qs/((float)RV*ts2):0),tn=ts+net*tst*.5f/(Cg+der*tst*.5f);tn=(snw||ic)&&tn>273.65f?273.65f+MINF((tn-273.65f)*.2f,.5f):tn;/* melting snow and ice stay near freezing */tn=ld||ic?tn:ts;ts_[c]=ld||ic?tn:ts_[c];
      fh[c]=rho*ch*wind;fm[c]=rho*cd*wind;fq[c]=ld&&Qs<=q?rho*ch*wind:bet*rho*ch*wind;ths[c]=tn/pk1(p0[c]);qss[c]=qsf(tn,p0[c])*(ld||ic?1:.98f);ustar[c]=sqrtf(cd)*wind;us3[c]=ustar[c]*ustar[c]*ustar[c];wb[c]=g_/thv*ch*wind*(tn-thv+.61f*thv*bet*(Qs-q));}}
  /* 5 mixing: a well-mixed layer near the ground whose depth follows from its warmth and wind (after Holtslag and Boville 1993), weak mixing by wind shear above */
  {const int kt=KM;float K[L][NC],Kh[L][NC],th[L][NC],tv[L][NC],hb[NC],rl[NC],dnb[NC],ex[NC],ws[NC];
    for(int q=kt;q<L;q++){float a=1/PIK[q];EACHC{th[q][c]=t1[q][c]*a/pk0[c];tv[q][c]=th[q][c]*(1+.61f*h1[q][c]);}}
    EACHC{float zz=z[L-1][c],w=cbrtx(us3[c]+(wb[c]>0?.6f*wb[c]*500:0));ex[c]=wb[c]>0?MINF(8.5f*wb[c]*tv[L-1][c]/g_/w,3.f):0;hb[c]=zz;rl[c]=0;dnb[c]=0;}
    const float ric=RIC;for(int q=L-2;q>=kt;q--)EACHC{float zq=z[q][c],s2=u1[q][c]*u1[q][c]+v1[q][c]*v1[q][c]+100*ustar[c]*ustar[c]+.1f,r=g_*zq*(tv[q][c]-tv[L-1][c]-ex[c])/(tv[L-1][c]*s2),f=(ric-rl[c])/(r-rl[c]+1e-6f),zc=hb[c]+(zq-hb[c])*MINF(MAXF(f,0.f),1.f);int go=dnb[c]<.5f;hb[c]=go?(r>ric?zc:zq):hb[c];dnb[c]=go&&r>ric?1:dnb[c];rl[c]=go?r:rl[c];}
    EACHC{float hm=MINF(700*ustar[c],1500.f);hb[c]=MAXF(hb[c],MAXF(hm,60.f));}
    const float lam=LAM,kbg=KBG,cgr=CGR,shc=SHC,shh=SHH;float cgm[L][NC],Kq[L][NC],shfade[L];for(int q=0;q<L;q++){float f_=(SF[q]-.62f)/.12f;shfade[q]=f_<0?0:f_>1?1:f_;}/* shallow clouds: they carry mostly moisture upward, less the higher */
    for(int q=kt;q<L-1;q++){float ss=SH[q+1];EACHC{float dz=z[q][c]-z[q+1][c],zi=.5f*(z[q][c]+z[q+1][c]),du=u1[q][c]-u1[q+1][c],dv=v1[q][c]-v1[q+1][c],sh=(du*du+dv*dv)/(dz*dz)+1e-7f,r=g_/tv[q][c]*(tv[q][c]-tv[q+1][c])/dz/sh,lm=30+(lam-30)*expf(-zi/2000),kz=.4f*zi,ll=kz/(1+kz/lm);
        float ru=1-18*MAXF(r,-10.f),fr=r>0?1/(1+10*r*(1+8*r)):sqrtf(MAXF(ru,1.f)),kf=ll*ll*sqrtf(sh)*fr+kbg;
        float x=zi/hb[c],y=MAXF(1-x,0.f),ws_=cbrtx(us3[c]+(wb[c]>0?2.8f*MINF(x,.1f)*wb[c]*hb[c]:0)),stb=wb[c]<0?1/(1-5*.4f*zi*wb[c]/(us3[c]+1e-6f)):1,kp=.4f*ws_*zi*y*y*stb,pr=wb[c]>0?.75f:1;
        float dens=ss*p0[c]/(r_*.5f*(t1[q][c]+t1[q+1][c]))/dz,km=MAXF(kf,kp),kh=MAXF(kf,kp/pr);{int in=q+1<=shb[c]&&q>=sht[c]&&deep[c]<=0;float ks=in?shc*shfade[q]:0;km+=.5f*ks;kh=MINF(kh,1000.f);Kq[q][c]=(kh+ks)*dens;kh+=shh*ks;}km=MINF(km,1000.f);K[q][c]=km*dens;Kh[q][c]=kh*dens;
        cgm[q][c]=wb[c]>0&&x<1?cgr*fh[c]*(ths[c]-th[L-1][c])/(p0[c]/(r_*t1[L-1][c]))/(ws_*hb[c])*kp/pr*dens*dz:0;}} /* counter-gradient heat flux of large eddies */
    EACHC cgm[L-1][c]=0;
    for(int g=0;g<3;g++){float(*Kk)[NC]=g==0?K:g==1?Kh:Kq,*fs=g==0?fm:g==1?fh:fq,e[L][NC],a[L][NC],bi[L][NC];
      for(int q=kt;q<L;q++){float w=tst*GR/DS[q];EACHC{float al=q>kt?w*Kk[q-1][c]/p0[c]:0,cc=q<L-1?w*Kk[q][c]/p0[c]:w*fs[c]/p0[c],d=1+al+cc-(q>kt?al*e[q>kt?q-1:q][c]:0);a[q][c]=al;bi[q][c]=1/d;e[q][c]=cc/d;}}
      for(int w=0;w<(g?1:2);w++){float(*x)[NC]=g==0?(w?v1:u1):g==1?th:h1;float xs[NC];EACHC xs[c]=g==0?0:g==1?ths[c]:qss[c];
        if(g==1)for(int q=kt;q<L;q++){float w_=tst*GR/DS[q];EACHC x[q][c]+=w_/p0[c]*(cgm[q][c]-(q>kt?cgm[q>kt?q-1:q][c]:0));}
        EACHC x[kt][c]*=bi[kt][c];for(int q=kt+1;q<L;q++)EACHC x[q][c]=(x[q][c]+a[q][c]*x[q-1][c])*bi[q][c];EACHC x[L-1][c]+=e[L-1][c]*xs[c];for(int q=L-2;q>=kt;q--)EACHC x[q][c]+=e[q][c]*x[q+1][c];}}
    for(int q=kt;q<L;q++){float a=PIK[q];EACHC t1[q][c]=th[q][c]*a*pk0[c];}
    /* screen level and 10 m wind */
    {const int k=L-1;float*land=LAND+o0,*ice=ICE+o0,*sdz=SDZ+o0,zol=Z0L,zos=Z0S;float*o2=T2+o0,*oq=Q2+o0,*ou=U10+o0,*ov=V10+o0,t2l=T2L;EACHC{int ld=land[c]>.5f,ic=ice[c]>.4f&&!ld;float zz=MAXF(z[k][c],12.f),us=ustar[c],z0=ld?MINF(zol+zos*sdz[c],.15f):ic?.001f:.013f*us*us/g_+1e-5f,z0h=ld?z0*.1f:2e-4f,dt_=th[k][c]-ths[c],pk=pk1(p0[c]),
        wgt=logf(2/z0h+1)/logf(zz/z0h+1),st=dt_>0?wgt+(t2l-wgt)*MINF(dt_/8,1.f)*.6f:wgt,wm=logf(10/z0+1)/logf(zz/z0+1);wm=dt_>0?wm*(1-.25f*MINF(dt_/6,1.f)):wm+(1-wm)*.35f*MINF(-dt_/2,1.f);o2[c]=(ths[c]+dt_*st)*pk;oq[c]=h1[k][c];ou[c]=u1[k][c]*wm;ov[c]=v1[k][c]*wm;}}}
  if(GWD>0)gwave(p0,z,t1,u1,v1,SDZ+o0,BLF+o0,tst);
  /* 6 radiation in the free air: slow return toward the season's normal temperature; drag near the model top;
     net radiative cooling of the troposphere: heat radiation less the sunlight absorbed (its daily swing, also in the ozone layer, makes the twice-daily pressure tide); it balances rain and surface heating over the globe */
  for(int q=0;q<L;q++){float w=tst/TRX[q],qr=QRAD,dr=SF[q]<.02?1/(1+tst/(2*86400.f)):1;const float*tc=TCL[j][q]+i0;const float sd_=SF[q]>.1?2.4f*TID1:TID2*(SF[q]<.01?25:SF[q]<.03?16:SF[q]<.07?6:3);EACHC{float T=t1[q][c];T+=(tc[c]-T)*w;float x=T/270,ol=(T-200)/22,x2=x*x,cl=qr*x2*x2;ol=ol<0?0:ol;ol=ol>1?1:ol;cl=MINF(cl,1.2f*qr);t1[q][c]=T-((cl-2.4f*sday)*ol-sd_*(sun[c]-sday))*tst/86400;u1[q][c]*=dr;v1[q][c]*=dr;}}
  const float it=1/tst;for(int k=0;k<L;k++){const float*q=o[3*L+k]+i0;float*a=pt+(size_t)k*NLON+i0,*b=a+(size_t)L*NLON,*d=b+(size_t)L*NLON,*e=d+(size_t)L*NLON;EACHC{a[c]=(u1[k][c]-uu[k][c])*it;b[c]=(v1[k][c]-vv[k][c])*it;d[c]=(t1[k][c]-t[k][c])*it;e[c]=(h1[k][c]-q[c])*it;}}
  EACHC RAIN[o0+c]=rain[c]*it;}
/* ---- OLF physics: heat and sun radiation with real clouds, ground with soil layers, snow cover and soil moisture, sea that is stirred and cooled by storms,
   mixing by turbulence, deep storms, cloud water, rain and snow, and what falls: rain, snow, sleet or freezing rain ---- */
#define CLIPF(x,a,b) MINF(MAXF(x,a),b)
#define FK for(int k=0;k<L;k++)
#define LF 3.34e5f
#define SIGB 5.67e-8f
/* quick exponential and logarithm (within a millionth), so that every column loop runs 16 wide */
static inline __attribute__((always_inline)) float fexp(float x){x=x<-87.f?-87.f:x>88.f?88.f:x;float k=__builtin_rintf(x*1.44269504f),r=x-k*.693359375f+k*2.12194440e-4f,p=1+r*(1+r*(.5f+r*(.166666667f+r*(4.1665795e-2f+r*(8.3334519e-3f+r*1.39e-3f)))));union{int i;float f;}u;u.i=((int)k+127)<<23;return p*u.f;}
static inline __attribute__((always_inline)) float flog(float x){union{float f;int i;}u;u.f=x;int i=u.i-0x3f3504f3,e=i>>23;u.i=(i&0x7fffff)+0x3f3504f3;float m=u.f-1,z=m*m,y=m*z*(3.3333331174e-1f+m*(-2.4999993993e-1f+m*(2.0000714765e-1f+m*(-1.6668057665e-1f+m*(1.4249322787e-1f+m*(-1.2420140846e-1f+m*(1.1676998740e-1f+m*(-1.1514610310e-1f+m*7.0376836292e-2f))))))));return m-.5f*z+y+e*.69314718f;}
#define PW(x,y) fexp((y)*flog(x))
static inline float cbr(float x){return fexp(.33333333f*flog(x+1e-20f));}
static inline float esw(float t){t-=273.15f;return 611.2f*fexp(17.67f*t/(t+243.5f));}
static inline float esi(float t){t-=273.15f;return 611.2f*fexp(22.46f*t/(t+272.6f));}
static inline float fliq(float t){float x=(t-250.f)/23.15f;x=CLIPF(x,0.f,1.f);return x*x;}
static inline float sat_(float e,float p){e=MINF(e,.4f*p);return .622f*e/(p-.378f*e);}
static inline float qsm(float t,float p){float f=fliq(t);return sat_(f*esw(t)+(1-f)*esi(t),p);}
static inline float qsw(float t,float p){return sat_(esw(t),p);}
static inline float qsi(float t,float p){return sat_(esi(t),p);}
static short (*HR)[L][NLON];static float (*QG)[4][L][NLON];
static float CUX[G2],CUY[G2],TAX[G2],TAY[G2];static int cur=0; /* ocean currents, and the pull of the wind on the sea */
static float GLW[G2],GSW[G2],CLDC[G2],SWE[G2],TG1[G2],TG2[G2],TG3[G2],SMO[G2],VEG[G2],Z0M[G2],SNOWR[G2],SLEETR[G2],FZRAR[G2],SSTV[G2],PBLH[G2],FOG[G2],GUST[G2];static int radNow=1;static double radEvery=1;
static float ENTM;static float MELT,NOSW,SWV,Z0F,CLSH;static float P_SKIN,P_CZIL,P_TAIL,P_LAM,P_AUT,P_RS,CUM,RCL,RCH,THIN,SWD,O3S,TRF2,OML,STIR,CONVC,EVAP,LWC,CAP2,TRU,SMAX;static double DTM_=300;
static void phys2set(void){ENTM=EV("ENTM",.3);NOSW=EV("NOSW",1);MELT=EV("MELT",1);SWV=EV("SWV",1.7);Z0F=EV("Z0F",1.5865);CLSH=EV("CLSH",0.13234);P_SKIN=EV("SKIN",12.999);P_CZIL=EV("CZIL",0.054575);P_TAIL=EV("TAIL",8.4018);P_LAM=EV("LAM2",132.29);P_AUT=EV("AUT",0.87634);P_RS=EV("RS",1.2258);CUM=EV("CUM",1);{double a=EV("RCS",0.77124);RCL=1-.10*a;RCH=1-.20*a;}THIN=EV("THIN",1.5e-4);SWD=EV("SWD",1.0004);O3S=EV("O3S",0.89817);TRF2=EV("TRF2",3.1635);TRU=EV("TRU",1.0838);OML=EV("OML",40);STIR=EV("STIR",.15);CONVC=EV("CONVC",1);EVAP=EV("EVAP",1.2526);LWC=EV("LWC",0.65077);DTM_=EV("DTMIC",450);SMAX=EV("SMAXD",150);RHC=EV("RHC",NT>300?.978:NT>200?.9615:.9316);}
#define NGP 9
static const float gw_[NGP]={.1934,.0644,.0645,.0510,.0192,.2665,.0614,.1086,.1711},gt_[NGP]={-.03,-.02,-.01,0,0,0,0,.03,.03},kh_[NGP]={64.2,3.97,3.27,.184,.404,.220,.175,.00262,.00112},kd_[NGP]={0,0,0,0,21.7,.166,.022,0,0},kn_[NGP]={0,0,0,0,0,0,.0092,.0092,.0092};
static inline float ozone(float u){return .118f*u/PW(1+138.6f*u,.805f)+.02118f*u/(1+.042f*u+.000323f*u*u);}
static inline float vap(float w){return 2.9f*w/(PW(1+141.5f*w,.635f)+5.925f*w);}
static float O3C[L+1];/* share of the ozone above each layer edge */
static void radblk(int j,int i0,const float*restrict p0,float(*restrict T)[NC],float(*restrict q)[NC],const float*restrict ts,const float*restrict alb){const size_t o0=(size_t)j*NLON+i0;const float g_=GR;
  float tc[L][NC],tss[L][NC],net[L+1][NC],tr[NC],bb[L][NC],d[NC],up[NC],p[L][NC],tau[NC],wv[NC],c0[NC],cz[NC],muu[NC],fa[NC],gl[NC],w0[L][NC];const float ccv=CONVC,lwc=LWC;
  EACHC{tau[c]=wv[c]=gl[c]=c0[c]=0;}FK{const float sf=SF[k],ds=DS[k],lowc=sf>.85f?RCL:RCH,thin=THIN,*Qc=QG[j][1][k]+i0,*Qs=QG[j][3][k]+i0;EACHC{float P=sf*p0[c],dp=ds*p0[c],t=T[k][c],Q=qsm(t,P),rh=q[k][c]/Q,x=(1-rh)/(1-lowc),cf=rh>lowc?1-sqrtf(MAXF(x,0.f)):0.f;cf=MINF(cf,1.f);float w=Qc[c],in=.05f*Q;w=MAXF(w,cf*cf*MINF(in,thin));cf=Qc[c]>1e-5f?MAXF(cf,.6f+.4f*MINF(Qc[c]*1e4f,1.f)):cf;cf=sf<.09f?0:cf;
      float f=fliq(t),m=dp/g_,kl=1.66f*(f*95.f+(1-f)*45.f),x1=m*(kl*w+10.f*Qs[c])*lwc;p[k][c]=P;{float y_=-flog(1-MINF(cf,.999f)*(1-fexp(-x1/MAXF(cf,.01f))));tc[k][c]=cf>.01f?y_:0.f;}tss[k][c]=m*(w*(f*150.f+(1-f)*60.f)+12*Qs[c])*(cf>.01f?cf:0.f);w0[k][c]=q[k][c]*dp/g_*.1f*sf*p0[c]*1e-5f;tau[c]+=tss[k][c];wv[c]+=w0[k][c];bb[k][c]=SIGB*t*t*t*t;}}
  for(int k=0;k<=L;k++)EACHC net[k][c]=0;
  for(int g=0;g<NGP;g++){static __thread float TR[L][NC];const float kh=kh_[g],kn=kn_[g],kd=kd_[g]*1e-3f,gw=gw_[g],gt=gt_[g]*.01f;FK{const float ds=DS[k];EACHC{float dp=ds*p0[c],m=1.66f*dp/g_,x=p[k][c]*1e-5f,e=q[k][c]*p[k][c]*1.608e-3f;TR[k][c]=fexp(-m*(q[k][c]*(kh*(.15f+.85f*x)+kn*e*(1+.02f*(288-T[k][c])))+kd*(.1f+.9f*x))-tc[k][c]);}}
    EACHC d[c]=0;FK EACHC{net[k][c]-=d[c];d[c]=d[c]*TR[k][c]+(gw+gt*(T[k][c]-273))*bb[k][c]*(1-TR[k][c]);}
    EACHC{net[L][c]-=d[c];gl[c]+=d[c];float b=ts[c]*ts[c];up[c]=(gw+gt*(ts[c]-273))*SIGB*b*b;net[L][c]+=up[c];}
    for(int k=L-1;k>=0;k--)EACHC{up[c]=up[c]*TR[k][c]+(gw+gt*(T[k][c]-273))*bb[k][c]*(1-TR[k][c]);net[k][c]+=up[c];}}
  const float de=-.40910f*cosf(6.2832f*(doy+10)/365.25f),sl=mu[j]*sinf(de),cl=cs[j]*cosf(de),ha0=((hourUTC+radEvery/2)/24+(float)i0/NLON)*6.2831853f-3.1415927f,dha=6.2831853f/NLON,swd=SWD,o3s=O3S,nosw=NOSW,swv=SWV,clsh=CLSH;
  EACHC{float x=sl+cl*cosf(ha0+dha*c);cz[c]=x>0?x:0;muu[c]=35/sqrtf(1224*cz[c]*cz[c]+1);float C=MAXF(cz[c],.03f),a=clsh*tau[c]/(C+.6f+clsh*tau[c]),ray=.219f/(1+.816f*C),o3=ozone(.32f*muu[c]),t=(.647f-ray*.647f-o3)+(.353f-swv*vap(muu[c]*wv[c]));t=MAXF(t,.05f)*swd;
    GSW[o0+c]=1361*t*(1-a)*(1-.04f*MINF(tau[c]*.1f,1.f))/(1-alb[c]*(a*.9f+.0685f));GLW[o0+c]=gl[c];CLDC[o0+c]=a;fa[c]=1361*cz[c]*(1-.4f*a)*nosw;}
  FK{const float oa=O3C[k],ob=O3C[k+1],ds=DS[k];EACHC{float w=c0[c]+w0[k][c],ab=swv*(vap(muu[c]*w)-vap(muu[c]*c0[c]));c0[c]=w;float sw=fa[c]*(ab+.05f*MINF(tss[k][c]*.05f,1.f)*(tau[c]>1?1.f:0.f))+1361*cz[c]*nosw*o3s*(ozone(.32f*muu[c]*ob)-ozone(.32f*muu[c]*oa));float h=(net[k+1][c]-net[k][c]+sw)*g_/(1004.6f*ds*p0[c])*86400*200;HR[j][k][i0+c]=(short)CLIPF(h,-32000.f,32000.f);}}}
static void tri(float(*restrict a)[NC],float(*restrict b)[NC],float(*restrict cc)[NC],float(*restrict x)[NC]){float e[L][NC];EACHC{e[0][c]=cc[0][c]/b[0][c];x[0][c]/=b[0][c];}for(int k=1;k<L;k++)EACHC{float d=1/(b[k][c]-a[k][c]*e[k-1][c]);e[k][c]=cc[k][c]*d;x[k][c]=(x[k][c]-a[k][c]*x[k-1][c])*d;}for(int k=L-2;k>=0;k--)EACHC x[k][c]-=e[k][c]*x[k+1][c];}
static double PT[2][8];
#if defined(__x86_64__)
#include <x86intrin.h>
#else /* some of the machines have ARM processors: their clock counts more slowly, which only matters for the printed shares */
static inline unsigned long long __rdtsc(void){unsigned long long v;__asm__ volatile("mrs %0, cntvct_el0":"=r"(v));return v;}
#endif
#include <omp.h>
#include <unistd.h>
#define PC(q) {unsigned long long n_=__rdtsc();PT[omp_get_thread_num()&1][q]+=n_-c0_;c0_=n_;}
static void phys2(int j,int i0,float(*restrict o)[NLON],float*restrict pt,double tst_){const float d=tst_,tst=d,r_=R,cp=CP,lv=LV,g_=GR,kap=KAP,rcs=1/cs[j],rv=RV;const size_t o0=(size_t)j*NLON+i0;const int k1=L-1;unsigned long long c0_=__rdtsc();
  float p0[NC],lp[NC],pk0[NC],t[L][NC],h[L][NC],uu[L][NC],vv[L][NC],z[L][NC],t1[L][NC],h1[L][NC],u1[L][NC],v1[L][NC],qc[L][NC],zh[L+1][NC],rho[L][NC],crain[NC],deep[NC];const float*ps=o[4*L]+i0;int shb[NC],sht[NC];
  EACHC{p0[c]=fexp(ps[c]);lp[c]=ps[c]-11.512925465f;pk0[c]=fexp(kap*lp[c]);zh[L][c]=0;crain[c]=0;}
  for(int k=L-1;k>=0;k--){const float*T=o[2*L+k]+i0,*q=o[3*L+k]+i0,*u=o[k]+i0,*v=o[L+k]+i0,*Qc=QG[j][1][k]+i0;const float ds=DS[k],sf=SF[k],a=AL[k]*r_/g_,b=(k?LR[k]:log(1/.05))*r_/g_;EACHC{t1[k][c]=t[k][c]=T[c];h1[k][c]=h[k][c]=q[c]<1e-9f?1e-9f:q[c];u1[k][c]=uu[k][c]=u[c]*rcs;v1[k][c]=vv[k][c]=v[c]*rcs;qc[k][c]=Qc[c];float Tv=T[c]*(1+.608f*h[k][c]);z[k][c]=zh[k+1][c]+a*Tv;zh[k][c]=zh[k+1][c]+b*Tv;rho[k][c]=sf*p0[c]/(r_*Tv);}}
  PC(0) /* 1 radiation */
  float*Ts=TS+o0,*land=LAND+o0,*ice=ICE+o0,*sst=SSTV+o0,*swe=SWE+o0,*bare=ALB+o0,*veg=VEG+o0,*z0m=Z0M+o0,*Tg1=TG1+o0,*Tg2=TG2+o0,*Tg3=TG3+o0,*td=TDEEP+o0,*sm=SMO+o0;float al[NC],ts0[NC],sun[NC];const float asn=ASN,z0f=Z0F;
  EACHC{int ld=land[c]>.5f,ic=!ld&&ice[c]>.4f;float sc=MINF(swe[c]/12,1.f),cold=CLIPF((274-Ts[c])*.1f,0.f,1.f),as=(.52f+.22f*cold)*(1-.5f*MINF(z0m[c]*1.4f,1.f));as*=asn;al[c]=ld?bare[c]+(MAXF(as,bare[c])-bare[c])*sc:ic?.45f+.2f*cold:.07f;ts0[c]=ld||ic?Ts[c]:sst[c];}
  if(radNow)radblk(j,i0,p0,t1,h1,ts0,al);
  {const float w=d/(86400.f*200);FK{const short*H_=HR[j][k]+i0;const float*tc=TCL[j][k]+i0,rl=d/(SF[k]<.07?10.*86400*TRU:SF[k]<.2?20.*86400*TRU:TRX[k]*TRF2),dr=SF[k]<.02?1/(1+d/(2*86400.f)):1;EACHC{t1[k][c]+=H_[c]*w+(tc[c]-t1[k][c])*rl;u1[k][c]*=dr;v1[k][c]*=dr;}}}
  PC(1) /* 2 deep storms: toward a moist adiabat that takes in outside air (after Betts, Miller and Frierson) */
  {const float ent=ENT,cmt=CMT;float tcx[NC],hp[NC],sb[NC],cape[NC],tm[L][NC];int b[NC],top[NC],sat[NC],dn[NC];EACHC{sb[c]=-1;b[c]=L-1;}
    for(int k=L-1;k>=KB;k--){float pi=1/PIK[k];EACHC{float s=t1[k][c]*pi/pk0[c]*fexp(lv*h1[k][c]/(cp*t1[k][c]));int y=s>sb[c];sb[c]=y?s:sb[c];b[c]=y?k:b[c];tcx[c]=y?t1[k][c]:tcx[c];hp[c]=y?h1[k][c]:hp[c];}}
    EACHC{top[c]=b[c];cape[c]=0;sat[c]=dn[c]=0;}memcpy(tm,t1,sizeof tm);
    for(int k=L-2;k>=KR;k--){float lnp=LG[k],pf=SF[k],pb=SF[k+1],dry=exp(KAP*LG[k]),st0=pb*exp(lnp/4),st1=pb*exp(lnp*3/4);
      EACHC{int on=k<b[c]&&!dn[c];float tdd=tcx[c]*dry,p=pf*p0[c];int s=sat[c]|(hp[c]>qsf(tdd,p));float x=tcx[c];{float Q=qsf(x,st0*p0[c]);x+=(r_*x/cp+lv*Q/cp)/(1+lv*lv*Q/(cp*rv*x*x))*lnp*.5f;Q=qsf(x,st1*p0[c]);x+=(r_*x/cp+lv*Q/cp)/(1+lv*lv*Q/(cp*rv*x*x))*lnp*.5f;}
        {float dz=z[k][c]-z[k+1][c],Q=qsf(x,p),gm=lv*lv*Q/(cp*rv*x*x),mix_=1-fexp(-ent*dz);x-=s?mix_*((x-t1[k][c])+lv/cp*MAXF(Q-h1[k][c],0.f))/(1+gm):0;}x=s?x:tdd;int up=s&&x>t1[k][c],stop=s&&!up&&top[c]<b[c]&&k<top[c]-1;
        tm[k][c]=on?x:tm[k][c];tcx[c]=on?x:tcx[c];sat[c]=on?s:sat[c];top[c]=on&&up?k:top[c];dn[c]|=on&&stop;cape[c]+=on&&!stop?r_*(x-t1[k][c])*-lnp:0;}}
    float Pq[NC],Pt[NC],dq[L][NC],dt_[L][NC],fq[NC],ft[NC];int go[NC],any=0;EACHC{shb[c]=sat[c]&&top[c]<b[c]&&cape[c]>5?b[c]:-1;sht[c]=top[c];deep[c]=0;go[c]=sat[c]&&top[c]<b[c]-1&&cape[c]>40;Pq[c]=Pt[c]=0;}for(int c=0;c<NC;c++)any|=go[c];
    if(any){const float tcv=TCV,rhb=RHB,cum=CUM;for(int k=KR;k<L;k++){float ds=DS[k]/GR,sf=SF[k];EACHC{int in=k>=top[c]&&k<=b[c]&&go[c];float m=ds*p0[c],Q=rhb*qsf(tm[k][c],sf*p0[c]);dq[k][c]=in?-(h1[k][c]-Q)/tcv*tst*cum:0;dt_[k][c]=in?-(t1[k][c]-tm[k][c])/tcv*tst*cum:0;Pq[c]-=dq[k][c]*m;Pt[c]+=cp/lv*dt_[k][c]*m;}}
      EACHC{int y=Pq[c]>0&&Pt[c]>0;ft[c]=y?(Pt[c]>Pq[c]?Pq[c]/Pt[c]:1):0;fq[c]=y?(Pt[c]>Pq[c]?1:Pt[c]/Pq[c]):0;crain[c]=y?MINF(Pt[c],Pq[c]):0;deep[c]=crain[c]/tst*86400;}
      for(int k=KR;k<L;k++)EACHC{t1[k][c]+=dt_[k][c]*ft[c];h1[k][c]+=dq[k][c]*fq[c];}
      /* drops freeze high in the storm and melt again on the way down: warmth moves from the middle of the air to the top */
      if(MELT>0){const float ml=MELT;float wa[NC],wb_[NC];EACHC wa[c]=wb_[c]=0;for(int k=KR;k<L;k++){float ds=DS[k];EACHC{int in=k>=top[c]&&k<=b[c]&&crain[c]>0;float x=in&&t1[k][c]<258?ds:0,y=in&&t1[k][c]>264&&t1[k][c]<277?ds:0;wa[c]+=x;wb_[c]+=y;}}
        for(int k=KR;k<L;k++){float ds=1;(void)ds;EACHC{int in=k>=top[c]&&k<=b[c]&&crain[c]>0&&wa[c]>.04f&&wb_[c]>.01f;float h_=ml*LF*crain[c]*g_/(cp*p0[c]);t1[k][c]+=in&&t1[k][c]<258?h_/wa[c]:in&&t1[k][c]>264&&t1[k][c]<277?-h_/wb_[c]:0;}}}
      if(cmt>0){float mu_[NC],mv[NC],mw[NC];EACHC mu_[c]=mv[c]=mw[c]=0;for(int k=KR;k<L;k++){float ds=DS[k];EACHC{int in=k>=top[c]&&k<=b[c]&&deep[c]>0;float a=in?ds:0;mu_[c]+=a*u1[k][c];mv[c]+=a*v1[k][c];mw[c]+=a;}}for(int k=KR;k<L;k++)EACHC{int in=k>=top[c]&&k<=b[c]&&deep[c]>0;float w=in?cmt*tst/tcv*MINF(deep[c]/20,1.f):0,m=mw[c]>0?1/mw[c]:0;u1[k][c]+=w*(mu_[c]*m-u1[k][c]);v1[k][c]+=w*(mv[c]*m-v1[k][c]);}}}}
  PC(2) /* 3 surface */
  float cdm[NC],cdh[NC],gb[NC],q0s[NC],H[NC],E[NC],us_[NC],hpb[NC],cux[NC],cuy[NC];
  {const float sl=mu[j]*sinf(-.40910f*cosf(6.2832f*(doy+10)/365.25f)),cl=cs[j]*cosf(.40910f*cosf(6.2832f*(doy+10)/365.25f)),ha0=((hourUTC+d/7200)/24+(float)i0/NLON)*6.2831853f-3.1415927f,dha=6.2831853f/NLON,skin=P_SKIN,czil=P_CZIL,tail=P_TAIL,prs=P_RS,chs=CHS,chl=CHL,chk=CHK,z0x=Z0X,ick=ICK,lea=LEA,chi=CHI,oml=OML,stir=STIR,cgl=CGL/2.5f,betl=BETL/.35f,smax=SMAX;
  EACHC{float la=land[c],sn=MINF(swe[c]/20,1.f),Tv,z1=MAXF(z[k1][c],5.f);int ld=la>.5f,ic=!ld&&ice[c]>.4f,sol=ld||ic;float ux_=sol?0:CUX[o0+c],uy_=sol?0:CUY[o0+c],u_=u1[k1][c]-ux_,v_=v1[k1][c]-uy_,w2=u_*u_+v_*v_,w=sqrtf(w2+.25f),sf1=SF[k1];
    float usg=.036f*w+.0004f*w2,zo=ld?z0f*z0m[c]*(1-.3f*sn*(z0m[c]<.3f?1.f:0.f)):ic?.001f:MINF(chk*usg*usg/g_,z0x)+1.6e-6f/usg,zt=ld?zo*czil:ic?.0005f:2e-4f/(1+usg*usg*2);
    float t_1=t1[k1][c]*fexp(-kap*flog(sf1)),ts=sol?Ts[c]:sst[c],tv1=t_1*(1+.608f*h1[k1][c]),q0=qsm(ts,p0[c])*(sol?1:.98f),be=1,tvs=ts*(1+.608f*(ld?h1[k1][c]:q0));
    float conv=1.2f*cbr(g_/tv1*MAXF(tvs-tv1,0.f)*8.f*w);w=sqrtf(w2+conv*conv+.09f);float ri=g_*z1*(tv1-tvs)/(tv1*w*w),lm=flog(z1/zo+1),lh=flog(z1/zt+1),cn=.16f/(lm*lm),chn=.16f/(lm*lh);
    float rp=MAXF(ri,0.f),fs=1/(1+10*rp*(1+tail*rp)),cc=sqrtf(MAXF(-ri,0.f)*(z1/zo+1)),cm=cn*(ri>0?fs:1-9.4f*ri/(1+69.56f*cn*cc)),chh=chn*(ri>0?fs:1-9.4f*ri/(1+49.82f*chn*cc))*(ld?chl:ic?chi:chs),r=rho[k1][c],ga=r*chh*w;
    float cz=sl+cl*cosf(ha0+dha*c);cz=cz>0?cz:0;float su=GSW[o0+c]*cz;sun[c]=su;
    /* land and ice: heat balance of the skin, two Newton steps */
    float swn=su*(1-al[c]),q1=h1[k1][c],lam=ld?(sn>.4f?CLIPF(28/MAXF(swe[c],1.f),.8f,7.f)*GSN/.4f:skin*cgl*(1+z0m[c]*1.5f)):6.f*ick,wet=CLIPF((sm[c]-.08f)/.42f,.04f,1.f),rs=prs*(ld?1:0)*(1-sn)*(su>50?90.f/MAXF(veg[c]*.01f,.15f)/MINF(1.f,MAXF(.15f,(ts-268)/25)):600.f)/(wet*betl);be=sol&&q0>q1?1/(1+rs*chh*w):1;
    float lk=ic?lea*(1.02f-MINF(ice[c],1.f)):0,t_=ts;for(int it=0;it<2;it++){float q_=qsm(t_,p0[c]),a=t_>273.15f?4303.f/((t_-29.65f)*(t_-29.65f)):6148.f/((t_-.55f)*(t_-.55f)),Lh=sn>.4f?LV+LF:lv,t3=t_*t_*t_,f=swn+.98f*(GLW[o0+c]-SIGB*t3*t_)-ga*cp*(t_-t_1)-ga*be*Lh*(q_-q1)-lam*(t_-Tg1[c])-lk*(t_-271.35f),fp=3.92f*SIGB*t3+ga*cp+ga*be*Lh*q_*a+lam+lk;t_+=CLIPF(f/fp,-8.f,8.f);}
    int melt=(sn>.4f&&ld||ic)&&t_>273.15f;float me=(3.92f*SIGB*2.04e7f+ga*cp+lam)*(t_-273.15f)*d/LF*(ld?sn:0);me=melt?MINF(me,swe[c]):0;t_=melt?273.15f:t_;t_=sol?t_:ts;
    float gf=lam*(t_-Tg1[c]),kk=sn>.4f?2.f:7.f,f1=kk*(Tg1[c]-Tg2[c]),f2=2.4f*(Tg2[c]-Tg3[c]),f3=1.f*(Tg3[c]-td[c]),fz=Tg1[c]>271&&Tg1[c]<273.5f?1+8*sm[c]:1.f,C=1.4e6f+1.6e6f*sm[c];
    Tg1[c]+=ld?(gf-f1)*d/(C*.07f*fz):ic?(gf-1.5f*(Tg1[c]-271.4f))*d/6e5f:0;Tg2[c]+=ld?(f1-f2)*d/(C*.21f):0;Tg3[c]+=ld?(f2-f3)*d/(C*.72f):0;Ts[c]=t_;
    q0=sol?qsm(t_,p0[c]):q0;cdm[c]=r*cm*w;cdh[c]=ga;gb[c]=be*ga;q0s[c]=q0;H[c]=ga*(t_-t_1);E[c]=gb[c]*(q0-q1);us_[c]=w*sqrtf(cm);ts0[c]=t_;cux[c]=ux_;cuy[c]=uy_;TAX[o0+c]=cdm[c]*u_;TAY[o0+c]=cdm[c]*v_;
    float ev=E[c]*d,es=sn>.4f?MINF(MAXF(ev,0.f),swe[c]):0;swe[c]=ld?MAXF(swe[c]-me-es,0.f):swe[c];sm[c]=ld?CLIPF(sm[c]+(me-(MAXF(ev,0.f)-es))/smax,.03f,1.f):sm[c];
    /* the sea: warmed by the sun, cooled by wind and dry air, stirred by storms; in quiet weather it goes back to what was measured */
    float us3=us_[c]*us_[c]*us_[c]*4.3e-5f*PW(r/1.2f,1.5f),Fn=su*.93f+.97f*(GLW[o0+c]-SIGB*ts*ts*ts*ts)-ga*cp*(ts-t_1)-lv*E[c],s0=SST[o0+c],ds_=(Fn-40.f)/(4.1e6f*oml)*.5f-2*stir*us3/(2.2e-3f*oml*oml)*(us_[c]>.9f?1.f:0.f)+(s0-sst[c])/(12*86400.f);sst[c]=sol?sst[c]:CLIPF(sst[c]+ds_*d,s0-4.f,s0+2.f);
    /* screen level and 10 m wind from the same profile */
    float ust=MAXF(us_[c],.02f),tst_1=(t_1-t_)*chh*w/ust,il=CLIPF(.4f*g_*tst_1/(tv1*ust*ust),-.2f,.5f);
#define PSH(z_) (-5*CLIPF(z_*il,0.f,1.f)+2*flog((1+sqrtf(MAXF(1-16*z_*il,1.f)))*.5f))
    float f2_=(flog(2/zt+1)-PSH(2.f))/MAXF(flog(z1/zt+1)-PSH(z1),.1f);f2_=CLIPF(f2_,0.f,1.f);T2[o0+c]=t_+(t_1-t_)*f2_;Q2[o0+c]=sol?q1+E[c]/MAXF(ga,1e-6f)*(1-f2_):q0+(q1-q0)*f2_;
    float lo_=MINF(zo,.25f),pt_=il>0?5*MINF(10*il,1.f):0,pz=il>0?5*MINF(z1*il,1.f):0,f10=CLIPF((flog(10/lo_+1)+pt_)/MAXF(flog(z1/lo_+1)+pz,.1f),.1f,1.f)*(sol?(zo>.25f?.72f:.80f):1);U10[o0+c]=u_*f10+ux_;V10[o0+c]=v_*f10+uy_;}}
  PC(3) /* 4 turbulence: depth of the mixed layer, a profile for sunny or windy days, a local rule for calm layers and clouds; shallow clouds */
  {float tl[L][NC],qt[L][NC],Km[L][NC],Kh[L][NC],Kq[L][NC],N2[L][NC],wt0[NC],tvs[NC],rib[NC],b[L][NC],bh[L][NC],bq[L][NC],am[L][NC],cm_[L][NC],ah[L][NC],ch[L][NC],aq[L][NC],cq[L][NC];int done[NC];const float lam=P_LAM,shc=SHC,shh=SHH,cgr=CGR/4*6.5f,kbg=KBG;
   FK{float a=1/PIK[k];EACHC{tl[k][c]=t1[k][c]*a/pk0[c];qt[k][c]=h1[k][c];}}
   EACHC{float wt=H[c]/rho[k1][c]/pk0[c]+.608f*tl[k1][c]*E[c]/rho[k1][c],wss=cbr(us_[c]*us_[c]*us_[c]+.6f*.4f*g_/300*MAXF(wt,0.f)*500);wt0[c]=wt;tvs[c]=tl[k1][c]*(1+.608f*qt[k1][c])+(wt>0?MINF(7.8f*wt/MAXF(wss,.1f),2.f):0);done[c]=0;hpb[c]=z[k1][c];rib[c]=0;}
   for(int k=L-2;k>=KM;k--)EACHC{float du=u1[k][c]-u1[k1][c],dv=v1[k][c]-v1[k1][c],r=g_*(tl[k][c]*(1+.608f*qt[k][c])-tvs[c])*(z[k][c]-z[k1][c])/(tvs[c]*(du*du+dv*dv+100*us_[c]*us_[c]+.1f)),f=(.25f-rib[c])/MAXF(r-rib[c],1e-4f);float hn=r>.25f?z[k+1][c]+CLIPF(f,0.f,1.f)*(z[k][c]-z[k+1][c]):z[k][c];hpb[c]=done[c]?hpb[c]:hn;done[c]|=r>.25f;rib[c]=r;}
   for(int k=0;k<L-1;k++){const float f_=(SF[k]-.62f)/.12f,shf=f_<0?0:f_>1?1:f_;const float*qa=qc[k],*qb=qc[k+1];EACHC{float dz=z[k][c]-z[k+1][c],zz=zh[k+1][c],du=u1[k][c]-u1[k+1][c],dv=v1[k][c]-v1[k+1][c],s2=(du*du+dv*dv)/(dz*dz)+1e-7f,tm=.5f*(t1[k][c]+t1[k+1][c]),t0_=.5f*(tl[k][c]+tl[k+1][c]);
     float n=g_/t0_*((tl[k][c]*(1+.608f*qt[k][c])-tl[k+1][c]*(1+.608f*qt[k+1][c]))/dz);int cl=qa[c]>1e-5f&&qb[c]>1e-5f;float q_=.5f*(h1[k][c]+h1[k+1][c]),xl=lv*q_/(r_*tm),nm=g_*((1+xl)/(1+lv*lv*q_/(cp*rv*tm*tm))*((tl[k][c]-tl[k+1][c])/(t0_*dz)+lv/(cp*tm)*(h1[k][c]-h1[k+1][c])/dz)-(h1[k][c]+qa[c]-h1[k+1][c]-qb[c])/dz);n=cl?nm:n;
     float ri=n/s2,rp=MAXF(ri,0.f),l=.4f*zz/(1+.4f*zz/(zz<hpb[c]?lam:40.f)),f=ri>0?1/(1+10*rp*(1+8*rp)):sqrtf(1-16*CLIPF(ri,-50.f,0.f)),k0=l*l*sqrtf(s2)*f+(zz<200?kbg:.02f),pr=ri>0?1.f:.75f;
     float wt=wt0[c],y=CLIPF(zz/hpb[c],0.f,1.f),w3=MAXF(g_/300*wt*hpb[c],0.f),ws=cbr(us_[c]*us_[c]*us_[c]+2.8f*MINF(y,.1f)*w3),kn=wt>1e-4f&&zz<hpb[c]?.4f*ws*zz*(1-y)*(1-y):0.f,km=MINF(MAXF(k0,kn),600.f),kh=MINF(MAXF(k0/pr,kn*1.3f),600.f),r=(rho[k][c]*.5f+rho[k+1][c]*.5f)/dz;
     if(ENTM>0){/* over the sea: the top of the mixed layer eats into the calm, drier air above it: a fifth of the heat from the ground, and what the wind stirs (Hong and others 2006) */
      float top_=zz>=hpb[c]&&(k==L-2||zh[k+2][c]<hpb[c])&&wt>-.02f&&land[c]<.5f?1.f:0.f,dq_=MAXF(tl[k][c]*(1+.608f*qt[k][c])-tl[k+1][c]*(1+.608f*qt[k+1][c]),.15f),fl_=ENTM*(MAXF(wt,0.f)+5*us_[c]*us_[c]*us_[c]*300/(g_*MAXF(hpb[c],100.f))),ke=top_*MINF(fl_*dz/dq_,80.f);km=MAXF(km,ke);kh=MAXF(kh,ke);}
     int in=k+1<=shb[c]&&k>=sht[c]&&deep[c]<=0;float ks=in?shc*shf:0;Km[k][c]=(km+.5f*ks)*r;Kh[k][c]=(kh+shh*ks)*r;Kq[k][c]=(kh+ks)*r;N2[k][c]=kn>0?cgr*wt/MAXF(ws*hpb[c],50.f)*dz:0.f;}}
   for(int k=0;k<L;k++){const float w=d*GR/DS[k];const int a=k?k-1:0;const float ka_=k?1:0,kb_=k<L-1?1:0;EACHC{float g=w/p0[c],ka=ka_*Km[a][c],kb=k<L-1?Km[k][c]:cdm[c],ha=ka_*Kh[a][c],hb=k<L-1?Kh[k][c]:0,qa=ka_*Kq[a][c],qb=k<L-1?Kq[k][c]:0,cg=ha*N2[a][c]-(k<L-1?hb*N2[k][c]:0);
     b[k][c]=1+g*(ka+kb);am[k][c]=-g*ka;cm_[k][c]=-g*kb*kb_;bh[k][c]=1+g*(ha+hb);ah[k][c]=-g*ha;ch[k][c]=-g*hb;bq[k][c]=1+g*(qa+qb);aq[k][c]=-g*qa;cq[k][c]=-g*qb;float x=1/(PIK[k]*pk0[c]);tl[k][c]-=lv/cp*qc[k][c]*x+g*cg;qt[k][c]+=qc[k][c];}}
   {const float w=d*GR/DS[k1];EACHC{float g=w/p0[c];bh[k1][c]+=g*cdh[c];tl[k1][c]+=g*cdh[c]*ts0[c]/pk0[c];qt[k1][c]+=g*gb[c]*q0s[c];bq[k1][c]+=g*gb[c];u1[k1][c]+=g*cdm[c]*cux[c];v1[k1][c]+=g*cdm[c]*cuy[c];}}
   tri(am,b,cm_,u1);tri(am,b,cm_,v1);tri(ah,bh,ch,tl);tri(aq,bq,cq,qt);
   FK{float a=PIK[k];EACHC{h1[k][c]=MAXF(qt[k][c]-qc[k][c],1e-9f);qc[k][c]=MINF(qc[k][c],MAXF(qt[k][c],0.f));t1[k][c]=(tl[k][c]+lv/cp*qc[k][c]/(a*pk0[c]))*a*pk0[c];}}EACHC PBLH[o0+c]=hpb[c];}
  PC(4) if(GWD>0)gwave(p0,z,t1,u1,v1,SDZ+o0,BLF+o0,tst);
  PC(5) /* 5 cloud, rain and snow */
  float fr[NC],fs_[NC],fi[NC];EACHC{fr[c]=fs_[c]=fi[c]=0;}
  {const int ns=(int)(d/DTM_+.7)<1?1:(int)(d/DTM_+.7);const float e=d/ns,rhc=RHC,aut=P_AUT,evp=EVAP;for(int it_=0;it_<ns;it_++){float a_[NC],b_[NC],c_[NC];EACHC a_[c]=b_[c]=c_[c]=0;
   for(int k=0;k<L;k++){const float sf=SF[k],ds=DS[k]/GR,rc=sf>.9f?rhc+(1-rhc)*(sf-.9f)*10:rhc;float*Qr=QG[j][2][k]+i0,*Qs_=QG[j][3][k]+i0;if(SF[k]<.05)continue;
    {float mw=0,ms=-1;_Pragma("omp simd reduction(max:mw,ms)") for(int c=0;c<NC;c++){float t=t1[k][c],P=sf*p0[c],Q=qsm(t,P)*rc,x=qc[k][c]+Qr[c]+Qs_[c]+(a_[c]+b_[c]+c_[c]),y=h1[k][c]-Q;mw=MAXF(mw,x);ms=MAXF(ms,y);}if(mw<1e-9f&&ms<0){EACHC qc[k][c]=Qr[c]=Qs_[c]=0;continue;}}/* nothing here and nothing to come */
    EACHC{float t=t1[k][c],P=sf*p0[c],r=rho[k][c],q=h1[k][c],w=qc[k][c],ra=Qr[c],s=Qs_[c],m=ds*p0[c],sq=sqrtf(1.2f/r);
      float ro=r*ra+1e-9f,vr=36.34f*PW(ro*1e-3f,.1364f)*sq,vs=1.05f*PW(r*s*1e3f+1e-3f,.08f)*PW(1.2f/r,.35f);vr=MINF(vr,9.5f);float x=e*vr*r/m;ra=(ra+a_[c]*e/m)/(1+x);a_[c]=ra*x*m/e;x=e*vs*r/m;s=(s+b_[c]*e/m)/(1+x);b_[c]=s*x*m/e;
      float fl=fliq(t),vi=.35f*(1-fl);x=e*vi*r/m;w=(w+c_[c]*e/m)/(1+x);c_[c]=w*x*m/e;
      float Lh=lv+(1-fl)*LF,mx=e*4.2e-3f;{float Qs=rc*qsm(t,P),g=1+Lh*Lh*Qs/(cp*rv*t*t),y=(q-Qs)/g;y=CLIPF(y,-w,mx*cp/Lh);mx-=MAXF(y,0.f)*Lh/cp;q-=y;w+=y;t+=Lh/cp*y;Qs=rc*qsm(t,P);g=1+Lh*Lh*Qs/(cp*rv*t*t);y=(q-Qs)/g;y=CLIPF(y,-w,mx*cp/Lh);q-=y;w+=y;t+=Lh/cp*y;}
      float Qw=qsw(t,P),Qi=qsi(t,P),li=w*fl,ii=w-li,y;
      y=MINF(e*1.2e-3f*MAXF(li-4e-4f*(rc<.99f?.5f:1.f),0.f),li);li-=y;ra+=y;float c0=(t>258?1.f:.6f)*1e-3f*aut;y=MINF(e*c0*MAXF(ii-5e-5f,0.f),ii);ii-=y;s+=y;
      float r8=PW(r*ra+1e-12f,.875f);y=li*(1-fexp(-e*4.18f*r8*sq));li-=y;ra+=y;float cold=t<273.15f?1.f:0.f,sw=PW(r*s+1e-12f,.8f);y=li*(1-fexp(-e*6.f*sw*sq))*cold;li-=y;s+=y;t+=LF/cp*y;y=ii*(1-fexp(-e*1.5f*sw*sq));ii-=y;s+=y;
      float n0=2e6f*fexp(.12f*CLIPF(273.15f-t,0.f,35.f)),lm=sqrtf(sqrtf(314.16f*n0/(r*s+1e-9f))),l2=1/lm,ka=.024f+7e-5f*(t-273.15f),dv=2.2e-5f*(1e5f/P),ls=lv+LF,ve=.65f*l2*l2+.3696f*sqrtf(11.7f*sq/1.4e-5f)*1.13f*PW(l2,2.21f);
      float ab=ls*ls/(ka*rv*t*t)+1/(r*Qi*dv),rate=12.566f*n0/(r*ab)*ve*(s>1e-9f?1.f:0.f);y=(q/Qi-1)*rate*e;float cap=(q-Qi)/(1+ls*ls*Qi/(cp*rv*t*t)),ya=MINF(y,.8f*cap),yb=MAXF(MAXF(y,cap),-s);y=q>Qi?ya:yb;y=t<273.15f||q<Qi?y:0;q-=y;s+=y;t+=ls/cp*y;
      y=t<263?MAXF(.12f*(q-1.02f*Qi),0.f)*e/600:0;q-=y;ii+=y;t+=ls/cp*y;
      float tw=ka*(t-273.15f)+lv*dv*r*(q-380.f/P);y=MAXF(tw,0.f)*6.2832f*n0/(r*LF)*ve*e*(t>273.15f?1.f:0.f);y=MINF(MINF(y,s),MAXF(t-273.15f,0.f)*cp/LF);s-=y;ra+=y;t-=LF/cp*y;
      Qw=qsw(t,P);float rq=r*ra*1e-3f+1e-15f,ev=evp*(1.6f+124.9f*PW(rq,.2046f))*PW(rq,.525f)/(2.55e8f/(P*Qw)+5.4e5f)*(Qw-q)/(1e-3f*r*Qw)*e;ev=q<Qw?ev:0;ev=MINF(MINF(ev,ra),.7f*MAXF(Qw-q,0.f)/(1+lv*lv*Qw/(cp*rv*t*t)));ra-=ev;q+=ev;t-=lv/cp*ev;
      y=ra*(1-fexp(-e*MAXF(268-t,0.f)*4e-4f));ra-=y;s+=y;t+=LF/cp*y;t1[k][c]=t;h1[k][c]=q;qc[k][c]=li+ii;Qr[c]=ra;Qs_[c]=s;}}
   EACHC{fr[c]+=a_[c]*e;fs_[c]+=b_[c]*e;fi[c]+=c_[c]*e;}}}
  PC(6) /* 6 what reaches the ground: melting and refreezing on the way down, from the warm and cold parts of the column (after Bourgouin 2000) */
  {float pa[NC],na[NC],pt_[NC];int st[NC];EACHC{pa[c]=na[c]=pt_[c]=0;st[c]=T2[o0+c]>273.15f?0:1;}
   for(int k=L-1;k>=0&&SF[k]>.45;k--){const float dl=k<L-1?log(SF[k+1]/SF[k]):log(1/SF[k]);EACHC{float x=r_*(t1[k][c]-273.15f)*dl;int w=x>0;
     /* 0 warm ground layer, 1 cold ground layer, 2 cold above a warm ground layer, 3 warm layer aloft over cold ground, 4 above it */
     int s=st[c];s=s==0&&!w?2:s==1&&w?3:s==3&&!w?4:s;pt_[c]+=s==0?x:0;na[c]+=s==1?-x:0;pa[c]+=s==3||s==2&&w?MAXF(x,0.f):0;st[c]=s;}}
   const float smx=SMAX;float*rr=RAIN+o0,*sr=SNOWR+o0,*lr=SLEETR+o0,*zr=FZRAR+o0;EACHC{float P=crain[c]+fr[c]+fs_[c]+fi[c],sn=0,sl=0,fz=0;int cold=T2[o0+c]<=273.15f;float a=pa[c],n=na[c],hi=66+.66f*a,lo=46+.66f*a,ice_=CLIPF((n-lo)/(hi-lo),0.f,1.f),s1=CLIPF((5-a)/3,0.f,1.f),s0=CLIPF((13.2f-pt_[c])/7.6f,0.f,1.f)*(a<2?1.f:0.f);
     sn=cold?s1:s0;sl=cold?(1-s1)*ice_:0;fz=cold?(1-s1)*(1-ice_):0;rr[c]=P/d;sr[c]=P*sn/d;lr[c]=P*sl/d;zr[c]=P*fz/d;int ld=land[c]>.5f;float ac=P*(sn+sl);int st_=ld&&ts0[c]<274.f;swe[c]+=st_?ac:0;sm[c]=ld?CLIPF(sm[c]+(st_?P-ac:P)*(1-sm[c]*sm[c])/smx,.03f,1.f):sm[c];FOG[o0+c]=qc[k1][c];}}
  PC(7) const float it=1/d;FK{const float*q=o[3*L+k]+i0;float*a=pt+(size_t)k*NLON+i0,*b=a+(size_t)L*NLON,*e=b+(size_t)L*NLON,*f=e+(size_t)L*NLON,*Qc=QG[j][1][k]+i0;EACHC{a[c]=(u1[k][c]-uu[k][c])*it;b[c]=(v1[k][c]-vv[k][c])*it;e[c]=(t1[k][c]-t[k][c])*it;f[c]=(h1[k][c]-q[c])*it;Qc[c]=qc[k][c];}}}
/* OLF dynamics: two-time-level semi-implicit semi-Lagrangian. The air is followed back along its path over one step, so the step is not
   limited by the wind. Moisture and clouds stay on the grid and never go through the waves. Spectral: vorticity, divergence, virtual temperature, log surface pressure. */
typedef float v8 __attribute__((vector_size(32)));typedef int i8 __attribute__((vector_size(32)));typedef float v4 __attribute__((vector_size(16)));
#define SV (3*L+1)
typedef float Sp[NS][2][SV+((16-SV%16)%16)];
#define P3 (3*L)
static Sp*X;
#define FP UP(6*LL+4,32)
#define GP UP(3*LL+1,32)
static float*FF;
#define HX 2
#define HY 2
#define NXX (NLON+2*HX+2)
#define SI(j,k,i) ((((size_t)(j)+HY)*L+(k))*NXX+(i)+HX)
static v8*SS;static v4*VS;
#define NQ 4
typedef _Float16 hf;/* half-size numbers for what is only carried from one step to the next */
#define NSC 1024.f
#define WSC 65536.f
static hf (*NN)[3][L][NLON],(*VN)[3][L][NLON];
static float PGX[G2],PGY[G2],LNP[G2],LPH[G2];static double EPS;static const double TB=300;
static int first=1,massfree;static double mass0;
#define FO(a,k) (g+(size_t)((a)*LL+(k))*NLON)
static void synth(void){
#pragma omp parallel for schedule(dynamic,2)
  for(int m=0;m<=NT;m++){static __thread float*S,*Gs;if(!S){S=al(4*(size_t)(NT+3)*2*FP);Gs=al(4*(size_t)(NT+4)*2*LL);}memset(S,0,4*(size_t)(NT+2-m)*2*FP);memset(Gs,0,4*(size_t)(NT+3-m)*2*LL);
    for(int n=m;n<=NT;n++)for(int c=0;c<2;c++){const float*x=(*X)[ID(m,n)][c];float*o=Gs+((size_t)(n-m)*2+c)*LL;double a=phs[ID(m,n)][c];for(int k=L-1;k>=0;k--){o[k]=a+R*AL[k]*x[T_+k];a+=R*LR[k]*x[T_+k];}}
    for(int n=m;n<=NT+1;n++){float*o=S+(size_t)(n-m)*2*FP;double e0=EP[m][n],e1=EP[m][n+1];for(int c=0;c<2;c++){float*r=o+c*FP;double sg=c?1:-1;
        const float*x=n<=NT?(*X)[ID(m,n)][c]:0,*y=n<=NT?(*X)[ID(m,n)][!c]:0,*up=n+1<=NT?(*X)[ID(m,n+1)][c]:0,*dn=n>m?(*X)[ID(m,n-1)][c]:0;const float*gy=Gs+((size_t)(n-m)*2+!c)*LL,*gu=Gs+((size_t)(n+1-m)*2+c)*LL,*gd=n>m?Gs+((size_t)(n-1-m)*2+c)*LL:0;
        float li=n?A/(n*(n+1.)):0,lu=A/((n+1.)*(n+2.))*(n+2)*e1,ld=n>1?A/((n-1.)*n)*(n-1)*e0:0,mz=sg*m/A,hu=(n+2)*e1/A,hd=(n-1)*e0/A,ml=sg*m*li;
        if(x){for(int k=0;k<L;k++){r[k]=-ml*y[D_+k];r[LL+k]=-ml*y[Z_+k];r[2*LL+k]=x[T_+k];r[3*LL+k]=x[D_+k];r[4*LL+k]=mz*gy[k];}r[6*LL]=x[P3];r[6*LL+2]=mz*y[P3];}
        if(up){for(int k=0;k<L;k++){r[k]+=lu*up[Z_+k];r[LL+k]-=lu*up[D_+k];r[5*LL+k]+=hu*gu[k];}r[6*LL+3]+=hu*up[P3];}
        if(dn){for(int k=0;k<L;k++){r[k]-=ld*dn[Z_+k];r[LL+k]+=ld*dn[D_+k];r[5*LL+k]-=hd*gd[k];}r[6*LL+3]-=hd*dn[P3];}}}
    leginv(m,S,FP,FF);}}
static double tP[4];
/* first half of a step, one row: fields at the present time, physics, and the bundle that is carried along the path */
static void rowA(int j){static __thread float*g,*pt;static __thread float(*o)[NLON];if(!g){g=al(4*(size_t)FP*NLON);pt=al(4*(size_t)4*L*NLON);o=al(4*(size_t)NV*NLON);}
  rowinv(FF+(size_t)j*NM*2*FP,FP,g,FP);const float ic=1/cs[j],r_=R,kap=KAP,a1=.5*(1-EPS)*dt,h=.5*dt,t0=T0,cor=2*OM*A*cs[j],kt=KAP*T0,rt0=R*T0,rtb=1/(R*TB),dt_=dt;size_t j0=(size_t)j*NLON;
  float*restrict gP=FO(6,0),*restrict gPx=FO(6,2),*restrict gPy=FO(6,3);const float*restrict px=PGX+j0,*restrict py=PGY+j0;memcpy(LNP+j0,gP,4*NLON);
  for(int k=0;k<L;k++){memcpy(o[k],FO(0,k),4*NLON);memcpy(o[L+k],FO(1,k),4*NLON);memcpy(o[3*L+k],QG[j][0][k],4*NLON);const float*restrict tv=FO(2,k),*restrict q=QG[j][0][k];float*restrict t=o[2*L+k];for(int i=0;i<NLON;i++)t[i]=tv[i]/(1+.608f*q[i]);}memcpy(o[4*L],gP,4*NLON);
  if(physOn==2)for(int i=0;i<NLON;i+=NC)phys2(j,i,o,pt,dt);else if(physOn)for(int i=0;i<NLON;i+=NC)phys(j,i,o,pt,dt);else memset(pt,0,4*(size_t)4*L*NLON);
  for(int i=0;i<NLON;i++){gPx[i]*=ic;gPy[i]*=ic;}
  static __thread float C[L][NLON],S[L+1][NLON],vg[L][NLON],Dg[L+1][NLON];
  memset(S[0],0,4*NLON);memset(Dg[0],0,4*NLON);for(int k=0;k<L;k++){const float*restrict U=FO(0,k),*restrict V=FO(1,k),*restrict D=FO(3,k);float ds=DS[k];for(int i=0;i<NLON;i++){vg[k][i]=(U[i]*gPx[i]+V[i]*gPy[i])*ic;C[k][i]=D[i]+vg[k][i];S[k+1][i]=S[k][i]+C[k][i]*ds;Dg[k+1][i]=Dg[k][i]+D[i]*ds;}}
  for(int k=0;k<L;k++){const float*restrict U=FO(0,k),*restrict V=FO(1,k),*restrict T=FO(2,k),*restrict D=FO(3,k),*restrict GX=FO(4,k),*restrict GY=FO(5,k),*restrict q=QG[j][0][k],*restrict q1=QG[j][1][k],*restrict q2=QG[j][2][k],*restrict q3=QG[j][3][k],*restrict pu=pt+(size_t)k*NLON,*restrict pv=pt+(size_t)(L+k)*NLON,*restrict pT=pt+(size_t)(2*L+k)*NLON,*restrict pq=pt+(size_t)(3*L+k)*NLON;
    hf*restrict nu=NN[j][0][k],*restrict nv=NN[j][1][k],*restrict nt=NN[j][2][k],*restrict wu=VN[j][0][k],*restrict wv=VN[j][1][k],*restrict ww=VN[j][2][k];v8*restrict s=SS+SI(j,k,0);v4*restrict w=VS+SI(j,k,0);
    const float ids=1/DS[k],lr=LR[k],ald=AL[k]*DS[k],s0=SH[k],s1=SH[k+1];const int f1=first;
    for(int i=0;i<NLON;i++){float u=U[i]*ic,v=V[i]*ic,Tv=T[i],om=vg[k][i]-(lr*S[k][i]+ald*C[k][i])*ids,LT=-kt*(lr*Dg[k][i]*ids+ald*D[i]*ids);
      float a=-px[i]-r_*(Tv-t0)*gPx[i],b=-py[i]-r_*(Tv-t0)*gPy[i],c=kap*Tv*om-LT,wd=.5f*((k?s0*S[L][i]-S[k][i]:0)+(k<L-1?s1*S[L][i]-S[k+1][i]:0));
      const float isc=1/NSC,iws=1/WSC;float ao=f1?a:(float)nu[i]*isc,bo=f1?b:(float)nv[i]*isc,co=f1?c:(float)nt[i]*isc,uo=f1?u:(float)wu[i],vo=f1?v:(float)wv[i],wo=f1?wd:(float)ww[i]*iws,np=(u*px[i]+v*py[i])*rtb,npo=(uo*px[i]+vo*py[i])*rtb;
      float Lu=-(GX[i]*ic-px[i])-rt0*gPx[i],Lv=-(GY[i]*ic-py[i])-rt0*gPy[i],qn=q[i]+dt_*pq[i],tn=(Tv/(1+.608f*q[i])+dt_*pT[i])*(1+.608f*qn);
      s[i]=(v8){u+cor+dt_*pu[i]+a1*Lu+h*(2*a-ao),v+dt_*pv[i]+a1*Lv+h*(2*b-bo),tn+a1*LT+h*(2*c-co),gP[i]+PHs[j0+i]*rtb-a1*Dg[L][i]+h*(2*np-npo),qn,q1[i],q2[i],q3[i]};
      w[i]=(v4){2*u-uo,2*v-vo,2*wd-wo,0};nu[i]=a*NSC;nv[i]=b*NSC;nt[i]=c*NSC;wu[i]=u;wv[i]=v;ww[i]=wd*WSC;}
    for(int i=0;i<HX;i++){s[-1-i]=s[NLON-1-i];w[-1-i]=w[NLON-1-i];}for(int i=0;i<HX+2;i++){s[NLON+i]=s[i];w[NLON+i]=w[i];}}}
static void poles(void){const v8 sg={-1,-1,1,1,1,1,1,1};const v4 sw={-1,-1,1,1};for(int r=0;r<HY;r++)for(int e=0;e<2;e++){int a=e?NLAT+r:-1-r,b=e?NLAT-1-r:r;
#pragma omp parallel for
    for(int k=0;k<L;k++)for(int i=-HX;i<NLON+HX+2;i++){int c=((i+NLON/2)%NLON+NLON)%NLON;SS[SI(a,k,i)]=SS[SI(b,k,c)]*sg;VS[SI(a,k,i)]=VS[SI(b,k,c)]*sw;}}}
static float LATH[NLAT+2*HY+2],WYD[NLAT+4][4];static int KTAB[4097];static float WZD[L][4];
static void slset(void){for(int j=0;j<NLAT;j++)LATH[j+HY]=asin(mu[j]);for(int r=0;r<HY;r++){LATH[HY-1-r]=M_PI-LATH[HY+r];LATH[NLAT+HY+r]=-M_PI-LATH[NLAT+HY-1-r];}
  for(int j=-1;j<NLAT;j++){const float*x=LATH+HY+j-1;for(int a=0;a<4;a++){double p=1;if(j-1<-HY||j+2>NLAT+HY-1)p=1;else for(int b=0;b<4;b++)if(b!=a)p*=x[a]-x[b];WYD[j+1][a]=1/p;}}
  for(int s=0;s<=4096;s++){int k=0;while(k<L-2&&SF[k+1]<=s/4096.)k++;KTAB[s]=k;}
  for(int k=0;k<L-1;k++)for(int a=0;a<4;a++){double p=1;if(k>0&&k<L-2)for(int b=0;b<4;b++)if(b!=a)p*=SF[k-1+a]-SF[k-1+b];WZD[k][a]=1/p;}}
static inline __attribute__((always_inline)) float fatan2(float y,float x){float ax=fabsf(x),ay=fabsf(y),mx=ax>ay?ax:ay,mn=ax>ay?ay:ax,t=mn/(mx+1e-30f);int big=t>.41421356f;float u=big?(t-1)/(t+1):t,z=u*u,p=u+u*z*(-3.33329491539e-1f+z*(1.99777106478e-1f+z*(-1.38776856032e-1f+z*8.05374449538e-2f)));p=big?p+.785398163f:p;p=ay>ax?1.57079633f-p:p;p=x<0?3.14159265f-p:p;return y<0?-p:p;}
static double QT[2][3];static int NIT=2;
/* second half: where did the air come from, and what does it bring */
static void rowB(int j){static __thread float*g;if(!g)g=al(4*(size_t)GP*NLON);const float sA=mu[j],cA=cs[j],h=.5*dt,da=dt/A,cor=2*OM*A*cs[j],idl=NLON/(2*M_PI),ila=(NLAT+.5)/M_PI,rtb=1/(R*TB),laA=asin(mu[j]);const float*px=PGX+(size_t)j*NLON,*py=PGY+(size_t)j*NLON;
  float*restrict gp=FO(3,0);memset(gp,0,4*NLON);
  for(int k=0;k<L;k++){static __thread float uA[NLON],vA[NLON],wA[NLON];{const hf*a=VN[j][0][k],*b=VN[j][1][k],*c=VN[j][2][k];for(int i=0;i<NLON;i++){uA[i]=a[i];vA[i]=b[i];wA[i]=c[i]*(1/WSC);}}static __thread float ub[NLON],vb[NLON],wb[NLON],fx[NLON],fy[NLON],fz[NLON],pp[NLON],qq[NLON];static __thread int ix[NLON],jy[NLON],kz[NLON];
    unsigned long long q0_=__rdtsc();memcpy(ub,uA,4*NLON);memcpy(vb,vA,4*NLON);memcpy(wb,wA,4*NLON);const float sk=SF[k],s0=SF[0],s1=SF[L-1];
    for(int it=0;it<NIT;it++){
#pragma omp simd
      for(int i=0;i<NLON;i++){float u=ub[i]*da,v=vb[i]*da,t2=u*u+v*v,ct=1-t2*.5f*(1-t2/12),sc=1-t2/6,XX=cA*ct+sA*v*sc,Y=-u*sc,Z=sA*ct-cA*v*sc,cD=sqrtf(XX*XX+Y*Y)+1e-9f,dl=fatan2(Y,XX),ph=fatan2(Z,cD),co=XX/cD,si=-Y/cD,den=1/(1+ct);
        pp[i]=(cA*cD+(1+sA*Z)*co)*den;qq[i]=(sA+Z)*si*den;float x=i+dl*idl,xf=floorf(x);fx[i]=x-xf;int ii=(int)xf;ii=ii<0?ii+NLON:ii;ix[i]=ii>=NLON?ii-NLON:ii;
        fy[i]=ph;float y=((float)M_PI_2-ph)*ila-.75f;jy[i]=(int)floorf(y);float s=sk-dt*wb[i];s=s<s0?s0:s>s1?s1:s;fz[i]=s;kz[i]=(int)(s*4096);}
      for(int i=0;i<NLON;i++){int jj=jy[i];if(jj>=NLAT)jj=NLAT-1;if(fy[i]>LATH[HY+jj])jj--;else if(fy[i]<=LATH[HY+jj+1])jj++;if(jj<-1)jj=-1;if(jj>NLAT-1)jj=NLAT-1;jy[i]=jj;int kk=KTAB[kz[i]];if(kk<L-2&&fz[i]>=SF[kk+1])kk++;kz[i]=kk;}
      if(it<NIT-1){for(int i=0;i<NLON;i++){int jj=jy[i],kk=kz[i];const v4*a=VS+SI(jj,kk,ix[i]);float y=(LATH[HY+jj]-fy[i])/(LATH[HY+jj]-LATH[HY+jj+1]),z=(fz[i]-(float)SF[kk])/(float)(SF[kk+1]-SF[kk]),x=fx[i];const v4*b=a+NXX,*c=a+(size_t)L*NXX,*d=c+NXX;
          v4 r=((a[0]*(1-x)+a[1]*x)*(1-y)+(c[0]*(1-x)+c[1]*x)*y)*(1-z)+((b[0]*(1-x)+b[1]*x)*(1-y)+(d[0]*(1-x)+d[1]*x)*y)*z;ub[i]=.5f*(uA[i]+pp[i]*r[0]+qq[i]*r[1]);vb[i]=.5f*(vA[i]-qq[i]*r[0]+pp[i]*r[1]);wb[i]=.5f*(wA[i]+r[2]);}}}
    unsigned long long q1_=__rdtsc();QT[omp_get_thread_num()&1][0]+=q1_-q0_;float*restrict ru=FO(0,k),*restrict rv=FO(1,k),*restrict rT=FO(2,k),*restrict q0=QG[j][0][k],*restrict q1=QG[j][1][k],*restrict q2=QG[j][2][k],*restrict q3=QG[j][3][k];static __thread float nu[NLON],nv[NLON],nt[NLON];{const hf*a=NN[j][0][k],*b=NN[j][1][k],*c=NN[j][2][k];for(int i=0;i<NLON;i++){nu[i]=a[i]*(1/NSC);nv[i]=b[i]*(1/NSC);nt[i]=c[i]*(1/NSC);}}const float ds=DS[k],ic=1/cA;const size_t R1=(size_t)L*NXX;const i8 mk={0,0,0,0,-1,-1,-1,-1};
    for(int i=0;i<NLON;i++){int jj=jy[i],kk=kz[i];const v8*a=SS+SI(jj,kk,ix[i]);if(i+8<NLON)__builtin_prefetch(SS+SI(jy[i+8],kz[i+8],ix[i+8]));float x=fx[i],ph=fy[i],s=fz[i];
      float xm=x+1,x1=1-x,x2=2-x,c0=-x*x1*x2*(1/6.f),c1=xm*x1*x2*.5f,c2_=xm*x*x2*.5f,c3=-xm*x*x1*(1/6.f);
      const float*la=LATH+HY+jj-1,*wd=WYD[jj+1];float d0=ph-la[0],d1=ph-la[1],d2=ph-la[2],d3=ph-la[3],y0=d1*d2*d3*wd[0],y1=d0*d2*d3*wd[1],y2=d0*d1*d3*wd[2],y3=d0*d1*d2*wd[3],yl=d1/(la[2]-la[1]);
#define CUB(p) ((p)[-1]*c0+(p)[0]*c1+(p)[1]*c2_+(p)[2]*c3)
#define LIN(p) ((p)[0]*x1+(p)[1]*x)
#ifdef __AVX__
#define MN(a,b) ((v8)__builtin_ia32_minps256(a,b))
#define MX(a,b) ((v8)__builtin_ia32_maxps256(a,b))
#else
#define PICK_(m,a,b) ((v8)(((m)&(i8)(a))|(~(m)&(i8)(b))))
#define MN(a,b) ({v8 a_=(a),b_=(b);PICK_((i8)(a_<b_),a_,b_);})
#define MX(a,b) ({v8 a_=(a),b_=(b);PICK_((i8)(a_>b_),a_,b_);})
#endif
#define PLANE(p) (LIN((p)-R1)*y0+CUB(p)*y1+CUB((p)+R1)*y2+LIN((p)+2*R1)*y3)
      const v8*b=a+NXX;v8 A0=PLANE(a),B0=PLANE(b),r;float z=(s-(float)SF[kk])/(float)(SF[kk+1]-SF[kk]);
      if(kk>0&&kk<L-2){const float*wz=WZD[kk];float e0=s-(float)SF[kk-1],e1=s-(float)SF[kk],e2=s-(float)SF[kk+1],e3=s-(float)SF[kk+2];const v8*m=a-NXX,*n=b+NXX;
        r=(LIN(m)*(1-yl)+LIN(m+R1)*yl)*(e1*e2*e3*wz[0])+A0*(e0*e2*e3*wz[1])+B0*(e0*e1*e3*wz[2])+(LIN(n)*(1-yl)+LIN(n+R1)*yl)*(e0*e1*e2*wz[3]);}
      else r=A0*(1-z)+B0*z;
      v8 mn=MN(MN(MN(a[0],a[1]),MN(a[R1],a[R1+1])),MN(MN(b[0],b[1]),MN(b[R1],b[R1+1]))),mx=MX(MX(MX(a[0],a[1]),MX(a[R1],a[R1+1])),MX(MX(b[0],b[1]),MX(b[R1],b[R1+1])));v8 cl=MN(MX(r,mn),mx);r=(v8)(((i8)cl&mk)|((i8)r&~mk));
      float u=pp[i]*r[0]+qq[i]*r[1],v=-qq[i]*r[0]+pp[i]*r[1];ru[i]=(u-cor+h*nu[i])*ic;rv[i]=(v+h*nv[i])*ic;rT[i]=r[2]+h*nt[i];gp[i]+=ds*(r[3]+h*rtb*(uA[i]*px[i]+vA[i]*py[i]));q0[i]=r[4]<1e-9f?1e-9f:r[4];q1[i]=r[5]<0?0:r[5];q2[i]=r[6]<0?0:r[6];q3[i]=r[7]<0?0:r[7];}QT[omp_get_thread_num()&1][1]+=__rdtsc()-q1_;}
  rowfwd(g,FF+(size_t)j*NM*2*GP,GP,GP);}
#define GH(f,k) ((d?hd*d[(f)*LL+(k)]:0)-hu*u[(f)*LL+(k)])
static void solve(double dm){const double b=.5*(1+EPS)*dt,N=NT*(NT+1.),irt=1/(R*TB);
#pragma omp parallel for schedule(dynamic,2)
  for(int m=0;m<=NT;m++){static __thread float*S;if(!S)S=al(4*(size_t)(NT+3)*2*GP);legfwd(m,FF,GP,S);
    for(int n=m;n<=NT;n++){int s=ID(m,n);double c=n*(n+1.)/A/A,hu=n*EP[m][n+1]/A,hd=(n+1)*EP[m][n]/A,ma=m/A,x1=n*(n+1.)/N,x2=x1*x1;
      for(int ri=0;ri<2;ri++){double sg=ri?1:-1;const float*o=S+(size_t)(n-m)*2*GP,*x=o+ri*GP,*y=o+(!ri)*GP,*u=x+2*GP,*d=n>m?x-2*GP:0;float*r=(*X)[s][ri];double rh[L],D2[L],Tn[L];double Pn=x[3*LL]-phs[s][ri]*irt;
        double a=0;for(int k=L-1;k>=0;k--){double t=x[2*LL+k];rh[k]=(s?sg*ma*y[k]-GH(1,k):0)+b*c*(a+R*AL[k]*t+R*T0*Pn);a+=R*LR[k]*t;}
        memset(D2,0,sizeof D2);for(int l=0;l<L;l++){const double*M=INV+((size_t)n*L+l)*L;double e=rh[l];for(int k=0;k<L;k++)D2[k]+=M[k]*e;}
        a=0;double sm=0;for(int k=0;k<L;k++){Tn[k]=x[2*LL+k]-b*KAP*T0*(LR[k]/DS[k]*a+AL[k]*D2[k]);a+=DS[k]*D2[k];}Pn-=b*a;(void)sm;
        for(int k=0;k<L;k++){double q=x2*x2*K8*dt,q2=x2*dt/(6*3600.),sp=SF[k]<.02?q2*6:SF[k]<.045?q2*2:0;r[Z_+k]=s?(sg*ma*y[LL+k]+GH(0,k))/(1+q+sp):0;r[D_+k]=s?D2[k]/(1+3*q+sp):0;r[T_+k]=Tn[k]/(1+q+sp);}r[P3]=Pn;}}}
  (*X)[0][0][P3]+=dm*sqrt(2.);}
static double glob(void){double m=0;
#pragma omp parallel for reduction(+:m)
  for(int j=0;j<NLAT;j++)for(int i=0;i<NLON;i++)m+=wt[j]*exp(LNP[(size_t)j*NLON+i]);return m/(2*NLON);}
#include <omp.h>
static void step1(void){double t0=omp_get_wtime(),t;
#define TK(k) t=omp_get_wtime();tP[k]+=t-t0;t0=t;
  synth();TK(0)
#pragma omp parallel for schedule(dynamic,2)
  for(int j=0;j<NLAT;j++)rowA(j);
  TK(1) poles();double m=glob();if(first||massfree)mass0=m;
#pragma omp parallel for schedule(dynamic,2)
  for(int j=0;j<NLAT;j++)rowB(j);
  TK(2) solve(log(mass0/m));TK(3) first=0;}
/* ---- files ---- */
static void rd(FILE*f,float*g,size_t n){if(fread(g,4,n,f)!=n){fprintf(stderr,"short input\n");exit(2);}}
/* grid values -> waves: u, v, virtual temperature on layers, one flat field */
static void anal(const float*u,const float*v,const float*T,const float*q,const float*p,Sp*Y){
#pragma omp parallel for schedule(static)
  for(int j=0;j<NLAT;j++){static __thread float*g;if(!g)g=al(4*(size_t)GP*NLON);float ic=1/cs[j];for(int k=0;k<L;k++){size_t o=((size_t)k*NLAT+j)*NLON;for(int i=0;i<NLON;i++){FO(0,k)[i]=u[o+i]*ic;FO(1,k)[i]=v[o+i]*ic;FO(2,k)[i]=T[o+i]*(1+.608f*q[o+i]);}}memcpy(FO(3,0),p+(size_t)j*NLON,4*NLON);rowfwd(g,FF+(size_t)j*NM*2*GP,GP,GP);}
#pragma omp parallel for schedule(dynamic,2)
  for(int m=0;m<=NT;m++){static __thread float*S;if(!S)S=al(4*(size_t)(NT+3)*2*GP);legfwd(m,FF,GP,S);for(int n=m;n<=NT;n++){int s=ID(m,n);const float*o=S+(size_t)(n-m)*2*GP;double hu=n*EP[m][n+1]/A,hd=(n+1)*EP[m][n]/A,ma=m/A;
      for(int ri=0;ri<2;ri++){double sg=ri?1:-1;const float*x=o+ri*GP,*y=o+(!ri)*GP,*u=x+2*GP,*d=n>m?x-2*GP:0;float*r=(*Y)[s][ri];for(int k=0;k<L;k++){r[Z_+k]=s?sg*ma*y[LL+k]+GH(0,k):0;r[D_+k]=s?sg*ma*y[k]-GH(1,k):0;r[T_+k]=x[2*LL+k];}r[P3]=x[3*LL];}}}}
static void grid(int what,float*o){ /* one kind of field from the waves, all layers, rows of all layers together: 0 u, 1 v, 2 T */
#pragma omp parallel for schedule(static)
  for(int j=0;j<NLAT;j++){static __thread float*g;if(!g)g=al(4*(size_t)FP*NLON);rowinv(FF+(size_t)j*NM*2*FP,FP,g,FP);float ic=1/cs[j];for(int k=0;k<L;k++){const float*a=FO(what,k),*q=QG[j][0][k];float*b=o+((size_t)k*NLAT+j)*NLON;if(what<2)for(int i=0;i<NLON;i++)b[i]=a[i]*ic;else for(int i=0;i<NLON;i++)b[i]=a[i]/(1+.608f*q[i]);}if(what==2)memcpy(LNP+(size_t)j*NLON,FO(6,0),4*NLON);}}
static float SNA[G2],SLA[G2],FZA[G2];
#define SJ 384
#define SNI 768
static float*ZSO;/* ground of the 32-mile grid, for results on that grid */
static void put(FILE*f,const float*a,int lp){ /* one field, on the 32-mile grid if the run is finer */
  if(NLON!=2*SNI||!ZSO){fwrite(a,4,G2,f);return;}static float o[SJ*SNI];
  for(int j=0;j<SJ;j++)for(int i=0;i<SNI;i++){float s=0;for(int r=0;r<2;r++){const float*q=a+(size_t)(2*j+r)*NLON,*h=PHs+(size_t)(2*j+r)*NLON;int m=(2*i+NLON-1)%NLON,p=2*i+1;if(lp){float z=ZSO[(size_t)j*SNI+i];
#define LV_(k) (q[k]+(h[k]-z)/(287.04f*(T2[(size_t)(2*j+r)*NLON+k]+.00325f*(h[k]-z)/9.8f)))
          s+=.125f*(LV_(m)+LV_(p))+.25f*LV_(2*i);}else s+=.125f*(q[m]+q[p])+.25f*q[2*i];}o[(size_t)j*SNI+i]=s;}fwrite(o,4,(size_t)SJ*SNI,f);}
static void dump(const char*pre,int h,double*um){float*o=(float*)SS;/* between two steps SS and VS are free: nothing new is taken from memory here */synth();char fn[300],fd[300];sprintf(fd,"%s_%03d.bin",pre,h);sprintf(fn,"%s_%03d.bin.part",pre,h);FILE*f=fopen(fn,"wb");double u=0;
  for(int w=0;w<3;w++){grid(w,o);if(w==0)for(size_t c=0;c<(size_t)L*G2;c++)if(!(fabsf(o[c])<=u))u=fabsf(o[c]);for(int k=0;k<L;k++)put(f,o+(size_t)k*G2,0);}
  for(int k=0;k<L;k++){for(int j=0;j<NLAT;j++)memcpy(o+(size_t)j*NLON,QG[j][0][k],4*NLON);put(f,o,0);}put(f,LNP,1);float*e[24]={TS,T2,U10,V10,RACC,SNA,SLA,FZA,CLDC,SWE,SMO,TG1,TG2,TG3,SSTV,PBLH,Q2,FOG,0};for(int i=0;e[i];i++)put(f,e[i],0);fclose(f);rename(fn,fd);/* whoever waits for this map sees it only when it is whole */
  double tm=0,pm=0,w=0,rr=0;for(int c=0;c<G2;c++){double q=wt[c/NLON];w+=q;tm+=q*T2[c];pm+=q*exp(LNP[c]);rr+=q*RACC[c];}
  if(getenv("DIAG")){printf("heating by radiation K/day by layer:");for(int k=0;k<L;k++){double x=0;for(int j=0;j<NLAT;j++)for(int i=0;i<NLON;i++)x+=wt[j]*HR[j][k][i];printf(" %.2f:%.2f",SF[k],x/200/w);}double gl=0,cc=0,e=0;for(int c=0;c<G2;c++){double q=wt[c/NLON];gl+=q*GLW[c];cc+=q*CLDC[c];e+=q*SMO[c];}printf("\nsky heat to the ground %.0f W/m2, cloud shade %.2f\n",gl/w,cc/w);}
  printf("h%03d maxU %.1f meanT2 %.2f meanPs %.2f rain mm %.2f\n",h,u,tm/w-273.15,pm/w/100,rr/w);fflush(stdout);*um=u;}
/* ---- a 32-mile state on this finer grid: cubic across, then moved to the true height of the ground here ---- */
static double smu[SJ+4];/* latitudes of the source grid, two rows more on each side */
static void srcgrid(void){for(int j=0;j<SJ;j++){double x=cos(M_PI*(j+.75)/(SJ+.5));for(int it=0;it<50;it++){double p0=1,p1=x;for(int n=2;n<=SJ;n++){double p2=((2*n-1)*x*p1-(n-1)*p0)/n;p0=p1;p1=p2;}double pp=SJ*(x*p1-p0)/(x*x-1),dx=p1/pp;x-=dx;if(fabs(dx)<1e-15)break;}smu[j+2]=asin(x);}for(int r=0;r<2;r++){smu[1-r]=M_PI-smu[2+r];smu[SJ+2+r]=-M_PI-smu[SJ+1-r];}}
static void hint(const float*a,int j,float*o,float sg,int lin){double la=asin(mu[j]);int q=1;while(q<SJ+1&&smu[q+1]>la)q++;double y[4];if(lin){double w=(smu[q]-la)/(smu[q]-smu[q+1]);y[0]=y[3]=0;y[1]=1-w;y[2]=w;}else for(int m=0;m<4;m++){y[m]=1;for(int n=0;n<4;n++)if(n!=m)y[m]*=(la-smu[q-1+n])/(smu[q-1+m]-smu[q-1+n]);}
  for(int i=0;i<NLON;i++){double x=(double)i*SNI/NLON;int k=(int)x;double f=x-k,w[4]={-f*(1-f)*(2-f)/6,(f+1)*(1-f)*(2-f)/2,(f+1)*f*(2-f)/2,-(f+1)*f*(1-f)/6};if(lin){w[0]=w[3]=0;w[1]=1-f;w[2]=f;}double s=0;for(int m=0;m<4;m++){int r=q-1+m-2,sh=0;double sn=1;if(r<0){r=-1-r;sh=SNI/2;sn=sg;}else if(r>=SJ){r=2*SJ-1-r;sh=SNI/2;sn=sg;}double t=0;for(int n=0;n<4;n++)t+=w[n]*a[(size_t)r*SNI+((k-1+n+sh)%SNI+SNI)%SNI];s+=y[m]*t*sn;}o[i]=s;}}
static void finer(const float*in,const float*zs0,float*o,int plain){ /* in: u v T q (L layers each) and log pressure on the source grid -> o: the same here. PHs: ground here */const size_t g=(size_t)SJ*SNI;
#pragma omp parallel for schedule(dynamic,4)
  for(int j=0;j<NLAT;j++){static __thread float*b;if(!b)b=al(4*(size_t)(4*L+2)*NLON);for(int k=0;k<4*L;k++)hint(in+k*g,j,b+(size_t)k*NLON,k<2*L?-1:1,k>=3*L);float*lp=b+(size_t)4*L*NLON,*z0=lp+NLON;hint(in+4*L*g,j,lp,1,0);
    if(!plain){hint(zs0,j,z0,1,0);for(int i=0;i<NLON;i++){int kb=L-1;while(SF[kb]>.9)kb--;double dz=PHs[(size_t)j*NLON+i]-z0[i],Tm=b[(size_t)(2*L+kb)*NLON+i]*pow(1/SF[kb],R*.0065/GR)-.0065*dz/GR/2,l1=lp[i]-dz/(R*Tm),c[4][L];double rh[L];for(int k=0;k<L;k++){double T=b[(size_t)(2*L+k)*NLON+i];rh[k]=b[(size_t)(3*L+k)*NLON+i]/qsm(T,SF[k]*exp(lp[i]));}
        for(int k=0;k<L;k++){double x=log(SF[k])+l1-lp[i];int a=0;while(a<L-2&&log(SF[a+1])<x)a++;double x0=log(SF[a]),x1=log(SF[a+1]),w=(x-x0)/(x1-x0),e=0;if(w>1){e=x-x1;w=1;}if(w<0)w=0;for(int v=0;v<3;v++)c[v][k]=b[(size_t)(v*L+a)*NLON+i]*(1-w)+b[(size_t)(v*L+a+1)*NLON+i]*w;c[2][k]*=exp(e*R*.0065/GR);double h=rh[a]*(1-w)+rh[a+1]*w;c[3][k]=h*qsm(c[2][k],SF[k]*exp(l1));}
        for(int v=0;v<4;v++)for(int k=0;k<L;k++)b[(size_t)(v*L+k)*NLON+i]=v==3&&c[v][k]<1e-9?1e-9:c[v][k];lp[i]=l1;}}
    for(int k=0;k<=4*L;k++)memcpy(o+((size_t)k*NLAT+j)*NLON,b+(size_t)k*NLON,4*NLON);}}
/* once an hour the sea moves: currents carry the warmth and cold that the weather left in the water, and strong wind drives water across the fronts of the sea */
static void sea(double sec,double depth){static float d[G2],dt_[G2];for(int c=0;c<G2;c++)d[c]=SSTV[c]-SST[c];
#pragma omp parallel for
  for(int j=0;j<NLAT;j++){double la=asin(mu[j]);for(int i=0;i<NLON;i++){size_t c=(size_t)j*NLON+i;dt_[c]=0;if(LAND[c]>.5f||ICE[c]>.4f||fabs(la)>1.31||j<1||j>NLAT-2)continue;size_t e=(size_t)j*NLON+(i+1)%NLON,w=(size_t)j*NLON+(i+NLON-1)%NLON,n=c-NLON,s=c+NLON;
#define WET(q) (LAND[q]<=.5f&&ICE[q]<=.4f)
      double dx=6.371e6*cos(la)*2*M_PI/NLON,dy=6.371e6*M_PI/NLAT,u=CUX[c],v=CUY[c],a=0;size_t ux=u>0?w:e,uy=v>0?s:n;if(WET(ux))a-=fabs(u)*(d[c]-d[ux])/dx;if(WET(uy))a-=fabs(v)*(d[c]-d[uy])/dy;
      double tx=TAX[c],ty=TAY[c],t=sqrt(tx*tx+ty*ty),x=t>.15?(t-.15)/t:0,f=1.4584e-4*mu[j];if(x>0&&fabs(la)>.12){double m=x/(1025*f*depth),ue=ty*m,ve=-tx*m,m_=sqrt(ue*ue+ve*ve);if(m_>.6){ue*=.6/m_;ve*=.6/m_;}ux=ue>0?w:e;uy=ve>0?s:n;if(WET(ux))a-=fabs(ue)*(SSTV[c]-SSTV[ux])/dx;if(WET(uy))a-=fabs(ve)*(SSTV[c]-SSTV[uy])/dy;}
      dt_[c]=a*sec;}}
  for(int c=0;c<G2;c++)if(dt_[c]!=0){float q=SSTV[c]+dt_[c];SSTV[c]=q<SST[c]-4?SST[c]-4:q>SST[c]+2.5f?SST[c]+2.5f:q;}}
/* The whole present state in one file, so that a run that is stopped from outside (memory full) goes on from there and ends up exactly the same. Written in pieces that are put on the disk at once: it must not fill the memory itself */
#include <fcntl.h>
typedef struct{int n,niau,iau0,siau,more;int first_,massfree_,cur_;double mass0_;long size;}Head;
static float dTS[G2];
static int keep_(const char*fn,Head*H,Sp*Y,float*dq,int rd_){
  struct{void*p;size_t n;}M[64];int k=0;
  #define ADD(q,b) {M[k].p=(void*)(q);M[k++].n=(b);}
  ADD(X,sizeof(Sp))ADD(QG,4*(size_t)NLAT*NQ*L*NLON)ADD(HR,2*(size_t)NLAT*L*NLON)ADD(NN,2*(size_t)NLAT*3*L*NLON)ADD(VN,2*(size_t)NLAT*3*L*NLON)
  float*g_[]={SST,ICE,TDEEP,TS,ALB,RAIN,T2,Q2,U10,V10,RACC,SDZ,TAX,TAY,GLW,GSW,CLDC,SWE,TG1,TG2,TG3,SMO,VEG,Z0M,SNOWR,SLEETR,FZRAR,SSTV,PBLH,FOG,GUST,PGX,PGY,LNP,LPH,SNA,SLA,FZA,dTS,0};for(int i=0;g_[i];i++)ADD(g_[i],4*(size_t)G2)
  char tm[620];snprintf(tm,620,"%s.part",fn);int f=open(rd_?fn:tm,rd_?O_RDONLY:O_WRONLY|O_CREAT|O_TRUNC,0644);if(f<0)return 1;
  if(rd_){if(read(f,H,sizeof*H)!=sizeof*H||H->size!=(long)sizeof(Sp)+G2){close(f);return 2;}first=H->first_;massfree=H->massfree_;mass0=H->mass0_;}
  else{H->first_=first;H->massfree_=massfree;H->mass0_=mass0;H->size=(long)sizeof(Sp)+G2;if(write(f,H,sizeof*H)!=sizeof*H){close(f);return 3;}}
  if(H->more){ADD(Y,sizeof(Sp))ADD(dq,4*(size_t)G2*L)}
  off_t o=sizeof*H;for(int i=0;i<k;i++)for(size_t a=0;a<M[i].n;){size_t c=M[i].n-a;if(c>1u<<26)c=1u<<26;ssize_t w=rd_?read(f,(char*)M[i].p+a,c):write(f,(char*)M[i].p+a,c);if(w<=0){close(f);if(!rd_)unlink(tm);return 4;}a+=w;if(!rd_)fdatasync(f);posix_fadvise(f,o,w,POSIX_FADV_DONTNEED);o+=w;}
  close(f);return rd_?0:rename(tm,fn);}
int main(int ac,char**av){setup();if(ac==2&&!strcmp(av[1],"grid")){for(int j=0;j<NLAT;j++)printf("%.10f\n",asin(mu[j])*180/M_PI);for(int k=0;k<L;k++)printf("%.6f\n",SF[k]);return 0;}
  double eh=atof(av[3]),hrs=atof(av[4]),oe=atof(av[5]),off=EV("OFF",0);dt=(ac>6?atof(av[6]):15)*60;EPS=EV("EPS",.06);NIT=EV("NIT",2);physOn=2-(int)EV("OLDPHYS",0);if(getenv("NOPHYS"))physOn=0;QRAD=EV("QRAD",QRAD);GSN=EV("GSN",GSN);CSN=EV("CSN",CSN);K8=1/(3600*EV("K8",NT>100?5.4:4.08));physset();phys2set();legendre();slset();
  size_t G3=(size_t)L*G2;FILE*f;float*in=al(4*(size_t)NV*G2);const char*stat_=getenv("STAT");TCL=al(4*G3);const size_t gs=(size_t)SJ*SNI;
  if(stat_){srcgrid();float*b=al(4*gs*(5*L+7));f=fopen(av[1],"rb");rd(f,b,gs*(5*L+7+1));fclose(f);f=fopen(stat_,"rb");rd(f,TS,G2);rd(f,PHs,G2);rd(f,SST,G2);rd(f,LAND,G2);rd(f,ICE,G2);rd(f,TDEEP,G2);rd(f,ALB,G2);rd(f,SDZ,G2);rd(f,SWE,G2);rd(f,VEG,G2);rd(f,Z0M,G2);rd(f,SMO,G2);rd(f,TG1,G2);rd(f,TG2,G2);rd(f,TG3,G2);fclose(f);
    ZSO=al(4*gs);memcpy(ZSO,b+gs*(4*L+2),4*gs);finer(b,ZSO,in,0);float*t=al(4*gs*NV);memcpy(t+gs*2*L,b+gs*(4*L+8),4*gs*L);
    #pragma omp parallel for
    for(int j=0;j<NLAT;j++){float v[NLON],z[NLON];hint(ZSO,j,z,1,0);for(int k=0;k<L;k++){hint(t+gs*(2*L+k),j,v,1,0);for(int i=0;i<NLON;i++)TCL[j][k][i]=v[i]-.0065f*(PHs[(size_t)j*NLON+i]-z[i])/GR*SF[k]*SF[k];}}
    free(t);free(b);}
  FF=al(4*(size_t)NLAT*NM*2*FP);X=al(sizeof(Sp));QG=al(4*(size_t)NLAT*NQ*L*NLON);HR=al(2*(size_t)NLAT*L*NLON);for(int k=0;k<=L;k++){double hh=k?-6.95*log(SH[k]):99;O3C[k]=k?.32*(1+exp(-4.))/(1+exp((hh-20)/5)):0;}NN=al(2*(size_t)NLAT*3*L*NLON);VN=al(2*(size_t)NLAT*3*L*NLON);
  if(!stat_){f=fopen(av[1],"rb");rd(f,in,NV*(size_t)G2);rd(f,TS,G2);rd(f,PHs,G2);rd(f,SST,G2);rd(f,LAND,G2);rd(f,ICE,G2);rd(f,TDEEP,G2);rd(f,ALB,G2);}
  Sp*Y=al(sizeof(Sp));anal(in,in,in,in,PHs,Y);for(int s=0;s<NS;s++)for(int r=0;r<2;r++)phs[s][r]=(*Y)[s][r][P3];
  /* slope of the ground, from its waves */ {memset(*X,0,sizeof(Sp));for(int s=0;s<NS;s++)for(int r=0;r<2;r++)(*X)[s][r][P3]=phs[s][r];synth();for(int j=0;j<NLAT;j++){static float*g;if(!g)g=al(4*(size_t)FP*NLON);rowinv(FF+(size_t)j*NM*2*FP,FP,g,FP);for(int i=0;i<NLON;i++){PGX[(size_t)j*NLON+i]=FO(6,2)[i]/cs[j];PGY[(size_t)j*NLON+i]=FO(6,3)[i]/cs[j];PHs[(size_t)j*NLON+i]=FO(6,0)[i];}}}
  anal(in,in+G3,in+2*G3,in+3*G3,in+4*G3,X);for(int j=0;j<NLAT;j++)for(int k=0;k<L;k++)memcpy(QG[j][0][k],in+3*G3+((size_t)k*NLAT+j)*NLON,4*NLON);
  if(!stat_){rd(f,in,G3);for(int j=0;j<NLAT;j++)for(int k=0;k<L;k++)memcpy(TCL[j][k],in+((size_t)k*NLAT+j)*NLON,4*NLON);}for(int c=0;c<G2;c++)ZOROG[c]=PHs[c]/GR;if(!stat_){if(fread(SDZ,4,G2,f)!=G2)for(int c=0;c<G2;c++)SDZ[c]=LAND[c]>.5?.12f*ZOROG[c]:0;
  if(fread(SWE,4,G2,f)==G2){rd(f,VEG,G2);rd(f,Z0M,G2);rd(f,SMO,G2);rd(f,TG1,G2);rd(f,TG2,G2);rd(f,TG3,G2);}
  else for(int c=0;c<G2;c++){int ld=LAND[c]>.5;SWE[c]=ld&&ALB[c]>.5?40:0;if(physOn==2&&ALB[c]>.5)ALB[c]=.2;float w=(.33f-ALB[c])*7;w=w<.05?.05:w>1?1:w;VEG[c]=80*w;Z0M[c]=.03+.3*w+.0008*SDZ[c];SMO[c]=.1+.35*w;TG1[c]=ld?.7*TS[c]+.3*TDEEP[c]:.5*(TS[c]+271.4);TG2[c]=.4*TG1[c]+.6*TDEEP[c];TG3[c]=.15*TG1[c]+.85*TDEEP[c];}
  fclose(f);}for(int c=0;c<G2;c++)BLF[c]=Z0M[c]<.012f&&SWE[c]>90&&TDEEP[c]<262?EV("BLI",.2):1;memcpy(SSTV,SST,sizeof SST);if(getenv("CURD")){char nm[600];snprintf(nm,600,"%s/cur_%d.bin",getenv("CURD"),NLAT);FILE*q=fopen(nm,"rb");if(q){cur=fread(CUX,4,G2,q)==G2&&fread(CUY,4,G2,q)==G2;fclose(q);}if(!cur){memset(CUX,0,sizeof CUX);memset(CUY,0,sizeof CUY);}}{float*z=(float*)HR;(void)z;}
  int ns=(int)(hrs*3600/dt+.5),per=(int)(oe*3600/dt+.5),n0=(int)(off*3600/dt+.5);double full=dt;dt=full*.5*(1+EPS);semi();dt=full;
  int niau=0,iau0=0,siau=1,ns0=0;float*dq=0;const char*sv_=getenv("SAVEF"),*re_=getenv("RESUME");const int svp_=(int)(EV("SAVEH",6)*3600/dt+.5);free(Y);Y=0;free(in);in=0;SS=al(32*(size_t)(NLAT+2*HY)*L*NXX);VS=al(16*(size_t)(NLAT+2*HY)*L*NXX);
  /* corrections from a file (u v T q on layers, pressure, ground), to be fed in little by little. The change of virtual temperature that goes with the moisture is small: 0.6 dq T */
  #define LOADINC(fn_) {FILE*g_=fopen(fn_,"rb");if(!g_)return 5;if(!Y)Y=al(sizeof(Sp));if(!dq)dq=al(4*G3);in=(float*)SS;/* borrowed, see dump */if(stat_){float*b=(float*)VS;rd(g_,b,gs*(NV+1));finer(b,0,in,1);for(int j=0;j<NLAT;j++)hint(b+gs*NV,j,dTS+(size_t)j*NLON,1,0);}else{rd(g_,in,NV*(size_t)G2);rd(g_,dTS,G2);}fclose(g_);anal(in,in+G3,in+2*G3,in+3*G3,in+4*G3,Y);memcpy(dq,in+3*G3,4*G3);in=0;}
  if(re_){Head H;if(!Y)Y=al(sizeof(Sp));if(!dq)dq=al(4*G3);int e_=keep_(re_,&H,Y,dq,1);if(e_){fprintf(stderr,"the kept state could not be read (%d)\n",e_);return 7;}niau=H.niau;iau0=H.iau0;siau=H.siau;ns0=H.n;printf("goes on from step %d, %.1f h\n",ns0,ns0*dt/3600);}
  else if(getenv("IAU")){siau=niau=(int)(EV("IAUH",3)*3600/dt+.5);LOADINC(getenv("IAU"))}const char*gd_=getenv("GUIDE");const int gh_=(int)EV("GUIDEH",0);const double later_=EV("LATER",0);
  int nrad=(int)(EV("RADH",1)*3600/full+.5);if(nrad<1)nrad=1;radEvery=nrad*full/3600;for(int n=ns0;n<ns;n++){double hh=eh+n*full/3600;hourUTC=fmod(hh,24);doy=fmod(hh/24,365.25);
    if(n>=iau0&&n<iau0+niau){float w_=1./siau,*x=(float*)*X,*y=(float*)*Y;size_t N=sizeof(Sp)/4;
#pragma omp parallel for
      for(size_t v=0;v<N;v++)x[v]+=w_*y[v];
#pragma omp parallel for
      for(int j=0;j<NLAT;j++)for(int k=0;k<L;k++){const float*d=dq+((size_t)k*NLAT+j)*NLON;float*q=QG[j][0][k];for(int i=0;i<NLON;i++){q[i]+=w_*d[i];if(q[i]<1e-9f)q[i]=1e-9f;}}
      }massfree=n>=iau0&&n<iau0+niau;
    radNow=n%nrad==0;step1();if(cur&&radNow&&physOn==2)sea(nrad*full,OML);for(int c=0;c<G2;c++){RACC[c]+=RAIN[c]*full;SNA[c]+=SNOWR[c]*full;SLA[c]+=SLEETR[c]*full;FZA[c]+=FZRAR[c]*full;}if(n>=iau0&&n<iau0+niau)for(int c=0;c<G2;c++)if(LAND[c]>.5||ICE[c]>.4)TS[c]+=dTS[c]/siau;
    if(n+1>=n0&&(n+1-n0)%per==0&&(!later_||(n+1-n0)*full/3600<gh_+.1||fmod((n+1-n0)*full/3600+.01,later_)<.1)){double um;dump(av[2],(int)((n+1-n0)*full/3600+.5),&um);if(!(um<400)){fprintf(stderr,"blew up\n");return 3;}
      /* guided run: after each map somebody else works out how far it is from finer models and leaves a correction, which goes in until the next map. An empty file: none */
      int h_=(int)((n+1-n0)*full/3600+.5);if(gd_&&h_<=gh_){char fn[600];snprintf(fn,600,"%s_%03d.inc",gd_,h_);double t0=omp_get_wtime();FILE*g_=0;while(!(g_=fopen(fn,"rb"))&&omp_get_wtime()-t0<1800)usleep(50000);niau=0;if(g_){fseek(g_,0,SEEK_END);long z_=ftell(g_);fclose(g_);if(z_>0){LOADINC(fn)iau0=n+1;siau=niau=per;}remove(fn);}}}
    static double kt_=0,ks_=0;if(sv_&&n+1>n0&&(n+1-n0)%svp_==0&&n+1<ns&&omp_get_wtime()-kt_>=MAXF(EV("SAVES",45),40*ks_)){Head H={n+1,niau,iau0,siau,n+1<iau0+niau};double t0=omp_get_wtime();int e_=keep_(sv_,&H,Y,dq,0);kt_=omp_get_wtime();ks_=kt_-t0;printf("state kept: %d, %.1f s\n",e_,ks_);}
    if((n+1)%(int)(3600/dt+.5)==0&&getenv("PROGF")){char t[700];snprintf(t,700,"%s.part",getenv("PROGF"));FILE*q=fopen(t,"w");if(q){fprintf(q,"%.0f %.0f %d\n",(n+1-n0)*dt/3600,(ns-n0)*dt/3600,NLON);fclose(q);rename(t,getenv("PROGF"));}}}
  if(getenv("TIMES")){double a=0;for(int q=0;q<8;q++)a+=PT[0][q]+PT[1][q];printf("physics shares: read %.2f radiation %.2f storms %.2f surface %.2f mixing %.2f mountains %.2f clouds %.2f falling %.2f\n",(PT[0][0]+PT[1][0])/a,(PT[0][1]+PT[1][1])/a,(PT[0][2]+PT[1][2])/a,(PT[0][3]+PT[1][3])/a,(PT[0][4]+PT[1][4])/a,(PT[0][5]+PT[1][5])/a,(PT[0][6]+PT[1][6])/a,(PT[0][7]+PT[1][7])/a);}
  if(getenv("TIMES"))printf("paths %.1f, bringing %.1f s\n",(QT[0][0]+QT[1][0])/5.6e9,(QT[0][1]+QT[1][1])/5.6e9);if(getenv("TIMES"))printf("waves to grid %.1f, physics and present state %.1f, following the air %.1f, solve %.1f s\n",tP[0],tP[1],tP[2],tP[3]);
  return 0;}
