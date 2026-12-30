/* Opus Core analysis: the big linear system (B+R)w=d for all reports of the globe at once. Reports are sorted into patches of the globe; patches further apart than CUT do not
   feel each other, so the matrix is kept as blocks and solved by conjugate gradients, with each patch solved exactly as the helper. gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC sol.c -o sol.so -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#ifdef __F16C__ /* the matrix is kept in half precision: half the memory, and faster because memory is the limit; scaled to stay inside its range */
#include <immintrin.h>
typedef unsigned short H;
#define SC .0625f
static inline void put(const float*a,H*o,int m){int j=0;__m256 c=_mm256_set1_ps(SC);for(;j+8<=m;j+=8)_mm_storeu_si128((__m128i*)(o+j),_mm256_cvtps_ph(_mm256_mul_ps(_mm256_loadu_ps(a+j),c),0));for(;j<m;j++)o[j]=_cvtss_sh(a[j]*SC,0);}
static inline float dot(const H*g,const float*v,float*y,float vi,int m){int j=0;__m256 s=_mm256_setzero_ps(),w=_mm256_set1_ps(vi);if(y){for(;j+8<=m;j+=8){__m256 a=_mm256_cvtph_ps(_mm_loadu_si128((const __m128i*)(g+j)));s=_mm256_fmadd_ps(a,_mm256_loadu_ps(v+j),s);_mm256_storeu_ps(y+j,_mm256_fmadd_ps(a,w,_mm256_loadu_ps(y+j)));}}else for(;j+8<=m;j+=8)s=_mm256_fmadd_ps(_mm256_cvtph_ps(_mm_loadu_si128((const __m128i*)(g+j))),_mm256_loadu_ps(v+j),s);float t[8];_mm256_storeu_ps(t,s);float r=t[0]+t[1]+t[2]+t[3]+t[4]+t[5]+t[6]+t[7];for(;j<m;j++){float a=_cvtsh_ss(g[j]);r+=a*v[j];if(y)y[j]+=a*vi;}return r;}
#define GET(g) (_cvtsh_ss(g)/SC)
#elif defined(__aarch64__)
typedef __fp16 H;
#define SC .0625f
static inline void put(const float*a,H*o,int m){for(int j=0;j<m;j++)o[j]=a[j]*SC;}
static inline float dot(const H*g,const float*v,float*y,float vi,int m){float s=0;if(y)for(int j=0;j<m;j++){float a=g[j];s+=a*v[j];y[j]+=a*vi;}else for(int j=0;j<m;j++)s+=(float)g[j]*v[j];return s;}
#define GET(g) ((float)(g)/SC)
#else
typedef float H;
#define SC 1.f
static inline void put(const float*a,H*o,int m){for(int j=0;j<m;j++)o[j]=a[j];}
static inline float dot(const H*g,const float*v,float*y,float vi,int m){float s=0;if(y)for(int j=0;j<m;j++){s+=g[j]*v[j];y[j]+=g[j]*vi;}else for(int j=0;j<m;j++)s+=g[j]*v[j];return s;}
#define GET(g) (g)
#endif
#define RE 6371.f
typedef struct{int n,nl;const float*x,*D,*T,*S,*h,*q,*u,*V;}Pts; /* place, direction of the balanced derivative, of the free rotating and of the free divergent wind (3 rows of n each), 1 for heights, amplitude of height and of free wind, level mix (nl rows of n) */
typedef struct{int ns;float L[4],w[4],Lf,rot,cut;}Par; /* scales of the height error and their shares; scale of the free wind and its rotating share; km */
static inline float ex(float x){x=x<-80.f?-80.f:x;float y=x*1.44269504f,f=floorf(y),r=(y-f)*.69314718f;int i=(int)f;float p=1.f+r*(1.f+r*(.5f+r*(.1666653f+r*(.0416573f+r*(.0083013f+r*.0014f)))));union{int i;float f;}u;u.i=(i+127)<<23;return p*u.f;}
/* covariance of report i of A with reports j0..j1 of B. zc, uc: B's level mixes already multiplied by A's (nl values each) */
static void row(const Pts*A,int i,const Pts*B,int j0,int j1,const Par*P,const float*zc,const float*uc,float*restrict o){
  int nb=B->n,na=A->n,nl=B->nl,m=j1-j0;float X=A->x[i],Y=A->x[i+na],Z=A->x[i+2*na],dx=A->D[i],dy=A->D[i+na],dz=A->D[i+2*na],tx=A->T[i],ty=A->T[i+na],tz=A->T[i+2*na],sx=A->S[i],sy=A->S[i+na],sz=A->S[i+2*na],hi=A->h[i],qi=A->q[i],ui=A->u[i];
  const float*bx=B->x+j0,*by=bx+nb,*bz=by+nb,*ax=B->D+j0,*ay=ax+nb,*az=ay+nb,*ux=B->T+j0,*uy=ux+nb,*uz=uy+nb,*vx=B->S+j0,*vy=vx+nb,*vz=vy+nb,*bh=B->h+j0,*bq=B->q+j0,*bu=B->u+j0;
  float cz[m],cu[m];memset(cz,0,m*4);memset(cu,0,m*4);
  for(int l=0;l<nl;l++){const float*v=B->V+(long)l*nb+j0;float a=zc[l],b=uc[l];if(a==0&&b==0)continue;for(int j=0;j<m;j++){cz[j]+=a*v[j];cu[j]+=b*v[j];}}
  int ns=P->ns;float il[4],w[4];for(int s=0;s<ns;s++)il[s]=-.5f/(P->L[s]*P->L[s]),w[s]=P->w[s];float iu=-.5f/(P->Lf*P->Lf),rot=P->rot*P->Lf*P->Lf,div=(1-P->rot)*P->Lf*P->Lf,c2=P->cut*P->cut;
  #pragma omp simd
  for(int j=0;j<m;j++){float rx=X-bx[j],ry=Y-by[j],rz=Z-bz[j],q=rx*rx+ry*ry+rz*rz;
    float a=2*(dx*rx+dy*ry+dz*rz),b=-2*(ax[j]*rx+ay[j]*ry+az[j]*rz),dd=-2*(dx*ax[j]+dy*ay[j]+dz*az[j]),h1=hi*bh[j],h2=bh[j]*a+hi*b+dd,h3=a*b,k=0;
    for(int s=0;s<ns;s++){float e=w[s]*ex(q*il[s]);k+=e*(h1+il[s]*(h2+il[s]*h3));}
    float e=iu*ex(q*iu);a=2*(tx*rx+ty*ry+tz*rz);b=-2*(ux[j]*rx+uy[j]*ry+uz[j]*rz);dd=-2*(tx*ux[j]+ty*uy[j]+tz*uz[j]);float f=rot*(dd+iu*a*b);
    a=2*(sx*rx+sy*ry+sz*rz);b=-2*(vx[j]*rx+vy[j]*ry+vz[j]*rz);dd=-2*(sx*vx[j]+sy*vy[j]+sz*vz[j]);f+=div*(dd+iu*a*b);
    o[j]=q>c2?0.f:k*cz[j]*qi*bq[j]+e*f*cu[j]*ui*bu[j];}}
static void mix(const Pts*A,int i,const float*C,const float*CU,float*zc,float*uc){int nl=A->nl;for(int l=0;l<nl;l++)zc[l]=uc[l]=0;for(int k=0;k<nl;k++){float v=A->V[(long)k*A->n+i];if(v)for(int l=0;l<nl;l++)zc[l]+=v*C[k*nl+l],uc[l]+=v*CU[k*nl+l];}}
/* reports are sorted by patch; st: nc+1 starts. r: error variance. w: in the first guess, out the weights; hx: B*w (the correction at the reports). Returns the number of rounds, or -1 when memory runs out. */
int solve(const Pts*A,const Par*P,const float*C,const float*CU,int nc,const int*st,const float*r,const float*d,float*w,float*hx,int maxit,float tol,int outer,const float*gate){
  int n=A->n;float*cx=calloc(nc*4,4);
  for(int c=0;c<nc;c++){float s[3]={0};for(int i=st[c];i<st[c+1];i++)for(int k=0;k<3;k++)s[k]+=A->x[i+k*n];for(int k=0;k<3;k++)cx[c*4+k]=s[k]/(st[c+1]-st[c]);float m=0;for(int i=st[c];i<st[c+1];i++){float q=0;for(int k=0;k<3;k++){float y=A->x[i+k*n]-cx[c*4+k];q+=y*y;}if(q>m)m=q;}cx[c*4+3]=sqrtf(m);}
  long np=0,tot=0,cp=0;typedef struct{int a,b;long at;}Pr;Pr*pr=0;
  for(int a=0;a<nc;a++)for(int b=a;b<nc;b++){float q=0;for(int k=0;k<3;k++){float y=cx[a*4+k]-cx[b*4+k];q+=y*y;}if(sqrtf(q)-cx[a*4+3]-cx[b*4+3]>P->cut)continue;if(np==cp)pr=realloc(pr,(cp=cp?cp*2:4096)*sizeof(Pr));pr[np++]=(Pr){a,b,tot};tot+=(long)(st[a+1]-st[a])*(st[b+1]-st[b]);}
  H*M=malloc(tot*sizeof(H)+64);if(!M)return -1;
  #pragma omp parallel for schedule(dynamic,8)
  for(long k=0;k<np;k++){int a=pr[k].a,b=pr[k].b,m=st[b+1]-st[b];float zc[32],uc[32],t[m];for(int i=st[a];i<st[a+1];i++){mix(A,i,C,CU,zc,uc);row(A,i,A,st[b],st[b+1],P,zc,uc,t);put(t,M+pr[k].at+(long)(i-st[a])*m,m);}}
  float**F=calloc(nc,sizeof(float*));float*rr=malloc(n*4);memcpy(rr,r,n*4);int nt=omp_get_max_threads(),it=0;float*Y=malloc((long)n*4*nt);double*p=malloc(n*8);float*pf=malloc(n*4),*q=malloc(n*4),*z=malloc(n*4),*e=malloc(n*4);
  if(getenv("SOLV"))fprintf(stderr,"n %d patches %d pairs %ld MB %.0f\n",n,nc,np,tot*sizeof(H)/1e6);long*dg=malloc(nc*8);for(long k=0;k<np;k++)if(pr[k].a==pr[k].b)dg[pr[k].a]=pr[k].at;
  #define MUL(v,o) {memset(Y,0,(long)n*4*nt);_Pragma("omp parallel"){float*y=Y+(long)n*omp_get_thread_num();_Pragma("omp for schedule(dynamic,16)") for(long k=0;k<np;k++){int a=pr[k].a,b=pr[k].b,m=st[b+1]-st[b];const float*vb=(v)+st[b];float*yb=y+st[b];for(int i=st[a];i<st[a+1];i++){y[i]+=dot(M+pr[k].at+(long)(i-st[a])*m,vb,a==b?0:yb,(v)[i],m);}}}for(int i=0;i<n;i++){float s=0;for(int t=0;t<nt;t++)s+=Y[(long)t*n+i];(o)[i]=s/SC;}}
  #define PRE(v,o) _Pragma("omp parallel for schedule(dynamic,4)") for(int c=0;c<nc;c++){int m=st[c+1]-st[c];float*L=F[c],*y=(o)+st[c];memcpy(y,(v)+st[c],m*4);for(int i=0;i<m;i++){float s=y[i];const float*g=L+(long)i*m;for(int j=0;j<i;j++)s-=g[j]*y[j];y[i]=s/g[i];}for(int i=m-1;i>=0;i--){float s=y[i]/=L[(long)i*m+i];const float*g=L+(long)i*m;for(int j=0;j<i;j++)y[j]-=g[j]*s;}}
  for(int ou=0;ou<outer;ou++){
    #pragma omp parallel for schedule(dynamic,1)
    for(int c=0;c<nc;c++){int m=st[c+1]-st[c];if(!F[c])F[c]=malloc((long)m*m*4+64);float*L=F[c];{const H*g=M+dg[c];for(long j=0;j<(long)m*m;j++)L[j]=GET(g[j]);}for(int i=0;i<m;i++)L[(long)i*m+i]+=rr[st[c]+i];
      for(int i=0;i<m;i++){float*g=L+(long)i*m;for(int j=0;j<=i;j++){const float*h=L+(long)j*m;float s=g[j];for(int k=0;k<j;k++)s-=g[k]*h[k];if(i==j)g[j]=sqrtf(s>1e-3f*rr[st[c]+i]?s:1e-3f*rr[st[c]+i]);else g[j]=s/h[j];}}}
    MUL(w,hx);double rz=0;for(int i=0;i<n;i++){e[i]=d[i]-hx[i]-rr[i]*w[i];}
    PRE(e,z);for(int i=0;i<n;i++){p[i]=z[i];rz+=(double)e[i]*z[i];}double r0=0;{PRE(d,q);for(int i=0;i<n;i++)r0+=(double)d[i]*q[i];}
    for(int k=0;k<maxit&&rz>tol*tol*r0;k++,it++){for(int i=0;i<n;i++)pf[i]=p[i];MUL(pf,q);double pq=0;for(int i=0;i<n;i++){q[i]+=rr[i]*pf[i];pq+=p[i]*q[i];}if(pq<=0)break;double al=rz/pq,rn=0;for(int i=0;i<n;i++){w[i]+=al*p[i];e[i]-=al*q[i];}PRE(e,z);for(int i=0;i<n;i++)rn+=(double)e[i]*z[i];double be=rn/rz;rz=rn;for(int i=0;i<n;i++)p[i]=z[i]+be*p[i];}
    MUL(w,hx);if(ou+1<outer)for(int i=0;i<n;i++)if(gate[i]>0){float x=fabsf(d[i]-hx[i])/sqrtf(r[i])/gate[i];float g=x>1?x:1;rr[i]=r[i]*g*g;} /* reports far from what all others say count less */
  }
  for(int c=0;c<nc;c++)free(F[c]);free(F);free(M);free(rr);free(Y);free(p);free(pf);free(q);free(z);free(e);free(dg);free(pr);free(cx);return it;}
/* corrections at the points G (h=1, two wind directions through T and S set by the caller): height for each level and the free wind */
void apply(const Pts*A,const Par*P,const float*C,const float*CU,int nc,const int*st,const float*w,int ng,const float*gx,const float*ge,const float*gn,const float*gq,const float*gu,float*Z,float*U,float*V){
  int n=A->n,nl=A->nl;float*zc=calloc((long)n*nl,4),*uc=calloc((long)n*nl,4);
  for(int k=0;k<nl;k++)for(int l=0;l<nl;l++){float a=C[k*nl+l],b=CU[k*nl+l];for(int i=0;i<n;i++){float v=A->V[(long)k*n+i];zc[(long)l*n+i]+=a*v*w[i]*A->q[i];uc[(long)l*n+i]+=b*v*w[i]*A->u[i];}}
  float*cx=calloc(nc*4,4);for(int c=0;c<nc;c++){float s[3]={0};for(int i=st[c];i<st[c+1];i++)for(int k=0;k<3;k++)s[k]+=A->x[i+k*n];for(int k=0;k<3;k++)cx[c*4+k]=s[k]/(st[c+1]-st[c]);float m=0;for(int i=st[c];i<st[c+1];i++){float q=0;for(int k=0;k<3;k++){float y=A->x[i+k*n]-cx[c*4+k];q+=y*y;}if(q>m)m=q;}cx[c*4+3]=sqrtf(m);}
  int ns=P->ns;float il[4];for(int s=0;s<ns;s++)il[s]=-.5f/(P->L[s]*P->L[s]);float iu=-.5f/(P->Lf*P->Lf),rot=P->rot*P->Lf*P->Lf,div=(1-P->rot)*P->Lf*P->Lf;
  #pragma omp parallel for schedule(dynamic,32)
  for(int g=0;g<ng;g++){float X=gx[g],Y=gx[g+ng],Zz=gx[g+2*ng],e1=ge[g],e2=ge[g+ng],e3=ge[g+2*ng],n1=gn[g],n2=gn[g+ng],n3=gn[g+2*ng];double sz[32]={0},su[32]={0},sv[32]={0};
    for(int c=0;c<nc;c++){float a=X-cx[c*4],b=Y-cx[c*4+1],cc=Zz-cx[c*4+2];if(sqrtf(a*a+b*b+cc*cc)-cx[c*4+3]>P->cut)continue;int j0=st[c],m=st[c+1]-j0;float kz[m],ku[m],kv[m];
      const float*bx=A->x+j0,*by=bx+n,*bz=by+n,*ax=A->D+j0,*ay=ax+n,*az=ay+n,*ux=A->T+j0,*uy=ux+n,*uz=uy+n,*vx=A->S+j0,*vy=vx+n,*vz=vy+n,*bh=A->h+j0;
      #pragma omp simd
      for(int j=0;j<m;j++){float rx=X-bx[j],ry=Y-by[j],rz=Zz-bz[j],q=rx*rx+ry*ry+rz*rz,b=-2*(ax[j]*rx+ay[j]*ry+az[j]*rz),k=0;for(int s=0;s<ns;s++)k+=P->w[s]*ex(q*il[s])*(bh[j]+il[s]*b);kz[j]=k;
        float e=iu*ex(q*iu),re=2*(e1*rx+e2*ry+e3*rz),rn=2*(n1*rx+n2*ry+n3*rz),bt=-2*(ux[j]*rx+uy[j]*ry+uz[j]*rz),bs=-2*(vx[j]*rx+vy[j]*ry+vz[j]*rz),te=-2*(e1*ux[j]+e2*uy[j]+e3*uz[j]),tn=-2*(n1*ux[j]+n2*uy[j]+n3*uz[j]),se=-2*(e1*vx[j]+e2*vy[j]+e3*vz[j]),sn=-2*(n1*vx[j]+n2*vy[j]+n3*vz[j]);
        ku[j]=e*(rot*(-tn-iu*rn*bt)+div*(se+iu*re*bs));kv[j]=e*(rot*(te+iu*re*bt)+div*(sn+iu*rn*bs));}
      for(int l=0;l<nl;l++){const float*a=zc+(long)l*n+j0,*b=uc+(long)l*n+j0;float x=0,y=0,z=0;for(int j=0;j<m;j++){x+=kz[j]*a[j];y+=ku[j]*b[j];z+=kv[j]*b[j];}sz[l]+=x;su[l]+=y;sv[l]+=z;}}
    for(int l=0;l<nl;l++){long o=(long)l*ng+g;Z[o]=sz[l]*gq[g];U[o]=su[l]*gu[g];V[o]=sv[l]*gu[g];}}
  free(zc);free(uc);free(cx);}
