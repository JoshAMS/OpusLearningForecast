/* Opus Core US: a regional weather model with 12-mile cells inside the global model. Hydrostatic primitive equations, C grid on a Lambert map,
   hybrid pressure layers, third-order Runge-Kutta steps with short steps for the fast waves, monotone transport of vapour, cloud, rain and snow,
   and physics for rain and snow, showers, mixing near the ground, surface and soil, sun and heat radiation.
   Reports of weather stations and balloons are drawn in during the first hours. Usage: us in.bin out.bin   (us rad: radiation on test columns)
   gcc -O3 -march=native -ffast-math -fopenmp us.c -o us -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#ifndef NX
#define NX 320
#define NY 200
#endif
#ifndef L
#define L 30
#endif
#define G2 (NX*NY)
#define FI for(int i=0;i<NX;i++)
#define FK for(int k=0;k<L;k++)
#define S_ _Pragma("omp simd")
#define PAR _Pragma("omp parallel for schedule(static)")
#define MAX(a,b) ((a)>(b)?(a):(b))
#define MIN(a,b) ((a)<(b)?(a):(b))
#define CLIP(x,a,b) MIN(MAX(x,a),b)
#define HAS(x) ((x)>-9000) /* missing values are -9999 */
typedef float A3[NY][L][NX];typedef float A2[NY][NX];typedef float R3[L][NX];typedef float R1[NX];
static const float R=287.04f,CP=1004.6f,GR=9.80665f,LV=2.5e6f,LF=3.34e5f,RV=461.5f,KAP=287.04f/1004.6f,SIG=5.67e-8f;
static float (*mc_)[L][NX];static float (*u)[L][NX],(*v)[L][NX],(*th)[L][NX],(*Q[6])[L][NX],(*u0)[L][NX],(*v0)[L][NX],(*t0)[L][NX],(*su)[L][NX],(*sv)[L][NX],(*st)[L][NX],(*M)[L][NX],(*Dv)[L][NX],
 (*Ph)[L][NX],(*mf)[L][NX],(*Fx)[L][NX],(*Fy)[L][NX],(*Fz)[L][NX],(*tu)[L][NX],(*tv)[L][NX],(*hr)[L][NX],(*W1)[L][NX],(*W2)[L][NX],(*d1)[L][NX],(*d2)[L][NX],
 (*Bu[2])[L][NX],(*Bv[2])[L][NX],(*Bt[2])[L][NX],(*Bq[2])[L][NX],(*Iu)[L][NX],(*Iv)[L][NX],(*It)[L][NX],(*Iq)[L][NX];
#define qv Q[0]
#define qc Q[1]
#define qr Q[2]
#define qs Q[3]
#define sk Q[4] /* smoke, millionths of a gram per kg of air */
#define qg Q[5] /* graupel and hail, only in the storm box */
static int gra=0;static float (*hail)[NX];static int smo=0,cur=0;static float (*cx)[NX],(*cy)[NX],(*src_)[NX],(*frp)[NX],(*smi)[L][NX],*smcol;
static A2 ps,ps0,psp,Bp[2],Ip,mm,mu_,mv_,fc,mx_,my_,zs,land,z0m,veg,sd,ca,sa,lat,lon,sst,ice,swe,tdeep,sd1,Ts,Tg1,Tg2,Tg3,glw,gsw,rain,snow,T2,Q2,U10,V10,pblh,W,gj,gi,cldc,wet;
static float A[L+1],B[L+1],DX,C0,C1,C2,C3;static double tnow,dt;static float hourUTC,doy;
static inline float phr(float x){return -CP*x*(C0+x*(C1/2+x*(C2/3+x*C3/4)));} /* geopotential of the reference air, for height differences against it */
static inline float thr(float x){return C0+x*(C1+x*(C2+x*C3));}
static inline float cbr(float x){return expf(.33333333f*logf(x+1e-20f));}
static inline float esw(float t){t-=273.15f;return 611.2f*expf(17.67f*t/(t+243.5f));}
static inline float esi(float t){t-=273.15f;return 611.2f*expf(22.46f*t/(t+272.6f));}
static inline float fliq(float t){float x=CLIP((t-250.f)/(273.15f-250.f),0.f,1.f);return x*x;} /* share of cloud that is still liquid */
static inline float qsm(float t,float p){float f=fliq(t),e=f*esw(t)+(1-f)*esi(t);e=MIN(e,.4f*p);return .622f*e/(p-.378f*e);}
static inline float qsw(float t,float p){float e=esw(t);e=MIN(e,.4f*p);return .622f*e/(p-.378f*e);}
static inline float qsi(float t,float p){float e=esi(t);e=MIN(e,.4f*p);return .622f*e/(p-.378f*e);}
static void*al(size_t n){void*p=aligned_alloc(64,(n+127)/64*64);if(!p){fprintf(stderr,"no memory\n");exit(4);}memset(p,0,n);return p;}
#define AL(x) x=al(sizeof(A3))
/* ---- fast part: pressure force and mass, in short steps ---- */
static void exner(void){ /* pressure function at the layer edges; within a step it follows the ground pressure in a straight line */
PAR for(int j=2;j<NY-2;j++)FK S_ FI Ph[j][k][i]=expf(KAP*logf((A[k+1]+B[k+1]*ps[j][i])*1e-5f));}
static float PTOP;
/* ---- vertical acceleration (only with NH=1, for cells of about a mile). The model's mass coordinate and its short steps stay; two more fields are carried, after Janjic et al. 2001 and Laprise 1992:
   w: how fast the air rises at the top of each layer; qn: pressure in each layer beyond the weight of the air above it.
   Without qn the air would rise exactly as fast (wh) as the layers swell and are carried up. Dw/Dt = g dqn/dp, Dqn/Dt = -1.4 p d(w-wh)/dz, solved together for each column, so that sound going up and down needs no short steps ---- */
static int nh=0;static float (*w)[L][NX],(*w0)[L][NX],(*sw)[L][NX],(*qn)[L][NX],(*qn0)[L][NX],(*zo)[L][NX],(*zb)[L][NX],(*wsf)[NX],nhcap=4.2e-3f;
/* heights of the layer tops of row j for ground pressure p; within a step as in press() */
static void tops(int j,const float*pn,const float (*T)[NX],float (*o)[NX]){R1 h,po;S_ FI{float q=pn[i]-ps0[j][i];po[i]=Ph[j][L-1][i]*(1+KAP*q/ps0[j][i]);h[i]=zs[j][i];}
  for(int k=L-1;k>=0;k--){const float*t=T[k],*m=mf[j][k],*H=Ph[j][MAX(k-1,0)];float a=A[k],b=B[k];S_ FI{float p=ps0[j][i],xt=k?H[i]*(1+KAP*b*(pn[i]-p)/(a+b*p)):PTOP;h[i]+=CP/GR*t[i]*m[i]*(po[i]-xt);po[i]=xt;o[k][i]=h[i];}}}
/* what the extra pressure adds to the push between cells: for each layer its height field (F), the pressure itself (qn), volume (V), acceleration/g (E) and the full height field (Z) */
static void extra(int j,float (*f)[NX],float (*P)[NX],float (*F)[NX],float (*V)[NX],float (*E)[NX],float (*Z)[NX]){R1 s;memset(s,0,sizeof s);
  for(int k=L-1;k>=0;k--){const float*q=qn[j][k],*qu=qn[j][MAX(k-1,0)],*qd=qn[j][MIN(k+1,L-1)],*T=th[j][k],*m=mf[j][k];float a=.5f*(A[k]+A[k+1]),b=.5f*(B[k]+B[k+1]),da=A[k+1]-A[k],db=B[k+1]-B[k];int u_=MAX(k-1,0),d_=MIN(k+1,L-1);float a2=.5f*(A[d_]+A[d_+1]-A[u_]-A[u_+1]),b2=.5f*(B[d_]+B[d_+1]-B[u_]-B[u_+1]),a0=k?0:.5f*(A[1]-A[0]),b0_=k?0:.5f*(B[1]-B[0]);
    S_ FI{float p=a+b*psp[j][i],al_=R*T[i]*m[i]*P[k][i]/p,x=al_*(da+db*psp[j][i])*q[i]/(1.4f*p);F[k][i]=-s[i]-.5f*x;s[i]+=x;V[k][i]=al_;E[k][i]=(qd[i]-(k?qu[i]:0))/(a2+a0+(b2+b0_)*psp[j][i]);Z[k][i]=f[k][i]+phr(P[k][i]);}}}
static void nhrow(int j,float ds,int last){static _Thread_local R3 zn,wh;static _Thread_local float e[L][NX],x[L][NX];const float*pn=W2[j][0];tops(j,pn,(const float(*)[NX])th[j],zn);float rd=1/DX;R1 ws;
  for(int k=0;k<=L;k++){int ku=MAX(k-1,0),kd=MIN(k,L-1);const float*U=u[j][ku],*Y=u[j][kd],*V=v[j][ku],*G=v[j][kd],*V1=v[j+1][ku],*G1=v[j+1][kd],*z=k<L?zb[j][k]:zs[j],*zl=k<L?zb[j-1][k]:zs[j-1],*zu=k<L?zb[j+1][k]:zs[j+1];float*o=k<L?wh[k]:ws;
    S_ for(int i=3;i<NX-3;i++)o[i]=.25f*rd*mm[j][i]*((U[i]+Y[i])*(z[i]-z[i-1])+(U[i+1]+Y[i+1])*(z[i+1]-z[i])+(V[i]+G[i])*(z[i]-zl[i])+(V1[i]+G1[i])*(zu[i]-z[i]));}
  S_ for(int i=3;i<NX-3;i++)wsf[j][i]=ws[i];
  FK{const float*m=mc_[j][k],*zu=zn[MAX(k-1,0)],*zd=k<L-1?zn[k+1]:zs[j];float a=A[k+1]-A[MAX(k-1,0)],b=B[k+1]-B[MAX(k-1,0)];S_ for(int i=3;i<NX-3;i++)wh[k][i]+=(zn[k][i]-zo[j][k][i])/ds-(k?m[i]*(zu[i]-zd[i])/(a+b*pn[i]):0);}
  /* one solve for each column, from the top down, for qn */
  FK{const float*zd=k<L-1?zn[k+1]:zs[j],*wk=w[j][k],*sk_=sw[j][k];float a=A[k+1]-A[k],b=B[k+1]-B[k],pa=.5f*(A[k]+A[k+1]),pb=.5f*(B[k]+B[k+1]),ua=k?.5f*(A[k+1]-A[k-1]):.5f*a,ub=k?.5f*(B[k+1]-B[k-1]):.5f*b,la=k<L-1?.5f*(A[k+2]-A[k]):1,lb=k<L-1?.5f*(B[k+2]-B[k]):0,lo=k<L-1;
    const float*wd=w[j][MIN(k+1,L-1)],*sd_=sw[j][MIN(k+1,L-1)],*hd=wh[MIN(k+1,L-1)];(void)a;
    S_ for(int i=3;i<NX-3;i++){float p=pa+pb*pn[i],ek=ds*1.4f*p/MAX(zn[k][i]-zd[i],5.f),cu=ds*GR/(ua+ub*pn[i]),cd=lo*ds*GR/(la+lb*pn[i]),y=qn[j][k][i]-ek*((wk[i]+ds*sk_[i]-wh[k][i])-lo*(wd[i]+ds*sd_[i]-hd[i])),am=k?-ek*cu:0,bm=1+ek*(cu+cd),dn=1/(bm-am*(k?e[k-1][i]:0));e[k][i]=-ek*cd*dn;x[k][i]=(y-am*(k?x[k-1][i]:0))*dn;}}
  for(int k=L-2;k>=0;k--)S_ for(int i=3;i<NX-3;i++)x[k][i]-=e[k][i]*x[k+1][i];
  FK{float ua=k?.5f*(A[k+1]-A[k-1]):.5f*(A[1]-A[0]),ub=k?.5f*(B[k+1]-B[k-1]):.5f*(B[1]-B[0]),sp=k<6?1/(1+ds*.15f*(6-k)*(6-k)/36):1;const float*W_=W[j];S_ for(int i=3;i<NX-3;i++){float r=W_[i]>0?1-MIN(3*W_[i],1.f)*.3f:1,a=(w[j][k][i]+ds*(sw[j][k][i]+GR*(x[k][i]-(k?x[k-1][i]:0))/(ua+ub*pn[i])));w[j][k][i]=wh[k][i]+(a-wh[k][i])*sp*r;qn[j][k][i]=x[k][i]*r;}}
  memcpy(zo[j],zn,sizeof zn);(void)last;}
/* height (f), pressure function (P) and warmth (t), both against the reference air, of row j */
static void press(int j,float g,float (*f_)[NX],float (*P)[NX],float (*t)[NX]){R1 dq,po,f;S_ FI{float p=ps[j][i]+g*(ps[j][i]-psp[j][i])-ps0[j][i];dq[i]=p;float x=Ph[j][L-1][i]*(1+KAP*p/ps0[j][i]);po[i]=x;f[i]=GR*zs[j][i]-phr(x);}
  for(int k=L-1;k>=0;k--){const float*T=th[j][k],*m=mf[j][k],*h=Ph[j][MAX(k-1,0)];float a=A[k],b=B[k],a1=A[k]+A[k+1],b1=B[k]+B[k+1],a2=A[k+1]-A[k],b2=B[k+1]-B[k],c=KAP*(1-KAP)/3;
    S_ FI{float p=ps0[j][i],q=dq[i],xt=k?h[i]*(1+KAP*b*q/(a+b*p)):PTOP,r=(a2+b2*p)/(a1+b1*p),x=.5f*(po[i]+xt)*(1+c*r*r),d=T[i]*m[i]-thr(x);P[k][i]=x;t[k][i]=d;f_[k][i]=f[i]+CP*d*(po[i]-x);f[i]+=CP*d*(po[i]-xt);po[i]=xt;}}}
static void push(int j,float ds,float kd,float (*f_)[NX],float (*P_)[NX],float (*t_)[NX],float (*g_)[NX],float (*Q_)[NX],float (*r_)[NX]){float rd=1/DX;FK{float*restrict U=u[j][k],*restrict V=v[j][k];const float*f=f_[k],*P=P_[k],*t=t_[k],*g=g_[k],*q=Q_[k],*r=r_[k],*D=Dv[j][k],*E=Dv[j-1][k],*a=su[j][k],*b=sv[j][k];
      S_ for(int i=3;i<NX-3;i++){U[i]+=ds*(a[i]-mu_[j][i]*rd*(f[i]-f[i-1]+CP*.5f*(t[i]+t[i-1])*(P[i]-P[i-1]))+kd*(D[i]-D[i-1]));V[i]+=ds*(b[i]-mv_[j][i]*rd*(f[i]-g[i]+CP*.5f*(t[i]+r[i])*(P[i]-q[i]))+kd*(D[i]-E[i]));}}}
static void mass(int j,float ds,int keep,int last){float rd=1/DX;static _Thread_local R3 D,Ml;R1 S;memset(S,0,sizeof S);
  FK{float a=A[k+1]-A[k],b=B[k+1]-B[k];const float*U=u[j][k],*V=v[j][k],*V1=v[j+1][k];float fx[NX+1];
    S_ for(int i=3;i<NX-2;i++)fx[i]=U[i]*(a+b*.5f*(ps[j][i]+ps[j][i-1]))/mu_[j][i];
    S_ for(int i=3;i<NX-3;i++){float d=mm[j][i]*mm[j][i]*rd*(fx[i+1]-fx[i]+V1[i]*(a+b*.5f*(ps[j+1][i]+ps[j][i]))/mv_[j+1][i]-V[i]*(a+b*.5f*(ps[j][i]+ps[j-1][i]))/mv_[j][i]);D[k][i]=d;S[i]+=d;Dv[j][k][i]=d/(a+b*ps[j][i]);}
    if(last)S_ for(int i=3;i<NX-2;i++){Fx[j][k][i]+=fx[i]*ds;Fy[j][k][i]+=ds*V[i]*(a+b*.5f*(ps[j][i]+ps[j-1][i]))/mv_[j][i];if(j==NY-4)Fy[j+1][k][i]+=ds*V1[i]*(a+b*.5f*(ps[j+1][i]+ps[j][i]))/mv_[j+1][i];}}
  R1 c;memset(c,0,sizeof c);memset(Ml[0],0,sizeof(R1));for(int k=1;k<L;k++)S_ for(int i=3;i<NX-3;i++){c[i]+=D[k-1][i];Ml[k][i]=B[k]*S[i]-c[i];}
  if(mc_)memcpy(mc_[j],Ml,sizeof(R3));if(keep)memcpy(M[j],Ml,sizeof(R3));if(last)FK S_ for(int i=3;i<NX-3;i++)Fz[j][k][i]+=Ml[k][i]*ds;
  FK{const float*m0=Ml[k],*m1=Ml[k<L-1?k+1:0],*T=W1[j][k],*Tm=W1[j][MAX(k-1,0)],*Tp=W1[j][MIN(k+1,L-1)],*s_=st[j][k];float a=A[k+1]-A[k],b=B[k+1]-B[k];float*restrict X=th[j][k];/* W1: temperatures at the start of this stage; Ml[0] is zero */
    S_ for(int i=3;i<NX-3;i++)X[i]+=ds*(s_[i]-.5f/(a+b*ps[j][i])*(m0[i]*(T[i]-Tm[i])+m1[i]*(Tp[i]-T[i])));}
  S_ for(int i=3;i<NX-3;i++)W2[j][0][i]=ps[j][i]-ds*S[i];}
static void push2(int j,float ds,float (*c)[L][NX],float (*g)[L][NX],const float (*qq_)[NX]){float rd=1/DX;enum{F,V,E,Z};FK{float*restrict U=u[j][k],*restrict Y=v[j][k];const float*f=c[F][k],*al_=c[V][k],*e=c[E][k],*z=c[Z][k],*q=qn[j][k],*f1=g[F][k],*a1=g[V][k],*e1=g[E][k],*z1=g[Z][k],*q1=qq_[k];
      S_ for(int i=3;i<NX-3;i++){U[i]-=ds*mu_[j][i]*rd*(f[i]-f[i-1]+.5f*(al_[i]+al_[i-1])*(q[i]-q[i-1])+.5f*(e[i]+e[i-1])*(z[i]-z[i-1]));Y[i]-=ds*mv_[j][i]*rd*(f[i]-f1[i]+.5f*(al_[i]+a1[i])*(q[i]-q1[i])+.5f*(e[i]+e1[i])*(z[i]-z1[i]));}}}
static void fast(int n,float ds,int last){float kd=.03f*DX/ds; /* damping of divergent noise. Rows are worked off in one sweep, so that everything stays in the processor's cache */
#pragma omp parallel
  {static _Thread_local float b[2][3][L][NX];static _Thread_local float (*nb)[4][L][NX],(*qk)[L][NX];if(nh&&!nb){nb=al(2*sizeof(*nb));qk=al(2*sizeof(R3));}int me=omp_get_thread_num(),nt=omp_get_num_threads(),a=3+(NY-6)*me/nt,z=3+(NY-6)*(me+1)/nt;
    for(int s=0;s<n;s++){float g=s?.1f:0;press(a-1,g,b[(a-1)&1][0],b[(a-1)&1][1],b[(a-1)&1][2]);if(nh){int o=(a-1)&1;extra(a-1,b[o][0],b[o][1],nb[o][0],nb[o][1],nb[o][2],nb[o][3]);memcpy(qk[o],qn[a-1],sizeof(R3));}
#pragma omp barrier
      for(int j=a;j<z;j++){int o=j&1,p=o^1;press(j,g,b[o][0],b[o][1],b[o][2]);push(j,ds,kd,b[o][0],b[o][1],b[o][2],b[p][0],b[p][1],b[p][2]);if(nh){extra(j,b[o][0],b[o][1],nb[o][0],nb[o][1],nb[o][2],nb[o][3]);memcpy(qk[o],qn[j],sizeof(R3));push2(j,ds,nb[o],nb[p],(const float(*)[NX])qk[p]);}if(j>a){mass(j-1,ds,s==n-1,last);if(nh)nhrow(j-1,ds,last);}}
#pragma omp barrier
      mass(z-1,ds,s==n-1,last);if(nh)nhrow(z-1,ds,last);
#pragma omp barrier
      for(int j=a;j<z;j++){S_ for(int i=3;i<NX-3;i++){psp[j][i]=ps[j][i];ps[j][i]=W2[j][0][i];}}
#pragma omp barrier
    }}}
/* ---- slow part: transport by the wind (fifth order upwind), turning of the earth ---- */
#define ADV5(q,s,c) ((c)*(45*((q)[i+(s)]-(q)[i-(s)])-9*((q)[i+2*(s)]-(q)[i-2*(s)])+((q)[i+3*(s)]-(q)[i-3*(s)]))+fabsf(c)*(20*(q)[i]-15*((q)[i+(s)]+(q)[i-(s)])+6*((q)[i+2*(s)]+(q)[i-2*(s)])-((q)[i+3*(s)]+(q)[i-3*(s)])))
static void slow(void){float c6=1/(60*DX);const int SJ=NX*L;
PAR for(int j=3;j<NY-3;j++)FK{const float*U=u[j][k],*V=v[j][k],*T=th[j][k],*Vp=v[j+1][k],*Um=u[j-1][k];float a=A[k+1]-A[k],b=B[k+1]-B[k],ksp=k<5?.04f*(5-k)/5*DX*DX/120/(DX*DX):0;
    S_ for(int i=3;i<NX-3;i++){float vv=.25f*(V[i]+V[i-1]+Vp[i]+Vp[i-1]),uu=U[i],m=mu_[j][i]*c6;float x=-(ADV5(U,1,uu*m)+ADV5(U,SJ,vv*m)),d=a+b*.5f*(ps[j][i]+ps[j][i-1]);
        if(k)x-=.25f/d*(M[j][k][i]+M[j][k][i-1])*(U[i]-U[i-NX]);if(k<L-1)x-=.25f/d*(M[j][k+1][i]+M[j][k+1][i-1])*(U[i+NX]-U[i]);
        float fe=.5f*(fc[j][i]+fc[j][i-1])+uu*my_[j][i]-vv*mx_[j][i];su[j][k][i]=x+fe*vv+ksp*(U[i+1]+U[i-1]+U[i+SJ]+U[i-SJ]-4*uu);}
    S_ for(int i=3;i<NX-3;i++){float uu=.25f*(U[i]+U[i+1]+Um[i]+Um[i+1]),vv=V[i],m=mv_[j][i]*c6;float x=-(ADV5(V,1,uu*m)+ADV5(V,SJ,vv*m)),d=a+b*.5f*(ps[j][i]+ps[j-1][i]);
        if(k)x-=.25f/d*(M[j][k][i]+M[j-1][k][i])*(V[i]-V[i-NX]);if(k<L-1)x-=.25f/d*(M[j][k+1][i]+M[j-1][k+1][i])*(V[i+NX]-V[i]);
        float fe=.5f*(fc[j][i]+fc[j-1][i])+uu*my_[j][i]-vv*mx_[j][i];sv[j][k][i]=x-fe*uu+ksp*(V[i+1]+V[i-1]+V[i+SJ]+V[i-SJ]-4*vv);}
    S_ for(int i=3;i<NX-3;i++){float uu=.5f*(U[i]+U[i+1]),vv=.5f*(V[i]+Vp[i]),m=mm[j][i]*c6;st[j][k][i]=-(ADV5(T,1,uu*m)+ADV5(T,SJ,vv*m))+ksp*.5f*(T[i+1]+T[i-1]+T[i+SJ]+T[i-SJ]-4*T[i]);}}}
static void sloww(void){float c6=1/(60*DX);const int SJ=NX*L;
PAR for(int j=3;j<NY-3;j++)FK{int ku=MAX(k-1,0),kd=k?k+1:1;float a=A[k+1]-A[ku],b=B[k+1]-B[ku];const float*U=u[j][ku],*Y=u[j][k],*V=v[j][ku],*G=v[j][k],*V1=v[j+1][ku],*G1=v[j+1][k],*X=w[j][k],*Xu=w[j][ku],*Xd=kd<L?w[j][kd]:wsf[j],*m_=M[j][k];
    S_ for(int i=3;i<NX-3;i++){float uu=.25f*(U[i]+U[i+1]+Y[i]+Y[i+1]),vv=.25f*(V[i]+V1[i]+G[i]+G1[i]),m=mm[j][i]*c6;sw[j][k][i]=-(ADV5(X,1,uu*m)+ADV5(X,SJ,vv*m))-(k?m_[i]*(Xd[i]-Xu[i])/(a+b*ps[j][i]):0);}}}
/* ---- transport of vapour, cloud, rain and snow: third order, no new extremes, exact mass (Leonard) ---- */
static inline float face(float qu,float qc_,float qd,float c){float f=.5f*(qd+qc_)-.5f*c*(qd-qc_)-(1-c*c)/6*(qd-2*qc_+qu),r=qu+(qc_-qu)/MAX(c,1e-3f),lo=MIN(qc_,qd),hi=MAX(qc_,qd),rl=MIN(qc_,r),rh=MAX(qc_,r);lo=MAX(lo,rl);hi=MIN(hi,rh);return lo>hi?qc_:CLIP(f,lo,hi);}
static void tracers(void){float rd=1/DX;const int SJ=NX*L; /* Fx.. hold the mass that crossed each face during the step */
PAR for(int j=0;j<NY;j++)FK{float a=A[k+1]-A[k],b=B[k+1]-B[k];S_ FI d1[j][k][i]=a+b*ps0[j][i];}
  for(int n=0;n<6;n++){if((n==4&&!smo)||(n==5&&!gra))continue;float (*q)[L][NX]=Q[n],(*w)[L][NX]=W2;
PAR for(int j=0;j<NY;j++)FK{float f[NX+1];const float*x=q[j][k],*F=Fx[j][k],*d=d1[j][k];if(j<3||j>=NY-3){memcpy(w[j][k],x,sizeof(R1));continue;}
      S_ for(int i=3;i<NX-2;i++){float g=F[i]*rd,c1=g/d[i-1]*mm[j][i-1]*mm[j][i-1],c2=-g/d[i]*mm[j][i]*mm[j][i];f[i]=g*(g>0?face(x[i-2],x[i-1],x[i],c1):face(x[i+1],x[i],x[i-1],c2));}
      memcpy(w[j][k],x,sizeof(R1));S_ for(int i=3;i<NX-3;i++){float m2=mm[j][i]*mm[j][i],dn=d[i]-m2*rd*(F[i+1]-F[i]);w[j][k][i]=(x[i]*d[i]-m2*(f[i+1]-f[i]))/dn;d2[j][k][i]=dn;}}
PAR for(int j=3;j<NY-3;j++){static _Thread_local R3 fs,fn,D;/* flux through the south and north face of this row */
      for(int e=0;e<2;e++){int jj=j+e;FK{const float*x=w[jj][k],*F=Fy[jj][k];float*f=e?fn[k]:fs[k];S_ for(int i=3;i<NX-3;i++){float g=F[i]*rd,da=d2[jj-1][k][i],db=d2[jj][k][i];da=da>0?da:d1[jj-1][k][i];db=db>0?db:d1[jj][k][i];float c1=g/da*mm[jj-1][i]*mm[jj-1][i],c2=-g/db*mm[jj][i]*mm[jj][i];f[i]=g*(g>0?face(x[i-2*SJ],x[i-SJ],x[i],c1):face(x[i+SJ],x[i],x[i-SJ],c2));}}}
      float (*o)[NX]=q[j];FK S_ for(int i=3;i<NX-3;i++){float m2=mm[j][i]*mm[j][i],d=d2[j][k][i],dn=d-m2*rd*(Fy[j+1][k][i]-Fy[j][k][i]);o[k][i]=(w[j][k][i]*d-m2*(fn[k][i]-fs[k][i]))/dn;D[k][i]=dn;}
      /* up and down */
      static _Thread_local float g[L+1][NX];memset(g,0,sizeof g);for(int k=1;k<L;k++){int ku=MAX(k-2,0),kd=MIN(k+1,L-1);S_ for(int i=3;i<NX-3;i++){float m=Fz[j][k][i];g[k][i]=m*(m>0?face(o[ku][i],o[k-1][i],o[k][i],m/D[k-1][i]):face(o[kd][i],o[k][i],o[k-1][i],-m/D[k][i]));}}
      FK S_ for(int i=3;i<NX-3;i++){float ma=Fz[j][k][i],mb=k<L-1?Fz[j][k+1][i]:0;o[k][i]=MAX((o[k][i]*D[k][i]+g[k][i]-g[k+1][i])/(D[k][i]+ma-mb),n?0.f:1e-8f);}}}}
/* ---- physics, one west-east row at a time ---- */
#define NGP 9
/* heat radiation: nine kinds of wavelengths with different absorption by vapour (kh), carbon dioxide (kd) and the vapour continuum (kn); weights at 273 K and their change with temperature */
static float gw[NGP]={.1934,.0644,.0645,.0510,.0192,.2665,.0614,.1086,.1711},gt[NGP]={-.03,-.02,-.01,0,0,0,0,.03,.03},kh[NGP]={64.2,3.97,3.27,.184,.404,.220,.175,.00262,.00112},kd[NGP]={0,0,0,0,21.7,.166,.022,0,0},kn[NGP]={0,0,0,0,0,0,.0092,.0092,.0092}; /* fitted to the known clear-sky fluxes and cooling of the five standard atmospheres: within 2 W/m2 and .4 K a day */
static void lwrad(int n,float (*T)[NX],float (*p)[NX],float (*dp)[NX],float (*q)[NX],float (*tc)[NX],const float*ts,float (*net)[NX],float*dn0,float*olr){ /* net[k]: upward minus downward at the top of layer k; k=L: ground */
  static _Thread_local float tr[L][NX],bb[L][NX];float d[NX],up[NX];memset(net,0,sizeof(float)*(L+1)*NX);for(int i=0;i<n;i++)dn0[i]=olr[i]=0;FK S_ for(int i=0;i<n;i++)bb[k][i]=SIG*T[k][i]*T[k][i]*T[k][i]*T[k][i];
  for(int g=0;g<NGP;g++){FK S_ for(int i=0;i<n;i++){float m=1.66f*dp[k][i]/GR,x=p[k][i]*1e-5f,e=q[k][i]*p[k][i]*1.608e-3f;tr[k][i]=expf(-m*(q[k][i]*(kh[g]*(.15f+.85f*x)+kn[g]*e*(1+.02f*(288-T[k][i])))+kd[g]*1e-3f*(.1f+.9f*x))-tc[k][i]);}
    for(int i=0;i<n;i++)d[i]=0;FK S_ for(int i=0;i<n;i++){net[k][i]-=d[i];d[i]=d[i]*tr[k][i]+(gw[g]+gt[g]*(T[k][i]-273)*.01f)*bb[k][i]*(1-tr[k][i]);}
    S_ for(int i=0;i<n;i++){net[L][i]-=d[i];dn0[i]+=d[i];float b=ts[i]*ts[i];up[i]=(gw[g]+gt[g]*(ts[i]-273)*.01f)*SIG*b*b;net[L][i]+=up[i];}
    for(int k=L-1;k>=0;k--)S_ for(int i=0;i<n;i++){up[i]=up[i]*tr[k][i]+(gw[g]+gt[g]*(T[k][i]-273)*.01f)*bb[k][i]*(1-tr[k][i]);net[k][i]+=up[i];}S_ for(int i=0;i<n;i++)olr[i]+=up[i];}}
static inline float cosz(float la,float lo,float h){float de=-.40910f*cosf(6.2832f*(doy+10)/365.25f),b_=6.2832f*(doy-81)/364,eq=9.87f*sinf(2*b_)-7.53f*cosf(b_)-1.5f*sinf(b_),ha=((h+eq/60)/24+lo/360)*6.2832f-3.14159f;/* eq: minutes the sun is ahead of the clock */float c=sinf(la)*sinf(de)+cosf(la)*cosf(de)*cosf(ha);return MAX(c,0.f);}
static inline float ozone(float u){return .118f*u/powf(1+138.6f*u,.805f)+.02118f*u/(1+.042f*u+.000323f*u*u);}
static inline float vap(float w){return 2.9f*w/(powf(1+141.5f*w,.635f)+5.925f*w);} /* sunlight absorbed by w g/cm2 of vapour (Lacis and Hansen 1974) */
/* cloud that the weather satellites see goes straight to the radiation (CLD=file of skycast.py): share of the sky and height of its top, as seen before the start, moved and kept after it. Full weight P_CLW up to the start, then fading: for sunlight to a third after P_CLT hours (tried on two days: 4 h is too short), for the heat rays after P_CLN hours (at night it helps for about 3 hours, later the model's own cloud is as good).
   Only the sun's and the heat rays are changed, no water is put into the air (that had gone within an hour). Under high cloud (top above 450 mb) the model's own lower cloud stays; where clear sky is seen the model's cloud loses its share */
static float P_CLW=1,P_CLT=10,P_CLN=5,P_CLH=3.5f;/* high cloud (top above 450 mb) moves off or thins out sooner: Kansas on 31 Dec 2026 was better for 3 hours and worse from the fourth on */static int ncl=0;static float *clh,(*clc)[NY][NX],(*clp)[NY][NX],(*clt)[NY][NX],(*cle)[NY][NX]; /* share, top (mb), optical depth for sunlight, share of the heat rays that it holds back */
static void skyseen(int j,float (*p)[NX],float (*T)[NX],float (*tc)[NX],float (*ts_)[NX],double t){
  int a=0;while(a<ncl-1&&clh[a+1]<=t)a++;int b=MIN(a+1,ncl-1);float f=b>a?CLIP((t-clh[a])/(clh[b]-clh[a]),0.,1.):0.f,h=MAX(t,0.),w0=P_CLW*expf(-h*h/(P_CLT*P_CLT)),wl0=P_CLW*expf(-h*h/(P_CLN*P_CLN)),wh=P_CLW*expf(-h*h/(P_CLH*P_CLH));if(w0<.02f)return;
  for(int i=0;i<NX;i++){if(clc[a][j][i]<0||clc[b][j][i]<0)continue;
#define AB(x) (x[a][j][i]+(x[b][j][i]-x[a][j][i])*f)
    float c=AB(clc),od=AB(clt),em=AB(cle),top=(f<.5f?clp[a]:clp[b])[j][i]*100.f,x[L],own=0,w=w0,wl=wl0;if(c>.05f&&top>10000.f&&top<45000.f){w=MIN(w,wh);wl=MIN(wl,wh);}int kt=-1;if(c>.05f&&top>10000.f)for(kt=3;kt<L-3&&p[kt][i]<top;kt++);
    for(int k=0;k<L;k++){x[k]=tc[k][i]*(c<=.05f?0.f:kt>=0&&k<kt-1?(c<.9f?c:0.f):MIN(1.f,c+.1f));own+=ts_[k][i];} /* above the top there is nothing, clear gaps thin out the rest */
    if(kt>=0)for(int k=kt;k<kt+2;k++)x[k]=MAX(x[k],-.5f*logf(1-MIN(em,.98f)));
    float g=own>.01f?MIN(od/own,1.f):1.f,more=MAX(od-own,0.f);int k0=kt>=0?kt:L-8; /* sunlight: as thick in all as it was seen */
    for(int k=0;k<L;k++){tc[k][i]+=wl*(x[k]-tc[k][i]);ts_[k][i]+=w*(ts_[k][i]*g+(k==k0||k==k0+1?.5f*more:0.f)-ts_[k][i]);}}}
static float P_LWC=.1f,P_SHD=.7f/* clouds are lumpy: a mean depth shades more than the lumps do (Cahalan 1994) */,P_ECC=1;static void radrow(int j,double every){static _Thread_local float T[L][NX],p[L][NX],dp[L][NX],q[L][NX],tc[L][NX],ts_[L][NX],net[L+1][NX];R1 olr,s,clear,xl_;for(int i=0;i<NX;i++)clear[i]=1;
  FK S_ FI{float d=A[k+1]-A[k]+(B[k+1]-B[k])*ps[j][i],pp=A[k]+B[k]*ps[j][i]+d/2,x=expf(KAP*logf(pp*1e-5f)),t=th[j][k][i]*x;T[k][i]=t;p[k][i]=pp;dp[k][i]=d;q[k][i]=qv[j][k][i];
      float rh=qv[j][k][i]/qsm(t,pp),rc=pp>.85f*ps[j][i]?.90f:.80f,cf=rh>rc?1-sqrtf(MAX((1-rh)/(1-rc),0.f)):0.f;cf=MIN(cf,1.f);float w=qc[j][k][i],in=.05f*qsm(t,pp);/* thin cloud between the model's cells */w=MAX(w,cf*cf*MIN(in,2e-4f));cf=qc[j][k][i]>1e-5f?MAX(cf,.6f+.4f*MIN(qc[j][k][i]*1e4f,1.f)):cf;
      float f=fliq(t),m=d/GR,kl=1.66f*(f*95.f+(1-f)*45.f),x1=m*(kl*w+1.66f*6*qs[j][k][i]),tl=cf>.01f?-logf(1-MIN(cf,.999f)*(1-expf(-x1/cf))):0.f;tc[k][i]=tl;/* sunlight: optical depth */ts_[k][i]=m*(w*(f*150.f+(1-f)*60.f)+12*qs[j][k][i])*(cf>.01f?cf:0.f);}
  if(ncl)skyseen(j,p,T,tc,ts_,tnow+every/2);
  R1 ts;S_ FI{ts[i]=Ts[j][i];}lwrad(NX,T,p,dp,q,tc,ts,net,glw[j],olr);/* goes together with P_SKIN 8 (was 12) and P_TAIL 4 (was 8): tried on 5 cases of 28 and 29 Dec 2026, Colorado, Kansas, Arizona and the Carolinas, day and night */
  if(P_LWC>0)S_ FI{float t=T[L-1][i],e=P_LWC*MAX(SIG*t*t*t*t-glw[j][i],0.f);glw[j][i]+=e;float m=0;for(int k=L-1;k>=0&&p[k][i]>ps[j][i]-15000;k--)m+=dp[k][i];xl_[i]=m>0?e/m:0;}else memset(xl_,0,sizeof xl_);/* a clear, dry sky sends down more heat than the bands above give: 13 to 30 W/m2 against NOAA's analyses over Kansas and Arizona, 28 Dec 2026. The lowest 150 mb pay for it */
  R1 tau,wv;memset(tau,0,sizeof tau);memset(wv,0,sizeof wv);FK S_ FI{tau[i]+=ts_[k][i];wv[i]+=q[k][i]*dp[k][i]/GR*.1f*p[k][i]*1e-5f;}
  R1 sm_;memset(sm_,0,sizeof sm_);if(smo)FK S_ FI sm_[i]+=4.5e-6f*sk[j][k][i]*dp[k][i]/GR; /* smoke dims the sun */
  float S0_=1361*(1+.0334f*P_ECC*cosf(6.2832f*(doy-3)/365.25f));/* the earth is nearest to the sun on 3 January */ R1 cz,fa,mu;S_ FI{float c=cosz(lat[j][i],lon[j][i],hourUTC+every/2);cz[i]=c;mu[i]=35/sqrtf(1224*c*c+1);}
  S_ FI{float c=MAX(cz[i],.03f),a=.15f*P_SHD*tau[i]/(c+.6f+.15f*P_SHD*tau[i]),al_=wet[j][i];/* albedo of the ground */float ray=.219f/(1+.816f*c),o3=ozone(.32f*mu[i]),t=(.647f-ray*.647f-o3)+(.353f-vap(mu[i]*wv[i]));t=MAX(t,.05f)*.965f;/* dust */t*=expf(-.3f*sm_[i]*MIN(1/c,4.f));s[i]=t*(1-a)*(1-.04f*MIN(tau[i]*.1f,1.f))/(1-al_*(a*.9f+.0685f));gsw[j][i]=S0_*s[i];cldc[j][i]=a;fa[i]=S0_*cz[i]*(1-.7f*a);}
  R1 c0;memset(c0,0,sizeof c0);FK S_ FI{float w=c0[i]+q[k][i]*dp[k][i]/GR*.1f*p[k][i]*1e-5f,ab=vap(mu[i]*w)-vap(mu[i]*c0[i]);c0[i]=w;float sw=fa[i]*(ab+.05f*MIN(ts_[k][i]*.05f,1.f)*(tau[i]>1?1.f:0.f));
      hr[j][k][i]=(net[k+1][i]-net[k][i]+sw)*GR/(CP*dp[k][i])-(p[k][i]>ps[j][i]-15000?xl_[i]*GR/CP:0);}} /* K/s */
static float rnd_(float x){return x;}
static void tri(int kt,float (*a)[NX],float (*b)[NX],float (*c)[NX],float (*x)[NX]){static _Thread_local float e[L][NX];S_ FI{e[kt][i]=c[kt][i]/b[kt][i];x[kt][i]/=b[kt][i];}
  for(int k=kt+1;k<L;k++)S_ FI{float d=1/(b[k][i]-a[k][i]*e[k-1][i]);e[k][i]=c[k][i]*d;x[k][i]=(x[k][i]-a[k][i]*x[k-1][i])*d;}for(int k=L-2;k>=kt;k--)S_ FI x[k][i]-=e[k][i]*x[k+1][i];}
/* in winter the leaves of grass and crops are dead: what comes through them meets twice the resistance (tested 30 and 31 Dec 2026), nothing of it from April to October */static float P_PSI=1,P_PSQ=1,P_QH=0,P_SNC=1,P_BIO=.5f,P_DORM=1,P_SCR=0,P_LAG=5400,P_QST=0,P_LGT=1800;
#define RSW (P_RS*(1+P_DORM*MAX(0.f,cosf(6.2832f*(doy-20)/365.25f))))
static float P_RD=6,P_RN=0;/* night evaporation held down: helps deserts at sunset, but Colorado nights turn 3 F too dry (tried 29 Dec 2026) */ static float P_ENT=1;/* mixing at the top of the sunny layer */ static float P_SKIN=8,P_CZIL=.1,P_TAIL=4,P_LAM=150,P_AUT=1,P_RS=1,P_CU=1;
/* radar: in the hours before the start the rain that fell is known. Where the model rains less than the radar saw, the column is moistened and warmed as rain would; where it rains and the radar saw none, its cloud is dried out */
static float (*rad_)[NY][NX],(*rnow)[NX],(*aloft)[NX],(*noecho)[NX],(*etop)[NX],(*dries)[NX],rwt=1,*slot_;static int nrad,nslot;static float rtail=0; /* hours after the start with radar */static float P_SOIL=1,P_SOILN=.3f,P_SOILV=10;/* bare deserts have a dry crust */static float(*soilw)[NX]=0;static A2 rmod,dewm,rwas;static float P_DEW=1,P_WDAY=1;static float P_RAD=1,P_VIR=1,P_SLOT=1,P_EVA=.7f,P_EVR=.3f,P_HEAT=.5f,P_WET=1200;
/* with the radar pictures (echo.py) three kinds of "no rain at the ground" are told apart:
   echo aloft, dry below (rain or snow that dries up on its way down): the cloud up there is real and stays or is moistened, up to the top of the echo; rain that the model brings down anyway is dried up in the air under it
   no echo at all (dry slot, clear air): the model's rain and snow go, also those aloft that never reach its ground, and the air that made them is dried a little
   nothing known from pictures: as before */
static void radar(int j,float d,float T[L][NX],float p[L][NX],float dp[L][NX],float z[L][NX]){S_ for(int i=3;i<NX-3;i++){float o=rnow[j][i],m=rmod[j][i],W=P_RAD*rwt,a=aloft?aloft[j][i]:0,c=noecho?noecho[j][i]:0,tp=etop&&etop[j][i]>.3f?MAX(etop[j][i]*1000-zs[j][i],1500.f):0;int seen=o>=0;
  if(aloft&&a>.05f&&tp>0&&(!seen||o<.3f)){float zb=MAX(1800.f,tp-4500.f),w=a*P_VIR*rwt; /* cloud and falling snow or rain between these heights */
    for(int k=0;k<L;k++)if(z[k][i]>zb&&z[k][i]<tp+300){float q=qv[j][k][i],Qx=.97f*qsm(T[k][i],p[k][i]);if(Qx>q)qv[j][k][i]=q+(Qx-q)*w*MIN(1.f,(z[k][i]-zb)/600)*d/2400;}}
  if(aloft){ /* water that dries up on its way down cools the air it falls through and makes it moister: all of it under an echo that never reaches the ground, a part of what the model's own rain lacks otherwise */
    float ra=0,hi=2500,lo_=0;if(tp>0&&a>.05f&&(!seen||o<.3f)){ra=dries[j][i]*P_EVA*(seen?1-o/.3f:.5f);hi=MAX(2200.f,tp-4500.f);lo_=500;}else if(o>.25f&&o>m*3600)ra=(o-m*3600)*P_EVR;
    if(ra>.02f){float s=0,g[L];for(int k=0;k<L;k++){g[k]=z[k][i]<hi&&z[k][i]>lo_?MAX(.93f*qsm(T[k][i],p[k][i])-qv[j][k][i],0.f):0;s+=g[k]*dp[k][i]/GR;}
      if(s>1e-4f){float f=MIN(ra/3600*rwt/s,1/2400.f)*d;for(int k=0;k<L;k++)if(g[k]>0){qv[j][k][i]+=f*g[k];T[k][i]-=(T[k][i]<272?LV+LF:LV)/CP*f*g[k];}}}}
  if(aloft&&c>.5f){float w=(c-.5f)*2*P_SLOT*rwt;for(int k=0;k<L;k++)if(p[k][i]>2e4f&&z[k][i]>300){float r=(qr[j][k][i]+qs[j][k][i])*p[k][i]/(R*T[k][i]);if(r>3e-5f){float f=1-w*d/1200,q=qv[j][k][i],Qx=.93f*qsm(T[k][i],p[k][i]);qr[j][k][i]*=f;qs[j][k][i]*=f;if(q>Qx)qv[j][k][i]=q-(q-Qx)*w*d/1800;}}}
  if(!seen)continue;o/=3600;
  if(o>.25f/3600&&o>1.1f*m){float w=(o-m)/o*W,need=MIN(o-m,12.f/3600);float s=0,ph[L];for(int k=0;k<L;k++){float x=p[k][i]/ps[j][i];ph[k]=x>.35f&&x<.93f?sinf(3.14159f*(x-.35f)/.58f):0;if(tp>0&&z[k][i]>MAX(tp,3000.f)+500)ph[k]=0;s+=ph[k]*dp[k][i]/GR;}
    if(s>0)for(int k=0;k<L;k++)if(ph[k]>0){float q=qv[j][k][i],Qx=.98f*qsm(T[k][i],p[k][i]);if(Qx>q){float dq=(Qx-q)*w*MIN(1.f,2*ph[k])*d/P_WET;qv[j][k][i]=q+dq;}T[k][i]+=LV*need*w*P_HEAT*ph[k]/(s*CP)*d;}}
  else if(m>o+.15f/3600&&m>1.3f*o&&(land[j][i]>.5f||c>.5f)){float w=(m-o)/m*W;if(T2[j][i]<274.5f)w*=.3f+.7f*c;if(lon[j][i]<-105)w*=.3f+.7f*c;
    if(a>.3f&&P_VIR>0){for(int k=0;k<L;k++)if(z[k][i]>80&&z[k][i]<2500){float q=qv[j][k][i],Qx=.72f*qsm(T[k][i],p[k][i]);if(q>Qx)qv[j][k][i]=q-(q-Qx)*w*d/1500;}}
    else for(int k=0;k<L;k++)if(p[k][i]<ps[j][i]-4e3f&&p[k][i]>2.5e4f){float q=qv[j][k][i],Qx=.85f*qsm(T[k][i],p[k][i]);if(q>Qx)qv[j][k][i]=q-(q-Qx)*w*d/1500;float f=1-w*d/1500;qc[j][k][i]*=f;qr[j][k][i]*=f;qs[j][k][i]*=f;}}}}
static void radtime(void){ /* which piece of time the radar maps are for */
  if(nslot){rnow=aloft=noecho=etop=dries=0;for(int n=0;n<nslot;n++)if(tnow>=slot_[3*n]-1e-6&&tnow<slot_[3*n+1]-1e-6){rnow=rad_[5*n];aloft=rad_[5*n+1];noecho=rad_[5*n+2];etop=rad_[5*n+3];dries=rad_[5*n+4];rwt=slot_[3*n+2];}return;}
  int nb=nrad-(rtail>0),q=(int)floor(tnow+nb+1e-6);rnow=tnow<-1e-6?(q>=0&&q<nb?rad_[q]:0):tnow<rtail-1e-6?rad_[nb]:0;}
/* graupel and hail in one layer of one column (rates after Lin et al. 1983 and Hong and Lim 2006, one mean density): falls, sweeps up cloud drops and rain, forms where rain meets ice, melts below the freezing level */
static float N0G=4e4f,RHG=900.f; /* hail that can grow large (4e5 and 600 stayed under 1 inch where 3 to 4 inches fell, Sept 20, 2026) */
/* Little graupel is small and soft, much of it is large hard hail: the number of stones follows from how much there is (after Thompson et al. 2004 and 2008), and what falls out of a core keeps its size on the way down.
   One fixed mix of hail made winter showers far too strong on the radar picture: 50 dBZ on 11-13 % of the rainy places, 0.05 % seen (31 Dec 2026). P_GV=1 in the half-mile box only: the 1.5-mile box has too few echoes over 45 dBZ as it is */
static float P_GV=0,P_N0Q=200,P_N0X=4e6f,RHL=400.f;static float (*n0f)[L][NX];
static inline float gdens(float n0){return P_GV>0&&n0>N0G?RHG+(RHL-RHG)*MIN(logf(n0/N0G)/logf(P_N0X/N0G),1.f):RHG;}
static inline void hailcell(float d,float r,float m,float sq,float P,float*T,float*q,float*li,float*ra,float*s,float gn,float*G,float*f,float*nm,float*n0o){float g=*G+gn,t=*T,N0G_=N0G,RHG_=RHG;
  if(t<273.15f&&*ra>5e-5f&&*s>5e-5f){float y=1-expf(-d*2.5f*(*ra+*s)),a=*ra*y*(*s/(*ra+*s)),b=*s*y*(*ra/(*ra+*s));*ra-=a;*s-=b;g+=a+b;t+=LF/CP*a;}
  if(P_GV>0){float gf=*f*d/m,ga=g+gf+1e-9f,a=CLIP(P_N0Q/ga,N0G,P_N0X);if(*nm<a&&gf>1e-7f)a=expf((gf*logf(*nm)+(ga-gf)*logf(a))/ga);N0G_=*nm=a;RHG_=gdens(a);}*n0o=N0G_;float c=r*g+1e-9f,l=sqrtf(sqrtf(3.1416f*RHG_*N0G_/c)),v=MIN(330*17.84f/6*sqrtf(RHG_/500)*expf(-.8f*logf(l))*sq,30.f),x=d*v*r/m;g=(g+*f*d/m)/(1+x);*f=g*x*m/d;
  if(g>1e-7f){float il=1/l,cw=.785f*N0G_*330*4.694f*expf(-3.8f*logf(l))*sq,y=*li*(1-expf(-d*cw));*li-=y;if(t<273.15f){g+=y;t+=LF/CP*y;}else *ra+=y;
    if(*ra>1e-6f&&t<273.15f){float lr=sqrtf(sqrtf(3.1416f*1000*8e6f/(r**ra))),ir=1/lr,vr=36.34f*powf(r**ra*1e-3f,.1364f)*sq,ce=9.87f*8e6f*N0G_*fabsf(v-vr)*1000/r*(5*ir*ir*ir*ir*ir*ir*il+2*ir*ir*ir*ir*ir*il*il+.5f*ir*ir*ir*ir*il*il*il);y=MIN(ce*d,*ra*.8f);float mxf=MAX(273.15f-t,0.f)*CP/LF;y=MIN(y,mxf);*ra-=y;g+=y;t+=LF/CP*y;}
    float ka=.024f+7e-5f*(t-273.15f),dv=2.2e-5f*(1e5f/P),ve=.78f*il*il+.31f*.85f*1.827f*sqrtf(330*sq/1.4e-5f)*expf(-2.9f*logf(l));
    if(t>273.15f){float w_=ka*(t-273.15f)+LV*dv*r*(*q-3.8e-3f*1e5f/P);y=MAX(w_,0.f)*2*3.1416f*N0G_/(r*LF)*ve*d;y=MIN(MIN(y,g),(t-273.15f)*CP/LF);g-=y;*ra+=y;t-=LF/CP*y;}
    else{float Qi=qsi(t,P),ls=LV+LF,ab=ls*ls/(ka*RV*t*t)+1/(r*Qi*dv);y=(*q/Qi-1)*2*3.1416f*N0G_/(r*ab)*ve*d;float cap=(*q-Qi)/(1+ls*ls*Qi/(CP*RV*t*t));y=*q>Qi?MIN(y,.5f*cap):MAX(MAX(y,cap),-g);*q-=y;g+=y;t+=ls/CP*y;}}
  *T=t;*G=g;}
static A2 q2x,t2x;static int lab=0; /* a flat world without sun or friction, to test single storms */
static void physrow(int j,float d,int cu){
  static _Thread_local R3 T,p,dp,ex,z,uc,vc,tl,qt,rho,Km,Kh,a,b,c,ah,bh,ch,N2,th0,qi;static _Thread_local float zh[L+1][NX],pi_[L+1][NX];R1 rb;memcpy(rb,rain[j],sizeof rb);R1 psr,thv0,wsp,rib,cdm,cdh,H,E,us_,hp,ztop;
  S_ FI{psr[i]=ps[j][i];zh[L][i]=0;}
  FK S_ FI{float b1=A[k+1]+B[k+1]*ps[j][i],a1=A[k]+B[k]*ps[j][i],P=.5f*(a1+b1),x=expf(KAP*logf(P*1e-5f));dp[k][i]=b1-a1;p[k][i]=P;ex[k][i]=x;T[k][i]=th[j][k][i]*x;th0[k][i]=th[j][k][i];rho[k][i]=P/(R*T[k][i]*(1+.608f*qv[j][k][i]));}
  for(int k=L-1;k>=0;k--)S_ FI{float h=dp[k][i]/(GR*rho[k][i]);z[k][i]=zh[k+1][i]+.5f*h;zh[k][i]=zh[k+1][i]+h;}
  FK S_ for(int i=0;i<NX;i++){int i1=i<NX-1?i+1:i;uc[k][i]=.5f*(u[j][k][i]+u[j][k][i1]);vc[k][i]=.5f*(v[j][k][i]+v[MIN(j+1,NY-1)][k][i]);}
  static _Thread_local R3 uo,vo;memcpy(uo,uc,sizeof uo);memcpy(vo,vc,sizeof vo);
  if(lab){FK S_ FI tu[j][k][i]=tv[j][k][i]=0;goto water;}
  /* 1 radiation */ FK S_ FI T[k][i]+=hr[j][k][i]*d;
  /* 2 surface: drag, heat and moisture exchange, energy balance of the ground */
  R1 cxr,cyr;if(cur){memcpy(cxr,cx[j],sizeof cxr);memcpy(cyr,cy[j],sizeof cyr);}else{memset(cxr,0,sizeof cxr);memset(cyr,0,sizeof cyr);}
  int k1=L-1;S_ FI{float la=land[j][i],sn=MIN(swe[j][i]/20,1.f),ic=ice[j][i]>.5f?1.f:0.f,ux_=la>.5f||ic>.5f?0:cxr[i],uy_=la>.5f||ic>.5f?0:cyr[i],ur=uc[k1][i]-ux_,vr=vc[k1][i]-uy_,w2=ur*ur+vr*vr,w=sqrtf(w2+.25f),z1=z[k1][i];int sol=la>.5f||ic>.5f;
    float zo=sol?(la>.5f?z0m[j][i]*(1-.3f*sn*(z0m[j][i]<.3f)):.001f):MAX(1.5e-5f+.018f*(.0012f*w*w)/GR,2e-5f);float zt=sol?zo*P_CZIL:MAX(1e-5f,MIN(1.1e-4f,5.5e-5f*powf(MAX(zo*w*.04f/1.5e-5f,.1f),-.6f)));
    float t1=T[k1][i]*expf(KAP*logf(psr[i]/p[k1][i])),ts=sol?Ts[j][i]:sst[j][i];/* t1: brought down to the ground */
    float tv1=t1*(1+.608f*qv[j][k1][i]),q0=qsm(ts,psr[i]),be=1;float tvs=ts*(1+.608f*(la>.5f?qv[j][k1][i]:q0));
    float conv=tvs>tv1?1.2f*cbr(GR/tv1*(tvs-tv1)*800*.01f*w):0;w=sqrtf(w2+conv*conv+.09f);float ri=GR*z1*(tv1-tvs)/(tv1*w*w),lm=logf(z1/zo+1),lh=logf(z1/zt+1),cn=.16f/(lm*lm),chn=.16f/(lm*lh);
    float fs=ri>0?1/(1+10*ri*(1+P_TAIL*ri)):0,cc=sqrtf(MAX(-ri,0.f)*(z1/zo+1)),fm=ri>0?fs:1-9.4f*ri/(1+7.4f*9.4f*cn*cc),fh=ri>0?fs:1-9.4f*ri/(1+5.3f*9.4f*chn*cc);
    float rs_=0,wf_=0;float cm=cn*fm,chh=chn*fh,r=rho[k1][i],ga=r*chh*w;/* kg/m2/s */
    if(sol){float dry=la>.5f?1.f:0.f,sun=gsw[j][i]*cosz(lat[j][i],lon[j][i],hourUTC),alb=wet[j][i],swn=sun*(1-alb),q1=qv[j][k1][i];
      float lam=la>.5f?(sn>.4f?CLIP(28/swe[j][i],.8f,7.f):P_SKIN*(1+z0m[j][i]*1.5f)):6.f,rs=0;if(dry*(1-sn)>0){float rd=90.f/MAX(veg[j][i]*.01f,.15f)/MIN(1.f,MAX(.15f,(Ts[j][i]-268)/25)),dl=CLIP(sun/100,0.f,1.f),gs=0;if(P_SOIL>0&&soilw){/* wet ground between the leaves gives off water by itself, in winter too: resistance of the soil after its wetness (Sakaguchi and Zeng 2009), frozen ground a fifth of that */float S=soilw[j][i];gs=CLIP((veg[j][i]-P_SOILV)/15,.1f,1.f)*(1-veg[j][i]*.01f)/(P_SOIL*expf(8.206f-4.255f*S))*(dl+P_SOILN*(1-dl))*(Ts[j][i]<272?.2f:1.f);}rs=P_RN>0?RSW*(1-sn)/(dl/rd+(1-dl)/(P_RN*MAX(rd,600.f))):RSW*(1-sn)*(sun>50?rd:600.f*(1+P_RD*CLIP((Ts[j][i]-273)/8,0.f,1.f)*CLIP((35-veg[j][i])/20,0.f,1.f)));if(gs>0)rs=1/(1/MAX(rs,1.f)+gs);/* P_RD: warm, bare desert ground gives off less after dark */}/* after dark leaves close and dry ground gives off little: never more than by day (deserts and plains were 5-6 F too moist after sunset, Dec 2026) */be=q0>q1?1/(1+rs*chh*w):1;
      /* dew, frost and wet ground after rain (mm of water): it evaporates freely, before anything has to come through leaves and soil. Without it the air stays too dry on mornings after a damp night */
      float wf=0;if(la>.5f&&P_DEW>0){if(dewm[j][i]<0){dewm[j][i]=.15f*CLIP((q1/qsm(t1,psr[i])-.8f)/.15f,0.f,1.f);rwas[j][i]=rain[j][i];}dewm[j][i]=MIN(dewm[j][i]+MAX(rain[j][i]-rwas[j][i],0.f),1.5f*P_DEW);rwas[j][i]=rain[j][i];if(q0>q1){wf=MIN(dewm[j][i]/.15f,1.f);be=wf+(1-wf)*be;}}rs_=rs;wf_=wf;
      /* the upper inches of the snow store warmth themselves (sqrt(conductivity*density*heat/(2*daily frequency))): without that its skin is too cold at night and too warm by day */float cs_=la>.5f&&sn>.4f?P_SNC*24000.f*MIN(1.f,swe[j][i]/12)/d:0;if(la>.5f)cs_+=P_BIO*(15000.f*(1-sn)+60000.f*MIN(z0m[j][i],1.f))/d;/* leaves, wood, litter and the uppermost half inch of soil */
      float g1=lam,t=ts;for(int it=0;it<2;it++){float q_=qsm(t,psr[i]),dq=q_*(t>273.15f?4303.f/((t-29.65f)*(t-29.65f))*1.0f:6148.f/((t-.55f)*(t-.55f))*1.f),Lh=sn>.4f?LV+LF:LV,f=swn+.98f*(glw[j][i]-SIG*t*t*t*t)-ga*CP*(t-t1)-ga*be*Lh*(q_-q1)-g1*(t-Tg1[j][i])-cs_*(t-ts),fp=3.92f*SIG*t*t*t+ga*CP+ga*be*Lh*dq+g1+cs_;t+=CLIP(f/fp,-8.f,8.f);}
      if(sn>.4f&&t>273.15f){float me=(3.92f*SIG*2.04e7f+ga*CP+g1+cs_)*(t-273.15f);swe[j][i]=MAX(swe[j][i]-me*d/LF*(sn),0.f);t=273.15f;}
      Ts[j][i]=t;float gf=g1*(t-Tg1[j][i]),kk=sn>.4f?2.0f:7.f;/* soil layers of 7, 21 and 72 cm; snow cover slows the exchange */
      if(la>.5f){float C=2.2e6f,f1=kk*(Tg1[j][i]-Tg2[j][i]),f2=2.4f*(Tg2[j][i]-Tg3[j][i]),f3=1.0f*(Tg3[j][i]-tdeep[j][i]);float fz=(Tg1[j][i]>271&&Tg1[j][i]<273.5f)?6.f:1.f;/* water in the soil freezes and thaws */Tg1[j][i]+=(gf-f1)*d/(C*.07f*fz);Tg2[j][i]+=(f1-f2)*d/(C*.21f);Tg3[j][i]+=(f2-f3)*d/(C*.72f);}
      else Tg1[j][i]+=(gf-1.5f*(Tg1[j][i]-271.4f))*d/(2e6f*.3f);ts=t;q0=qsm(t,psr[i]);
      if(la>.5f&&P_DEW>0){float e=ga*be*(q0-q1)*d;dewm[j][i]=MAX(dewm[j][i]-(e>0?e*wf/MAX(be,1e-3f):e),0.f);}}
    cdm[i]=r*cm*w;cdh[i]=ga;H[i]=ga*(ts-t1);E[i]=ga*be*(q0-qv[j][k1][i]);us_[i]=w*sqrtf(cm);a[0][i]=ts;a[1][i]=be*ga;a[2][i]=q0;
    /* screen level, from the same profile */
    float ust=MAX(us_[i],.02f),tst=(t1-ts)*chh*w/ust,il=.4f*GR*tst/(tv1*ust*ust);il=CLIP(il,-.2f,.5f);
    #define PSH(z_) (il>0?-5*MIN(z_*il,1.f)-.0f:2*logf((1+sqrtf(1-16*z_*il))*.5f))
    /* calm air: the profile of Cheng and Brutsaert 2005, as in NOAA's HRRR (Olson et al. 2021), which goes on growing with height. Cut off at z/L=1 (PSH) 2 m and 9 m came out with nearly the same warmth on calm nights */
    #define PSC(x) (-5.3f*logf((x)+powf(1+powf((x),1.1f),.9091f)))
    float p2=PSH(2.f),p1=PSH(z1),f2q=CLIP((logf(2/zt+1)-p2)/MAX(logf(z1/zt+1)-p1,.1f),0.f,1.f);if(P_PSI>0&&il>0){p2+=P_PSI*(PSC(2*il)-p2);p1+=P_PSI*(PSC(z1*il)-p1);}
    float f2=(logf(2/zt+1)-p2)/MAX(logf(z1/zt+1)-p1,.1f);f2=CLIP(f2,0.f,1.f);if(P_PSQ<=0||q0<=qv[j][k1][i])f2q=f2;T2[j][i]=ts+(t1-ts)*f2;float qs1=la>.5f||ic>.5f?qv[j][k1][i]+E[i]/MAX(ga,1e-6f)*(1-f2q):q0+(qv[j][k1][i]-q0)*f2;if(P_LGT>0&&la>.5f){float y=T2[j][i]-t1,y0=t2x[j][i];if(y0<-900)y0=y;/* a run that has just started knows nothing of before */if(ri>0&&y<y0)y=y0+(y-y0)*(1-expf(-d/P_LGT));t2x[j][i]=y;T2[j][i]=t1+y;}if(P_SCR>0&&la>.5f&&ri>0&&q0>qv[j][k1][i]&&rs_>0){/* when the air turns calm at sunset the exchange stops, and with it the resistance of leaves and soil stops counting: the air at 2 m would jump to the dampness of the ground within minutes. Stations show half of that, an hour later. So the share the ground gets is taken as if the air were still stirred */float bn=1/(1+rs_*MAX(chh,P_SCR*chn)*w);bn=wf_+(1-wf_)*bn;qs1=qv[j][k1][i]+MIN(bn,be)*(q0-qv[j][k1][i])*(1-f2);}if(P_LAG>0&&la>.5f){/* and what the ground gives off gathers in the calm air near it only little by little */float y=qs1-qv[j][k1][i],y0=q2x[j][i];if(ri>0&&y>y0){y=y0+(y-y0)*(1-expf(-d/P_LAG));if(P_QH>0)y=MIN(y,y0+MAX(E[i],0.f)*d/(r*P_QH));/* not faster than the water that the ground gives off can fill the air near it */}q2x[j][i]=MAX(y,0.f);qs1=qv[j][k1][i]+y;}Q2[j][i]=qs1;
    float lo_=zo>.25f?.25f:zo,f10=(logf(10/lo_+1)-(il>0?-5*MIN(10*il,1.f):0))/MAX(logf(z1/lo_+1)-(il>0?-5*MIN(z1*il,1.f):0),.1f);f10=CLIP(f10,.1f,1.f);float slow_=sol?(zo>.25f?.72f:.80f):1;
    /* stations stand lower than their surroundings. By day, when the air turns over, they feel more of the wind above and the gusts of the warm ground; on calm nights less (checked against 62,000 reports, 28 and 29 Dec 2026) */
    if(la>.5f&&P_WDAY>0){slow_=ri<0?slow_+(.95f-slow_)*CLIP(-30*ri,0.f,1.f)*P_WDAY:slow_*(1-.18f*P_WDAY*CLIP(12*ri,0.f,1.f));if(conv>0){float v_=sqrtf(w2)*f10*slow_,e_=.5f*conv*P_WDAY;slow_*=sqrtf(v_*v_+e_*e_)/MAX(v_,.4f);slow_=MIN(slow_,2.2f);}}
    U10[j][i]=ur*f10*slow_+ux_;V10[j][i]=vr*f10*slow_+uy_;cxr[i]=ux_*cdm[i];cyr[i]=uy_*cdm[i];hp[i]=0;}
  /* 3 mixing by turbulence: depth of the mixed layer, then a profile for sunny or windy days and a local rule for calm layers and clouds */
  FK S_ FI{float th_=T[k][i]/ex[k][i];tl[k][i]=th_;qt[k][i]=qv[j][k][i];}
  R1 tvs,done;S_ FI{float wt=H[i]/rho[k1][i]*expf(-KAP*logf(psr[i]*1e-5f))+.608f*tl[k1][i]*E[i]/rho[k1][i],wss=cbr(us_[i]*us_[i]*us_[i]+.6f*.4f*GR/300*MAX(wt,0.f)*500);thv0[i]=wt;tvs[i]=tl[k1][i]*(1+.608f*qt[k1][i])+(wt>0?MIN(7.8f*wt/MAX(wss,.1f),2.f):0);done[i]=0;hp[i]=z[k1][i];rib[i]=0;}
  for(int k=L-2;k>=L-20;k--)S_ FI{float du=uc[k][i]-uc[k1][i],dv=vc[k][i]-vc[k1][i],r=GR*(tl[k][i]*(1+.608f*qt[k][i])-tvs[i])*(z[k][i]-z[k1][i])/(tvs[i]*(du*du+dv*dv+100*us_[i]*us_[i]+.1f)),cr=.25f;if(done[i]<.5f){if(r>cr){float f=(cr-rib[i])/MAX(r-rib[i],1e-4f);hp[i]=z[k+1][i]+CLIP(f,0.f,1.f)*(z[k][i]-z[k+1][i]);done[i]=1;}else hp[i]=z[k][i];}rib[i]=r;}
  S_ FI{pblh[j][i]=hp[i];}
  for(int k=0;k<L-1;k++)S_ FI{ /* exchange between layer k and k+1 */
    float dz=z[k][i]-z[k+1][i],zz=zh[k+1][i],du=uc[k][i]-uc[k+1][i],dv=vc[k][i]-vc[k+1][i],s2=(du*du+dv*dv)/(dz*dz)+1e-7f,tm=.5f*(T[k][i]+T[k+1][i]),t0_=.5f*(tl[k][i]+tl[k+1][i]);
    float n=GR/t0_*((tl[k][i]*(1+.608f*qt[k][i])-tl[k+1][i]*(1+.608f*qt[k+1][i]))/dz);int cl=qc[j][k][i]>1e-5f&&qc[j][k+1][i]>1e-5f;
    float q_=.5f*(qv[j][k][i]+qv[j][k+1][i]),xl=LV*q_/(R*tm),nm=GR*((1+xl)/(1+LV*LV*q_/(CP*RV*tm*tm))*((tl[k][i]-tl[k+1][i])/(t0_*dz)+LV/(CP*tm)*(qv[j][k][i]-qv[j][k+1][i])/dz)-(qv[j][k][i]+qc[j][k][i]-qv[j][k+1][i]-qc[j][k+1][i])/dz);n=cl?nm:n;
    float ri=n/s2,l=.4f*zz/(1+.4f*zz/(zz<hp[i]?P_LAM:40.f)),f=ri>0?1/(1+10*ri*(1+8*ri)):sqrtf(1-16*MAX(ri,-50.f)),k0=l*l*sqrtf(s2)*f+(zz<200?.05f:.02f);float pr=ri>0?1.f:.75f;
    float wt=thv0[i],y=CLIP(zz/hp[i],0.f,1.f),wst=cbr(MAX(GR/300*wt*hp[i],0.f)),ws=cbr(us_[i]*us_[i]*us_[i]+7*.4f*MIN(y,.1f)*wst*wst*wst),kn_=wt>1e-4f&&zz<hp[i]?.4f*ws*zz*(1-y)*(1-y):0.f;
    float km=MIN(MAX(k0,kn_),600.f),kh_=MIN(MAX(k0/pr,kn_*1.3f),600.f),r=rho[k][i]*.5f+rho[k+1][i]*.5f;Km[k][i]=km*r/dz;Kh[k][i]=kh_*r/dz;if(P_ENT>0&&wt>1e-4f&&z[k][i]>=hp[i]&&z[k+1][i]<hp[i]&&hp[i]<4000){/* thermals shoot into the calm air above and draw some of it down: a fifth of the warmth from the ground at the top of the mixed layer, more with wind (Hong, Noh and Dudhia 2006) */float wm3=wst*wst*wst+5*us_[i]*us_[i]*us_[i],dt_=MAX(tl[k][i]*(1+.608f*qt[k][i])-tl[k+1][i]*(1+.608f*qt[k+1][i]),.3f),we=MIN(P_ENT*.15f*300/GR*wm3/(hp[i]*dt_),.06f);Km[k][i]+=we*r;Kh[k][i]+=we*r;}N2[k][i]=kn_>0?6.5f*wt/MAX(ws*hp[i],50.f)*dz:0.f;} /* N2: warmth carried up by whole thermals */
  FK S_ FI{float g=d*GR/dp[k][i],ka=k?Km[k-1][i]:0,kb=k<L-1?Km[k][i]:cdm[i];b[k][i]=1+g*(ka+kb);float ha=k?Kh[k-1][i]:0,hb=k<L-1?Kh[k][i]:0;bh[k][i]=1+g*(ha+hb);ah[k][i]=-g*ha;ch[k][i]=-g*hb;}
  static _Thread_local R3 am,cm_,bq;S_ FI{ztop[i]=0;}
  {R1 ts,gb,q0;S_ FI{ts[i]=a[0][i];gb[i]=a[1][i];q0[i]=a[2][i];}
   FK S_ FI{float g=d*GR/dp[k][i];am[k][i]=k?-g*Km[k-1][i]:0;cm_[k][i]=k<L-1?-g*Km[k][i]:0;float cg=(k?Kh[k-1][i]*N2[k-1][i]:0)-(k<L-1?Kh[k][i]*N2[k][i]:0);tl[k][i]-=LV/CP*qc[j][k][i]/ex[k][i];tl[k][i]-=g*cg;qt[k][i]+=qc[j][k][i];}
   S_ FI{float g=d*GR/dp[k1][i],e=expf(KAP*logf(psr[i]*1e-5f));/* ground exchange, solved together with the mixing */bq[k1][i]=bh[k1][i];bh[k1][i]+=g*cdh[i];tl[k1][i]+=g*cdh[i]*ts[i]/e;qt[k1][i]+=g*gb[i]*q0[i];bq[k1][i]+=g*gb[i];}
   for(int k=0;k<L-1;k++)memcpy(bq[k],bh[k],sizeof(R1));
   S_ FI{float g=d*GR/dp[k1][i];uc[k1][i]+=g*cxr[i];vc[k1][i]+=g*cyr[i];}
   tri(0,am,b,cm_,uc);tri(0,am,b,cm_,vc);tri(0,ah,bh,ch,tl);tri(0,ah,bq,ch,qt);
   FK S_ FI{float q=qc[j][k][i],qn=q;/* the cloud water keeps its share, condensation below sorts it out */qv[j][k][i]=MAX(qt[k][i]-qn,1e-8f);qc[j][k][i]=MIN(qn,qt[k][i]);T[k][i]=(tl[k][i]+LV/CP*qc[j][k][i]/ex[k][i])*ex[k][i];}
   FK S_ FI{tu[j][k][i]=uc[k][i]-uo[k][i];tv[j][k][i]=vc[k][i]-vo[k][i];}}
  S_ FI rb[i]=rain[j][i];if(rnow)radar(j,d,T,p,dp,z);
  if(smo){static _Thread_local R3 bs,xs;FK S_ FI{float g=d*GR/dp[k][i];bs[k][i]=1+g*((k?Kh[k-1][i]:0)+(k<L-1?Kh[k][i]:rho[k][i]*(land[j][i]>.5f?.0015f:.0005f)));xs[k][i]=sk[j][k][i];}
    for(int i=3;i<NX-3;i++)if(src_[j][i]>0){float hl=fmodf(hourUTC+lon[j][i]/15+48,24),y=(hl-15.5f)/3.5f,e=src_[j][i]*(.35f+1.65f*expf(-.5f*y*y))/.953f*d,hi_=hp[i]<300?300:hp[i],up=frp[j][i]>300?.4f:frp[j][i]>50?.25f:.1f,top=1.4f*hi_+400,m0=0,m1=0;/* fires burn most in the afternoon; the hottest lift part of their smoke above the mixed layer */for(int k=0;k<L;k++){float m=dp[k][i]/GR;if(z[k][i]<hi_)m0+=m;else if(z[k][i]<top)m1+=m;}
      if(m1<=0)up=0;for(int k=0;k<L;k++){if(z[k][i]<hi_)xs[k][i]+=e*(1-up)/m0;else if(z[k][i]<top)xs[k][i]+=e*up/m1;}}
    tri(0,ah,bs,ch,xs);FK S_ FI sk[j][k][i]=MAX(xs[k][i],0.f);}
  /* 4 showers too small for the cells: the column is drawn toward a moist adiabat where it is unstable (after Betts, Miller and Frierson) */
  if(cu){float dc=d*cu;for(int i=3;i<NX-3;i++){int bb=k1-1;float best=0;for(int k=k1;k>=L-13;k--){float s=T[k][i]/ex[k][i]*expf(LV*qv[j][k][i]/(CP*T[k][i]));if(s>best){best=s;bb=k;}}
      float t=T[bb][i],h=qv[j][bb][i],tm[L];int top=bb,sat=0;float cape=0,cin=0;if(h<3e-3f||h<.6f*qsw(t,p[bb][i]))continue;tm[bb]=t;
      for(int k=bb-1;k>=3;k--){float lp=logf(p[k][i]/p[k+1][i]);if(!sat){float td=t*expf(KAP*lp);if(h>qsw(td,p[k][i]))sat=1;else{t=td;tm[k]=t;cin+=MAX(R*(T[k][i]-tm[k])*-lp,0);continue;}}
        for(int s=0;s<2;s++){float pp=p[k+1][i]*expf(lp*(s+.5f)/2),q=qsm(t,pp),g=(R*t/CP+LV*q/CP)/(1+LV*LV*q/(CP*RV*t*t));t+=g*lp/2;}tm[k]=t;float bu=t*(1+.608f*qsm(t,p[k][i]))-T[k][i]*(1+.608f*qv[j][k][i]);if(bu>0){top=k;cape+=R*bu*-lp;}else{cin+=R*-bu*-lp;if(top<bb&&k<top-1)break;if(cape==0&&cin>60)break;}}
      if(top<bb-1&&cape>100&&cape>2*cin&&p[bb][i]-p[top][i]>2.2e4f){float tau=cape>600?2400:3600,Pq=0,Pt=0,dq[L],dT[L];for(int k=top;k<=bb;k++){float m=dp[k][i]/GR,q=.8f*qsm(tm[k],p[k][i]);dq[k]=(q-qv[j][k][i])*dc/tau;dT[k]=(tm[k]-T[k][i])*dc/tau;Pq-=dq[k]*m;Pt+=CP/LV*dT[k]*m;}
        if(Pq>0&&Pt>0){float ft=Pt>Pq?Pq/Pt:1,fq=Pt<Pq?Pt/Pq:1,w=MIN((cape-100)/200,1.f)*P_CU;for(int k=top;k<=bb;k++){T[k][i]+=w*ft*dT[k];qv[j][k][i]=MAX(qv[j][k][i]+w*fq*dq[k],1e-7f);}rain[j][i]+=w*MIN(Pt,Pq);}}}}
  water:; /* 5 cloud, rain and snow */
  R1 fr,fs_,fi,fg;S_ FI{fr[i]=fs_[i]=fi[i]=fg[i]=0;}
  R1 gnw,gnm;S_ FI gnm[i]=P_N0X;FK{S_ FI{float t=T[k][i],P=p[k][i],r=rho[k][i],q=qv[j][k][i],w=qc[j][k][i],ra=qr[j][k][i],s=qs[j][k][i],m=dp[k][i]/GR,sq=sqrtf(1.2f/r);
      /* what falls in from above, with an implicit rule that is stable for any speed */
      float ro=r*ra+1e-9f,vr=36.34f*powf(ro*1e-3f,.1364f)*sq,vs=1.05f*powf(r*s*1e3f+1e-3f,.08f)*powf(1.2f/r,.35f);vr=MIN(vr,9.5f);float x=d*vr*r/m;ra=(ra+fr[i]*d/m)/(1+x);fr[i]=ra*x*m/d;x=d*vs*r/m;s=(s+fs_[i]*d/m)/(1+x);fs_[i]=s*x*m/d;
      float fl=fliq(t),vi=.35f*(1-fl);x=d*vi*r/m;w=(w+fi[i]*d/m)/(1+x);fi[i]=w*x*m/d;
      /* condensation */ float Lh=LV+(1-fl)*LF,mx=d*nhcap;/* at most 15 K an hour, so that a single cell cannot run away */for(int it=0;it<2;it++){float Qs=qsm(t,P),g=1+Lh*Lh*Qs/(CP*RV*t*t),y=(q-Qs)/g;y=CLIP(y,-w,mx*CP/Lh);mx-=MAX(y,0.f)*Lh/CP;q-=y;w+=y;t+=Lh/CP*y;}
      float Qw=qsw(t,P),Qi=qsi(t,P),li=w*fl,ii=w-li,y;
      /* cloud drops become rain, ice crystals become snow */ y=MIN(d*1.2e-3f*MAX(li-4e-4f,0.f),li);li-=y;ra+=y;float c0=(t>258?1.f:.6f)*1e-3f*P_AUT;y=MIN(d*c0*MAX(ii-5e-5f,0.f),ii);ii-=y;s+=y;
      /* rain and snow sweep up cloud */ float r8=powf(r*ra+1e-12f,.875f);y=li*(1-expf(-d*2.2f*1.9f*r8*sq));li-=y;ra+=y;float cold=t<273.15f?1.f:0.f,sw=powf(r*s+1e-12f,.8f);float gn=0;y=li*(1-expf(-d*6.f*sw*sq))*cold;if(gra){float h=CLIP((li-4e-4f)*1.2e3f,0.f,1.f)*y,x2=MIN(h,.5f*s);s-=x2;gn=h+x2;s-=h;}li-=y;s+=y;t+=LF/CP*y;y=ii*(1-expf(-d*1.5f*sw*sq));ii-=y;s+=y;
      /* snow grows from vapour or evaporates; it melts in warm air; rain evaporates */
      float n0=2e6f*expf(.12f*CLIP(273.15f-t,0.f,35.f)),lm=sqrtf(sqrtf(3.1416f*100*n0/(r*s+1e-9f))),li2=1/lm,ka=.024f+7e-5f*(t-273.15f),dv=2.2e-5f*(1e5f/P),ls=LV+LF,ve=.65f*li2*li2+.44f*.84f*sqrtf(11.7f*sq/1.4e-5f)*1.13f*powf(li2,2.21f);
      float ab=ls*ls/(ka*RV*t*t)+1/(r*Qi*dv),rate=2*3.1416f*n0*2/(r*ab)*ve*(1)*(s>1e-9f);y=(q/Qi-1)*rate*d;float cap=(q-Qi)/(1+ls*ls*Qi/(CP*RV*t*t));y=q>Qi?MIN(y,.8f*cap):MAX(MAX(y,cap),-s);y=t<273.15f||q<Qi?y:0;q-=y;s+=y;t+=ls/CP*y;
      /* crystals start by themselves where air is moist over ice */ y=t<263?MAX(.12f*(q-1.02f*Qi),0.f)*d/600:0;q-=y;ii+=y;t+=ls/CP*y;
      float tw=ka*(t-273.15f)+LV*dv*r*(q-3.8e-3f*1e5f/P);y=MAX(tw,0.f)*2*3.1416f*n0/(r*LF)*ve*d*(1.f)*(t>273.15f);y=MIN(MIN(y,s),MAX(t-273.15f,0.f)*CP/LF);s-=y;ra+=y;t-=LF/CP*y;
      Qw=qsw(t,P);float rq=r*ra*1e-3f+1e-15f,ev=q<Qw?(1.6f+124.9f*powf(rq,.2046f))*powf(rq,.525f)/(2.55e8f/(P*Qw)+5.4e5f)*(Qw-q)/(1e-3f*r*Qw)*d:0;ev=MIN(MIN(ev,ra),.7f*MAX(Qw-q,0.f)/(1+LV*LV*Qw/(CP*RV*t*t)));ra-=ev;q+=ev;t-=LV/CP*ev;
      /* rain freezes high in the cold air; near the ground it may stay liquid and freeze on contact */ y=t<268?ra*(1-expf(-d*(268-t)*4e-4f)):0;ra-=y;if(gra)gn+=y;else s+=y;t+=LF/CP*y;
      gnw[i]=gn;
      T[k][i]=t;qv[j][k][i]=q;qc[j][k][i]=li+ii;qr[j][k][i]=ra;qs[j][k][i]=s;}
    if(gra)for(int i=0;i<NX;i++)if(gnw[i]>1e-10f||qg[j][k][i]>1e-9f||fg[i]>1e-9f||(T[k][i]<273.15f&&qr[j][k][i]>5e-5f&&qs[j][k][i]>5e-5f)){float w=qc[j][k][i],li=w*fliq(T[k][i]),ii=w-li;hailcell(d,rho[k][i],dp[k][i]/GR,sqrtf(1.2f/rho[k][i]),p[k][i],&T[k][i],&qv[j][k][i],&li,&qr[j][k][i],&qs[j][k][i],gnw[i],&qg[j][k][i],&fg[i],&gnm[i],&n0f[j][k][i]);qc[j][k][i]=li+ii;}}
  if(gra)S_ FI{rain[j][i]+=fg[i]*d;hail[j][i]+=fg[i]*d;}
  S_ FI{rain[j][i]+=(fr[i]+fs_[i]+fi[i])*d;snow[j][i]+=(fs_[i]+fi[i])*d;if(Ts[j][i]<274.f&&land[j][i]>.5f)swe[j][i]+=(fs_[i]+fi[i])*d;}
  if(smo){R1 cl_;memset(cl_,0,sizeof cl_);FK S_ FI{cl_[i]=cl_[i]>0||qc[j][k][i]>1e-5f?1:0;float rr=MIN((rain[j][i]-rb[i])/d*3600,20.f),la_=rr>.02f&&cl_[i]>0?(qc[j][k][i]>1e-5f?2.5e-4f:4e-5f)*sqrtf(rr)*rr/(rr+.3f):0;sk[j][k][i]*=expf(-la_*d);}} /* washed out by rain */
  if(nrad)S_ FI rmod[j][i]+=((rain[j][i]-rb[i])/d-rmod[j][i])*d/900;
  FK S_ FI{th[j][k][i]=T[k][i]/ex[k][i];}(void)rnd_;(void)qi;(void)pi_;(void)c;}
/* The whole present state in one file about every minute (CKPT: its name), so that a run whose machine is restarted goes on from there (CKGO=1) and ends exactly the same. Not for the boxes inside the storm box */
#include <omp.h>
#include <unistd.h>
#include <sys/stat.h>
static float P_FADE=0,P_FTAU=1.5f;typedef struct{int magic,n,left,nx,ny;long fo,all,ncalm,ntame,smo;float cmx;double t0;}Ck;static double ckt_=0,cks_=0;
static float cmx;static long ncalm,ntame;static long fsz(const char*f){struct stat q;return f&&!stat(f,&q)?(long)q.st_size:-1;}
static int ckall(FILE*f,int rd_,int fb){A2*const a[]={&ps,&psp,&ps0,&Ts,&Tg1,&Tg2,&Tg3,&swe,&glw,&gsw,&rain,&snow,&T2,&Q2,&U10,&V10,&pblh,&cldc,&q2x,&t2x,&rmod,&dewm,&rwas,&Ip};A3*X[]={u,v,th,qv,qc,qr,qs,hr,smo?sk:0,M,Dv,fb?Iu:0,fb?Iv:0,fb?It:0,fb?Iq:0};
  for(size_t q=0;q<sizeof a/sizeof*a;q++)if((rd_?fread(*a[q],sizeof(A2),1,f):fwrite(*a[q],sizeof(A2),1,f))!=1)return 0;
  for(size_t q=0;q<sizeof X/sizeof*X;q++)if(X[q]&&(rd_?fread(X[q],sizeof(A3),1,f):fwrite(X[q],sizeof(A3),1,f))!=1)return 0;return 1;}
static void cksave(const char*fn,Ck h){double t=omp_get_wtime();if(t-ckt_<MAX(45.,40*cks_))return;char b[700];snprintf(b,700,"%s.part",fn);FILE*f=fopen(b,"wb");if(!f)return;int ok=fwrite(&h,sizeof h,1,f)==1&&ckall(f,0,P_FADE>0);fflush(f);ok&=!ferror(f);if(ok)fdatasync(fileno(f));fclose(f);if(ok)rename(b,fn);else remove(b);ckt_=omp_get_wtime();cks_=ckt_-t;}
static void prog(double a,double b){const char*f=getenv("PROGF");if(!f)return;char t[700];snprintf(t,700,"%s.part",f);FILE*q=fopen(t,"w");if(!q)return;fprintf(q,"%.0f %.0f %d\n",a,b,NX);fclose(q);rename(t,f);}
/* ---- the global model's state on this grid ---- */
static int NG,GNX,GNY,NT_;static float *gsh,*gT,gtimes[80];static float *Gz;static FILE*fin;static long gpos;
static float cub(const float*a,float y,float x){int j=(int)y,i=(int)x;j=CLIP(j,1,GNY-3);i=CLIP(i,1,GNX-3);float t=y-j,s=x-i,w[4]={-t*(t-1)*(t-2)/6,(t+1)*(t-1)*(t-2)/2,-(t+1)*t*(t-2)/2,(t+1)*t*(t-1)/6},q[4]={-s*(s-1)*(s-2)/6,(s+1)*(s-1)*(s-2)/2,-(s+1)*s*(s-2)/2,(s+1)*s*(s-1)/6},o=0;for(int m=0;m<4;m++){float r=0;const float*b=a+(j-1+m)*GNX+i-1;for(int n=0;n<4;n++)r+=q[n]*b[n];o+=w[m]*r;}return o;}
static void fromglobal(int n,int s){size_t N=(size_t)GNX*GNY,nr=N*(4*NG+3);if(!gT)gT=al(nr*4);fseek(fin,gpos+(long)n*nr*4,SEEK_SET);if(fread(gT,4,nr,fin)!=nr){fprintf(stderr,"short input\n");exit(2);}
#define GL(v_,k_) (gT+((v_)*NG+(k_))*N)
  static A3 *tmpu,*tmpv;if(!tmpu){tmpu=al(sizeof(A3));tmpv=al(sizeof(A3));}
PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float y=gj[j][i],x=gi[j][i],lp=cub(GL(4,0),y,x),zg=cub(Gz,y,x),T[64],q[64],U[64],V[64],lf[64],zr=zs[j][i];
      for(int k=0;k<NG;k++){T[k]=cub(GL(2,k),y,x);q[k]=MAX(cub(GL(3,k),y,x),1e-8f);U[k]=cub(GL(0,k),y,x);V[k]=cub(GL(1,k),y,x);lf[k]=lp+logf(.5f*(gsh[k]+gsh[k+1]));}
      /* free-air temperature below the level kb is replaced by a steady lapse rate; what is left is the ground layer, which follows the ground */
      int kb=NG-1;while(kb>1&&.5f*(gsh[kb]+gsh[kb+1])>.84f)kb--;const float ga=R*.0062f/GR;float Tb=T[kb]*(1+.608f*q[kb]);
      #define TF(l) (Tb*expf(ga*((l)-lf[kb])))
      /* pressure at this ground: up or down the column from the global model's ground */
      float ls=lp,z=zg;if(zr<=zg){float t=TF(lp),dz=zg-zr;ls=lp+logf(1+.0062f*dz/t)/ga;}
      else{for(int k=NG-1;k>0;k--){float l1=lp+logf(gsh[k]),tv=T[k]*(1+.608f*q[k]),h=R*tv/GR*(ls-l1);if(z+h>=zr||k==1){ls-=(zr-z)*GR/(R*tv);break;}z+=h;ls=l1;}}
      float P=expf(ls);Bp[s][j][i]=P;float s_=sinf(sa[j][i]),c_=cosf(sa[j][i]);
      FK{float pb=A[k+1]+B[k+1]*P,pt=A[k]+B[k]*P,p=.5f*(pb+pt),l=logf(p),sg=p/P,lsg=lp+logf(sg);
        #define IN(X,l_,o) {int m=NG-1;while(m>1&&lf[m-1]>(l_))m--;float w=((l_)-lf[m-1])/(lf[m]-lf[m-1]);w=CLIP(w,0.f,1.f);o=X[m-1]*(1-w)+X[m]*w;}
        float t,qq,a,b,q2,a2,b2,t2,tp_;IN(T,l,t)IN(q,l,qq)IN(U,l,a)IN(V,l,b)IN(T,lsg,t2)IN(q,lsg,q2)IN(U,lsg,a2)IN(V,lsg,b2)
        float w=CLIP((sg-.70f)/.2f,0.f,1.f);/* near the ground: follow the ground */ if(l>lf[kb]){tp_=TF(l)/(1+.608f*qq);t=tp_;}if(lsg>lf[kb]){float dv=t2-TF(lsg)/(1+.608f*q2);t2=TF(l)/(1+.608f*q2)+dv;}else t2=t;
        float ta=t*(1-w)+t2*w,pg1=expf(l),rh=(1-w)*qq/qsm(l>lf[kb]?TF(l):t,pg1),rg;{float ts;IN(T,lsg,ts)rg=q2/qsm(ts,expf(lsg));}rh=MIN((1-w)*MIN(qq/qsm(t,p),1.f)+w*MIN(rg,1.f),1.f);
        Bt[s][j][k][i]=ta*expf(-KAP*logf(p*1e-5f));Bq[s][j][k][i]=MAX(rh*qsm(ta,p),1e-8f);a=a*(1-w)+a2*w;b=b*(1-w)+b2*w;(*tmpu)[j][k][i]=a*c_-b*s_;(*tmpv)[j][k][i]=a*s_+b*c_;}}
PAR for(int j=0;j<NY;j++)FK FI{Bu[s][j][k][i]=.5f*((*tmpu)[j][k][i]+(*tmpu)[j][k][MAX(i-1,0)]);Bv[s][j][k][i]=.5f*((*tmpv)[j][k][i]+(*tmpv)[MAX(j-1,0)][k][i]);}}
/* a box inside the storm box (one third of its cells): start and edges come from states of the storm box itself, which PSAVE wrote. NEST: file made by stormbox.py: number of states, rows, columns, times, ground of the parent, then the states;
   the first has everything, the others only pressure, wind, warmth and moisture. A parent cell p covers the cells 3(p-4)..3(p-4)+2 of this box */
static FILE*nst;static int nPY,nPX;static float*nZ,*nB;static long npos;static A2*const nf2[]={&ps,&Ts,&Tg1,&Tg2,&Tg3,&swe};
static inline float bil(const float*a,float y,float x){int j=(int)y,i=(int)x;float t=y-j,s=x-i;const float*b=a+(size_t)j*nPX+i;return(1-t)*((1-s)*b[0]+s*b[1])+t*((1-s)*b[nPX]+s*b[nPX+1]);}
static void nestps(A2 out){const float c=GR/(R*280);size_t N=(size_t)nPY*nPX;for(size_t q=0;q<N;q++)nB[q]*=expf(c*nZ[q]);PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)out[j][i]=bil(nB,4+(j-1)/3.f,4+(i-1)/3.f)*expf(-c*zs[j][i]);}
static void nestget(size_t n){if(fread(nB,4,n,nst)!=n){fprintf(stderr,"short nest\n");exit(2);}}
static void nest3(A3 out,int kind,int add){size_t N=(size_t)nPY*nPX;nestget(N*L);float dy=kind==2?0:1,dx=kind==1?0:1;(void)add;PAR for(int j=0;j<NY;j++)FK for(int i=0;i<NX;i++)out[j][k][i]=bil(nB+k*N,4+(j-dy)/3.f,4+(i-dx)/3.f);}
static void fromnest(int n,int s){size_t N=(size_t)nPY*nPX;long full=(6+10*L)*N*4,few=(1+4*L)*N*4;fseek(nst,npos+(n?full+(n-1)*few:0),SEEK_SET);nestget(N);nestps(Bp[s]);if(!n)fseek(nst,5*N*4,SEEK_CUR);nest3(Bu[s],1,0);nest3(Bv[s],2,0);nest3(Bt[s],0,0);nest3(Bq[s],0,0);}
static void neststart(void){size_t N=(size_t)nPY*nPX;fseek(nst,npos,SEEK_SET);nestget(N);nestps(ps);for(int q=1;q<6;q++){nestget(N);PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)if(q==5||land[j][i]>.5f||ice[j][i]>.5f)(*nf2[q])[j][i]=bil(nB,4+(j-1)/3.f,4+(i-1)/3.f);}
  nest3(u,1,0);nest3(v,2,0);nest3(th,0,0);nest3(qv,0,0);nest3(qc,0,0);nest3(qr,0,0);nest3(qs,0,0);if(nh){nest3(w,0,0);nest3(qn,0,0);if(gra)nest3(qg,0,0);}}
static void nestopen(const char*fn){nst=fopen(fn,"rb");float h[3];if(!nst||fread(h,4,3,nst)!=3){fprintf(stderr,"no nest\n");exit(2);}NT_=h[0];nPY=h[1];nPX=h[2];if(fread(gtimes,4,NT_,nst)!=NT_)exit(2);size_t N=(size_t)nPY*nPX;nZ=al(N*4);nB=al(N*L*4);if(fread(nZ,4,N,nst)!=N)exit(2);npos=ftell(nst);printf("inside the storm box: %d states, %d x %d cells of it\n",NT_,nPY,nPX);}
static void parentsave(FILE*f,int all){static float o[L][NY][NX];float h=tnow;fwrite(&h,4,1,f);for(int q=0;q<(all?6:1);q++)fwrite(*nf2[q],sizeof(A2),1,f);A3*X[]={u,v,th,qv,qc,qr,qs,w,qn,gra?qg:0};
  for(int q=0;q<(all?10:4);q++){if(X[q]){PAR for(int k=0;k<L;k++)for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)o[k][j][i]=((float(*)[L][NX])X[q])[j][k][i];}else memset(o,0,sizeof o);fwrite(o,sizeof o,1,f);}fflush(f);}
/* storms where satellites see lightning (after Fierro et al. 2012): there the air between about 4000 feet up and -20 C is brought close to saturation, unless the model has its storm there already. LIT: number of maps, hour of the first, hours between them, then flashes per map on this grid */
static float*lit;static int nlit;static float lit0,litd;static long nlt;
static void light(void){int m=(int)floor((tnow-lit0)/litd+1e-6);if(m<0||m>=nlit)return;const float*F=lit+(size_t)m*G2;long c=0;
_Pragma("omp parallel for reduction(+:c)")
  for(int j=4;j<NY-4;j++)for(int i=4;i<NX-4;i++){float f=F[j*NX+i];if(f<.15f)continue;float a=MIN(sqrtf(f/4),1.f),z=0,e=0;for(int k=0;k<L;k++)e=MAX(e,(gra?qg[j][k][i]:0)+qr[j][k][i]);if(e>2.5e-3f)continue;c++;
    for(int k=L-1;k>3;k--){float P=ps[j][i],A1=A[k]+B[k]*P,B1=A[k+1]+B[k+1]*P,p=.5f*(A1+B1),t=th[j][k][i]*powf(p*1e-5f,KAP),h=R*t/p*(B1-A1)/GR;z+=.5f*h;if(z>1200&&t>253.15f){float g=(.88f+.14f*a)*qsm(t,p);if(g>qv[j][k][i])qv[j][k][i]+=.25f*(g-qv[j][k][i]);}z+=.5f*h;if(t<253)break;}}
  nlt+=c;}
static int b0=-1;static void bounds(double t){int n=0;while(n<NT_-2&&t>=gtimes[n+1]-1e-6)n++;if(n==b0)return;
  if(n==b0+1&&b0>=0){void*x;
#define SW(X) x=X[0];X[0]=X[1];X[1]=x;
    SW(Bu)SW(Bv)SW(Bt)SW(Bq)memcpy(Bp[0],Bp[1],sizeof(A2));}else if(nst)fromnest(n,0);else fromglobal(n,0);
  if(nst)fromnest(MIN(n+1,NT_-1),1);else fromglobal(MIN(n+1,NT_-1),1);b0=n;}
static void relax0(double t);static float*smb=0,smbt[40];static int nsmb=0; /* smoke of the last run on boxes of 8 cells, for the edge where it blows in */
static void relax(double t){if(smo&&nsmb){int m=0;while(m<nsmb-2&&t>=smbt[m+1])m++;float f=nsmb>1?CLIP((t-smbt[m])/(smbt[m+1]-smbt[m]),0.,1.):0;const int Y=NY/8,X=NX/8;size_t n3=(size_t)(L/2)*Y*X;const float*a=smb+m*n3,*b=nsmb>1?a+n3:a;
PAR for(int j=0;j<NY;j++)FK for(int i=0;i<NX;i++){if(i==15&&j>=15&&j<NY-15)i=NX-15;float r=W[j][i];if(r<=0)continue;float y=CLIP((j+.5f)/8-.5f,0.f,Y-1.001f),x=CLIP((i+.5f)/8-.5f,0.f,X-1.001f);int J=y,I=x;y-=J;x-=I;size_t c=(size_t)(MIN(k/2,L/2-1))*Y*X+J*X+I;
#define SB(q) ((1-y)*((1-x)*(q)[c]+x*(q)[c+1])+y*((1-x)*(q)[c+X]+x*(q)[c+X+1]))
      sk[j][k][i]+=r*((1-f)*SB(a)+f*SB(b)-sk[j][k][i]);}}
  relax0(t);}
static void relax0(double t){float w=b0<NT_-1?(t-gtimes[b0])/(gtimes[b0+1]-gtimes[b0]):0;w=CLIP(w,0.f,1.f);float f=dt/120;
#define RX(X,Y,r_) X[j][k][i]+=(r_)*((1-w)*Y[0][j][k][i]+w*Y[1][j][k][i]-X[j][k][i]);
PAR for(int j=0;j<NY;j++)FK for(int i=0;i<NX;i++){if(i==15&&j>=15&&j<NY-15)i=NX-15;float r=W[j][i];RX(u,Bu,r)RX(v,Bv,r)RX(th,Bt,r)RX(qv,Bq,r)if(r>.9f){qc[j][k][i]=qr[j][k][i]=qs[j][k][i]=0;if(gra)qg[j][k][i]=0;}if(k==0)ps[j][i]+=r*((1-w)*Bp[0][j][i]+w*Bp[1][j][i]-ps[j][i]);}
  /* the sponge under the lid covers the whole width */
PAR for(int j=3;j<NY-3;j++)for(int k=0;k<4;k++){float rr=(nst?.05f:.004f)*(4-k)*f;for(int i=3;i<NX-3;i++){RX(u,Bu,rr)RX(v,Bv,rr)RX(th,Bt,rr)}}}
/* ---- observations: optimal interpolation of what the reports say minus what the model has ---- */
typedef struct{float h,x,y,z,T,Td,u,v,ps,slp;}Ob;typedef struct{float h,x,y,d[5][13];/* z, T, T-Td, u, v on BL; z at 50 mb: how much to doubt the wind (none: .6) */}Bal;static Ob*ob;static Bal*bo;static int nob,nbo;static const float BL[13]={1000,925,850,700,500,400,300,250,200,150,100,70,50};
static float at2(float a[NY][NX],float x,float y){int i=CLIP((int)x,0,NX-2),j=CLIP((int)y,0,NY-2);float s=x-i,t=y-j;return (1-t)*((1-s)*a[j][i]+s*a[j][i+1])+t*((1-s)*a[j+1][i]+s*a[j+1][i+1]);}
/* a station on a ridge or a peak stands far above the ground of its cell. On clear nights it is warmer up there, not colder: what the model says there is mostly its own air at that height (checked in Colorado, 29 Dec 2026: miss 14.7 -> 3.6 F) */
static float P_PEAK=.75f;
static float upT(float x,float y,float dz){float b=at2(T2,x,y)-.0065f*dz,a=P_PEAK*CLIP((dz-120)/120,0.f,1.f);if(a<=0)return b;int i=CLIP((int)(x+.5f),0,NX-1),j=CLIP((int)(y+.5f),0,NY-1);float P=ps[j][i],z=0,zo=0,to=0;
  for(int k=L-1;k>=0;k--){float a1=A[k]+B[k]*P,b1=A[k+1]+B[k+1]*P,p=.5f*(a1+b1),t=th[j][k][i]*powf(p*1e-5f,KAP),h=R*t*(1+.608f*qv[j][k][i])/p*(b1-a1)/GR,zm=z+.5f*h;if(zm>=dz){float w=k<L-1?(dz-zo)/MAX(zm-zo,1.f):1;return (1-a)*b+a*(k<L-1?to+w*(t-to):t);}zo=zm;to=t;z+=h;}return b;}
/* n reports, nf fields each; L in km; hz: height difference over which reports stop counting; out: nf maps */
static void oi(int n,const float*x,const float*y,const float*z,const float*sea,const float*er,float*d,int nf,float Lk,float hz,float*out){float*a=al((size_t)n*n*4+64);float g=DX/1000/Lk;if(n<3){memset(out,0,(size_t)nf*G2*4);free(a);return;}
PAR for(int i=0;i<n;i++){S_ for(int j=0;j<=i;j++){float r=g*sqrtf((x[i]-x[j])*(x[i]-x[j])+(y[i]-y[j])*(y[i]-y[j])),h=(z[i]-z[j])/hz;a[(size_t)i*n+j]=(1+r)*expf(-r-h*h)*(sea[i]!=sea[j]?.4f:1.f);}a[(size_t)i*n+i]+=er[i]*er[i];}
  for(int i=0;i<n;i++){float*ai=a+(size_t)i*n;float s=ai[i];for(int k=0;k<i;k++)s-=ai[k]*ai[k];s=sqrtf(MAX(s,1e-4f));ai[i]=s;
#pragma omp parallel for schedule(static) if(n-i>200)
    for(int j=i+1;j<n;j++){float*aj=a+(size_t)j*n,q=aj[i];
_Pragma("omp simd reduction(-:q)") for(int k=0;k<i;k++)q-=ai[k]*aj[k];aj[i]=q/s;}}
  for(int f=0;f<nf;f++){float*b=d+(size_t)f*n;for(int i=0;i<n;i++){float*ai=a+(size_t)i*n,q=b[i];
_Pragma("omp simd reduction(-:q)") for(int k=0;k<i;k++)q-=ai[k]*b[k];b[i]=q/ai[i];}for(int i=n-1;i>=0;i--){float q=b[i]/a[(size_t)i*n+i];b[i]=q;S_ for(int k=0;k<i;k++)b[k]-=q*a[(size_t)i*n+k];}}
  free(a);
PAR for(int c=0;c<G2;c++){int j=c/NX,i=c%NX;float s[8]={0},zc=zs[j][i],se=land[j][i]>.5f?0.f:1.f;static _Thread_local float w[6000];S_ for(int m=0;m<n;m++){float r=g*sqrtf((x[m]-i)*(x[m]-i)+(y[m]-j)*(y[m]-j)),h=(z[m]-zc)/hz;w[m]=(1+r)*expf(-r-h*h)*(sea[m]!=se?.4f:1.f);}for(int f=0;f<nf;f++){const float*b=d+(size_t)f*n;float q=0;
_Pragma("omp simd reduction(+:q)") for(int m=0;m<n;m++)q+=w[m]*b[m];s[f]=q;}for(int f=0;f<nf;f++)out[(size_t)f*G2+c]=s[f];}}
static int cmpf(const void*a,const void*b){float x=*(float*)a,y=*(float*)b;return x<y?-1:x>y;}
/* one kind of report: bad ones out, crowded ones averaged (one value for each two by two cells), then oi. e: error of one report as a share of the model's error */
static void one(const char*nm,int n,float*x,float*y,float*z,float*sea,float*er,float*d,int nf,float Lk,float hz,float mxd,float*out){int m=0;float*s=malloc(n*4+4);float md[2]={0},sp[2]={0};
  for(int f=0;f<nf;f++){int c=0;for(int i=0;i<n;i++)if(fabsf(d[f*n+i])<mxd)s[c++]=d[f*n+i];if(c<5){memset(out,0,(size_t)nf*G2*4);free(s);return;}qsort(s,c,4,cmpf);md[f]=s[c/2];sp[f]=.74f*(s[c*3/4]-s[c/4]);}
  /* a report that differs from the model far more than its neighbours do is not used */
  int*ok=malloc(n*4+4);
PAR for(int i=0;i<n;i++){ok[i]=1;for(int f=0;f<nf;f++){float dv=d[f*n+i];if(!(fabsf(dv)<mxd)){ok[i]=0;continue;}float w=0,q=0,q2=0;for(int k=0;k<n;k++)if(k!=i&&fabsf(d[f*n+k])<mxd){float r=((x[k]-x[i])*(x[k]-x[i])+(y[k]-y[i])*(y[k]-y[i]))/36,h=(z[k]-z[i])/hz;if(r<9){float g=expf(-r-h*h);w+=g;q+=g*d[f*n+k];q2+=g*d[f*n+k]*d[f*n+k];}}w+=.3f;q+=.3f*md[f];q2+=.3f*(md[f]*md[f]+sp[f]*sp[f]);q/=w;float v_=sqrtf(MAX(q2/w-q*q,.09f*sp[f]*sp[f]));if(fabsf(dv-q)>3.2f*v_+.6f*sp[f])ok[i]=0;}}
  static int cell[G2/4+1][2];memset(cell,-1,sizeof cell);double rms=0;int nk=0;float*D=malloc((size_t)(n+1)*nf*4),*X=malloc(n*16+16),*N=calloc(n+1,4);(void)X;int*to=malloc(n*4+4);
  for(int i=0;i<n;i++)if(ok[i]){rms+=d[i]*d[i];nk++;int c=((int)y[i]/2)*(NX/2)+(int)x[i]/2;int t=cell[c][sea[i]>.5f];if(t<0||fabsf(z[t]-z[i])>.5f*hz){t=m;cell[c][sea[i]>.5f]=m;m++;float w=1;N[t]=w;x[t]=x[i];y[t]=y[i];z[t]=z[i];sea[t]=sea[i];er[t]=er[i];for(int f=0;f<nf;f++)D[f*(size_t)n+t]=d[f*n+i];}
    else{float a=N[t],b=1/(a+1);x[t]=(x[t]*a+x[i])*b;y[t]=(y[t]*a+y[i])*b;z[t]=(z[t]*a+z[i])*b;er[t]=(er[t]*a+er[i])*b;for(int f=0;f<nf;f++)D[f*(size_t)n+t]=(D[f*(size_t)n+t]*a+d[f*n+i])*b;N[t]=a+1;}}
  m=MIN(m,6000);float*E=malloc((size_t)m*nf*4+4);for(int f=0;f<nf;f++)for(int i=0;i<m;i++)E[f*(size_t)m+i]=D[f*(size_t)n+i];for(int i=0;i<m;i++)er[i]/=sqrtf(MIN(N[i],3.f));
  double mean=0;for(int i=0;i<m;i++)mean+=E[i];printf(" %s %d/%d miss %.2f mean %+.2f;",nm,nk,n,sqrt(rms/MAX(nk,1)),mean/MAX(m,1));oi(m,x,y,z,sea,er,E,nf,Lk,hz,out);free(s);free(ok);free(D);free(X);free(N);free(E);free(to);}
static float P_LT=90,P_LP=260;
/* wind corrections from single places pile air up here and thin it out there, which sends pressure waves through the run. Only the part that turns is kept: U = U - grad(chi), chi worked out on cells of 8 x 8 */
static float P_LOWT=800,P_GEO=0,P_BAL=0,P_COL=1,P_BERR=.6f; /* tried on 27 and 28 December 2026: P_GEO, P_BAL and TURN no gain */
static void turning(float (*U)[NX],float (*V)[NX],float (*H)[NX]){enum{Y=NY/8,X=NX/8};static float a[Y][X],b[Y][X],fx[Y][X+1],fy[Y+1][X],c[Y+2][X+2],gx[Y][X],gy[Y][X];
  for(int j=0;j<NY;j++)FI{float e=MIN(MIN(i,NX-1-i),MIN(j,NY-1-j)),w=CLIP((e-4)/36,0.f,1.f);w=w*w*(3-2*w);U[j][i]*=w;V[j][i]*=w;}
  for(int y=0;y<Y;y++)for(int x=0;x<X;x++){float p=0,q=0;for(int j=0;j<8;j++)for(int i=0;i<8;i++){p+=U[8*y+j][8*x+i];q+=V[8*y+j][8*x+i];}a[y][x]=p/64;b[y][x]=q/64;}
  memset(fx,0,sizeof fx);memset(fy,0,sizeof fy);memset(c,0,sizeof c);for(int y=0;y<Y;y++)for(int x=1;x<X;x++)fx[y][x]=.5f*(a[y][x]+a[y][x-1]);for(int y=1;y<Y;y++)for(int x=0;x<X;x++)fy[y][x]=.5f*(b[y][x]+b[y-1][x]);
  for(int n=0;n<900;n++)for(int r=0;r<2;r++)for(int y=1;y<=Y;y++)for(int x=1+(y+r)%2;x<=X;x+=2){float d=fx[y-1][x]-fx[y-1][x-1]+fy[y][x-1]-fy[y-1][x-1],z=.25f*(c[y][x-1]+c[y][x+1]+c[y-1][x]+c[y+1][x]-d);c[y][x]+=1.93f*(z-c[y][x]);}
  for(int y=1;y<=Y;y++)for(int x=1;x<=X;x++){gx[y-1][x-1]=.5f*(c[y][x+1]-c[y][x-1]);gy[y-1][x-1]=.5f*(c[y+1][x]-c[y-1][x]);}
  for(int j=0;j<NY;j++)FI{float y=CLIP((j-3.5f)/8,0.f,Y-1.001f),x=CLIP((i-3.5f)/8,0.f,X-1.001f);int m=y,n=x;y-=m;x-=n;
    #define BI(g) ((1-y)*((1-x)*g[m][n]+x*g[m][n+1])+y*((1-x)*g[m+1][n]+x*g[m+1][n+1]))
    U[j][i]-=BI(gx);V[j][i]-=BI(gy);}
  /* the height field that belongs to the turning wind: f times its streamfunction (m2/s2), into H */
  if(!H)return;for(int y=0;y<Y;y++)for(int x=0;x<X;x++){a[y][x]-=gx[y][x];b[y][x]-=gy[y][x];}memset(c,0,sizeof c);
  #define AT(q,y,x) q[CLIP(y,0,Y-1)][CLIP(x,0,X-1)]
  for(int n=0;n<900;n++)for(int r=0;r<2;r++)for(int y=1;y<=Y;y++)for(int x=1+(y+r)%2;x<=X;x+=2){float d=.5f*(AT(b,y-1,x)-AT(b,y-1,x-2))-.5f*(AT(a,y,x-1)-AT(a,y-2,x-1)),z=.25f*(c[y][x-1]+c[y][x+1]+c[y-1][x]+c[y+1][x]-d);c[y][x]+=1.93f*(z-c[y][x]);}
  for(int y=0;y<Y;y++)for(int x=0;x<X;x++)gx[y][x]=c[y+1][x+1];
  for(int j=0;j<NY;j++)FI{float y=CLIP((j-3.5f)/8,0.f,Y-1.001f),x=CLIP((i-3.5f)/8,0.f,X-1.001f);int m=y,n=x;y-=m;x-=n;H[j][i]=BI(gx)*8*DX/mm[j][i]*fc[j][i];}}
static void assim(double h,int ns){ /* corrections, to be fed in evenly over ns steps */
  static float*o;if(!o)o=al((size_t)4*G2*4);float*b[8];for(int q=0;q<8;q++)b[q]=malloc((nob+nbo+1)*8);memset(Iu,0,sizeof(A3));memset(Iv,0,sizeof(A3));memset(It,0,sizeof(A3));memset(Iq,0,sizeof(A3));memset(Ip,0,sizeof(A2));printf("reports at %+.0f h:",h);
#define BASE(k_) {b[0][n]=q->x;b[1][n]=q->y;b[2][n]=HAS(q->slp)&&!HAS(q->z)?0:q->z;b[3][n]=at2(land,q->x,q->y)>.5f?0.f:1.f;}
#define EACH for(Ob*q=ob;q<ob+nob;q++)if(fabsf(q->h-h)<.01f)
  int n=0;float*W_=(float*)Iq;(void)W_;
  /* balloons: temperature, humidity and wind at each level, spread over the column */
  if(nbo){static A2 F[4][11],UM[11],VM[11],PH,GU,GV;int lv=0,used=0,nT[11]={0};float pl[11];static float e4[4];(void)e4;
    for(int l=1;l<11;l++){float P=BL[l]*100;int c[3]={0};static float X[3][5][2000];float*d[3];for(int q=0;q<3;q++)d[q]=malloc(8*(nbo+1));int nn=0;
      for(int m=0;m<nbo;m++){Bal*q=bo+m;if(fabsf(q->h-h)>.6f)continue;int i=CLIP((int)(q->x+.5f),1,NX-2),j=CLIP((int)(q->y+.5f),1,NY-2);float p0=ps[j][i];if(p0<P+800)continue;nn++;int k=L-1;float pk=0,pm=0;for(;k>0;k--){pk=A[k]+A[k+1]+(B[k]+B[k+1])*p0;pm=A[k-1]+A[k]+(B[k-1]+B[k])*p0;pk*=.5f;pm*=.5f;if(pm<P)break;}k=MAX(k,1);float w=CLIP(logf(P/pm)/logf(pk/pm),0.f,1.f);
        #define MI(X) ((1-w)*(X[j][k-1][i])+w*(X[j][k][i]))
        float T=MI(th)*powf(P*1e-5f,KAP),q0=MI(qv),um=.5f*(MI(u)+((1-w)*u[j][k-1][i+1]+w*u[j][k][i+1])),vm=.5f*(MI(v)+((1-w)*v[j+1][k-1][i]+w*v[j+1][k][i]));
        #define PUT(a_,...) {int t=c[a_];X[a_][0][t]=q->x;X[a_][1][t]=q->y;X[a_][2][t]=0;X[a_][3][t]=0;float V_[]={__VA_ARGS__};X[a_][4][t]=V_[0];d[a_][t]=V_[1];d[a_][t+nbo]=a_==2?V_[2]:0;c[a_]++;}
        if(HAS(q->d[1][l])&&p0>P+P_LOWT){/* near the ground (100 mb) the many stations know better: what a balloon finds there does not hold for 300 km */PUT(0,P_BERR,q->d[1][l]-T)if(HAS(q->d[2][l])&&P>25000)PUT(1,P_BERR,CLIP(qsw(q->d[1][l]-q->d[2][l],P)/qsw(q->d[1][l],P),0.f,1.1f)-q0/qsw(T,P))}if(HAS(q->d[3][l]))PUT(2,HAS(q->d[0][12])?q->d[0][12]:P_BERR,q->d[3][l]-um,q->d[4][l]-vm)}
      if(nn<8){for(int q=0;q<3;q++)free(d[q]);continue;}pl[lv]=P;nT[lv]=c[0];used=MAX(used,nn);memset(F[1][lv],0,sizeof(A2));memset(F[0][lv],0,sizeof(A2));memset(o,0,(size_t)2*G2*4);if(l==4)printf(" balloons %d, 500 mb:",nn);
      /* fields are 11 apart; oi wants the values packed */ for(int f=0;f<c[2];f++)d[2][c[2]+f]=d[2][nbo+f];
      FILE*so=stdout;if(l!=4)stdout=fopen("/dev/null","w");one("T",c[0],X[0][0],X[0][1],X[0][2],X[0][3],X[0][4],d[0],1,300,1e9,12,(float*)F[0][lv]);/* where balloons make the air warmer the heights above rise: the wind that goes with that comes first, the measured winds correct what is then left */
      if(l==1||!lv){memset(PH,0,sizeof PH);}memset(GU,0,sizeof GU);memset(GV,0,sizeof GV);if(P_GEO>0&&c[0]>=8){PAR for(int j=0;j<NY;j++)FI PH[j][i]+=R*(lv?.5f*(F[0][lv-1][j][i]+F[0][lv][j][i])*logf(pl[lv-1]/P):F[0][0][j][i]*MAX(logf(ps[j][i]/P),0.f));
        PAR for(int j=2;j<NY-2;j++)for(int i=2;i<NX-2;i++){float f=MAX(fc[j][i],5e-5f),ug=-mm[j][i]/f*(PH[j+2][i]-PH[j-2][i])/(4*DX),vg=mm[j][i]/f*(PH[j][i+2]-PH[j][i-2])/(4*DX),c_=P_GEO/(1+sqrtf(ug*ug+vg*vg)/20);GU[j][i]=ug*c_;GV[j][i]=vg*c_;}
        for(int f=0;f<c[2];f++){d[2][f]-=at2(GU,X[2][0][f],X[2][1][f]);d[2][c[2]+f]-=at2(GV,X[2][0][f],X[2][1][f]);}}
      one("wind",c[2],X[2][0],X[2][1],X[2][2],X[2][3],X[2][4],d[2],2,300,1e9,35,o);PAR for(int j=0;j<NY;j++)FI{UM[lv][j][i]=o[(size_t)j*NX+i]+GU[j][i];VM[lv][j][i]=o[G2+(size_t)j*NX+i]+GV[j][i];}if(l<8)one("moisture",c[1],X[1][0],X[1][1],X[1][2],X[1][3],X[1][4],d[1],1,250,1e9,.8,(float*)F[1][lv]);if(l!=4){fclose(stdout);stdout=so;}
      lv++;for(int q=0;q<3;q++)free(d[q]);}
    if(getenv("TURN")){static A2 HM[11];for(int m=0;m<lv;m++)turning(UM[m],VM[m],HM[m]); /* warmth that fits the new winds (thermal wind), so that they are not thrown out again within hours; less of it where balloons have measured the warmth */
      if(P_BAL>0&&lv>2)for(int m=0;m<lv;m++){int a=MAX(m-1,0),e=MIN(m+1,lv-1);float g=P_BAL*(nT[m]>=8?.3f:1.f)/(R*logf(pl[a]/pl[e]));PAR for(int j=0;j<NY;j++)FI F[0][m][j][i]+=g*(HM[e][j][i]-HM[a][j][i]);}}
    if(lv>2)PAR for(int j=0;j<NY;j++)FK FI{float p=.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*ps[j][i]);int m=1;while(m<lv-1&&pl[m]>p)m++;float w=CLIP(logf(pl[m-1]/p)/logf(pl[m-1]/pl[m]),0.f,1.f),top=p<1e4f?0:1,lowp=p>pl[0]?expf(-(p-pl[0])/6000):1;/* not much is known below the lowest level */
#define IV(X) (((1-w)*X[m-1][j][i]+w*X[m][j][i])*top*lowp)
      float x=expf(KAP*logf(p*1e-5f)),t=th[j][k][i]*x,dT=IV(F[0]);It[j][k][i]=dT/x;Iq[j][k][i]=IV(F[1])*qsw(t+dT,p)+qv[j][k][i]*(.0687f*dT);Iu[j][k][i]=IV(UM);Iv[j][k][i]=IV(VM);}}
  /* pressure, with the wind and the warmth of the column that belong to it */
  n=0;EACH if(HAS(q->ps)||HAS(q->slp)){BASE(0)float p0=at2(ps,q->x,q->y),z0_=at2(zs,q->x,q->y);int i=q->x+.5f,j=q->y+.5f;float t=th[j][L-4][i]*powf(p0*1e-5f,KAP)*1.0f;float zo=HAS(q->ps)?q->z:0,po=HAS(q->ps)?q->ps:q->slp,dz=zo-z0_;if(fabsf(dz)>350||(!HAS(q->ps)&&z0_>60))continue;
    float pm=p0*expf(-GR*dz/(R*(t-.00325f*dz)));b[4][n]=.7f+fabsf(dz)/200+zo/1500;b[5][n]=po-pm;n++;}
  one("pressure",n,b[0],b[1],b[2],b[3],b[4],b[5],1,P_LP,1e9,1500,o);A2*DP=(A2*)o;static A2 df;
  if(getenv("NOPOB"))memset(o,0,G2*4);
PAR for(int j=0;j<NY;j++)FI{Ip[j][i]=DP[0][j][i];df[j][i]=DP[0][j][i]/ps[j][i]*R*th[j][L-4][i]*powf(ps[j][i]*1e-5f,KAP);}
  for(int r=0;r<14;r++){static A2 t;memcpy(t,df,sizeof t);PAR for(int j=1;j<NY-1;j++)for(int i=1;i<NX-1;i++)df[j][i]=.25f*t[j][i]+.125f*(t[j][i-1]+t[j][i+1]+t[j-1][i]+t[j+1][i])+.0625f*(t[j-1][i-1]+t[j-1][i+1]+t[j+1][i-1]+t[j+1][i+1]);}/* wind follows only the broad pattern */
PAR for(int j=1;j<NY-1;j++)FK for(int i=1;i<NX-1;i++){float p=.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*ps[j][i]),l=logf(p/3e4f)/logf(1e5f/3e4f),w=CLIP(l,0.f,1.f),f=MAX(fc[j][i],5e-5f);if(p>3e4f)It[j][k][i]+=-df[j][i]/(R*1.204f)*powf(p*1e-5f,-KAP);
    float ug=-w/f*mm[j][i]*(df[j+1][i]-df[j-1][i])/(2*DX),vg=w/f*mm[j][i]*(df[j][i+1]-df[j][i-1])/(2*DX),c=.85f/(1+sqrtf(ug*ug+vg*vg)/15);Iu[j][k][i]+=ug*c;Iv[j][k][i]+=vg*c;}
  /* warmth and moisture near the ground: through the mixed layer by day, in a shallow layer on calm nights */
  n=0;EACH if(HAS(q->T)){BASE(0)float zm=at2(zs,q->x,q->y),dz=(HAS(q->z)?q->z:zm)-zm;if(fabsf(dz)>500)continue;b[4][n]=.5f+fabsf(dz)/300;b[5][n]=q->T-upT(q->x,q->y,dz);n++;}
  one("T 2 m",n,b[0],b[1],b[2],b[3],b[4],b[5],1,P_LT,450,18,o);memcpy(o+3*G2,o,G2*4);
  n=0;EACH if(HAS(q->Td)){BASE(0)float zm=at2(zs,q->x,q->y),dz=(HAS(q->z)?q->z:zm)-zm;if(fabsf(dz)>500)continue;float p=at2(ps,q->x,q->y);b[4][n]=.55f+fabsf(dz)/300;b[5][n]=1000*(qsw(q->Td,p)-at2(Q2,q->x,q->y));n++;}
  one("moisture",n,b[0],b[1],b[2],b[3],b[4],b[5],1,P_LT,450,8,o+2*G2);
  n=0;int nw=0;EACH if(HAS(q->u))nw++;EACH if(HAS(q->u)){BASE(0)b[4][n]=.8f;b[5][n]=q->u-at2(U10,q->x,q->y);b[5][n+nw]=q->v-at2(V10,q->x,q->y);n++;}
  one("wind",n,b[0],b[1],b[2],b[3],b[4],b[5],2,80,500,15,o);printf("\n");
  A2*X=(A2*)o;
PAR for(int j=1;j<NY-1;j++)for(int i=1;i<NX-1;i++){float P=ps[j][i],z=0,hs=CLIP(.9f*pblh[j][i],160.f,2000.f),dT=CLIP(X[3][j][i],-10.f,10.f),dq=CLIP(X[2][j][i],-4.f,4.f)*1e-3f,dqa=dq*(P_QST>0&&land[j][i]>.5f?1-P_QST*CLIP((th[j][L-1][i]*powf(P*1e-5f,KAP)-T2[j][i]-.3f)/1.2f,0.f,1.f):1),e0=powf(P*1e-5f,KAP),done=0;for(int k=L-1;k>L-16;k--){float pb=A[k+1]+B[k+1]*P,pt=A[k]+B[k]*P,p=.5f*(pb+pt),x=powf(p*1e-5f,KAP),t=th[j][k][i]*x,h=(pb-pt)/p*R*t/GR;z+=.5f*h;float r=z/hs,w=r<.8f?1:expf(-(r-.8f)*(r-.8f)*3);
        float have=It[j][k][i];It[j][k][i]+=w*(dT/e0-0*have);Iq[j][k][i]+=w*dqa;float wu=expf(-z/MAX(hs,250.f));Iu[j][k][i]+=wu*X[0][j][i];Iv[j][k][i]+=wu*X[1][j][i];z+=.5f*h;(void)done;}
      if(land[j][i]>.5f){Ts[j][i]+=.8f*dT;Tg1[j][i]+=.35f*dT;if(swe[j][i]>8){Ts[j][i]=MIN(Ts[j][i],273.15f);Tg1[j][i]=MIN(Tg1[j][i],273.15f);}}T2[j][i]+=dT;Q2[j][i]=MAX(Q2[j][i]+dq,1e-6f);U10[j][i]+=X[0][j][i];V10[j][i]+=X[1][j][i];}
  /* the wind corrections must not pile air up: whatever they do in single layers, taken over the whole column they only turn. The stations' pressure says how much air there is */
  if(P_COL>0){static A2 CU,CV,AU,AV;PAR for(int j=0;j<NY;j++){R1 m;memset(m,0,sizeof m);memset(CU[j],0,sizeof CU[j]);memset(CV[j],0,sizeof CV[j]);FK S_ FI{float d=A[k+1]-A[k]+(B[k+1]-B[k])*ps[j][i];m[i]+=d;CU[j][i]+=d*Iu[j][k][i];CV[j][i]+=d*Iv[j][k][i];}S_ FI{CU[j][i]/=m[i];CV[j][i]/=m[i];}}
    memcpy(AU,CU,sizeof AU);memcpy(AV,CV,sizeof AV);turning(CU,CV,0);double q=0;PAR for(int j=0;j<NY;j++)FI{AU[j][i]=P_COL*(CU[j][i]-AU[j][i]);AV[j][i]=P_COL*(CV[j][i]-AV[j][i]);}
    for(int j=40;j<NY-40;j++)for(int i=40;i<NX-40;i++)q+=AU[j][i]*AU[j][i]+AV[j][i]*AV[j][i];printf(" wind that would only pile air up taken out: %.3f m/s\n",sqrt(q/((NX-80.)*(NY-80))));
    PAR for(int j=0;j<NY;j++)FK FI{Iu[j][k][i]+=AU[j][i];Iv[j][k][i]+=AV[j][i];}}
  float s=1.f/ns;/* wind corrections to the faces, away from the edge */
PAR for(int j=0;j<NY;j++)FK FI{float e=MIN(MIN(i,NX-1-i),MIN(j,NY-1-j)),w=CLIP((e-4)/8,0.f,1.f)*s;It[j][k][i]*=w;Iq[j][k][i]*=w;Iu[j][k][i]*=w;Iv[j][k][i]*=w;if(!k)Ip[j][i]*=w;}
  for(int q=0;q<8;q++)free(b[q]);}
static void incstat(void){float a[5]={0};for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){a[4]=MAX(a[4],fabsf(Ip[j][i]));FK{a[0]=MAX(a[0],fabsf(Iu[j][k][i]));a[1]=MAX(a[1],fabsf(Iv[j][k][i]));a[2]=MAX(a[2],fabsf(It[j][k][i]));a[3]=MAX(a[3],fabsf(Iq[j][k][i]));}}printf(" largest change of one step: u %.2f v %.2f T %.2f q %.2f g/kg p %.1f Pa\n",a[0],a[1],a[2],a[3]*1e3,a[4]);}
/* what the reports corrected in the last hour is mostly what the model gets wrong every hour: after they have been taken in, a part of that correction goes on, fading (FADE: share of its strength, FTAU: hours) */

static void feedon(float f){PAR for(int j=1;j<NY-1;j++)for(int k=L-16;k<L;k++)for(int i=1;i<NX-1;i++){th[j][k][i]+=f*It[j][k][i];float q=qv[j][k][i]+f*Iq[j][k][i];qv[j][k][i]=MAX(q,.1f*qv[j][k][i]);u[j][k][i]+=f*.5f*(Iu[j][k][i]+Iu[j][k][i-1]);v[j][k][i]+=f*.5f*(Iv[j][k][i]+Iv[j-1][k][i]);}}
static void feed(void){
PAR for(int j=1;j<NY-1;j++)FK for(int i=1;i<NX-1;i++){th[j][k][i]+=It[j][k][i];float q=qv[j][k][i]+Iq[j][k][i];qv[j][k][i]=MAX(q,.1f*qv[j][k][i]);u[j][k][i]+=.5f*(Iu[j][k][i]+Iu[j][k][i-1]);v[j][k][i]+=.5f*(Iv[j][k][i]+Iv[j-1][k][i]);if(!k)ps[j][i]+=Ip[j][i];}}
static double dbgt=1e9,tnow_;
static void chk(const char*n){if(tnow_<dbgt)return;struct{const char*n;float (*a)[L][NX];}X[]={{"u",u},{"v",v},{"th",th},{"qv",qv},{"qc",qc},{"qr",qr},{"qs",qs},{"sk",smo?sk:qs},{"hr",hr},{"M",M},{"Dv",Dv},{"tu",tu},{"su",su},{"st",st},{"sv",sv},{"d2",d2},{"Fx",Fx},{"Fy",Fy},{"Fz",Fz}};for(int q=0;q<19;q++)for(int j=3;j<NY-3;j++)FK for(int i=3;i<NX-3;i++){unsigned b;memcpy(&b,&X[q].a[j][k][i],4);if((b>>23&255)==255){printf("%s: %s bad at j %d k %d i %d\n",n,X[q].n,j,k,i);fflush(stdout);if(q!=17)exit(5);}}}
#include <time.h>
static double tm_[8];static double cpu(void){struct timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+t.tv_nsec*1e-9;}
#define TM(k,x) {double t_=cpu();x;tm_[k]+=cpu()-t_;}
/* ---- one step ---- */
/* a storm squeezed into a single cell can rise faster than one layer per step and break the run. There the column shares its warmth and wind with its neighbours */

/* In steep valleys on calm cold nights a single cell can run away from its neighbours, tens of degrees within hours, until the run breaks. In the lowest layers what a cell differs from the mean of
   its four neighbours beyond 15 K is evened out, and the air near the ground is at most 40 K colder (potential temperature) than about half a kilometre above */
static void tame(void){long n=0;static float (*o)[NX];if(!o)o=al(G2*4);for(int k=L-1;k>=L-12;k--){
PAR for(int j=2;j<NY-2;j++)for(int i=2;i<NX-2;i++)o[j][i]=.25f*(th[j][k][i-1]+th[j][k][i+1]+th[j-1][k][i]+th[j+1][k][i])-th[j][k][i];
#pragma omp parallel for reduction(+:n)
    for(int j=2;j<NY-2;j++)for(int i=2;i<NX-2;i++){float d=o[j][i],a=fabsf(d)-15,x=0;if(a>0){x=.5f*a*(d>0?1:-1);n++;}if(k>L-7){float c=th[j][L-7][i]-40-th[j][k][i];if(c>x){x=c>0?MAX(x,.3f*c):x;n+=c>0;}}th[j][k][i]+=x;}}
PAR for(int j=2;j<NY-2;j++)for(int i=2;i<NX-2;i++)if(land[j][i]>.5f){float e=powf(ps[j][i]*1e-5f,KAP),c=(th[j][L-7][i]-48)*e;if(Ts[j][i]<c)Ts[j][i]+=.3f*(c-Ts[j][i]);}
  ntame+=n;}
static void calm(void){static int*q;static float*o;static int cap;if(!q){cap=20000;q=al(cap*8+64);o=al((size_t)cap*3*L*4);}int n=0;float mx=0;
#pragma omp parallel for reduction(max:mx)
  for(int j=5;j<NY-5;j++){R1 c;memset(c,0,sizeof c);for(int k=1;k<L;k++){float a=A[k+1]-A[k],b=B[k+1]-B[k];S_ for(int i=5;i<NX-5;i++){float x=fabsf(Fz[j][k][i])/(a+b*ps[j][i]);c[i]=MAX(c[i],x);}}
    for(int i=5;i<NX-5;i++){mx=MAX(mx,c[i]);if(c[i]>.75f){int m;
#pragma omp atomic capture
        m=n++;
        if(m<cap){q[2*m]=j*NX+i;((float*)q)[2*m+1]=.2f*MIN((c[i]-.75f)/.5f,1.f);}}}}
  n=MIN(n,cap);cmx=MAX(cmx,mx);ncalm+=n;
PAR for(int m=0;m<n;m++){int j=q[2*m]/NX,i=q[2*m]%NX;float w=((float*)q)[2*m+1],*r=o+(size_t)m*3*L;FK{r[k]=w*(th[j][k][i+1]+th[j][k][i-1]+th[j+1][k][i]+th[j-1][k][i]-4*th[j][k][i]);r[L+k]=w*(u[j][k][i+1]+u[j][k][i-1]+u[j+1][k][i]+u[j-1][k][i]-4*u[j][k][i]);r[2*L+k]=w*(v[j][k][i+1]+v[j][k][i-1]+v[j+1][k][i]+v[j-1][k][i]-4*v[j][k][i]);}}
  for(int m=0;m<n;m++){int j=q[2*m]/NX,i=q[2*m]%NX;float*r=o+(size_t)m*3*L;FK{th[j][k][i]+=r[k];u[j][k][i]+=r[L+k];v[j][k][i]+=r[2*L+k];}}}
static int nsub=4,n0sub=2; /* short steps for the fast waves in one step */
static void step(int n){
tnow_=tnow;PAR for(int j=0;j<NY;j++){FK S_ FI mf[j][k][i]=1+.608f*qv[j][k][i]-qc[j][k][i]-qr[j][k][i]-qs[j][k][i];if(gra)FK S_ FI mf[j][k][i]-=qg[j][k][i];memcpy(u0[j],u[j],sizeof(R3));memcpy(v0[j],v[j],sizeof(R3));memcpy(t0[j],th[j],sizeof(R3));memcpy(ps0[j],ps[j],sizeof(R1));memcpy(W1[j],th[j],sizeof(R3));memset(Fx[j],0,sizeof(R3));memset(Fy[j],0,sizeof(R3));memset(Fz[j],0,sizeof(R3));}
  if(nh){PAR for(int j=0;j<NY;j++){memcpy(w0[j],w[j],sizeof(R3));memcpy(qn0[j],qn[j],sizeof(R3));}}
  TM(1,exner())for(int s=0;s<3;s++){TM(0,slow())if(nh)TM(0,sloww())if(s)
PAR for(int j=0;j<NY;j++){memcpy(W1[j],th[j],sizeof(R3));memcpy(u[j],u0[j],sizeof(R3));memcpy(v[j],v0[j],sizeof(R3));memcpy(th[j],t0[j],sizeof(R3));memcpy(ps[j],ps0[j],sizeof(R1));}
    if(nh){PAR for(int j=2;j<NY-2;j++){if(s){memcpy(w[j],w0[j],sizeof(R3));memcpy(qn[j],qn0[j],sizeof(R3));}tops(j,ps0[j],(const float(*)[NX])t0[j],zb[j]);memcpy(zo[j],zb[j],sizeof(R3));}}
    memcpy(psp,ps,sizeof ps);TM(1,fast(s==2?nsub:s?nsub/2:n0sub,s==0?dt/3/n0sub:dt/nsub,s==2))chk("fast");}
  calm();tame();chk("calm");
  TM(2,tracers())chk("tracers");static int every;if(!every)every=(int)(900/dt+.5);int cu=n%5==0?5:0;double hh=tnow;
  double c_=cpu();if(n%every==0)
#pragma omp parallel for schedule(dynamic,4)
    for(int j=3;j<NY-3;j++)radrow(j,every*dt/3600);
  tm_[3]+=cpu()-c_;c_=cpu();chk("rad");
#pragma omp parallel for schedule(dynamic,4)
  for(int j=3;j<NY-3;j++)physrow(j,dt,cu);
  tm_[4]+=cpu()-c_;chk("phys");
PAR for(int j=4;j<NY-3;j++)FK S_ for(int i=4;i<NX-3;i++){u[j][k][i]+=.5f*(tu[j][k][i]+tu[j][k][i-1]);v[j][k][i]+=.5f*(tv[j][k][i]+tv[j-1][k][i]);}
  (void)hh;}
/* ---- results ---- */
static FILE*fo;static int bad(double h){double m=0,pmn=1e9,pmx=0,tmn=1e9,tmx=0;int nan=0;
#pragma omp parallel for reduction(max:m,pmx,tmx) reduction(min:pmn,tmn) reduction(+:nan)
  for(int j=0;j<NY;j++){for(int i=0;i<NX;i++){float p=ps[j][i];if(!(p>3e4f&&p<1.12e5f)||*(unsigned*)&p>>23==0xff)nan++;pmn=MIN(pmn,p);pmx=MAX(pmx,p);FK{float w=u[j][k][i]*u[j][k][i]+v[j][k][i]*v[j][k][i],t=th[j][k][i];unsigned b;memcpy(&b,&w,4);if((b>>23&255)==255)nan++;m=MAX(m,w);if(k==L-1){tmn=MIN(tmn,t);tmx=MAX(tmx,t);}}}}
  m=sqrt(m);if(nan||m>135||tmn<200||tmx>360){int J=0,I=0,K=0;float ma=0;for(int j=0;j<NY;j++)FK FI if(fabsf(u[j][k][i])+fabsf(v[j][k][i])>ma){ma=fabsf(u[j][k][i])+fabsf(v[j][k][i]);J=j;K=k;I=i;}printf("strongest wind at row %d layer %d column %d. ",J,K,I);printf("STOPPED at %+.2f h: impossible values (wind %.0f m/s, ground pressure %.0f to %.0f mb, %d broken cells, air at the ground %.0f to %.0f K)\n",h,m,pmn/100,pmx/100,nan,tmn,tmx);
      if(tmn<200||tmx>360){for(int j=0;j<NY;j++)FI if(tmn<200?th[j][L-1][i]==tmn:th[j][L-1][i]==tmx){J=j;I=i;}printf("there: row %d column %d, %.1fN %.1fE, ground %.0f m, land %.2f, snow %.0f, ice %.2f, ground warmth %.1f %.1f, pressure %.0f; layers from below:",J,I,lat[J][I],lon[J][I],zs[J][I],land[J][I],swe[J][I],ice[J][I],Ts[J][I],Tg1[J][I],ps[J][I]/100);for(int k=L-1;k>L-9;k--)printf(" %.1f",th[J][k][I]);printf(" | around:");for(int b=-1;b<2;b++)for(int a=-1;a<2;a++)printf(" %.1f",th[CLIP(J+b,0,NY-1)][L-1][CLIP(I+a,0,NX-1)]);printf(" | u %.1f v %.1f\n",u[J][L-1][I],v[J][L-1][I]);}
      fflush(stdout);return 1;}return 0;}
static void dump(double h){static float o[16][NY][NX];
PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){int jj=CLIP(j,3,NY-4),ii=CLIP(i,3,NX-4);o[0][j][i]=T2[jj][ii];o[1][j][i]=CLIP(Q2[jj][ii]/qsw(T2[jj][ii],ps[jj][ii]),.02f,1.f)*100;o[2][j][i]=U10[jj][ii];o[3][j][i]=V10[jj][ii];o[5][j][i]=rain[jj][ii];o[6][j][i]=snow[jj][ii];
    float P=ps[j][i],T[L],lp[L],x;FK{float p=.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*P);lp[k]=logf(p);T[k]=th[j][k][i]*expf(KAP*logf(p*1e-5f));}
    /* sea-level pressure with the warmth of the air about 1.2 km up, so that cold valleys do not show as highs */ int k=L-1;while(k>1&&expf(lp[k])>P-12000)k--;x=T[k]*expf(R*.0065f/GR*(logf(P)-lp[k]))*(1+.608f*qv[j][k][i]);x=x>290.5f?.5f*(x+290.5f):x;o[4][j][i]=P*powf(1+.0065f*zs[j][i]/x,GR/R/.0065f)/100;
    #define PL(X,pp) ({float q=logf(pp),r;int m=L-1;while(m>1&&lp[m-1]>q)m--;float w=(q-lp[m-1])/(lp[m]-lp[m-1]);w=CLIP(w,0.f,1.f);r=X[m-1]*(1-w)+X[m]*w;r;})
    float t8=PL(T,85000.f);if(P<87000)t8=T[k]*expf(R*.0062f/GR*(logf(85000.f)-lp[k]));o[7][j][i]=t8;float zz=GR*zs[j][i],l1=logf(P),z5=0;int f=0;for(int k=L-1;k>=0&&!f;k--){float pt=MAX(A[k]+B[k]*P,1.f),l0=logf(pt),tv=T[k]*(1+.608f*qv[j][k][i]);if(pt<=50000){z5=zz+R*tv*(l1-logf(50000.f));f=1;}zz+=R*tv*(l1-l0);l1=l0;}o[8][j][i]=z5/GR;o[9][j][i]=pblh[jj][ii];o[10][j][i]=cldc[jj][ii];o[11][j][i]=Ts[jj][ii];o[12][j][i]=glw[jj][ii];o[13][j][i]=swe[jj][ii];o[14][j][i]=o[15][j][i]=0;if(smo){o[14][j][i]=sk[jj][L-1][ii]*P/(R*T[L-1]);FK o[15][j][i]+=4.5e-6f*sk[jj][k][ii]*(A[k+1]-A[k]+(B[k+1]-B[k])*P)/GR;}}
  float H=h;fwrite(&H,4,1,fo);fwrite(o,sizeof o,1,fo);fflush(fo);}
/* everything at the start of the forecast, for the global model: ground pressure, then T, u, v (along the grid), q of every layer at the cell centres */
static void whole(const char*fn){FILE*f=fopen(fn,"wb");static float o[4][L][NY][NX];if(!f)return;fwrite(ps,sizeof ps,1,f);
PAR for(int j=0;j<NY;j++)FK FI{int a=MIN(i+1,NX-1),b=MIN(j+1,NY-1);float p=.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*ps[j][i]);o[0][k][j][i]=th[j][k][i]*expf(KAP*logf(p*1e-5f));o[1][k][j][i]=.5f*(u[j][k][i]+u[j][k][a]);o[2][k][j][i]=.5f*(v[j][k][i]+v[b][k][i]);o[3][k][j][i]=qv[j][k][i];}
  fwrite(o,sizeof o,1,f);fclose(f);}
/* the column above every second point, for soundings: ground pressure, 2 m temperature and vapour, 10 m wind, then T, u, v, q of every layer */
static int cstr=2,coff=0,dmp0=0; /* every how many cells, and which hours */
static void columns4(FILE*f){static float o[5+4*L][NY/4][NX/4];
PAR for(int y=0;y<NY/4;y++)for(int x=0;x<NX/4;x++)for(int c=0;c<5+4*L;c++){float s=0;for(int b=0;b<2;b++)for(int a=0;a<2;a++){int j=4*y+b,i=4*x+a;if(c<5)s+=c==0?ps[j][i]:c==1?T2[j][i]:c==2?Q2[j][i]:c==3?U10[j][i]:V10[j][i];else{int k=(c-5)%L,q=(c-5)/L;s+=q==0?th[j][k][i]*expf(KAP*logf(.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*ps[j][i])*1e-5f)):q==1?.5f*(u[j][k][i]+u[j][k][i+1]):q==2?.5f*(v[j][k][i]+v[MIN(j+1,NY-1)][k][i]):qv[j][k][i];}}o[c][y][x]=.25f*s;}
  fwrite(o,sizeof o,1,f);
  if(smo&&getenv("SMC")){FILE*g=fopen(getenv("SMC"),"ab");static float q[L/2][NY/8][NX/8];memset(q,0,sizeof q);for(int k=0;k<L;k++)for(int y=0;y<NY/8*8;y++)for(int x=0;x<NX/8*8;x++)q[k/2][y/8][x/8]+=sk[y][k][x]/128;if(g){fwrite(q,sizeof q,1,g);fclose(g);}}}
static void columns(const char*fn){FILE*f=fopen(fn,"ab");static float o[5+4*L][NY/2][NX/2];if(!f)return;if(cstr==4){columns4(f);fclose(f);return;}
PAR for(int y=0;y<NY/2;y++)for(int x=0;x<NX/2;x++){int j=2*y,i=2*x;o[0][y][x]=ps[j][i];o[1][y][x]=T2[j][i];o[2][y][x]=Q2[j][i];o[3][y][x]=U10[j][i];o[4][y][x]=V10[j][i];
  FK{float p=.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*ps[j][i]);o[5+k][y][x]=th[j][k][i]*expf(KAP*logf(p*1e-5f));o[5+L+k][y][x]=.5f*(u[j][k][i]+u[j][k][i+1]);o[5+2*L+k][y][x]=.5f*(v[j][k][i]+v[j+1][k][i]);o[5+3*L+k][y][x]=qv[j][k][i];}}
  fwrite(o,sizeof o,1,f);fclose(f);}
/* what storms do, every minute looked at, every quarter of an hour written: rain of the quarter hour (mm), strongest echo of the column (dBZ), fastest rise (m/s), turning of the updraft 2 to 5 km up (m2/s2), strongest gust at the ground (m/s), height of the 18 dBZ echo (km) */
static float P_ZS=680,P_ZM=2.2e4f; /* echo of dry snow (Hogan et al. 2006, 3 GHz: weaker the colder) and of melting snow. 30 Dec 2026: Oregon and Nevada, share above 20 dBZ 72 -> 58 % (radar 57), above 35 26 -> 19 (17); storm cores in Carolina unchanged. Hail keeps the old formula, it was tuned with it */ static FILE*sto_;static float stev=900;static int llv=0;static float (*sx)[NY][NX];static void storms(int n){if(!sx){sx=al(9*sizeof(A2));memcpy(sx[8],rain,sizeof(A2));}
PAR for(int j=6;j<NY-6;j++)for(int i=6;i<NX-6;i++){float P=ps[j][i],z=0,uh=0,mw=0,e=-20,et=0,ug=0,shi=0,z0=-1,z20=-1,lv=0,lz=0;/* hail size after Witt et al. 1998 from the echo above the freezing level */float tb=0;for(int k=L-1;k>1;k--){float a=A[k]+B[k]*P,b=A[k+1]+B[k+1]*P,p=.5f*(a+b),t=th[j][k][i]*powf(p*1e-5f,KAP),r=p/(R*t),h=(b-a)/(r*GR),wv=nh?.5f*(w[j][k][i]+(k<L-1?w[j][k+1][i]:0)):0;z+=.5f*h;mw=MAX(mw,wv);
      if(z>2000&&z<5000){float vo=mm[j][i]/DX*.25f*((v[j][k][i+1]+v[j+1][k][i+1]-v[j][k][i-1]-v[j+1][k][i-1])-(u[j+1][k][i]+u[j+1][k][i+1]-u[j-1][k][i]-u[j-1][k][i+1]));uh+=wv*vo*h;}
      if(llv&&z<1000){float vo=mm[j][i]/DX*.25f*((v[j][k][i+1]+v[j+1][k][i+1]-v[j][k][i-1]-v[j+1][k][i-1])-(u[j+1][k][i]+u[j+1][k][i+1]-u[j-1][k][i]-u[j-1][k][i+1]));lv=(lv*lz+vo*1e4f*h)/(lz+h);lz+=h;}
      if(z<400){float a_=.5f*(u[j][k][i]+u[j][k][i+1]),b_=.5f*(v[j][k][i]+v[j+1][k][i]);ug=MAX(ug,sqrtf(a_*a_+b_*b_));}
      float zr=2.0e4f*powf(MAX(r*qr[j][k][i]*1e3f,1e-6f),1.6f),zs_=(t>273.15f?P_ZM:P_ZS*expf(.0756f*(t-273.15f)))*powf(MAX(r*qs[j][k][i]*1e3f,1e-6f),1.667f),n0=gra&&P_GV>0&&n0f[j][k][i]>0?n0f[j][k][i]:N0G,zg=gra&&qg[j][k][i]>1e-8f?(t>273.15f?1.1e5f:4.5e4f)*powf(r*qg[j][k][i]*1e3f,1.75f)*powf(4e5f/n0,.75f)*sqrtf(sqrtf(gdens(n0)/600)):0,d=10*log10f(zr+zs_+zg+1e-2f),dh=10*log10f(zr+(t>273.15f?2.2e4f:2.5e3f)*powf(MAX(r*qs[j][k][i]*1e3f,1e-6f),1.65f)+zg+1e-2f);if(t<273.15f&&z0<0)z0=z;if(t<253.15f&&z20<0)z20=z;if(z0>=0&&dh>40){float wt=z20<0?CLIP((z-z0)/3300,0.f,1.f):1,wz=CLIP((dh-40)/10,0.f,1.f);shi+=5e-6f*powf(10,.084f*dh)*wz*wt*h;}(void)tb;e=MAX(e,d);if(d>18)et=(z+zs[j][i])*1e-3f;z+=.5f*h;}
    float w1=sqrtf(U10[j][i]*U10[j][i]+V10[j][i]*V10[j][i]),dw=MAX(ug-w1,0.f);sx[1][j][i]=MAX(sx[1][j][i],e);sx[2][j][i]=MAX(sx[2][j][i],mw);if(fabsf(uh)>fabsf(sx[3][j][i]))sx[3][j][i]=uh;sx[4][j][i]=MAX(sx[4][j][i],w1+dw*(rain[j][i]-sx[8][j][i]>.3f?.8f:.4f));sx[5][j][i]=MAX(sx[5][j][i],et);sx[6][j][i]=MAX(sx[6][j][i],2.54f*sqrtf(.1f*shi));if(!llv)sx[7][j][i]=gra?hail[j][i]:0;else if(fabsf(lv)>fabsf(sx[7][j][i]))sx[7][j][i]=lv;}
  if(n%(int)(stev/dt+.5)==0&&n){PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)sx[0][j][i]=rain[j][i]-sx[8][j][i];float h=tnow;fwrite(&h,4,1,sto_);fwrite(sx,sizeof(A2),8,sto_);fflush(sto_);memset(sx,0,8*sizeof(A2));memcpy(sx[8],rain,sizeof(A2));}}
static void rd(void*p,size_t n){if(fread(p,4,n,fin)!=n){fprintf(stderr,"short input\n");exit(2);}}
static void radtest(void){static float T[L][NX],p[L][NX],dp[L][NX],q[L][NX],tc[L][NX],net[L+1][NX],ts[NX],dn[NX],ol[NX];int n;if(scanf("%d",&n)!=1)return;for(int g=0;g<NGP;g++)if(scanf("%f %f %f %f %f",gw+g,gt+g,kh+g,kd+g,kn+g)!=5)return;for(int i=0;i<n;i++){if(scanf("%f",ts+i)!=1)return;FK if(scanf("%f %f %f %f %f",&p[k][i],&dp[k][i],&T[k][i],&q[k][i],&tc[k][i])!=5)return;}
  lwrad(n,T,p,dp,q,tc,ts,net,dn,ol);for(int i=0;i<n;i++){printf("%f %f",dn[i],ol[i]);FK printf(" %f",(net[k+1][i]-net[k][i])*GR/(CP*dp[k][i])*86400);printf("\n");}}
/* the model's own state, handed from run to run: everything that moves, and the warmth and snow of the ground */
static A2*const keep2[]={&ps,&Ts,&Tg1,&Tg2,&Tg3,&swe};
#define KX A3*X[]={u,v,th,qv,qc,qr,qs,smo?sk:0};static float o[L][NY][NX];
static void keepsave(const char*fn){FILE*f=fopen(fn,"wb");if(!f)return;KX for(int q=0;q<6;q++)fwrite(*keep2[q],sizeof(A2),1,f);
  for(int q=0;q<8;q++){if(X[q]){PAR for(int k=0;k<L;k++)for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)o[k][j][i]=((float(*)[L][NX])X[q])[j][k][i];}else memset(o,0,sizeof o);fwrite(o,sizeof o,1,f);}fclose(f);}
/* Where a kept state fades into the world run, the winds of the two do not fit together: as much air as they disagree about would pile up there and run through the country as waves of pressure.
   So after the fading the whole column gets the small wind (the same at every height) that makes the air pile up exactly as the two states themselves say, each with its share. */
static A2 jU,jV,jD,jR,jX,jP,jQ;
static void colflux(float*(*u_)(int,int,int),float*(*v_)(int,int,int),A2 p){PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){int a=MAX(i-1,0),b=MAX(j-1,0);float pu=.5f*(p[j][i]+p[j][a]),pv=.5f*(p[j][i]+p[b][i]),x=0,y=0;FK{float da=A[k+1]-A[k],db=B[k+1]-B[k];x+=*u_(k,j,i)*(da+db*pu);y+=*v_(k,j,i)*(da+db*pv);}jU[j][i]=x/mu_[j][i];jV[j][i]=y/mv_[j][i];}}
static float*uat(int k,int j,int i){return&u[j][k][i];}static float*vat(int k,int j,int i){return&v[j][k][i];}
static float (*jf1)[NY][NX],(*jf2)[NY][NX];static float*u1at(int k,int j,int i){return&jf1[k][j][i];}static float*v1at(int k,int j,int i){return&jf2[k][j][i];}
static void fdiv(A2 d){PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)d[j][i]=(i<NX-1&&j<NY-1)?jU[j][i+1]-jU[j][i]+jV[j+1][i]-jV[j][i]:0;}
static double dot(A2 a,A2 b){double s=0;
_Pragma("omp parallel for reduction(+:s)")
  for(int j=0;j<NY;j++){double r=0;for(int i=0;i<NX;i++)r+=a[j][i]*b[j][i];s+=r;}return s;}
/* jR: right side with the sign turned -> jX: the field whose slopes make up for it, nothing at the edge of the map */
static int even(void){memset(jX,0,sizeof jX);memcpy(jP,jR,sizeof jP);double rr=dot(jR,jR),e=rr*1e-6;int n=0;
  for(;n<4000&&rr>e&&rr>0;n++){PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)jQ[j][i]=(i<4||j<4||i>=NX-4||j>=NY-4)?0:4*jP[j][i]-jP[j][i-1]-jP[j][i+1]-jP[j-1][i]-jP[j+1][i];double al_=rr/dot(jP,jQ);
    PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){jX[j][i]+=al_*jP[j][i];jR[j][i]-=al_*jQ[j][i];}double r=dot(jR,jR),be=r/rr;rr=r;PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)jP[j][i]=jR[j][i]+be*jP[j][i];}return n;}
static double left_(A2 want,A2 now){double r0=0;memset(jR,0,sizeof jR);for(int j=4;j<NY-4;j++)for(int i=4;i<NX-4;i++){jR[j][i]=now[j][i]-want[j][i];r0+=jR[j][i]*jR[j][i];}return sqrt(r0/G2);}
/* push of the pressure on the whole column of air, at the edges of the cells: slope of the summed-up pressure, and of the ground */
static float*tat(int k,int j,int i){return&th[j][k][i];}
static A2 jH;static void colpush(float*(*t_)(int,int,int),A2 p,A2 fx,A2 fy){static A2 S;PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float s=0,h=0;FK{float q=.5f*(A[k]+A[k+1]+(B[k]+B[k+1])*p[j][i]),T=q>1?*t_(k,j,i)*powf(q*1e-5f,KAP):0;s+=T*(A[k+1]-A[k]+(B[k+1]-B[k])*p[j][i]);h+=T*(B[k+1]-B[k]);}S[j][i]=s*R/GR;jH[j][i]=h*R/GR;}
  PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){int a=MAX(i-1,0),b=MAX(j-1,0);fx[j][i]=S[j][a]-S[j][i]-.5f*(p[j][i]+p[j][a])*(zs[j][i]-zs[j][a]);fy[j][i]=S[b][i]-S[j][i]-.5f*(p[j][i]+p[b][i])*(zs[j][i]-zs[b][i]);}}
static void fitpress(A2 fx,A2 fy){ /* fx, fy: the push that the two states have, each with its share */ static A2 want,now,gx,gy,p00;memcpy(p00,ps,sizeof ps);
  #define DIV(d,a,b) PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)d[j][i]=(i<NX-1&&j<NY-1)?a[j][i+1]-a[j][i]+b[j+1][i]-b[j][i]:0;
  DIV(want,fx,fy)double a=0,b=0;for(int r=0;r<4;r++){colpush(tat,ps,gx,gy);DIV(now,gx,gy)b=left_(want,now);if(!r)a=b;PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)jR[j][i]=-jR[j][i];even();PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++)ps[j][i]+=jX[j][i]/MAX(jH[j][i],3000.f);}
  double s=0,m=0;float x=0;for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float d=ps[j][i]-p00[j][i];s+=d*d;m+=d;x=MAX(x,fabsf(d));}printf("pressure of the kept state fitted to that around it: %.2f mb, mean %+.2f, at most %.2f; push out of balance %.3g, then %.3g\n",sqrt(s/G2)/100,m/G2/100,x/100,a,b);}
static void fitwinds(A2 want){ /* want: how much air should pile up in every column */ static A2 now;colflux(uat,vat,ps);fdiv(now);double r0=left_(want,now);int n=even();
  double s=0;float m=0;for(int j=1;j<NY;j++)for(int i=1;i<NX;i++){float pu=.5f*(ps[j][i]+ps[j][i-1])-A[0],pv=.5f*(ps[j][i]+ps[j-1][i])-A[0],a=(jX[j][i]-jX[j][i-1])*mu_[j][i]/pu,b=(jX[j][i]-jX[j-1][i])*mv_[j][i]/pv;FK{u[j][k][i]+=a;v[j][k][i]+=b;}s+=a*a+b*b;m=MAX(m,MAX(fabsf(a),fabsf(b)));}
  printf("winds fitted: %.3f m/s, at most %.2f, %d rounds; before, air piled up by mistake: %.2f mb an hour\n",sqrt(s/G2),m,n,r0/DX*36);}
static int keepone(const char*fn){FILE*f=fopen(fn,"rb");if(!f)return 0;static A2 w,aw,p1,d0,d1,fx0,fy0,fx1,fy1;KX int ok=fread(w,sizeof w,1,f)==1; /* first the weight of the kept state: 1 inside, 0 at the edges */
  int fit=!getenv("NOFIT");if(fit){colflux(uat,vat,ps);fdiv(d0);colpush(tat,ps,fx0,fy0);PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float a=w[j][i];if(i>0&&j>0&&i<NX-1&&j<NY-1){for(int y=-1;y<2;y++)for(int x=-1;x<2;x++)if(w[j+y][i+x]<=.005f)a=0;}else a=0;aw[j][i]=a;}}
  for(int q=0;q<6&&ok;q++){ok=fread(o,sizeof(A2),1,f)==1;if(ok&&q==0)memcpy(p1,o,sizeof p1);if(ok)for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){if(q&&q<5&&land[j][i]<=.5f&&ice[j][i]<=.5f)continue;(*keep2[q])[j][i]+=w[j][i]*(o[0][j][i]-(*keep2[q])[j][i]);}}
  if(fit&&ok){jf1=al(sizeof o);jf2=al(sizeof o);}
  for(int q=0;q<8&&ok;q++){ok=fread(o,sizeof o,1,f)==1||q==7;if(fit&&ok&&q<2)memcpy(q?jf2:jf1,o,sizeof o);if(fit&&ok&&q==1){colflux(u1at,v1at,p1);fdiv(d1);}if(fit&&ok&&q==2){memcpy(jf1,o,sizeof o);colpush(u1at,p1,fx1,fy1);}
    if(ok&&X[q])PAR for(int k=0;k<L;k++)for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float*x=&((float(*)[L][NX])X[q])[j][k][i];*x+=w[j][i]*(o[k][j][i]-*x);}}
  if(fit&&ok){PAR for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){int e=MAX(i-1,0),g=MAX(j-1,0);float a=aw[j][i];if(a>0)d0[j][i]+=a*(d1[j][i]-d0[j][i]);if(a>0&&aw[j][e]>0)fx0[j][i]+=.5f*(a+aw[j][e])*(fx1[j][i]-fx0[j][i]);if(a>0&&aw[g][i]>0)fy0[j][i]+=.5f*(a+aw[g][i])*(fy1[j][i]-fy0[j][i]);}if(!getenv("NOFITP"))fitpress(fx0,fy0);fitwinds(d0);}
  if(fit){free(jf1);free(jf2);jf1=jf2=0;}fclose(f);return ok;}
static int keepload(const char*list){char b[2000],*q,*c=0;int ok=0;strncpy(b,list,1999);b[1999]=0;for(q=strtok_r(b,",",&c);q;q=strtok_r(0,",",&c)){ok=keepone(q);if(!ok)break;}return ok;} /* several states: one after the other, each fading into what is there */
/* the state with the corrections of this hour's reports already in it; the run itself takes them in slowly */
static void keepfed(const char*fn,int ns){A3*X[]={u,v,th,qv};float*b=al(4*sizeof(A3)+sizeof(A2)),*p=b;for(int q=0;q<4;q++,p+=(size_t)G2*L)memcpy(p,X[q],sizeof(A3));memcpy(p,ps,sizeof(A2));
  for(int n=0;n<ns;n++)feed();keepsave(fn);p=b;for(int q=0;q<4;q++,p+=(size_t)G2*L)memcpy(X[q],p,sizeof(A3));memcpy(ps,p,sizeof(A2));free(b);}
static void state_at(double t){float w=CLIP((t-gtimes[b0])/(gtimes[b0+1]-gtimes[b0]),0.,1.);PAR for(int j=0;j<NY;j++){FK for(int i=0;i<NX;i++){u[j][k][i]=(1-w)*Bu[0][j][k][i]+w*Bu[1][j][k][i];v[j][k][i]=(1-w)*Bv[0][j][k][i]+w*Bv[1][j][k][i];th[j][k][i]=(1-w)*Bt[0][j][k][i]+w*Bt[1][j][k][i];qv[j][k][i]=(1-w)*Bq[0][j][k][i]+w*Bq[1][j][k][i];}for(int i=0;i<NX;i++)ps[j][i]=(1-w)*Bp[0][j][i]+w*Bp[1][j][i];}}
int main(int ac,char**av){if(ac==2&&!strcmp(av[1],"rad")){radtest();return 0;}if(ac<3)return 1;
#define EV(n,x) if(getenv(n))x=atof(getenv(n));
  EV("ENTR",P_ENT)EV("SHD",P_SHD)EV("ECC",P_ECC)EV("SKIN",P_SKIN)EV("CZIL",P_CZIL)EV("PEAK",P_PEAK)EV("RN",P_RN)EV("SOIL",P_SOIL)EV("SOILN",P_SOILN)EV("SOILV",P_SOILV)EV("RD",P_RD)EV("DORM",P_DORM)EV("PSI",P_PSI)EV("SNC",P_SNC)EV("FADE",P_FADE)EV("FTAU",P_FTAU)EV("QH",P_QH)EV("PSQ",P_PSQ)EV("BIO",P_BIO)EV("SCR",P_SCR)EV("LAG",P_LAG)EV("QST",P_QST)EV("LGT",P_LGT)EV("LWC",P_LWC)EV("TAIL",P_TAIL)EV("LAM",P_LAM)EV("AUT",P_AUT)EV("RS",P_RS)EV("CU",P_CU)EV("LT",P_LT)EV("LP",P_LP)EV("RADW",P_RAD)EV("VIRGA",P_VIR)EV("SLOT",P_SLOT)EV("EVA",P_EVA)EV("EVR",P_EVR)EV("BAL",P_BAL)EV("COL",P_COL)EV("BERR",P_BERR)EV("GEO",P_GEO)EV("LOWT",P_LOWT)EV("HEAT",P_HEAT)EV("WET",P_WET)EV("DEW",P_DEW)EV("WDAY",P_WDAY)EV("DBGT",dbgt)EV("RADTAIL",rtail)EV("COLS",cstr)EV("COLOFF",coff)EV("DUMP0",dmp0)EV("CLW",P_CLW)EV("CLT",P_CLT)EV("CLN",P_CLN)EV("CLH",P_CLH)
  for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){dewm[j][i]=-1;t2x[j][i]=-999;}
  fin=fopen(av[1],"rb");fo=fopen(av[2],getenv("CKGO")?"r+b":"wb");if(!fin||!fo)return 1;float hd[16];rd(hd,16);if((int)hd[0]!=NX||(int)hd[1]!=NY||(int)hd[2]!=L){fprintf(stderr,"grid does not match\n");return 1;}
  NG=hd[3];GNX=hd[4];GNY=hd[5];NT_=hd[6];double hs=hd[7],he=hd[8],utc0=hd[9],doy0=hd[10];dt=hd[11];DX=hd[12];nob=hd[13];nbo=hd[14];float feedh=hd[15];nsub=2*(int)ceil(dt/(DX/9656*15)/2-1e-3);nsub=MAX(nsub,4);n0sub=MAX((int)ceil(nsub/3.-1e-3),2);float cf[4];rd(cf,4);C0=cf[0];C1=cf[1];C2=cf[2];C3=cf[3];rd(A,L+1);rd(B,L+1);gsh=al((NG+1)*4);rd(gsh,NG+1);rd(gtimes,NT_);Gz=al((size_t)GNX*GNY*4);rd(Gz,GNX*GNY);
  float*F2[]={mm[0],fc[0],zs[0],land[0],z0m[0],veg[0],sd[0],sa[0],lat[0],lon[0],sst[0],ice[0],swe[0],tdeep[0],Tg1[0],wet[0],gj[0],gi[0]};for(int q=0;q<18;q++)rd(F2[q],G2);
  ob=al((nob+1)*sizeof(Ob));rd(ob,nob*10);bo=al((nbo+1)*sizeof(Bal));rd(bo,nbo*68);gpos=ftell(fin);
  if(getenv("RADAR")){FILE*q=fopen(getenv("RADAR"),"rb");float n=0;if(q){if(fread(&n,4,1,q)==1&&n<0&&n>-60){int k=-n;slot_=malloc(12*k);rad_=al((size_t)5*k*G2*4);if(slot_&&fread(slot_,12,k,q)==k&&fread(rad_,4,(size_t)5*k*G2,q)==(size_t)5*k*G2)nrad=nslot=k;}else if(n>0&&n<13){rad_=al((size_t)n*G2*4);if(fread(rad_,4,(size_t)n*G2,q)==(size_t)n*G2)nrad=n;}fclose(q);}printf("radar hours %d\n",nrad);}
  if(getenv("CLD")){FILE*q=fopen(getenv("CLD"),"rb");float n=0;if(q){if(fread(&n,4,1,q)==1&&n>0&&n<40){int k=n;clh=malloc(4*k);clc=al((size_t)k*G2*4);clp=al((size_t)k*G2*4);clt=al((size_t)k*G2*4);cle=al((size_t)k*G2*4);if(fread(clh,4,k,q)==k&&fread(clc,4,(size_t)k*G2,q)==(size_t)k*G2&&fread(clp,4,(size_t)k*G2,q)==(size_t)k*G2&&fread(clt,4,(size_t)k*G2,q)==(size_t)k*G2&&fread(cle,4,(size_t)k*G2,q)==(size_t)k*G2)ncl=k;}fclose(q);}printf("hours with cloud of the satellites %d\n",ncl);}
  if(getenv("CURU")){FILE*q=fopen(getenv("CURU"),"rb");if(q){cx=al(G2*4);cy=al(G2*4);cur=fread(cx,4,G2,q)==G2&&fread(cy,4,G2,q)==G2;fclose(q);}printf("currents %d\n",cur);}
  float smh=99;if(getenv("SMOKE")){FILE*q=fopen(getenv("SMOKE"),"rb");if(q){src_=al(G2*4);frp=al(G2*4);if(fread(&smh,4,1,q)==1&&fread(src_,4,G2,q)==G2&&fread(frp,4,G2,q)==G2){smo=1;if(smh<90){AL(smi);if(fread(smi,4,(size_t)G2*L,q)!=(size_t)G2*L)smh=99;}}fclose(q);}printf("smoke %d, old smoke from hour %.0f\n",smo,smh);}
  if(smo&&getenv("SMB")){FILE*q=fopen(getenv("SMB"),"rb");float n=0;if(q){if(fread(&n,4,1,q)==1&&n>0&&n<40&&fread(smbt,4,n,q)==(size_t)n){size_t m=(size_t)n*(L/2)*(NY/8)*(NX/8);smb=al(m*4);if(fread(smb,4,m,q)==m)nsmb=n;}fclose(q);}printf("smoke at the edge: %d maps\n",nsmb);}
  if(getenv("STORM"))sto_=fopen(getenv("STORM"),"wb");if(getenv("ZS"))P_ZS=atof(getenv("ZS"));if(getenv("ZM"))P_ZM=atof(getenv("ZM"));if(getenv("NH"))nh=atoi(getenv("NH"));if(nh){AL(w);AL(w0);AL(sw);AL(qn);AL(qn0);AL(zo);AL(zb);AL(mc_);wsf=al(G2*4);nhcap=1;gra=getenv("NOHAIL")?0:1;if(gra){AL(qg);AL(n0f);hail=al(G2*4);}}EV("N0G",N0G)EV("RHG",RHG)EV("GV",P_GV)EV("N0Q",P_N0Q)EV("N0X",P_N0X)EV("RHL",RHL)if(getenv("CAPR"))nhcap=atof(getenv("CAPR"));
  AL(u);AL(v);AL(th);for(int q=0;q<4+smo;q++)AL(Q[q]);AL(u0);AL(v0);AL(t0);AL(su);AL(sv);AL(st);AL(M);AL(Dv);AL(Ph);PTOP=powf(A[0]*1e-5f,KAP);AL(mf);AL(Fx);AL(Fy);AL(Fz);AL(tu);AL(tv);AL(hr);AL(W1);AL(W2);AL(d1);AL(d2);for(int q=0;q<2;q++){AL(Bu[q]);AL(Bv[q]);AL(Bt[q]);AL(Bq[q]);}AL(Iu);AL(Iv);AL(It);AL(Iq);
  for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){int a=MAX(i-1,0),b=MAX(j-1,0);mu_[j][i]=.5f*(mm[j][i]+mm[j][a]);mv_[j][i]=.5f*(mm[j][i]+mm[b][i]);mx_[j][i]=(mm[j][MIN(i+1,NX-1)]-mm[j][a])/(2*DX);my_[j][i]=(mm[MIN(j+1,NY-1)][i]-mm[b][i])/(2*DX);lat[j][i]*=M_PI/180;
      int e=MIN(MIN(i,NX-1-i),MIN(j,NY-1-j));W[j][i]=e<3?1:e<14?.4f*expf(-(e-3)/2.2f)*dt/120:0;}
  if(getenv("NEST"))nestopen(getenv("NEST"));if(getenv("STOEV"))stev=atof(getenv("STOEV"));if(getenv("LLV"))llv=1;FILE*psv[2]={0,0};double ps0[2],ps1[2],psd[2];for(int q=0;q<2;q++){char b[600]="",*e=getenv(q?"PSAVE2":"PSAVE");if(e&&sscanf(e,"%lf,%lf,%lf,%599s",ps0+q,ps1+q,psd+q,b)==4)psv[q]=fopen(b,"wb");}
  if(getenv("SOILW")){FILE*q=fopen(getenv("SOILW"),"rb");if(q){soilw=al(G2*4);if(fread(soilw,4,G2,q)!=G2)soilw=0;fclose(q);}}
  if(getenv("LIT")){FILE*q=fopen(getenv("LIT"),"rb");float h[3];if(q&&fread(h,4,3,q)==3&&h[0]>0&&h[0]<200){nlit=h[0];lit0=h[1];litd=h[2];lit=al((size_t)nlit*G2*4);if(fread(lit,4,(size_t)nlit*G2,q)!=(size_t)nlit*G2)nlit=0;}if(q)fclose(q);printf("lightning: %d maps from hour %.2f\n",nlit,lit0);}
  tnow=hs;bounds(hs);state_at(hs);
  if(getenv("LAB")){lab=1;float R0=10000,am=atof(getenv("LAB"));for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float z=0;for(int k=L-1;k>=0;k--){float P=ps[j][i],a=A[k]+B[k]*P,b=A[k+1]+B[k+1]*P,p=.5f*(a+b),h=R*th[j][k][i]*powf(p*1e-5f,KAP)*(1+.608f*qv[j][k][i])/p*(b-a)/GR;z+=.5f*h;float dx=(i-NX/2)*DX/R0,dy=(j-NY/2)*DX/R0,dz=(z-1400)/1400,r=sqrtf(dx*dx+dy*dy+dz*dz);if(r<1){float c=cosf(1.5708f*r);th[j][k][i]+=am*c*c;}z+=.5f*h;}}}
  FI for(int j=0;j<NY;j++){float P=ps[j][i],t=th[j][L-1][i]*powf(P*1e-5f,KAP);T2[j][i]=t;Q2[j][i]=qv[j][L-1][i];Ts[j][i]=land[j][i]>.5f||ice[j][i]>.5f?t:sst[j][i];if(land[j][i]>.5f&&swe[j][i]<=3)Tg1[j][i]+=.55f*(t-Tg1[j][i]);Tg2[j][i]=.65f*Tg1[j][i]+.35f*tdeep[j][i];Tg3[j][i]=.25f*Tg1[j][i]+.75f*tdeep[j][i];if(ice[j][i]>.5f&&land[j][i]<=.5f)Tg1[j][i]=MIN(.5f*(t+271.4f),271.4f);if(swe[j][i]>8){Tg1[j][i]=MIN(Tg1[j][i],273.2f);Ts[j][i]=MIN(Ts[j][i],273.15f);}U10[j][i]=.7f*u[j][L-1][i];V10[j][i]=.7f*v[j][L-1][i];pblh[j][i]=300;}
  if(nst)neststart();
  double inh=getenv("INITH")?atof(getenv("INITH")):hs;int own=getenv("INIT")!=0&&inh<=hs+.01; /* INIT: a kept state, put in at hour INITH */
   /* SAVE: hour=file,hour=file */
  if(getenv("FILL")){ /* no run: only the columns of the global maps on this grid */for(int h=(int)hs;h<=(int)he;h++)if(((h+coff)%3+3)%3==0){bounds(h);state_at(h);FI for(int j=0;j<NY;j++){float P=ps[j][i];T2[j][i]=th[j][L-1][i]*powf(P*1e-5f,KAP);Q2[j][i]=qv[j][L-1][i];U10[j][i]=.7f*u[j][L-1][i];V10[j][i]=.7f*v[j][L-1][i];}columns(av[3]);}printf("OK\n");return 0;}
  int n1=(int)((he-hs)*3600/dt+.5),per=(int)(3600/dt+.5),nf=(int)(feedh*3600/dt+.5),left=0;
  const char*ck_=getenv("CKPT");int n0_=0;if(ck_&&getenv("CKGO")){FILE*f=fopen(ck_,"rb");Ck h;if(!f||fread(&h,sizeof h,1,f)!=1||h.magic!=20270101||h.nx!=NX||h.ny!=NY||fabs(h.t0-hs)>1e-6||!ckall(f,1,P_FADE>0)){fprintf(stderr,"the kept state could not be read\n");return 7;}fclose(f);
    n0_=h.n;left=h.left;cmx=h.cmx;ncalm=h.ncalm;ntame=h.ntame;b0=-1;fflush(fo);if(ftruncate(fileno(fo),h.fo)||fseek(fo,h.fo,SEEK_SET))return 7;if(ac>3&&h.all>=0&&truncate(av[3],h.all))return 7;if(getenv("SMC")&&h.smo>=0&&truncate(getenv("SMC"),h.smo))return 7;if(smh<90&&smh<=hs+n0_*dt/3600)smh=99;printf("goes on from hour %+.0f\n",hs+n0_*dt/3600);fflush(stdout);}
  for(int n=n0_;n<=n1;n++){tnow=hs+n*dt/3600;if(n%per==0){prog(tnow,he);if(ck_&&n>n0_&&n<n1&&(tnow>.5||hs>0)&&!left){Ck h={20270101,n,left,NX,NY,ftell(fo),ac>3?fsz(av[3]):-1,ncalm,ntame,fsz(getenv("SMC")),cmx,hs};cksave(ck_,h);}}hourUTC=fmod(utc0+tnow+2400,24);doy=doy0+tnow/24;bounds(tnow);if(nrad)radtime();
    if(n%per==0&&smo){int h=(int)floor(tnow+.5);if(smh<90&&(h==(int)smh||(n==0&&smh<=h))){memcpy(sk,smi,sizeof(A3));smh=99;}if(ac>3&&(h==0||h==6)&&getenv("SMOUT")){FILE*q=fopen(getenv("SMOUT"),h?"ab":"wb");static float o[L/2][NY/2][NX/2];memset(o,0,sizeof o);for(int k=0;k<L;k++)for(int y=0;y<NY;y++)for(int x=0;x<NX;x++)o[k/2][y/2][x/2]+=.125f*sk[y][k][x];if(q){fwrite(o,sizeof o,1,q);fclose(q);}}}
    if(n%per==0&&getenv("INIT")&&fabs(tnow-inh)<.01)printf("kept state at %+.0f h: %s\n",tnow,keepload(getenv("INIT"))?"read":"NOT READ");
    if(n%per==0&&getenv("SAVE")){char b[1500],*q;strncpy(b,getenv("SAVE"),1499);b[1499]=0;for(q=strtok(b,",");q;q=strtok(0,",")){char*e=strchr(q,'=');if(e&&fabs(tnow-atof(q))<.01)keepsave(e+1);}}
    if(n%per==0){int h=(int)floor(tnow+.5);if(bad(tnow))return 3;if(n>1||n==0){if(h<=0&&(nob||nbo)&&n>=per*(hs<0)){int any=0;for(int q=0;q<nob;q++)any|=fabsf(ob[q].h-h)<.01f;if(any){assim(h,nf);incstat();left=nf;}}}if(!(own&&n==0))if(getenv("SAVEFED")){char b[1500],*q;strncpy(b,getenv("SAVEFED"),1499);b[1499]=0;for(q=strtok(b,",");q;q=strtok(0,",")){char*e=strchr(q,'=');if(e&&atoi(q)==h)keepfed(e+1,left);}}if(h==0&&dmp0==0){if(sx)memset(sx,0,9*sizeof(A2));if(gra)memset(hail,0,G2*4);memset(rain,0,sizeof rain);memset(snow,0,sizeof snow);}
      if(h>=dmp0){if(n==0){PAR for(int j=3;j<NY-3;j++)radrow(j,.25);}dump(tnow);if(ac>3){if(he==0){if(h==0)whole(av[3]);}else if(((h+coff)%3+3)%3==0)columns(av[3]);}}
      float r=0,p=0;for(int j=20;j<NY-20;j++)for(int i=20;i<NX-20;i++){r+=rain[j][i];p+=ps[j][i];}r/=(NX-40)*(NY-40);p/=(NX-40)*(NY-40);if(h%6==0||h==1){printf("%+d h: fastest rise %.2f layers a step, %ld columns calmed, %ld cells tamed\n",h,cmx,ncalm,ntame);cmx=ncalm=0;ntame=0;printf("%+d h: mean pressure %.1f mb, rain %.2f mm; cpu s: slow %.1f fast %.1f tracers %.1f radiation %.1f physics %.1f all %.1f\n",h,p/100,r,tm_[0],tm_[1],tm_[2],tm_[3],tm_[4],cpu());fflush(stdout);}}
    if(lab&&n%(int)(300/dt)==0){float hi=0,lo=0,q=0,rm=0;double cov=0;int J=0,I=0,K=0;for(int j=6;j<NY-6;j++)for(int i=6;i<NX-6;i++){rm=MAX(rm,rain[j][i]);cov+=rain[j][i];for(int k=1;k<L;k++){float P=ps[j][i],p=A[k]+B[k]*P,wv=nh?w[j][k][i]:-Fz[j][k][i]/dt*R*.5f*(th[j][k][i]+th[j][k-1][i])*powf(p*1e-5f,KAP)/p/GR;if(wv>hi){hi=wv;J=j;I=i;K=k;}lo=MIN(lo,wv);if(nh)q=MAX(q,fabsf(qn[j][k][i]));}}
      printf("%3.0f min up %.1f (row %d col %d layer %d) down %.1f m/s, extra pressure %.1f mb, rain at most %.1f mm, all %.3f km3 calmed %ld\n",n*dt/60,hi,J,I,K,lo,q/100,rm,cov*DX*DX*1e-12,ncalm);fflush(stdout);if(getenv("LABW")&&n==(int)(atof(getenv("LABT"))*60/dt)){FILE*f=fopen(getenv("LABW"),"wb");FK{for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float P=ps[j][i],p=A[k]+B[k]*P;W2[j][k][i]=nh?w[j][k][i]:k?-Fz[j][k][i]/dt*R*.5f*(th[j][k][i]+th[j][k-1][i])*powf(p*1e-5f,KAP)/p/GR:0;}}fwrite(W2,sizeof(A3),1,f);fwrite(qr,sizeof(A3),1,f);fwrite(th,sizeof(A3),1,f);fwrite(rain,sizeof(A2),1,f);fclose(f);}}
    if(sto_&&n%MAX((int)(60/dt+.5),1)==0)storms(n);
    for(int q=0;q<2;q++)if(psv[q]&&tnow>ps0[q]-1e-3&&tnow<ps1[q]+1e-3&&n%MAX((int)(psd[q]*3600/dt+.5),1)==0)parentsave(psv[q],tnow<ps0[q]+1e-3);
    if(nlit&&n%MAX((int)(60/dt+.5),1)==0)light();if(nlit&&n%per==0&&nlt){printf("storms started by lightning: %ld columns\n",nlt);nlt=0;}
    if(n==n1||(getenv("NMAX")&&n==atoi(getenv("NMAX")))){printf("cpu s: slow %.1f fast %.1f tracers %.1f radiation %.1f physics %.1f all %.1f\n",tm_[0],tm_[1],tm_[2],tm_[3],tm_[4],cpu());break;}step(n);if(own&&n==2&&hs<=0){ /* a kept state: the reports of its hour are compared after three steps, once temperature and wind at the height of the stations are worked out again; before that they stand for the air 60 feet up */ int h=(int)floor(hs+.5),any=0;for(int q=0;q<nob;q++)any|=fabsf(ob[q].h-h)<.01f;if(any){assim(h,nf);incstat();left=nf;}if(getenv("SAVEFED")){char b[1500],*q;strncpy(b,getenv("SAVEFED"),1499);b[1499]=0;for(q=strtok(b,",");q;q=strtok(0,",")){char*e=strchr(q,'=');if(e&&atoi(q)==h)keepfed(e+1,left);}}}if(left){feed();left--;}else if(P_FADE>0&&tnow>.4&&tnow<5*P_FTAU&&nob)feedon(P_FADE*expf(-(tnow-feedh)/P_FTAU));relax(tnow+dt/3600);if(n%20==0&&bad(tnow))return 3;}
  printf("OK\n");return 0;}
