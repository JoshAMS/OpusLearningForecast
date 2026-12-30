/* Reads NOAA "prepbufr" files: BUFR with byte-counted subsets and tables carried in the file itself. winds.py turns the tables into a flat program;
   this walks the bits. gcc -O3 -shared -fPIC wnd.c -o wnd.so */
#include <string.h>
#include <math.h>
#include <stdlib.h>
typedef unsigned char u8;typedef unsigned long long u64;typedef long long i64;
enum{NS=26,HDR=8}; /* slots kept for each record; the first HDR belong to the whole report */
typedef struct{int op,w,slot,len;double ref,sc;}Op; /* op 0 element, 1 counted repeat (w bits of count), 2 fixed repeat (w times), 3 text element; len: length of the repeated part; slot 1 on a repeat: one record per turn */
typedef struct{const u8*b;i64 p,e;float*out;long n,cap;float r[NS];unsigned seen;int emitted;}St;
static inline u64 bits(St*s,int w){i64 p=s->p;s->p+=w;if(s->p>s->e)return 0;const u8*q=s->b+(p>>3);int o=p&7;u64 v=0;int k,nb=(o+w+7)>>3;if(nb>8){u64 a=0;for(k=0;k<w;k++){i64 x=p+k;a=a<<1|((s->b[x>>3]>>(7-(x&7)))&1);}return a;}for(k=0;k<nb;k++)v=v<<8|q[k];v>>=nb*8-o-w;return w>=64?v:v&((1ull<<w)-1);}
static void emit(St*s,int typ){if(s->n<s->cap&&(!isnan(s->r[HDR]))){float*o=s->out+s->n*(NS+1);memcpy(o,s->r,sizeof(s->r));o[NS]=typ;s->n++;}s->emitted++;for(int k=HDR;k<NS;k++)s->r[k]=NAN;s->seen&=(1u<<HDR)-1;}
/* only the first value of each name counts: in prepbufr the first of a pile is the newest, in the satellite files the final wind comes before its parts */
static void walk(St*s,const Op*P,int a,int z,int typ){
  for(int i=a;i<z&&s->p<=s->e;i++){const Op*q=P+i;
    if(q->op==0){if(q->slot<0){s->p+=q->w;continue;}u64 v=bits(s,q->w);if(!(s->seen>>q->slot&1)){s->seen|=1u<<q->slot;if(v!=(1ull<<q->w)-1)s->r[q->slot]=(v+q->ref)*q->sc;}}
    else if(q->op==3){s->p+=q->w;}
    else{int n=q->op==1?(int)bits(s,q->w):q->w;for(int k=0;k<n&&s->p<=s->e;k++){walk(s,P,i+1,i+1+q->len,typ);if(q->slot==1)emit(s,typ);}i+=q->len;}}}
/* compressed messages: each element once for all ns reports (lowest value, width of the differences, differences) */
static void walkc(St*s,const Op*P,int a,int z,int ns,float*R){
  for(int i=a;i<z&&s->p<=s->e;i++){const Op*q=P+i;
    if(q->op==0||q->op==3){i64 p0=s->p;s->p+=q->w;int w=bits(s,6);i64 p1=s->p;if(q->op==3)w*=8;
      if(q->op==0&&q->slot>=0&&!(s->seen>>q->slot&1)){s->seen|=1u<<q->slot;s->p=p0;u64 v0=bits(s,q->w);s->p=p1;int m0=v0==(1ull<<q->w)-1;for(int k=0;k<ns;k++){u64 d=w?bits(s,w):0;R[k*NS+q->slot]=m0||(w&&d==(1ull<<w)-1)?NAN:(v0+d+q->ref)*q->sc;}}
      s->p=p1+(i64)w*ns;}
    else{int n=q->w;if(q->op==1){n=bits(s,q->w);int w=bits(s,6);s->p+=(i64)w*ns;}for(int k=0;k<n&&s->p<=s->e;k++)walkc(s,P,i+1,i+1+q->len,ns,R);i+=q->len;}}}
/* start[t], stop[t]: the program for message type t (stop 0: skip). Returns the number of records of NS+1 floats. */
long decode(const u8*b,i64 L,const Op*P,const int*start,const int*stop,float*out,long cap){
  St s={0};float*R=malloc(65536*NS*4); /* own memory: several files are read at once */s.out=out;s.cap=cap;i64 i=0;
  while(i+8<L){if(memcmp(b+i,"BUFR",4)){i++;continue;}
    i64 n=b[i+4]<<16|b[i+5]<<8|b[i+6];if(n<30||i+n>L)break;if(memcmp(b+i+n-4,"7777",4)){i+=4;continue;}/* a damaged message */const u8*m=b+i;int t=m[16]==5?m[17]:m[16];/* satellite wind files: all of type 5, told apart by the subtype */i64 p=8+(m[8]<<16|m[9]<<8|m[10]);if(m[15]&128)p+=m[p]<<16|m[p+1]<<8|m[p+2];
    int ns=m[p+4]<<8|m[p+5],l3=m[p]<<16|m[p+1]<<8|m[p+2];p+=l3+4;
    int cp=m[p-l3-4+6]&64;
    if(stop[t]>0&&cp){s.b=m;s.p=p*8;s.e=n*8;s.seen=0;for(int k=0;k<ns*NS;k++)R[k]=NAN;walkc(&s,P,start[t],stop[t],ns,R);for(int k=0;k<ns;k++){memcpy(s.r,R+k*NS,sizeof(s.r));emit(&s,t);}}
    if(stop[t]>0&&!cp)for(int k=0;k<ns&&p+2<n;k++){int c=m[p]<<8|m[p+1];if(c<3||p+c>n)break;
        s.b=m;s.p=p*8+16;s.e=(p+c)*8;s.emitted=0;s.seen=0;for(int j=0;j<NS;j++)s.r[j]=NAN;walk(&s,P,start[t],stop[t],t);if(!s.emitted)emit(&s,t);p+=c;}
    i+=n;}
  free(R);return s.n;}
