/* reads chosen values out of NOAA's observation files (BUFR with its own tables): a stream of (what, value) */
#include <math.h>
#include <string.h>
typedef struct{int op,w,slot,len;double ref,sc;}Op;typedef unsigned char u8;
static __thread long END; /* bits in the file: nothing is read past it */
static long rb(const u8*b,long*p,int w){long v=0;if(*p<0||*p+w>END){*p=END+1;return 0;}for(int i=0;i<w;){long q=*p+i;int k=8-(q&7);if(k>w-i)k=w-i;v=(v<<k)|((b[q>>3]>>(8-(q&7)-k))&((1<<k)-1));i+=k;}*p+=w;return v;}
typedef struct{const u8*b;long p,end;double*o;long n,cap;}S;
static int run(S*s,const Op*P,int n){for(int i=0;i<n;i++){const Op*q=P+i;if(s->p>s->end)return 1;if(q->op==0){long v=q->w<=32?rb(s->b,&s->p,q->w):0;if(q->slot>=0&&s->n<s->cap){int miss=v==((1L<<q->w)-1);s->o[2*s->n]=q->slot;s->o[2*s->n+1]=miss?1e30:(v+q->ref)*q->sc;s->n++;}}
    else if(q->op==3)s->p+=q->w;else{long c=q->op==1?rb(s->b,&s->p,q->w):q->w;for(long k=0;k<c;k++)if(run(s,P+i+1,q->len))return 1;i+=q->len;}}return 0;}
/* packed messages: every element once, with the differences of all subsets behind it */
static int cr(S*s,const Op*P,int n,int ns){for(int i=0;i<n;i++){const Op*q=P+i;if(s->p>s->end)return 1;if(q->op==0||q->op==3){if(q->op==3||q->w>32){s->p+=q->w;long nb=rb(s->b,&s->p,6);s->p+=nb*(q->op==3?8:1)*ns;continue;}long v0=rb(s->b,&s->p,q->w),nb=rb(s->b,&s->p,6);long ms=(1L<<q->w)-1;for(int k=0;k<ns;k++){long d=nb?rb(s->b,&s->p,nb):0,v=v0+d;int miss=(v0==ms)||(nb&&d==(1L<<nb)-1);if(q->slot>=0&&s->n<s->cap){s->o[2*s->n]=q->slot+100*k;s->o[2*s->n+1]=miss?1e30:(v+q->ref)*q->sc;s->n++;}}}
    else{long c=q->w;if(q->op==1){c=rb(s->b,&s->p,q->w);rb(s->b,&s->p,6);}for(long k=0;k<c;k++)if(cr(s,P+i+1,q->len,ns))return 1;i+=q->len;}}return 0;}
long ev(const u8*b,long n,const Op*P,const int*st,const int*en,double*o,long cap){S s={b,0,0,o,0,cap};long i=0;END=n*8;
  while(i+16<n){if(memcmp(b+i,"BUFR",4)){i++;continue;}long ln=(b[i+4]<<16)|(b[i+5]<<8)|b[i+6],p=i+8;if(ln<40||i+ln>n||memcmp(b+i+ln-4,"7777",4)){i+=4;continue;} /* cut off, or glued to a piece from elsewhere in the file: skip it */int l1=(b[p]<<16)|(b[p+1]<<8)|b[p+2],e4=b[i+7]==4,ty=b[p+(e4?10:8)],f=b[p+(e4?9:7)]&128,s2=b[p+(e4?12:9)];
    if(ty==11||ln<20){i+=ln>8?ln:4;continue;}p+=l1;if(p+8>i+ln){i+=ln;continue;}if(f)p+=(b[p]<<16)|(b[p+1]<<8)|b[p+2];if(p+8>i+ln){i+=ln;continue;}int ns=(b[p+4]<<8)|b[p+5],pk=b[p+6]&64;p+=(b[p]<<16)|(b[p+1]<<8)|b[p+2];if(p+4>i+ln){i+=ln;continue;}long e=p+((b[p]<<16)|(b[p+1]<<8)|b[p+2]);if(e>i+ln)e=i+ln;
    if(pk&&en[s2]>st[s2]){s.p=(p+4)*8;s.end=e*8;if(s.n<cap){o[2*s.n]=-2;o[2*s.n+1]=ns;s.n++;}cr(&s,P+st[s2],en[s2]-st[s2],ns);}else if(en[s2]>st[s2]){long q=(p+4)*8;for(int k=0;k<ns;k++){s.p=q;long l=rb(b,&s.p,16)*8;if(l<=0||q+l>e*8)break;s.end=q+l;if(s.n<cap){o[2*s.n]=-1;o[2*s.n+1]=s2;s.n++;}run(&s,P+st[s2],en[s2]-st[s2]);q+=l;if(q>=e*8)break;}}
    i+=ln;}return s.n;}
