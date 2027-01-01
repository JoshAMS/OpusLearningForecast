"""What the US and the two-week machine hand over to the next world run, so that their forecasts are checked and learned from: out/us_mem.json, out/long_mem.json. python3 parts.py us|long"""
import json,os,sys,numpy as np,score
from score import W,Points,picture,hr
old=lambda f:json.load(open(W+f)) if os.path.exists(W+f) else []
if sys.argv[1]=='us':
    P=Points();D=json.load(open(W+'out/us.json'));a=hr(D['an']);r=int(hr(D['run']));b=D['box'];IN=(P.la>b[1]+1.5)&(P.la<b[3]-1.5)&(P.lo>b[0]+1.5)&(P.lo<b[2]-1.5)&(P.reg<2);z=P.at(picture(D['elev'])/255*4000,b);q={};lt=lambda x:x*108/255-60;lp=lambda x:x*130/255+935
    for h in score.LEAD:
        k=int(r+h-a)
        if 0<k<len(D['T']) and D['T'][k] and k%3==0 and D['P'][k]:q[r+h]=P.pack(np.where(IN,P.at(lt(picture(D['T'][k])),b)+(z-P.el)*.0062,np.nan),np.where(IN,P.at(lp(picture(D['P'][k])),b),np.nan))
    L=[f for f in old('us_mem.json') if f['r']!=r]+[{'m':'us','r':r,'f':{int(v):x for v,x in q.items()}}];dd=[f.pop('d2',None) for f in L];dd=[x for x in dd if x];[f.pop('s',None) for f in L];L[-1].update({'d2':json.load(open(W+'out/d2.json'))} if os.path.exists(W+'out/d2.json') else {'d2':dd[-1]} if dd else {});L[-1].update({'s':json.load(open(W+'out/smoke.json'))} if os.path.exists(W+'out/smoke.json') else {});json.dump(L[-6:],open(W+'out/us_mem.json','w'));print('OK US forecast kept for the checks:',sorted(q),len(L))
else:
    p=json.load(open(W+'out/state.json'))['long']['pend'];m=json.load(open(W+'out/longmeta.json'))['made'][:16].translate(str.maketrans('','','-:T'));L=[f for f in old('long_mem.json') if f['id']!=m]+[f for f in p if f['id']==m];json.dump(L[-4:],open(W+'out/long_mem.json','w'));print('OK two weeks kept for the checks:',[f['id'] for f in L])
