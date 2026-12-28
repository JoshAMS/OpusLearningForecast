"""Day 5 of the world run (16 miles) goes to the machine that makes the two weeks, so that days 1 to 14 are one forecast. The way there is a small branch "hand" on GitHub that holds this one file.
give(): the world machine, as soon as its five days are worked out. take(): the two-week machine; None as long as nothing for the same start is there."""
import json,os,base64,time,numpy as np
BR_='hand';NAME='day5.json';e=lambda b:base64.b64encode(b).decode()
def pack(oc,N,s):
    s=oc.keep({k:s[k].astype(float) for k in('u','v','T','q','lnps','ts','t2')});q={k:s[k] for k in('u','v','T','lnps','ts','t2')};q['lq']=np.log(np.maximum(s['q'],1e-7));return e(oc.squeeze(q,{'u':.1,'v':.1,'T':.05,'lnps':2e-5,'ts':.05,'t2':.05,'lq':.02})),e(oc.squeeze({k:np.array(N[k]) for k in'TRP'},{'T':.1,'R':.05,'P':.1}))
def give(oc,NS,TH,B0,made,path,log=print):
    t=time.time();N,s=NS;a,b=pack(oc,N,s);json.dump({'T':int(TH),'b0':int(B0),'h':108,'made':made,'hours':[int(x) for x in N['h']],'state':a,'near':b},open(path,'w'))
    import github;github.put(NAME,path,BR_);log('day 5 handed to the two weeks: %d KB, %.0f s'%(os.path.getsize(path)//1024,time.time()-t))
def take(b0,made,D,path): # -> True when the files of long.py are replaced by those of the world run of the same hour
    import github,oc
    github.one(NAME,path,BR_);o=json.load(open(path));sec=lambda s:time.mktime(time.strptime(s,'%Y-%m-%dT%H:%M:%SZ'))
    if o['b0']!=int(b0) or abs(sec(o['made'])-sec(made))>1800:return False
    q=oc.unsqueeze(base64.b64decode(o['state']));q['q']=np.exp(q.pop('lq'));N=oc.unsqueeze(base64.b64decode(o['near']));np.savez(D+'near_w.npz',b0=o['b0'],made=made,h=np.array(o['hours']),**{k:v.astype(np.float32) for k,v in N.items()});np.savez(D+'day5_w.npz',b0=o['b0'],h=o['h'],**{k:v.astype(np.float32) for k,v in q.items()});return True
