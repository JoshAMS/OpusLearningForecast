"""One part of a run: PART=world|us|long|alaska python3 all.py. Each part has a machine of its own and starts from the same reports.
world: reports, the start, seven days at 16 miles, the check of earlier runs, the search for causes. us: the forecast of the US for five days, the hurricane boxes, and the two weeks (long: these alone, on a machine of their own, as it was until 30 Dec 2026). alaska: the 6-mile model of Alaska, 45 minutes before the others."""
import subprocess,sys,os,json,time,datetime as dt
PART=os.environ.setdefault('PART','world');os.environ.setdefault('PYTHONUNBUFFERED','1');W=os.path.dirname(os.path.abspath(__file__))+'/';t=time.time();P=lambda f,*a:[sys.executable,'-W','ignore',W+f,*a];print('part:',PART,flush=True)
try: # was this run already under way in this folder when the machine was restarted? Then it goes on as the same run: same hour, same reports, the big run from its last kept state
    import re;A_=W+'alive.json';o=json.load(open(A_)) if os.path.exists(A_) else None
    if o and o['part']==PART and time.time()-o['t']<3.3*3600 and o['n']<2:t=o['t'];o['n']+=1;os.environ.update(GOON_AFTER='1',NOWLIVE=o['now']);print('NOTE started again after a restart of the machine: goes on as the run of',o['now'],flush=True)
    else:o={'part':PART,'t':t,'n':0,'now':os.environ.get('NOWLIVE') or dt.datetime.fromtimestamp(t,dt.timezone.utc).strftime('%Y%m%d%H%M')}
    json.dump(o,open(A_,'w'))
except Exception as e:print('NOTE restart',repr(e)[:160],flush=True)
try: # room for the big run: the machine has 8 GB, and the run needs most of it
    if 'Swap:              0' in subprocess.run(['free','-m'],capture_output=True,text=True).stdout:print(subprocess.run('fallocate -l 3G /swapf && chmod 600 /swapf && mkswap /swapf >/dev/null && swapon /swapf && echo OK swap',shell=True,capture_output=True,text=True).stdout.strip())
except Exception as e:print('NOTE swap',repr(e)[:100])
m=subprocess.Popen(P('models.py'),stdout=open(W+'models.log','w'),stderr=subprocess.STDOUT) if PART=='world' else None
try:q=subprocess.run(P('season.py'),capture_output=True,text=True,timeout=600);print(q.stdout[-900:],q.stderr[-400:] if q.returncode else '',flush=True) # today's sea, ice and snow, before anything reads the grid
except Exception as e:print('NOTE season.py',repr(e)[-200:],flush=True)
try: # the ground now: snow, soil water and soil warmth, plants
    for b in range(5,41,6):
        g=dt.datetime.utcnow()-dt.timedelta(hours=b);g=g.replace(hour=g.hour//6*6,minute=0);q=subprocess.run(P('land.py',g.strftime('%Y%m%d%H'),W+'ground.npz'),capture_output=True,text=True,timeout=300)
        if q.returncode==0:print('OK ground of',g.strftime('%d %Hz'),flush=True);break
except Exception as e:print('NOTE land.py',repr(e)[-200:],flush=True)
room=__import__('shutil').disk_usage(W).free/1e9;print('free disk %.0f GB'%room,'NOTE too little for the 16-mile grid, 32 miles this time' if room<10 and PART=='world' else '',flush=True)
WHYNOT='';DONE_=False;HELP=lambda:'| nothing went wrong: the run of this hour is already done' if DONE_ else '| ask the user for help: three tries failed, the last because of: '+WHYNOT
CO={'NOWHY':'1','COARSE':'1'};TRY=[({'COARSE':'1'} if room<10 else {},''),(CO,'32 miles, usual settings'),({**CO,'SAFE':'1'},'32 miles, usual settings, without satellite soundings')]
try:p_=[l.split(':')[2].strip() for l in open('/proc/self/cgroup') if ':memory:' in l][0];x_=int(open('/sys/fs/cgroup/memory'+p_+'/memory.limit_in_bytes').read())/1e9;print('memory this run may use: %.1f GB'%x_,'NOTE that is little for the 16-mile grid' if x_<6.2 and PART=='world' else '',flush=True)
except Exception as e:pass
k=-1
while TRY: # a run that fails is tried again on the 32-mile grid with the usual settings, then also without the satellite soundings
    k+=1;env_,how=TRY.pop(0)
    if k:print('REPAIR try %d:'%(k+1),how,flush=True)
    L=open(W+'step%d.log'%k,'w+');r=subprocess.run(P('step.py','run'),stdout=L,stderr=subprocess.STDOUT,env={**os.environ,**({'NOWLIVE':dt.datetime.fromtimestamp(t,dt.timezone.utc).strftime('%Y%m%d%H%M')} if k else {}),**env_}).returncode;L.seek(0);print('\n'.join(l for l in L.read().split('\n') if 'ECCODES' not in l)[-14000:],flush=True);print('step.py ended with code',r,'after %.0f s'%(time.time()-t),flush=True)
    if r==0:
        L.seek(0);DONE_='ALREADY DONE' in L.read();break
    L.seek(0)
    if k==0 and PART=='world' and not env_ and 'code -9' in L.read() and time.time()-t<4500:TRY.insert(0,({'NOGUIDE':'1'},'the memory was full: again at 16 miles, without the guidance by the 3-mile maps')) # keeps the fine grid; there is time before the next run
    L.seek(0);WHYNOT=([l for l in L.read().split('\n') if 'Error' in l and 'HTTP' not in l] or ['no reason given'])[-1][:200]
def part(f,x,lim):
    try:a=subprocess.run(P(f,*x),capture_output=True,text=True,timeout=lim,env={**os.environ,'OCRES':'85'});print(a.stdout[-1800:],a.stderr[-600:] if a.returncode else '',flush=True);return a.returncode==0
    except Exception as e:print('NOTE',f,repr(e)[-300:],flush=True);return False
if PART=='us':
    ok=r==0 and os.path.exists(W+'out/us.json')
    if ok:part('parts.py',['us'],120)
    if os.path.exists(W+'long_in/day5.npz') and not os.environ.get('NOTWO'): # the two weeks are put together here too: the versions ran beside the US part, the main run goes on from day 7 of the world run
        two=part('long.py',['all'],9000) and os.path.exists(W+'out/longmeta.json');two and part('parts.py',['long'],120);print('TWO WEEKS READY' if two else 'NOTE NO TWO WEEKS this time',flush=True)
    print('READY TO SAVE' if ok else 'NO NEW RUN','%.0f s'%(time.time()-t),'' if ok else HELP());sys.exit()
if PART=='alaska':
    ok=r==0 and os.path.exists(W+'out/ak.json');ok and os.path.exists(W+'ak_go.npz') and subprocess.Popen(P('alaska.py','on'),stdout=open(W+'on.log','w'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True,cwd=W);print('READY TO SAVE' if ok else 'NO NEW RUN','%.0f s'%(time.time()-t),'' if ok else HELP());sys.exit()
if PART=='long':
    ok=r==0 and os.path.exists(W+'long_in/day5.npz') and part('long.py',['all'],9000) and os.path.exists(W+'out/longmeta.json')
    if ok:part('parts.py',['long'],120)
    print('READY TO SAVE' if ok else 'NO NEW RUN','%.0f s'%(time.time()-t),'' if ok else HELP());sys.exit()
try:m.wait(max(60,1500-(time.time()-t)))
except subprocess.TimeoutExpired:m.kill();print('NOTE models.py took too long and was stopped')
print(open(W+'models.log').read()[-1500:],flush=True);done=r==0 and os.path.exists(W+'out/state.json')
if done:
    try:
        h=json.load(open(W+'pages/models.json')) if os.path.exists(W+'pages/models.json') else None;s=json.load(open(W+'out/state.json'))
        if h:s['models']=h;json.dump(s,open(W+'out/state.json','w'),separators=(',',':'))
    except Exception as e:print('NOTE',e)
    a=subprocess.run(P('archive.py'),capture_output=True,text=True);print(a.stdout[-600:],a.stderr[-600:] if a.returncode else '')
new='' # GFS, the Euro and ICON are only scored here; the page does not show them
if done:
    part('score.py',[],300);part('longlearn.py',[],300);part('why.py',[],max(60,min(900,11400-(time.time()-t)))) if time.time()-t<11300 else print('NOTE late: no search for causes this time',flush=True);part('guard.py',[],120)
    print('READY TO SAVE %.0f s'%(time.time()-t),'| new model files:',new,flush=True)
else:print('NO NEW RUN','%.0f s'%(time.time()-t),HELP(),'| new model files:',new)
