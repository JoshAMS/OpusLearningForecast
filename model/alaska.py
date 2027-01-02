"""The 6-mile model over Alaska, the Bering Sea and the Gulf of Alaska: 48 hours, six times a day, 45 minutes before the long runs, on a machine of its own (PART=alaska python3 all.py).
Many storms and cold spells of the lower 48 start there. What this run sees at the hours when the long runs start (hand.json) goes into their global maps, as the picture of OLF-Rapid does over the lower 48.
run(): forecast, maps for the page (out/ak.json), and the picture for the long runs (out/ak_hand.json). now_picture(): the picture for one hour, for us.into().
python3 alaska.py twin, after everything is saved: does the picture help the lower 48 days later? Twice a day the same five-day forecast (32 miles) runs without it, with it, and with it and guided by the forecasts of Rapid and Alaska on the way (guide.py). All are held against the later maps made from observations (out/ak_twin.json)."""
import os,json,base64,zlib,importlib.util,time,datetime as dt,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';G={};H0=dt.datetime(1970,1,1);iso=lambda h:(H0+dt.timedelta(hours=float(h))).strftime('%Y-%m-%dT%H:%M:%SZ')
E={'BOXC':'60,-155','BOXN':'384x288','BOXF':'ak6_fixed.b64'};BOX=[-180,48,-122,73];SIZE=(290,220) # the page's map
def grid(): # the US model's code on this grid
    if 'm' not in G:
        old={k:os.environ.get(k) for k in E};os.environ.update(E)
        try:sp=importlib.util.spec_from_file_location('us_alaska',W+'us.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
        finally:
            for k,v in old.items():os.environ.pop(k,None) if v is None else os.environ.__setitem__(k,v)
        m.BOX=BOX;m.BW,m.BH=SIZE;G['m']=m
    return G['m']
class States(dict): # global states read when they are needed: all of them would not fit in memory
    def __init__(s,snap,TH,read):super().__init__({h:0 for h in range(-6,49,3) if h>0 or TH+h in snap});s.a=(snap,TH,read);s.last={}
    def __getitem__(s,h):
        if h not in s.last:
            while len(s.last)>1:s.last.pop(next(iter(s.last)))
            snap,TH,read=s.a;s.last[h]=snap[TH+h] if h<=0 else {k:v.astype(np.float32) for k,v in read(h-3).items()}
        return s.last[h]
def run(ST,TH,tables,bal,cache,OUT,run_,an_,made,say):
    m=grid();t=time.time();E0=int(os.environ.get('AKH',48));on=FAR or bool(os.environ.get('FAR5'));f=m.run(ST,TH,tables,hours=int(os.environ.get('AKH',48)),balloons=bal,cache=cache+'/box',log=say,env={'SAVE':'%d=%s'%(E0,W+'ak_go.raw')} if on else None);n=m.export(f,OUT+'ak.json',run=run_,an=an_,made=made);b=hand(m,f,TH,made,OUT+'ak_hand.json')
    try:import guide;guide.save_alaska(f,TH,m.L)
    except Exception as e:say('NOTE columns not kept for the test:',repr(e)[:120])
    if on and not f['stopped'] and os.path.exists(W+'ak_go.raw'): # what go_on() needs
        try:s=ST[E0];z=np.load(W+'twin.npz');np.savez(W+'ak_go.npz',TH=TH,TC=z['TC'],EH=z['EH'],run=run_,an=an_,made=made,cache=cache,hours=np.array(f['hours']),**{'f_'+k:np.asarray(f[k],np.float32) for k in KEEP},**{'s_'+k:np.asarray(v,np.float32) for k,v in s.items()},**{'o%d_%s'%(h,k):np.asarray(v,np.float32) for h,q in f['outer'].items() for k,v in q.items()});say('kept for days 3 to 5')
        except Exception as e:say('NOTE no days 3 to 5 for Alaska:',repr(e)[:160])
    p=f['SLP'][:,20:-20,20:-20];say('Alaska %.0f s'%(time.time()-t),'stopped at hour %s'%f['stopped'] if f['stopped'] else '',n//1024,'KB for the page, picture for the long runs',b//1024,'KB | deepest low now %.0f mb, in 24 hours %.0f, in 48 hours %.0f'%tuple(p[min(h,len(p)-1)].min() for h in(0,24,48)));return f
FAR=True # True: goes on to day 5 after the first two days are saved
KEEP=('T2','RH2','U10','V10','SLP','rain','snow','T850','smoke')
def go_on(hours=120,step=24): # days 3 to 5, after the first two days are handed on and saved: the world around it goes on at 32 miles from hour 48, and the 6-mile run from the very state it had then. Writes out/ak.json again, with a map every 3 hours from hour 48 on
    import oc,rapid;t0=time.time();say=lambda *a,**k:print('%5.0f s'%(time.time()-t0),*a,flush=True);z=np.load(W+'ak_go.npz');TH=int(z['TH']);E0=int(z['hours'][-1]);m=grid();s48={k[2:]:z[k].astype(float) for k in z.files if k.startswith('s_')};r48=np.asarray(s48['rain'],np.float32)
    import prog;kp=prog.kept('ak_keep.pkl') # what was finished before the machine was restarted
    if not(kp and all(os.path.exists(W+'ak_%03d.bin'%h) for h in range(3,hours-E0+1,3))):oc.run({k:v.copy() for k,v in s48.items()},z['TC'].astype(float),float(z['EH'])+E0,hours-E0,'ak',3);say('the world on to hour',hours);prog.keep('ak_keep.pkl',{'a':E0})
    class Q(dict):
        last={}
        def __getitem__(s,h):
            if h not in s.last:
                while len(s.last)>1:s.last.pop(next(iter(s.last)))
                if h==E0:s.last[h]={k:v.astype(np.float32) for k,v in s48.items()}
                else:x={k:v.astype(np.float32) for k,v in oc.load(W+'ak_%03d.bin'%(h-E0)).items()};x['rain']=x['rain']+r48;s.last[h]=x
            return s.last[h]
    ST=Q({h:0 for h in range(E0,hours+1,3)});w=rapid.rim(m.NY,m.NX);raw=W+'ak_go.raw';F={k:[z['f_'+k]] for k in KEEP};HH=[int(h) for h in z['hours']];O={}
    for n in z.files:
        if n[0]=='o' and n[1].isdigit():h,k=n[1:].split('_',1);O.setdefault(int(h),{})[k]=z[n]
    if kp and 'F' in kp:F,HH,O=kp['F'],kp['HH'],kp['O'];say('NOTE started again: maps to hour',kp['a'],'are there')
    for a in range(E0,hours,step):
        b=a+step
        if kp and a<kp['a']:continue
        if os.path.exists(raw) or not os.path.exists(W+'ak_in.raw'):
            with open(W+'ak_in.raw','wb') as o:
                o.write(w.astype('<f4').tobytes())
                with open(raw,'rb') as i:__import__('shutil').copyfileobj(i,o,1<<24)
            os.remove(raw)
        env={'INIT':W+'ak_in.raw',**({'SAVE':'%d=%s'%(b,raw)} if b<hours else {})};g=m.run(ST,TH,[],hours=b,cache=str(z['cache'])+'/box',log=say,env=env,start=a,nudge=False,radar=False);os.remove(W+'ak_in.raw')
        if g['stopped']:say('NOTE broke off at hour',g['stopped']);break
        k=[i for i,h in enumerate(g['hours']) if h%3==0 and h>a]
        for v in KEEP:y=np.asarray(g[v],np.float32);F[v].append((y[k]-y[0]+F[v][-1][-1]) if v in('rain','snow') else y[k])
        HH+=[int(g['hours'][i]) for i in k];O.update(g['outer']);say('to hour',HH[-1],'| warmth jumps by %.2f in the first hour'%np.abs(g['T2'][1]-F['T2'][-2][-1])[20:-20,20:-20].mean())
        f={v:np.concatenate(F[v]) for v in KEEP};f.update(hours=np.array(HH),outer=O,z=m.fixed()['z'],land=m.fixed()['land'],stopped=None,t0=float(TH),columns=None);n=m.export(f,W+'out/ak.json',run=str(z['run']),an=str(z['an']),made=str(z['made']));say('maps to hour %d, %d KB'%(HH[-1],n//1024));prog.keep('ak_keep.pkl',dict(a=b,F=F,HH=HH,O=O))
    import glob;[os.remove(p) for p in glob.glob(W+'ak_[0-9][0-9][0-9].bin')+glob.glob(W+'ak_*.raw')+glob.glob(W+'ak_keep.pkl')];print('READY days 3 to 5 of Alaska: maps to hour %d, %.0f s'%(HH[-1],time.time()-t0),flush=True)
def hand(m,f,TH,made,path): # pressure, temperature, wind (east, north) and moisture at every second point, 0, 3 and 6 hours after the start
    import rapid
    L=m.L;co,si=np.cos(m.ROT[::2,::2]),np.sin(m.ROT[::2,::2]);P={}
    for n,a in enumerate(f['columns'][:3]):
        T,u,v,q=a[5:5+L],a[5+L:5+2*L],a[5+2*L:5+3*L],a[5+3*L:];P[str(int(TH)+3*n)]=[base64.b64encode(zlib.compress(np.rint(a[0]/2-25000).astype('<i2').tobytes(),9)).decode()]+[base64.b64encode(rapid.enc(x,82,8,least=e)).decode() for x,e in((T,.03),(u*co+v*si,.06),(-u*si+v*co,.06),(np.log(np.maximum(q,1e-8)),.008))]
    z=base64.b64encode(zlib.compress(np.rint(f['z'][::2,::2]).astype('<i2').tobytes(),9)).decode();json.dump({'T':int(TH),'made':made,'box':E,'z':z,'pic':P},open(path,'w'));return os.path.getsize(path)
def now_picture(TH,log=print,path=None):
    p=path or W+'ak_hand.json'
    if not os.path.exists(p) and not path: # its machine leaves the picture on GitHub
        try:import github;github.one('learned/ak_hand.json',p)
        except Exception as e:log('NOTE the picture of Alaska could not be fetched:',repr(e)[-200:])
    if not os.path.exists(p):log('NOTE no picture of Alaska');return None
    o=json.load(open(p));q=o['pic'].get(str(int(TH)))
    if not q or o.get('box')!=E:log('NOTE the picture of Alaska is from',iso(o['T']),'and has nothing for',iso(TH));return None
    import rapid
    from scipy.ndimage import map_coordinates
    m=grid();ny,nx=m.NY//2,m.NX//2;y,x=np.mgrid[0:m.NY,0:m.NX]/2.;up=lambda a:map_coordinates(a.astype(np.float32),[y,x],order=1,mode='nearest');i2=lambda s:np.frombuffer(zlib.decompress(base64.b64decode(s)),'<i2').reshape(ny,nx).astype(np.float32);D=lambda s:np.stack([up(a) for a in rapid.dec(base64.b64decode(s),0)[0]])
    r={'ps':up((i2(q[0])+25000)*2),'z':up(i2(o['z'])),'T':D(q[1]),'u':D(q[2]),'v':D(q[3]),'q':np.exp(D(q[4]))};log('picture of Alaska at the start, from its run of',iso(o['T']),'made',o['made']);return r

SPOT={'lower 48':(25,49,-125,-67),'West':(31,49,-125,-105),'East':(25,49,-95,-67),'Alaska':(52,71,-170,-130)}
def keep(an,TH,TC,EH):np.savez(W+'twin.npz',TH=TH,TC=np.asarray(TC,np.float32),EH=EH,**{'s_'+k:np.asarray(v,np.float32) for k,v in an.items()})
def twin():
    import oc,learn;z=np.load(W+'twin.npz');TH=int(z['TH']);an={k[2:]:z[k].astype(float) for k in z.files if k.startswith('s_')};F=W+'ak_twin.json';M=json.load(open(F)) if os.path.exists(F) else {'pend':[],'rows':[]};dn=lambda a:learn.down(a,1)
    three=lambda s:{'p':dn(oc.slp(s)),'t':dn(s['t2']-273.15),'u':dn(oc.onp(s['T'],s['lnps'],850,True)-273.15)};la,lo=dn(oc.LA),(dn(oc.LO)+180)%360-180;now=three(an);un=lambda s:oc.unsqueeze(base64.b64decode(s));k_={n:(la>a)&(la<b)&(lo>c)&(lo<d) for n,(a,b,c,d) in SPOT.items()}
    for q in M['pend']:
        for h in list(q['f']):
            if q['T']+int(h)>TH:continue
            f=q['f'].pop(h)
            if q['T']+int(h)==TH:X=[un(x) for x in f];M['rows'].append([iso(q['T']),int(h),{n:[round(float(np.sqrt(((x[v]-now[v])[m]**2).mean())),2) for v in('p','t','u') for x in X] for n,m in k_.items()}])
    M['pend']=[q for q in M['pend'] if q['f']];M['rows']=M['rows'][-600:]
    if TH%12==0 and not any(q['T']==TH for q in M['pend']):
        m=now_picture(TH,path=W+'out/ak_hand.json')
        if m is not None:
            S=(an,grid().into(an,m,share=float(os.environ.get('SHARE',.35))));R=[]
            import guide,glob;gu,gh=guide.guide(TH,log=print);S+=(S[1],) if gh else ()
            for n,s in enumerate(S):
                t=time.time();lt=lambda h,x:(gu(h,x),h%24 and os.remove(W+'tw_%03d.bin'%h))[0];oc.run(s,z['TC'].astype(float),float(z['EH']),120,'tw',3 if n==2 else 24,**(dict(guide=lt,gh=gh,env={'LATER':'24'}) if n==2 else {}));R.append({h:three(oc.load(W+'tw_%03d.bin'%h)) for h in(24,48,72,96,120)});print('twin',n,'%.0f s'%(time.time()-t),flush=True)
            M['pend'].append({'T':TH,'f':{str(h):[base64.b64encode(oc.squeeze(r[h],{'p':.25,'t':.25,'u':.25})).decode() for r in R] for h in(24,48,72,96,120)}});d=[R[1][h]['p']-R[0][h]['p'] for h in(24,72,120)];print('pressure of the two apart after 1, 3, 5 days (lower 48): '+', '.join('%.2f'%np.sqrt((x[k_['lower 48']]**2).mean()) for x in d),'mb'+(' | with guidance: '+', '.join('%.2f'%np.sqrt(((R[2][h]['p']-R[0][h]['p'])[k_['lower 48']]**2).mean()) for h in(24,72,120)) if len(R)>2 else ''))
    M['pend']=M['pend'][-14:];json.dump(M,open(W+'out/ak_twin.json','w'));print('OK twin forecasts: %d waiting, %d checks'%(len(M['pend']),len(M['rows'])),os.path.getsize(W+'out/ak_twin.json')//1024,'KB')
    for N,what in((2,'without and with the picture of Alaska'),(3,'without, with the picture, and guided')):
        for h in(24,48,72,96,120):
            r=[x[2]['lower 48'] for x in M['rows'] if x[1]==h and len(x[2]['lower 48'])==3*N]
            if r:a=np.mean(r,0);print('  day %d, lower 48, %d checks, miss %s: pressure %s mb, temperature %s C, a mile up %s C'%(h//24,len(r),what,*(' '.join('%.2f'%v for v in a[N*k:N*k+N]) for k in range(3))))
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['on']:
        try:import prog;t_,n_,_=prog.alive('ak5');prog.start('ak5',t_,n_)
        except Exception as e:print('NOTE no progress:',repr(e)[:160],flush=True)
        try:go_on()
        except Exception as e:__import__('traceback').print_exc();print('NOTE no days 3 to 5 for Alaska:',repr(e)[:300],flush=True)
    if sys.argv[1:]==['twin']:
        try:twin()
        except Exception as e:print('NOTE no twin forecasts:',repr(e)[:300])
