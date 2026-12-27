"""Keeps the finished Opus forecast of this run, so that the pages can show older runs. python3 archive.py -> out/arch*.json and out/arch.json
Runs the pages' own blending code (page.json) in node with the newest model files (./models), live reports (in/obs*) and HRRR (in/hrrr*)."""
import json,os,re,base64,glob,subprocess,struct,datetime as dt,numpy as np,cv2
W=os.path.dirname(os.path.abspath(__file__))+'/';os.makedirs(W+'blend',exist_ok=True)
def docs(p):
    o=[]
    for f in glob.glob(W+'in/'+p+'*'):
        for l in open(f):
            try:d=json.loads(l)
            except Exception:continue
            d=d.get('data',d)
            if isinstance(d,dict):o.append(d)
    return o
T=lambda s:dt.datetime.strptime(s[:19],'%Y-%m-%dT%H:%M:%S')
def main():
    m=json.load(open(W+'out/meta.json'));core=json.loads(''.join(json.load(open(W+'out/part%d.json'%i))['s'] for i in range(m['parts'])));made=T(m['made']);pics=[];buf=[];off=0
    def pic(u,size=(720,360)):
        nonlocal off
        a=cv2.imdecode(np.frombuffer(base64.b64decode(u.split(',',1)[1]),np.uint8),0)
        if size and a.shape!=size[::-1]:a=cv2.resize(a,size,interpolation=cv2.INTER_LINEAR)
        i=len(pics);pics.append([off,a.shape[1],a.shape[0]]);buf.append(a.tobytes());off+=a.size;return 'data:image/x;base64,'+base64.b64encode(struct.pack('<I',i)).decode()
    def walk(d,size=(720,360)):
        if isinstance(d,str) and d.startswith('data:image/'):return pic(d,size)
        if isinstance(d,list):return [walk(x,size) for x in d]
        if isinstance(d,dict):return {k:walk(v,size) for k,v in d.items()}
        return d
    win={};need=[n for n in('gfs','euro','icon') if not os.path.exists(W+'models/%s.js'%n)]
    if need:print('NEED',' '.join(n+'.js' for n in need));return
    for n in('gfs','euro','icon'):s=open(W+'models/%s.js'%n).read();win['OD_'+n.upper()]=walk(json.loads(s[s.index('window.OD_'):].split('=',1)[1].rstrip().rstrip(';')))
    if os.path.exists(W+'fine.js'):s=open(W+'fine.js').read();win['OD_FINE']=walk(json.loads(s[s.index('window.OD_'):].split('=',1)[1].rstrip().rstrip(';')),None) # true ground heights: optional
    # Opus US, the 12-mile model: this run's own (out/us.json, the whole file) or the newest one in the database (in/us*); optional
    us=None
    try:
        if os.path.exists(W+'out/us.json'):us=json.load(open(W+'out/us.json'))
        else:
            q=docs('us');M=[d for d in q if d.get('parts') and d.get('an')]
            if M:
                M=max(M,key=lambda d:d['an']);q={d['i']:d['s'] for d in q if 's' in d and d.get('run')==M['run']}
                if all(i in q for i in range(M['parts'])):us=json.loads(''.join(q[i] for i in range(M['parts'])))
        if us and not -7200<(made-T(us['an'])).total_seconds()<129600:us=None
        us=walk(us,None) if us else None
    except Exception as e:print('NOTE Opus US not used:',repr(e)[:150]);us=None
    H=[d for d in docs('hrrr') if d.get('run') and d.get('f') and T(d['run'])<=made];h=None
    if H:
        r=max(d['run'] for d in H);q=[d for d in H if d['run']==r]
        if len(q)>1 and (made-T(r)).total_seconds()<43200:h=walk({**q[0],'f':{k:v for d in q for k,v in d['f'].items()}},None)
    L=sorted([d for d in docs('obs') if d.get('metar') and T(d['t'])<=made+dt.timedelta(minutes=90 if not os.environ.get('NOW') else 0)],key=lambda d:d['t'],reverse=True);ob=None
    if L and (made-T(L[0]['t'])).total_seconds()<4*3600:t=T(L[0]['t']);rd=next((d['radar'] for d in L if (d.get('radar') or {}).get('d') and (t-T(d['radar']['t'])).total_seconds()<5400),None);ob={'t':L[0]['t'],'metar':'\n'.join(str(d['metar']) for d in L if (t-T(d['t'])).total_seconds()<21600),'radar':rd}
    card=None
    try:
        import score;q=json.load(open(W+'state.json')).get('score');card=score.table(q) if q else None
    except Exception as e:print('NOTE scorecard not used:',repr(e)[:150])
    json.dump({'pics':pics,'win':win,'core':walk(core),'hrrr':h,'us':us,'obs':ob,'js':json.load(open(W+'page.json')),'score':card},open(W+'blend/in.json','w'));open(W+'blend/pics.bin','wb').write(b''.join(buf))
    r=subprocess.run(['node','--max-old-space-size=3000',W+'blend.js'],capture_output=True,text=True,timeout=560);print(r.stdout.strip()[-300:],r.stderr.strip()[-600:]);assert r.returncode==0
    o=json.load(open(W+'blend/out.json'));a=np.fromfile(W+'blend/out.bin','<f4');p=0;D={'id':re.sub(r'\D','',m['made'][:16]),'run':m['run'],'an':m['an'],'made':m['made'],'start':int(o['start']),'T':[None]*2,'U':[None]*2,'P':[None]*2,'R':[None]*2,'H':[None]*2,'sys':[[],[]]+o['sys'],'own':o['own'],'live':o['live'],'models':{n:win['OD_'+n.upper()]['run'] for n in('gfs','euro','icon')}}
    J=lambda a,q:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(a),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q])[1]).decode();lin=lambda x,a,b:(x-a)/(b-a)*255
    for k in range(19):
        def g(w,h):
            nonlocal p
            x=a[p:p+w*h].reshape(h,w);p+=w*h;assert np.isfinite(x).all();return x
        t,u,s,r,w=g(720,360),g(360,180),g(360,180),g(360,180),g(240,120);assert -95<t.min() and t.max()<60 and 900<s.min() and s.max()<1090
        D['T'].append(J(lin(t,-60,48),66));D['U'].append(J(lin(u,-50,38),72));D['P'].append(J(lin(s,935,1065),86));D['R'].append(J(np.where(r>.036,np.maximum(np.log(np.maximum(r,.036)/.036)/np.log(300)*255,8),0),76));D['H'].append(J(w*255,50) if k%2==0 else None)
    s=json.dumps(D,separators=(',',':'));N=236000;P=[s[i:i+N] for i in range(0,len(s),N)]
    for f in glob.glob(W+'out/arch*'):os.remove(f)
    for i,x in enumerate(P):json.dump({'id':D['id'],'i':i,'s':x},open(W+'out/arch%d.json'%i,'w'))
    json.dump({'id':D['id'],'run':D['run'],'an':D['an'],'made':D['made'],'start':D['start'],'parts':len(P),**({'late':1} if os.environ.get('NOW') else {})},open(W+'out/arch.json','w'));print('OK archive',D['id'],len(P),'parts',len(s)//1024,'KB',{v:sum(len(x or '') for x in D[v])//1024 for v in 'TUPRH'})
if __name__=='__main__':main()
