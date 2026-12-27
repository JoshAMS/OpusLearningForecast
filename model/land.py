"""the ground at the start of a run, from NOAA's daily land analysis (sfluxgrb, 8 miles): python3 land.py YYYYMMDDHH out.npz -> 32-mile grid"""
import sys,numpy as np,datetime as dt,sflux
from numpy.polynomial.legendre import leggauss
def main(t,fn):
    N={'swe':'WEASD:surface','veg':'VEG:surface','w1':'SOILW:0-0.1 m below ground','w2':'SOILW:0.1-0.4 m below ground','w3':'SOILW:0.4-1 m below ground','tg1':'TSOIL:0-0.1 m below ground','tg2':'TSOIL:0.1-0.4 m below ground','tg3':'TSOIL:0.4-1 m below ground','land':'LAND:surface','h':'HGT:surface'}
    o=sflux.get(t,list(N.values()));o={k:o[v] for k,v in N.items() if v in o};ok=(o['land']>.5)&(o['tg1']<9000)&(o['w1']<9000);bx=lambda a:np.roll(a,2,1).reshape(384,4,768,4).mean((1,3))
    def f(a): # mean over land, spread to the coast
        w=bx(ok*1.);b=np.where(w>.05,bx(np.where(ok,a,0))/np.maximum(w,.05),0);w=(w>.05)*1.
        for _ in range(12):
            s=sum(np.roll(b*w,d,x) for d in(1,-1) for x in(0,1));c=sum(np.roll(w,d,x) for d in(1,-1) for x in(0,1));n=(w==0)&(c>0);b=np.where(n,s/np.maximum(c,1),b);w=np.where(n,1.,w)
        return b
    sm=np.clip((.2*o['w1']+.35*o['w2']+.45*o['w3']-.04)/.38,.03,1);np.savez_compressed(fn,**{k:f(v).astype(np.float32) for k,v in(('swe',o['swe']),('veg',o['veg']),('smo',sm),('tg1',o['tg1']),('tg2',o['tg2']),('tg3',o['tg3']))},h=bx(o['h']).astype(np.float32))
if __name__=='__main__':main(dt.datetime.strptime(sys.argv[1],'%Y%m%d%H'),sys.argv[2])
