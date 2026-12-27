# fields of NOAA's 8-mile surface file (sfluxgrb), read in pieces: get(datetime, ['HGT:surface',...]) -> dict of 1536x3072 arrays, north first, from 0E
import urllib.request,numpy as np,eccodes as E,datetime as dt
def rd(u,r=None,n=4):
    for i in range(n):
        try:return urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes='+r} if r else {}),timeout=90).read()
        except Exception as e:
            if i==n-1 or getattr(e,'code',0)==404:raise
def get(t,names,f=0):
    u='https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.%s/%02d/atmos/gfs.t%02dz.sfluxgrbf%03d.grib2'%(t.strftime('%Y%m%d'),t.hour,t.hour,f);I=[l.split(':') for l in rd(u+'.idx').decode().split('\n') if l];o={}
    for n in names:
        i=next((i for i,q in enumerate(I) if q[3]+':'+q[4]==n),None)
        if i is None:continue
        h=E.codes_new_from_message(rd(u,'%s-%s'%(I[i][1],int(I[i+1][1])-1 if i+1<len(I) else '')));E.codes_set(h,'missingValue',9999.);a=E.codes_get_values(h).reshape(E.codes_get(h,'Nj'),-1).astype(np.float32);E.codes_release(h);o[n]=a
    return o
