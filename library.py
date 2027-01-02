import lzma,json,numpy as np
SC=np.array([100,100,1,10,10,10,10,10,10,10,1,1])
def stations(day,folder='stations'):return unpack_stations(open('%s/%s.xz'%(folder,day),'rb').read())
def unpack_stations(b):
    b=lzma.decompress(b);n=int.from_bytes(b[:4],'little');H=json.loads(b[4:4+n]);p=4+n;o={}
    for h,k in H:a=np.frombuffer(b,'<i2',12*k,p).reshape(12,k).T.astype(float);p+=24*k;o[h]=np.where(a==-32768,np.nan,a/SC)
    return o
def page(day,folder='page'):return [json.loads(l) for l in lzma.open('%s/%s.xz'%(folder,day),'rt')]
