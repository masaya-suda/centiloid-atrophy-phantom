import gzip, struct, numpy as np
DT={2:np.uint8,4:np.int16,8:np.int32,16:np.float32,64:np.float64,256:np.int8,512:np.uint16}
def load(p):
    b=gzip.open(p).read() if p.endswith('.gz') else open(p,'rb').read()
    e='<' if struct.unpack('<i',b[:4])[0]==348 else '>'
    dim=struct.unpack(e+'8h',b[40:56]); dt=struct.unpack(e+'h',b[70:72])[0]
    pix=struct.unpack(e+'8f',b[76:108]); off=int(struct.unpack(e+'f',b[108:112])[0])
    sl,it=struct.unpack(e+'2f',b[112:120]); sform=struct.unpack(e+'h',b[254:256])[0]
    srow=np.array(struct.unpack(e+'12f',b[280:328])).reshape(3,4)
    n=dim[0]; shape=dim[1:1+n]
    a=np.frombuffer(b,dtype=np.dtype(DT[dt]).newbyteorder(e),count=int(np.prod(shape)),offset=off).reshape(shape,order='F').astype(np.float32)
    if sl not in (0,1): a=a*sl+it
    return a, srow, pix[1:4], sform
