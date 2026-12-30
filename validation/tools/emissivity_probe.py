import ctypes as C,math,sys,time,json,os
from scipy.special import kv
T,ratio,c=map(float,sys.argv[1:4]); pol=int(sys.argv[4]); kind=sys.argv[5]
# Supply a library built from the pinned unmodified public Symphony source.
# No native GRITE library enters this independent numerical reference.
lib=C.CDLL(os.environ["SYMPHONY_REFERENCE_LIB"])
D=C.c_double
args=[D,D,D,D,C.c_int,C.c_int,D,D,D,D,D,D,D]
lib.j_nu.argtypes=args+[C.POINTER(C.c_char_p)];lib.j_nu.restype=D
lib.alpha_nu.argtypes=args+[C.c_int,C.POINTER(C.c_char_p)];lib.alpha_nu.restype=D
B=30.;ne=1.;e=4.80320680e-10;m=9.1093826e-28;cl=2.99792458e10;h=6.62607015e-27
nc=e*B/(2*math.pi*m*cl);nu=nc*ratio
s=math.sqrt(1-c*c);X=4.5*ratio/(s*T*T)
p=(7*T**.96+35)/(10*T**.96+75)
common=math.sqrt(2)*math.pi/27*s
shapeI=common*(math.sqrt(X)+2**(11/12)*X**(1/6))**2
shapeQ=-common*(math.sqrt(X)+p*2**(11/12)*X**(1/6))**2
shapeV=c/T*(math.pi/3*(1+X**(1/3))+2/300*math.sqrt(X)+2*math.pi/19*X**(2/3))
planck=2*h*nu**3/cl**2/math.expm1(h*nu/(T*m*cl**2))
fit={15:1.,16:shapeQ/shapeI,18:shapeV/shapeI}[pol]
err=C.c_char_p();start=time.monotonic()
v=[nu,B,ne,math.acos(c),0,pol,T,2.5,1.,1000.,1e10,3.5,10.]
value=lib.j_nu(*v,C.byref(err)) if kind=="j" else lib.alpha_nu(*v,20,C.byref(err))
print(json.dumps(dict(theta=T,ratio=ratio,cosine=c,X=X,pol=pol,kind=kind,direct=value,fit_fraction=fit,planck=planck,elapsed=time.monotonic()-start,error=err.value.decode() if err.value else None)),flush=True)
