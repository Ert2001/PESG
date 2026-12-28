"""Open-reference historical projections, on the unit sphere.
Gringorten square layout and Berghaus adapted from d3-geo-projection
(src/gringorten.js, src/square.js, src/berghaus.js; see THIRD_PARTY_LICENSE.txt).
Winkel Tripel, Robinson, IGH, Mollweide use system PROJ through its C API.
"""
import ctypes as C
import ctypes.util
import numpy as np

PI = np.pi
LIB = C.CDLL(ctypes.util.find_library('proj') or 'libproj.so.25')
LIB.proj_create.argtypes = [C.c_void_p, C.c_char_p]
LIB.proj_create.restype = C.c_void_p
LIB.proj_trans_array.argtypes = [C.c_void_p,C.c_int,C.c_size_t,C.c_void_p]
LIB.proj_trans_array.restype = C.c_int
LIB.proj_destroy.argtypes = [C.c_void_p]
LIB.proj_destroy.restype = C.c_void_p

class Info(C.Structure):
    _fields_ = [('major',C.c_int),('minor',C.c_int),('patch',C.c_int),
                ('release',C.c_char_p),('version',C.c_char_p),('searchpath',C.c_char_p),
                ('paths',C.c_void_p),('path_count',C.c_size_t)]
LIB.proj_info.restype = Info
PROJ_VERSION = LIB.proj_info().version.decode()

def proj(spec):
    handle = LIB.proj_create(None, ('+R=1 '+spec).encode())
    if not handle:
        raise RuntimeError('PROJ unavailable for '+spec)
    def forward(lo, la):
        data = np.zeros((len(lo),4),dtype=np.float64)
        data[:,0],data[:,1] = np.deg2rad(lo),np.deg2rad(la)
        err = LIB.proj_trans_array(handle,1,len(data),data.ctypes.data)
        if err or not np.isfinite(data[:,:2]).all():
            raise ValueError(f'PROJ error {err}: {spec}')
        return data[:,:2].copy()
    return forward

def berghaus(lo,la,lobes=5):
    # Azimuthal equidistant centred on South Pole, rotated to D3 raw axes.
    lon,lat = np.deg2rad(lo),np.deg2rad(la)
    r = PI/2+lat
    theta = PI/2-lon
    step = 2*PI/lobes
    center = step*np.floor((theta-PI/2)/step+0.5)+PI/2
    delta=theta-center
    a=np.arctan2(np.sin(delta),2-np.cos(delta))
    theta=np.where(r>PI/2,center+np.arcsin(np.clip(PI/np.maximum(r,1e-100)*np.sin(a),-1,1))-a,theta)
    return np.column_stack((r*np.cos(theta),r*np.sin(theta)))

def _hex(lam,phi):
    # Independent vectorized root solve of the published D3 equations.
    # Full interval bisection replaces D3's piecewise Newton/bisection.
    s=np.sin(phi); r=s*s; r2=r*r; j=1+r2; k=1+3*r2; q=1-r2
    z=np.arcsin(1/np.sqrt(j)); v=q+r*j*z
    p2=(1-s)/v; p=np.sqrt(p2); a2=p2*j; a=np.sqrt(a2); h=p*q
    cp=np.cos(phi); dr=2*s*cp; dv=(-3*r+z*k)*dr
    with np.errstate(divide='ignore',invalid='ignore'):
        dp2=(-v*cp-(1-s)*dv)/v**2
        dp=0.5*dp2/p
        dh=q*dp-2*r*p*dr; da=r*j*dp2+p2*k*dr
        mu=-dr/cp; nu=-da/cp; zeta=-2*dh/cp
    left=np.zeros_like(lam)
    right=(h+r*np.sqrt(np.maximum(a2*j-h*h,0)))/j
    for _ in range(48):
        x=(left+right)*0.5
        g=np.sqrt(np.maximum(a2-x*x,0))
        f=x*(zeta+mu*g)+nu*np.arcsin(np.clip(x/np.maximum(a,1e-300),-1,1))-4*lam/PI
        left=np.where(f<0,x,left);right=np.where(f>=0,x,right)
    x=(left+right)*0.5
    x=np.where(lam==0,0,x)
    y=-h-r*np.sqrt(np.maximum(a2-x*x,0))
    return x,y

def _gring_raw(lon,lat):
    sl=np.where(lon>=0,1.,-1.); sp=np.where(lat>=0,1.,-1.)
    cp=np.cos(lat); xx=np.cos(lon)*cp; yy=np.sin(lon)*cp; zz=np.sin(np.abs(lat))
    lam=np.abs(np.arctan2(yy,zz))
    # keep exact pi/2 instead of folding to zero
    lam=np.where(np.abs(lam-PI/2)<1e-12,PI/2,lam%(PI/2))
    phi=np.arcsin(np.clip(xx,-1,1))
    flip=lam>PI/4
    x,y=_hex(np.where(flip,PI/2-lam,lam),phi)
    x,y=np.where(flip,-y,x),np.where(flip,-x,y)
    return np.column_stack((x*sl,-y*sp))

def gringorten(lo,la):
    # D3 squareRaw layout, two squares. Native area = 8, sphere = 4*pi.
    lon,lat=np.deg2rad(lo),np.deg2rad(la)
    shift=np.where(lon>0,-0.5,0.5)
    out=_gring_raw(lon+shift*PI,lat)
    out[:,0]-=2*shift
    return np.sqrt(PI/2)*out
