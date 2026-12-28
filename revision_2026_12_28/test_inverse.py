"""Deterministic regression tests for inverse-domain edge cases."""
import numpy as np
from PESG_Validacao_Revisada import load_models, inverse, fwd, old, auth_lat, geod_lat

for m in load_models():
    f=fwd(m)
    # South pole, north apex per sector, points outside map.
    lo=np.linspace(-179,179,25)
    for pole in (-90,90):
        _,lat2=inverse(f(lo,np.full_like(lo,pole)),m)
        assert np.allclose(lat2,pole,atol=1e-8), (m['name'],pole,lat2)
    _,la2=inverse(np.array([[100.,100.],[-100.,-100.]]),m)
    assert np.isnan(la2).all()
    # Both sides of each curved cut; near poles; equator crossing.
    lat=np.repeat(np.array([-89.9,-60.,-0.001,0.001,30.,60.,89.9]),len(m['S']))
    seams=old.paths_at(np.sin(np.deg2rad(lat)),m['S'],m['p'])
    lon=seams[np.arange(len(lat)),np.tile(np.arange(len(m['S'])),7)]
    for off in (-1e-4,1e-4):
        l=(lon+off+180)%360-180
        l2,t2=inverse(f(l,lat),m)
        err=np.hypot(t2-lat,((l2-l+180)%360-180)*np.cos(np.deg2rad(lat)))
        assert np.isfinite(err).all() and np.max(err)<1e-7, (m['name'],err)
    print(m['name'],'edge tests passed')
