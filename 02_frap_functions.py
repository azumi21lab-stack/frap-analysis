"""Numerical functions used automatically by 01_run_frap.py. Do not run separately."""
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix

# Current acquisition/fit conventions: 256 x 256, centre (131, 131), 10 pre frames.
KWW_GAMMA = 1.5
KWW_BOUNDS = ([0.0, 0.0, 0.001, 0.1], [2.0, 2.0, np.inf, 2.0])

yy,xx=np.mgrid[:256,:256];r2=(xx-131)**2+(yy-131)**2;rad=np.sqrt(r2);bins=rad.astype(int);inside=rad<60
u,inv=np.unique(r2[inside],return_inverse=True);counts=np.bincount(bins[inside],minlength=60)
M=csr_matrix((np.ones(inside.sum()),(bins[inside],inv)),shape=(60,len(u))).multiply(1/counts[:,None]).tocsr()

def g(w):return M@np.exp(-2*u/w**2)

def fit(y,n=60,offset=True):
 def model(p):return p[0]*g(p[1])[:n]+(p[2] if offset else 0)
 c=float(np.median(y[45:60])) if offset else 0
 a=max(.02,float(np.mean(y[:3])-c))
 p=[a,12,c] if offset else [a,12]
 lo=[0,1,-.5] if offset else [0,1];hi=[2,120,.5] if offset else [2,120]
 p=np.clip(p,np.array(lo)+1e-7,np.array(hi)-1e-7)
 res=least_squares(lambda p:model(p)-y[:n],p,bounds=(lo,hi),max_nfev=500,ftol=1e-10,xtol=1e-10,gtol=1e-10)
 pred=model(res.x);resid=y[:n]-pred;ss=np.sum((y[:n]-np.mean(y[:n]))**2)
 return dict(a=float(res.x[0]),w=float(res.x[1]),c=float(res.x[2]) if offset else 0.,rmse=float(np.sqrt(np.mean(resid**2))),R2=float(1-np.sum(resid**2)/ss) if ss>0 else None,success=bool(res.success),bound=bool(np.any(res.active_mask))),pred

def kww_recovery(t, A, B, tau_kww, beta):
    t_safe = np.maximum(t, 1e-10)
    return A - B * np.exp(-(t_safe / (KWW_GAMMA * tau_kww)) ** beta)


def r_squared(y, yfit):
    ss_res = np.sum((y - yfit) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan



def half_recovery_time(tau_kww, beta):
    """Time halfway between fitted F(0)=A-B and plateau A (not intensity 0.5)."""
    return KWW_GAMMA * tau_kww * np.log(2) ** (1 / beta)
