"""Reference pilot for the transition in triggered earthquake magnitudes.

Run: python pilot.py CATALOG.gc OUT
The pilot never fits or scores the 2023-2025 period. It counts eligible rows there.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from datetime import date
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix

HASH = "0435c757694bcf75ec53eca97e89c752a3c82d360ab81e413322ee9c20a43844"
M = np.arange(150,450)/100
X = M - 1.5
WIDTHS = (0., .05, .10, .20, .40, .80)
EPOCH = date(2016,1,1)
START = (date(2019,1,1) - EPOCH).days
END = (date(2023,1,1) - EPOCH).days
K = 111.195
LAT0 = 34.25
KX = K*math.cos(math.radians(LAT0))
COLS = ("time", "event_id", "lat", "lon", "mag", "year", "month")


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read_catalog(path):
    if sha(path) != HASH:
        raise ValueError("This code expects the February 2026 HYS release. Check the file checksum.")
    records, large, cuts = [], [], Counter()
    for s in path.open(encoding="ascii"):
        cuts['lines'] += 1
        if not 2016 <= int(s[:4]) <= 2025:
            continue
        cuts['2016_2025'] += 1
        t = s.split()
        lat,lon = map(float,t[7:9])
        mag = float(t[10])
        y,mo,d,h,mi = map(int,t[:5])
        # Keep a margin for the optional 20 km screen after larger local shocks.
        if not (32.7 <= lat < 35.8 and -119.8 <= lon < -115.2):
            continue
        when = (date(y,mo,d)-EPOCH).days + (3600*h+60*mi+float(t[5]))/86400
        if s[178:180]=='le' and mag>=3.50 and when<END:
            large.append((when,lat,lon))
        if not (33 <= lat < 35.5 and -119.5 <= lon < -115.5):
            continue
        cuts['box'] += 1
        if s[178:185] != 'le l gc':
            continue
        cuts['local_ML_GrowClust'] += 1
        if not 1.5<=mag<4.5:
            continue
        cuts['magnitude_window'] += 1
        if not 0 <= float(t[19]) < 1:
            continue
        if abs(100*mag-round(100*mag))>1e-7:
            raise ValueError("Unexpected magnitude precision")
        cuts['eligible'] += 1
        if when >= END:
            cuts['2023_2025_count_only'] += 1
            continue
        records.append((when,int(t[6]),lat,lon,mag,y,mo))
    records.sort()
    a = {k:np.array(v) for k,v in zip(COLS, zip(*records))}
    if len(set(a['event_id'])) != len(records):
        raise ValueError('duplicate event IDs')
    a['bin'] = np.rint(100*a['mag']).astype(int)-150
    a['cell'] = 8*np.floor((a['lat']-33)*2).astype(int)+np.floor((a['lon']+119.5)*2).astype(int)
    a['quarter'] = 4*(a['year']-2019)+(a['month']-1)//3
    a['day_clear'] = np.ones(len(records),bool)
    for t,lat,lon in large:
        i,j = np.searchsorted(a['time'],[t,t+1],side='right')
        r2 = (KX*(a['lon'][i:j]-lon))**2 + (K*(a['lat'][i:j]-lat))**2
        a['day_clear'][i:j] &= r2 > 400
    cuts['equal_time_rows_beyond_first'] = len(records)-len(set(a['time']))
    cuts['2016_2018'] = int((a['time']<START).sum())
    cuts['first_300_days'] = int((a['time']<300).sum())
    cuts['2019_2022'] = int((a['time']>=START).sum())
    return a,dict(cuts)


def weights(a, scale=1.0):
    """Reference time/space mixture. No target magnitude enters its own weights."""
    t = a['time']
    x,y = KX*(a['lon']+119.5),K*(a['lat']-33)
    m = a['mag']
    # Half the smoothed training rate, per day per square km.
    rate = .5*(1+np.bincount(a['cell'][t<START],minlength=40))/(START*.25*KX*K)
    targets = np.flatnonzero(t>=300)
    bkg = rate[a['cell'][targets]].copy()
    c,p = .000285,.936
    norm = (1-p)/((300+c)**(1-p)-c**(1-p))
    d = .005*scale**2 * np.exp(.8*(m-1.5))
    k = .297*np.exp(.871*(m-1.5))*norm*d*(2500+d)/(np.pi*2500)
    data,indices,indptr = [],[],[0]
    for r,j in enumerate(targets):
        start = np.searchsorted(t,t[j]-300)
        stop = np.searchsorted(t,t[j],side="left")
        cand = np.arange(start,stop)
        r2 = (x[cand]-x[j])**2 + (y[cand]-y[j])**2
        mask = r2<=2500
        ii,rr = cand[mask],r2[mask]
        q = k[ii]*(t[j]-t[ii]+c)**(-p)/(rr+d[ii])**2
        total = q.sum()+bkg[r]
        bkg[r] /= total
        mass = np.bincount(a['bin'][ii],weights=q/total,minlength=len(M))
        cols = np.flatnonzero(mass)
        data.extend(mass[cols])
        indices.extend(cols)
        indptr.append(len(data))
    mix = csr_matrix((data,indices,indptr),shape=(len(targets),len(M)))
    np.testing.assert_allclose(bkg+mix.sum(1).A1,1.,atol=1e-12,rtol=0.)
    return targets,bkg,mix


def hinge(x, width):
    """Absolute value with a quadratic join of total width w, measured in ML units."""
    if width<0:
        raise ValueError('negative transition width')
    if width==0:
        return np.abs(x)
    return np.where(abs(x)<width/2, x*x/width+width/4,abs(x))


def predictor_spec(name):
    # Return fixed matrix multiplied by parameter 3 in the negative log mass.
    if name=='no_bend':
        return np.zeros((len(M),len(M)))
    if name=='linear_slope':
        return (M[:,None]-2.5)*X[None,:]
    return hinge(M[None,:]-M[:,None], float(name))


def laws(par,shape):
    """Return background mass and a source-magnitude by target-magnitude table."""
    bg,beta,delta = par
    b = np.exp(-bg*X)
    f = np.exp(-beta*X[None,:]-delta*shape)
    return b/b.sum(),f/f.sum(1,keepdims=True)


class Score:
    def __init__(self,magbin,bg,mix,shape):
        self.idx,self.g,self.shape=magbin,bg,shape
        coo=mix.tocoo()
        self.r,self.c,self.w=coo.row,coo.col,coo.data
        self.pair=magbin[coo.row]

    def prob_and_grad(self,par):
        b,f=laws(par,self.shape)
        y,g,r,c,w,j=self.idx,self.g,self.r,self.c,self.w,self.pair
        z=w*f[c,j]
        back=g*b[y]
        mass=back+np.bincount(r,weights=z,minlength=len(y))
        resp=z/mass[r]
        db=np.dot(back/mass,X[y]-b@X)
        da=np.dot(resp,X[j]-(f@X)[c])
        dd=np.dot(resp,self.shape[c,j]-(f*self.shape).sum(axis=1)[c])
        return mass,np.array([db,da,dd])

    def obj(self,par):
        m,g=self.prob_and_grad(par)
        return -np.log(m).sum(),g


def fit(name,train_y,train_bg,train_mix):
    score=Score(train_y,train_bg,train_mix,predictor_spec(name))
    bounds=[(1.1,4.5),(1.1,4.5)]
    bounds += [(0.,0.) if name=='no_bend' else (-.45,.45) if name=='linear_slope' else (0.,1.)]
    initial = [2.25,2.20,0. if name in ('no_bend','linear_slope') else .35]
    opt = minimize(score.obj,initial,jac=True,method='L-BFGS-B',bounds=bounds,
                   options=dict(ftol=1e-13,gtol=1e-7,maxiter=200))
    if not opt.success:
        raise ArithmeticError(opt.message)
    return opt.x


def fixed_law(par):
    """A common break location in every triggered-event distribution."""
    bg,beta,delta,center=par
    z=np.abs(M-center)
    b=np.exp(-bg*X)
    f=np.exp(-beta*X-delta*z)
    return b/b.sum(),f/f.sum(),z


def fit_fixed(y,g):
    """Profile a common break on the grid. All triggered components coincide."""
    best=np.inf
    winner=None
    for center in M:
        def objective(par):
            b,f,z=fixed_law([*par,center])
            prob=g*b[y]+(1-g)*f[y]
            post=g*b[y]/prob
            grad=np.array([post@(X[y]-b@X),
                           (1-post)@(X[y]-f@X),
                           (1-post)@(z[y]-f@z)])
            return -np.log(prob).sum(),grad
        result=minimize(objective,[2.25,2.2,.35],method='L-BFGS-B',jac=True,
                        bounds=[(1.1,4.5),(1.1,4.5),(0.,1.)],
                        options=dict(ftol=1e-12,gtol=1e-6,maxiter=200,maxls=80))
        if not result.success:
            raise ArithmeticError(str((center, result.message, result.x, result.jac)))
        if result.fun<best:
            best=result.fun
            winner=[*result.x,float(center)]
    return winner


def run(data,scale=1.0):
    targets,bg,mix=weights(data,scale)
    train = data['time'][targets] < START
    ix = targets[~train]
    y = data['bin'][targets]
    b0,b1 = bg[train],bg[~train]
    w0,w1 = mix[train],mix[~train]
    models=['no_bend','linear_slope','fixed_break']+[f'{w:.2f}' for w in WIDTHS]
    params,logs = {},{}
    for model in models:
        if model=='fixed_break':
            params[model]=fit_fixed(y[train],b0)
            b,f,_=fixed_law(params[model])
            logs[model]=np.log(b1*b[y[~train]]+(1-b1)*f[y[~train]])
            continue
        p=fit(model,y[train],b0,w0)
        params[model]=p.tolist()
        test=Score(y[~train],b1,w1,predictor_spec(model))
        mass,_=test.prob_and_grad(p)
        logs[model]=np.log(mass)
    return ix,params,logs,b1


def summary(q,names,gains):
    rng = np.random.default_rng(1729)
    counts = np.bincount(q,minlength=16)
    by_q = np.stack([np.bincount(q,weights=gains[n],minlength=16) for n in names],axis=1)
    observed = by_q.sum(0)
    # Paired calendar-quarter resampling. No refitting.
    draw = rng.integers(0,16,(10000,16))
    resampled = len(q)*by_q[draw].sum(1)/counts[draw].sum(1)[:,None]
    radius = float(np.quantile(abs(resampled-observed).max(1),.95,method="higher"))
    return dict(counts=counts.tolist(),quarters=by_q.tolist(),models=names,
                totals=observed.tolist(),radius=radius)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('catalog',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    data,cuts=read_catalog(args.catalog)
    print(cuts,flush=True)
    out=dict(catalog_sha256=HASH,counts=cuts,experiments={})
    for key,scale in [('primary',1.),('double_spatial_scale',2.)]:
        ix,par,logs,bg=run(data,scale)
        q=data['quarter'][ix]
        assert q.min()==0 and q.max()==15
        names=[n for n in logs if n!='0.00']
        gains={n:logs['0.00']-logs[n] for n in names}
        profile=summary(q,names,gains)
        clear=data['day_clear'][ix]
        profile.update(parameters=par,mean_background_weight=float(bg.mean()),
                       day_clear_n=int(clear.sum()),
                       day_clear_totals=[float(gains[n][clear].sum()) for n in names])
        out['experiments'][key]=profile
        print(key,par,profile['totals'],profile['radius'],flush=True)
        with (args.out/(key+'.csv')).open('w',newline='') as stream:
            wr=csv.writer(stream)
            wr.writerow(['event_id','quarter_index','day_clear','background_weight',*logs])
            for j,i in enumerate(ix):
                wr.writerow([data['event_id'][i],q[j],int(clear[j]),bg[j],*[logs[k][j] for k in logs]])
    (args.out/'report.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
