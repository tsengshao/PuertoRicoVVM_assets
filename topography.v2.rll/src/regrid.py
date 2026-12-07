"""Separable exact spherical overlap, including longitude seam shifts."""
import numpy as np
from scipy.sparse import csr_matrix
from .tiling import Grid

def overlap(source, target, latitude=False):
    rows=[];cols=[];values=[]
    i=j=0
    while i<len(source)-1 and j<len(target)-1:
        lo=max(source[i],target[j]);hi=min(source[i+1],target[j+1])
        if hi>lo:
            weight=(np.sin(np.deg2rad(hi))-np.sin(np.deg2rad(lo))) if latitude else np.deg2rad(hi-lo)
            rows.append(j);cols.append(i);values.append(weight)
        if source[i+1]<target[j+1]-1e-12:i+=1
        elif target[j+1]<source[i+1]-1e-12:j+=1
        else:i+=1;j+=1
    return csr_matrix((values,(rows,cols)),shape=(len(target)-1,len(source)-1))

def integrate(values, source, target):
    """Return area integrals divided by R²; leading dimensions supported."""
    wy=overlap(source.y,target.y,True)
    output=np.zeros(values.shape[:-2]+target.shape,dtype='f8')
    # A canonical 0..360 tile can overlap negative longitudes after a shift.
    for shift in (-720,-360,0,360,720):
        if source.x[-1]+shift<=target.x[0] or source.x[0]+shift>=target.x[-1]:continue
        wx=overlap(source.x+shift,target.x)
        flat=values.reshape((-1,)+source.shape)
        out=output.reshape((-1,)+target.shape)
        for k,v in enumerate(flat):out[k]+= (wx @ (wy @ np.nan_to_num(v)).T).T
    return output

def angular_area(grid):
    return np.diff(np.sin(np.deg2rad(grid.y)))[:,None]*np.deg2rad(np.diff(grid.x))[None,:]

def coarsen(values,source,target):return integrate(values,source,target)/angular_area(target)

def maximum(values,source,target,valid=None,out=None):
    """Maximum over every positively overlapping source pixel, not its center.

    Handles finer or coarser arbitrary targets and periodic longitude shifts.
    Cells without valid support become zero only for newly allocated results.
    """
    allocate=out is None
    if allocate:out=np.full(target.shape,-np.inf,dtype='f8')
    valid=np.isfinite(values) if valid is None else valid&np.isfinite(values)
    epsilon=1e-10
    for shift in (-720,-360,0,360,720):
        edges=source.x+shift
        if edges[-1]<=target.x[0] or edges[0]>=target.x[-1]:continue
        xlo=np.searchsorted(target.x,edges[:-1]+epsilon,side='right')-1
        xhi=np.searchsorted(target.x,edges[1:]-epsilon,side='left')-1
        ylo=np.searchsorted(target.y,source.y[:-1]+epsilon,side='right')-1
        yhi=np.searchsorted(target.y,source.y[1:]-epsilon,side='left')-1
        for ox in range(int(np.max(xhi-xlo))+1):
            xi=xlo+ox;vx=(xi>=0)&(xi<target.shape[1])&(xi<=xhi)
            for oy in range(int(np.max(yhi-ylo))+1):
                yi=ylo+oy;vy=(yi>=0)&(yi<target.shape[0])&(yi<=yhi)
                good=valid&vy[:,None]&vx[None,:]
                j,i=np.nonzero(good)
                if len(j):np.maximum.at(out,(yi[j],xi[i]),values[j,i])
    if allocate:out[~np.isfinite(out)]=0
    return out
