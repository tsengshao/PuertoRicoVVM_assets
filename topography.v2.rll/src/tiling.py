"""Half-open WGS84 grids; sparse canonical 3-degree tiles."""
from dataclasses import dataclass
import math
import numpy as np

CLASSES = np.array([10,20,30,40,50,60,70,80,90,95,100], dtype='u1')
RADIUS = 6371220.0

@dataclass
class Grid:
    x: np.ndarray  # longitude edges, unwrapped and increasing
    y: np.ndarray  # latitude edges, increasing

    def __post_init__(self):
        self.x, self.y = np.asarray(self.x, dtype=float), np.asarray(self.y, dtype=float)
        if (len(self.x)<2 or len(self.y)<2 or not np.isfinite(self.x).all()
                or not np.isfinite(self.y).all() or np.any(np.diff(self.x)<=0)
                or np.any(np.diff(self.y)<=0) or self.x[-1]-self.x[0]>360+1e-9
                or self.y[0]<-90 or self.y[-1]>90):
            raise ValueError('Invalid increasing cell-edge grid')

    @classmethod
    def bounds(cls, bounds, resolution=None, nx=None, ny=None):
        w,s,e,n = map(float,bounds)
        if e<=w: e+=360
        if resolution is not None:
            nx,ny = round((e-w)/resolution),round((n-s)/resolution)
            if not np.allclose([nx*resolution,ny*resolution],[e-w,n-s],atol=1e-9,rtol=0):
                raise ValueError('Bounds must span integer resolution cells; use nx/ny for arbitrary grids')
        return cls(np.linspace(w,e,nx+1),np.linspace(s,n,ny+1))

    @property
    def lon(self): return (self.x[:-1]+self.x[1:])/2
    @property
    def lat(self): return (self.y[:-1]+self.y[1:])/2
    @property
    def shape(self): return len(self.y)-1,len(self.x)-1
    def area(self, radius=RADIUS):
        return radius**2 * np.diff(np.sin(np.deg2rad(self.y)))[:,None] * np.deg2rad(np.diff(self.x))[None,:]

def tiles(bounds):
    w,s,e,n=map(float,bounds)
    if e<=w:e+=360
    if s < -60 or n>60: raise ValueError('Master coverage is limited to ±60 degrees')
    for south in range(math.floor(s/3)*3, math.ceil(n/3)*3, 3):
        for west in range(math.floor(w/3)*3, math.ceil(e/3)*3, 3):
            yield (west%360,south)

def tile_id(west,south): return f'E{west:03d}_{"N" if south>=0 else "S"}{abs(south):02d}'

def tile_grid(west,south): return Grid.bounds([west,south,west+3,south+3],.005)
