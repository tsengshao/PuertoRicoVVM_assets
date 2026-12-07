"""Explicit v1 prototype mappings; original WC IDs are never averaged."""
import numpy as np
from .tiling import CLASSES
VEG=np.array([2,7,10,12,13,16,15,17,11,11,19])
SOIL=np.array([6,6,6,6,6,3,16,14,13,13,6])
ALBEDO=np.array([12,25,19,19,15,38,70,8,14,12,16])
GVF=np.array([95,70,80,80,10,1,0,0,60,95,60])
LAI=np.array([6.48,2,4,4,1,.1,.01,0,4,6.48,2])

def categorical(fractions,mapping):
    ids=np.unique(mapping);votes=[]
    for category in ids:
        indices=(mapping==category)&(CLASSES!=80)
        votes.append(fractions[indices].sum(axis=0))
    return ids[np.asarray(votes).argmax(axis=0)].astype('i4')

def parameters(surface,threshold=.5):
    fractions=surface['worldcover_fraction'];land=surface['land_fraction']>=threshold
    out={'sea_land_ice_mask':land.astype('i4')}
    out['vegtype']=np.where(land,categorical(fractions,VEG),17).astype('i4')
    out['soiltype']=np.where(land,categorical(fractions,SOIL),14).astype('i4')
    # GLO-90 land-mean slope is a prototype category estimator, not slope-bin fractions.
    out['slopetype']=np.where(land,np.digitize(surface['slope_land_mean_percent'],[8,16,30,45,60,90,120,150])+1,1).astype('i4')
    for name,table,ocean in [('albedo',ALBEDO,8),('gvf',GVF,0),('lai',LAI,0)]:
        out[name]=np.where(land,np.einsum('c,cij->ij',table,fractions),ocean)
    out['shdmax']=out['gvf'];out['shdmin']=out['gvf']
    out['Tg']=np.full(land.shape,300.)
    moisture=np.full(land.shape,.3054033)
    for name in [f'{prefix}{n}' for prefix in ('sm','sl') for n in range(1,5)]:out[name]=moisture
    return out
