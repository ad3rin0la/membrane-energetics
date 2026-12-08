import numpy as np,pandas as pd
from pathlib import Path
from scipy.ndimage import label,generate_binary_structure
from scipy.spatial import ConvexHull,cKDTree
D=Path('/mnt/data/DAB_Na_fields');S=generate_binary_structure(3,1);rows=[]
for f in sorted(D.glob('*.npz')):
 a=np.load(f);name=f.stem;p=a['protein_coords'];r=a['protein_radii'];site=a['site'];slab=p[abs(p[:,2])<=15];hull=ConvexHull(slab[:,:2]);eq=hull.equations
 # complete footprint for DAB, local 44 A window about native Mrp reference site for high-resolution validation
 lo=np.array([a['x'][0],a['y'][0]]);hi=np.array([a['x'][-1],a['y'][-1]])
 if name.startswith('Mrp'):lo=np.maximum(lo,site[:2]-22);hi=np.minimum(hi,site[:2]+22)
 axes=[np.arange(lo[i],hi[i]+.01,.5) for i in range(2)]+[np.arange(-25.,25.01,.5)];xy=np.stack(np.meshgrid(*axes[:2],indexing='ij'),-1);inside=-(xy@eq[:,:2].T+eq[:,2]).max(-1);shape=tuple(map(len,axes));clr=np.full(shape,-10.,dtype='f4');tree=cKDTree(p);ij=np.where(inside>=0);coords=np.stack([xy[ij][...,0],xy[ij][...,1]],1);z=axes[2]
 for i in range(0,len(coords),512):
  v=coords[i:i+512];q=np.column_stack([np.repeat(v,len(z),axis=0),np.tile(z,len(v))]);dd,ix=tree.query(q,k=8,workers=4);clr[ij[0][i:i+512],ij[1][i:i+512],:]=(dd-r[ix]).min(1).reshape(-1,len(z))
 seed=tuple(int(np.argmin(abs(ax-v))) for ax,v in zip(axes,site));
 for cap in [20,25]:
  sl=slice(int((25-cap)*2),len(z)-int((25-cap)*2));c=clr[:,:,sl];ss=(seed[0],seed[1],seed[2]-int((25-cap)*2));
  for inset in [2,4,6]:
   for pr in [.6,.8,1.,1.2]:
    mm=(inside[:,:,None]>=inset)&(c>=pr);l,_=label(mm,S);i=l[ss];re=[bool(i and np.any(l[:,:,0]==i)),bool(i and np.any(l[:,:,-1]==i))];rows.append(dict(structure=name,cap=cap,probe=pr,inset=inset,cyto=re[0],extra=re[1],seed_clear=float(c[ss])))
 print(name,[(r['cap'],r['probe'],r['cyto'],r['extra']) for r in rows if r['structure']==name and r['inset']==2],flush=True)
pd.DataFrame(rows).to_csv(D/'fine_grid_geometry.csv',index=False)
