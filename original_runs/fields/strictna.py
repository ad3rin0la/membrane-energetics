import numpy as np,pandas as pd,itertools
from scipy.ndimage import label,generate_binary_structure
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from pathlib import Path
D=Path('/mnt/data/DAB_Na_fields');a=np.load(D/'MpsAB.npz');en=np.load(D/'MpsAB_enclosure.npy');sh=en.shape;seed=tuple(a['site_index']);xyz=np.stack(np.meshgrid(a['x'],a['y'],a['z'],indexing='ij'),-1);cl=a['clearance'];mask=(cl>=1)&(a['hull_inset']>=2);S=generate_binary_structure(3,1);out=[];paths=[]
def reach(m,side):
 l,_=label(m,S);i=l[seed];return bool(i and np.any(l[:,:,0 if side==0 else -1]==i))
def mmx(u,m,side):
 if not reach(m,side):return np.nan
 lo=float(u[seed]);hi=float(u[m].max())
 for _ in range(14):
  mid=(lo+hi)/2
  if reach(m&(u<=mid),side):hi=mid
  else:lo=mid
 return hi
for e in [12,14]:
 m=mask&((en>=e)|(abs(xyz[...,2])>12))
 for bits in itertools.product([0,1],repeat=6):
  u=a['base']+np.tensordot(bits,a['proton_coeff'],axes=1)
  for p in [0,10,25]:
   v=u+p*a['desolvation_proxy'];rec=dict(state=''.join(map(str,bits)),penalty=p,enclosure=e,site=float(v[seed]))
   for side,key in enumerate(['cyto','extra']):
    peak=mmx(v,m,side);rec[key+'_peak']=peak;rec[key+'_barrier']=peak-v[seed]
   out.append(rec)
 for side,key in enumerate(['cyto','extra']):
  u=a['reference_energy'];peak=mmx(u,m,side)
  if not np.isfinite(peak):continue
  mm=m&(u<=peak+.01);ids=np.flatnonzero(mm);idmap=np.full(sh,-1,int);idmap.ravel()[ids]=np.arange(len(ids));rr=[];cc=[]
  for ax in range(3):
   i=[slice(None)]*3;j=i.copy();i[ax]=slice(0,-1);j[ax]=slice(1,None);v=idmap[tuple(i)];w=idmap[tuple(j)];ok=(v>=0)&(w>=0);rr.extend(v[ok]);cc.extend(w[ok])
  G=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(ids),len(ids))).tocsr();dist,prev=dijkstra(G,directed=False,indices=idmap[seed],return_predecessors=True);cap=np.flatnonzero(np.unravel_index(ids,sh)[2]==(0 if side==0 else sh[2]-1));end=cap[np.argmin(dist[cap])];route=[]
  while end>=0:route.append(ids[end]);end=prev[end]
  ix=np.unravel_index(np.array(route[::-1]),sh);near=cKDTree(a['protein_coords']).query(xyz[ix])[1]
  for k,(point,v,clear,ec,res) in enumerate(zip(xyz[ix],u[ix],cl[ix],en[ix],a['atom_residues'][near])):paths.append(dict(enclosure_threshold=e,side=key,step=k,x=point[0],y=point[1],z=point[2],U=v,clearance=clear,enclosure=ec,nearest_residue=res))
pd.DataFrame(out).to_csv(D/'MpsAB_minimax_enclosed.csv',index=False);pd.DataFrame(paths).to_csv(D/'MpsAB_paths_enclosed.csv',index=False)
print(pd.DataFrame(out).query('state in ["000011","100011","010011","001011"] and penalty==0').to_string(index=False));p=pd.DataFrame(paths);print(p.loc[p.groupby(['enclosure_threshold','side']).clearance.idxmin()].to_string(index=False));print(p.loc[p.groupby(['enclosure_threshold','side']).U.idxmax()].to_string(index=False))
