import numpy as np,pandas as pd,glob,os
from scipy.ndimage import label,generate_binary_structure
from scipy.spatial import cKDTree,ConvexHull
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from pathlib import Path
D=Path('/mnt/data/DAB_Na_fields');S=generate_binary_structure(3,1);rows=[];paths=[];stat=[];coeffs=[];gates=[]
def comp(mask,seed):
 l,_=label(mask,S);i=l[seed];return l==i if i else np.zeros(mask.shape,bool)
def reach(mask,seed):
 c=comp(mask,seed);return [c[:,:,0].any(),c[:,:,-1].any()]
def minmax(U,mask,seed,side):
 if not reach(mask,seed)[side]:return np.nan
 lo=float(U[seed]);hi=float(U[mask].max())
 for _ in range(13):
  mid=(lo+hi)/2
  if reach(mask&(U<=mid),seed)[side]:hi=mid
  else:lo=mid
 return hi
# local cross-sectional enclosure: sample 16 directions in xy, ray at 2,4,6,8 A; blocked if atom surface <=0.5; geometric heuristic
for f in sorted(D.glob('*.npz')):
 a=np.load(f);name=f.stem;xyz=np.stack(np.meshgrid(a['x'],a['y'],a['z'],indexing='ij'),-1);sh=xyz.shape[:-1];seed=tuple(a['site_index']);cl=a['clearance'];h=a['hull_inset'];U=a['reference_energy'];c=a['proton_coeff'];prot=a['protein_coords'];radii=a['protein_radii'];tree=cKDTree(prot);mask=(h>=2)&(cl>=1);ii=np.where(mask);pts=xyz[ii];en=np.zeros(len(pts),int)
 for theta in np.arange(16)*2*np.pi/16:
  dr=np.array([np.cos(theta),np.sin(theta),0]);p=pts[:,None,:]+np.array([2,4,6,8,10])[None,:,None]*dr;d,j=tree.query(p.reshape(-1,3),k=3,workers=4);block=((d-radii[j]).min(1).reshape(-1,5)<.5).any(1);en+=block
 enc=np.zeros(sh,np.int8);enc[ii]=en;np.save(D/(name+'_enclosure.npy'),enc)
 # constrain burial within +/- 12 A of center, relax at caps. seed at Mps z2. Mrp may have narrow no paths.
 for threshold in [0,8,12,14,16]:
  mm=mask&((enc>=threshold)|(abs(xyz[...,2])>12));re=reach(mm,seed);l,_=label(mm,S);span=len((set(np.unique(l[:,:,0]))&set(np.unique(l[:,:,-1])))-{0});rows.append(dict(structure=name,enclosure=threshold,site_enclosure=int(enc[seed]),site_component=int(comp(mm,seed).sum()),cyto=bool(re[0]),extra=bool(re[1]),spans=span))
 # fixed seed clearance sweep using same inset
 for pr in [.5,.6,.8,1.,1.2,1.4]:
  for inset in [2,4,6]:
   mm=(cl>=pr)&(h>=inset);re=reach(mm,seed);gates.append(dict(structure=name,probe=pr,inset=inset,cyto=bool(re[0]),extra=bool(re[1]),size=int(comp(mm,seed).sum())))
 for j,l in enumerate(['E520','H417','H310','H232','K281','K318']):
  coeffs.append(dict(structure=name,residue=l,site_shift=float(c[j][seed]),core_max=float(c[j][mask&(abs(xyz[...,2])<=15)].max())))
 if name=='MpsAB':
  # state minimax path all 64 at 0/10/25 proxy on permissive geometric envelope and strict threshold 8 if connects
  import itertools
  for bits in itertools.product([0,1],repeat=6):
   u=a['base']+np.tensordot(bits,c,axes=1);s=''.join(map(str,bits))
   for p in [0,10,25]:
    v=u+p*a['desolvation_proxy'];rec=dict(state=s,penalty=p,site=float(v[seed]))
    for side,key in enumerate(['cyto','extra']):
     peak=minmax(v,mask,seed,side);rec[key+'_peak']=peak;rec[key+'_barrier']=peak-v[seed]
    stat.append(rec)
  # reconstruct minimax path via shortest graph under energy threshold, reference, for both sides
  for side,key in enumerate(['cyto','extra']):
   peak=minmax(U,mask,seed,side);mm=mask&(U<=peak+.02);ids=np.flatnonzero(mm);idmap=np.full(sh,-1,int);idmap.ravel()[ids]=np.arange(len(ids));rr=[];cc=[]
   for ax in range(3):
    i=[slice(None)]*3;j=i.copy();i[ax]=slice(0,-1);j[ax]=slice(1,None);v=idmap[tuple(i)];w=idmap[tuple(j)];ok=(v>=0)&(w>=0);rr.extend(v[ok]);cc.extend(w[ok])
   G=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(ids),len(ids))).tocsr();dist,prev=dijkstra(G,directed=False,indices=idmap[seed],return_predecessors=True);cap=np.flatnonzero(np.unravel_index(ids,sh)[2]==(0 if side==0 else sh[2]-1));end=cap[np.argmin(dist[cap])];route=[]
   while end>=0:route.append(ids[end]);end=prev[end]
   route=np.array(route[::-1]);ix=np.unravel_index(route,sh);near=tree.query(xyz[ix])[1];
   for k,(point,v,clear,ec,res) in enumerate(zip(xyz[ix],U[ix],cl[ix],enc[ix],a['atom_residues'][near])):paths.append(dict(side=key,step=k,x=point[0],y=point[1],z=point[2],U=v,clearance=clear,enclosure=ec,nearest_residue=res))
 print(name,'enc',enc[seed],[(r['enclosure'],r['cyto'],r['extra']) for r in rows if r['structure']==name],flush=True)
for data,n in [(rows,'enclosure'),(gates,'geometry_extended'),(coeffs,'proton_coefficients'),(stat,'MpsAB_minimax'),(paths,'MpsAB_paths')]:pd.DataFrame(data).to_csv(D/(n+'.csv'),index=False)
