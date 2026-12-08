exec(open('/mnt/data/DAB_Na_fields/setupna.py').read().split('for name,f in files.items():')[0])
from scipy.spatial import ConvexHull
from scipy.ndimage import label,generate_binary_structure
import itertools,pandas as pd,time
S=generate_binary_structure(3,1);refna=(np.array([-13.51,-27.23,-18.78])-cen)@F
summary=[];states=[];maps=[];slices=[]
names={'ASP':['OD1','OD2'],'GLU':['OE1','OE2'],'LYS':['NZ'],'ARG':['NH1','NH2'],'HIS':['ND1','NE2']};rad={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'P':1.8}
def center(r):
 p=[coord(a) for a in r if a.name in names.get(r.name,[])];return np.mean(p,0) if p else None
def component(mask,seed):
 labs,_=label(mask,S);i=labs[seed];return labs==i if i else np.zeros(mask.shape,bool)
def reach(mask,seed):
 c=component(mask,seed);return [bool(c[:,:,0].any()),bool(c[:,:,-1].any())]
def span(mask):
 l,_=label(mask,S);return len((set(np.unique(l[:,:,0]))&set(np.unique(l[:,:,-1])))-{0})
for name,f in files.items():
 start=time.time();r,w=load(f)
 if name=='Mrp_6Z16':r={k:v for k,v in r.items() if k[0] in 'ABCDEFG'}
 ch='A' if name.startswith('Mrp') else 'B';mp=align(m,'B',r,ch);p=np.array([ca(m[a]) for a in mp]);q=np.array([ca(r[b]) for b in mp.values()]);keep=np.ones(len(p),bool)
 for cut in [12,8,5,4,3.5]:
  R,t=fit(q[keep],p[keep]);d=np.linalg.norm(q@R+t-p,axis=1);keep=d<cut
 def tr(x):return (x@R+t-cen)@F
 target=([('A',520),('B',417)] if name=='MpsAB' else [('A',444),('B',450)] if name.startswith('DAB2') else [None,None])+[mp.get(('B',a)) for a in [310,232,281,318]]
 for pos,k in zip(['E520','H417','H310','H232','K281','K318'],target):maps.append(dict(structure=name,MpsAB=pos,mapped='' if k is None else f'{k[0]}:{r[k].name}{k[1]}'))
 atoms=[];radii=[];ares=[]
 for k,res in r.items():
  aa={}
  for a in res:
   if a.element.name=='H':continue
   if a.name not in aa or a.occ>aa[a.name].occ:aa[a.name]=a
  for a in aa.values():atoms.append(tr(coord(a)));radii.append(rad.get(a.element.name,1.7));ares.append(f'{k[0]}:{res.name}{k[1]}')
 atoms=np.array(atoms);radii=np.array(radii)
 slab=atoms[abs(atoms[:,2])<=15];hull=ConvexHull(slab[:,:2]);low=np.floor(slab[:,:2].min(0));high=np.ceil(slab[:,:2].max(0));axes=[np.arange(low[i],high[i]+.01,1.) for i in range(2)]+[np.arange(-20.,20.01,1.)];grid=np.stack(np.meshgrid(*axes,indexing='ij'),-1);shape=grid.shape[:-1];pts=grid.reshape(-1,3)
 eq=hull.equations;inside=-(pts[:,:2]@eq[:,:2].T+eq[:,2]).max(axis=1).reshape(shape)
 dist,idx=cKDTree(atoms).query(pts,k=12,workers=4);clear=(dist-radii[idx]).min(axis=1).reshape(shape);del dist,idx
 c=[];qv=[];keys=[]
 for k,res in r.items():
  if res.name not in names or (res.name=='HIS' and k not in target):continue
  p0=center(res)
  if p0 is None:continue
  keys.append(k);c.append(tr(p0));qv.append(-1 if res.name in ('ASP','GLU') else (0 if k in target else 1))
 c=np.array(c);qv=np.array(qv);field=np.zeros(len(pts));valid=(inside.ravel()>=0)&(clear.ravel()>=.5);ip=np.flatnonzero(valid)
 for i in range(0,len(ip),4096):
  ix=ip[i:i+4096];dd=cdist(pts[ix],c);field[ix]=(1389.354576/20*np.exp(-dd/8)/np.maximum(dd,.5))@qv
 coef=np.zeros((6,len(pts)),np.float32)
 for j,k in enumerate(target):
  if k is None or k not in keys:continue
  dd=np.linalg.norm(pts[ip]-c[keys.index(k)],axis=1);coef[j,ip]=1389.354576/20*np.exp(-dd/8)/np.maximum(dd,.5)
 field=field.reshape(shape);coef=coef.reshape((6,)+shape);mask=(inside>=2)&(clear>=1.)
 if name.startswith('Mrp'):
  kk=('A',687) if name=='Mrp_7QRU' else align(load(files['Mrp_7QRU'])[0],'A',r,'A').get(('A',687));cc=tr(center(r[kk])) if kk and center(r[kk]) is not None else refna;ds=np.linalg.norm(pts-cc,axis=1);score=abs(ds-2.7);score[ds>5]=1e6;site_label=str(kk)
 else:score=np.linalg.norm(pts-refna,axis=1);site_label='aligned Mps Na candidate'
 score[~mask.ravel()]=1e6;si=np.argmin(score);seed=np.unravel_index(si,shape);site=pts[si];sitedist=float(np.linalg.norm(site-refna))
 for inset in [0,2,4]:
  for pr in [.8,1.,1.2]:
   mm=(inside>=inset)&(clear>=pr);re=reach(mm,seed);summary.append(dict(structure=name,inset=inset,probe=pr,accessible_voxels=int(mm.sum()),site_x=site[0],site_y=site[1],site_z=site[2],site_dist_to_mps=sitedist,site_clearance=float(clear[seed]),site=site_label,cyto_connected=re[0],extra_connected=re[1],spanning_components=span(mm)))
 smask=mask&(np.linalg.norm(grid-site,axis=-1)<=4);core=mask&(abs(grid[...,2])<=15);reached=reach(mask,seed);comp=component(mask,seed);penalty=np.exp(-np.maximum(clear-1.,0)/1.5)*np.clip((20-abs(grid[...,2]))/5,0,1);active=[j for j,k in enumerate(target) if k is not None and k in keys]
 for bits in itertools.product([0,1],repeat=len(active)):
  bv=np.zeros(6,dtype=int);bv[active]=bits;U=field.copy()
  for j in active:
   if bv[j]:U+=coef[j]
  st=''.join(str(bv[j]) if j in active else '-' for j in range(6));states.append(dict(structure=name,state=st,site_energy=float(U[seed]),local_min=float(U[smask].min()),core_min=float(U[core].min()),core_median=float(np.median(U[core])),core_p05=float(np.quantile(U[core],.05))))
 ref=field+coef[4]+coef[5]
 for z in range(shape[2]):
  mm=mask[:,:,z];u=ref[:,:,z];slices.append(dict(structure=name,z=axes[2][z],accessible=int(mm.sum()),min=float(u[mm].min()) if mm.any() else np.nan,median=float(np.median(u[mm])) if mm.any() else np.nan,component_voxels=int(comp[:,:,z].sum())))
 np.savez_compressed(out/(name+'.npz'),x=axes[0],y=axes[1],z=axes[2],clearance=clear.astype('f4'),hull_inset=inside.astype('f4'),base=field.astype('f4'),proton_coeff=coef,valid=valid.reshape(shape),reference_energy=ref.astype('f4'),site_index=seed,site=site,membrane_frame=F,membrane_center=cen,alignment_rotation=R,alignment_translation=t,water_coords=tr(w),desolvation_proxy=penalty.astype('f4'),target=np.array([str(k) for k in target]),protein_coords=atoms.astype('f4'),protein_radii=radii.astype('f4'),atom_residues=np.array(ares))
 print(name,'shape',shape,'site',site,'clear',clear[seed],'reach',reached,'span',span(mask),'states',2**len(active),'Uref',ref[seed],'site_dist',sitedist,'sec',time.time()-start,flush=True)
 for v,n in [(summary,'geometry'),(states,'protonation_states'),(maps,'mapping'),(slices,'slices')]:pd.DataFrame(v).to_csv(out/(n+'.csv'),index=False)
