from core import *
from scipy.spatial import ConvexHull
from scipy.ndimage import label
# recompute full geometry, hull and enclosure after deformation; use mode 75 from preceding computation
md=dict(ALA=71.0788,ARG=156.1875,ASN=114.1038,ASP=115.0886,CYS=103.1388,GLU=129.1155,GLN=128.1307,GLY=57.0519,HIS=137.1411,ILE=113.1594,LEU=113.1594,LYS=128.1741,MET=131.1926,PHE=147.1766,PRO=97.1167,SER=87.0782,THR=101.1051,TRP=186.2132,TYR=163.1760,VAL=99.1326);m=np.array([md[s.split(':')[-1]] for s in ids]);mass=np.r_[m,np.full(len(Z['water_xyz']),18.01528)];im=1/np.sqrt(np.repeat(mass/100,3));K=sparse.load_npz(D/'Kwet_full.npz').toarray();K*=10;K*=im[:,None];K*=im[None,:];ev,V=linalg.eigh(K,subset_by_index=[80,80],driver='evr',check_finite=False);del K;v=(V[:,0]*im)[:d].reshape(-1,3);tm=np.array([s.startswith('B:') for s in ids]);v/=np.sqrt(np.mean(np.sum(v[tm]**2,axis=1)));# eigenvector sign arbitrary align to earlier result where site clearance increases in positive phase (store both signs)
grid=np.stack(np.meshgrid(A['x'],A['y'],A['z'],indexing='ij'),-1);pts=grid.reshape(-1,3);shape=grid.shape[:-1];atomxyz=A['protein_coords'];rad=A['protein_radii'];atomidx=np.array([idx[re.sub('[A-Z]{3}','',s)] for s in A['atom_residues']]);cidx=np.array([idx[k] for k in keys]);frame=A['alignment_rotation']@A['membrane_frame'];Qe=Q.copy();Qe[keys.index('A:520')]+=1
print('mode',np.sqrt(ev)/(2*np.pi),flush=True)
def minimax(u,mask,side):
 l,_=label(mask,S);j=l[seed];cap=0 if side==0 else -1
 if not j or not np.any(l[:,:,cap]==j):return np.nan
 lo=float(u[seed]);hi=float(u[mask].max());
 for _ in range(17):
  mid=(lo+hi)/2;lab,_=label(mask&(u<=mid),S);vv=lab[seed];
  if vv and (lab[:,:,cap]==vv).any():hi=mid
  else:lo=mid
 return hi-float(u[seed])
rows=[]
for amp in [-.5,-.25,-.1,0,.1,.25,.5]:
 dp=amp*v@frame;ap=atomxyz+dp[atomidx];c=C+dp[cidx];tree=cKDTree(ap);dt,ii=tree.query(pts,k=12,workers=4);cl=(dt-rad[ii]).min(axis=1).reshape(shape);del dt,ii
 slab=ap[abs(ap[:,2])<=15];eq=ConvexHull(slab[:,:2]).equations;h=-(pts[:,:2]@eq[:,:2].T+eq[:,2]).max(axis=1).reshape(shape);base=(cl>=1)&(h>=2);pp=grid[base];ee=np.zeros(len(pp),int)
 for th in np.arange(16)*2*np.pi/16:
  p=pp[:,None,:]+np.array([2,4,6,8,10])[None,:,None]*np.array([np.cos(th),np.sin(th),0]);dd,jj=tree.query(p.reshape(-1,3),k=3,workers=4);ee+=((dd-rad[jj]).min(1).reshape(-1,5)<.5).any(1)
 en=np.zeros(shape,int);en[base]=ee;U=np.full(shape,np.inf);U[base]=energy(pp,c,Q);UH=U.copy();UH[base]=energy(pp,c,Qe)
 for e in [12,14]:
  mask=base&((en>=e)|(abs(grid[...,2])>12))
  for st,u in [('ref',U),('E520H',UH)]:rows.append([float(np.sqrt(ev[0])/(2*np.pi)),amp,float(np.linalg.norm(dp,axis=1).max()),e,st,float(cl[seed]),minimax(u,mask,0),minimax(u,mask,1)])
 print('refine',rows[-4:],flush=True)
pd.DataFrame(rows,columns='frequency tm_rms_signed max_displacement enclosure state seed_clearance cyto_barrier extra_barrier'.split()).to_csv(O/'conformations_refined.csv',index=False)
