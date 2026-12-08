import os
os.environ['OPENBLAS_NUM_THREADS']='4'
import numpy as np,pandas as pd,gemmi,re
from scipy import sparse,linalg,ndimage
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from pathlib import Path
P=Path('/tmp/na/DAB_Na_fields'); O=Path('/mnt/data/DAB_cycle_analysis');M=Path('/tmp/mech');D=Path('/tmp/dyn'); Z=np.load(M/'MpsAB_projected_green.npz');x=Z['CA_xyz'];F=Z['forces'];ids=Z['residue_ids'];idx={s.rsplit(':',1)[0]:i for i,s in enumerate(ids)};d=x.size;S=ndimage.generate_binary_structure(3,1)
rows=[];ss=[]
for file in sorted(P.glob('*.npz')):
 a=np.load(file);seed=tuple(a['site_index']);en=np.load(P/(file.stem+'_enclosure.npy'));zz=a['z'][None,None,:];cl=a['clearance'];hi=a['hull_inset'];coef=a['proton_coeff'];base=a['base'];ref=base+coef[4]+coef[5];active=np.any(coef!=0,axis=(1,2,3))
 for probe in [.6,.8,1,1.2]:
  for e in [0,12,14]:
   mask=(cl>=probe)&(hi>=2)&((en>=e)|(abs(zz)>12));lab,_=ndimage.label(mask,S);v=lab[seed];c=(lab==v)&(v>0);rows.append([file.stem,probe,e,int(mask.sum()),int(c.sum()),bool(c[:,:,0].any()),bool(c[:,:,-1].any()),float(ref[seed])])
 for i in range(64):
  b=np.array(list(map(int,format(i,'06b'))));
  if np.any(b[~active]):continue
  ss.append([file.stem,format(i,'06b'),float(base[seed]+b@coef[(slice(None),)+seed])])
audit=pd.DataFrame(rows,columns='structure probe enclosure accessible component cyto extra site_energy'.split());audit.to_csv(O/'field_audit.csv',index=False);pd.DataFrame(ss,columns=['structure','state','energy']).to_csv(O/'states_recomputed.csv',index=False);print(audit.query('probe==1 and enclosure==12').to_string(index=False),flush=True)
names={'ASP':['OD1','OD2'],'GLU':['OE1','OE2'],'LYS':['NZ'],'ARG':['NH1','NH2'],'HIS':['ND1','NE2']};target=['A:520','B:417','B:310','B:232','B:281','B:318'];files={'MpsAB':next(Path('/mnt/data').glob('Mps*.pdb')),'Mrp_7QRU':Path('/mnt/data/7qru.cif')}
def centers(name):
 a=np.load(P/(name+'.npz'));C=[];Q=[];keys=[]
 for ch in gemmi.read_structure(str(files[name]))[0]:
  for r in ch:
   k=f'{ch.name}:{r.seqid.num}'
   if not r.find_atom('CA','*') or r.name not in names or (r.name=='HIS' and (name!='MpsAB' or k not in target)):continue
   ps=[np.array([v.pos.x,v.pos.y,v.pos.z]) for v in r if v.name in names[r.name]]
   if not ps:continue
   C.append((np.mean(ps,0)@a['alignment_rotation']+a['alignment_translation']-a['membrane_center'])@a['membrane_frame']);Q.append(-1 if r.name in ['ASP','GLU'] else 0 if r.name=='HIS' else 1);keys.append(k)
 return a,np.array(C),np.array(Q),keys
def energy(p,c,q):
 r=np.maximum(cdist(p,c),.5);return (1389.354576/20*np.exp(-r/8)/r)@q
relay=[]
for name,sites in [('Mrp_7QRU',['F:38','A:687','D:137','A:780']),('MpsAB',['A:520','B:371','B:366'])]:
 a,c,q,k=centers(name);g=np.stack(np.meshgrid(a['x'],a['y'],a['z'],indexing='ij'),-1);mask=a['valid']&(a['clearance']>=1)&(a['hull_inset']>=2);xyz=g[mask];u=a['reference_energy'][mask];chosen=[]
 for j in sites:
  ix=k.index(j);dist=np.linalg.norm(xyz-c[ix],axis=1);ok=(dist>=2.3)&(dist<=3.6)
  if not ok.any():relay.append([name,j,0,*([np.nan]*6)]);chosen.append(None);continue
  ii=np.flatnonzero(ok)[np.argmin(u[ok])];p=xyz[ii];du=energy(p[None],c[ix:ix+1],np.ones(1))[0];relay.append([name,j,int(ok.sum()),*p,float(u[ii]),float(dist[ii]),float(du)]);chosen.append(p)
 for i in range(len(chosen)-1):
  if chosen[i] is not None and chosen[i+1] is not None:print('relay distance',name,sites[i],sites[i+1],np.linalg.norm(chosen[i]-chosen[i+1]),flush=True)
r=pd.DataFrame(relay,columns='structure site points x y z energy distance protonation_penalty'.split());r.to_csv(O/'relay_sites.csv',index=False);print(r.to_string(index=False),flush=True)
A,C,Q,keys=centers('MpsAB');seed=tuple(A['site_index']);print('field check',energy(A['site'][None],C,Q),A['reference_energy'][seed]);
# local relay electrostatics cross matrix, protonation of acids
r=r.query('structure=="MpsAB"').dropna();p=r[['x','y','z']].values;c=C[[keys.index(k) for k in r.site]];cross=np.column_stack([energy(p,c[j:j+1],np.ones(1)) for j in range(len(c))]);print('cross',cross);np.savez(O/'relay_cross.npz',sites=r.site.to_numpy(dtype=str),cross=cross,reference=r.energy.values)
