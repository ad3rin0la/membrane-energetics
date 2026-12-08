import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
import numpy as np,pandas as pd
from scipy import linalg
from scipy.spatial import cKDTree
from pathlib import Path
O=Path('/mnt/data/DAB_dynamics');z=np.load(O.parent/'MpsAB_projected_green.npz'); a=np.load(O/'wet_modes.npz');V=a['mode_vectors'].astype(float);ev=a['omega2'];P=a['gate_modal'];x=z['CA_xyz'];ids=z['residue_ids'];ix={':'.join(s.split(':')[:2]):i for i,s in enumerate(ids)};tree=cKDTree(x)
md=dict(ALA=71.0788,ARG=156.1875,ASN=114.1038,ASP=115.0886,CYS=103.1388,GLU=129.1155,GLN=128.1307,GLY=57.0519,HIS=137.1411,ILE=113.1594,LEU=113.1594,LYS=128.1741,MET=131.1926,PHE=147.1766,PRO=97.1167,SER=87.0782,THR=101.1051,TRP=186.2132,TYR=163.1760,VAL=99.1326)
muts=pd.read_csv(O/'mutation_frequency.csv')[['residue','WT','mutant']].drop_duplicates();B={}
for r in muts.residue.unique():
 i=ix[f'A:{r}'];j=np.array([k for k in tree.query_ball_point(x[i],12) if k!=i]);u=x[j]-x[i];u/=np.linalg.norm(u,axis=1)[:,None];Ui=V[3*i:3*i+3];vs=V[:3*len(x)].reshape(-1,3,len(ev));Bs=np.einsum('ij,ijk->ik',u,Ui[None,:,:]-vs[j]);B[r]=np.vstack([Ui,Bs])
rows=[]
for f in [0,.01,.05,.1,.25,.5,1,1.37,2,2.19,3]:
 om=2*np.pi*f;H=1/(ev-om*om-1j*om);G=P.T@(H[:,None]*P);base=np.linalg.norm(G[:6,6:]);
 for r,sub in muts.groupby('residue'):
  Q=B[r];Z=(Q*H)@Q.T;Y=(Q*H)@P;orig=sub.WT.iloc[0].split(':')[-1]
  for a in sub.mutant:
   dm=(md[a]-md[orig])/100
   for stiff in [-.25,0,.25]:
    dd=np.r_[np.repeat(-(om*om+1j*om)*dm,3),np.repeat(10*stiff,len(Q)-3)]; Gn=G-Y.T@linalg.solve(np.eye(len(dd))+dd[:,None]*Z,dd[:,None]*Y,assume_a='gen'); rows.append([r,orig,a,f,stiff,np.linalg.norm(Gn[:6,6:])/base])
pd.DataFrame(rows,columns=['residue','WT','mutant','frequency_THz','relative_incident_spring_change','exact_constrained_gain']).to_csv(O/'mutation_exact.csv',index=False)
print('DONE')
