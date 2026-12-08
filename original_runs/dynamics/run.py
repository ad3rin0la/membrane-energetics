import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
import numpy as np,pandas as pd
from scipy import sparse,linalg
from scipy.spatial import cKDTree
from pathlib import Path
O=Path('/mnt/data/DAB_dynamics'); root=O.parent
z=np.load(root/'MpsAB_projected_green.npz'); x=z['CA_xyz']; w=z['water_xyz']; F=z['forces']; ids=z['residue_ids']; n=len(x); d=3*n; k0=10.; RT=.008314462618*353.15
K=sparse.load_npz(root/'MpsAB_Kdry.npz').tocsc(); Kw=sparse.load_npz(root/'MpsAB_Kwet.npz').tocsc()
md=dict(ALA=71.0788,ARG=156.1875,ASN=114.1038,ASP=115.0886,CYS=103.1388,GLU=129.1155,GLN=128.1307,GLY=57.0519,HIS=137.1411,ILE=113.1594,LEU=113.1594,LYS=128.1741,MET=131.1926,PHE=147.1766,PRO=97.1167,SER=87.0782,THR=101.1051,TRP=186.2132,TYR=163.1760,VAL=99.1326)
m=np.array([md[i.split(':')[-1]] for i in ids]); ix={':'.join(s.split(':')[:2]):i for i,s in enumerate(ids)}; tree=cKDTree(x)
A=K.toarray(); C=np.zeros((d,3*len(w))); W=np.zeros((3*len(w),3*len(w)))
for j,q in enumerate(w):
 for i in tree.query_ball_point(q,8):
  u=x[i]-q;u/=np.linalg.norm(u); B=np.outer(u,u); a=slice(3*i,3*i+3); b=slice(3*j,3*j+3); A[a,a]+=B; C[a,b]-=B; W[b,b]+=B
S=A-C@linalg.solve(W,C.T,assume_a='pos');print('Schur error',np.linalg.norm(S-Kw.toarray())/np.linalg.norm(S),flush=True)
Kfull=np.block([[A,C],[C.T,W]]); sparse.save_npz(O/'Kwet_full.npz',sparse.csr_matrix(Kfull)); del A,S
freq=np.unique(np.r_[0,np.geomspace(.0001,10,500),np.linspace(.01,3,300)]); times=np.unique(np.r_[np.linspace(0,20,201),np.linspace(21,200,180),np.geomspace(201,20000,150)])
mutations={19:['THR'],88:['LEU'],201:['PHE'],204:['MET'],268:['ARG'],275:['VAL'],277:['HIS'],289:['ARG'],403:['ALA'],448:['SER'],470:['SER'],612:['ASP','SER'],622:['CYS'],709:['LEU'],710:['MET'],736:['LEU'],740:['CYS','ARG'],743:['GLY'],768:['ARG'],788:['SER'],798:['LYS','GLU','ARG']}
Blist=[]; slices={}
for r in mutations:
 i=ix[f'A:{r}']; start=len(Blist)
 for j in tree.query_ball_point(x[i],8):
  if i==j:continue
  u=x[j]-x[i];u/=np.linalg.norm(u); f=np.zeros(d);f[3*i:3*i+3]=u/np.sqrt(2);f[3*j:3*j+3]=-u/np.sqrt(2);Blist.append(f)
 slices[r]=slice(start,len(Blist))
B=np.array(Blist).T

def eig(Kmat,mass,name):
 im=1/np.sqrt(np.repeat(mass/100,3)); D=Kmat*k0; D*=im[:,None];D*=im[None,:];ev,v=linalg.eigh(D,driver='evd',overwrite_a=True,check_finite=False); print(name,'eigen',ev[:10],ev[-1],flush=True); mask=ev>1e-9; return ev[mask],v[:,mask]*im[:,None]

def responses(ev,V,name):
 P=V[:d].T@F; L=V[:d].T@B; print(name,'freq quantiles',np.quantile(np.sqrt(ev)/(2*np.pi),[0,.01,.1,.5,.9,1]),flush=True)
 G0=P.T@(P/ev[:,None]); print(name,'static',np.linalg.norm(G0[:6,6:]),'ref',np.linalg.norm(z['G'+name][:6,6:])/k0,'error',np.linalg.norm(G0-z['G'+name]/k0)/np.linalg.norm(z['G'+name]/k0),flush=True)
 np.savez(O/(name+'_modes.npz'),omega2=ev,gate_modal=P,mode_vectors=V.astype('float32'))
 result={}; flat=(P[:,:,None]*P[:,None,:]).reshape(len(ev),144)
 for gamma in [.2,1.,5.]:
  om=2*np.pi*freq; H=1/(ev[:,None]-om[None,:]**2-1j*gamma*om[None,:]); G=(H.T@flat).reshape(-1,12,12); norm=np.linalg.norm(G[:,:6,6:],axis=(1,2)); result[gamma]=G
  pd.DataFrame({'frequency_THz':freq,'cross_norm':norm,'pair_real':G[:,1,11].real,'pair_imag':G[:,1,11].imag}).to_csv(O/f'{name}_frequency_gamma{gamma}.csv',index=False)
  print(name,'gamma',gamma,'peak',freq[norm.argmax()],norm.max(),'DC',norm[0],flush=True)
 a=.5;q=ev-a*a;h=np.empty((len(ev),len(times))); pos=q>0;b=np.sqrt(q[pos]);h[pos]=np.exp(-a*times)[None,:]*np.sin(b[:,None]*times)/b[:,None];b=np.sqrt(-q[~pos]);h[~pos]=(np.exp((-a+b[:,None])*times)-np.exp((-a-b[:,None])*times))/(2*b[:,None]); Gt=(h.T@flat).reshape(-1,12,12)
 np.savez_compressed(O/(name+'_responses.npz'),frequency=freq,time=times,Gt=Gt,**{f'G_{g}':val for g,val in result.items()}); cn=np.linalg.norm(Gt[:,:6,6:],axis=(1,2)); print(name,'impulse peak',times[cn.argmax()],cn.max(),'first 10%',times[np.where(cn>=.1*cn.max())[0][0]],flush=True)
 out=[]; curves=[]
 for r,sl in slices.items():
  T=(h.T@(L[:,sl,None]*P[:,None,:]).reshape(len(ev),-1)).reshape(len(times),-1,12); rp=np.sqrt(np.mean(T[:,:,:6]**2,axis=(1,2))); rd=np.sqrt(np.mean(T[:,:,6:]**2,axis=(1,2))); both=np.sqrt(rp*rd);out.append([r,times[both.argmax()],both.max(),rp.max(),rd.max(),np.sqrt(np.mean(both[times<=20]**2))]);curves.append(both)
 pd.DataFrame(out,columns=['residue','peak_ps','joint_peak','prox_peak','dist_peak','joint_rms_0_20ps']).to_csv(O/(name+'_suppressor_impulse.csv'),index=False);np.savez_compressed(O/(name+'_suppressor_curves.npz'),time=times,residue=list(slices),joint=curves)
 return P,result,Gt

ev0,V0=eig(K.toarray(),m,'dry'); P0,R0,T0=responses(ev0,V0,'dry'); del V0
ev,V=eig(Kfull,np.r_[m,np.full(len(w),18.01528)],'wet'); del Kfull
P,R,T=responses(ev,V,'wet')
for gamma in [.2,1.,5.]:
 gd=np.linalg.norm(R0[gamma][:,:6,6:],axis=(1,2));gw=np.linalg.norm(R[gamma][:,:6,6:],axis=(1,2));ratio=gw/gd; mask=(freq>=.001)&(freq<=3)&(gd>=.1*gd[0]);jj=np.where(mask)[0][np.argmax(ratio[mask])];print('GAIN',gamma,freq[jj],ratio[jj],gd[jj],gw[jj],flush=True)
rows=[];CtC=(C*k0).T@(C*k0);Z0=linalg.solve(W*k0,np.eye(len(W)))
for f in [0,.01,.05,.1,.25,.5,1,2,3,5,10]:
 om=2*np.pi*f; Wz=W*k0-(om**2+1j*om)*(18.01528/100)*np.eye(len(W)); Z=linalg.solve(Wz,np.eye(len(Wz))); diff=Z-Z0; norm=lambda a:np.sqrt(max(0,np.trace(a.conj().T@CtC@a@CtC).real));rows.append([f,norm(Z),norm(diff),norm(Z.imag)])
pd.DataFrame(rows,columns=['frequency_THz','Sigma_norm','Sigma_minus_DC_norm','imag_norm']).to_csv(O/'water_self_energy.csv',index=False)
rows=[]
for f in [0,.01,.05,.1,.25,.5,1,2,3]:
 omega=2*np.pi*f;H=1/(ev-omega**2-1j*omega); Y=V@(H[:,None]*P); G=P.T@(H[:,None]*P); base=np.linalg.norm(G[:6,6:])
 for r,aa in mutations.items():
  i=ix[f'A:{r}']; sl=slice(3*i,3*i+3); Ui=V[sl]; gii=(Ui*H)@Ui.T; yi=Y[sl];jj=np.array([j for j in tree.query_ball_point(x[i],12) if j!=i]);u=x[jj]-x[i];u/=np.linalg.norm(u,axis=1)[:,None];dy=np.einsum('ij,ijk->ik',u,Y[:d].reshape(-1,3,12)[jj]-Y[sl]); deriv=-k0*dy.T@dy
  for a in aa:
   dm=(md[a]-m[i])/100; delta=-(omega**2+1j*omega)*dm; Gnew=G-yi.T@linalg.solve(np.eye(3)+delta*gii,delta*yi); massgain=np.linalg.norm(Gnew[:6,6:])/base
   for stiff in [-.25,0,.25]:
    Gapprox=Gnew+stiff*deriv; rows.append([r,ids[i],a,f,stiff,massgain,np.linalg.norm(Gapprox[:6,6:])/base,np.linalg.norm(deriv[:6,6:])/base])
pd.DataFrame(rows,columns=['residue','WT','mutant','frequency_THz','relative_incident_spring_change','mass_only_gain','mass_plus_linear_stiffness_gain','stiffness_derivative_norm_relative']).to_csv(O/'mutation_frequency.csv',index=False)
print('DONE',flush=True)
