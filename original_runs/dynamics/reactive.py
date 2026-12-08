import os
os.environ['OPENBLAS_NUM_THREADS']='4'
import numpy as np,pandas as pd,gemmi,glob
from scipy import sparse,linalg,special
from pathlib import Path
O=Path('/mnt/data/DAB_dynamics'); z=np.load(O.parent/'MpsAB_projected_green.npz'); ids=z['residue_ids']; ix={':'.join(s.split(':')[:2]):i for i,s in enumerate(ids)}; F=z['forces']; d=len(F); RT=.008314462618*353.15
s=gemmi.read_structure(glob.glob('/mnt/data/Mps*.pdb')[0])[0]
def atom(c,r,a):return np.array(list(next(rr for rr in s[c] if rr.seqid.num==r).find_atom(a,'*').pos))
E=np.mean([atom('A',520,a) for a in ['OE1','OE2']],axis=0); H=np.mean([atom('B',417,a) for a in ['ND1','NE2']],axis=0); EO=atom('A',520,'OE1'); HN=atom('B',417,'NE2'); W=np.array([-11.707,-26.968,-21.012]); Na=np.array([-13.51,-27.23,-18.78]); aidx=ix['A:520']; bidx=ix['B:417']; xx=np.linspace(0,2,2001); th=np.linspace(0,1,501)
J=lambda a,b: 1389.35/20*np.exp(-np.linalg.norm(a-b)/8)/np.linalg.norm(a-b)
# relative displacements; local candidate water follows midpoint, sodium follows glutamate, not independently solved
# perturbations to local Coulomb endpoint energies, baseline reference from prior calculation

def geom(q):
 a,b=q.reshape(2,3); return E+a,H+b,EO+a,HN+b,W+(a+b)/2,Na+a

def local(q,N):
 e,h,eo,hn,w,na=geom(q); en=np.array([0.,-J(e,w),-J(e,h)])
 if N:en+=np.array([0.,J(na,w)-J(na,e),J(na,h)-J(na,e)])
 return en

def unit(v):return v/np.linalg.norm(v)
# rotate a three-site water dipole in plane of two polar targets

def rot_energy(q,N):
 e,h,eo,hn,w,na=geom(q); a=unit(eo-w);b=unit(hn-w); angle=np.arccos(np.clip(a@b,-1,1)); axis=unit(np.cross(a,b)); v=np.cross(axis,a); bis=np.cos(th[:,None]*angle)*a+np.sin(th[:,None]*angle)*v; side=np.cross(axis,bis); half=np.deg2rad(104.52/2); hp=w+.9572*(np.cos(half)*bis+np.sin(half)*side); hm=w+.9572*(np.cos(half)*bis-np.sin(half)*side)
 ans=np.zeros(len(th));
 for r,charge in [(e,-1),(h,1)]+([(na,1)] if N else []):
  for ar,qw in [(w,-.834),(hp,.417),(hm,.417)]:
   rr=np.linalg.norm(ar-r,axis=-1);ans+=charge*qw*1389.35/20*np.exp(-rr/8)/rr
 return ans-ans[0]

def eval_model(q,N,beta=1.):
 e,h,eo,hn,w,na=geom(q); baseline=np.array([26.416,50.856,0.]) if N==0 else np.array([38.527,59.948,0.]); di=baseline+local(q,N)-local(np.zeros(6),N); ve=10*np.exp(-beta*(np.linalg.norm(eo-w)-np.linalg.norm(EO-W))); vh=10*np.exp(-beta*(np.linalg.norm(hn-w)-np.linalg.norm(HN-W)))
 mat=np.zeros((len(xx),3,3));mat[:,range(3),range(3)]=di+80*(xx[:,None]-np.arange(3))**2;mat[:,0,1]=mat[:,1,0]=-ve;mat[:,1,2]=mat[:,2,1]=-vh; es,v=np.linalg.eigh(mat);y=es[:,0]; i0=np.argmin(y[:350]);i1=1650+np.argmin(y[1650:]); j=i0+np.argmax(y[i0:i1+1]); ww=v[j,:,0]**2; base_rot=10*np.sin(np.pi*th)**2+rot_energy(q,N); reset=base_rot.max();return np.r_[y[j]-y[i0],y[j]-y[i1],reset,ww,ve,vh,y[i1]-y[i0]]
zero=np.zeros(6); grad={}; base={}; names=['forward','reverse','reset','w_E','w_W','w_H','V_EW','V_WH','reaction']
for N in [0,1]:
 base[N]=eval_model(zero,N); eps=1e-4; g=np.stack([(eval_model(eps*np.eye(6)[j],N)-eval_model(-eps*np.eye(6)[j],N))/(2*eps) for j in range(6)],axis=1);grad[N]=g; print('EVB',N,dict(zip(names,base[N])), 'gradient norms',np.linalg.norm(g,axis=1),flush=True)
pd.DataFrame([[N,name,base[N][i],*grad[N][i]] for N in [0,1] for i,name in enumerate(names)],columns=['Na','quantity','base','dE_x','dE_y','dE_z','dH_x','dH_y','dH_z']).to_csv(O/'EVB_gradients.csv',index=False)
# drive along prior H616-D426 force dipole, normalize amplitude 100 kJ/mol/A; all modes, linearized response
rows=[]; modes=[]; ts=[]
for name in ['dry','wet']:
 data=np.load(O/(name+'_modes.npz')); ev=data['omega2']; V=data['mode_vectors'].astype(float); P=data['gate_modal']; localV=V[np.r_[3*aidx:3*aidx+3,3*bidx:3*bidx+3]]; Famp=100; fs=[.05,.1,.5,1.,1.36,1.37,2.,2.19,2.89,3.];
 for N in [0,1]:
  g=grad[N]; modal=g@localV; weights=modal*P[:,1];
  for k in np.argsort(abs(weights[0]/ev))[-10:][::-1]:modes.append([name,N,k+1,np.sqrt(ev[k])/(2*np.pi),weights[0,k],weights[0,k]/ev[k],weights[2,k]/ev[k]])
  for gamma in [.2,1.,5.]:
   for f in fs:
    omega=2*np.pi*f; G=1/(ev-omega**2-1j*gamma*omega); response=Famp*(weights@G); dq=Famp*(localV@(P[:,1]*G)); phase=np.linspace(0,2*np.pi,361); delta=np.real(response[:,None]*np.exp(-1j*phase)); br=base[N][:3,None]+delta[:3]; # rate factors relative to no-drive, commitment uses equal prefactors
    commit=1/(1+np.exp((br[2]-br[1])/RT)); c0=1/(1+np.exp((base[N][2]-base[N][1])/RT)); productive=np.mean(np.exp(-delta[0]/RT)*commit)/c0
    rows.append([name,N,gamma,f,np.linalg.norm(dq),abs(response[0]),abs(response[1]),abs(response[2]),abs(response[4]),abs(response[6]),abs(response[7]),special.i0(abs(response[0])/RT),special.i0(abs(response[1])/RT),special.i0(abs(response[2])/RT),c0,productive,np.angle(response[0],deg=True)])
  # impulse J=100 kJ mol^-1 A^-1 ps, exact kernel, first 20ps
  t=np.linspace(0,20,401); q=ev-.25; hh=np.zeros((len(ev),len(t)));pos=q>0;b=np.sqrt(q[pos]);hh[pos]=np.exp(-.5*t)*np.sin(b[:,None]*t)/b[:,None];b=np.sqrt(-q[~pos]);hh[~pos]=(np.exp((-0.5+b[:,None])*t)-np.exp((-0.5-b[:,None])*t))/(2*b[:,None]); db=100*weights@hh
  for k,tt in enumerate(t):ts.append([name,N,tt,*db[:3,k],db[4,k],np.exp(-db[0,k]/RT)])
pd.DataFrame(rows,columns=['state','Na','gamma_ps_inv','frequency_THz','local_displacement_norm_A','forward_barrier_amplitude','reverse_barrier_amplitude','reset_barrier_amplitude','water_weight_amplitude','V_EW_amplitude','V_WH_amplitude','mean_forward_rate_ratio','mean_reverse_rate_ratio','mean_reset_rate_ratio','baseline_commit','productive_rate_ratio','forward_phase_deg']).to_csv(O/'reactive_frequency.csv',index=False)
pd.DataFrame(modes,columns=['state','Na','mode','frequency_THz','forward_residue','forward_static_contribution','reset_static_contribution']).to_csv(O/'reactive_modes.csv',index=False)
pd.DataFrame(ts,columns=['state','Na','time_ps','forward_barrier_shift','reverse_barrier_shift','reset_barrier_shift','water_weight_shift','forward_rate_ratio']).to_csv(O/'reactive_impulse.csv',index=False)
# correct water self-energy computation by direct symmetric gram square-root, explicitly complex general inverse
K=sparse.load_npz(O/'Kwet_full.npz');C=K[:d,d:].toarray()*10;Wm=K[d:,d:].toarray()*10;ev,u=np.linalg.eigh(C.T@C);L=(u*np.sqrt(np.maximum(ev,0)))@u.T;Z0=np.linalg.inv(Wm);rr=[]
for f in [0,.01,.05,.1,.25,.5,1,2,3,5,10]:
 om=2*np.pi*f;Z=np.linalg.inv(Wm-(om**2+1j*om)*18.01528/100*np.eye(len(Wm)));a=L@Z@L;rr.append([f,np.linalg.norm(a),np.linalg.norm(L@(Z-Z0)@L),np.linalg.norm(a.imag)])
pd.DataFrame(rr,columns=['frequency_THz','Sigma_norm','Sigma_minus_DC_norm','imag_norm']).to_csv(O/'water_self_energy.csv',index=False)
print('DONE reactive',flush=True)
