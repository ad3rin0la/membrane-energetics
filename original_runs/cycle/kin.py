from core import *
from itertools import product
RT=.008314462618*353.15;FAR=96.48533212;ln10=np.log(10)
# full grid test relay primary to secondary at independent acid protonation states
xyz=np.stack(np.meshgrid(A['x'],A['y'],A['z'],indexing='ij'),-1);en=np.load(P/'MpsAB_enclosure.npy');mask=(A['clearance']>=1)&(A['hull_inset']>=2)&((en>=12)|(abs(xyz[...,2])>12));pidx=[];r=pd.read_csv(O/'relay_sites.csv').query('structure=="MpsAB"');
for p in r[['x','y','z']].values:pidx.append(tuple(int(np.argmin(abs(A[k]-v))) for k,v in zip('xyz',p)))
coeff=np.zeros((3,)+mask.shape)
for j,k in enumerate(r.site):coeff[j][mask]=energy(xyz[mask],C[keys.index(k):keys.index(k)+1],np.ones(1))
def peak(u,mask,s,t):
 lab,_=ndimage.label(mask,S);v=lab[s]
 if not v or lab[t]!=v:return np.nan
 lo=max(u[s],u[t]);hi=u[mask].max()
 for _ in range(20):
  mid=(lo+hi)/2;lab,_=ndimage.label(mask&(u<=mid),S);v=lab[s]
  if v and lab[t]==v:hi=mid
  else:lo=mid
 return hi
rs=[]
for bits in product([0,1],repeat=3):
 u=A['reference_energy']+np.tensordot(bits,coeff,axes=1);s,t=pidx[0],pidx[2];pk=peak(u,mask,s,t);rs.append([ ''.join(map(str,bits)),*[float(u[i]) for i in pidx],float(pk-u[s]),float(pk-u[t])])
pd.DataFrame(rs,columns=['state_E520_E371_D366','primary','secondary_E371','secondary_D366','forward_barrier','reverse_barrier']).to_csv(O/'relay_states.csv',index=False);print('RELAY STATES',rs,flush=True)
# ring 0 inward empty,1 Na bound,2 proton-loaded Na at primary,3 Na secondary proton-loaded,4 empty proton-loaded outward,5 inward proton-loaded
# energy calibration: reference pH7.5, Na activity1; offset hypothetical +20; apparent pKa E520 and second site as assumption.
ref=r.energy.values;cross=np.load(O/'relay_cross.npz')['cross'];uE=ref[0];uS=ref[2];uE_H=uE+cross[0,0];uS_H=uS+cross[2,0]
def cycle(n=2,ratio=20,ai=.05,ph=1,vol=-120,pka=4.4,second_pka=6.5,off=20,leak=0,gate=0):
 ao=ai*ratio;vi=vol/1000;hi=0;ho=RT*ln10*ph-FAR*vi # relative electrochem mu outside, pHin=7.5
 P=RT*ln10*((7.5-pka)+(n-1)*(7.5-second_pka));E=np.array([0,uE+off,P+uE_H+off,P+uS_H+off,P,P+3])
 # affinity offsets: uptake in, H uptake out, internal transfer, Na release out, reset, H release in
 dg=np.roll(E,-1)-E+np.array([-RT*np.log(ai),-n*ho,0,RT*np.log(ao)-FAR*vi,0,n*hi]);B=np.array([10,10,10,10,10,10.]);B[4]-=gate
 edges=[]
 for i in range(6):edges.append((i,(i+1)%6,dg[i],B[i],1.0))
 # parallel passive sodium exit from state1 to state0; leak conductance prefactor relative to ring
 if leak>0:edges.append((1,0,E[0]-E[1]+RT*np.log(ao)-FAR*vi,10,leak))
 Q=np.zeros((6,6));rr=[]
 for i,j,g,b,f in edges:
  kf=1e6*f*np.exp(-(b+max(g,0))/RT);kr=1e6*f*np.exp(-(b+max(-g,0))/RT);Q[i,j]+=kf;Q[j,i]+=kr;rr.append((i,j,kf,kr))
 Q-=np.diag(Q.sum(1));L=Q.T.copy();L[-1]=1;v=np.zeros(6);v[-1]=1;pop=np.linalg.solve(L,v);flux=np.array([pop[i]*kf-pop[j]*kr for i,j,kf,kr in rr]);J=flux[1:6].mean();Jleak=flux[6] if leak>0 else 0;JN=J+Jleak;JH=n*J;na=RT*np.log(ratio)-FAR*vi;h=-ho;eff=JN*na/(-JH*h) if JH*h<0 and JN*na>0 else np.nan;ent=-(JN*na+JH*h);return [dg.sum(),J,Jleak,JN,JH,eff,ent,*pop]
cols=['cycle_dG','productive_cycle','leak_flux','Na_out_flux','H_in_flux','efficiency','dissipation_kJ_mol_s']+[f'p{i}' for i in range(6)]
rows=[]
for n,rat,leak,pka in product([1,2,3],[1,5,10,20,50,100,200,500,1000,5000],[0,.001,.01,.1,1],[4.4,6.5]):rows.append([n,rat,leak,pka,*cycle(n,rat,leak=leak,pka=pka)])
res=pd.DataFrame(rows,columns=['n','ratio','leak_prefactor','pka_E520']+cols);res.to_csv(O/'cycle_sensitivity.csv',index=False);print('CYCLE',res.query('ratio==20 and pka_E520==4.4').to_string(index=False),flush=True)
# find actual net stall with leakage for n2
from scipy.optimize import brentq
for leak in [0,.001,.01,.1,1]:
 root=brentq(lambda logr:cycle(2,np.exp(logr),leak=leak)[3],-5,15);print('STALL',leak,np.exp(root),flush=True)
for n in [1,2,3]:
 print('THERMO',n,RT*np.log(20)-n*RT*ln10+(n-1)*FAR*(-.12),np.exp(n*ln10-(n-1)*FAR*(-.12)/RT),flush=True)
for g in [0,2,5,8]:print('CA gate',g,cycle(gate=g)[:7],flush=True)
