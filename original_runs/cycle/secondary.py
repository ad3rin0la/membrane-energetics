import numpy as np,pandas as pd
from scipy.optimize import brentq
from pathlib import Path
O=Path('/mnt/data/DAB_cycle_analysis');r=pd.read_csv(O/'relay_states.csv',dtype={'state_E520_E371_D366':str}).set_index('state_E520_E371_D366');RT=.008314462618*353.15;F=96.48533212;ln10=np.log(10)
def run(n=2,ratio=20,leak=0,pka=4.4,pka366=4.,pka371=4.4):
 # exactly n protons loaded in state 2; reposition existing protons at secondary acidic site in state 4
 ai=.05;ao=ai*ratio;vi=-.12;ho=RT*ln10-F*vi;P=RT*ln10*((7.5-pka)+(n-1)*(7.5-6.5));P2=RT*ln10*((7.5-pka366)+(7.5-pka371 if n>=2 else 0)+max(n-2,0)*(7.5-6.5));b='011' if n>=2 else '001';off=20
 E=np.array([0,r.loc['000','primary']+off,P+r.loc['100','primary']+off,P+r.loc['100','secondary_D366']+off,P2+r.loc[b,'secondary_D366']+off,P2,P+3]);dg=np.roll(E,-1)-E+np.array([-RT*np.log(ai),-n*ho,0,0,RT*np.log(ao)-F*vi,0,0]);edges=[(i,(i+1)%7,g,1.) for i,g in enumerate(dg)]
 if leak:edges.append((1,0,E[0]-E[1]+RT*np.log(ao)-F*vi,leak))
 Q=np.zeros((7,7));rr=[]
 for i,j,g,f in edges:
  kf=1e6*f*np.exp(-(10+max(g,0))/RT);kr=1e6*f*np.exp(-(10+max(-g,0))/RT);Q[i,j]+=kf;Q[j,i]+=kr;rr.append((i,j,kf,kr))
 Q-=np.diag(Q.sum(1));A=Q.T.copy();A[-1]=1;y=np.zeros(7);y[-1]=1;p=np.linalg.solve(A,y);flux=np.array([p[i]*kf-p[j]*kr for i,j,kf,kr in rr]);J=flux[1:7].mean();L=flux[7] if leak else 0;JN=J+L;eta=JN*(RT*np.log(ratio)-F*vi)/(n*J*ho) if JN>0 and J>0 else np.nan;return [dg.sum(),J,L,JN,n*J,eta,*p]
rows=[]
for n in [1,2,3]:
 for pka in [4.4,6.5]:
  for leak in [0,.0001,.001,.01,.1]:
   for rat in [1,10,20,100,1000]:rows.append([n,pka,leak,rat,*run(n,rat,leak,pka)])
df=pd.DataFrame(rows,columns=['n','pka_E520','leak','ratio','cycle_dG','J_cycle','J_leak','J_Na','J_H','eta']+[f'p{i}' for i in range(7)]);df.to_csv(O/'secondary_protonation_cycle.csv',index=False);print(df.query('ratio==20 and pka_E520==4.4 and leak in [0,0.001]').to_string(index=False));
for n in [2,3]:
 print('critical leakage seven-state',n,np.exp(brentq(lambda l:run(n,20,np.exp(l))[3],-30,5)))
