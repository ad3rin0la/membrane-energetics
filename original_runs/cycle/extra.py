from kin import *
rows=[]
for bits in product([0,1],repeat=3):
 u=A['reference_energy']+np.tensordot(bits,coeff,axes=1);s=pidx[2];lab,_=ndimage.label(mask,S);j=lab[s];cap=-1
 if not j or not np.any(lab[:,:,cap]==j):pk=np.nan
 else:
  lo=float(u[s]);pk=float(u[mask].max())
  for _ in range(20):
   mid=(lo+pk)/2;lab,_=ndimage.label(mask&(u<=mid),S);v=lab[s]
   if v and (lab[:,:,cap]==v).any():pk=mid
   else:lo=mid
 rows.append([''.join(map(str,bits)),float(u[s]),float(pk-u[s]),float(pk)])
pd.DataFrame(rows,columns=['state','secondary_energy','secondary_to_extra_barrier','path_peak']).to_csv(O/'relay_release.csv',index=False);print('RELEASE',rows)
for pka in [4.4,6.5]:
 for n in [2,3]:
  root=brentq(lambda l:cycle(n,20,leak=np.exp(l),pka=pka)[3],-25,5);print('critical leak',pka,n,np.exp(root))
# dense thermodynamic grid
rows=[]
for n,ph,v,rat in product([1,2,3],[.5,1,1.5,2],[-60,-120,-180],[20,100,1000]):
 na=RT*np.log(rat)-FAR*v/1000;h=-RT*ln10*ph+FAR*v/1000;dg=na+n*h;stall=np.exp(n*ln10*ph-(n-1)*FAR*v/1000/RT);eff=na/(-n*h) if dg<0 else np.nan;rows.append([n,ph,v,rat,dg,stall,eff])
pd.DataFrame(rows,columns=['n','delta_pH','voltage_mV','ratio','cycle_dG','stall_ratio','tight_coupling_efficiency']).to_csv(O/'thermo_sensitivity.csv',index=False)
