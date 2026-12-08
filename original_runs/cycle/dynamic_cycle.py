from core import *
grid=np.stack(np.meshgrid(A['x'],A['y'],A['z'],indexing='ij'),-1);pts=grid.reshape(-1,3);shape=grid.shape[:-1];en=np.load(P/'MpsAB_enclosure.npy');atomxyz=A['protein_coords'];rad=A['protein_radii'];atomidx=np.array([idx[re.sub('[A-Z]{3}','',s)] for s in A['atom_residues']]);cidx=np.array([idx[k] for k in keys]);frame=A['alignment_rotation']@A['membrane_frame'];paths=pd.read_csv(P/'MpsAB_paths_enclosed.csv');paths=paths[paths.enclosure_threshold==12];routepts=[g[['x','y','z']].values for _,g in paths.groupby('side')];refpts=np.vstack([p[np.argmax(energy(p,C,Q))] for p in routepts]);print('peaks',refpts,flush=True)
def grad(p,c,q):
 delta=p-c;r=np.linalg.norm(delta,axis=1);fac=1389.354576/20*np.exp(-r/8)*(1/r**2+1/(8*r))/r*q;v=delta*fac[:,None];out=np.zeros_like(x);np.add.at(out,cidx,v@frame.T);return out.ravel()
Qe=Q.copy();Qe[keys.index('A:520')]+=1;both=np.column_stack([grad(p,C,q)-grad(A['site'],C,q) for q in [Q,Qe] for p in refpts]);md=dict(ALA=71.0788,ARG=156.1875,ASN=114.1038,ASP=115.0886,CYS=103.1388,GLU=129.1155,GLN=128.1307,GLY=57.0519,HIS=137.1411,ILE=113.1594,LEU=113.1594,LYS=128.1741,MET=131.1926,PHE=147.1766,PRO=97.1167,SER=87.0782,THR=101.1051,TRP=186.2132,TYR=163.1760,VAL=99.1326);m=np.array([md[s.split(':')[-1]] for s in ids]);freqs=np.r_[0,np.linspace(.01,3,300)];freqrows=[];modes={}
for name,kfile,mass in [('dry',M/'MpsAB_Kdry.npz',m),('wet',D/'Kwet_full.npz',np.r_[m,np.full(len(Z['water_xyz']),18.01528)])]:
 K=sparse.load_npz(kfile).toarray();im=1/np.sqrt(np.repeat(mass/100,3));K*=10;K*=im[:,None];K*=im[None,:];ev,V=linalg.eigh(K,driver='evd',overwrite_a=True,check_finite=False);del K;ok=ev>1e-9;ev=ev[ok];V=V[:,ok]*im[:,None];G=V[:d].T@F[:,:6];B=V[:d].T@both;flat=(B[:,:,None]*G[:,None,:]).reshape(len(ev),24)
 for gamma in [.2,1,5]:
  om=2*np.pi*freqs;H=1/(ev[:,None]-om**2-1j*gamma*om);chi=(H.T@flat).reshape(-1,4,6);np.savez_compressed(O/f'{name}_sodium_chi_gamma{gamma}.npz',frequency=freqs,chi=chi)
  for j in range(4):
   amp=100*np.abs(chi[:,j,1]);i=amp.argmax();freqrows.append([name,gamma,['ref_cyto','ref_extra','E520H_cyto','E520H_extra'][j],100*chi[0,j,1].real,freqs[i],amp[i],100*abs(chi[np.argmin(abs(freqs-1.37)),j,1])])
 print('MODES',name,len(ev),freqrows[-4:],flush=True)
 if name=='wet':
  tm=np.array([s.startswith('B:') for s in ids]);gateids=np.array([idx[k] for k in ['A:520','B:370','B:421','B:366','B:361','B:413','B:371']]);vv=V[:d,:100].reshape(len(x),3,-1);rms=np.sqrt(np.mean(np.sum(vv[tm]**2,axis=1),axis=0));rel=vv[gateids[1:]]-vv[gateids[:1]];score=np.linalg.norm(rel.reshape(-1,100),axis=0)/rms;sel=np.argsort(score)[-3:][::-1];modes={int(j):(np.sqrt(ev[j])/(2*np.pi),vv[:,:,j]/rms[j]) for j in sel}
 del V
pd.DataFrame(freqrows,columns='network gamma barrier dc_signed peak_freq peak_amplitude amp_1_37'.split()).to_csv(O/'sodium_mechanical_sensitivity.csv',index=False)
def minimax(u,mask,side):
 l,_=ndimage.label(mask,S);j=l[seed];cap=0 if side==0 else -1
 if not j or not np.any(l[:,:,cap]==j):return np.nan
 vals=u[mask];lo=float(u[seed]);hi=float(vals.max());
 for _ in range(17):
  mid=(lo+hi)/2;lab,_=ndimage.label(mask&(u<=mid),S);v=lab[seed]
  if v and (lab[:,:,cap]==v).any():hi=mid
  else:lo=mid
 return hi-float(u[seed])
conf=[]
for mode,(f,v) in modes.items():
 for amp in [-.5,0,.5]:
  dp=amp*v@frame;ap=atomxyz+dp[atomidx];c=C+dp[cidx];dt,ii=cKDTree(ap).query(pts,k=12,workers=4);cl=(dt-rad[ii]).min(axis=1).reshape(shape);del dt,ii
  mask=(cl>=1)&(A['hull_inset']>=2)&((en>=12)|(abs(grid[...,2])>12));u=np.full(shape,np.inf);pp=grid[mask];u[mask]=energy(pp,c,Q);ue=u.copy();ue[mask]=energy(pp,c,Qe)
  for st,U in [('ref',u),('E520H',ue)]:conf.append([mode+1,f,amp,float(np.max(np.linalg.norm(dp,axis=1))),st,float(cl[seed]),float(U[seed]),minimax(U,mask,0),minimax(U,mask,1)])
 print('CONF',mode+1,conf[-6:],flush=True)
pd.DataFrame(conf,columns='mode frequency tm_rms_signed max_displacement state seed_clearance site_energy cyto_barrier extra_barrier'.split()).to_csv(O/'conformational_paths.csv',index=False)
