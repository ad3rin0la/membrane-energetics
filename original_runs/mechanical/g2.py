# load definitions only; avoid previous solves
exec(open('/tmp/g.py').read().split("ms=[")[0])
from itertools import combinations
s=gemmi.read_structure('/mnt/data/9rd0.cif.gz');seq=lambda rr: ''.join(gemmi.find_tabulated_residue(r).one_letter_code for r in rr)
al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
seqD=seq(s.entities[0].full_sequence);seqM=seq([r[2] for r in m['res'] if r[0]=='A']);aa=al.align(seqD,seqM)[0];full={i+1:j+1 for (l,h),(n,o) in zip(*aa.aligned) for i,j in zip(range(l,h),range(n,o))}
print('FULL',[(n,seqD[n-1],full.get(n),seqM[full[n]-1] if n in full else '-') for n in mut]);print('W456 near',[(i+1,seqD[i]) for i in range(440,470) if seqD[i]=='W'])
# project onto all 6 internal strains each gate, normalized pairs; local suppressor strain modes to nearby same or other chain CA within 8A (exclude seq neighbor? no)
pm=[('A',616),('A',620),('A',426),('A',622)];dm=[('A',520),('B',417),('B',310),('B',370)];pd=[('A',534),('A',538),('A',353),('A',540)];dd=[('A',444),('B',450),('B',339),('B',446)]
def run(name,d,w,p,di,ms,cut=12,weight=1,save=False):
 x=d['x'];K,e=stiffness(x,cut);S,links=hydrate(x,w);R=rigid(x);F=np.stack([dip(d,a,b) for gg in [p,di] for a,b in combinations(gg,2)],axis=1);Y0=solve(K,R,F);Y1=solve(K+weight*S,R,F);G0=F.T@Y0;G1=F.T@Y1;DG=G1-G0
 print('STRAIN',name,cut,weight,'cross',np.linalg.norm(G0[:6,6:]),np.linalg.norm(G1[:6,6:]),np.linalg.norm(DG[:6,6:]),'trace',np.trace(G0[:6,:6]),np.trace(G1[:6,:6]),np.trace(G0[6:,6:]),np.trace(G1[6:,6:]),'nnz', (K+weight*S).nnz, 'ktrace',K.diagonal().sum(),(K+weight*S).diagonal().sum(),flush=True)
 if save:
  print('DGcross',DG[:6,6:].tolist());print('Gdrycross',G0[:6,6:].tolist());print('Gwetcross',G1[:6,6:].tolist())
  np.savez_compressed('/mnt/data/'+name+'_projected_green.npz',Gdry=G0,Gwet=G1,deltaG=DG,forces=F,water_xyz=w,residue_ids=np.array([f'{r[0]}:{r[1]}:{r[2]}' for r in d['res']]),CA_xyz=x,gate_P=np.array(p),gate_D=np.array(di));sparse.save_npz('/mnt/data/'+name+'_Kdry.npz',K);sparse.save_npz('/mnt/data/'+name+'_Kwet.npz',K+weight*S)
  tree=cKDTree(x);allscore=[]
  for i in range(len(x)):
   ix=np.array([j for j in tree.query_ball_point(x[i],8) if j!=i]);u=x[ix]-x[i];u/=np.linalg.norm(u,axis=1)[:,None];D=Y1-Y0;loc=np.einsum('ij,ijk->ik',u,(D.reshape(-1,3,12)[ix]-D.reshape(-1,3,12)[i]))/np.sqrt(2);a=np.sqrt(np.mean(loc[:,:6]**2));b=np.sqrt(np.mean(loc[:,6:]**2));allscore.append((a,b,np.sqrt(a*b)))
  sc=np.array(allscore);ca=[i for i,r in enumerate(d['res']) if r[0]=='A'];
  for n,key in ms:
   i=d['idx'][key];a,b,v=sc[i];print('LOCAL',name,n,key,a,b,v,100*np.mean(sc[ca,2]<=v))
  print('median all CA',np.median(sc[ca,2]));print('median suppressor',np.median([sc[d['idx'][key],2] for n,key in ms]))
  np.savez_compressed('/mnt/data/'+name+'_strain_scores.npz',score=sc)
ms=[(n,('A',full[n])) for n in mut if n in full and n!=456];ds=[(n,('A',n)) for n in mut if ('A',n) in d['idx'] and n!=456]
for c,w in [(12,1),(10,1),(15,1),(12,.25),(12,4)]:run('MpsAB',m,wm,pm,dm,ms,c,w,c==12 and w==1)
run('DAB2',d,wd,pd,dd,ds,save=True)
