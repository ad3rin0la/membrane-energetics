exec(open('/tmp/g.py').read().split('ms=[')[0])
from itertools import combinations
s=gemmi.read_structure('/mnt/data/9rd0.cif.gz');seq=lambda rr: ''.join(gemmi.find_tabulated_residue(r).one_letter_code for r in rr)
al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
seqD=seq(s.entities[0].full_sequence);seqM=seq([r[2] for r in m['res'] if r[0]=='A']);aa=al.align(seqD,seqM)[0];full={i+1:j+1 for (l,h),(n,o) in zip(*aa.aligned) for i,j in zip(range(l,h),range(n,o))}
ids=np.array([d['idx'][('A',n)] for n in full if ('A',n) in d['idx']]);js=np.array([m['idx'][('A',full[d['res'][i][1]])] for i in ids]);sel=np.ones(len(ids),bool)
for _ in range(8):
 R,t=kabsch(d['x'][ids[sel]],m['x'][js[sel]]);err=np.linalg.norm(d['x'][ids]@R+t-m['x'][js],axis=1);sel=err<4
print('FULLCORE',sel.sum(),np.sqrt(np.mean(err[sel]**2)))
for n in mut:
 j=m['idx'][('A',full[n])];i=d['idx'].get(('A',n));print('FULLMAP',n,full[n],m['res'][j][2],m['res'][j][4],err[list(ids).index(i)] if i in ids else None)
for w in [[-5.399,15.914,1.060],[-11.707,-26.968,-21.012]]:
 print('candidate',w,'clearance',cKDTree(m['h']).query(w)[0],'polar residues',len(set(m['pi'][cKDTree(m['p']).query_ball_point(w,3.6)])),'CA',len(cKDTree(m['x']).query_ball_point(w,8)))
p=[('A',616),('A',620),('A',426),('A',622)];di=[('A',520),('B',417),('B',310),('B',370)]
K,e=stiffness(m['x'],12);R=rigid(m['x']);F=np.stack([dip(m,a,b) for gg in [p,di] for a,b in combinations(gg,2)],axis=1);G0=F.T@solve(K,R,F)
# replace overlapping transferred water with proximal candidate and add distal, if allowed
w=wm.copy()
for q in np.array([[-5.399,15.914,1.060],[-11.707,-26.968,-21.012]]):
 if cKDTree(m['h']).query(q)[0]>=2.35 and len(set(m['pi'][cKDTree(m['p']).query_ball_point(q,3.6)]))>=2:
  w=w[np.linalg.norm(w-q,axis=1)>=2.3];w=np.vstack([w,q])
S,links=hydrate(m['x'],w);G1=F.T@solve(K+S,R,F);print('CANDIDATE',len(w),links,np.linalg.norm(G1[:6,6:]),np.linalg.norm((G1-G0)[:6,6:]),np.trace(G1[:6,:6]),np.trace(G1[6:,6:]),G1[0,6]-G0[0,6])
