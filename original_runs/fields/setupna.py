import gemmi,glob,numpy as np
from Bio.Align import PairwiseAligner,substitution_matrices
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from pathlib import Path
P=Path('/mnt/data'); out=P/'DAB_Na_fields'
files={'MpsAB':glob.glob(str(P/'Mps*.pdb'))[0],'DAB2_A':P/'9rd0.cif.gz','DAB2_HCO3':P/'9rd8.cif.gz','DAB2_CO2':P/'9rd9.cif.gz','DAB1_A':P/'38rh.cif.gz','DAB1_B':P/'38ri.cif.gz','Mrp_7QRU':P/'7qru.cif','Mrp_6Z16':P/'6Z16.cif.gz'}
def load(f):
 s=gemmi.read_structure(str(f)); rr={}; waters=[]
 for c in s[0]:
  for r in c:
   if r.name=='HOH':
    waters.extend([[a.pos.x,a.pos.y,a.pos.z] for a in r if a.element.name=='O']);continue
   a=r.find_atom('CA','*')
   if not a:continue
   rr[c.name,r.seqid.num]=r
 return rr,np.array(waters).reshape(-1,3)
def coord(a):return np.array([a.pos.x,a.pos.y,a.pos.z])
def ca(r):return coord(r.find_atom('CA','*'))
def seq(rs,ch):
 k=sorted([k for k in rs if k[0]==ch],key=lambda x:x[1]);return k,''.join(gemmi.find_tabulated_residue(rs[x].name).one_letter_code for x in k)
al=PairwiseAligner();al.mode='global';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
def align(r1,c1,r2,c2):
 k1,s1=seq(r1,c1);k2,s2=seq(r2,c2);a=al.align(s1,s2)[0];return {k1[i]:k2[j] for b,c in zip(*a.aligned) for i,j in zip(range(*b),range(*c))}
def fit(x,y):
 xx=x-x.mean(0);yy=y-y.mean(0);u,s,v=np.linalg.svd(xx.T@yy);R=u@np.diag([1,1,np.linalg.det(u@v)])@v;return R,y.mean(0)-x.mean(0)@R
m,_=load(files['MpsAB']);k,s=seq(m,'B');xyz=np.array([ca(m[x]) for x in k]);hyd=set('AVILMFWYC'); vec=[]
for i in range(len(k)-14):
 x=xyz[i:i+15];v=x[-3:].mean(0)-x[:3].mean(0);d=np.linalg.norm(v); straight=np.mean(np.linalg.norm(x[4:]-x[:-4],axis=1))
 if 16<d<23 and 5.2<straight<7.1 and sum(a in hyd for a in s[i:i+15])>=9:vec.append((i,v/d,x[7]))
V=np.array([v for i,v,x in vec]);l,u=np.linalg.eigh(V.T@V);n=u[:,-1];print('axis',n,'eig',l,'windows',len(V));print([(k[i+7][1],round(abs(v@n),2),round(x@n,1)) for i,v,x in vec][::4])
# derive midplane via TM window centers, select parallel segments; orient cytoplasm negative
cen=np.mean([x for i,v,x in vec if abs(v@n)>.85],0)
if (np.mean([ca(r) for k,r in m.items() if k[0]=='A'],0)-cen)@n>0:n=-n
# frame x from principal spread of membrane chain within slab
xy=xyz-cen;xy=xy[np.abs(xy@n)<12];xy-=np.outer(xy@n,n);_,_,v=np.linalg.svd(xy);e=v[0];e-=n*(e@n);e/=np.linalg.norm(e);F=np.stack([e,np.cross(n,e),n],1)
print('center',cen,'frame',F);print('Mps positions',[(k,m[k].name,np.round((ca(m[k])-cen)@F,1)) for k in [('A',520),('B',417),('B',310),('B',232),('B',281),('B',318),('B',370)]])
for name,f in files.items():
 r,w=load(f);ch='A' if name.startswith('Mrp') else 'B'; mp=align(m,'B',r,ch);p=np.array([ca(m[a]) for a in mp]);q=np.array([ca(r[b]) for b in mp.values()]);keep=np.ones(len(p),bool)
 for cut in [12,8,5,4,3.5]:
  R,t=fit(q[keep],p[keep]);d=np.linalg.norm(q@R+t-p,axis=1);keep=d<cut
 print(name,len(p),keep.sum(),np.sqrt(np.mean(d[keep]**2)),[(a,mp.get(('B',a)),r[mp['B',a]].name if ('B',a) in mp else '-',round(d[list(mp).index(('B',a))],1) if ('B',a) in mp else '-') for a in [417,310,232,281,318,370]])
 if not name.startswith('Mrp'):
  mp2=align(m,'A',r,'A');print('E520',mp2.get(('A',520)),r[mp2['A',520]].name)
# local align CA, robust structural fit
al.mode='local'
for name in ['DAB2_A','DAB1_A','DAB1_B']:
 r,w=load(files[name]);mp=align(m,'A',r,'A');p=np.array([ca(m[a]) for a in mp]);q=np.array([ca(r[b]) for b in mp.values()]);keep=np.ones(len(p),bool)
 for cut in [15,9,5,4,3.5]:
  R,t=fit(q[keep],p[keep]);d=np.linalg.norm(q@R+t-p,axis=1);keep=d<cut
 p0=ca(m['A',520]);dd=sorted((np.linalg.norm(ca(v)@R+t-p0),k,v.name) for k,v in r.items() if k[0]=='A');print('localCA',name,mp.get(('A',520)),dd[:6]);
