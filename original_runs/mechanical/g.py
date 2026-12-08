import gemmi,glob,numpy as np
from scipy.spatial import cKDTree
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.linalg import block_diag
from Bio.Align import PairwiseAligner,substitution_matrices
from collections import Counter
mut=[29,110,175,178,249,256,258,270,337,376,398,456,530,540,622,623,652,656,659,684,704,714]
def load(f):
 res=[];w=[];h=[];p=[];pi=[]
 for c in gemmi.read_structure(f)[0]:
  for r in c:
   if r.name=='HOH':w.extend([list(a.pos) for a in r if a.element.name=='O']);continue
   ca=r.find_atom('CA','*')
   if not ca:continue
   ix=len(res);res.append((c.name,r.seqid.num,r.name,list(ca.pos),ca.b_iso))
   for a in r:
    if a.element.name=='H':continue
    h.append(list(a.pos))
    if a.element.name in ['N','O','S']:p.append(list(a.pos));pi.append(ix)
 return dict(res=res,x=np.array([r[3] for r in res]),w=np.array(w),h=np.array(h),p=np.array(p),pi=np.array(pi),idx={(r[0],r[1]):i for i,r in enumerate(res)})
def kabsch(a,b):
 ac=a.mean(0);bc=b.mean(0);u,s,v=np.linalg.svd((a-ac).T@(b-bc));R=u@np.diag([1,1,np.linalg.det(u@v)])@v;return R,bc-ac@R
def align(d,m,c):
 a=[i for i,r in enumerate(d['res']) if r[0]==c];b=[i for i,r in enumerate(m['res']) if r[0]==c];seq=lambda D,I:''.join(gemmi.find_tabulated_residue(D['res'][i][2]).one_letter_code for i in I)
 al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
 aa=al.align(seq(d,a),seq(m,b))[0];mp={a[i]:b[j] for (l,h),(n,o) in zip(*aa.aligned) for i,j in zip(range(l,h),range(n,o))};ids=np.array(list(mp));js=np.array(list(mp.values()));s=np.ones(len(ids),bool)
 for _ in range(8):
  R,t=kabsch(d['x'][ids[s]],m['x'][js[s]]);err=np.linalg.norm(d['x'][ids]@R+t-m['x'][js],axis=1);s=err<4
 print('ALIGN',c,len(ids),s.sum(),np.sqrt(np.mean(err[s]**2)),flush=True)
 if c=='A':
  for n in mut:
   i=d['idx'].get(('A',n));j=mp.get(i);print('MAP',n,d['res'][i][2] if i is not None else '-',m['res'][j][:3] if j is not None else '-',round(err[list(ids).index(i)],2) if j is not None else '-',round(m['res'][j][4],1) if j is not None else '-',flush=True)
 return mp
m=load(glob.glob('/mnt/data/Mps*.pdb')[0]);d=load('/mnt/data/9rd0.cif.gz');mp={**align(d,m,'A'),**align(d,m,'B')}
def water_filter(ref,target,mp=None):
 ht=cKDTree(target['h']);pt=cKDTree(target['p']);ct=cKDTree(target['x']);out=[];counts=Counter()
 if mp is not None:ids=np.array(list(mp));js=np.array(list(mp.values()));tree=cKDTree(ref['x'][ids])
 for w in ref['w']:
  q=w
  if mp is not None:
   ix=sorted(tree.query_ball_point(w,12),key=lambda i:np.linalg.norm(ref['x'][ids[i]]-w))[:8]
   if len(ix)<4:counts['few matches']+=1;continue
   a=ref['x'][ids[ix]];b=target['x'][js[ix]];R,t=kabsch(a,b);err=np.sqrt(np.mean(np.sum((a@R+t-b)**2,axis=1)))
   if err>2:counts['local RMSD']+=1;continue
   q=w@R+t
  if ht.query(q)[0]<2.35:counts['clash']+=1;continue
  if len(set(target['pi'][pt.query_ball_point(q,3.6)]))<2:counts['polar anchors']+=1;continue
  if len(ct.query_ball_point(q,8))<3:counts['CA anchors']+=1;continue
  if out and np.min(np.linalg.norm(np.array(out)-q,axis=1))<2.3:counts['duplicate']+=1;continue
  out.append(q)
 print('WATERS',len(out),counts,flush=True);return np.array(out)
wm=water_filter(d,m,mp);wd=water_filter(d,d)
def stiffness(x,cut):
 ed=cKDTree(x).query_pairs(cut,output_type='ndarray');i,j=ed.T;v=x[i]-x[j];v/=np.linalg.norm(v,axis=1)[:,None];B=v[:,:,None]*v[:,None,:];a=3*i[:,None]+np.arange(3);b=3*j[:,None]+np.arange(3);r=[];c=[];z=[]
 for u,w,sgn in [(a,a,1),(b,b,1),(a,b,-1),(b,a,-1)]:r.extend(np.broadcast_to(u[:,:,None],B.shape).ravel());c.extend(np.broadcast_to(w[:,None,:],B.shape).ravel());z.extend((sgn*B).ravel())
 return sparse.coo_matrix((z,(r,c)),shape=(3*len(x),)*2).tocsc(),len(ed)
def hydrate(x,w):
 tree=cKDTree(x);r=[];c=[];z=[];links=0
 for q in w:
  ix=np.array(tree.query_ball_point(q,8));v=x[ix]-q;v/=np.linalg.norm(v,axis=1)[:,None];B=v[:,:,None]*v[:,None,:];C=np.vstack(B);S=block_diag(*B)-C@np.linalg.pinv(B.sum(0))@C.T;ii=(3*ix[:,None]+np.arange(3)).ravel();r.extend(np.repeat(ii,len(ii)));c.extend(np.tile(ii,len(ii)));z.extend(S.ravel());links+=len(ix)
 return sparse.coo_matrix((z,(r,c)),shape=(3*len(x),)*2).tocsc(),links
def rigid(x):
 y=x-x.mean(0);a=np.zeros((len(x),3,6));a[:,:,:3]=np.eye(3)
 for k in range(3):a[:,:,3+k]=np.cross(np.eye(3)[k],y)
 return np.linalg.qr(a.reshape(-1,6))[0]
def dip(d,a,b):
 i=d['idx'][a];j=d['idx'][b];v=d['x'][j]-d['x'][i];v/=np.linalg.norm(v);f=np.zeros_like(d['x']);f[i]=v/np.sqrt(2);f[j]=-v/np.sqrt(2);return f.ravel()
def solve(K,R,F):
 RR=sparse.csc_matrix(R);A=sparse.bmat([[K,RR],[RR.T,None]],format='csc');Y=splu(A).solve(np.vstack([F,np.zeros((6,F.shape[1]))]))[:K.shape[0]];err=np.linalg.norm(K@Y-(F-R@(R.T@F)))/np.linalg.norm(F);print('RESID',err,flush=True);return Y
def calc(name,d,w,p,di,ms,cut=12,weights=[.25,1,4]):
 x=d['x'];K,e=stiffness(x,cut);S,links=hydrate(x,w);R=rigid(x);print('MATRIX',name,cut,len(x),e,K.nnz,len(w),links,S.nnz,'rigid',np.linalg.norm(K@R),np.linalg.norm(S@R),flush=True)
 ids=lambda a:np.concatenate([np.arange(3*d['idx'][i],3*d['idx'][i]+3) for i in a]);ip=ids(p);id=ids(di);P=len(ip);Q=len(id);F=np.zeros((3*len(x),P+Q));F[np.r_[ip,id],np.arange(P+Q)]=1;F=np.c_[F,dip(d,*p[:2]),dip(d,*di[:2])];Y0=solve(K,R,F);G0=F.T@Y0;print('DRY',name,cut,np.linalg.norm(G0[:P,P:P+Q]),G0[-2,-1],G0[-2,-2],G0[-1,-1],flush=True)
 for a in weights:
  Y=solve(K+a*S,R,F);G=F.T@Y;D=G-G0;print('WET',name,cut,a,np.linalg.norm(G[:P,P:P+Q]),np.linalg.norm(D[:P,P:P+Q]),G[-2,-1],D[-2,-1],G[-2,-2],G[-1,-1],np.linalg.eigvalsh((D+D.T)/2).max(),flush=True)
  if a==1 and cut==12:
   for n,k in ms:
    i=d['idx'][k];sl=slice(3*i,3*i+3);dp=np.linalg.norm((Y-Y0)[sl,:P]);dd=np.linalg.norm((Y-Y0)[sl,P:P+Q]);print('RESP',name,n,k,np.linalg.norm(Y0[sl,:P]),np.linalg.norm(Y0[sl,P:P+Q]),dp,dd,np.sqrt(dp*dd),flush=True)
 return K,S
ms=[(n,m['res'][mp[d['idx'][('A',n)]]][:2]) for n in mut if ('A',n) in d['idx'] and d['idx'][('A',n)] in mp];ds=[(n,('A',n)) for n in mut if ('A',n) in d['idx']]
pm=[('A',616),('A',620),('A',426),('A',622)];dm=[('A',520),('B',417),('B',310),('B',370)];pd=[('A',534),('A',538),('A',353),('A',540)];dd=[('A',444),('B',450),('B',339),('B',446)]
calc('MpsAB',m,wm,pm,dm,ms);calc('DAB2',d,wd,pd,dd,ds)
for cut in [10,15]:calc('MpsAB',m,wm,pm,dm,ms,cut,[1])
