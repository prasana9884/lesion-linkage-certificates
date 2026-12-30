"""No research record is loaded. Independent Python reference and negative tests."""
import sys,csv,json,ctypes as ct
from pathlib import Path
from itertools import combinations,product
from fractions import Fraction as Q
from functools import lru_cache
from array import array
from collections import Counter
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'code'))
import check,data,native,outer
from check import demand,B,T,norm
S=10**6;H=S*S
legacy=ct.CDLL(str(root/'build/legacy.so'))
for sym in ('solve','init'):
 f=getattr(legacy,sym);g=getattr(native.K,sym);f.argtypes=g.argtypes;f.restype=g.restype
def linear(A):
 n=len(A)
 for j in range(n):
  idx=next((i for i in range(j,n)if A[i][j]),None)
  if idx is None:return None
  A[idx],A[j]=A[j],A[idx]
  A[j]=[v/A[j][j] for v in A[j]]
  for i in range(n):
   if i!=j:A[i]=[u-A[i][j]*v for u,v in zip(A[i],A[j])]
 return [r[-1]for r in A]
@lru_cache(None)
def brute_ball(cs):
 # Every proposed point must exhibit equal primal and dual values. No native geometry.
 for k in range(1,min(4,len(cs))+1):
  for I in combinations(range(len(cs)),k):
   y=[cs[i]for i in I];u=y[0]
   d=[[v[j]-u[j]for j in range(3)]for v in y[1:]]
   for face in product([None,-B,B],repeat=3):
    free=[i for i,v in enumerate(face)if v is None]
    if len(free)<k-1:continue
    o=[u[i]if v is None else v for i,v in enumerate(face)]
    M=[[Q(2*sum(p[i]*q[i]for i in free))for q in d]+[Q(norm(o,v)-norm(o,u))]for p,v in zip(d,y[1:])]
    a=linear(M)
    if a is None:continue
    w=[Q(1)-sum(a)]+a
    if min(w)<=0:continue
    x=check.projected([sum(w[i]*y[i][j] for i in range(k))for j in range(3)])
    t=max(norm(x,c)for c in cs)
    if t==sum(w[i]*norm(x,y[i])for i in range(k)):return t
 raise ValueError("no exact reference solution")
def enumerate_all(G,q,j,a,C):
 def sets(l):
  for F in combinations([k for k,e in enumerate(G)if e[0]==l],q[l]):
   if any(len({G[e][i]for e in F})!=q[l]for i in [1,2]):continue
   if l==0 and next((G[e][1]for e in F if G[e][2]==j),0)!=a:continue
   yield F
 pairs=list(product(sets(0),sets(1)))
 z=min((brute_ball(tuple(sorted(set(C[i]for i in l+r)))) for l,r in pairs),default=T+1)
 return len(pairs),z if z<=T else None
def mm(x):
 return (x*S,0,0)if isinstance(x,int)else tuple(v*S for v in x)
def obs(*layers):
 return tuple(tuple((i+1,mm(x))for i,x in enumerate(layer))for layer in layers)
def call(solver,F,j,a,how,v):
 raw=native.flatten(F);vv=array('i',v)
 return solver.solve(native.view(raw),F[2],len(F[0]),F[3],F[4],j,a,how,native.view(vv),b'-1')
def reject(label,f):
 try:f()
 except ValueError as e:return [label,str(e)]
 raise AssertionError("accepted corruption "+label)
def run():
 native.K.init(1e80);legacy.init(1e80)
 rows=[];plain=0;pairs=0;old=0;expected={};neg=[];profiles=[]
 first=obs([0,6,20],[0,20,40],[0,20,40])
 second=obs([1,2,31],[0,30,60],[-8,6,22,36])
 same=obs([0,0],[0,0],[0,0])
 tests=[('names',first,[(2,0,0),(-2,-2,-2),(0,0,0)]),
 ('nonmonotonicity',second,[(2,1,0),(-1,2,2),(1,2,-2),(0,0,0)]),
 ('single forced',obs([0],[0],[0]),[0,(2,-2,2)]),
 ('coincidence',same,[0,(2,2,2)]),('missing',obs([0],[0],[30]),[0]),
 ('upper endpoint',obs([9],[0],[0]),[0]),('lower endpoint',obs([5],[0],[0]),[0]),
 ('ties',obs([-3,3],[0,2],[0,4]),[0]),
 ('transverse',obs([(4,2,1),20,40],[0,20,40],[(0,-2,1),21,40]),[(0,1,-1)]),
 ('disjoint screen',obs([7,20,47],[0,20,40],[-10,20,40]),[(0,0,-2)])]
 for nm,seq,vs in tests:
  G,q=check.graph(seq);inst=data.edges(seq);j=1
  for pos in vs:
   v=mm(pos);C=check.centers(G,v);F=native.fixed(inst,v)
   demand(C==F[1]and list(F[3:])==q and F[0]==[(i,h)for _,i,h,_ in G])
   for a in range(len(seq[0])+1):
    total,ans=enumerate_all(G,q,j,a,C);pairs+=total;plain+=1
    expected[nm,pos,a]=ans/H if ans is not None else None
    for how,arm in enumerate("ABCD"):
     raw=call(native.K,F,j,a,how,v)
     if how<2:
      demand(raw==call(legacy,F,j,a,how,v),"legacy changed");old+=1
     u,cut=native.get(raw)
     got=Q(u[0]) if u else None
     demand(got==ans,(nm,pos,a,arm,str(got),str(ans)))
     if u:
      _,M,x,W=u;check.edgeset(G,q,j,a,M);check.witness(C,M,x,got)
      demand(set(check.dual(C,W,got))<=set(M))
      if nm=='single forced' and pos==0:
       if arm=='A':
        neg.append(reject("removed forced edge",lambda:check.edgeset(G,q,j,a,[M[-1]])))
        neg.append(reject("false weight",lambda:check.dual(C,[(M[0],'2')],got)))
     nc=check.rejection(G,C,q,j,a,T if ans is None else ans,cut)
     rows.append([nm,str(pos),a,arm,total,'none through 49'if ans is None else str(ans/H),nc,len(cut[1]),'PASS'])
 for k,y in [(('names',(2,0,0),2),16),(('names',(-2,-2,-2),2),18),
  (('nonmonotonicity',(2,1,0),1),16),(('nonmonotonicity',(2,1,0),2),Q(65,4)),
  (('upper endpoint',0,1),49),(('lower endpoint',0,1),9)]:
  demand(expected[k]==y,"analytical boundary")
 G,q=check.graph(same)
 for m in 'ABCD':
  d=outer.walk(data.edges(same),1,m)
  d=json.loads(json.dumps(d,default=str));result=check.certify(d,G,q,1)
  demand(result['full'] and result['P'] and not result['R'])
  profiles.append([m,result])
 cert=d['cover'];check.boxproof(G,q,1,['s',[cert]*8],9*H)
 neg.append(reject("one omitted subcell",lambda:check.boxproof(G,q,1,['s',[cert]*7],9*H)))
 neg.append(reject("missing root conflict",lambda:check.rejection(check.graph(first)[0],check.centers(check.graph(first)[0],mm((-2,-2,-2))),[2,2],1,2,18*H,['local',[]])))
 # Last negative has no support information. Require the verifier to find an improving relaxation.
 # Full shared terminal/interval pipeline, also on the nonmonotone example.
 # Verify explicitly that partial coverage never earns a full result.
 partial=[]; proofs={}
 for nm,seq,ab in [('names',first,(16,18,18)),('nonmonotonicity',second,(9,9,25))]:
  g,qs=check.graph(seq)
  for method in 'ABCD':
   d=json.loads(json.dumps(outer.walk(data.edges(seq),1,method),default=str))
   zz=check.certify(d,g,qs,1);ends=[str(Q(d[k])/H)for k in ('start','end','upper')]
   demand(ends==list(map(str,ab)) and zz['full']==0 and zz['P']==1,'partial terminal contract')
   partial.append(dict(example=nm,method=method,start_end_upper=ends,verified=zz))
   proofs[nm+'_'+method]=d
 (root/'results'/'Analytic_proofs.json').write_text(json.dumps(proofs,sort_keys=True,separators=(',',':'))+'\n')
 c=native.stats()
 demand(c['sat_calls']>0 and c['support_clauses']>0 and c['filter_calls']>0 and c['residual_calls']>0)
 out=root/'results'
 with (out/'Analytic_oracles.csv').open('w',newline='')as fh:
  w=csv.writer(fh);w.writerow('example pose_mm name arm enumerated_pairs squared_mm_or_band_status verifier_nodes proof_groups result'.split());w.writerows(rows)
 z=dict(distinct_pose_label_tasks=plain,matching_pairs_checked=pairs,arm_checks=len(rows),legacy_byte_agreement=old,
  corruptions_rejected=neg,closed_band_coincident=profiles,partial_analytical=partial,disagreements=0,
  path_coverage={k:c[k]for k in ['residual_calls','filter_calls','sat_calls','support_clauses','sat_unsat']})
 (out/'Qualification.json').write_text(json.dumps(z,indent=2)+'\n');print(json.dumps(z))
if __name__=='__main__':run()
