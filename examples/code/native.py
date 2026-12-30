"""The only arm switch is inside the fixed-pose C++ search."""
from engine import *
import ctypes as ct
from pathlib import Path
from array import array
P=ct.POINTER(ct.c_int);I=ct.c_int
K=ct.CDLL(str(Path(__file__).resolve().with_name('duel.so')))
K.init.argtypes=[ct.c_double];K.init.restype=None
K.solve.argtypes=[P]+[I]*7+[P,ct.c_char_p];K.solve.restype=ct.c_char_p
K.stats.argtypes=[ct.POINTER(ct.c_long)];K.stats.restype=None
K.fixed_ball.argtypes=[P,I,P,I];K.fixed_ball.restype=ct.c_char_p
keys='unused_pose labels seeds match_native seed_match ball_native seed_ball basis_calls cells box_tests box_prunes rank_prunes branch_nodes stable_fills pair_tests diameter_prunes conflict_records conflict_reuses updates enumeration_nodes complete_matchings rank_tests count_prunes splits floor_exits leaf_restarts reserved leaves filter_calls allowed_removed residual_calls residual_hits sat_instances sat_calls input_clauses sat_decisions sat_conflicts sat_propagations support_clauses sat_unsat'.split()
def stats():
 w=(ct.c_long*len(keys))();K.stats(w)
 d=dict(zip(keys,w));d.update(external);d.pop('unused_pose');d.pop('reserved')
 d['matching_tests']=d['match_native']+d['common_rank']
 d['ball_evals']=d['ball_native']
 d['nodes']=d['cells']+d['branch_nodes']+d['enumeration_nodes']
 return d
def view(a):return (I*len(a)).from_buffer(a)
def flatten(F):
 E,C,n,q,w=F
 return array('i',(x for (u,h),c in zip(E,C)for x in (u,h,*c)))
def get(r):
 if r.startswith(b'!'):
  if r==b'!timeout':raise TimeoutError()
  raise ValueError(r)
 return json.loads(r)
class Balls:
 def __init__(self,F):self.raw=flatten(F);self.c=len(F[0])
 def solve(self,M):
  external['common_ball']+=1
  g=array('i',M)
  t,x,w=get(K.fixed_ball(view(self.raw),self.c,view(g),len(M)))
  return Q(t),tuple(map(Q,x)),tuple((k,Q(s))for k,s in w)
def limited(inst,j,v,how,floor=L):
 F=fixed(inst,v);E,C,n,q,w=F
 raw=flatten(F);vv=array('i',v)
 rows={};cuts={}
 for a in [0]+[i for _,i in sorted((sq(c,tuple(k//2 for k in v)),i)for i,h,c in inst[0] if h==j)]:
  u,p=get(K.solve(view(raw),n,len(C),q,w,j,a,'ABCD'.index(how),view(vv),str(floor).encode()))
  if u:rows[a]=(Q(u[0]),tuple(u[1]),tuple(map(Q,u[2])),u[3])
  if p:cuts[a]=p
  if sum(z[0]<=floor for z in rows.values())>=2:break
 return rows,cuts,0
