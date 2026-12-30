"""Stand-alone exact real checker for the edge rescue. Reads witness data only.
The isolating interval, root signs, squared degree, exhaustiveness of the lower
proof, matching validity and box partition are recomputed here."""
from audit import *
import sympy as sp
y=sp.Symbol('y');t=sp.Symbol('t')
def pol(c,z=y):return sum(sp.Rational(u)*z**k for k,u in enumerate(c))
def fl(u):
 if isinstance(u,list):return pol(u[0])/pol(u[1])
 return sp.Rational(u)
def verify_edge(d,G,q,j):
 left,right=[sp.Rational(d[k])for k in ('lo','hi')]
 H=sp.Poly(pol(d['y']),y,domain=sp.QQ)
 demand(H.is_irreducible and 0<left<=right<B and H.count_roots(left,right)==1,'root')
 @lru_cache(None)
 def signP(expr):
  p=sp.Poly(expr,y,domain=sp.QQ).rem(H)
  if p.is_zero:return 0
  # Natural interval bound, using 0 < left <= y <= right
  lb=ub=0
  for (i,),c in p.terms():
   lb+=c*(left if c>0 else right)**i
   ub+=c*(right if c>0 else left)**i
  if lb>0:return 1
  if ub<0:return -1
  raise ValueError('sign unresolved')
 @lru_cache(None)
 def sign(f):
  f=sp.sympify(f)
  if f.is_Rational:return int(sp.sign(f))
  n,b=sp.cancel(f).as_numer_denom()
  u=signP(b);demand(u!=0,'denominator')
  return u*signP(n)
 T0=fl(d['t'])
 P=sp.Poly(pol(d['t_mm_poly'],t),t,domain=sp.QQ)
 demand(P.is_irreducible and sign(P.as_expr().subs(t,T0/10**12))==0,'wrong minimal polynomial')
 demand(sign(T0-L)>0 and sign(T-T0)>0)
 r=sp.Rational(d['r_mm_approx'])
 demand(sign(T0-(r-sp.Rational(1,10**25))**2*10**12)>0 and sign((r+sp.Rational(1,10**25))**2*10**12-T0)>0)
 def checkM(a,M,v,x,gate):
  edgeset(G,q,j,a,M);p=tuple(fl(u)for u in x)
  demand(len(p)==3 and all(sign(B-c)>=0 and sign(B+c)>=0 for c in p),'pose')
  C=centers(G,v)
  for i in M:demand(sign(gate-norm(C[i],p))>=0,'failed edge')
 # positive existence
 demand(len(d['global_w'])==2 and len(set(w[0] for w in d['global_w']))==2)
 for a,v,M,x in d['global_w']:checkM(a,M,point(v),x,L)
 V0=(-B,y,B);C=centers(G,V0)
 names={a for h,a,k,c in G if h==0 and k==j}
 demand(len(names)==1)
 checkM(next(iter(names)),d['named'][0],V0,d['named'][1],L)
 # Enumerate unlinked quota matchings. Lower via unconstrained dual variance.
 need=set()
 for m in combinations(range(len(G)),sum(q)):
  try:edgeset(G,q,j,0,m)
  except ValueError:continue
  need.add(m)
 for m,h in d['exclude']:
  need.remove(tuple(m))
  z=0;mean=[0,0,0];mass=0
  for i,w in h:
   a=fl(w);demand(sign(a)>0 and i in m)
   mass+=a;z+=a*sum(c*c for c in C[i])
   mean=[v+a*u for u,v in zip(C[i],mean)]
  demand(sign(mass-1)==0)
  demand(sign(z-sum(v*v for v in mean)-T0)>=0,'unlinked exclusion')
 demand(not need)
 def visit(c,lo,hi):
  if c[0]=='edge':
   demand(len(c)==3 and sign(y-lo[1])>0 and sign(hi[1]-y)>0,'split inside cell')
   return visit(c[1],lo,(hi[0],y,hi[2]))+visit(c[2],(lo[0],y,lo[2]),hi)
  if c[0]=='s':
   demand(all(sp.sympify(a).is_integer is True for a in (*lo,*hi)),'nonintegral split')
   m=[(a+b)//2 for a,b in zip(lo,hi)]
   demand(len(c[1])==8)
   return sum(visit(z,tuple((a,b)[d] for a,b,d in zip(lo,m,idx)),tuple((a,b)[d]for a,b,d in zip(m,hi,idx)))for idx,z in zip(product(range(2),repeat=3),c[1]))
  demand(c[0]=='v'and len(c[1])==2 and len(set(a for a,M,x in c[1]))==2)
  for a,M,X in c[1]:
   demand(len(X)==8)
   for v,x in zip(product(*zip(lo,hi)),X):checkM(a,M,v,x,T0)
  return 1
 n=visit(d['cover'],(-B,)*3,(B,)*3)
 return dict(full=1,switch=1,U=0,R=1,P=1,boxes=n,degree=P.degree(),verify_nodes=len(d['exclude']))
