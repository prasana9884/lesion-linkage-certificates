"""Detailed worked-case verification on a reduced certificate, after the input screen."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product
from functools import lru_cache
from collections import defaultdict
import json,sys,math,sympy as sy
def ok(c,what):
 if not c:raise ValueError(what)
D=json.loads(Path(sys.argv[1]).read_bytes())
Y,T=sy.symbols('Y T')
def spoly(a,x=Y):return sy.Poly.from_list([int(i) for i in a[::-1]],gens=x,domain=sy.QQ)
H=spoly(D['y']);Q=spoly(D['t_mm_poly'],T);N=10**6;B=2*N
a,b=F(D['lo']),F(D['hi']);co=list(map(F,D['y']))
ok(H.degree()==4 and 0<a<b<B and H.is_irreducible and H.count_roots(a,b)==1,'Y root')
ok(Q.degree()==4 and Q.is_irreducible,'irreducible squared threshold polynomial')
ok(math.gcd(*map(int,Q.all_coeffs()))==1,'primitive')
orig=[int(t)for t in Q.all_coeffs()]
# Work in Q[Y]/H. All field elements use coefficient tuples, low powers first.
def reduce(v):
 p=list(map(F,v))
 while len(p)>4:
  z=p.pop()/co[-1]
  if z:
   for j in range(4):p[len(p)-4+j]-=z*co[j]
 return tuple(p+[F()]*(4-len(p)))
def mul(c,e):
 if not any(c[1:]):return tuple(c[0]*h for h in e)
 if not any(e[1:]):return tuple(e[0]*h for h in c)
 w=[F()]*7
 for i,x in enumerate(c):
  for j,y in enumerate(e):w[i+j]+=x*y
 return reduce(w)
def add(*w):return tuple(map(sum,zip(*w)))
def minus(c,e):return tuple(u-v for u,v in zip(c,e))
def num(v):return (F(v),F(),F(),F())
@lru_cache(None)
def inv(v):
 if not any(v[1:]):return num(1/v[0])
 p=sy.invert(sy.Poly.from_list(v[::-1],gens=Y,domain=sy.QQ),H)
 out=reduce([F(str(x))for x in p.all_coeffs()[::-1]])
 ok(mul(out,v)==num(1),'inverse');return out
def val(x):return mul(reduce(x[0]),inv(reduce(x[1])))if isinstance(x,list)else num(x)
powers=[(a**i,b**i)for i in range(4)]
@lru_cache(None)
def sign(u):
 if not any(u):return 0
 low=sum(c*d[int(c<0)]for c,d in zip(u,powers));high=sum(c*d[int(c>=0)]for c,d in zip(u,powers))
 if low>0:return 1
 if high<0:return -1
 raise ValueError('root interval insufficient')
def scalar(u,v):return add(*(mul(i,j)for i,j in zip(u,v)))
def dist(u,v):
 h=[minus(i,j)for i,j in zip(u,v)];return scalar(h,h)
def point(x):
 ok(len(x)==3 and all(sign(minus(num(B),c))>=0 and sign(add(num(B),c))>=0 for c in x),'pose bound')
def center(e,v):return tuple(add(num(k),h if e>=4 else num(0))for k,h in zip(D['offsets'][e],v))
def word(m):return ''.join(map(str,sorted(m)))
def valid(m,z):
 ok(len(set(m))==len(m)==4 and all(0<=k<8 for k in m)and sum(k<4 for k in m)==2 and int(0 in m)==z,'matching')
def fits(m,z,x,v,g):
 valid(m,z);point(x);point(v)
 c=[dist(x,center(k,v))for k in m]
 ok(all(sign(minus(g,i))>=0 for i in c),'distance')
 return c
y=reduce([0,1]);v=(num(-B),y,num(B));h=val(D['t'])
ok(h==mul(dist(center(1,v),center(6,v)),num(F(1,4))),'contact')
mm=mul(h,num(F(1,N*N)))
ok(sign(minus(mm,num(9)))>0 and sign(minus(num(49),mm))>0,'root inside squared band')
# Isolate the squared threshold directly from the input instead of using a saved answer.
lo_mm=sum(c*d[int(c<0)] for c,d in zip(mm,powers))
hi_mm=sum(c*d[int(c>=0)] for c,d in zip(mm,powers))
ok(lo_mm<hi_mm and Q.count_roots(lo_mm,hi_mm)==1,'isolation of squared threshold')
w=num(0)
for i in orig:w=add(mul(w,mm),num(i))
ok(w==num(0),'polynomial identity')
cent=[sy.Matrix(z)+(sy.Matrix([-B,Y,B])if i>=4 else sy.zeros(3,1)) for i,z in enumerate(D['offsets'])]
U=sy.Matrix.hstack(cent[3]-cent[1],cent[5]-cent[1]);G=U.T*U;d=sy.Matrix([G[0,0],G[1,1]])
V=cent[6]-cent[1];f=sy.Poly(sy.cancel((d.T*G.inv()*d)[0]-V.dot(V)).as_numer_denom()[0],Y,domain=sy.QQ)
ok(sy.gcd(f,sy.Poly(G.det(),Y)).degree()==0 and H.monic()==f.monic(),'support equation')
A=sy.Poly(sy.resultant(f.as_expr(),4*N*N*T-V.dot(V),Y),T,domain=sy.QQ)
ok(Q.monic()==A.monic(),'elimination')
# Global pair, named private answer, complete partition of unlinked possibilities.
ok(len(D['global_w'])==2 and {e[0]for e in D['global_w']}=={0,1},'types')
for z,u,m,x in D['global_w']:fits(m,z,tuple(map(val,x)),tuple(map(val,u)),num(9*N*N))
fits(D['named'][0],1,tuple(map(val,D['named'][1])),v,num(9*N*N))
need={l+r for l in combinations((1,2,3),2)for r in combinations((4,5,6,7),2)}
slack={};by=defaultdict(list);weights={}
for m,P in D['exclude']:
 need.remove(tuple(m));valid(m,0)
 ok(len(P)<=4 and all(k in m for k,w in P),'support')
 name=word([k for k,w in P]);by[name].append(word(m))
 W=[val(w) for k,w in P];pts=[center(k,v) for k,w in P]
 ok(add(*W)==num(1) and all(sign(w)>0 for w in W),'weights')
 z=[add(*(mul(w,c)for w,c in zip(W,cx))) for cx in zip(*pts)]
 L=add(*(mul(w,dist(pt,z))for w,pt in zip(W,pts)))
 q=minus(L,h)
 ok(sign(q)>=0 and slack.get(name,q)==q,'lower bound')
 if sign(q)==0:
  point(z);ok(all(dist(pt,z)==h for pt in pts),'active contact')
 slack[name]=q
 if name in weights:ok(weights[name]==W,'constant weights per support')
 weights[name]=W
ok(not need,'missing exclusion')
# Traverse the actual cover, verifying all labels, split points and 1920 residuals.
cuts=[];leaf=[];corner=F(D['corner_sq']);vertices={};tests=0
def visit(n,l,r,path):
 global tests
 if n[0]=='s':
  ok(len(n[1])==8 and all(not any(a[1:]) for a in l+r),'dyadic')
  j=tuple(num((x[0]+z[0])/2)for x,z in zip(l,r))
  for i,t in enumerate(product((0,1),repeat=3)):
   visit(n[1][i],tuple(p[k]for p,k in zip(zip(l,j),t)),tuple(p[k]for p,k in zip(zip(j,r),t)),path+str(i))
 elif n[0]=='edge':
  ok(len(n)==3 and sign(minus(y,l[1]))>0 and sign(minus(r[1],y))>0,'split')
  visit(n[1],l,(r[0],y,r[2]),path+'L');visit(n[2],(l[0],y,l[2]),r,path+'R')
 else:
  ok(n[0]=='v'and len(n[1])==2 and {z for z,m,x in n[1]}=={0,1},'leaf')
  leaf.append((path,*[word(e[1])for e in sorted(n[1])]))
  cuts.append((path,l,r))
  for z,m,X in n[1]:
   ok(len(X)==8,'vertices')
   for vertex,x in zip(product(*zip(l,r)),X):
    c=fits(m,z,tuple(map(val,x)),vertex,h);tests+=len(c)
    if all(abs(e[0])==B and not any(e[1:])for e in vertex):
     ok(all(not any(e[1:])for e in c),'corner')
     vertices[tuple(int(q[0]/B)for q in vertex),z]=max(e[0]for e in c)
visit(D['cover'],(num(-B),)*3,(num(B),)*3,'')
ok(len(leaf)==30 and tests==1920 and len(vertices)==16 and max(vertices.values())==corner and sign(minus(h,num(corner)))>0,'corner upper bound')
# The exact comparison above proves strict separation without a stored cutoff.
print('The verified corner bound is strictly below the edge threshold.')
print('Algebraic root, contact equation and resultant verified.')
print('exclusions',len(D['exclude']),'cells',len(leaf),'residual tests',tests)
