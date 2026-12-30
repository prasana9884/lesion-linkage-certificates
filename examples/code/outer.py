from engine import *
from math import isqrt
from fractions import Fraction
def order(inst,j,v=V0):
 return [0]+[i for _,i in sorted((sq(c,tuple(k//2 for k in v)),i)for i,h,c in inst[0] if h==j)]
from native import *
def point(z):return (z[1],z[2])
def minimum(r):return sorted((u[0],a)for a,u in r.items())
def lower(dat,low,high):
 mult={};wins=[]
 for v,(r,c,_)in dat.items():
  for a,z in r.items():
   if a not in mult or mult[a][0]>z[0]:mult[a]=(z[0],v,z)
  y=minimum(r)
  if len(y)>=2 and y[0][0]<y[1][0] and y[1][0]>L and y[1][1] in c:
   wins.append((y[0][0],y[1][0],v,y[0][1]))
 g=sorted((s,a) for a,(s,*_)in mult.items())
 if len(g)<2:return None
 start=max(g[1][0],low)
 end=start;path=[]
 while end<high:
  poss=[w for w in wins if w[0]<=end<w[1]]
  if not poss:break
  z=max(poss,key=lambda x:x[1]);path.append(z);end=z[1]
 return start,end,path,mult,g,wins
def compressed(dat,y):
 st,en,path,mult,g,wins=y
 globalw=[[a,mult[a][1],*point(mult[a][2])]for _,a in g[:2]]
 windows=[]
 for t,u,v,a in path:
  r,cs,_=dat[v]
  windows.append([t,u,v,a,point(r[a]),[[e,b]for e,b in cs.items() if e!=a],[[e,z[1],z[2],z[3]]for e,z in r.items() if e!=a and z[0]==u]])
 return globalw,windows
def cover(inst,j,dat,gate,depth=3):
 # Vertex values use integer proposals and exact fallback.
 pairs=defaultdict(list);known={};sites={}
 n=len(inst[0]);E,C,*_=fixed(inst,V0)
 g=gate.numerator//gate.denominator
 def keep(a,M,v,x):
  if M not in pairs[a]:pairs[a].append(M)
  known[M,v]=x
 for v,(r,c,_)in dat.items():
  for a,z in r.items():
   if z[0]<=gate:keep(a,z[1],v,z[2])
 @lru_cache(None)
 def data(v):
  f=fixed(inst,v)
  return f,Balls(f)
 def valid(M,v):
  if (M,v) in known:return known[M,v]
  f,b=data(v);cv=f[1]
  xt=tuple(u//2 for u in v)
  if all(sq(cv[k],xt)<=g for k in M):return xt
  if any(distbox(cv[k])>g for k in M):return
  if len(M)<31 and any(sq(cv[k],cv[i])>4*gate for k,i in combinations(M,2)):return
  if len(M)>=31:
   # cheap valid diameter rejection
   far=max(M,key=lambda i:sq(cv[i],xt))
   if any(sq(cv[i],cv[far])>4*gate for i in M):return
  t,x,_=b.solve(M)
  if t<=gate:return x
 def test(M,v):
  if (M,v) not in known:known[M,v]=valid(M,v)
  return known[M,v]
 def rec(box,d):
  V=corners(box);m=mid(box)
  chosen={}
  f,b=data(m)
  def candidate(a,M):
   X=[]
   for v in V:
    x=test(M,v)
    if x is None:return
    X.append(x)
   chosen[a]=(a,M,X)
  def affine(x,frac):
   X=[clamp(tuple(a+(b-k)*frac//2 for a,b,k in zip(x,v,m))) for v in V]
   G=[k for k in range(len(C)) if all(sq(data(v)[0][1][k],xx)<=g for v,xx in zip(V,X))]
   for a in order(inst,j,m):
    if a in chosen:continue
    M=choose(f,j,a,G)
    if M:
     chosen[a]=(a,M,X)
     if len(chosen)>=2:return True
   return False
  half=tuple(z//2 for z in m)
  if affine(half,1):return ['v',list(chosen.values())]
  def available():
   for a in list(pairs):
    if a in chosen:continue
    pool=sorted(pairs[a],key=lambda M:-sum(known.get((M,v)) is not None for v in V))
    for M in pool[:12]:
     candidate(a,M)
     if a in chosen:break
    if len(chosen)>=2:return True
   return False
  if available():return ['v',list(chosen.values())]
  for a in order(inst,j,m):
   if a in chosen:continue
   for x in (half,V0,m):
    u=best(f,j,a,x)
    if not u:continue
    M=u[1]
    if M in pairs[a]:continue
    if u[0]<=gate:keep(a,M,m,x)
    candidate(a,M)
    if a in chosen:break
    if len(C)>120:break
   if len(chosen)>=2:return ['v',list(chosen.values())]
  if d<=1 and len(C)<120:
   for a in order(inst,j,m):
    if a in chosen:continue
    for v in (m,)+V:
     F,b=data(v)
     if not choose(F,j,a,range(len(C))):continue
     u=improve((F,j,a,b),tuple(z//2 for z in v))
     if u and u[0]<=gate:
      keep(a,u[1],v,u[2])
      candidate(a,u[1])
      if a in chosen:break
    if len(chosen)>=2:return ['v',list(chosen.values())]
  if d<=0:raise Fail(box)
  sub=[]
  for bit in product((0,1),repeat=3):
   lo=tuple(m[k] if bit[k] else box[0][k]for k in AX)
   hi=tuple(box[1][k] if bit[k] else m[k]for k in AX)
   sub.append(rec((lo,hi),d-1))
  return ['s',sub]
 try:return rec(DOMAIN,depth),None
 except Fail as e:return None,e.args[0]
def walk(inst,j,method,extras=12):
 dat={}
 nodes=0
 def calculate(v):
  nonlocal nodes
  if v in dat:return
  dat[v]=limited(inst,j,v,method)
  nodes+=dat[v][2]
 if len(inst[0])>120:
  # Target the most adverse terminal pose first, then use the incumbent threshold
  # for positive tests only. A single private witness still needs ALL rival exclusions.
  anchor=next((c for a,h,c in inst[0] if h==j and a==order(inst,j)[1]),V0)
  floor=L
  for v in sorted(CORNERS,key=lambda v:-sq(v,anchor)):
   dat[v]=limited(inst,j,v,method,floor)
   nodes+=dat[v][2]
   f=minimum(dat[v][0])
   if len(f)>1:floor=max(floor,f[1][0])
 else:
  for v in CORNERS:calculate(v)
 def upper():
  return max([L]+[minimum(r)[1][0] for r,c,_ in dat.values()if len(r)>=2])
 high=upper()
 if high>L:calculate(V0)
 low=lower(dat,L,high)
 if not low:raise Fail()
 for i in range(extras):
  st,en,path,mult,g,wins=low
  if high==L or st==L and en>=high or len(inst[0])>120:break
  # target a private window that overlaps the current interval
  if i<6:
   if en<high:
    cands=[(abs(float(z[0]-en)),v) for v,(r,c,_)in dat.items()if len(r)>=2 for z in [minimum(r)[0]] if minimum(r)[1][0]>en]
   else:cands=[]
   vc=min(cands)[1]if cands else mult[g[1][1]][1]
   closest=sorted((sq(v,vc),v) for v in dat if v!=vc and dat[v][0] and minimum(dat[v][0])[0][0]<=en)
   v=next((mid((w,vc)) for _,w in closest if mid((w,vc))not in dat),None)
  else:v=None
  if v is None:
   v=next((w for w in product((-B,0,B),repeat=3) if w not in dat),None)
  if v is None:break
  calculate(v);high=upper();low=lower(dat,L,high)
 st,en,path,mult,g,wins=low
 unique=None
 cert,box=cover(inst,j,dat,high,depth=3)
 alt=high
 if cert is None:
  alt=max(25*S*S,high)
  cert,_=cover(inst,j,dat,alt,depth=2)
 if not cert:alt=None
 gl,priv=compressed(dat,low)
 return dict(unique=unique,upper=alt,try_upper=high,global_w=gl,private=priv,cover=cert,uncovered=box,nodes=stats()["nodes"],poses=len(dat),start=st,end=en)
