"""Independent rational verifier. Standalone version for the reference cases.
All edge geometry, constraints, enumeration and cover logic below are separate.
Do not accept untrusted data as executable code. Python 3.11+.
"""

from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
import json,gzip,sys,csv,time,math
from pathlib import Path
from math import sqrt
B=2000000;L=9*10**12;T=49*10**12
V=tuple(product((-B,B),repeat=3))
def demand(ok,text='rejected'):
 if not ok:raise ValueError(text)
def projected(z):return tuple(max(-B,min(B,a)) for a in z)
def norm(p,x):return sum((a-b)*(a-b)for a,b in zip(p,x))
def graph(sets):
 p,x,y=sets
 q=[(min(len(v),len(w))+1)//2 for v,w in ((p,x),(x,y))]
 d=[]
 for h,(s,k)in enumerate(((p,x),(x,y))):
  for i,u in s:
   for j,v in k:
    c=tuple((-1)**h*(a-b)for a,b in zip(u,v))
    H=B*(h+1)
    if norm(c,[max(-H,min(H,t))for t in c])<=T:d.append((h,i,j,c))
 return d,q
def centers(G,v):
 return [tuple(x+y for x,y in zip(c,v))if h else c for h,i,j,c in G]
def point(x):
 p=tuple(map(Q,x));demand(len(p)==3 and projected(p)==p,'pose');return p
def edgeset(G,q,j,a,F):
 demand(all(type(i) is int and 0<=i<len(G) for i in F))
 for h in (0,1):
  D=[G[k]for k in F if G[k][0]==h]
  demand(len(D)==q[h]and len({e[1]for e in D})==len(D)==len({e[2]for e in D}),'matching')
  if h==0:demand(next((i for _,i,l,_ in D if l==j),0)==a,'answer')
def witness(C,M,x,t):
 x=point(x)
 demand(all(norm(C[i],x)<=t for i in M),'edge distance')
import ctypes as ct,resource,os
from array import array
from math import ceil
from itertools import chain
@lru_cache(None)
def lib():
 z=ct.CDLL(str(Path(__file__).resolve().with_name('verify.so')))
 p=ct.POINTER(ct.c_int)
 z.verify.argtypes=[p]+6*[ct.c_int]+[ct.c_longlong,p,ct.c_int,ct.c_int]
 z.verify.restype=ct.c_int
 return z
def dual(C,s,t):
 demand(1<=len(s)<=4)
 r=[(k,Q(w))for k,w in s]
 demand(all(0<=k<len(C)and w>0 for k,w in r) and sum(w for k,w in r)==1,'invalid weights')
 x=projected([sum(w*C[k][i]for k,w in r)for i in range(3)])
 # Weighted quadratic minimized at clipped barycenter. No equality assumption needed.
 b=sum(w*norm(C[k],x)for k,w in r)
 demand(b>=t,'weak conflict')
 return tuple(k for k,w in r)
def rejection(G,C,q,j,a,t,certificate):
 method=certificate[0]
 if method=='e':
  # Any possible quota matching must survive pairwise diameter tests.
  S=list(certificate[1]);depth=0
  for h,k in combinations(range(len(C)),2):
   if norm(C[h],C[k])>=4*t:S.append([(h,Q(1,2)),(k,Q(1,2))])
 elif method=='g':_,depth,S=certificate
 else:
  depth=0;S=[]
  def flatten(cert):
   if cert[0]=='r':return
   demand(cert[0]=='d','unexpected tree')
   S.append(cert[1])
   for c in cert[2]:flatten(c)
  flatten(certificate)
 demand(type(depth) is int and 0<=depth<=30)
 demand(all(0<i<10**5 and 0<k<10**5 for h,i,k,c in G),'endpoint')
 demand(all(abs(u)<=13000000 for c in C for u in c) and 0<t<=T,'integer range')
 cuts=set(dual(C,s,t)for s in S)
 demand(all(Q(u).denominator==1 for v in C for u in v),'non-integral exclusion input')
 R=array('i',(int(x) for (_,i,h,_),c in zip(G,C)for x in (i,h,*c)))
 W=array('i',(x for f in sorted(cuts)for x in [len(f),*f,*([0]*(4-len(f)))]))
 def view(r):return (ct.c_int*len(r)).from_buffer(r)
 z=lib().verify(view(R),len(G),sum(1 for h,*_ in G if h==0),*q,j,a,ceil(t),view(W),len(cuts),depth)
 demand(z>0,'unexcluded subdomain')
 return z
def boxproof(G,q,j,cert,t,left=(-B,)*3,right=(B,)*3):
 h,n=cert
 if h=='s':
  demand(len(n)==8,'missing subbox')
  mid=tuple((a+b)//2 for a,b in zip(left,right))
  return sum(boxproof(G,q,j,k,t,tuple((a,b)[f]for a,b,f in zip(left,mid,tag)),tuple((a,b)[f]for a,b,f in zip(mid,right,tag)))for tag,k in zip(product((0,1),repeat=3),n))
 demand(h=='v'and len(n)==2 and len({a for a,_,_ in n})==2,'missing second answer')
 for a,M,X in n:
  edgeset(G,q,j,a,M);demand(len(X)==8)
  for v,x in zip(product(*zip(left,right)),X):
   y=point(x);d=math.lcm(*[a.denominator for a in y]);b=[int(u*d)for u in y];limit=(t*d*d).__floor__()
   for e in M:
    h,_,_,c=G[e]
    demand(sum(((a+h*dv)*d-l)**2 for a,dv,l in zip(c,v,b))<=limit,'uncovered vertex')
 return 1
def certify(d,G,q,j):
 g=d['global_w'];a=Q(d['start']);b=Q(d['end']);p=Q(d['upper']) if d['upper']else None
 demand(L<=a<=b<=T)
 labels={0}|{i for h,i,k,_ in G if h==0 and k==j}
 demand(len(g)==2 and g[0][0]!=g[1][0])
 for idx,v,M,x in g:
  edgeset(G,q,j,idx,M);witness(centers(G,point(v)),M,x,a)
 lower=a;nc=0
 for lo,hi,v,fst,H,block,contacts in d['private']:
  t=Q(hi);demand(Q(lo)<=lower<t,'private gap')
  C=centers(G,point(v));edgeset(G,q,j,fst,H[0]);witness(C,*H,Q(lo))
  demand(set(r for r,s in block)==labels-{fst},'missing rival')
  for r,s in block:
   nc+=rejection(G,C,q,j,r,t,s)
  demand(contacts,'no contact')
  for x,M,y,s in contacts:
   demand(x!=fst);edgeset(G,q,j,x,M);witness(C,M,y,t);dual(C,s,t)
   demand(set(e for e,_ in s)<=set(M),'unrelated support')
  lower=t
 demand(lower==b)
 boxes=0
 if p:
  demand(b<=p<=T)
  boxes=boxproof(G,q,j,d['cover'],p)
 low=d.get('unique')
 if low:
  label,v,M,x,parts=low
  edgeset(G,q,j,label,M);witness(centers(G,point(v)),M,x,L)
  demand(set(u for u,_ in parts)==labels-{label},'missing global rival')
  for u,r in parts:
   nG=[y for y in G if not y[0]]
   nc+=rejection(nG,centers(nG,(0,0,0)),[q[0],0],j,u,a,r)
 start=L if low else a
 return dict(full=int(start==L and b==p),U=int(bool(low)),R=int(a<b),P=int(bool(p)),switch=int(a<b==p),boxes=boxes,verify_nodes=nc)
