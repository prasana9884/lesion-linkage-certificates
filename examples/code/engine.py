"""Exact before rounding. Costs internal to the program use (1e-6 mm)^2."""
from geometry import *
from data import CORNERS
import time,json,sys,os,resource,math,gzip
import itertools
from collections import Counter,defaultdict
L=9*S*S
V0=(0,0,0)
DOMAIN=((-B,)*3,(B,)*3)
def ingest(inp,k):
 inst,ids,seq,c=json.load(open(f'{inp}/{k}.json'))
 return [[(i,j,tuple(t)) for i,j,t in l] if type(l)==list else l for l in inst],ids,seq,c
def coords(x):
 d=math.lcm(*[a.denominator for a in x])
 return [int(i*d)for i in x]+[d]
def dists(C,x):
 a,b,c,d=coords(x)
 return [(a-i*d)**2+(b-j*d)**2+(c-k*d)**2 for i,j,k in C],d*d
def near(C,box):
 (a,b,c),(d,e,f)=box
 return [(i-d if i>d else a-i if i<a else 0)**2+(j-e if j>e else b-j if j<b else 0)**2+(k-f if k>f else c-k if k<c else 0)**2 for i,j,k in C]
def mid(box):return tuple((i+j)//2 for i,j in zip(*box))
def children(box,p):
 i,j=box;m=(i[p]+j[p])//2
 return [(i,j[:p]+(m,)+j[p+1:]),(i[:p]+(m,)+i[p+1:],j)]
def corners(box):return tuple(product(*zip(*box)))
def best(F,j,a,x,valid=None):
 # pick inserts edges for a layer in order of child appearance. Determine exact rank threshold.
 E,C,n,q,w=F
 d,h=dists(C,x)
 avail=sorted(range(len(C)) if valid is None else valid,key=d.__getitem__)
 def do(ks,q,a,j):
  hi=len(ks);lo=q-1
  if not pick(E,q,ks,a,j):return None
  while hi>lo+1:
   m=(lo+hi)//2
   if pick(E,q,ks[:m],a,j):hi=m
   else:lo=m
  return pick(E,q,ks[:hi],a,j)
 l=do([i for i in avail if i<n],q,a,j)
 if not l:return
 r=do([i for i in avail if i>=n],w,None,None)
 if not r:return
 M=tuple(sorted(l+r))
 return Q(max(d[i]for i in M),h),M,x
def improve(G,start=None):
 # Feasible upper only. Round the proposal, then minimize on the selected matching.
 F,j,a,b=G
 p=start or V0
 cand=best(F,j,a,p)
 if not cand:return None
 seen=set()
 for _ in range(7):
  if cand[1] in seen:break
  seen.add(cand[1])
  t,x,s=b.solve(cand[1])
  res=(t,cand[1],x,s)
  if t<=L:return res
  nxt=best(F,j,a,x)
  if nxt[0]>=t:return res
  cand=nxt
 return res
class Fail(Exception):pass
