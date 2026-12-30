"""Exact constrained smallest enclosing balls. Coordinates in integer micro-mm.
Result b=(t,x,w), where w is a tuple of (edge index, dual weight).
"""
from itertools import product,combinations
from fractions import Fraction as Q
from functools import lru_cache
from data import S,B,check
from math import comb,lcm
AX=range(3)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sq(x,y):return sum((a-b)**2 for a,b in zip(x,y))
def distbox(c):return sum(max(0,abs(a)-B)**2 for a in c)
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def clamp(c):return tuple(max(-B,min(B,a)) for a in c)
external={"common_rank":0,"common_ball":0}
def pick(E,req,avail,tag=None,j=None):
 external["common_rank"]+=1
 # Return any rank witness satisfying the label. E records (parent,child).
 forced=[]
 if tag is not None and tag!=0:
  forced=[k for k in avail if E[k]==(tag,j)]
  if not forced:return None
  req-=1
 if req<=0:return forced
 G={};M={}
 for k in avail:
  i,h=E[k]
  if h!=j and i!=tag:G.setdefault(h,[]).append(k)
 def aug(h,seen):
  for k in G[h]:
   i=E[k][0]
   if i not in seen:
    seen.add(i)
    if i not in M or aug(E[M[i]][1],seen):
     M[i]=k
     return True
  return False
 for h in G:
  if aug(h,set()) and len(M)>=req:return forced+list(M.values())
 return None
T=49*S*S
def fixed(instance,v):
 A,D,q1,q2=instance
 E=[e[:2]for e in A+D];C=[e[2]for e in A]+[plus(e[2],v)for e in D]
 return E,C,len(A),q1,q2
def labels(instance,j):return [0]+sorted(i for i,h,_ in instance[0]if h==j)
def choose(F,j,a,idx):
 E,C,n,q,w=F
 A=pick(E,q,[i for i in idx if i<n],a,j)
 if A is None:return None
 D=pick(E,w,[i for i in idx if i>=n])
 if D is None:return None
 return tuple(sorted(A+D))
