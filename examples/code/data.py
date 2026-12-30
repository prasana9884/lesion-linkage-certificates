from pathlib import Path
import csv,io,hashlib,zipfile,itertools
from collections import defaultdict
from fractions import Fraction as F
S=10**6
B=2*S
CORNERS=tuple(itertools.product((-B,B), repeat=3))
DIGEST=None
def check(t,msg='invalid'):
 if not t:raise ValueError(msg)
def read(*a):
 raise RuntimeError('No observation loader in the mathematical test package')
def edges(seq):
 # center for middle pose x, second centres translated by terminal v
 P,X,Y=seq
 A=tuple((i,j,tuple(a-b for a,b in zip(p,x))) for i,p in P for j,x in X if sum(max(abs(c-d)-B,0)**2 for c,d in zip(p,x))<=49*S*S)
 D=tuple((i,j,tuple(b-a for a,b in zip(x,y))) for i,x in X for j,y in Y if sum(max(abs(c-d)-2*B,0)**2 for c,d in zip(x,y))<=49*S*S)
 return A,D, (min(len(P),len(X))+1)//2,(min(len(X),len(Y))+1)//2
