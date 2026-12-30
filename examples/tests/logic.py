"""Finite falsification attempt for the binary criterion. No clinical data."""
from pathlib import Path
from itertools import product
from collections import Counter
import json
def classify(family):
 g=frozenset().union(*family)
 if len(g)<2:return 'IU'[len(g)]
 return 'R' if any(len(f)==1 for f in family) else 'P'
def verify():
 subsets=[frozenset(i for i,b in enumerate(v)if b)for v in product([0,1],repeat=4)]
 matrix=Counter()
 for bits in range(1<<len(subsets)):
  fs=[s for i,s in enumerate(subsets) if bits>>i&1]
  binary=[frozenset(int(i!=0)for i in s)for s in fs]
  c,h=classify(fs),classify(binary)
  agrees=c in 'IU' or (c=='R' and any(0 in s for s in fs))or (c=='P'and all(0 in s for s in fs if s))
  if (c==h)!=agrees:raise ValueError('projection discrepancy')
  matrix[c+h]+=1
 if sum(matrix.values())!=65536:raise ValueError('family count')
 out=dict(note='counts of abstract families of subsets, not a sampling distribution',checked=sum(matrix.values()),violations=0,full_then_binary=dict(sorted(matrix.items())))
 (Path(__file__).resolve().parents[1]/'results/Binary_logic.json').write_text(json.dumps(out,indent=2)+'\n')
 print(out)
if __name__=='__main__':verify()
