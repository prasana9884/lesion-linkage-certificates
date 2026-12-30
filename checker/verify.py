"""Offline verification of selected three-visit profiles. Only use the documented, trusted input bundle.
This checks saved proofs. No discovery, image registration, external requests or timing."""
from pathlib import Path
from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction as F
import argparse,csv,gzip,hashlib,json,subprocess,sys
from audit import demand,graph,certify,B,L,T,projected,norm
from verify_edge import verify_edge
N=10**6
def get(p):
 if p.suffix=='.gz':
  with gzip.open(p,'rb')as f:return json.load(f)
 return json.loads(p.read_bytes())
def integrity(p):
 items={}
 for line in (p/'SHA256SUMS').read_text().splitlines():
  h,f=line.split('  ',1)
  demand(f==Path(f).name and f not in items,'bad manifest')
  demand(hashlib.sha256((p/f).read_bytes()).hexdigest()==h,f)
  items[f]=h
 demand(set(items)=={f.name for f in p.iterdir()}-{'SHA256SUMS'},'unexpected file')
def sets(p):
 demand(len(p)==3,'three lists')
 for series in p:
  idx=[i for i,x in series]
  demand(idx and idx==sorted(set(idx)) and all(type(k)is int and 0<k<100000 for k in idx),'local IDs')
  demand(all(len(x)==3 and all(type(v)is int for v in x)for i,x in series),'integer coordinates')
 demand(len(set(tuple(x) for i,x in p[2]))==len(p[2])>=3,'terminal points')
 return p
def leaves(c):
 if c[0]=='v':
  demand(sorted(int(a!=0)for a,m,x in c[1])==[0,1],'mixed leaf')
  return 1
 demand(c[0] in ['s','edge'],'non-leaf')
 return sum(leaves(x)for x in (c[1]if c[0]=='s'else c[1:]))
def check_edge(root,d,G,q,j):
 k=get(root/'edge.json')
 demand(q==[2,2] and j==1 and [e[:3]for e in G]==[(h,i,i)for h in (0,1)for i in range(1,5)],'edge labels')
 demand([list(e[-1])for e in G]==k['offsets'],'center offsets')
 demand(all(k[key]==d[key]for key in ['y','t','t_mm_poly','lo','hi','global_w','named','exclude','cover']),'worked case proof')
 subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('edge_detail.py')),str(root/'edge.json')],check=True)
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('folder',type=Path)
 ap.add_argument('--worked',action='store_true',help='Check only the documented worked case and its threshold.')
 ap.add_argument('--output',type=Path,help='Optional new output CSV with exact interval endpoints. Keep local.')
 args=ap.parse_args()
 root=args.folder.resolve()
 integrity(root)
 rec=get(root/'index.json');single=args.worked
 demand(single or ([a[0]for a in rec['marks']]==list(range(1,386)) and set(rec['prefixes'])=={str(i)for i in range(1,56)}),'study shape')
 selected=[a for a in rec['marks']if a[0]==4 or not single]
 demand(not single or len(selected)==1,'worked case')
 graphs={}; counts=Counter(); allout=[]; aux={};gaps={};multi={};seen=set()
 for number,p,j,logged in selected:
  pts=sets(rec['prefixes'][str(p)])
  demand(type(j)is int and j in dict(pts[1]) and (p,j)not in seen,'mark')
  seen.add((p,j))
  if p not in graphs:graphs[p]=graph(pts)
  G,q=graphs[p]
  d=get(root/f'{number:03}.json.gz')
  demand(sorted(int(r[0]>0) for r in d['global_w'])==[0,1],'global states')
  counts['mixed_cells']+=leaves(d['cover'])
  aux[number]=[dict(s)for s in pts]+[j]
  candidates={i:sum(max(0,abs(u-v)-B)**2 for u,v in zip(x,dict(pts[1])[j]))for i,x in pts[0]}
  possible={i for i,c in candidates.items() if c<=25*N*N}
  if len(possible)>1:multi[number]=possible
  if 'y' in d:
   if number==4:check_edge(root,d,G,q,j)
   status=verify_edge(d,G,q,j)
   expected=[['9','alpha','R'],['alpha','49','P']]
   demand(sum(c<=T for c in candidates.values())==1,'single screened name')
   counts['one_screen']+=1
   counts['edge']+=1
  else:
   status=certify(d,G,q,j)
   a,b,h=[F(d[key])/N**2 for key in ('start','end','upper')]
   demand(9<=a<=b<=h<=25,'window order')
   expected=[[str(x),str(y),z] for x,y,z in [(9,a,'U'if d.get('unique')else'?'),(a,b,'R'),(b,h,'?'),(h,49,'P')] if x<y]
   if a<b==h:counts['one_screen']+=int(sum(c<=h*N*N for c in candidates.values())==1)
   for x,y,z in expected:
    if z=='?':
     demand(number not in gaps,'multiple gaps')
     gaps[number]=(F(x),F(y),sum(c<F(y)*N*N for c in candidates.values()))
  demand(expected==logged,'class or endpoint disagreement')
  states=''.join(w for x,y,w in expected)
  demand(status['full']==int('?'not in states),'completion')
  counts['full']+=status['full'];counts['UR']+=states.count('UR');counts['RP']+=states.count('RP')
  counts['events_on_partial']+=int('?'in states)*(states.count('UR')+states.count('RP'))
  counts['with_event']+=int('UR'in states or 'RP'in states)
  for x,y,z in expected:allout.append([number,p,j,x,y,1,int(y=='49'),z])
 if not single:
  ex=get(root/'extra.json')
  must={(i,k)for i,a in multi.items()for k in a}
  many={i for i,t in gaps.items() if t[-1]>1}
  named_count=len(must)
  cells=defaultdict(set);residuals=0;nv=0
  for kind in ['named','unlinked']:
   for w in ex[kind]:
    idx=w['key'];P,X,Y,j=aux[idx]
    if kind=='named':
     a=w['parent'];must.remove((idx,a));t=F(25)
     u=projected([r-s for r,s in zip(P[a],X[j])])
     poses=[(u,u)]
    else:
     demand(idx in many,'unexpected auxiliary')
     a=0;cell=tuple(w['cell']);scale=F(w['scale']);t=F(w['left_mm2'])
     demand(len(cell)==3 and set(cell)<={0,1,2}and cell not in cells[idx]and t==gaps[idx][0]and 0<=scale<=1,'cell')
     cells[idx].add(cell)
     poses=[(v,tuple(h*scale for h in v)) for v in product(*[([-B,0],[0,B],[-B,B])[h]for h in cell])]
     nv+=len(poses)
    demand(len(w['links'])==2,'two layers')
    for h,(U,V) in enumerate(((P,X),(X,Y))):
     links=w['links'][h]
     demand(len({k for k,_ in links})==len(links)==len({k for _,k in links})==(min(len(U),len(V))+1)//2,'matching')
     if h==0:demand({k for k,l in links if l==j}==({a}if a else set()),'label')
     for v,x in poses:
      for i,k in links:
       err=sum((u-z+(-1)**h*(h*s-r))**2 for u,z,s,r in zip(U[i],V[k],v,x))
       demand(err<=t*N*N,'auxiliary distance')
       residuals+=int(a==0)
  demand(not must and set(cells)==many and all(s=={(2,2,2)}or s==set(product((0,1),repeat=3))for s in cells.values()),'missing evidence')
  demand(len(seen)==len(selected) and counts['full']+len(gaps)==len(selected),'accounting')
  print('Binary projection:',len(selected),'mixed global pairs,',len(gaps)-len(many),'injective gaps,',len(many),'unlinked covers,',nv,'vertices,',residuals,'residual tests,',named_count,'positive witnesses. Gaps remain unresolved.')
 if args.output:
  with args.output.open('x',newline='')as stream:
   f=csv.writer(stream);f.writerow(['query','prefix','marked_index','start_mm2','end_mm2','left_closed','right_closed','class']);f.writerows(allout)
 print('PASS:',len(selected),'queries',len(graphs),'prefixes',len(allout),'intervals',dict(counts))
if __name__=='__main__':main()
