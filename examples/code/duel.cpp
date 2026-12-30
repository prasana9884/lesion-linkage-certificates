// Common fixed-pose geometry. All dyadic subboxes use integer split points.
// Distances between admitted centers fit signed 64 bits, KKT arithmetic uses GMP.
#include <gmpxx.h>
#include "cadical.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <climits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using L=long; using Z=mpz_class; using Q=mpq_class;
using V=array<L,3>; using R=array<Q,3>; using Set=vector<int>;
static_assert(sizeof(L)>=8);
const L B=2000000,T=49000000000000L;
struct Box{V lo,hi;};
const Box cube{{-B,-B,-B},{B,B,B}};
struct Edge{int p,y;V c;};
struct Ball{Q t;R x;Set K;vector<Q> w;};
enum Count {POSE,LABEL,SEED,MATCH,SEEDMATCH,BALL,SEEDBALL,FACECALL,CELLS,BOXCOUNT,BOXCUT,RANKCUT,BRANCH,STABLE,PAIRTEST,PAIRCUT,CONFLICT,REUSE,UPDATE,PARTIAL,TERMINAL,CHOICE,SKIP,SPLIT,FLOOR,REVERT,FILTER,LEAF,FILTERCALL,DROP,RESIDUAL,HIT,INST,SATCALL,CLAUSE,DEC,CDCL,PROP,LEARN,UNSAT,NC};
static long counts[NC];static double deadline;static string result;
static double cpu(){timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static void pulse(){if(cpu()>deadline)throw runtime_error("timeout");}
static L ceilq(const Q &a){Z z;mpz_cdiv_q(z.get_mpz_t(),a.get_num_mpz_t(),a.get_den_mpz_t());return z.get_si();}
static L sq(L a){return a*a;}
static L d2(const V&a,const V&b){return sq(a[0]-b[0])+sq(a[1]-b[1])+sq(a[2]-b[2]);}
static Q dist(const V&a,const R&b){Q ans=0;for(int i=0;i<3;i++){Q z=b[i]-a[i];ans+=z*z;}return ans;}
static V clip(V x,const Box&b){for(int i=0;i<3;i++)x[i]=max(b.lo[i],min(x[i],b.hi[i]));return x;}
static V mid(const Box&b){V p;for(int i=0;i<3;i++)p[i]=b.lo[i]+(b.hi[i]-b.lo[i])/2;return p;}
static vector<Box> parts(Box b,int dep){int k=dep%3;Box a=b;L m=mid(b)[k];a.hi[k]=b.lo[k]=m;return {a,b};}
static L far2(V p,Box b){L z=0;for(int i=0;i<3;i++)z+=max(sq(p[i]-b.lo[i]),sq(p[i]-b.hi[i]));return z;}
static string ids(const Set&m){ostringstream s;s<<"[";for(int x:m)s<<x<<",";auto r=s.str();if(r.size()>1)r.pop_back();return r+"]";}
static string point(const R&x){ostringstream s;s<<"[\""<<x[0]<<"\",\""<<x[1]<<"\",\""<<x[2]<<"\"]";return s.str();}
static string weight(const Ball&b){ostringstream s;s<<"[";for(size_t i=0;i<b.K.size();i++)s<<(i?",":"")<<"["<<b.K[i]<<",\""<<b.w[i]<<"\"]";s<<"]";return s.str();}
struct MEB{
 const vector<Edge>&E; Box C;map<Set,Ball> cache;
 MEB(const vector<Edge>&g,Box b):E(g),C(b){}
 Ball rigid(const Set&I){
  counts[FACECALL]++;
  int m=int(I.size())-1;if(m>3)throw runtime_error("dimension");
  V a=E[I[0]].c;
  if(!m){V v=clip(a,C);return {Q(d2(v,a)),R{v[0],v[1],v[2]},I,{Q(1)}};}
  V u[3];for(int i=0;i<m;i++)for(int l=0;l<3;l++)u[i][l]=E[I[i+1]].c[l]-a[l];
  for(int f=0;f<27;f++){
   int h=f,k[3],n=0;V fixed{};
   for(int i=0;i<3;i++){k[i]=h%3;h/=3;if(!k[i])n++;else fixed[i]=k[i]==1?C.lo[i]:C.hi[i];}
   if(n<m)continue;
   Q G[3][4];bool ok=true;
   for(int i=0;i<m;i++){
    L b=0;for(int l=0;l<3;l++){b+=sq(u[i][l]);if(k[l])b-=2*(fixed[l]-a[l])*u[i][l];}
    G[i][m]=b;
    for(int j=0;j<m;j++){L z=0;for(int l=0;l<3;l++)if(!k[l])z+=2*u[i][l]*u[j][l];G[i][j]=z;}
   }
   for(int i=0;i<m;i++){
    Q v=G[i][i];if(v==0){ok=false;break;}
    for(int j=i;j<=m;j++)G[i][j]/=v;
    for(int r=0;r<m;r++)if(r!=i){Q e=G[r][i];for(int j=i;j<=m;j++)G[r][j]-=e*G[i][j];}
   }
   if(!ok)continue;
   vector<Q>w{1};for(int i=0;i<m;i++){w.push_back(G[i][m]);w[0]-=w.back();}
   if(*min_element(w.begin(),w.end())<=0)continue;
   R x;
   for(int l=0;l<3;l++){
    Q z=a[l];for(int i=0;i<m;i++)z+=w[i+1]*u[i][l];
    if(k[l]==0){x[l]=z;if(z<C.lo[l]||z>C.hi[l])ok=false;}
    else{x[l]=fixed[l];if((k[l]==1&&z>x[l])||(k[l]==2&&z<x[l]))ok=false;}
   }
   if(ok)return {dist(a,x),x,I,w};
  }
  throw runtime_error("basis");
 }
 Ball tiny(const Set&I){
  auto it=cache.find(I);if(it!=cache.end())return it->second;
  if(cache.size()>16000)cache.clear();
  if(I.size()>1)for(int j=int(I.size())-1;j>=0;j--){
   Set u=I;u.erase(u.begin()+j);Ball b=tiny(u);
   if(dist(E[I[j]].c,b.x)<=b.t)return cache[I]=b;
  }
  return cache[I]=rigid(I);
 }
 Ball solve(const Set&M){
  if(M.empty())throw runtime_error("empty");
  if(!(++counts[BALL]%32))pulse();
  Ball b=tiny({M[0]});
  while(true){
   Z den=1;for(int i=0;i<3;i++)mpz_lcm(den.get_mpz_t(),den.get_mpz_t(),b.x[i].get_den_mpz_t());
   Z x[3];for(int i=0;i<3;i++)x[i]=b.x[i].get_num()*(den/b.x[i].get_den());
   Z maxd=-1;int k=-1;
   for(int id:M){
    Z z=0;for(int j=0;j<3;j++){Z dx=den*E[id].c[j]-x[j];z+=dx*dx;}
    if(z>maxd||(z==maxd&&id>k)){maxd=z;k=id;}
   }
   if(maxd*b.t.get_den()<=b.t.get_num()*den*den)return b;
   Set K=b.K;K.push_back(k);sort(K.begin(),K.end());Ball p=tiny(K);
   if(p.t<=b.t)throw runtime_error("nonprogress");b=p;
  }
 }
};
static vector<Edge> read_edges(int*raw,int n){
 vector<Edge>E;for(int i=0;i<n;i++){int*r=raw+5*i;E.push_back({r[0],r[1],{r[2],r[3],r[4]}});}return E;
}
using Bundle=array<Set,2>;
struct Run{
 vector<Edge>E;int n,j,a,req[2],N,sz=1,mandatory=-1;bool rankA;
 Q floor,U=T+1;L cap=T+1,diam=4*(T+1);
 MEB global;Set primal;Ball opt;Bundle start;vector<int> seen,mt,head,tail;int mark=0;
 vector<L> scores;
 struct Cut{Set ids;vector<Q> w;};
 map<int,vector<Cut>> proof;
 vector<Cut>*cuts=nullptr;
 Run(int*raw,int n,int total,int q,int h,int child,int name,bool first,string f):
 E(read_edges(raw,total)),n(n),j(child),a(name),N(total),rankA(first),floor(f),global(E,cube){
  floor.canonicalize();req[0]=q-(a>0);req[1]=h;
  for(int k=0;k<N;k++){
   auto&e=E[k];sz=max(sz,max(e.p,e.y)+1);
   if(k<n&&(e.y==j||e.p==a)){if(e.y==j&&e.p==a)mandatory=k;continue;}
   start[k>=n].push_back(k);
  }
  seen.assign(sz,0);mt.resize(sz);head.resize(sz);tail.resize(N);scores.resize(N);
 }
 bool aug(int l){
  for(int k=head[l];k!=-1;k=tail[k]){
   int p=E[k].p;if(seen[p]==mark)continue;seen[p]=mark;
   if(mt[p]<0||aug(E[mt[p]].y)){mt[p]=k;return true;}
  }
  return false;
 }
 bool match(const Set&list,int need,Set*out=nullptr,int upto=-1){
  counts[MATCH]++;if(!need)return true;
  if(upto<0)upto=list.size();if(upto<need)return false;
  fill(head.begin(),head.end(),-1);fill(mt.begin(),mt.end(),-1);
  Set ys;ys.reserve(upto);
  for(int p=upto-1;p>=0;p--){int k=list[p],l=E[k].y;if(head[l]==-1)ys.push_back(l);tail[k]=head[l];head[l]=k;}
  if((int)ys.size()<need)return false;
  for(auto it=ys.rbegin();it!=ys.rend();++it){++mark;if(aug(*it)&&--need==0)break;}
  if(need>0)return false;
  if(out)for(int h:mt)if(h!=-1)out->push_back(h);
  return true;
 }
 void base(Set&m){if(mandatory>=0)m.push_back(mandatory);}
 bool rank(const Bundle&s,Set*m){
  counts[CHOICE]++; if(m)base(*m);
  return match(s[0],req[0],m)&&match(s[1],req[1],m);
 }
 void sortcost(Bundle&b,V p){
  for(auto&v:b){
   for(int k:v)scores[k]=d2(p,E[k].c);
   sort(v.begin(),v.end(),[&](int h,int k){return scores[h]==scores[k]?h<k:scores[h]<scores[k];});
  }
 }
 bool update(const Ball&b,const Set&M){
  if(b.t>=U)return false;
  U=b.t;primal=M;sort(primal.begin(),primal.end());opt=b;
  cap=ceilq(U);diam=ceilq(4*U);counts[UPDATE]++;return true;
 }
 bool propose(V p){
  counts[SEED]++;
  Bundle s=start;sortcost(s,p);Set M;base(M);
  for(int l=0;l<2;l++){
   if(!req[l])continue;
   int lo=req[l]-1,hi=s[l].size();
   while(hi-lo>1){int md=(lo+hi)/2;if(match(s[l],req[l],nullptr,md))hi=md;else lo=md;}
   if(!match(s[l],req[l],&M,hi))return false;
  }
  L t=0;for(int h:M)t=max(t,d2(p,E[h].c));
  if(t<=floor){update({Q(t),R{p[0],p[1],p[2]},{},{}},M);return true;}
  if(t>=cap&& !primal.empty())return false;
  counts[SEEDBALL]++;return update(global.solve(M),M);
 }
 void seeds(V v){
  long m=counts[MATCH];
  for(int l:{2,1,3,0,4}){
   V x;for(int k=0;k<3;k++)x[k]=v[k]*l/4;
   propose(x);if(U<=floor)break;
   if(l==2 && !primal.empty())for(int h=0;h<4;h++){
    V b;for(int k=0;k<3;k++)b[k]=lround(opt.x[k].get_d());
    if(!propose(b)||U<=floor)break;
   }
   if(U<=floor)break;
  }
  if(mandatory>=0&&U>floor){
   V c=clip(E[mandatory].c,cube);propose(c);
   for(int k=0;k<3;k++)c[k]=(c[k]+v[k])/2;
   if(U>floor)propose(c);
  }
  counts[SEEDMATCH]+=counts[MATCH]-m;
 }
 bool sparse(const Set&v,int need){
  if((int)v.size()<need)return false;
  if(need<2)return true;
  for(bool p:{true,false}){
   ++mark;int cnt=0;
   for(int k:v){int i=p?E[k].p:E[k].y;if(seen[i]!=mark){seen[i]=mark;if(++cnt>=need)break;}}
   if(cnt<need)return false;
  }
  return true;
 }
 void record(const Ball&b){
  counts[CONFLICT]++;cuts->push_back({b.K,b.w});
 }
 bool grow(const Set&M,MEB&balls){
  Ball b=balls.solve(M);
  if(b.t<U){
   if(update(global.solve(M),M))return true;
   throw runtime_error("invalid local minimum");
  }
  record(b);return false;
 }
 void conflict(const Bundle&s,MEB&balls,int lev){
  if(U<=floor)return;
  if(!(++counts[BRANCH]%64))pulse();
  Set M;if(!rank(s,&M)){counts[RANKCUT]++;return;}
  Set bad;
  for(auto it=cuts->rbegin();it!=cuts->rend();++it){
   if(all_of(it->ids.begin(),it->ids.end(),[&](int k){return find(M.begin(),M.end(),k)!=M.end();})){
    bad=it->ids;counts[REUSE]++;break;}
  }
  if(bad.empty()){
   Ball b=balls.solve(M);
   if(b.t<U){update(global.solve(M),M);if(U<=floor)return;}
   record(b);bad=b.K;
  }
  if(lev>N)throw runtime_error("depth");
  for(int k:bad){
   if(k==mandatory)continue;
   Bundle v=s;auto&l=v[k>=n];auto it=find(l.begin(),l.end(),k);
   if(it==l.end())throw runtime_error("conflict missing");
   l.erase(it);conflict(v,balls,lev+1);if(U<=floor)return;
  }
 }
 // Exact quota enumeration. In a spatial leaf, always-interior edges are
 // interchangeable subject to disjointness. Enumerate only possible contacts.
 Bundle live,soft;int side[2];Set must,fillers;vector<char> leftUsed,rightUsed;
 #include "allowed.hpp"
 #include "sat.hpp"
 bool compatible(int k,int layer){return !leftUsed[sz*layer+E[k].p]&&!rightUsed[sz*layer+E[k].y];}
 void markEdge(int k,int l,bool val){leftUsed[sz*l+E[k].p]=val;rightUsed[sz*l+E[k].y]=val;}
 bool enumerate(int stage,int pos,int need,MEB&balls){
  if(!(++counts[PARTIAL]%128))pulse();
  if(stage==2){
   Set M=must;M.insert(M.end(),fillers.begin(),fillers.end());
   counts[TERMINAL]++;return grow(M,balls);
  }
  int l=side[stage];auto&optlist=live[l];Set available;
  int old=fillers.size();
  if(need){
   for(int k:soft[l])if(compatible(k,l))available.push_back(k);
   if((int)(available.size()+optlist.size())-pos<need){counts[SKIP]++;return false;}
  }
  if(!need||((int)available.size()>=need&&match(available,need,&fillers))){
   counts[STABLE]++;
   bool improved=enumerate(stage+1,0,stage==0?req[side[1]]:0,balls);
   fillers.resize(old);return improved;
  }
  if(arm==2){
   Set rem=available;
   for(int u=pos;u<(int)optlist.size();++u)if(compatible(optlist[u],l))rem.push_back(optlist[u]);
   if(!sufficient(move(rem),l,need)){counts[RANKCUT]++;return false;}
  }
  int limit=min(int(optlist.size()),int(optlist.size()+available.size())-need+1);
  for(int p=pos;p<limit;p++){
   const int k=optlist[p];if(!compatible(k,l))continue;
   bool skip=false;
   for(int h:must){
    counts[PAIRTEST]++;
    if(d2(E[h].c,E[k].c)>=diam){
     counts[PAIRCUT]++;counts[CONFLICT]++;
     cuts->push_back({{h,k},{Q(1,2),Q(1,2)}});skip=true;break;
    }
   }
   if(skip)continue;
   must.push_back(k);markEdge(k,l,true);
   if(must.size()>=3 && (must.size()%2 || need==1)){
    Ball b=balls.solve(must);
    if(b.t>=U){record(b);skip=true;}
   }
   bool found=!skip&&enumerate(stage,p+1,need-1,balls);
   must.pop_back();markEdge(k,l,false);
   if(found)return true;
  }
  return false;
 }
 void quota(const Bundle&s,MEB&balls,Box b){
  leftUsed.resize(2*sz);rightUsed.resize(2*sz);
  for(;;){
   pulse();
   for(int l=0;l<2;l++){
    soft[l].clear();live[l].clear();
    for(int k:s[l]){
     if(d2(E[k].c,clip(E[k].c,b))>=cap)continue;
     if(far2(E[k].c,b)<cap)soft[l].push_back(k);
     else live[l].push_back(k);
    }
   }
   if(mandatory>=0&&d2(E[mandatory].c,clip(E[mandatory].c,b))>=cap)return;
   if(arm==2&&(!filter(0)||!filter(1))){counts[RANKCUT]++;return;}
   // Prefer a layer that needs more edges beyond its stable pool.
   auto pressure=[&](int l){return double(req[l]-int(soft[l].size()))/(1+live[l].size());};
   side[0]=pressure(0)>=pressure(1)?0:1;side[1]=1-side[0];
   must.clear();base(must);fillers.clear();
   if(!enumerate(0,0,req[side[0]],balls)||U<=floor)return;
   counts[REVERT]++;
  }
 }
 void visit(const Bundle&in,Box box,int dep,int id){
  if(U<=floor)return;
  if(!(++counts[CELLS]%64))pulse();
  if(mandatory>=0&&d2(E[mandatory].c,clip(E[mandatory].c,box))>=cap){counts[BOXCUT]++;return;}
  Bundle S;
  for(int l=0;l<2;l++){
   counts[BOXCOUNT]+=in[l].size();
   for(int k:in[l])if(d2(E[k].c,clip(E[k].c,box))<cap)S[l].push_back(k);
   if(!sparse(S[l],req[l])){counts[BOXCUT]++;return;}
  }
  int extra=int(S[0].size()+S[1].size())-req[0]-req[1];
  if(dep<18 && extra>6){
   if((rankA||arm==2)&&!rank(S,nullptr)){counts[RANKCUT]++;return;}
   counts[SPLIT]++;int idx=2*id;
   for(auto c:parts(box,dep))visit(S,c,dep+1,idx++);
   return;
  }
  counts[LEAF]++;
  sortcost(S,mid(box));MEB balls(E,box);cuts=&proof[id];
  if(rankA)conflict(S,balls,0);else quota(S,balls,box);
  if(cuts->empty())proof.erase(id);cuts=nullptr;
 }
 string solve(V v){
  counts[LABEL]++;pulse();
  // Common feasibility check before optimization.
  if((!a||mandatory>=0)&&rank(start,nullptr)){
   seeds(v);
   if(U>floor){if(arm==3)booleanSearch();else visit(start,cube,0,1);}
  }
  ostringstream o;o<<"[";
  if(U>T||primal.empty())o<<"null";
  else o<<"[\""<<U<<"\","<<ids(primal)<<","<<point(opt.x)<<","<<weight(opt)<<"]";
  if(U<=floor){counts[FLOOR]++;o<<",null]";}
  else{
   o<<",[\"local\",[";bool first=true;
   for(const auto &p:proof){
    if(!first)o<<",";first=false;
    o<<"["<<p.first<<",[";bool init=true;
    for(const auto&r:p.second){
     if(!init)o<<",";init=false;
     Ball b{};b.K=r.ids;b.w=r.w;o<<weight(b);
    }
    o<<"]]";
   }
   o<<"]]]";
  }
  return o.str();
 }
};
extern "C" void init(double d){deadline=d;fill(counts,counts+NC,0L);}
extern "C" void stats(long *p){copy(counts,counts+NC,p);}
extern "C" const char* solve(int*raw,int n,int N,int q,int w,int child,int parent,int method,int*vec,const char*goal){
 try{
  Run r(raw,n,N,q,w,child,parent,method==0,goal);r.arm=method;result=r.solve({vec[0],vec[1],vec[2]});
 }catch(exception&e){result="!"+string(e.what());}
 return result.c_str();
}
extern "C" const char* fixed_ball(int*raw,int N,int*links,int len){
 try{
  auto e=read_edges(raw,N);MEB b(e,cube);Set m(links,links+len);
  Ball z=b.solve(m);
  ostringstream o;o<<"[\""<<z.t<<"\","<<point(z.x)<<","<<weight(z)<<"]";result=o.str();
 }catch(exception&e){result="!"+string(e.what());}
 return result.c_str();
}
