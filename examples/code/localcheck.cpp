// Independent validator. Rebuild the cover of strict-improvement x points.
// Match from left endpoints. Weak packing bound then alternating search.
// Obstructions contain only indices, their dual weights are audited in Python.
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <unordered_set>
#include <array>
using namespace std;
using num=long long;
using xyz=array<int,3>;
struct Validator {
 int *A,*supports,*offset,n,number,ns,levels,child,answer,quota[2],nodes;
 num ceiling;
 int size; unordered_map<int,pair<int*,int>> book;
 vector<int> reach,assign,first,tails,last;
 int tick=0;
 bool grow(int l){
  for(int e=first[l];e>=0;e=tails[e]){
   int r=A[5*e+1];
   if(reach[r]==tick)continue;
   reach[r]=tick;
   if(assign[r]<0||grow(A[5*assign[r]])){assign[r]=e;return true;}
  }
  return false;
 }
 bool extract(vector<int>const &allow,vector<int>&m){
  for(int part=1;part>=0;--part){
   fill(first.begin(),first.end(),-1);fill(assign.begin(),assign.end(),-1);
   auto need=quota[part];vector<int>left;
   bool found=part||answer==0;
   for(int edge:allow){
    if(int(edge>=n)!=part)continue;
    int p=A[5*edge],u=A[5*edge+1];
    if(!part&&(child==u||answer==p)){
     if(child==u&&answer==p){--need;found=true;m.push_back(edge);}
     continue;
    }
    if(first[p]==-1)left.push_back(p);
    tails[edge]=first[p];first[p]=edge;
   }
   if(!found || int(left.size())<need)return false;
   for(auto k:left){
    if(!need)break;
    tick++;if(grow(k))need--;
   }
   if(need)return false;
   for(int used:assign)if(used>=0)m.push_back(used);
  }
  return true;
 }
 bool prove(vector<int>const &allowed,xyz lower,xyz upper,int s,int id){
  if(++nodes>12000000)return false;
  vector<int> good;
  for(int k:allowed){
   num z=0;
   for(int a=0;a<3;a++){
    int c=A[5*k+a+2];int p=min(upper[a],max(c,lower[a]));
    z+=num(c-p)*(c-p);
   }
   if(z<ceiling)good.push_back(k);
  }
  vector<int>m;
  if(!extract(good,m))return true;
  auto ent=book.find(id);
  if(ent==book.end()){
   if(s>=18)return false;
   int axis=s%3;
   int split=lower[axis]+(upper[axis]-lower[axis])/2;
   xyz a=lower,b=upper;a[axis]=b[axis]=split;
   return prove(good,lower,b,s+1,id*2)&&prove(good,a,upper,s+1,id*2+1);
  }
  vector<bool>has(number,false);
  for(int x:m)has[x]=true;
  auto [pool,count]=ent->second;
  for(int h=count-1;h>=0;h--){
   int*pt=pool+5*h;
   if(!all_of(pt+1,pt+1+*pt,[&](int x){return has[x];}))continue;
   for(int k=1;k<=pt[0];k++){
    auto less=good;less.erase(find(less.begin(),less.end(),pt[k]));
    if(!prove(less,lower,upper,s,id))return false;
   }
   return true;
  }
  return false;
 }
};
extern "C" int verify(int *raw,int m,int n,int u,int w,int j,int a,num lim,int *sp,int ns,int depth){
 Validator z{};z.A=raw;z.number=m;z.n=n;z.quota[0]=u;z.quota[1]=w;z.child=j;z.answer=a;z.ceiling=lim;z.supports=sp;z.ns=ns;z.levels=depth;
 vector<int>edges;
 for(int e=0;e<m;e++){edges.push_back(e);z.size=max(z.size,1+max(raw[e*5],raw[e*5+1]));}
 z.reach.resize(z.size);z.assign.resize(z.size);z.first.resize(z.size);z.tails.resize(m);
 for(int k=0;k<ns;k++){int id=*sp++, count=*sp++;z.book[id]={sp,count};sp+=5*count;}
 return z.prove(edges,{-2000000,-2000000,-2000000},{2000000,2000000,2000000},0,1)?z.nodes:-z.nodes;
}
