// Exhaustive finite checks of the newly added discrete primitives.
#include "../code/duel.cpp"
#include <iostream>
int main(){
 init(1e90);long ranks=0,cnf=0,amo=0;
 for(int graph=0;graph<512;graph++){
  Set raw;for(int e=0;e<9;e++)if(graph>>e&1)
   raw.insert(raw.end(),{1+e/3,1+e%3,0,0,0});
  int n=raw.size()/5;
  for(int k=0;k<=3;k++){
   Run r(raw.data(),n,n,k,0,10,0,false,"-1");
   bool possible=false;Set ok(n,0);
   for(int s=0;s<(1<<n);s++){
    if(__builtin_popcount((unsigned)s)!=k)continue;
    set<int> l,u;
    for(int i=0;i<n;i++)if(s>>i&1){l.insert(raw[5*i]);u.insert(raw[5*i+1]);}
    if(int(l.size())!=k||int(u.size())!=k)continue;
    possible=true;for(int i=0;i<n;i++)if(s>>i&1)ok[i]=1;
   }
   for(int e=0;e<n;e++)(e%2?r.soft[0]:r.live[0]).push_back(e);
   if(r.filter(0)!=possible||r.sufficient(r.start[0],0,k)!=possible||
      r.sufficient(r.start[0],0,k)!=possible)throw runtime_error("rank disagreement");
   if(possible){
    Set actual(n,0);for(int i:r.live[0])actual[i]=1;for(int i:r.soft[0])actual[i]=1;
    if(actual!=ok)throw runtime_error("SCC disagreement");
   }
   ranks++;
  }
 }
 for(int n=0;n<=8;n++){
  Set vars;for(int i=1;i<=n;i++)vars.push_back(i);
  for(int k=-1;k<=n+1;k++){
   Run::CNF c(n);if(k<0)c.amo(vars);else c.quota(vars,k);
   for(int m=0;m<(1<<n);m++){
    int num=__builtin_popcount((unsigned)m);
    for(int i=0;i<n;i++)c.s.assume((m>>i&1)?i+1:-(i+1));
    bool expected=(k<0)?(num<=1):(num==k);
    if(c.s.solve()!=(expected?10:20))throw runtime_error("SAT counter disagreement");
    if(k<0)amo++;else cnf++;
   }
  }
 }
 cout<<"{\"graph_quota_checks\":"<<ranks<<",\"totalizer_checks\":"<<cnf<<",\"amo_checks\":"<<amo
     <<",\"rank_cache_hits\":"<<counts[HIT]<<",\"errors\":0}\n";
}
