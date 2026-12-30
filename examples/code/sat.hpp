// One solver per fixed terminal pose and requested name, no cross-query state.
struct Stopper:CaDiCaL::Terminator{bool terminate()override{return cpu()>deadline;}};
struct CNF {
 Stopper end;CaDiCaL::Solver s;int top;
 explicit CNF(int nv):top(nv){
  if(!s.set("seed",0)||!s.set("quiet",1))throw runtime_error("CaDiCaL option");
  s.connect_terminator(&end);
  for(int i=1;i<=nv;i++)s.freeze(i);
 }
 ~CNF(){
  counts[DEC]+=s.get_statistic_value("decisions");
  counts[CDCL]+=s.get_statistic_value("conflicts");
  counts[PROP]+=s.get_statistic_value("propagations");
  s.disconnect_terminator();
 }
 void clause(const Set& c){
  if(!(++counts[CLAUSE]%1024))pulse();
  for(int v:c)s.add(v);
  s.add(0);
 }
 void amo(const Set& v){
  if(v.size()<2)return;
  int prev=v.front();
  for(int i=1;i<(int)v.size();++i){
   clause({-prev,-v[i]});
   if(i+1<(int)v.size()){
    int z=++top;clause({-prev,z});clause({-v[i],z});prev=z;
   }
  }
 }
 // Output i-1 denotes at least i. Keep only thresholds through cap.
 Set total(const Set& v,int a,int b,int cap){
  if(b-a<=1)return Set(v.begin()+a,v.begin()+b);
  int m=(a+b)/2;
  Set l=total(v,a,m,cap),r=total(v,m,b,cap),out;
  int n=min(cap,b-a);
  while(int(out.size())<n)out.push_back(++top);
  for(int i=0;i<=(int)l.size();++i)for(int j=0;j<=(int)r.size()&&i+j<=n;++j){
   int h=i+j;
   if(h){Set p={out[h-1]};if(i)p.push_back(-l[i-1]);if(j)p.push_back(-r[j-1]);clause(p);}
   if(h<n){
    Set p={-out[h]};if(i<(int)l.size())p.push_back(l[i]);if(j<(int)r.size())p.push_back(r[j]);
    clause(p);
   }
  }
  return out;
 }
 void quota(Set v,int k){
  int n=(int)v.size();
  if(k<0||k>n){clause({});return;}
  if(k>n-k){for(auto &x:v)x=-x;k=n-k;}
  if(k==0){for(auto x:v)clause({-x});return;}
  auto t=total(v,0,n,k+1);clause({t[k-1]});clause({-t[k]});
 }
};
void booleanSearch(){
 pulse();counts[CELLS]++;counts[LEAF]++;counts[INST]++;
 CNF c(N);Set active;vector<char> eligible(N,false),dead(N,false);
 for(const auto& layer:start)for(int e:layer)eligible[e]=true;
 if(mandatory>=0){eligible[mandatory]=true;c.clause({mandatory+1});}
 vector<L> dist(N);
 for(int e=0;e<N;e++){
  dist[e]=d2(E[e].c,clip(E[e].c,cube));counts[BOXCOUNT]++;
  if(!eligible[e]||dist[e]>=cap){c.clause({-e-1});dead[e]=true;}
  else active.push_back(e);
 }
 for(int l=0;l<2;l++){
  Set vars;vector<Set> left(sz),right(sz);
  for(int e:start[l])if(!dead[e]){
   vars.push_back(e+1);left[E[e].p].push_back(e+1);right[E[e].y].push_back(e+1);
  }
  for(auto& v:left)c.amo(v);
  for(auto& v:right)c.amo(v);
  c.quota(vars,req[l]);
 }
 cuts=&proof[1];
 for(;;){
  pulse();counts[SATCALL]++;int st=c.s.solve();
  if(st==0)throw runtime_error(cpu()>deadline?"timeout":"SAT unknown");
  if(st==20){counts[UNSAT]++;break;}
  if(st!=10)throw runtime_error("unexpected SAT status");
  Set M;
  for(int e:active)if(c.s.val(e+1)>0)M.push_back(e);
  counts[TERMINAL]++;
  Ball b=global.solve(M);
  bool changed=update(b,M);
  if(U<=floor)break;
  if(b.K.empty()||b.K.size()>4)throw runtime_error("empty or oversized support");
  record(b);Set cut;for(int e:b.K)cut.push_back(-1-e);
  c.clause(cut);counts[LEARN]++;
  if(changed)for(int e:active)if(!dead[e]&&dist[e]>=cap){
   c.clause({-e-1});dead[e]=true;
  }
 }
 if(cuts->empty())proof.erase(1);
 cuts=nullptr;
}
