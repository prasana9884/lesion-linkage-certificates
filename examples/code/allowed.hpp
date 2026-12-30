// Included as members of Run. A cache never outlives a single fixed pose/label.
// Keys contain layer, residual target and all eligible edge IDs. Endpoints of
// isolated vertices do not affect feasibility. Decisions never depend on hash collisions.
int arm=0;
map<Set,bool> cacheRank;
bool sufficient(Set rem,int l,int k){
 counts[RESIDUAL]++;
 sort(rem.begin(),rem.end()); rem.push_back(-1-l);rem.push_back(k);
 auto h=cacheRank.find(rem);
 if(h!=cacheRank.end()){counts[HIT]++;return h->second;}
 bool ok=match(rem,k,nullptr,int(rem.size())-2);
 if(cacheRank.size()>=4096)cacheRank.clear();
 cacheRank.emplace(move(rem),ok);return ok;
}
bool filter(int l){
 int k=req[l]; Set all=soft[l];all.insert(all.end(),live[l].begin(),live[l].end());
 counts[FILTERCALL]++;
 if(k==0){counts[DROP]+=all.size();live[l].clear();soft[l].clear();return true;}
 Set sol;
 if(k<0||!match(all,k,&sol))return false;
 vector<char> inside(N,false),admit(N,false);
 for(int e:sol)inside[e]=true;
 Set L(sz,-1),Rr(sz,-1); int m=0,r=0;
 for(int e:all){
  if(L[E[e].p]<0)L[E[e].p]=m++;
  if(Rr[E[e].y]<0)Rr[E[e].y]=r++;
 }
 // Compress away isolated vertices. Arbitrarily pair unused real vertices
 // with the opposite dummy vertices to extend the computed size-k matching.
 const int h=m+r-k,z=2*h;
 vector<Set> adj(z),rev(z);Set partner(z,-1);
 auto pairup=[&](int x,int y){partner[x]=h+y;partner[h+y]=x;};
 for(int e:sol)pairup(L[E[e].p],Rr[E[e].y]);
 int j1=r,j2=m;
 for(int i=0;i<m;i++)if(partner[i]<0)pairup(i,j1++);
 for(int j=0;j<r;j++)if(partner[h+j]<0)pairup(j2++,j);
 if(j1!=h||j2!=h)throw runtime_error("dummy count");
 auto arc=[&](int a,int b){
  b+=h;if(partner[a]==b)swap(a,b);
  adj[a].push_back(b);rev[b].push_back(a);
 };
 for(int e:all)arc(L[E[e].p],Rr[E[e].y]);
 for(int i=0;i<m;i++)for(int j=r;j<h;j++)arc(i,j);
 for(int i=m;i<h;i++)for(int j=0;j<r;j++)arc(i,j);
 Set order,component(z,-1);vector<char> done(z,false);
 auto dfs=[&](auto&& f,int i)->void{
  done[i]=true;for(int b:adj[i])if(!done[b])f(f,b);order.push_back(i);
 };
 auto label=[&](auto&& f,int i,int c)->void{
  component[i]=c;for(int b:rev[i])if(component[b]<0)f(f,b,c);
 };
 for(int i=0;i<z;i++)if(!done[i])dfs(dfs,i);
 for(auto i=order.rbegin();i!=order.rend();++i)if(component[*i]<0)label(label,*i,*i);
 for(int e:all)admit[e]=inside[e]||component[L[E[e].p]]==component[h+Rr[E[e].y]];
 for(Set *v:{&soft[l],&live[l]}){
  auto it=remove_if(v->begin(),v->end(),[&](int e){return !admit[e];});
  counts[DROP]+=v->end()-it;v->erase(it,v->end());
 }
 return true;
}
