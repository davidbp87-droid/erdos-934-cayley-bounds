// Second, independent implementation (C++17). Parameters are hardcoded here
// (not read from graphs.json) so a transcription error in either place shows up
// as a disagreement. Builds adjacency explicitly, BFS from every vertex,
// brute force over all edge pairs.
#include <bits/stdc++.h>
using namespace std;
struct G {int d,t,m,n,a; vector<pair<int,int>> gens; pair<int,int> inv; bool has_inv; int N,E;};
int main(){
 vector<G> gs = {
  {5,5,6,63,44,{{5,7},{4,58}},{3,14},true,378,945},
  {3,9,22,23,7,{{15,19}},{11,2},true,506,759},
  {3,10,20,41,36,{{9,31}},{10,21},true,820,1230},
  {4,7,16,51,10,{{6,19},{5,9}},{0,0},false,816,1632},
  {6,5,24,26,11,{{14,17},{3,10},{5,0}},{0,0},false,624,1872},
  {7,5,12,80,27,{{11,29},{2,23},{3,55}},{6,24},true,960,3360},
 };
 bool all=true;
 for(auto &g: gs){
  int m=g.m,n=g.n;
  vector<int> apow(m); apow[0]=1%n;
  for(int i=1;i<m;i++) apow[i]=apow[i-1]*g.a%n;
  auto mul=[&](pair<int,int> p,pair<int,int> q){
    return make_pair((p.first+q.first)%m,(p.second+apow[p.first]*q.second)%n);};
  auto inv=[&](pair<int,int> p){int ux=(m-p.first)%m;
    return make_pair(ux,(n-apow[ux]*p.second%n)%n);};
  vector<pair<int,int>> nb;
  for(auto &gen:g.gens){nb.push_back(gen);nb.push_back(inv(gen));}
  if(g.has_inv) nb.push_back(g.inv);
  int N=m*n;
  vector<vector<int>> adj(N);
  set<pair<int,int>> eset;
  for(int x=0;x<m;x++)for(int y=0;y<n;y++){
    int id=x*n+y;
    for(auto &gen:nb){auto w=mul({x,y},gen);int wid=w.first*n+w.second;
      adj[id].push_back(wid);
      eset.insert({min(id,wid),max(id,wid)});}
  }
  vector<pair<int,int>> edges(eset.begin(),eset.end());
  bool reg=true; for(auto &r:adj){sort(r.begin(),r.end());
    r.erase(unique(r.begin(),r.end()),r.end()); if((int)r.size()!=g.d)reg=false;}
  vector<vector<short>> D(N,vector<short>(N,-1));
  int diam=0; bool conn=true;
  vector<int> q(N);
  for(int s=0;s<N;s++){int qh=0,qt=0;q[qt++]=s;D[s][s]=0;
    while(qh<qt){int u=q[qh++];for(int w:adj[u])if(D[s][w]<0){D[s][w]=D[s][u]+1;q[qt++]=w;}}
    if(qt<N)conn=false;
    for(int v=0;v<N;v++)diam=max(diam,(int)D[s][v]);}
  int lined=0;
  for(size_t i=0;i<edges.size();i++)for(size_t j=i+1;j<edges.size();j++){
    int a1=edges[i].first,b1=edges[i].second,c=edges[j].first,dd=edges[j].second;
    int mm=min(min((int)D[a1][c],(int)D[a1][dd]),min((int)D[b1][c],(int)D[b1][dd]));
    lined=max(lined,mm+1);}
  bool ok = reg&&conn&&N==g.N&&(int)edges.size()==g.E&&lined<=g.t;
  all = all&&ok;
  printf("d=%d t=%d N=%d edges=%zu diam=%d line_diam=%d %s -> h_%d(%d) >= %zu\n",
    g.d,g.t,N,edges.size(),diam,lined,ok?"OK":"FAIL",g.t,g.d,edges.size()+1);
 }
 printf("ALL %s\n",all?"PASS":"FAIL");
 return all?0:1;
}
