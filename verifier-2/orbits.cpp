// Full automorphism group, orbit partition of ALL closure pairs, exact unpruned maximisation per orbit (Gray code on one side, exact best response on other).
#include "geom.hpp"
#include <unordered_set>
#include <unordered_map>
#include "hash.hpp"
#include <functional>
#include <thread>
#include <atomic>
#include <mutex>
#include <chrono>
static const int SNG=-33588, PPid=-369, PPorth=-67176, PPdis=3732, PPmeet=-3528, PForth=-33588, PFdis=1244, FFall=-33588;
int main(int argc,char**argv){
  int nth= argc>1?atoi(argv[1]):8; auto t0=std::chrono::steady_clock::now(); auto el=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
  Geom G; const u64 ALL=(1ull<<40)-1; auto C=[&](u64 S){ u64 r=ALL; while(S){ int i=__builtin_ctzll(S); S&=S-1; r&=G.N[i]; } return r; };
  // --- group by backtracking over the orthogonality graph
  std::vector<std::array<uint8_t,40>> grp; { std::array<uint8_t,40> im{}; std::function<void(int,u64)> rec=[&](int k,u64 used){ if(k==40){ grp.push_back(im); return; } u64 cand=ALL&~used; for(int j=0;j<k;j++){ u64 nb=G.N[im[j]]; cand&= G.orth[j][k]? ~nb : nb; } while(cand){ int c=__builtin_ctzll(cand); cand&=cand-1; im[k]=c; rec(k+1,used|1ull<<c);} }; rec(0,0); }
  printf("|Aut(orthogonality graph)| = %zu  (%.1fs)\n",grp.size(),el());
  // every element: orth preserved, contexts -> contexts, context relation preserved, hence functional preserved
  std::map<u64,int> cid; for(int i=0;i<40;i++) cid[G.cm[i]]=i;
  auto coefPP=[&](int A,int u,int B,int v){ if(G.orth[u][v]) return PPorth; if(u==v) return PPid; return G.rel[A][B]==2?PPdis:PPmeet; };
  auto coefPF=[&](int A,int u,int B,int v){ if(G.orth[u][v]) return PForth; return G.rel[A][B]==2?PFdis:0; };
  size_t full=0; for(size_t gi=0;gi<grp.size();gi++){ auto&g=grp[gi]; u64 seen=0; for(int i=0;i<40;i++) seen|=1ull<<g[i]; REQ(seen==ALL);
    for(int i=0;i<40;i++){ u64 m=0,x=G.N[i]; while(x){int j=__builtin_ctzll(x);x&=x-1;m|=1ull<<g[j];} REQ(m==G.N[g[i]]); }
    int ci[40]; for(int k=0;k<40;k++){ u64 m=0; for(int v:G.ctx[k]) m|=1ull<<g[v]; auto it=cid.find(m); REQ(it!=cid.end()); ci[k]=it->second; }
    for(int a=0;a<40;a++)for(int b=0;b<40;b++) REQ(G.rel[a][b]==G.rel[ci[a]][ci[b]]);
    if(gi%997==0){ full++; for(int A=0;A<40;A++)for(int u:G.ctx[A])for(int B=0;B<40;B++)for(int v:G.ctx[B]){ REQ(coefPP(A,u,B,v)==coefPP(ci[A],g[u],ci[B],g[v])); REQ(coefPF(A,u,B,v)==coefPF(ci[A],g[u],ci[B],g[v])); } }
  }
  printf("all %zu automorphisms preserve overlaps, tetrads, context relations; full 160x160 coefficient tables explicitly rechecked on %zu of them (%.1fs)\n",grp.size(),full,el());
  // --- all closed sets
  std::unordered_set<u64,Mix> seen; seen.reserve(1<<21); std::vector<u64> q{ALL}; seen.insert(ALL);
  for(size_t h=0;h<q.size();h++) for(int s=0;s<40;s++){ u64 v=q[h]&G.N[s]; if(seen.insert(v).second) q.push_back(v); }
  printf("closure pairs: %zu (%.1fs)\n",q.size(),el());
  // --- orbits: apply ALL group elements to representatives
  struct Orb{u64 U,V; size_t size,stab; int a,b; i64 best=0,second=0; u64 nopt=0; int bs=0; double t=0; i64 best2=INT64_MIN;}; std::vector<Orb> orb; std::unordered_set<u64,Mix> done; done.reserve(1<<21);
  for(u64 U:q){ if(done.count(U)) continue; Orb o; o.U=U; o.V=C(U); o.stab=0; size_t before=done.size(); for(auto&g:grp){ u64 m=0,x=U; while(x){int j=__builtin_ctzll(x);x&=x-1;m|=1ull<<g[j];} if(m==U) o.stab++; if(done.insert(m).second) REQ(seen.count(m)); } o.size=done.size()-before; REQ(o.size*o.stab==grp.size()); o.a=o.b=0; for(int k=0;k<40;k++){ o.a+=(G.cm[k]&o.U)!=0; o.b+=(G.cm[k]&o.V)!=0; } orb.push_back(o); }
  size_t tot=0; for(auto&o:orb) tot+=o.size; printf("orbits: %zu, sum of orbit sizes: %zu, equals total: %s (%.1fs)\n",orb.size(),tot,tot==q.size()?"YES":"NO",el()); REQ(tot==q.size());
  // --- exact maximisation
  std::vector<int> order(orb.size()); for(size_t i=0;i<orb.size();i++) order[i]=i; std::sort(order.begin(),order.end(),[&](int x,int y){return std::min(orb[x].a,orb[x].b)>std::min(orb[y].a,orb[y].b);});
  std::atomic<size_t> nx{0}; std::vector<std::thread> T; std::mutex mu;
  for(int t=0;t<nth;t++) T.emplace_back([&]{ for(;;){ size_t k=nx++; if(k>=order.size()) return; Orb&o=orb[order[k]]; auto s0=std::chrono::steady_clock::now();
      std::vector<int> CA,CB; for(int i=0;i<40;i++){ if(G.cm[i]&o.U) CA.push_back(i); if(G.cm[i]&o.V) CB.push_back(i);}      
      int na=CA.size(), nb=CB.size(); std::vector<std::vector<int>> M(na,std::vector<int>(nb)); std::vector<int> w(na,SNG);
      for(int i=0;i<na;i++)for(int j=0;j<nb;j++){ int A=CA[i],B=CB[j]; int val=INT32_MAX,pf=INT32_MAX; for(int u:G.ctx[A]) if(o.U>>u&1) for(int v:G.ctx[B]) if(o.V>>v&1){ REQ(!G.orth[u][v]); int c=coefPP(A,u,B,v), f=coefPF(A,u,B,v); REQ(val==INT32_MAX||val==c); REQ(pf==INT32_MAX||pf==f); val=c; pf=f; } REQ(val!=INT32_MAX); REQ(pf>=0); M[i][j]=val; w[i]+=pf; }
      auto solve=[&](bool alice,i64&best,u64&nopt,i64&second){ // enumerate subsets of one side; other side exact best response
        int n=alice?na:nb, m=alice?nb:na; alignas(64) int32_t R[40][40]={}, s[40]; int32_t lin[40]={}; for(int j=0;j<40;j++) s[j]=-(1<<24);
        for(int i=0;i<n;i++){ lin[i]=alice?w[i]:SNG; for(int j=0;j<m;j++) R[i][j]=alice?M[i][j]:M[j][i]; } for(int j=0;j<m;j++) s[j]=alice?SNG:w[j];
        int32_t L=0; int32_t bst=0; for(int j=0;j<m;j++) bst+=std::max(0,s[j]); int32_t sec=INT32_MIN; u64 cnt=1; u64 g=0;
        for(u64 c=1;c<(1ull<<n);c++){ int i=__builtin_ctzll(c); g^=1ull<<i; int32_t sum=0; const int32_t*r=R[i]; if(g>>i&1){ L+=lin[i]; for(int j=0;j<40;j++){ s[j]+=r[j]; sum+= s[j]>0?s[j]:0; } } else { L-=lin[i]; for(int j=0;j<40;j++){ s[j]-=r[j]; sum+= s[j]>0?s[j]:0; } }
          int32_t v=L+sum; if(__builtin_expect(v>=sec,0)){ if(v>bst){ sec=bst; bst=v; cnt=1; } else if(v==bst) cnt++; else if(v>sec) sec=v; } }
        best=bst; nopt=cnt; second=sec; };
      if(std::min(na,nb)>30){ REQ(false); }
      if(na<=nb){ solve(true,o.best,o.nopt,o.second); o.bs=0; if(nb<=22){ u64 c; i64 s; solve(false,o.best2,c,s);} } else { solve(false,o.best,o.nopt,o.second); o.bs=1; if(na<=22){ u64 c; i64 s; solve(true,o.best2,c,s);} }
      o.t=std::chrono::duration<double>(std::chrono::steady_clock::now()-s0).count();
    } });
  for(auto&t:T) t.join(); i64 gmax=INT64_MIN; size_t zero=0,cross=0; for(auto&o:orb){ gmax=std::max(gmax,o.best); zero+=o.best==0; if(o.best2!=INT64_MIN){ REQ(o.best2==o.best); cross++; } }
  printf("GLOBAL CLASSICAL MAXIMUM over all orbits = %lld ; orbits attaining it %zu ; %zu orbits cross-solved from the other side with equal optimum (%.1fs)\n",gmax,zero,cross,el());
  printf("|U| |V| ctxU ctxV size stab best nopt second\n"); for(auto&o:orb) printf("%2d %2d  %2d %2d  %6zu %6zu  %lld  %llu  %lld  U=%010llx V=%010llx\n",__builtin_popcountll(o.U),__builtin_popcountll(o.V),o.a,o.b,o.size,o.stab,o.best,o.nopt,o.second,o.U,o.V);
}
