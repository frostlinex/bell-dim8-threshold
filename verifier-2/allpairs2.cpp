// NO symmetry reduction: every closure pair solved individually by exact branch and bound.
#include "bb.hpp"
#include "hash.hpp"
#include <unordered_set>
#include <thread>
#include <atomic>
#include <chrono>
int main(int argc,char**argv){ int nth=argc>1?atoi(argv[1]):8; auto t0=std::chrono::steady_clock::now(); auto el=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
  Geom G; const u64 ALL=(1ull<<40)-1; auto C=[&](u64 S){ u64 r=ALL; while(S){ int i=__builtin_ctzll(S); S&=S-1; r&=G.N[i]; } return r; };
  std::unordered_set<u64,Mix> seen; seen.reserve(1<<21); std::vector<u64> q{ALL}; seen.insert(ALL); for(size_t h=0;h<q.size();h++) for(int s=0;s<40;s++){ u64 v=q[h]&G.N[s]; if(seen.insert(v).second) q.push_back(v); }
  printf("closure pairs %zu (%.2fs)\n",q.size(),el()); std::atomic<size_t> nx{0}; std::atomic<u64> nodes{0},solved{0},positive{0}; std::vector<std::thread> T;
  for(int t=0;t<nth;t++) T.emplace_back([&]{ BB b; for(;;){ size_t k0=nx.fetch_add(64); if(k0>=q.size()) return; for(size_t k=k0;k<std::min(q.size(),k0+64);k++){ u64 V=q[k],U=C(V); REQ(C(U)==V); b.run(G,U,V); nodes+=b.nodes; solved++; positive+=b.pos; } } });
  for(auto&t:T) t.join(); printf("solved %llu of %zu pairs WITHOUT symmetry; nodes %.3g; pairs with a strictly positive score: %llu (%.1fs)\n",(u64)solved,q.size(),(double)nodes,(u64)positive,el()); }
