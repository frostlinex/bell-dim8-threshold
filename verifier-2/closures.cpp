#include "geom.hpp"
#include <unordered_set>
#include <functional>
int main(){
  Geom G; const u64 ALL=(1ull<<40)-1;
  auto C=[&](u64 S){ u64 r=ALL; while(S){ int i=__builtin_ctzll(S); S&=S-1; r&=G.N[i]; } return r; };
  printf("geometry OK. contexts: first %d %d %d %d last %d %d %d %d\n",G.ctx[0][0],G.ctx[0][1],G.ctx[0][2],G.ctx[0][3],G.ctx[39][0],G.ctx[39][1],G.ctx[39][2],G.ctx[39][3]);
  // Method 1: intersection-closure BFS of the family {N[i]}
  std::unordered_set<u64> seen; seen.reserve(1<<22); std::vector<u64> q; q.push_back(ALL); seen.insert(ALL);
  for(size_t h=0;h<q.size();h++) for(int s=0;s<40;s++){ u64 v=q[h]&G.N[s]; if(seen.insert(v).second) q.push_back(v); }
  printf("method1 (intersection BFS): %zu closed sets V=C(S)\n",q.size());
  for(u64 v:q) REQ(C(C(v))==v);
  // Method 2: Close-by-One with canonicity test (counting only)
  u64 cnt=0; std::function<void(u64,int)> cbo=[&](u64 U,int y){ cnt++; for(int j=y;j<40;j++) if(!(U>>j&1)){ u64 D=C(C(U|1ull<<j)); u64 low=(1ull<<j)-1; if((D&low)==(U&low)) cbo(D,j+1);} };
  cbo(C(C(0)),0);
  printf("method2 (Close-by-One):     %llu closed sets\n",cnt);
  // Method 3: Ganter NextClosure
  u64 A=C(C(0)), c3=1; while(A!=ALL){ bool ok=false; for(int i=39;i>=0;i--){ if(A>>i&1) continue; u64 low=(1ull<<i)-1; u64 B=C(C((A&low)|1ull<<i)); if((B&low&~A)==0){ A=B; ok=true; break; } } REQ(ok); c3++; }
  printf("method3 (NextClosure):      %llu closed sets\n",c3);
  std::map<std::pair<int,int>,int> hist; for(u64 v:q) hist[{__builtin_popcountll(C(v)),__builtin_popcountll(v)}]++;
  std::map<std::pair<int,int>,int> h2; int mn=0; for(u64 v:q){ u64 u=C(v); int a=0,b=0; for(int k=0;k<40;k++){ a+=(G.cm[k]&u)!=0; b+=(G.cm[k]&v)!=0; } h2[{a,b}]++; mn=std::max(mn,std::min(a,b)); }
  printf("(|U|,|V|) histogram:"); for(auto&p:hist) printf(" (%d,%d):%d",p.first.first,p.first.second,p.second); puts("");
  printf("(#ctx U,#ctx V) histogram:"); for(auto&p:h2) printf(" (%d,%d):%d",p.first.first,p.first.second,p.second); puts("");
  printf("max over pairs of min(#ctxU,#ctxV) = %d\n",mn);
}
