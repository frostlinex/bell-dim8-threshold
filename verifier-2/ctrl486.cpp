// The note says raising the disjoint PP reward by one makes "the true local maximum 486". The closure lemma's inequality FAILS there (27*3733-3*33588=+27), so test it separately.
#include "geom.hpp"
#include "hash.hpp"
#include <unordered_set>
#include <thread>
#include <atomic>
#include <random>
#include <cmath>
#include <chrono>
static const int C0=33588,ID=-369,DI=3733,ME=-3528,FD=1244;
int main(){ auto t0=std::chrono::steady_clock::now(); auto el=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();}; Geom G; const u64 ALL=(1ull<<40)-1; auto C=[&](u64 S){ u64 r=ALL; while(S){ int i=__builtin_ctzll(S); S&=S-1; r&=G.N[i]; } return r; };
  // which Bob P marks with an orthogonal partner could still gain? exhaustively over partner patterns: needs all 27 disjoint contexts marked, exactly one orthogonal partner, no other non-disjoint mark
  printf("best gain of a Bob P mark having one orthogonal partner: %d ; adding any other non-disjoint mark: %d ; missing one disjoint mark: %d ; two orthogonal partners: %d\n",-C0-67176+27*DI,-C0-67176+27*DI+ID,-C0-67176+26*DI,-C0-2*67176+27*DI);
  int common=0; for(int a=0;a<40;a++)for(int b=0;b<40;b++) if(a!=b){ int c=0; for(int k=0;k<40;k++) c+=G.rel[a][k]==2&&G.rel[b][k]==2; common=std::max(common,c);} printf("max overlap of two 27-sets of disjoint contexts: %d (so two such Bob marks need >=36 Alice marks, impossible with 28)\n",common);
  std::unordered_set<u64,Mix> seen; seen.reserve(1<<21); std::vector<u64> q{ALL}; seen.insert(ALL); for(size_t h=0;h<q.size();h++) for(int s=0;s<40;s++){ u64 v=q[h]&G.N[s]; if(seen.insert(v).second) q.push_back(v); }
  // rest of the strategy: Alice exactly D(0)+X, no orthogonal pair with the other Bob marks -> lies in some closed (U,V)
  int best=INT32_MIN; long n=0; std::vector<int> D; for(int k=0;k<40;k++) if(G.rel[0][k]==2) D.push_back(k); for(u64 V:q){ u64 U=C(V); bool ok=true; for(int k:D) if(!(G.cm[k]&U)){ok=false;break;} if(!ok) continue; for(int X=0;X<40;X++) if(G.rel[0][X]!=2&&(G.cm[X]&U)){ n++; int z=0; auto A=D; A.push_back(X); for(int a:A){ z-=C0; for(int b=0;b<40;b++) if((G.cm[b]&V)&&G.rel[a][b]==2) z+=FD; } for(int b=0;b<40;b++) if(G.cm[b]&V){ int s=-C0; for(int a:A){ int r=G.rel[a][b]; if(r==2) s+=DI; else if(r==0) s+=ID; else { int x=__builtin_ctzll(G.cm[a]&G.cm[b]); s+=(U>>x&1)&&(V>>x&1)?ID:ME; } } if(s>0) z+=s; } best=std::max(best,z); } }
  printf("strategies with one orthogonal Bob mark: rest scores at most %d over %ld cases, total at most %d (note claims max 486) (%.1fs)\n",best,n,best+27,el());
  // raw annealing on the perturbed functional
  static int32_t T[40][4][320]; for(int A=0;A<40;A++)for(int o=0;o<4;o++)for(int B=0;B<40;B++)for(int v=0;v<4;v++){ int u=G.ctx[A][o],w=G.ctx[B][v]; bool dis=G.rel[A][B]==2,or_=G.orth[u][w]; T[A][o][B*4+v]=or_?-67176:(u==w?ID:(dis?DI:ME)); T[A][o][160+B*4+v]=or_?-33588:(dis?FD:0); }
  std::atomic<int> gb{0}; std::atomic<u64> ev{0}; std::vector<std::thread> th; for(int t=0;t<6;t++) th.emplace_back([&,t]{ std::mt19937_64 R(99+t); auto Un=[&]{return (R()>>11)*0x1.0p-53;}; u64 e=0; while(el()<30){ int x[40]; alignas(64) int32_t s[320]={}; int np=0; u64 pool=ALL; int k=1+R()%4; for(int i=0;i<k;i++) pool&=G.N[R()%40]; for(int i=0;i<40;i++){ x[i]=4; int c[4],m=0; for(int o=0;o<4;o++) if(pool>>G.ctx[i][o]&1) c[m++]=o; if(m&&Un()<0.8){ x[i]=c[R()%m]; np++; for(int j=0;j<320;j++) s[j]+=T[i][x[i]][j]; } }
      auto val=[&]{ int z=-C0*np; for(int j=0;j<80;j++){ int32_t a=std::max(std::max(s[4*j],s[4*j+1]),std::max(s[4*j+2],s[4*j+3])); if(j<40) a-=C0; z+=a>0?a:0; } return z; }; int cur=val(); for(int st=0;st<40000;st++){ double Tm=60000*std::pow(0.005,st/40000.0); int i=R()%40,o=R()%5; if(o==x[i]) continue; int old=x[i]; auto ap=[&](int f,int g){ for(int j=0;j<320;j++) s[j]+=(g<4?T[i][g][j]:0)-(f<4?T[i][f][j]:0); np+=(g<4)-(f<4); }; ap(old,o); int v=val(); e++; if(np==0) v=-1000000000; if(v>=cur||Un()<std::exp((v-cur)/Tm)){ cur=v; x[i]=o; int g=gb; while(v>g&&!gb.compare_exchange_weak(g,v)); } else ap(o,old); } } ev+=e; }); for(auto&t:th) t.join(); printf("raw annealing on the perturbed score: best %d after %.3g strategies (%.0fs)\n",(int)gb,(double)ev,el()); }
