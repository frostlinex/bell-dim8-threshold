// Raw search on 5^80 x 5^80: Alice P and F arbitrary (F,F and orthogonal pairs allowed). Bob: exact per-setting best response. No closure assumption.
#include "geom.hpp"
#include <random>
#include <thread>
#include <atomic>
#include <chrono>
#include <cmath>
#include <mutex>
int main(int argc,char**argv){ int nth=argc>1?atoi(argv[1]):4; double lim=argc>2?atof(argv[2]):40; auto t0=std::chrono::steady_clock::now(); auto el=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
  Geom G; // contribution vectors: setting s(0..79), label o(0..3) -> 320 Bob entries: P (40x4) then F (40x4)
  static int32_t D[80][4][320]; for(int s=0;s<80;s++)for(int o=0;o<4;o++)for(int B=0;B<40;B++)for(int v=0;v<4;v++){ int A=s%40,u=G.ctx[A][o],w=G.ctx[B][v]; bool dis=G.rel[A][B]==2,or_=G.orth[u][w]; D[s][o][B*4+v]= s<40?(or_?-67176:(u==w?-369:(dis?3732:-3528))):(or_?-33588:(dis?1244:0)); D[s][o][160+B*4+v]= s<40?(or_?-33588:(dis?1244:0)):-33588; }
  std::atomic<u64> ev{0}; std::mutex mu; i64 gbest=INT64_MIN,gnt=INT64_MIN; std::map<std::array<int,4>,u64> zeros; std::vector<std::thread> T;
  for(int t=0;t<nth;t++) T.emplace_back([&,t]{ std::mt19937_64 R(777+t*1000003ull); auto U=[&]{return (R()>>11)*0x1.0p-53;}; int x[80]; alignas(64) int32_t s[320]; i64 best=INT64_MIN,bnt=INT64_MIN; u64 e=0; std::map<std::array<int,4>,u64> zz;
      auto val=[&](int np,bool det,int*nb)->int{ alignas(64) int32_t m[80]; for(int j=0;j<80;j++){ int32_t a=s[4*j]>s[4*j+1]?s[4*j]:s[4*j+1], b=s[4*j+2]>s[4*j+3]?s[4*j+2]:s[4*j+3]; m[j]=a>b?a:b; } int z=-33588*np; for(int j=0;j<40;j++){ int k=m[j]-33588; z+=k>0?k:0; } for(int j=40;j<80;j++) z+=m[j]>0?m[j]:0; if(det){ nb[0]=nb[1]=0; for(int j=0;j<40;j++) nb[0]+=m[j]-33588>0; for(int j=40;j<80;j++) nb[1]+=m[j]>0; } return z; };
      while(el()<lim){ int np=0; for(int i=0;i<320;i++) s[i]=0; int mode=R()%4; double pf=mode==0?0.3:0.0, dens=0.05+0.9*U(); // seeds: random labels, or labels drawn from C(random set)
        u64 pool=(1ull<<40)-1; if(mode>=2){ int k=1+R()%5; for(int i=0;i<k;i++) pool&=G.N[R()%40]; }
        for(int i=0;i<80;i++){ x[i]=4; if(i<40?U()<dens:U()<pf*dens){ int A=i%40; int c[4],n=0; for(int o=0;o<4;o++) if(pool>>G.ctx[A][o]&1) c[n++]=o; if(n) x[i]=c[R()%n]; } if(x[i]<4){ np+=i<40; for(int j=0;j<320;j++) s[j]+=D[i][x[i]][j]; } }
        int cur=val(np,false,nullptr); double T0=20000+60000*U(),T1=300; int steps=60000; for(int k=0;k<steps;k++){ double Tm=T0*std::pow(T1/T0,(double)k/steps); int i= (mode==0&&R()%3==0)?40+R()%40:R()%40; int o=R()%5; if(o==x[i]) continue; int old=x[i]; const int32_t*a=old<4?D[i][old]:nullptr,*b=o<4?D[i][o]:nullptr; if(a&&b) for(int j=0;j<320;j++) s[j]+=b[j]-a[j]; else if(b) for(int j=0;j<320;j++) s[j]+=b[j]; else for(int j=0;j<320;j++) s[j]-=a[j]; int dn=i<40?((o<4)-(old<4)):0; np+=dn; int v=val(np,false,nullptr); e++; if(np==0&&i<40){ /* forbid the trivial all-default Alice so the walk stays on nontrivial ground */ v=INT32_MIN/2; }
          if(v>=cur||U()<std::exp((v-cur)/Tm)){ cur=v; x[i]=o; if(v>best) best=v; if(np>0&&v>bnt) bnt=v; if(v==0){ int nb[2]; val(np,true,nb); int nf=0; for(int j=40;j<80;j++) nf+=x[j]<4; zz[{np,nf,nb[0],nb[1]}]++; } }
          else { if(a&&b) for(int j=0;j<320;j++) s[j]-=b[j]-a[j]; else if(b) for(int j=0;j<320;j++) s[j]-=b[j]; else for(int j=0;j<320;j++) s[j]+=a[j]; np-=dn; } } }
      std::lock_guard<std::mutex> l(mu); ev+=e; gbest=std::max(gbest,best); gnt=std::max(gnt,bnt); for(auto&p:zz) zeros[p.first]+=p.second; });
  for(auto&t:T) t.join(); printf("raw annealing: %.3g Alice strategies, each with Bob's exact best response over all 5^80; best score %lld; best with a nontrivial Alice P mark %lld\n",(double)ev,gbest,gnt); printf("zero-score optima met, (Alice P, Alice F, Bob P, Bob F marks) signatures: %zu:",zeros.size()); int n=0; for(auto&p:zeros){ if(n++<40) printf(" (%d,%d,%d,%d)",p.first[0],p.first[1],p.first[2],p.first[3]); } puts(""); }
