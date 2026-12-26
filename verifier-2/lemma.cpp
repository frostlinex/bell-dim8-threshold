// Brute-force test of the reduction: random sub-instances (few Alice contexts, few Bob contexts) and random coefficients.
// RAW optimum: all 5^(2 nA) Alice strategies, exact per-setting best response of Bob over all labels incl. orthogonal, FF etc.
// CLOSURE optimum: max over both party orders of closure-pair optimisation on the same sub-instance.
#include "geom.hpp"
#include "hash.hpp"
#include <unordered_set>
#include <random>
#include <thread>
#include <atomic>
#include <chrono>
#include <functional>
struct Co{ int S,ID,OR,DI,ME,FO,FD,FF; };
int main(int argc,char**argv){ int nth=3; double lim=argc>1?atof(argv[1]):35; auto t0=std::chrono::steady_clock::now(); auto el=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
  Geom G; const u64 ALL=(1ull<<40)-1; std::unordered_set<u64,Mix> seen; seen.reserve(1<<21); std::vector<u64> q{ALL}; seen.insert(ALL); for(size_t h=0;h<q.size();h++) for(int s=0;s<40;s++){ u64 v=q[h]&G.N[s]; if(seen.insert(v).second) q.push_back(v); }
  auto C=[&](u64 S){ u64 r=ALL; while(S){ int i=__builtin_ctzll(S); S&=S-1; r&=G.N[i]; } return r; };
  std::atomic<int> tests{0},pos{0},bad{0},viol{0},violdiff{0}; std::vector<std::thread> T;
  for(int t=0;t<nth;t++) T.emplace_back([&,t]{ std::mt19937_64 R(12345+t); while(el()<lim){ int na=4, nb=3+R()%8; std::vector<int> ca,cb,p(40); for(int i=0;i<40;i++)p[i]=i;
      // biased: choose contexts so that positives are common: pick Bob contexts mostly disjoint from Alice's
      std::shuffle(p.begin(),p.end(),R); ca.assign(p.begin(),p.begin()+na); std::shuffle(p.begin(),p.end(),R); std::stable_sort(p.begin(),p.end(),[&](int x,int y){int a=0,b=0;for(int c:ca){a+=G.rel[c][x]==2;b+=G.rel[c][y]==2;}return a>b;}); int off=R()%6; cb.assign(p.begin()+off,p.begin()+off+nb);
      int mdA=0,mdB=0; for(int a:ca){int d=0;for(int b:cb)d+=G.rel[a][b]==2;mdA=std::max(mdA,d);} for(int b:cb){int d=0;for(int a:ca)d+=G.rel[a][b]==2;mdB=std::max(mdB,d);} int md=std::max(mdA,mdB);
      // coefficients at the exact edge of the lemma's conditions (or beyond, when 'break')
      bool brk=R()%6==0; Co c; c.DI=1+R()%50; c.FD=R()%30; c.S=-(int)(R()%60); c.ID=-(int)(R()%20); c.ME=-(int)(R()%40); c.FF=-md*c.FD; c.FO=-md*c.FD; c.OR=-std::max(0,md*c.DI+c.S); if(brk){ c.FF+=1+R()%10; if(c.OR<0) c.OR/=2; c.FO/=2; }
      // raw
      int nA=1; for(int i=0;i<2*na;i++) nA*=5; int best=INT32_MIN; int sP[10][4],sF[10][4]; 
      std::vector<std::array<std::array<int,2*10*4>,5>> D(2*na); for(int s=0;s<2*na;s++) for(int o=0;o<5;o++) for(int j=0;j<nb;j++) for(int v=0;v<4;v++){ int A=ca[s%na],B=cb[j]; int x=0,y=0; if(o<4){ int u=G.ctx[A][o],w=G.ctx[B][v]; bool dis=G.rel[A][B]==2; if(s<na){ x=G.orth[u][w]?c.OR:(u==w?c.ID:(dis?c.DI:c.ME)); y=G.orth[u][w]?c.FO:(dis?c.FD:0);} else { x=G.orth[u][w]?c.FO:(dis?c.FD:0); y=c.FF; } } D[s][o][j*4+v]=x; D[s][o][40+j*4+v]=y; }
      std::array<int,80> acc[9]; acc[0].fill(0); int dg[8]={0}; int sng[9]={0};
      // depth-first over raw strategies
      std::function<void(int)> rec; (void)sP;(void)sF;
      struct L{ static void go(int k,int n,int na,int nb,const std::vector<std::array<std::array<int,80>,5>>&D,std::array<int,80>*acc,int*sng,int S,int&best){ if(k==n){ int z=sng[k]; const int*a=acc[k].data(); for(int j=0;j<nb;j++){ int m=std::max(std::max(a[j*4],a[j*4+1]),std::max(a[j*4+2],a[j*4+3]))+S; if(m>0) z+=m; int f=std::max(std::max(a[40+j*4],a[41+j*4]),std::max(a[42+j*4],a[43+j*4])); if(f>0) z+=f; } if(z>best) best=z; return; }
          for(int o=0;o<5;o++){ sng[k+1]=sng[k]+(k<na&&o<4?S:0); if(o==4) acc[k+1]=acc[k]; else for(int i=0;i<80;i++) acc[k+1][i]=acc[k][i]+D[k][o][i]; go(k+1,n,na,nb,D,acc,sng,S,best); } } };
      L::go(0,2*na,na,nb,D,acc,sng,c.S,best); (void)dg;
      // closure optimum, both party orders. Loop over ALL 858,300 closed pairs (dedupe by traces on the sub-instance)
      int cl=INT32_MIN; for(int ord=0;ord<2;ord++){ auto&X=ord?cb:ca; auto&Y=ord?ca:cb; int nx=X.size(),ny=Y.size(); u64 rx=0,ry=0; for(int a:X)rx|=G.cm[a]; for(int b:Y)ry|=G.cm[b];
        // restricted closures: enumerate closed V via subsets of labels in rx (same Galois connection restricted)
        std::unordered_set<u64,Mix> sv; std::vector<u64> qq{ry}; sv.insert(ry); for(size_t h=0;h<qq.size();h++){ u64 x=rx; while(x){ int s=__builtin_ctzll(x); x&=x-1; u64 v=qq[h]&G.N[s]; if(sv.insert(v).second) qq.push_back(v);} }
        for(u64 V:qq){ u64 U=C(V)&rx; if(V==0) U=rx; int mx[16],my[16],kx=0,ky=0; for(int i=0;i<nx;i++) if(G.cm[X[i]]&U) mx[kx++]=X[i]; for(int j=0;j<ny;j++) if(G.cm[Y[j]]&V) my[ky++]=Y[j];
          bool en=kx<=ky; int n=en?kx:ky,m=en?ky:kx; int M[16][16],w[16]; for(int i=0;i<kx;i++){ w[i]=c.S; for(int j=0;j<ky;j++){ int A=mx[i],B=my[j]; int r=G.rel[A][B]; int val; if(r==2){val=c.DI;w[i]+=c.FD;} else if(r==0) val=c.ID; else { int xx=__builtin_ctzll(G.cm[A]&G.cm[B]); val=((U>>xx&1)&&(V>>xx&1))?c.ID:c.ME; } M[i][j]=val; } }
          for(int g=0;g<(1<<n);g++){ int z=0; for(int i=0;i<n;i++) if(g>>i&1) z+=en?w[i]:c.S; for(int j=0;j<m;j++){ int s=en?c.S:w[j]; for(int i=0;i<n;i++) if(g>>i&1) s+=en?M[i][j]:M[j][i]; if(s>0) z+=s; } if(z>cl) cl=z; } } }
      if(!brk){ tests++; pos+=best>0; if(best!=cl){ bad++; if(bad<5) printf("MISMATCH raw %d closure %d\n",best,cl);} } else { viol++; violdiff+=best!=cl; }
    } });
  for(auto&t:T) t.join(); printf("lemma brute-force: %d sub-instances satisfying the lemma's inequalities (%d with strictly positive optimum): mismatches %d.  Control with inequalities deliberately broken: %d instances, %d mismatches (test has power)\n",(int)tests,(int)pos,(int)bad,(int)viol,(int)violdiff); }
