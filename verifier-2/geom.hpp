// Independent geometry construction, from PROPOSAL.md only. Exact Eisenstein integers.
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <map>
#include <set>
typedef uint64_t u64; typedef int64_t i64;
struct E { i64 a,b; }; // a + b w,  w^2 = -1 - w
static inline E mul(E x,E y){ return { x.a*y.a - x.b*y.b, x.a*y.b + x.b*y.a - x.b*y.b }; }
static inline E add(E x,E y){ return {x.a+y.a,x.b+y.b}; }
static inline E conjE(E x){ return { x.a - x.b, -x.b }; } // conj(w)=w^2=-1-w
static inline i64 norm2(E x){ return x.a*x.a - x.a*x.b + x.b*x.b; }
#define REQ(c) do{ if(!(c)){ fprintf(stderr,"REQUIRE FAILED %s:%d %s\n",__FILE__,__LINE__,#c); exit(1);} }while(0)
struct Geom {
  std::vector<std::array<E,4>> ray; std::vector<i64> n2; // unnormalised, squared norm
  int orth[40][40]; u64 N[40]; // N[i]= mask of rays NOT orthogonal to i (includes i)
  std::vector<std::array<int,4>> ctx; u64 cm[40]; std::vector<int> of[40];
  int rel[40][40]; // contexts: 0 same, 1 meet in one ray, 2 disjoint
  Geom(){
    E W[3]={{1,0},{0,1},{-1,-1}};
    for(int i=0;i<4;i++){ std::array<E,4> v{}; v[i]={1,0}; ray.push_back(v); n2.push_back(1);}    
    int rows[4][4]={{0,1,1,1},{1,0,1,-1},{1,-1,0,1},{1,1,-1,0}};
    for(auto&r:rows) for(int a=0;a<3;a++) for(int b=0;b<3;b++){
      std::array<E,4> v; int k=0;
      for(int i=0;i<4;i++){ v[i]={r[i],0}; if(r[i]){ k++; if(k==2) v[i]=mul(v[i],W[a]); if(k==3) v[i]=mul(v[i],W[b]); } }
      ray.push_back(v); n2.push_back(3);
    }
    REQ(ray.size()==40);
    for(int i=0;i<40;i++){ i64 s=0; for(auto&e:ray[i]) s+=norm2(e); REQ(s==n2[i]); }
    for(int i=0;i<40;i++){ N[i]=0; for(int j=0;j<40;j++){ E s{0,0}; for(int k=0;k<4;k++) s=add(s,mul(conjE(ray[i][k]),ray[j][k]));
      i64 q=norm2(s), d=n2[i]*n2[j];
      if(i==j) REQ(q==d); else REQ(q==0 || 3*q==d); // overlap^2 in {0,1/3}
      orth[i][j]=(q==0); if(q) N[i]|=1ull<<j; } }
    for(int a=0;a<40;a++)for(int b=a+1;b<40;b++) if(orth[a][b]) for(int c=b+1;c<40;c++) if(orth[a][c]&&orth[b][c]) for(int d=c+1;d<40;d++) if(orth[a][d]&&orth[b][d]&&orth[c][d]) ctx.push_back({a,b,c,d});
    REQ(ctx.size()==40); REQ(std::is_sorted(ctx.begin(),ctx.end()));
    for(int i=0;i<40;i++){ cm[i]=0; for(int v:ctx[i]){ cm[i]|=1ull<<v; of[v].push_back(i);} }
    for(int i=0;i<40;i++){ REQ(of[i].size()==4); REQ(__builtin_popcountll(N[i])==28);}    
    int nd=0,nm=0; for(int i=0;i<40;i++)for(int j=0;j<40;j++){ int c=__builtin_popcountll(cm[i]&cm[j]); REQ(c==4||c==1||c==0); REQ((c==4)==(i==j)); rel[i][j]= c==4?0:(c==1?1:2); nd+=c==0; nm+=c==1; }
    REQ(nd==40*27); REQ(nm==40*12);
    // every orthogonal pair in exactly one tetrad, unique collinear point (GQ axiom)
    for(int i=0;i<40;i++)for(int j=0;j<40;j++) if(orth[i][j]){ int c=0; for(int k=0;k<40;k++) if((cm[k]>>i&1)&&(cm[k]>>j&1)) c++; REQ(c==1);}    
    for(int i=0;i<40;i++)for(int k=0;k<40;k++) if(!(cm[k]>>i&1)){ int c=0; for(int v:ctx[k]) c+=orth[i][v]; REQ(c==1);}    
  }
};
