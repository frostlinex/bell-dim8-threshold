// Five strategies from PROPOSAL.md: raw score, and exact integer outcome counts over all 51840 automorphisms x 2 party orders.
#include "geom.hpp"
#include <functional>
#include <thread>
struct St{ int o[2][80]; }; // o[party][setting] in 0..4 (position in context; 4 default); setting 0..39 P, 40..79 F
int main(int argc,char**argv){ int nth=8; Geom G; const u64 ALL=(1ull<<40)-1;
  std::vector<std::array<uint8_t,40>> grp; { std::array<uint8_t,40> im{}; std::function<void(int,u64)> rec=[&](int k,u64 used){ if(k==40){ grp.push_back(im); return; } u64 cand=ALL&~used; for(int j=0;j<k;j++){ u64 nb=G.N[im[j]]; cand&= G.orth[j][k]? ~nb : nb; } while(cand){ int c=__builtin_ctzll(cand); cand&=cand-1; im[k]=c; rec(k+1,used|1ull<<c);} }; rec(0,0); } REQ(grp.size()==51840);
  std::map<u64,int> cid; for(int i=0;i<40;i++) cid[G.cm[i]]=i;
  auto lab=[&](std::initializer_list<int> L){ u64 m=0; for(int x:L) m|=1ull<<x; return m; };
  auto mark=[&](St&s,int p,int off,u64 L,std::vector<int> only){ for(int k=0;k<40;k++){ if(!only.empty()&&std::find(only.begin(),only.end(),k)==only.end()) continue; u64 x=G.cm[k]&L; if(x){ int r=__builtin_ctzll(x); for(int i=0;i<4;i++) if(G.ctx[k][i]==r) s.o[p][off+k]=i; } } };
  St S[5]; for(auto&s:S) for(auto&p:s.o) for(int&x:p) x=4;
  mark(S[0],0,0,lab({2,4,6,32,33,36,38}),{}); mark(S[0],1,0,lab({2,4,5,6,14,32,33}),{}); mark(S[0],1,40,lab({2,4,5,6,14,32,33}),{});
  mark(S[1],0,0,lab({5,7,8,10,24,25,29}),{}); mark(S[1],1,0,lab({1,3,4,11,24,25,29}),{}); mark(S[1],1,40,lab({1,3,4,11,24,25,29}),{});
  mark(S[2],0,0,lab({33,34,38}),{10,11,12,31,33,34,35,38,39}); u64 L3=lab({0,1,2,4,5,6,7,8,9,33,34,38}); mark(S[2],1,0,L3,{4,8}); mark(S[2],1,40,L3,{});
  mark(S[3],0,0,1,{0}); mark(S[3],1,40,G.N[0],{});
  mark(S[4],0,0,1,{0}); std::vector<int> dis; for(int k=0;k<40;k++) if(G.rel[0][k]==2) dis.push_back(k); mark(S[4],1,40,G.N[0],dis);
  auto score=[&](const St&s){ i64 z=0; for(int k=0;k<40;k++) for(int p=0;p<2;p++) if(s.o[p][k]<4) z-=33588; for(int a=0;a<80;a++) if(s.o[0][a]<4) for(int b=0;b<80;b++) if(s.o[1][b]<4){ int A=a%40,B=b%40,u=G.ctx[A][s.o[0][a]],v=G.ctx[B][s.o[1][b]]; bool m=G.rel[A][B]!=2; if(a<40&&b<40) z+= G.orth[u][v]?-67176:(u==v?-369:(m?-3528:3732)); else if(a>=40&&b>=40) z-=33588; else z+= G.orth[u][v]?-33588:(m?0:1244); } return z; };
  for(int i=0;i<5;i++){ int n[4]={0,0,0,0}; for(int k=0;k<80;k++){ n[k/40]+=S[i].o[0][k]<4; n[2+k/40]+=S[i].o[1][k]<4; } printf("strategy %d: marks A_P=%d A_F=%d B_P=%d B_F=%d raw score=%lld\n",i+1,n[0],n[1],n[2],n[3],score(S[i])); }
  std::vector<std::vector<uint32_t>> tab(5,std::vector<uint32_t>(80*80*25)); std::vector<std::thread> T;
  for(int t=0;t<nth;t++) T.emplace_back([&,t]{}); for(auto&t:T) t.join(); T.clear();
  // per strategy threads
  for(int i=0;i<5;i++) T.emplace_back([&,i]{ auto&J=tab[i]; for(auto&g:grp){ int ci[40]; for(int k=0;k<40;k++){ u64 m=0; for(int v:G.ctx[k]) m|=1ull<<g[v]; ci[k]=cid.find(m)->second; } St s; for(int p=0;p<2;p++) for(int k=0;k<80;k++){ int A=k%40,x=S[i].o[p][k],B=ci[A]; if(x<4){ int r=g[G.ctx[A][x]]; x=-1; for(int j=0;j<4;j++) if(G.ctx[B][j]==r) x=j; REQ(x>=0);} s.o[p][B+(k/40)*40]=x; }
      for(int a=0;a<80;a++) for(int b=0;b<80;b++){ J[(a*80+b)*25+s.o[0][a]*5+s.o[1][b]]++; J[(b*80+a)*25+s.o[1][b]*5+s.o[0][a]]++; } } });
  for(auto&t:T) t.join(); FILE*f=fopen("lhv.bin","wb"); for(auto&J:tab) fwrite(J.data(),4,J.size(),f); fclose(f); puts("counts written"); }
