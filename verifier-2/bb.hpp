#pragma once
// exact branch and bound with linear cost split over positive couplings; proves "no strictly positive score" or finds one.
#include "geom.hpp"
static const int SNG=-33588, PPid=-369, PPdis=3732, PPmeet=-3528, PFdis=1244;
struct BB{ int n; alignas(64) int32_t R[40][40],Pos[41][40]; int32_t lin[40]; u64 nodes; int32_t best; bool pos;
  void go(int i,int32_t L,const int32_t*__restrict s,const int32_t*__restrict z){ nodes++; int32_t cur=L,ub=0; const int32_t*P=Pos[i];
    // z_j = share of linear cost of chosen rows carried by column j ; sum_j z_j == L
    for(int j=0;j<40;j++){ int32_t a=s[j]; cur+=a>0?a:0; int32_t t=a+P[j]; ub+= z[j]+(t>0?t:0); } if(cur>best){best=cur;pos=true;} if(ub<=best||i==n) return;
    alignas(64) int32_t s2[40],z2[40]; const int32_t*r=R[i],*l=Lam[i]; for(int j=0;j<40;j++){ s2[j]=s[j]+r[j]; z2[j]=z[j]+l[j]; } go(i+1,L+lin[i],s2,z2); go(i+1,L,s,z); }
  alignas(64) int32_t Lam[40][40];
  void run(const Geom&G,u64 U,u64 V){ int CA[40],CB[40],na=0,nb=0; for(int i=0;i<40;i++){ if(G.cm[i]&U) CA[na++]=i; if(G.cm[i]&V) CB[nb++]=i; }
    int M[40][40],w[40]; for(int i=0;i<na;i++){ w[i]=SNG; for(int j=0;j<nb;j++){ int r=G.rel[CA[i]][CB[j]]; int c; if(r==2){c=PPdis; w[i]+=PFdis;} else if(r==0) c=PPid; else { int x=__builtin_ctzll(G.cm[CA[i]]&G.cm[CB[j]]); c=(U>>x&1)&&(V>>x&1)?PPid:PPmeet; } M[i][j]=c; } }
    bool al=na<=nb; n=al?na:nb; int m=al?nb:na; int ord[40],key[40]; for(int i=0;i<n;i++){ ord[i]=i; key[i]=0; for(int j=0;j<m;j++) key[i]+=std::abs(al?M[i][j]:M[j][i]); } std::stable_sort(ord,ord+n,[&](int x,int y){return key[x]>key[y];});
    for(int i=0;i<n;i++){ int o=ord[i]; lin[i]=al?w[o]:SNG; int np=0; for(int j=0;j<40;j++){ R[i][j]= j<m?(al?M[o][j]:M[j][o]):0; np+=R[i][j]>0; Lam[i][j]=0; } int rem=lin[i]; int k=0; if(np) for(int j=0;j<40;j++) if(R[i][j]>0){ int sh=rem/(np-k); Lam[i][j]=sh; rem-=sh; k++; } if(!np) Lam[i][0]=lin[i]; }
    for(int j=0;j<40;j++) Pos[n][j]=0; for(int i=n-1;i>=0;i--) for(int j=0;j<40;j++) Pos[i][j]=Pos[i+1][j]+std::max(0,R[i][j]+Lam[i][j]);
    alignas(64) int32_t s[40],z[40]; for(int j=0;j<40;j++){ s[j]= j<m?(al?SNG:w[j]):-(1<<24); z[j]=0; } best=0;pos=false;nodes=0; go(0,0,s,z); }
};
