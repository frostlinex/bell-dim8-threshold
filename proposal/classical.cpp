// C++17. Integer proof by subdivision of a binary optimization.
// Each input case has n rows and m columns. For row mask X, maximize
//  sum_{i in X} a_i + sum_j max(0, b_j + sum_{i in X} c_ij).
// A positive maximum refutes the claimed inequality. No numerical tolerances.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <stdexcept>
using I = std::int64_t;
using U = std::uint64_t;
using std::max;
using std::min;
struct Check {
    static constexpr int N = 40;
    static constexpr I F = 1024; // upward rounding for slopes on the integer lattice
    I a[N]{},b[N]{},c[N][N]{},hi[N+1][N]{},lo[N+1][N]{},best=0;
    U arg=0, count=0, easy=0, secant=0;
    int n,m;
    static I coefficient() {
        I x;
        if(!(std::cin>>x) || x < -1000000 || x > 1000000) throw std::runtime_error("bad score");
        return x;
    }
    void visit(int r, I value, U mask) {
        ++count;
        I naive = value, now = value;
        for(int j=0;j<m;++j) {
            naive += max<I>(0,b[j]+hi[r][j]);
            now += max<I>(0,b[j]);
        }
        if (now>best) {best=now; arg=mask;}
        if (naive<=best) {++easy;return;}
        if (r==n) throw std::runtime_error("unresolved leaf");
        // For any continuation the jth argument t lies in [l,h].
        // Bound F*max(t,0) by its secant on [l,h], rounding the slope
        // up only when anchored at (l,0). Here t-l is nonnegative.
        I bound = F*value;
        I slope[N]{};
        for(int j=0;j<m;++j) {
            I l=b[j]+lo[r][j], h=b[j]+hi[r][j];
            if(h<=0) continue;
            if(l>=0) {slope[j]=F; bound+=F*b[j];}
            else {
                slope[j]=(F*h+(h-l)-1)/(h-l);
                bound+=slope[j]*(b[j]-l);
            }
        }
        for(int i=r;i<n;++i) {
            I coef = F*a[i];
            for(int j=0;j<m;++j) coef+=c[i][j]*slope[j];
            bound+=max<I>(0,coef);
        }
        if (bound<F*(best+1)) {++secant;return;}
        for(int j=0;j<m;++j)b[j]+=c[r][j];
        visit(r+1,value+a[r],mask | (U(1)<<r));
        for(int j=0;j<m;++j)b[j]-=c[r][j];
        visit(r+1,value,mask);
    }
    void run(int index) {
        if(!(std::cin>>n>>m) || n<0 || n>N || m<0 || m>N)throw std::runtime_error("bad dimensions");
        for(int i=0;i<n;i++) {a[i]=coefficient(); if(a[i]>0)throw std::runtime_error("row bound");}
        for(int j=0;j<m;j++){b[j]=coefficient(); if(b[j]>0)throw std::runtime_error("col bound");}
        for(int i=0;i<n;i++)for(int j=0;j<m;j++)c[i][j]=coefficient();
        for(int i=n-1;i>=0;--i)for(int j=0;j<m;j++){
            hi[i][j]=hi[i+1][j]+max<I>(c[i][j],0);
            lo[i][j]=lo[i+1][j]+min<I>(c[i][j],0);
        }
        visit(0,0,0);
        if(2*(easy+secant)!=count+1) throw std::runtime_error("incomplete binary tree");
        std::cout<<index<<" "<<n<<" "<<m<<" "<<best<<" "<<arg<<" "<<count<<" "<<easy<<" "<<secant<<"\n";
    }
};
int main(){
    int i;
    while(std::cin>>i) Check{}.run(i);
    return std::cin.eof()?0:1;
}
