// Exact maximization of each reduced problem by Gray-code enumeration.
// Input: number of cases, then for each A, B, Alice and Bob linear
// coefficients, and the A-by-B score matrix in row major order.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
using Vec = array<int,40>;
using Mat = array<Vec,40>;
using Mask = uint64_t;
static_assert(sizeof(int)>=4, "Requires 32-bit or larger int");

int main() {
    int cases;
    if (!(cin >> cases)) return 1;
    for (int c=0; c<cases; ++c) {
        int m,n;
        Vec a{}, b{};
        Mat W{};
        cin >> m >> n;
        assert(0<=m && m<=40 && 0<=n && n<=40);
        for (int i=0;i<m;++i) cin >> a[i];
        for (int i=0;i<n;++i) cin >> b[i];
        for (int i=0;i<m;++i)
            for (int j=0;j<n;++j) cin >> W[i][j];
        assert(cin && m<=n && m<=28);
        // Rows index the smaller side. For a fixed row subset, include each
        // column iff its gain is positive. Padded columns have zero gain.
        Mask limit = Mask(1)<<m, best_selection=0;
        int base=0, best=0;
        for (int j=0;j<n;++j) best+=max(0,b[j]);
        int runner=-100000000, ties=1;
        for (Mask t=1;t<limit;++t) {
            int r = __builtin_ctzll(t);
            int s = ((t>>(r+1))&1) ? -1 : 1; // bit r in t xor (t>>1)
            base+=s*a[r];
            int score=base;
            for (int j=0;j<40;++j) {
                b[j]+=s*W[r][j];
                score+=max(0,b[j]);
            }
            if (score>best) {
                runner=best;
                best=score;
                ties=1;
                best_selection=t^(t>>1);
            } else if (score==best) ++ties;
            else if (score>runner) runner=score;
        }
        cout << c << ' ' << best << ' ' << best_selection << ' ' << ties
             << ' ' << runner << ' ' << limit << '\n';
    }
}
