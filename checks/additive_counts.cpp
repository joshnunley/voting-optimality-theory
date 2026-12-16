// Exact worst unit-capped regret on full rankings for n = 3,...,100.
// Enumerate three-candidate profiles up to sorting the first-choice counts.
// All matrix entries are in [0,200]. Intermediate products fit in int64_t.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>

using I = std::int64_t;
using Counts = std::array<int,6>;

int main() {
    std::cout << "voters,numerator,denominator,ABC,ACB,BAC,BCA,CAB,CBA\n";
    for (int n = 3; n <= 100; ++n) {
        Counts winner{};
        I num = 0, den = 1;
        for (int x = 0; x <= n; ++x) {
            for (int y = 0; y <= x && x + y <= n; ++y) {
                const int z = n - x - y;
                if (z > y) continue;
                for (int u = 0; u <= x; ++u) {
                    for (int v = 0; v <= y; ++v) {
                        for (int w = 0; w <= z; ++w) {
                            const I a=2*x+w, b=2*x+v;
                            const I c=2*y+z-w, d=2*y+u;
                            const I e=2*z+y-v, f=2*z+x-u;
                            const I q1=d*(e-f)+c*f;
                            const I q2=b*(f-e)+a*e;
                            const I q3=a*(d-c)+b*c;
                            if (q1 <= 0 || q2 <= 0 || q3 <= 0) continue;
                            const I top=a*d*e+b*c*f;
                            const I bottom=2*n*(q1+q2+q3);
                            if (top*den > num*bottom) {
                                num=top;
                                den=bottom;
                                winner={u,x-u,v,y-v,w,z-w};
                            }
                        }
                    }
                }
            }
        }
        assert(num*4 > den && num*1000 < den*279);
        const I g = std::gcd(num,den);
        std::cout << n << ',' << num/g << ',' << den/g;
        for (int k : winner) std::cout << ',' << k;
        std::cout << '\n';
    }
}
