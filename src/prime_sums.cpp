// Lemma 2.8(i), finite part. All endpoints are scaled by 2^40.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

using Wide=__int128_t;
using Int=std::int64_t;
constexpr Int scale=Int(1)<<40;
struct Bounds { Int lo, hi; };
Wide up(Wide a, Wide b) { return (a+b-1)/b; }   // a >= 0, b > 0

Bounds log_unit(int n, int d) {
    // d <= n <= 2d.  log(n/d) = 2 sum z^(2j+1)/(2j+1), z=(n-d)/(n+d).
    Int lo=Wide(n-d)*scale/(n+d), hi=up(Wide(n-d)*scale,n+d);
    Int z2lo=Wide(lo)*lo/scale, z2hi=up(Wide(hi)*hi,scale);
    Int power_lo=lo, power_hi=hi, sum_lo=0, sum_hi=0;
    for (int k=1; k<=27; k+=2) {
        sum_lo+=power_lo/k;
        sum_hi+=up(power_hi,k);
        power_lo=Wide(power_lo)*z2lo/scale;
        power_hi=up(Wide(power_hi)*z2hi,scale);
    }
    // The omitted tail, scaled by 2^40, is <= 2*2^40*(1/3)^29/(29*(1-1/9)) < 1.
    return {2*sum_lo,2*sum_hi+1};
}

Bounds ilog(int n) {
    static const Bounds ln2=log_unit(2,1);
    int k=0;
    while ((1<<(k+1))<=n) ++k;
    Bounds v=log_unit(n,1<<k);
    return {k*ln2.lo+v.lo,k*ln2.hi+v.hi};
}

int main() {
    constexpr int start=200000, stop=20000000;
    std::vector<bool> prime(stop+1,true);
    prime[0]=prime[1]=false;
    for (int p=2; p<=stop/p; ++p) {
        if (prime[p]) for (int i=p*p; i<=stop; i+=p) prime[i]=false;
    }
    std::vector<int> primes;
    for (int p=2; p<=stop; ++p) if (prime[p]) primes.push_back(p);
    std::size_t q=0, small=0;
    int blocks=0, worst=0, worst_end=0;
    Wide theta_hi=0, weighted_lo=0, harmonic_hi=0, small_lo=0, minimum=Wide(1)<<100;
    for (int left=start; left<=stop;) {
        int right=std::min(stop,left+std::max(1,left/100000)-1);
        while (q<primes.size() && primes[q]<=right) {
            int p=primes[q++];
            Bounds logp=ilog(p);
            theta_hi+=logp.hi;
            weighted_lo+=Wide(p-1)*logp.lo;
            harmonic_hi+=up(logp.hi,p-1);
        }
        while (small<primes.size() && Int(primes[small]-1)*(primes[small]-1)<right)
            small_lo+=ilog(primes[small++]-1).lo;
        // f1 increases: each middle summand is (1-(p-1)/x)log(p).
        Wide f1_hi=harmonic_hi+theta_hi-weighted_lo/right+
                    Wide(small)*ilog(right).hi-small_lo;
        Wide rhs_lo=Wide(left)*scale/2+
                    Wide(19)*left*scale*scale/(Wide(1000)*ilog(left).hi);
        Wide gap=rhs_lo-f1_hi;
        if (gap<=0) { std::cerr<<"undecided at "<<left<<"\n"; return 1; }
        if (gap<minimum) { minimum=gap; worst=left; worst_end=right; }
        left=right+1;
        ++blocks;
    }
    if (minimum>INT64_MAX) return 1;
    std::cout<<"{\"first\":"<<start<<",\"last\":"<<stop<<",\"integers\":"<<stop-start+1
             <<",\"blocks\":"<<blocks<<",\"primes\":"<<q<<",\"worst_block\":["<<worst<<","<<worst_end
             <<"],\"gap_lower_numerator\":"<<Int(minimum)<<",\"gap_denominator\":"<<scale<<"}\n";
}
