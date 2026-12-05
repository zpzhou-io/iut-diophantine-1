// Corollary 4.4. Read dyadic band indices on stdin and emit one JSON record per band.
#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Word = unsigned long;
constexpr u32 mod1 = 8388607, mod2 = 8388605;

Z power(Word base, unsigned exponent) {
    Z result;
    mpz_ui_pow_ui(result.get_mpz_t(), base, exponent);
    return result;
}

Z root(const Z& value, unsigned exponent) {
    Z result;
    mpz_root(result.get_mpz_t(), value.get_mpz_t(), exponent);
    return result;
}

Word index_of(const Z& n) {
    if (!n.fits_ulong_p()) throw std::range_error("base exceeds unsigned long");
    return n.get_ui();
}

unsigned bits(const Z& n) { return mpz_sizeinbase(n.get_mpz_t(), 2); }
u32 mod(const Z& n, u32 q) { return mpz_fdiv_ui(n.get_mpz_t(), q); }
u32 subtract_mod(u32 c, u32 b, u32 q) { return c >= b ? c-b : c+(q-b); }

struct Residues {
    std::vector<u64> words;
    explicit Residues(u32 modulus) : words((modulus+63)/64) {}
    void insert(u32 i) { words[i/64] |= u64(1) << (i%64); }
    bool contains(u32 i) const { return (words[i/64] >> (i%64)) & 1; }
};

struct Power { Z value; Word base; unsigned exponent; u32 r1, r2; };
struct Stream { Word base, last; unsigned exponent; Z value; };

// Merge the sorted sequences of d-th powers; equal values need only one witness.
std::vector<Power> powers(const Z& low, const Z& high, unsigned m) {
    std::vector<Stream> streams;
    std::size_t capacity = 0;
    for (unsigned d=m; d<bits(high); ++d) {
        Word first = std::max<Word>(2, index_of(root(low-1, d))+1);
        Word last = index_of(root(high, d));
        if (first <= last) {
            streams.push_back({first, last, d, power(first,d)});
            capacity += last-first+1;
        }
    }
    auto later = [&](unsigned a, unsigned b) { return streams[a].value > streams[b].value; };
    std::priority_queue<unsigned,std::vector<unsigned>,decltype(later)> queue(later);
    for (unsigned i=0; i<streams.size(); ++i) queue.push(i);
    std::vector<Power> out;
    out.reserve(capacity);
    while (!queue.empty()) {
        unsigned i=queue.top();
        queue.pop();
        auto& s=streams[i];
        if (out.empty() || out.back().value!=s.value) {
            out.push_back({s.value,s.base,s.exponent,mod(s.value,mod1),mod(s.value,mod2)});
        } else if (out.back().exponent<s.exponent) {
            out.back().base=s.base;
            out.back().exponent=s.exponent;
        }
        if (s.base<s.last) {
            mpz_ui_pow_ui(s.value.get_mpz_t(), ++s.base, s.exponent);
            queue.push(i);
        }
    }
    return out;
}

struct Entry { u32 index, r1, r2; };
struct Counts {
    u64 c_values=0, pairs=0, parity=0, residue1=0, residue2=0, exact=0, primitive=0;
};

struct Search {
    unsigned m;
    Z limit, minimum, max_c, max_a;
    u32 parity_mod;
    Residues first{mod1}, second{mod2};

    Search(unsigned min_exp, unsigned height_bits) : m(min_exp), limit((Z(1)<<height_bits)-1),
        minimum(Z(1)<<m), max_c(root(limit/(minimum/2),2)), max_a(root(limit/2,3)),
        parity_mod(u32(1)<<m) {
        // Even on a 32-bit unsigned long all bases (including tile endpoints) fit.
        if (root(max_c,m)>(Z(1)<<30)) throw std::range_error("base too large");
        u64 representations=0;
        for (unsigned d=m; d<bits(max_c); ++d) representations+=index_of(root(max_c,d))-1;
        // A band has fewer than representations^2 ordered pairs; counters use uint64_t.
        if (representations>UINT32_MAX) throw std::range_error("too many powers");
        for (unsigned d=m; d<bits(max_a); ++d) {
            Word end=index_of(root(max_a,d));
            for (Word x=2; x<=end; ++x) {
                Z a=power(x,d);
                first.insert(mod(a,mod1));
                second.insert(mod(a,mod2));
            }
        }
    }

    // BC(C-B) decreases on [ceil(C/2), C]. The least admissible B increases with C.
    Z lower_b(const Z& c) const {
        Z left=(c+1)/2, right=c;
        if (left*c*(c-left)<=limit) return left;
        while (left<right) {
            Z mid=(left+right)/2;
            if (mid*c*(c-mid)<=limit) right=mid;
            else left=mid+1;
        }
        return left;
    }

    void tile(const Z& low, const Z& high, Counts& k, std::vector<std::string>& witnesses) const {
        Z from=std::max(minimum,lower_b(low));
        auto values=powers(from,high,m);
        if (values.size()>=UINT32_MAX) throw std::range_error("tile too large");
        std::vector<Entry> odd, even;
        std::vector<std::vector<Entry>> classes(parity_mod/2);
        std::vector<u32> even_before(values.size()+1);
        for (u32 i=0; i<values.size(); ++i) {
            const auto& v=values[i];
            Entry entry{i,v.r1,v.r2};
            if (mpz_odd_p(v.value.get_mpz_t())) {
                odd.push_back(entry);
                classes[(v.value.get_ui() & (parity_mod-1))/2].push_back(entry);
            } else {
                even.push_back(entry);
            }
            even_before[i+1]=even.size();
        }
        std::size_t lo=0, hi=0;
        Z half, cut, a, product, x, gcd;
        for (u32 ci=0; ci<values.size(); ++ci) {
            const auto& c=values[ci];
            if (c.value<low) continue;
            ++k.c_values;
            half=(c.value+1)/2;
            cut=c.value-minimum;
            while (hi<ci && values[hi].value<=cut) ++hi;
            while (lo<hi && values[lo].value<half) ++lo;
            while (lo<hi) {
                a=c.value-values[lo].value;
                product=values[lo].value*a;
                product*=c.value;
                if (product<=limit) break;
                ++lo;
            }
            if (lo==hi) continue;
            k.pairs+=hi-lo;

            auto visit=[&](auto begin, auto end) {
                k.parity+=end-begin;
                for (auto it=begin; it!=end; ++it) {
                    if (!first.contains(subtract_mod(c.r1,it->r1,mod1))) continue;
                    ++k.residue1;
                    if (!second.contains(subtract_mod(c.r2,it->r2,mod2))) continue;
                    ++k.residue2;
                    const auto& b=values[it->index];
                    a=c.value-b.value;
                    if (!mpz_perfect_power_p(a.get_mpz_t())) continue;
                    for (unsigned r=bits(a)-1; r>=m; --r) {
                        if (!mpz_root(x.get_mpz_t(),a.get_mpz_t(),r)) continue;
                        ++k.exact;
                        mpz_gcd(gcd.get_mpz_t(),b.value.get_mpz_t(),c.value.get_mpz_t());
                        if (gcd==1) ++k.primitive;
                        witnesses.push_back("["+x.get_str()+","+std::to_string(r)+","+
                                std::to_string(b.base)+","+std::to_string(b.exponent)+","+
                                std::to_string(c.base)+","+std::to_string(c.exponent)+"]");
                        break;
                    }
                }
            };
            if (mpz_even_p(c.value.get_mpz_t())) {
                visit(odd.begin()+(lo-even_before[lo]),odd.begin()+(hi-even_before[hi]));
            } else {
                visit(even.begin()+even_before[lo],even.begin()+even_before[hi]);
                // Odd B,C require even A, hence B == C mod 2^m.
                auto& group=classes[(c.value.get_ui() & (parity_mod-1))/2];
                auto before=[](const Entry& e,std::size_t i) { return e.index<i; };
                auto begin=std::lower_bound(group.begin(),group.end(),lo,before);
                auto end=std::lower_bound(begin,group.end(),hi,before);
                visit(begin,end);
            }
        }
    }

    void band(unsigned j) const {
        Z low=Z(1)<<j, high=2*low-1;
        if (low<2*minimum) low=2*minimum;
        high=std::min(high,max_c);
        if (low>high) throw std::range_error("empty band");
        Counts k;
        std::vector<std::string> witnesses;
        for (Z start=low; start<=high;) {
            Z stop=power(index_of(root(start,m))+32768,m)-1;
            stop=std::min(stop,high);
            tile(start,stop,k,witnesses);
            start=stop+1;
        }
        std::cout<<"{\"band\":"<<j<<",\"first\":"<<low<<",\"last\":"<<high
                 <<",\"c_values\":"<<k.c_values<<",\"pairs\":"<<k.pairs
                 <<",\"parity\":"<<k.parity<<",\"residue1\":"<<k.residue1
                 <<",\"residue2\":"<<k.residue2<<",\"exact\":"<<k.exact
                 <<",\"primitive\":"<<k.primitive<<",\"witnesses\":[";
        for (std::size_t i=0; i<witnesses.size(); ++i) std::cout<<(i?",":"")<<witnesses[i];
        std::cout<<"]}\n"<<std::flush;
    }
};

int main(int argc, char** argv) {
    try {
        if (argc!=3) throw std::invalid_argument("usage: search MIN_EXP HEIGHT_BITS < bands");
        const unsigned m=std::stoul(argv[1]), h=std::stoul(argv[2]);
        if (m<2 || m>9 || h<10 || h>527) throw std::range_error("unsupported parameters");
        Search search(m,h);
        unsigned j;
        while (std::cin>>j) {
            if (j>h) throw std::range_error("invalid dyadic exponent");
            search.band(j);
        }
        if (!std::cin.eof()) throw std::runtime_error("invalid band input");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
