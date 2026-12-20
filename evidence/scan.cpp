// Reproduce the complete list of four-subsets without an independent role.
// Input is the little-endian vertices.bin produced by rebuild.cpp.
// Output order: vertex id, four slots, three canonical kernel masks. All ids
// start at zero. A mask refers to the minimizing order, not the slot order.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
using namespace std;
using State = array<array<int,3>,23>;
using Position = array<int,4>;
using Pattern = array<int,3>;
constexpr unsigned all_slots = (1u<<23)-1;

void check(bool condition, const char* message) {
    if (!condition) throw runtime_error(message);
}

int relation_mask(const State& x, const Position& slots, int role) {
    // Force exactly one nonzero relation, hence dimension three.
    int found = 0;
    for (int m=1; m<16; ++m) {
        int z=0;
        for (int j=0; j<4; ++j) if ((m>>j)&1) z ^= x[slots[j]][role];
        if (!z) {
            check(!found,"factor span of dimension below three");
            found=m;
        }
    }
    check(found!=0,"independent role in an exception");
    return found;
}

Pattern canonical(const State& x, Position slots) {
    Pattern best={16,16,16};
    do {
        Pattern r{};
        for (int a=0; a<3; ++a) r[a]=relation_mask(x,slots,a);
        sort(r.begin(),r.end());
        best=min(best,r);
    } while (next_permutation(slots.begin(),slots.end()));
    return best;
}

int main(int argc,char** argv) try {
    check(argc==3,"supply vertices.bin and a fresh output filename");
    check(!filesystem::exists(argv[2]),"output exists");
    ifstream input(argv[1],ios::binary);
    ofstream out(argv[2]);
    check(bool(input)&&bool(out),"input or output failure");
    size_t count=0, deficient=0, nonempty=0, maximum=0;
    map<Pattern,int> histogram;
    for (int v=0; v<60099; ++v) {
        State x;
        unsigned at[3][512]={};
        for (int i=0; i<23; ++i) for (int r=0; r<3; ++r) {
            const int a=input.get(), b=input.get();
            check(a>=0 && b>=0 && b<=1 && (a||b),"invalid factor");
            x[i][r]=a+256*b;
            at[r][x[i][r]] |= 1u<<i;
        }
        for (auto& role:at) for (unsigned slots:role)
            check(popcount(slots)<=2,"unexpected factor multiplicity");
        size_t here=0;
        for (int i=0; i<23; ++i) for (int j=i+1; j<23; ++j)
        for (int k=j+1; k<23; ++k) {
            count += 22-k;
            // Extend this increasing triple only by later slots. A dependent
            // role cannot reach dimension four. Each independent role restricts
            // the remaining candidates to its seven nonzero subset sums.
            unsigned candidates=all_slots & (~0u << (k+1));
            bool independent=false;
            for (int r=0; r<3; ++r) {
                const int a=x[i][r], b=x[j][r], c=x[k][r];
                if (a==b || a==c || b==c || (a^b^c)==0) continue;
                independent=true;
                const auto& t=at[r];
                candidates &= t[a]|t[b]|t[c]|t[a^b]|t[b^c]|t[a^c]|t[a^b^c];
                if (!candidates) break;
            }
            check(independent,"missing full triple role");
            for (; candidates; candidates &= candidates-1) {
                const int l=countr_zero(candidates);
                const auto p=canonical(x,{i,j,k,l});
                out<<v<<' '<<i<<' '<<j<<' '<<k<<' '<<l<<' '
                   <<p[0]<<' '<<p[1]<<' '<<p[2]<<'\n';
                ++histogram[p];
                ++here;
            }
        }
        nonempty += here!=0;
        maximum=max(maximum,here);
        deficient += here;
    }
    check(input.peek()==EOF && !input.bad(),"trailing input");
    out.close();
    check(bool(out),"write failed");
    check(count==60099ULL*8855 && deficient==74783 && histogram.size()==16,"count mismatch");
    cout<<"All "<<count<<", full "<<count-deficient<<", deficient "<<deficient
        <<", affected starts "<<nonempty<<", maximum per start "<<maximum<<"\n";
    for (auto [p,n]:histogram) cout<<p[0]<<" "<<p[1]<<" "<<p[2]<<" : "<<n<<'\n';
    cout<<"PASS\n";
    return 0;
} catch(const exception& e) {
    cerr<<"Rejected: "<<e.what()<<"\n";
    return 1;
}
