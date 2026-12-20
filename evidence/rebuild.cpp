// Recover a closed set from signed sources reduced to binary trace coordinates.
// Every proposed transport is checked. Vertices are output, never input.
// C++20, unsigned __int128. Adapted from Clark’s earlier graph.cpp for this paper.
#include <queue>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using namespace std::filesystem;
using T = array<int,3>;
using State = array<T,23>;
using Sig = array<unsigned char,128>;
constexpr int N = 60099, S = 21585;
int transpose9[512], rk[512], mul[512][512], inv[512];
void require(bool ok,const string& msg) {
    if (!ok) throw runtime_error(msg);
}
int row(int a,int i){return (a>>(3*i))&7;}
int product(int a,int b){
    int out=0;
    for (int i=0;i<3;++i) for(int j=0;j<3;++j)
        if((row(a,i)>>j)&1) out ^= row(b,j)<<(3*i);
    return out;
}
void tables(){
    for(int a=0;a<512;++a){
        for(int i=0;i<9;++i) if((a>>i)&1) transpose9[a] |= 1<<(3*(i%3)+i/3);
        int span=0;
        for(int i=0;i<8;++i){
            int v=0;
            for(int j=0;j<3;++j) if((i>>j)&1) v ^= row(a,j);
            span |= 1<<v;
        }
        rk[a]=countr_zero(unsigned(popcount(unsigned(span))));
        for(int b=0;b<512;++b){
            mul[a][b]=product(a,b);
            if(mul[a][b]==273 && product(b,a)==273) inv[a]=b;
        }
        require((rk[a]==3)==(inv[a]!=0),"inverse");
    }
}
State read_state(ifstream& f){
    State x;
    for(T& t:x){
        for(int& a:t){
            int lo=f.get(), hi=f.get();
            require(lo>=0 && hi>=0 && hi<=1 && (lo||hi),"inactive or invalid word");
            a=lo+256*hi;
        }
    }
    return x;
}
void check_tensor(const State& x){
    int entry[9][9]={};
    for(auto [a,b,c]:x)
        for(int i=0;i<9;++i) if((a>>i)&1)
            for(int j=0;j<9;++j) if((b>>j)&1) entry[i][j]^=c;
    for(int i=0;i<9;++i) for(int j=0;j<9;++j)
        if(entry[i][j]!=(i%3==j/3 ? 1<<(3*(j%3)+i/3) : 0))
            throw runtime_error("trace multiplication fails");
}
// The two histograms have at most 23 and 253 entries per bin respectively.
// Minimize them together over the same role order. No hashes used as tests.
Sig signature(const State& x){
    Sig bins{};
    for(int i=0;i<23;++i) for(int j=0;j<=i;++j){
        int h=0;
        for(int r=0;r<3;++r) h=4*h+rk[x[i][r]^(j<i?x[j][r]:0)];
        ++bins[(j<i?64:0)+h];
    }
    Sig best=bins;
    T p={0,1,2};
    while(next_permutation(p.begin(),p.end())){
        Sig image{};
        for(int k=0;k<64;++k){
            T z={k/16,(k/4)%4,k%4};
            int m=16*z[p[0]]+4*z[p[1]]+z[p[2]];
            image[m]=bins[k];
            image[64+m]=bins[64+k];
        }
        best=min(best,image);
    }
    return best;
}
void paired(const State& x,int r){
    using Wide = unsigned __int128;
    Wide piv[81]={};
    for(const T& t:x){
        Wide v=0;
        for(int i=0;i<9;++i) if((t[r]>>i)&1) v|=Wide(t[(r+1)%3])<<(9*i);
        int j=0;
        while(v){
            if(v&1){
                if(!piv[j]){piv[j]=v;break;}
                v^=piv[j];
            }
            v>>=1;
            ++j;
        }
        require(v!=0,"dependent paired columns");
    }
}
array<long long,4> triple_count{};
void blocks(const State& x){
    for(int a=0;a<3;++a) paired(x,a);
    for(int i=0;i<23;++i) for(int j=0;j<i;++j) for(int k=0;k<j;++k){
        int count=0;
        for(int r=0;r<3;++r){
            const int a=x[i][r], b=x[j][r], c=x[k][r];
            count+=(a!=b && b!=c && a!=c && (a^b^c)!=0);
        }
        ++triple_count[count];
    }
}
struct Map{
    int shift, reflect;
    T bases;
    explicit Map(istream& in){
        require(bool(in>>shift>>reflect>>bases[0]>>bases[1]>>bases[2]),"bad map");
        require(0<=shift && shift<3 && (reflect==0||reflect==1),"bad role");
        for(int p:bases) require(p>0 && p<512 && inv[p],"singular map");
    }
    T operator()(T t) const {
        rotate(t.begin(),t.begin()+shift,t.end());
        if(reflect) t={transpose9[t[0]],transpose9[t[2]],transpose9[t[1]]};
        for(int r=0;r<3;++r) t[r]=mul[inv[bases[r]]][mul[t[r]][bases[(r+1)%3]]];
        return t;
    }
};
void end_text(ifstream& in){
    in>>ws;
    require(in.eof() && !in.bad(),"extra data or read failure");
}

struct Edge {
    int y,r,i,j;
    Map g;
    explicit Edge(istream& in):g(fields(in)){}
    istream& fields(istream& in) {
        require(bool(in>>y>>r>>i>>j) && 0<=y && y<N && 0<=r && r<3
                && 0<=i && i<23 && 0<=j && j<23 && i!=j, "bad command");
        return in;
    }
};
// Check one bridge without an extra starting formula. Coordinates from the
// four selected terms, in the order used for the displayed binary identity.
State bridge(State t){
    auto [x,p,E]=t[11]; auto [X,q,F]=t[12];
    auto [y,h,K]=t[8]; auto [z,b,c]=t[19];
    require(x==X && b==(p^h) && c==(F^K),"bridge placement");
    // Apply the identity, then add the second V into the first, first Z into second.
    t[11]={x,p^q^h,E^F^K}; t[12]={x,q^h,E^K};
    t[8]={x^y,h,K}; t[19]={x^z,p^h,F^K};
    check_tensor(t);
    for(const T& term:t) for(int a:term) require(a!=0,"zero at bridge");
    require(set<T>(t.begin(),t.end()).size()==23,"duplicate at bridge");
    t[11][1]^=t[12][1]; t[12][2]^=t[11][2];
    check_tensor(t);
    return t;
}
int main(int argc,char** argv) try {
    require(argc==2,"supply fresh working directory");
    path d(argv[1]);
    require(!exists(d/"vertices.bin"),"output exists");
    tables();
    vector<State> reps(N);
    vector<bool> known(N);
    set<Sig> signatures;
    queue<int> q;
    auto assign=[&](int id, State t){
        sort(t.begin(),t.end());
        if(known[id]){
            require(reps[id]==t,"wrong 23-term image");
            return;
        }
        for(const auto& term:t) for(int m:term) require(m>0 && m<512,"inactive");
        require(adjacent_find(t.begin(),t.end())==t.end(),"repeated term");
        check_tensor(t);
        require(signatures.insert(signature(t)).second,"unseparated representatives");
        blocks(t);
        reps[id]=t;
        known[id]=true;
        q.push(id);
    };
    ifstream sources(d/"sources.bin",ios::binary), seeds(d/"seeds.txt");
    for(int i=0;i<S;++i){
        int v;
        require(bool(seeds>>v)&&v>=0&&v<N,"invalid source label");
        const Map g(seeds);
        State t=read_state(sources);
        check_tensor(t);
        for(auto& term:t) term=g(term);
        assign(v,t);
    }
    require(sources.peek()==EOF&&!sources.bad(),"source size");end_text(seeds);
    cout<<"Sources "<<S<<", distinct starts "<<q.size()<<endl;
    require(q.size()==9408,"seed count");
    vector<vector<Edge>> moves(N);
    ifstream f(d/"flips.txt");
    require(bool(f),"need instructions");
    for(int x; (f>>ws).peek()!=EOF;){
        require(bool(f>>x) && 0<=x && x<N,"invalid edge source");
        moves[x].emplace_back(f);
    }
    require(f.eof()&&!f.bad(),"trailing edge data");
    int choices=0,loops=0;
    auto exhaust=[&](){
        while(!q.empty()){
            const int x=q.front(); q.pop();
            size_t at=0;
            for(int r=0;r<3;++r){
                State a=reps[x];
                for(auto& t:a) rotate(t.begin(),t.begin()+r,t.end());
                for(int i=0;i<23;++i) for(int j=0;j<23;++j){
                    if(i==j || a[i][0]!=a[j][0]) continue;
                    require(at<moves[x].size(),"missing flip");
                    const auto& e=moves[x][at++];
                    require(r==e.r && i==e.i && j==e.j,"wrong flip or order");
                    State u=a;
                    u[i][1]^=a[j][1]; u[j][2]^=a[i][2];
                    require(u[i][1] && u[j][2] && u[i]!=u[j]
                            && find(a.begin(),a.end(),u[i])==a.end()
                            && find(a.begin(),a.end(),u[j])==a.end(),"invalid flip");
                    for(auto& term:u) term=e.g(term);
                    assign(e.y,u);
                    ++choices;
                    loops+=x==e.y;
                }
            }
            require(at==moves[x].size(),"unused instruction");
        }
    };
    exhaust();
    cout<<"Ordinary closure "<<signatures.size()<<endl;
    require(signatures.size()==60035 && known[5000] && !known[5002],"ordinary reach");
    assign(5002,bridge(reps[5000]));
    exhaust();
    require(signatures.size()==N && choices==548958,"incomplete reconstruction");
    require(triple_count[0]==0,"dependent triple");
    cout<<"After bridge "<<N<<", ordered flips "<<choices<<", loops "<<loops
        <<", independent paired lists "<<3*N<<"\nTriple counts by independent roles";
    for(auto v:triple_count) cout<<' '<<v;
    cout<<endl;
    ofstream out(d/"vertices.bin",ios::binary);
    for(const auto& t:reps) for(auto term:t) for(int m:term){
        out.put(char(m&255)); out.put(char(m>>8));
    }
    out.close();require(bool(out),"output failure");
    cout<<"PASS. Four-set scan and component checks still required.\n";
    return 0;
} catch(const exception& e) {
    cerr<<"Rejected: "<<e.what()<<"\n";
    return 1;
}
