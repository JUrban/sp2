// Standalone check for the maximizers on the outer shell of the reciprocal grid in dimension 16.
// Compile with g++ -O3 -std=c++20 check.cc -lgmpxx -lgmp -o /tmp/star16
// Run /tmp/star16 ../trees.txt < certificate.txt
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#include <gmpxx.h>

using namespace std;
using Z = mpz_class;
using Word = array<int,16>;
using Perm = vector<int>;
using Generators = vector<Perm>;
using I128 = __int128;
using I64 = int64_t;
static_assert(sizeof(long)==8);
constexpr int n = 61440;
constexpr int target = 512;

void check(bool good, const char* message) {
    if (!good) {
        cerr << "Failure " << message << endl;
        exit(1);
    }
}

vector<Word> v;
map<Word,int> idx;
int find_point(const Word &w) {
    auto t = idx.find(w);
    check(t != idx.end(), "image outside shell");
    return t->second;
}

void make_shell() {
    // Words are doubled physical coordinates. Positions of odd entries form
    // an affine hyperplane. A signed 2 is outside and the sum is 0 mod 4.
    for (int h = 1; h < 16; ++h) for (int b = 0; b < 2; ++b) {
        vector<int> in, out;
        for (int j = 0; j < 16; ++j)
            ((popcount(unsigned(j & h)) % 2 == b) ? in : out).push_back(j);
        check(in.size() == 8, "hyperplane");
        for (int j : out) for (int a : {-2,2})
            for (int signs = 0; signs < 256; ++signs) {
                if (popcount(unsigned(signs)) % 2 == 0) continue;
                Word w{};
                w[j] = a;
                for (int r = 0; r < 8; ++r)
                    w[in[r]] = signs & (128 >> r) ? 1 : -1;
                idx[w] = v.size();
                v.push_back(w);
            }
    }
    check(v.size() == n && idx.size() == n, "shell length");
}

Perm inverse(const Perm& p) {
    Perm q(n, -1);
    for (int i = 0; i < n; ++i) {
        check(p[i]>=0 && p[i]<n && q[p[i]]<0, "permutation");
        q[p[i]] = i;
    }
    return q;
}

Generators symmetries() {
    // The first three maps permute coordinates, the fourth changes signs,
    // the fifth is the direct sum of four orthogonal Walsh matrices.
    Generators g(5, Perm(n));
    for (int k = 0; k < n; ++k) {
        const Word& x = v[k];
        array<Word,5> w{};
        for (int i = 0; i < 16; ++i) {
            w[0][i^1] = x[i];
            w[1][(2*i+i/8)%16] = x[i];
            w[2][i^((i&1)<<1)] = x[i];
            w[3][i] = (i%4==3 ? -x[i] : x[i]);
            for (int j = 0; j < 4; ++j)
                w[4][4*(i/4)+j] += (popcount(unsigned(j&i))%2 ? -x[i] : x[i]);
        }
        for (int& a : w[4]) {
            check(a%2==0,"Walsh image");
            a/=2;
        }
        for (int i = 0; i < 5; ++i) g[i][k] = find_point(w[i]);
    }
    for (const auto& h : g) inverse(h);
    return g;
}

// Orbits numbered by least point. Record a path in the generators to
// transport each representative to each point of its orbit.
struct Partition {
    Perm rep, cell, size;
    vector<vector<int>> word;
    explicit Partition(const Generators& g) : cell(n,-1), word(n) {
        for (int j=0; j<n; ++j) {
            if (cell[j]>=0) continue;
            int k=rep.size();
            rep.push_back(j);
            cell[j]=k;
            Perm queue{j};
            for (int a=0; a<(int)queue.size(); ++a) {
                int x=queue[a];
                for (int i=0; i<(int)g.size(); ++i) {
                    int y=g[i][x];
                    if (cell[y]>=0) continue;
                    cell[y]=k;
                    word[y]=word[x];
                    word[y].push_back(i);
                    queue.push_back(y);
                }
            }
            size.push_back(queue.size());
        }
    }
    void back(const Generators& rev, int x, int& y, int& z) const {
        for (int i=int(word[x].size())-1; i>=0; --i) {
            y=rev[word[x][i]][y];
            z=rev[word[x][i]][z];
        }
    }
};

Generators inverses(const Generators& g) {
    Generators a;
    for (const auto& h : g) a.push_back(inverse(h));
    return a;
}

Generators loops(istream& f, const Generators& g, const Generators& rev,
                 const Partition& p, int root) {
    int length=-1;
    f>>length;
    check(length>=1 && length<=100,"loop count");
    Generators h;
    for (int j=0; j<length; ++j) {
        int x=-1,a=-1;
        f>>x>>a;
        check(x>=0 && x<n && a>=0 && a<(int)g.size(),"loop index");
        int y=g[a][x];
        check(p.rep[p.cell[x]]==root && p.cell[x]==p.cell[y],"loop root");
        Perm u(n);
        iota(u.begin(),u.end(),0);
        auto apply=[&](const Perm& w) { for (int& b : u) b=w[b]; };
        for (int r : p.word[x]) apply(g[r]);
        apply(g[a]);
        for (int k=int(p.word[y].size())-1; k>=0; --k) apply(rev[p.word[y][k]]);
        check(u[root]==root,"loop moved root");
        h.push_back(move(u));
    }
    return h;
}
struct Classes {
    Generators g, gr, h, hr;
    Partition p, s;
    vector<Partition> cell;
    Perm off{0}, first, last, mult, opp, pair;
    int count=0;

    explicit Classes(istream& f) :
        g(symmetries()), gr(inverses(g)), h(), hr(), p(g),
        s((h=loops(f,g,gr,p,0))) {
        check(p.rep.size()==1,"shell not transitive");
        hr=inverses(h);
        check(s.rep.size()==15,"pair classes");
        for (auto y : s.rep) {
            Generators t=loops(f,h,hr,s,y);
            for (const auto& u : t) check(u[0]==0 && u[y]==y,"stabilizer");
            // Only the orbit partition is used below.
            cell.emplace_back(t);
            cell.back().word.clear();
            count+=cell.back().rep.size();
            off.push_back(count);
        }
        check(count==6031,"triple classes");
        for (auto w : v) {
            for (int &a : w) a=-a;
            opp.push_back(find_point(w));
        }
        for (int i=0; i<15; ++i) {
            for (int j=0; j<(int)cell[i].rep.size(); ++j) {
                int y=s.rep[i], z=cell[i].rep[j];
                check(type(0,y,z)==off[i]+j,"class indexing");
                first.push_back(y);
                last.push_back(z);
                mult.push_back(cell[i].size[j]);
                pair.push_back(type(y,y,z));
            }
        }
        cout<<"Shell "<<n<<" pair classes "<<s.rep.size()
            <<" triple classes "<<count<<endl;
    }

    int type(int x, int y, int z) const {
        p.back(gr,x,y,z);
        int i=s.cell[y], k=y;
        s.back(hr,y,z,k);
        check(k==s.rep[i],"pair transport");
        return off[i]+cell[i].cell[z];
    }
};

int dist2(int a,int b) {
    int u=0;
    for (int j=0; j<16; ++j) {
        int d=v[a][j]-v[b][j];
        u+=d*d;
    }
    check(u%4==0,"integrality");
    return u/4;
}

// Array indices [0,d) refer to T, [d,2d) to Q, and 2d to forced zero.
// All variables will be conditional probabilities in the range [0,1].
struct Identities {
    int d;
    Perm root;
    int find(int i) {
        if (root[i]!=i) root[i]=find(root[i]);
        return root[i];
    }
    void join(int i,int j) {
        i=find(i);
        j=find(j);
        if (i!=j) root[max(i,j)]=min(i,j);
    }
    explicit Identities(const Classes& a) : d(a.count), root(2*d+1) {
        iota(root.begin(),root.end(),0);
        auto conflict=[](int x,int y) { return x!=y && dist2(x,y)<4; };
        for (int j=0; j<d; ++j) {
            int x=0, y=a.first[j], z=a.last[j], u=a.opp[x];
            join(j,a.type(x,z,y));
            join(j,a.type(y,x,z));
            join(d+j,d+a.type(x,z,y));
            join(d+j,d+a.type(u,y,z));
            const bool bad=conflict(x,y)||conflict(x,z)||conflict(y,z);
            if (bad) join(j,2*d);
            if (bad||conflict(u,y)||conflict(u,z)) join(d+j,2*d);
            if (y==x||y==u) join(d+j,a.type(x,u,z));
            if (z==x||z==u||y==z) join(d+j,a.type(x,u,y));
        }
        int nt=0,nq=0;
        for (int j=0; j<2*d; ++j) {
            if (find(j)==j && j!=find(2*d)) {
                if (j<d) ++nt; else ++nq;
            }
        }
        check(find(0)!=find(2*d),"normalization");
        cout<<"Variables "<<nt<<" plus "<<nq<<" paired"<<endl;
    }
};

I128 add(I128 a,I128 b) {
    I128 w;
    check(!__builtin_add_overflow(a,b,&w),"sum overflow");
    return w;
}

I128 mul(I128 a,I128 b) {
    I128 w;
    check(!__builtin_mul_overflow(a,b,&w),"product overflow");
    return w;
}

// For the chosen pair class i, cell j has m_j entries. Take one
// representative z_j and calculate type(0,z_j,w) simultaneously for
// all w. The matrix of dot products is constant on cell pairs.
vector<I128> square(const Classes& a,int i,const vector<vector<I64>>& vectors) {
    const auto& c=a.cell[i];
    int b=c.size.size();
    vector<I128> sum(a.count);
    Perm all(n), tmp(n);
    for (int j=0; j<b; ++j) {
        int z=c.rep[j];
        int u=a.s.cell[z];
        const auto& path=a.s.word[z];
        all=a.cell[u].cell;
        for (int g : path) {
            const Perm& h=a.hr[g];
            for (int w=0; w<n; ++w) tmp[w]=all[h[w]];
            all.swap(tmp);
        }
        vector<I128> row(b);
        for (const auto& v : vectors)
            for (int k=0; k<b; ++k)
                row[k]=add(row[k],I128(v[j])*I128(v[k]));
        for (auto& r : row) r=mul(r,c.size[j]);
        I128* dst=sum.data()+a.off[u];
        for (int w=0; w<n; ++w) {
            I128& acc=dst[all[w]];
            acc=add(acc,row[c.cell[w]]);
        }
    }
    return sum;
}
void verify(const Classes& a, Identities& id, istream& in) {
    // All terms added in this section have nonnegative expectation for a
    // nonantipodal set of 512 points. The resulting linear form must
    // therefore have a nonnegative value.
    int d=a.count;
    vector<Z> c(2*d+1);
    auto term=[&](int r,const Z& z) { c[id.find(r)]+=z; };
    int rows=0, squares=0;
    for (;;) {
        string action;
        check(bool(in>>action),"missing end");
        if (action=="END") break;
        if (action=="ROW") {
            int i=-1,t=-1;
            Z w;
            check(bool(in>>t>>i>>w) && (t==0 || t==1) && i>=0 && i<15,"row");
            int j=a.off[i];
            int y=a.s.rep[i];
            term(t*d+a.type(0,y,y),w*target);
            for (int r=j; r<a.off[i+1]; ++r) term(t*d+r,-w*a.mult[r]);
            ++rows;
        } else if (action=="SUB") {
            int r;
            Z w;
            check(bool(in>>r>>w)&&r>=0&&r<d&&w>=0,"subset");
            term(r,w); term(r+d,-w);
        } else if (action=="SINGLE") {
            Z w;
            check(bool(in>>w)&&w>=0,"unpaired");
            term(0,255*w);
            term(a.type(0,0,a.opp[0]),-256*w);
        } else if (action=="SOS") {
            int t=-1,i=-1,h=-1;
            check(bool(in>>t>>i>>h) && t>=0 && t<=2 && i>=0 &&
                  i<15 && h>=1 && h<=1000,"square dimensions");
            vector<vector<I64>> b(h,vector<I64>(a.cell[i].rep.size()));
            for (auto& row : b) for (auto& x : row)
                check(bool(in>>x),"square input");
            auto sum=square(a,i,b);
            for (int r=0; r<d; ++r) {
                Z w=Z(long(sum[r] >> 64)) << 64; w+=static_cast<unsigned long>(sum[r]);
                if (t==0) {
                    term(r,w);
                    term(d+r,-w);
                } else if (t==1) {
                    term(a.pair[r],w);
                    term(r,-w);
                } else term(d+r,w);
            }
            squares+=h;
        } else check(false,"unrecognized action");
    }
    cout<<"Rows "<<rows<<" squares "<<squares<<endl;
    Z upper=c[id.find(0)];
    int count=0;
    for (int j=0; j<2*d; ++j) {
        if (j==id.find(0) || j==id.find(2*d) || c[j]<=0) continue;
        upper+=c[j];
        ++count;
    }
    cout<<"Constant "<<c[id.find(0)]<<" positive coefficients "<<count<<endl;
    cout<<"Upper including all positive errors "<<upper<<endl;
    check(upper<0,"no contradiction");
    cout<<"PASS. Size "<<target<<" forces antipodality."<<endl;
}

int main(int argc, char** argv) {
    check(argc==2,"pass the trees file as the sole argument");
    make_shell();
    ifstream f(argv[1]);
    Perm example;
    for (int j=0; j<n; ++j) {
        int b=(v[j][0]-v[0][0]+4)%2;
        int sum=0, label=0;
        bool good=true;
        for (int i=0; i<16; ++i) {
            int u=v[j][i]-v[0][i]-b;
            if (u%2) good=false;
            sum+=u/2;
            if ((u/2)%2) label^=i;
        }
        if (good && sum%2==0 && label==0) {
            for (int k : example) check(dist2(k,j)>=4,"short pair in example");
            example.push_back(j);
        }
    }
    check(example.size()==512,"example size");
    cout<<"Separated example "<<example.size()<<endl;
    Classes a(f);
    Identities id(a);
    verify(a,id,cin);
}
