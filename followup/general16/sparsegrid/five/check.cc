// Four squared lengths in the reciprocal Barnes-Wall grid, occupied and vacant tests.
// Run in this directory with the earlier mean/ directory adjacent.
// g++ -std=c++20 -O3 check.cc -lgmpxx -lgmp -o /tmp/five16
// /tmp/five16
#define GRID_LIBRARY
#include "../mean/check.cc"
#include <unordered_map>

namespace {
constexpr int sites = 2800320, types = 949;
const int offset[] = {0,89,144,192,475,949};
struct Grid {
    vector<Word> points;
    unordered_map<uint64_t,int> ids;
    int origin[5];
    Perm generators[5], inverse_maps[5];
    Perm orbit, rep, link, transpose, size, colors[5];
    vector<Perm> paths;
    static uint64_t key(const Word& w) {
        uint64_t code = 0;
        for (auto x : w) {
            check(x>=-4 && x<=4,"grid coordinate");
            code = 9*code + x+4;
        }
        return code;
    }
    int id(const Word& w) const {
        auto a=ids.find(key(w));
        check(a!=ids.end() && points[a->second]==w,"missing grid");
        return a->second;
    }
    static Word read_word(istream& f) {
        Word w;
        for (auto& x : w) check(bool(f>>x),"grid word");
        return w;
    }
    // Same five orthogonal maps as for the two short shells.
    static Word apply_map(Word x,int h) {
        Word w{};
        for (int i=0; i<16; ++i) {
            if (h==0) w[i^1]=x[i];
            else if (h==1) w[(2*i+i/8)%16]=x[i];
            else if (h==2) w[i^((i&1)<<1)]=x[i];
            else if (h==3) w[i]=i%4==3?-x[i]:x[i];
            else for (int j=0; j<4; ++j)
                w[4*(i/4)+j]+=popcount(unsigned(i&j))%2?-x[i]:x[i];
        }
        if (h==4) for (auto& a : w) {
            check(a%2==0,"grid Walsh");
            a/=2;
        }
        return w;
    }
    void shells(istream& f) {
        const Word init[5]={v[0],v[61440],{4},{-2,-2,-2,0,-2},
               {-1,-2,-1,-2,-1,-2,-1,0,-1,0,-1,0,-1,0,1,0}};
        ids.reserve(sites);
        for (int k=0; k<5; ++k) {
            Word w=read_word(f);
            check(w==init[k] && !ids.contains(key(w)),"grid anchor");
            origin[k]=points.size();
            ids[key(w)]=points.size();
            points.push_back(w);
            paths.emplace_back();
            orbit.push_back(k);
            for (int x=origin[k]; x<(int)points.size(); ++x) {
                for (int i=0; i<5; ++i) {
                    Word z=apply_map(points[x],i);
                    auto [it,added]=ids.emplace(key(z),int(points.size()));
                    int u=it->second;
                    if (added) {
                        check(u<sites,"grid orbit overflow");
                        points.push_back(z);
                        Perm p=paths[x];
                        p.push_back(i);
                        paths.push_back(move(p));
                        orbit.push_back(k);
                    }
                    check(orbit[u]==k,"grid overlap");
                    generators[i].push_back(u);
                }
            }
        }
        check(origin[1]==61440 && origin[2]==65760 && origin[3]==70080 &&
              origin[4]==588480 && int(points.size())==sites,"grid orbit sizes");
        for (int k=0; k<5; ++k) {
            auto& w=inverse_maps[k];
            w.assign(sites,-1);
            for (int j=0; j<sites; ++j) {
                int i=generators[k][j];
                check(w[i]==-1,"grid permutation");
                w[i]=j;
            }
        }
    }
    // Use loops in the generators to fix each of the two anchors.
    void cells(istream& f, int k) {
        int nloop=-1;
        f>>nloop;
        check(nloop==18,"loop count");
        Perm part(sites);
        iota(part.begin(),part.end(),0);
        auto find=[&](int i) {
            while (i!=part[i]) {
                part[i]=part[part[i]];
                i=part[i];
            }
            return i;
        };
        for (int l=0; l<nloop; ++l) {
            int x=id(read_word(f)), g=-1;
            f>>g;
            check(orbit[x]==k && g>=0 && g<5,"loop point");
            int y=generators[g][x];
            Perm t(sites);
            iota(t.begin(),t.end(),0);
            // Use the inverse loop to avoid random lookups in the action.
            Perm tmp(sites);
            auto step=[&](const Perm& v) {
                for (int r=0; r<sites; ++r) tmp[r]=t[v[r]];
                t.swap(tmp);
            };
            for (int i : paths[x]) step(inverse_maps[i]);
            step(inverse_maps[g]);
            for (auto i=paths[y].rbegin(); i!=paths[y].rend(); ++i)
                step(generators[*i]);
            check(t[origin[k]]==origin[k],"grid loop");
            for (int j=0; j<sites; ++j) {
                int a=find(j),b=find(t[j]);
                if (a!=b) part[max(a,b)]=min(a,b);
            }
        }
        int count=-1;
        f>>count;
        check(count==offset[k+1]-offset[k],"cell count");
        Perm names(sites,-1);
        for (int i=0; i<count; ++i) {
            int z=id(read_word(f)), r=-2;
            check(bool(f>>r),"link");
            check(names[find(z)]<0,"duplicate cell");
            names[find(z)]=rep.size();
            rep.push_back(z);
            link.push_back(r);
            size.push_back(0);
        }
        for (int j=0; j<sites; ++j) {
            int c=names[find(j)];
            check(c>=0,"missing cell");
            colors[k].push_back(c);
            ++size[c];
        }
    }
    int label(int x,int y) const {
        for (auto a=paths[x].rbegin(); a!=paths[x].rend(); ++a)
            y=inverse_maps[*a][y];
        return colors[orbit[x]][y];
    }
Grid(istream& f) {
        shells(f);
        for (int k=0; k<5; ++k) {
            cells(f,k);
            cout<<"Orbit "<<k<<" cells "<<offset[k+1]-offset[k]<<endl;
        }
        for (int k=0; k<5; ++k) for (int i=offset[k]; i<offset[k+1]; ++i) {
            int x=origin[k],y=rep[i];
            check(label(x,y)==i,"grid label");
            transpose.push_back(label(y,x));
        }
    }
};
using Matrix=vector<vector<I64>>;
Matrix read_rows(istream& data,int width) {
    int h=-1;
    data>>h;
    check(h>0 && h<=1000,"square count");
    Matrix r(h,vector<I64>(width));
    for (auto& row : r) for (auto& b : row)
        check(bool(data>>b),"square entry");
    return r;
}

struct Test {
    const Grid& g;
    const Classes& a;
    int pairs, triples, zero;
    Perm parent;
    vector<Z> weight;
    Z vacancy=0;
    int ns=0, no=0, nv=0;
    int root(int i) {
        if (parent[i]!=i) parent[i]=root(parent[i]);
        return parent[i];
    }
    void join(int i,int j) {
        i=root(i); j=root(j);
        parent[max(i,j)]=min(i,j);
    }
    void term(int i,const Z& z) { weight[root(i)]+=z; }

    Test(const Grid& g,const Classes& a,Identities& id,istream& f) :
        g(g),a(a),pairs(id.root.size()),triples(pairs+types),
        zero(id.find(2*a.count)),parent(triples+types),weight(parent.size()) {
        iota(parent.begin(),parent.end(),0);
        for (int i=0; i<pairs; ++i) join(i,id.find(i));
        int links=0;
        for (int k=0; k<5; ++k) for (int j=offset[k]; j<offset[k+1]; ++j) {
            int x=g.origin[k], y=g.rep[j];
            join(pairs+j,pairs+g.transpose[j]);
            join(triples+j,triples+g.transpose[j]);
            if (x==y) join(pairs+j,0);
            if (k<2 && g.orbit[y]<2) {
                int u=find_point(g.points[x]),w=find_point(g.points[y]);
                join(pairs+j,a.type(u,u,w));
            }
            if (k<2 || g.orbit[y]<2) join(triples+j,zero);
            int i=g.link[j];
            if (i==-1) continue;
            check(i>=0 && i<a.count,"short triple index");
            Word u{},w{};
            for (int l=0; l<16; ++l) {
                u[l]=v[a.first[i]][l]-v[a.anchor[i]][l];
                w[l]=v[a.last[i]][l]-v[a.anchor[i]][l];
            }
            check(g.label(g.id(u),g.id(w))==j,"triple translation");
            join(triples+j,i);
            ++links;
        }
        check(links==314,"link count");
        int eq=-1; f>>eq;
        check(eq>=0 && eq<=types,"pair translation count");
        for (int l=0; l<eq; ++l) {
            int i=-1,j=-1;
            f>>i>>j;
            check(i>=0 && i<types && j>=0 && j<types,"pair index");
            int k=int(upper_bound(offset,offset+6,i)-offset)-1;
            Word u=Grid::read_word(f),w=u;
            for (int b=0; b<16; ++b)
                w[b]+=g.points[g.rep[i]][b]-g.points[g.origin[k]][b];
            check(g.label(g.id(u),g.id(w))==j,"pair translation");
            join(pairs+i,pairs+j);
        }
        check(root(zero)!=root(0),"constant");
        int np=0,nt=0;
        for (int j=0; j<types; ++j) {
            np+=root(pairs+j)==pairs+j;
            nt+=root(triples+j)==triples+j;
        }
        cout<<"Triple links "<<links<<" pair translations "<<eq
            <<" new pairs "<<np<<" new triples "<<nt<<endl;
        check(np==55 && nt==232,"reduced variables");
    }
    void local(istream& f) {
        int k=-1,i=-1;
        f>>k>>i;
        check(0<=k && k<=1,"short anchor");
        const auto& b=a.part[k];
        check(i>=0 && i<int(b.cell.size()),"short cells");
        auto r=read_rows(f,b.cell[i].rep.size());
        ns+=r.size();
        auto sum=square(b,i,r);
        for (int j=0; j<b.count; ++j) term(b.start+j,lift(sum[j]));
    }
    // Constant and linear terms. The square uses h plus a linear form.
    void scalar(int k,const Matrix& data,bool occupied) {
        for (const auto& r : data) {
            Z h=long(r[0]);
            if (occupied) term(0,h*h);
            else vacancy+=h*h;
            for (int j=offset[k]; j<offset[k+1]; ++j) {
                Z t=2*h*long(r[1+j-offset[k]])*g.size[j];
                if (!occupied) term(0,t);
                int y=g.rep[j];
                term(triples+g.label(y,y),occupied?t:-t);
            }
        }
    }
    void big(int k,const Matrix& occ,const Matrix& vac) {
        int first=offset[k], width=offset[k+1]-first;
        no+=occ.size(); nv+=vac.size();
        scalar(k,occ,true); scalar(k,vac,false);
        vector<I128> total[2]={vector<I128>(types),vector<I128>(types)};
        Perm t(sites),tmp(sites),hist(types*width);
        for (int j=0; j<width; ++j) {
            int i=j+first, u=g.rep[i];
            // Compute label(u,w) for every w by inverse transport.
            t=g.colors[g.orbit[u]];
            for (int h : g.paths[u]) {
                const auto& p=g.inverse_maps[h];
                for (int w=0; w<sites; ++w) tmp[w]=t[p[w]];
                t.swap(tmp);
            }
            check(t[u]==g.label(u,u),"diagonal transport");
            fill(hist.begin(),hist.end(),0);
            for (int w=0; w<sites; ++w) ++hist[t[w]*width+g.colors[k][w]-first];
            for (int h : {0,1}) {
                vector<I128> row(width);
                for (const auto& r : h?vac:occ) for (int l=0; l<width; ++l)
                    row[l]=add(row[l],I128(r[1+j])*I128(r[1+l]));
                for (auto& z : row) z=mul(z,g.size[i]);
                for (int b=0; b<types; ++b) for (int l=0; l<width; ++l) {
                    int count=hist[b*width+l];
                    if (count) total[h][b]=add(total[h][b],mul(row[l],count));
                }
            }
        }
        for (int j=0; j<types; ++j) {
            term(triples+j,lift(total[0][j])-lift(total[1][j]));
            term(pairs+j,lift(total[1][j]));
        }
        cout<<"Summed cells "<<width<<" at orbit "<<k<<endl;
    }
    void verify(istream& f) {
        Matrix occ[5],vac[5];
        for (;;) {
            string word;
            check(bool(f>>word),"missing END");
            if (word=="END") break;
            if (word=="LOCAL") local(f);
            else {
                int k=-1; f>>k;
                check((k==3 || k==4) && (word=="OCC" || word=="VAC"),"large anchor");
                auto& r=(word=="OCC")?occ[k]:vac[k];
                check(r.empty(),"duplicate matrix");
                r=read_rows(f,1+offset[k+1]-offset[k]);
            }
        }
        for (int k : {3,4}) big(k,occ[k],vac[k]);
        cout<<"Squares local "<<ns<<" occupied "<<no<<" vacant "<<nv<<endl;
        Z error=0;
        int pos=0;
        for (int j=1; j<int(weight.size()); ++j)
            if (root(j)!=root(zero) && weight[j]>0) {
                error+=weight[j]; ++pos;
            }
        Z alpha=weight[0]+error;
        cout<<"Constant "<<weight[0]<<" positive coefficients "<<pos<<endl;
        cout<<"Error "<<error<<" upper "<<alpha<<endl;
        cout<<"Vacancy "<<vacancy<<endl;
        check(alpha<0 && vacancy>0,"signs");
        mpq_class ratio(256*vacancy,vacancy-alpha);
        ratio.canonicalize();
        cout.precision(16);
        cout<<"Relative density "<<ratio<<" = "<<ratio.get_d()<<endl;
        check(ratio<mpq_class(1033,1000),"target");
        cout<<"PASS. The relative density is below 1.033."<<endl;
    }
};
}
#ifndef FIVE_LIBRARY
int main() {
    make_shell();
    ifstream trees("../mean/trees.txt"),cells("cells.txt"),data("certificate.txt");
    Classes a(trees);
    Identities id(a);
    Grid g(cells);
    Test t(g,a,id,cells);
    t.verify(data);
}
#endif
