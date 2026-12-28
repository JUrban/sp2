// Contacts in arbitrary subsets of the reciprocal Barnes-Wall grid.
// Run in this directory with the earlier mean/ directory adjacent.
// g++ -std=c++20 -O3 check.cc -lgmpxx -lgmp -o /tmp/contact16
// /tmp/contact16
#define GRID_LIBRARY
#include "../mean/check.cc"
#include <unordered_map>

namespace {
constexpr int N4 = 522720, K4 = 141;
const int offset[] = {0,24,141};
struct Contact {
    vector<Word> points;
    unordered_map<uint64_t,int> ids;
    int origin[2];
    Perm generators[5], inverse_maps[5];
    Perm orbit, rep, link, transpose, size, colors[2];
    vector<Perm> paths;
    static uint64_t key(const Word& w) {
        uint64_t code = 0;
        for (auto x : w) {
            check(x>=-4 && x<=4,"contact coordinate");
            code = 9*code + x+4;
        }
        return code;
    }
    int id(const Word& w) const {
        auto a=ids.find(key(w));
        check(a!=ids.end() && points[a->second]==w,"missing contact");
        return a->second;
    }
    static Word read_word(istream& f) {
        Word w;
        for (auto& x : w) check(bool(f>>x),"contact word");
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
            check(a%2==0,"contact Walsh");
            a/=2;
        }
        return w;
    }
    void shells(istream& f) {
        const Word init[2]={{4},{-2,-2,-2,0,-2}};
        ids.reserve(N4);
        for (int k : {0,1}) {
            Word w=read_word(f);
            check(w==init[k] && !ids.contains(key(w)),"contact anchor");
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
                        check(u<N4,"contact orbit overflow");
                        points.push_back(z);
                        Perm p=paths[x];
                        p.push_back(i);
                        paths.push_back(move(p));
                        orbit.push_back(k);
                    }
                    check(orbit[u]==k,"contact overlap");
                    generators[i].push_back(u);
                }
            }
        }
        check(origin[1]==4320 && int(points.size())==N4,"contact orbit sizes");
        for (int k=0; k<5; ++k) {
            auto& w=inverse_maps[k];
            w.assign(N4,-1);
            for (int j=0; j<N4; ++j) {
                int i=generators[k][j];
                check(w[i]==-1,"contact permutation");
                w[i]=j;
            }
        }
    }
    // Use loops in the generators to fix each of the two anchors.
    void cells(istream& f, int k) {
        int nloop=-1;
        f>>nloop;
        check(nloop==28,"loop count");
        Perm part(N4);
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
            Perm t(N4);
            iota(t.begin(),t.end(),0);
            auto step=[&](const Perm& v) { for (int& a : t) a=v[a]; };
            for (int i : paths[x]) step(generators[i]);
            step(generators[g]);
            for (auto i=paths[y].rbegin(); i!=paths[y].rend(); ++i)
                step(inverse_maps[*i]);
            check(t[origin[k]]==origin[k],"contact loop");
            for (int j=0; j<N4; ++j) {
                int a=find(j),b=find(t[j]);
                if (a!=b) part[max(a,b)]=min(a,b);
            }
        }
        int count=-1;
        f>>count;
        check(count==offset[k+1]-offset[k],"cell count");
        Perm names(N4,-1);
        for (int i=0; i<count; ++i) {
            int z=id(read_word(f)), r=-2;
            check(bool(f>>r),"link");
            check(names[find(z)]<0,"duplicate cell");
            names[find(z)]=rep.size();
            rep.push_back(z);
            link.push_back(r);
            size.push_back(0);
        }
        for (int j=0; j<N4; ++j) {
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
    Contact(istream& f,const Classes& a) {
        shells(f);
        cells(f,0);
        cells(f,1);
        int nlink=0;
        for (int i=0; i<K4; ++i) {
            int x=origin[i>=offset[1]], y=rep[i];
            check(label(x,y)==i,"contact label");
            transpose.push_back(label(y,x));
            int r=link[i];
            if (r==-1) continue;
            check(r>=0 && r<a.count,"link index");
            Word u{},w{};
            for (int j=0; j<16; ++j) {
                u[j]=v[a.first[r]][j]-v[a.anchor[r]][j];
                w[j]=v[a.last[r]][j]-v[a.anchor[r]][j];
            }
            check(label(id(u),id(w))==i,"contact translation");
            ++nlink;
        }
        for (int i=0; i<K4; ++i)
            check(transpose[transpose[i]]==i && ((link[i]<0)==(link[transpose[i]]<0)),
                  "transpose consistency");
        check(nlink==83,"contact links");
        cout<<"Contact orbits "<<origin[1]<<" "<<N4-origin[1]
            <<" types "<<K4<<" linked "<<nlink<<endl;
    }
    template<class Term>
    void squares(istream& f,Term term) const {
        // The columns refer to cells with first vector at the second anchor.
        int b=offset[1], h=-1;
        f>>h;
        check(h>0 && h<=1000,"contact rows");
        vector<vector<I64>> rows(h,vector<I64>(K4-b));
        for (auto& u : rows) for (auto& x : u) check(bool(f>>x),"contact coefficients");
        vector<I128> terms(K4);
        Perm t(N4);
        for (int j=b; j<K4; ++j) {
            int y=rep[j];
            iota(t.begin(),t.end(),0);
            for (int i : paths[y]) for (int& u : t) u=generators[i][u];
            check(t[origin[orbit[y]]]==y,"contact transport");
            vector<I128> row(K4);
            for (int k=b; k<K4; ++k) {
                for (const auto& u : rows)
                    row[k]=add(row[k],I128(u[j-b])*I128(u[k-b]));
                row[k]=mul(row[k],size[j]);
            }
            const auto& c=colors[orbit[y]];
            for (int w=0; w<N4; ++w)
                terms[c[w]]=add(terms[c[w]],row[colors[1][t[w]]]);
        }
        Z error=0;
        for (int i=0; i<K4; ++i) {
            int r=link[i], j=transpose[i];
            Z z=lift(terms[i]);
            if (r>=0) term(r,z);
            else if (i<=j) {
                if (j!=i) z+=lift(terms[j]);
                if (z>0) error+=z;
            }
        }
        term(0,error);
        cout<<"Contact squares "<<h<<" positive unlinked error "<<error<<endl;
    }
};
}
int main() {
    make_shell();
    ifstream trees("../mean/trees.txt"), cells("cells.txt");
    ifstream local("certificate.txt"), contact("squares.txt");
    Classes a(trees);
    Identities id(a);
    Contact c(cells,a);
    verify(a,id,local,[&](auto term){ c.squares(contact,term); },mpq_class(131,125));
}
