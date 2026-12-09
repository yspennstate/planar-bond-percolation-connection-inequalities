// Two terminals on one sweep cut. A second transfer algorithm uses component counts.
// Build with g++ -O3 -std=c++17 components.cpp -lgmpxx -lgmp -o components.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <gmpxx.h>

using Key=uint64_t;
using Partition=std::array<int,16>;

struct Numeric {
    using Value=double;
    double p;
    void add(Value& dst,const Value& src,bool open) const { dst+=src*(open?p:1-p); }
    void extend(Value&) const {} // total mass of one independent edge is one
    Value total(int) const { return 1.; }
};
struct Packed {
    using Value=mpz_class;
    int bits;
    void add(Value& dst,const Value& src,bool open) const {
        if (open) dst+=src<<bits;
        else dst+=src;
    }
    void extend(Value& v) const { v+=v<<bits; }
    Value total(int edges) const {
        Value t=(Value(1)<<bits)+1, out;
        mpz_pow_ui(out.get_mpz_t(),t.get_mpz_t(),edges);
        return out;
    }
};

// For larger rectangles, evaluate the same packed integer modulo 2^L-offset.
// Shifts and a signed remainder suffice for the inexpensive reductions here.
struct Residue {
    using Value=mpz_class;
    int bits,limit,offset;
    void reduce(Value& x) const {
        if (mpz_sizeinbase(x.get_mpz_t(),2)<=static_cast<unsigned>(limit)) return;
        Value high;
        mpz_tdiv_q_2exp(high.get_mpz_t(),x.get_mpz_t(),limit);
        mpz_tdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),limit);
        if (offset==1) x+=high;
        else if (offset==-1) x-=high;
        else if (offset!=0) x+=high*offset;
    }
    void add(Value& dst,const Value& src,bool open) const {
        if (open) dst+=src<<bits;
        else dst+=src;
        reduce(dst);
    }
    void extend(Value& v) const { v+=v<<bits; reduce(v); }
    Value total(int edges) const {
        Value t=(Value(1)<<bits)+1, modulus=(Value(1)<<limit)-offset, out;
        mpz_powm_ui(out.get_mpz_t(),t.get_mpz_t(),edges,modulus.get_mpz_t());
        return out;
    }
};

struct Box {
    int w,h,row,left,right,cut;
    bool wired;
    Key encode(const Partition& a) const {
        Partition ids;
        ids.fill(-1);
        Key k=0;
        int next=0;
        for (int i=0;i<=w;++i) {
            if (ids[a[i]]<0) ids[a[i]]=next++;
            k|=Key(ids[a[i]])<<(4*i);
        }
        return k;
    }
    Partition decode(Key k) const {
        Partition a{};
        for (int i=0;i<=w;++i) a[i]=(k>>(4*i))&15;
        return a;
    }
    void join(Partition& a,int i,int j) const {
        int from=a[j],to=a[i];
        for (int k=0;k<=w;++k) if (a[k]==from) a[k]=to;
    }
    int edges() const { return (w-1)*h+w*(h-1); }

    template<class Weights> typename Weights::Value run(const Weights& weights) const {
        using T=typename Weights::Value;
        using Map=std::unordered_map<Key,T>;
        Partition seed{};
        for (int i=0;i<=w;++i) seed[i]=i;
        Map current{{encode(seed),T(1)}};
        // After column cut is updated, sites up through cut are on this
        // row, and all later sites are on the preceding row.
        const int pivot=row*w+cut;
        T closed=0;
        for (int y=0;y<h;++y) {
            for (int x=0;x<w;++x) {
                const bool boundary=wired && (y==0 || y==h-1 || x==0 || x==w-1);
                Map next;
                if (y>0) weights.extend(closed);
                for (const auto& [k,count] : current) {
                    const Partition old=decode(k);
                    if (y>0) {
                        Partition a=old;
                        if (boundary) join(a,x,w);
                        Key stay=boundary?encode(a):k;
                        weights.add(next[stay],count,true);
                    }
                    Partition a=old;
                    // Replacing the only representative of a block finishes a component.
                    if (y*w+x>pivot && std::count(a.begin(),a.begin()+w+1,a[x])==1)
                        weights.add(closed,count,false);
                    a[x]=15;
                    if (boundary) join(a,x,w);
                    if (y>0) weights.add(next[encode(a)],count,false);
                    else next[encode(a)]+=count;
                }
                current.swap(next);
                if (x>0) {
                    next.clear();
                    weights.extend(closed);
                    for (const auto& [k,count] : current) {
                        Partition a=decode(k);
                        weights.add(next[k],count,false);
                        join(a,x,x-1);
                        weights.add(next[encode(a)],count,true);
                    }
                    current.swap(next);
                }
                if (y*w+x!=pivot) continue;
                Map difference;
                for (const auto& [k,count] : current) {
                    Partition a=decode(k);
                    if (a[left]==a[right]) continue;
                    difference[k]+=count;
                    join(a,left,right);
                    difference[encode(a)]-=count;
                }
                current.swap(difference);
            }
        }
        for (const auto& [k,count] : current) {
            auto a=decode(k);
            // In a canonical partition, component labels run from zero to max.
            closed+=count*(1+*std::max_element(a.begin(),a.begin()+w+1));
        }
        return weights.total(edges())-closed;
    }
};

int main(int argc,char** argv) {
    if (argc!=9 && argc!=10 && argc!=11) {
        std::cerr<<"usage: components w h y x1 x2 cut free|wired poly|prob [p]|mod L offset\n";
        return 1;
    }
    std::string bc=argv[7],mode=argv[8];
    Box b{std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),
          std::stoi(argv[5]),std::stoi(argv[6]),bc=="wired"};
    if (b.w<1 || b.w>14 || b.h<1 || b.row<0 || b.row>=b.h || b.cut<0 || b.cut>=b.w || (b.row==0 && std::max(b.left,b.right)>b.cut) || std::min(b.left,b.right)<0 ||
        std::max(b.left,b.right)>=b.w || (bc!="free" && bc!="wired")) return 1;
    if (mode=="prob" && argc==10) {
        double p=std::stod(argv[9]);
        if (!(p>=0 && p<=1)) return 1;
        std::cout.precision(15);
        std::cout<<b.run(Numeric{p})<<"\n";
    } else if (mode=="mod" && argc==11) {
        int limit=std::stoi(argv[9]), offset=std::stoi(argv[10]);
        if (limit<8 || offset < -32 || offset > 32) return 1;
        mpz_class out=b.run(Residue{b.edges()+1,limit,offset});
        mpz_class modulus=(mpz_class(1)<<limit)-offset;
        mpz_mod(out.get_mpz_t(),out.get_mpz_t(),modulus.get_mpz_t());
        std::cout<<out.get_str(16)<<"\n";
    } else if (mode=="poly" && argc==9) {
        const int E=b.edges(),bits=E+1;
        mpz_class c=b.run(Packed{bits});
        for (int i=0;i<=E;++i) {
            mpz_class digit;
            mpz_fdiv_r_2exp(digit.get_mpz_t(),c.get_mpz_t(),bits);
            std::cout<<i<<"\t"<<digit<<"\n";
            c>>=bits;
        }
        if (c!=0) throw std::logic_error("invalid coefficients");
    } else return 1;
}
