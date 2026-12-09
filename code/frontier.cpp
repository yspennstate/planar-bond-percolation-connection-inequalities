// Count two-terminal connections in a rectangle of the square lattice.
// Build with g++ -O3 -std=c++17 frontier.cpp -lgmpxx -lgmp -o frontier.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <gmpxx.h>

using Key = uint64_t;

// Small prime field used for separate fingerprints of large integer tables.
struct Field {
    static constexpr uint32_t prime=1000000007;
    uint32_t value;
    Field(uint64_t x=0):value(x%prime){}
    Field operator+(Field b)const{return Field(uint64_t(value)+b.value);}
    Field operator*(Field b)const{return Field(uint64_t(value)*b.value);}
    Field& operator+=(Field b){value+=b.value;if(value>=prime)value-=prime;return *this;}
    Field& operator*=(Field b){*this=*this*b;return *this;}
};

// A state stores the equivalence relation on w frontier sites followed by
// the two terminal markers and the boundary marker. Labels are canonical.
struct Rectangle {
    int w, h, x1, y1, x2, y2;
    bool wired;
    int edges() const { return (w-1)*h + (h-1)*w; }

    using Labels = std::array<int,16>;
    Key encode(const Labels& a) const {
        Labels rename;
        rename.fill(-1);
        int next = 0;
        Key state = 0;
        for (int i=0; i<w+3; ++i) {
            if (rename[a[i]] < 0) rename[a[i]] = next++;
            state |= Key(rename[a[i]]) << (4*i);
        }
        return state;
    }
    Labels decode(Key key) const {
        Labels a{};
        for (int i=0; i<w+3; ++i) a[i] = (key >> (4*i)) & 15;
        return a;
    }
    void join(Labels& a, int i, int j) const {
        const int old = a[j], replacement = a[i];
        for (int k=0; k<w+3; ++k) if (a[k]==old) a[k]=replacement;
    }
    template<class T> T count(const T& shut, const T& open) const {
        using Table = std::unordered_map<Key,T>;
        Labels start{};
        for (int i=0;i<w+3;++i) start[i]=i;
        Table states{{encode(start),T(1)}};
        T success=0;
        for (int y=0; y<h; ++y) for (int x=0; x<w; ++x) {
            Table step;
            const int edges_added=(y>0)+(x>0);
            for (int i=0;i<edges_added;++i) success*=shut+open;
            const int current=y*w+x;
            const bool seen1=current>=y1*w+x1, seen2=current>=y2*w+x2;
            auto collect=[&](const Labels& a,const T& weight) {
                if (a[w]==a[w+1]) { success+=weight; return; }
                auto lost=[&](int marker) {
                    return (!wired || a[marker]!=a[w+2]) &&
                           std::find(a.begin(),a.begin()+w,a[marker])==a.begin()+w;
                };
                if ((seen1 && lost(w)) || (seen2 && lost(w+1))) return;
                step[encode(a)]+=weight;
            };
            for (const auto& [key,weight] : states) {
                const Labels old = decode(key);
                for (int v=0; v<=(y>0); ++v) {
                    Labels a=old;
                    if (!v) a[x]=15; // fresh vertex, drops the old frontier site
                    if (wired && (x==0 || x==w-1 || y==0 || y==h-1)) join(a,x,w+2);
                    if (x==x1 && y==y1) join(a,x,w);
                    if (x==x2 && y==y2) join(a,x,w+1);
                    T vweight=weight;
                    if (y>0) vweight *= (v ? open : shut);
                    if (x==0) collect(a,vweight);
                    else {
                        collect(a,vweight*shut);
                        join(a,x-1,x);
                        collect(a,vweight*open);
                    }
                }
            }
            states.swap(step);
        }
        return success;
    }
};

int main(int argc,char** argv) {
    if (argc!=9 && argc!=10) {
        std::cerr<<"usage: frontier w h x1 y1 x2 y2 free|wired poly|prob|eval|mod [p or integer odds]\n";
        return 1;
    }
    const std::string boundary=argv[7], mode=argv[8];
    Rectangle r{std::stoi(argv[1]), std::stoi(argv[2]),std::stoi(argv[3]),
                std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]),boundary=="wired"};
    if ((boundary!="free" && boundary!="wired") || r.w<1 || r.w>12 || r.h<1 ||
        std::min(r.x1,r.x2)<0 || std::max(r.x1,r.x2)>=r.w ||
        std::min(r.y1,r.y2)<0 || std::max(r.y1,r.y2)>=r.h) return 1;
    if (mode=="prob" && argc==10) {
        double p=std::stod(argv[9]);
        if (!(p>=0 && p<=1)) return 1;
        std::cout.precision(15);
        std::cout<<r.count<double>(1-p,p)<<"\n";
    } else if (mode=="mod" && argc==10) {
        std::cout<<r.count<Field>(Field(1),Field(std::stoul(argv[9]))).value<<"\n";
    } else if (mode=="eval" && argc==10) {
        mpz_class odds(argv[9]);
        if (odds<0) return 1;
        std::cout<<r.count<mpz_class>(mpz_class(1),odds)<<"\n";
    } else if (mode=="poly" && argc==9) {
        // Each coefficient counts a subset of 2^E edge configurations.
        // Base 2^(E+1) makes all coefficients recoverable without carries.
        const int E=r.edges();
        mpz_class base=mpz_class(1)<<(E+1);
        mpz_class packed=r.count<mpz_class>(mpz_class(1),base);
        for (int k=0;k<=E;++k) {
            mpz_class digit=packed % base;
            std::cout<<k<<"\t"<<digit<<"\n";
            packed >>= E+1;
        }
        if (packed!=0) throw std::logic_error("too many coefficients");
    } else return 1;
}
