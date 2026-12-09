// Lower bound for tau(n)-tau(n+1) from four collinear marked sites.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>
using Key=uint64_t;
using Rel=std::array<int,4>;

// A relation records the four marked vertices in order along the axis.
struct Outcomes {
    int minimum[256][16]{};
    int constant[256][16][16]{};
    std::vector<Rel> rels;
    static int code(const Rel& r) {
        return r[0]+4*r[1]+16*r[2]+64*r[3];
    }
    // The richer relation may join only blocks having eligible representatives.
    static bool allowed(const Rel& old,const Rel& newer,int eligible) {
        for (int j=0;j<4;++j) for (int i=0;i<j;++i) {
            if (old[i]==old[j] && newer[i]!=newer[j]) return false;
            if (old[i]!=old[j] && newer[i]==newer[j] &&
                (!(eligible&(1<<i)) || !(eligible&(1<<j)))) return false;
        }
        return true;
    }
    static bool consistent(const Rel& r,int mask) {
        for (int i=0;i<4;++i) for (int j=0;j<i;++j)
            if (r[i]==r[j] && ((mask>>i)^(mask>>j))%2) return false;
        return true;
    }
    explicit Outcomes(bool face=false) {
        for(int i=0;i<=1;++i) for(int j=0;j<=1+i;++j)
            for(int k=0;k<=1+std::max(i,j);++k) rels.push_back({0,i,j,k});
        for (const Rel& old:rels) for(int f=0;f<16;++f) {
            int value=2;
            for (const Rel& r:rels) if (allowed(old,r,f)) {
                // The four corners of an empty face cannot realize crossing pairs.
                if(face && r[0]==r[2] && r[1]==r[3] && r[0]!=r[1])continue;
                int d=(r[0]==r[1])+(r[3]==r[2])-(r[0]==r[2])-(r[3]==r[1]);
                value=std::min(value,d);
            }
            minimum[code(old)][f]=value;
        }
        // Once all four sites are seen, only blocks still on the sweep
        // frontier can acquire new free connections or a new perimeter hit.
        // A payoff shared by all possible future states can be taken now.
        for(const Rel& old:rels) for(int f=0;f<16;++f) for(int a=0;a<16;++a) {
            int lo=3,hi=-3;
            for(const Rel& newer:rels) if(allowed(old,newer,a))
                for(int newf=0;newf<16;++newf) {
                    if ((f&~newf) || ((newf&~f)&~a) || !consistent(newer,newf)) continue;
                    int d=minimum[code(newer)][newf];
                    lo=std::min(lo,d);hi=std::max(hi,d);
                }
            constant[code(old)][f][a]=lo==hi?lo:3;
        }
    }
};
struct FloatWeights {
    using T=double;
    double p;
    T times(const T& v,int open,int edges) const {
        T z=v;
        for(int i=0;i<edges;++i)z*=i<open?p:1-p;
        return z;
    }
    void extend(T&,int)const{}
};
struct PackedWeights {
    using T=mpz_class;
    int bits;
    T times(const T& v,int open,int)const{return v<<(bits*open);}
    void extend(T& v,int edges)const{for(int i=0;i<edges;++i)v+=v<<bits;}
};

struct ModularWeights {
    using T=mpz_class;
    int bits,limit,offset;
    void reduce(T& x) const {
        if(mpz_sizeinbase(x.get_mpz_t(),2)<=static_cast<unsigned>(limit))return;
        T high;
        mpz_tdiv_q_2exp(high.get_mpz_t(),x.get_mpz_t(),limit);
        mpz_tdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),limit);
        x+=high*offset;
    }
    T times(const T& v,int open,int)const{
        T out=v<<(bits*open);
        reduce(out);
        return out;
    }
    void extend(T& v,int edges)const{
        for(int i=0;i<edges;++i){v+=v<<bits;reduce(v);}
    }
};

struct Rectangle {
    int w,h,n,x0;
    Outcomes outcomes;
    using Labels=std::array<int,16>;
    // Low four bits give a block id, and bit four indicates a perimeter touch.
    Labels decode(Key key) const {
        Labels a{};
        Key flags=key>>(4*(w+4));
        for(int i=0;i<w+4;++i){int id=(key>>(4*i))&15;a[i]=id+16*((flags>>id)&1);}
        return a;
    }
    Key encode(const Labels& a,bool symmetry) const {
        int names[16];std::fill_n(names,16,-1);
        int next=0;Key base=0,mask=0;
        for(int i=0;i<w;++i){
            int id=a[i]&15;if(names[id]<0)names[id]=next++;
            base|=Key(names[id])<<(4*i);
            if(a[i]&16)mask|=Key(1)<<names[id];
        }
        // The following four permutations preserve the signed observable.
        static constexpr int perm[4][4]={{0,1,2,3},{3,2,1,0},{1,0,3,2},{2,3,0,1}};
        Key best=~Key(0);
        for(int p=0;p<(symmetry?4:1);++p) {
            Key k=base,f=mask;int size=next;int fresh[4],used=0;
            for(int t=0;t<4;++t) {
                int v=a[w+perm[p][t]],id=v&15;
                if(names[id]<0){fresh[used++]=id;names[id]=size++;}
                k|=Key(names[id])<<(4*(w+t));
                if(v&16)f|=Key(1)<<names[id];
            }
            for(int j=0;j<used;++j)names[fresh[j]]=-1;
            best=std::min(best,k|(f<<(4*(w+4))));
        }
        return best;
    }
    void join(Labels& a,int i,int j)const{
        int u=a[i],v=a[j],to=(u&15)|((u|v)&16);
        if(u==v)return;
        for(int k=0;k<w+4;++k)if(a[k]==u||a[k]==v)a[k]=to;
    }
    void expose(Labels& a,int x)const {
        int old=a[x];
        if(old&16)return;
        for(int k=0;k<w+4;++k)if(a[k]==old)a[k]|=16;
    }
    int resolved(const Labels& a,bool last) const {
        int active=0,flags=0,present=0;
        for(int i=0;i<w;++i)present|=1<<(a[i]&15);
        int id[16];std::fill_n(id,16,-1);int next=0;
        Rel r{};
        for(int i=0;i<4;++i){
            int z=a[w+i],b=z&15;
            if(id[b]<0)id[b]=next++;
            r[i]=id[b];
            if(z&16)flags|=1<<i;
            if(present&(1<<b))active|=1<<i;
        }
        return last?outcomes.minimum[Outcomes::code(r)][flags]:
                    outcomes.constant[Outcomes::code(r)][flags][active];
    }
    template<class W> typename W::T run(const W& weights) const {
        using T=typename W::T;
        using Map=std::unordered_map<Key,T>;
        Labels init{};for(int i=0;i<w+4;i++)init[i]=i;
        Map states{{encode(init,false),T(1)}};
        int start=(h-2*n-2)/2;
        int marks[]={start*w+x0,(start+n)*w+x0,(start+n+1)*w+x0,(start+2*n+1)*w+x0};
        if(n==0){
            int s=((h-2)/2)*w+x0;
            marks[0]=s; marks[1]=s+1; marks[2]=s+w+1; marks[3]=s+w;
        }
        const int final_mark=*std::max_element(marks,marks+4);
        T done=0;size_t peak=0;
        for(int y=0;y<h;y++)for(int x=0;x<w;x++){
            int tag=-1;for(int i=0;i<4;i++)if(y*w+x==marks[i])tag=w+i;
            bool allseen=y*w+x>=final_mark;
            bool last=(y==h-1 && x==w-1);
            bool boundary=y==0||y==h-1||x==0||x==w-1;
            int edges=(x>0)+(y>0);
            weights.extend(done,edges);
            Map next;
            for(const auto&[k,v]:states){
                Labels old=decode(k);
                for(int vert=0;vert<=(y>0);++vert){
                    Labels a=old;
                    if(!vert)a[x]=15;
                    if(boundary)expose(a,x);
                    if(tag>=0)join(a,x,tag);
                    for(int hor=0;hor<=(x>0);++hor){
                        if(hor)join(a,x,x-1);
                        if(a[w]==a[w+3]||a[w+1]==a[w+2])continue;
                        int d=allseen?resolved(a,last):3;
                        if(d==0)continue;
                        T wt=weights.times(v,vert+hor,edges);
                        if(d!=3)done+=d*wt;
                        else next[encode(a,allseen)]+=wt;
                    }
                }
            }
            states.swap(next);
            peak=std::max(peak,states.size());
            if(x==w-1 && std::getenv("OP_REFLECT_STATS"))std::cerr<<y<<" "<<states.size()<<"\n";
        }
        std::cerr<<"peak states "<<peak<<"\n";
        return done;
    }
};
int main(int argc,char**argv){
    if(argc!=6 && argc!=7 && argc!=8){
        std::cerr<<"usage: reflected width height n column poly|prob p|mod L offset\n";return 1;
    }
    const int n=std::string(argv[3])=="face"?0:std::stoi(argv[3]);
    Rectangle b{std::stoi(argv[1]),std::stoi(argv[2]),n,std::stoi(argv[4]),Outcomes(n==0)};
    if(b.w<1||b.w>8||b.n<0||(n==0 && b.x0+1>=b.w)||b.h<2*b.n+2||b.x0<0||b.x0>=b.w)return 1;
    std::string mode=argv[5];
    if(mode=="prob" && argc==7){
        double p=std::stod(argv[6]);if(!(0<=p && p<=1))return 1;
        std::cout.precision(15);std::cout<<b.run(FloatWeights{p})/2<<"\n";
    }else if(mode=="mod" && argc==8){
        int E=b.w*(b.h-1)+b.h*(b.w-1),bits=E+4;
        int limit=std::stoi(argv[6]),offset=std::stoi(argv[7]);
        if(limit<8 || offset < -32 || offset>32)return 1;
        mpz_class modulus=(mpz_class(1)<<limit)-offset;
        mpz_class base=(mpz_class(1)<<bits)+1,all;
        mpz_powm_ui(all.get_mpz_t(),base.get_mpz_t(),E,modulus.get_mpz_t());
        mpz_class out=b.run(ModularWeights{bits,limit,offset})+2*all;
        mpz_mod(out.get_mpz_t(),out.get_mpz_t(),modulus.get_mpz_t());
        std::cout<<out.get_str(16)<<"\n";
    }else if(mode=="poly" && argc==6){
        int E=b.w*(b.h-1)+b.h*(b.w-1),bits=E+4;
        mpz_class base=mpz_class(1)<<bits,all,binom=1,t=base+1;
        mpz_pow_ui(all.get_mpz_t(),t.get_mpz_t(),E);
        mpz_class packed=b.run(PackedWeights{bits})+2*all;
        for(int k=0;k<=E;++k){
            mpz_class v;
            mpz_fdiv_r_2exp(v.get_mpz_t(),packed.get_mpz_t(),bits);
            std::cout<<k<<"\t"<<v-2*binom<<"\n";packed>>=bits;
            binom=binom*(E-k)/(k+1);
        }
        if(packed!=0)return 1;
    }else return 1;
}
