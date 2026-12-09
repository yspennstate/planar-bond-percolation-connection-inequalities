// Simultaneous finite-box bounds for a continuum of p values near one half.
// Build with g++ -O3 -std=c++17 critical.cpp -o critical.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>

constexpr int side=160, vertices=side*side, M=4096, first=1840, last=2256;
constexpr int bins=last-first, max_n=20, placements=8, infinity=M+1;
constexpr int edges=2*side*(side-1);
using Record=std::array<long long,4>;
using Bounds=std::array<int,2>;

struct Scores {
    Bounds lookup[64][64]{};
    Scores(){
        // Six bits indicate equality of each of the six terminal pairs.
        // Test all 15 partitions consistent with guaranteed/possible pairs.
        for(int f=0;f<64;++f)for(int w=0;w<64;++w){
            Bounds bound{2,-2};
            for(int a=0;a<=1;++a)for(int b=0;b<=1+a;++b)
                for(int c=0;c<=1+std::max(a,b);++c){
                    int z[]={0,a,b,c}, eq=0,bit=1;
                    for(int j=1;j<4;++j)for(int i=0;i<j;++i,bit<<=1)
                        if(z[i]==z[j])eq|=bit;
                    if((f&~eq)||(eq&~w))continue;
                    int score=(z[0]==z[1])+(z[3]==z[2])-(z[0]==z[2])-(z[3]==z[1]);
                    bound[0]=std::min(bound[0],score);
                    bound[1]=std::max(bound[1],score);
                }
            lookup[f][w]=bound;
        }
    }
};
struct History {
    // parent preserves Kruskal union history; fast uses path compression.
    std::array<int,vertices> parent,fast,size,joined,touch;
    void reset(){
        for(int j=0;j<vertices;++j){
            parent[j]=fast[j]=j;size[j]=1;joined[j]=infinity;
            int x=j%side,y=j/side;
            touch[j]=(x==0||y==0||x==side-1||y==side-1)?0:infinity;
        }
    }
    int root(int v){while(v!=fast[v])v=fast[v]=fast[fast[v]];return v;}
    void add(int u,int v,int time){
        u=root(u);v=root(v);if(u==v)return;
        if(size[u]<size[v])std::swap(u,v);
        if(touch[u]<=time && touch[v]>time)touch[v]=time;
        if(touch[v]<=time && touch[u]>time)touch[u]=time;
        size[u]+=size[v];parent[v]=fast[v]=u;joined[v]=time;
    }
    struct Path {
        std::array<int,20> nodes,up;
        int length=0,boundary=infinity;
    };
    Path describe(int v)const{
        Path p;int time=0;
        while(true){
            p.nodes[p.length]=v;
            p.up[p.length]=joined[v];
            p.boundary=std::min(p.boundary,std::max(time,touch[v]));
            ++p.length;
            if(parent[v]==v)break;
            time=joined[v];v=parent[v];
        }
        return p;
    }
    static int meeting(const Path& a,const Path& b){
        int i=a.length-1,j=b.length-1;
        if(a.nodes[i]!=b.nodes[j])return infinity;
        while(i>=0 && j>=0 && a.nodes[i]==b.nodes[j]){--i;--j;}
        return std::max(i>=0?a.up[i]:0,j>=0?b.up[j]:0);
    }
};
struct Experiment {
    Scores scores;
    History history;
    std::array<std::array<int,2>,edges> ends;
    std::array<std::vector<int>,bins+1> pending;
    std::array<std::array<Record,bins>,max_n+1> totals{};
    std::mt19937_64 rng;
    explicit Experiment(uint64_t seed):rng(seed){
        int k=0;
        for(int y=0;y<side;++y)for(int x=0;x<side;++x){
            int i=y*side+x;
            if(x)ends[k++]={i-1,i};
            if(y)ends[k++]={i-side,i};
        }
    }
    void draw(std::vector<int>* saved=nullptr){
        history.reset();
        for(auto& list:pending)list.clear();
        uint64_t bits=0;int left=0;
        for(int i=0;i<edges;++i){
            if(!left){bits=rng();left=5;}
            int rank=1+(bits&4095);bits>>=12;--left;
            if(saved)saved->push_back(rank);
            if(rank<=first)history.add(ends[i][0],ends[i][1],first);
            else if(rank<=last)pending[rank-first].push_back(i);
        }
        for(int k=1;k<=bins;++k)for(int e:pending[k])history.add(ends[e][0],ends[e][1],first+k);
    }
    struct Change {int bin,free_bit,wired_bit;};
    void histogram(const std::array<History::Path,4>& marks,
                   std::array<Bounds,bins+1>& differences){
        std::array<Change,13> changes{};
        int count=0,free=0,wired=0,bit=1;
        for(int j=1;j<4;++j)for(int i=0;i<j;++i,bit<<=1){
            int f=History::meeting(marks[i],marks[j]);
            int w=std::min(f,std::max(marks[i].boundary,marks[j].boundary));
            // At bin k use free edges at k/M and possible wired edges at (k+1)/M.
            if(f<=first)free|=bit;else if(f<last)changes[count++]={f-first,bit,0};
            if(w<=first+1)wired|=bit;else if(w<=last)changes[count++]={w-1-first,0,bit};
        }
        std::sort(changes.begin(),changes.begin()+count,
                  [](const Change& a,const Change& b){return a.bin<b.bin;});
        auto previous=scores.lookup[free][wired];
        for(int z=0;z<2;++z)differences[0][z]+=previous[z];
        for(int i=0;i<count;){
            int k=changes[i].bin;
            do {free|=changes[i].free_bit;wired|=changes[i].wired_bit;++i;}
            while(i<count && changes[i].bin==k);
            auto next=scores.lookup[free][wired];
            for(int z=0;z<2;++z)differences[k][z]+=next[z]-previous[z];
            previous=next;
        }
    }
    void observe(){
        std::array<std::array<Bounds,bins+1>,max_n+1> changes{};
        for(int x:{side*3/8,side*5/8})for(int y:{side*3/8,side*5/8})for(int step:{1,side}){
            int c=y*side+x;
            auto inner1=history.describe(c),inner2=history.describe(c+step);
            for(int n=3;n<=max_n;++n){
                histogram({history.describe(c-n*step),inner1,inner2,
                           history.describe(c+(n+1)*step)},changes[n]);
            }
        }
        for(int n=3;n<=max_n;++n){
            int lo=0,hi=0;
            for(int k=0;k<bins;++k){
                lo+=changes[n][k][0];hi+=changes[n][k][1];
                auto& r=totals[n][k];
                r[0]+=lo;r[1]+=lo*lo;r[2]+=hi;r[3]+=hi*hi;
            }
        }
    }
    bool audit(){
        std::vector<int> ranks;
        draw(&ranks);
        observe();
        for(int bin : {first, (first+last)/2, last-1}){
            History lower,upper;
            lower.reset();upper.reset();
            for(int z=0;z<vertices;++z)if(upper.touch[z]==0)upper.add(0,z,0);
            for(int i=0;i<edges;++i){
                if(ranks[i]<=bin)lower.add(ends[i][0],ends[i][1],0);
                if(ranks[i]<=bin+1)upper.add(ends[i][0],ends[i][1],0);
            }
            for(int n=3;n<=max_n;++n){
                Bounds total{};
                for(int x:{side*3/8,side*5/8})for(int y:{side*3/8,side*5/8})for(int step:{1,side}){
                    int c=y*side+x;
                    int sites[]={c-n*step,c,c+step,c+(n+1)*step};
                    Bounds ref{2,-2};
                    // All four-color assignments, independent of the partition lookup.
                    for(int code=0;code<256;code++){
                        int color[4];
                        for(int i=0;i<4;++i)color[i]=(code>>(2*i))&3;
                        bool ok=true;
                        for(int j=1;j<4;++j)for(int i=0;i<j;++i){
                            if(lower.root(sites[i])==lower.root(sites[j]) && color[i]!=color[j])ok=false;
                            if(upper.root(sites[i])!=upper.root(sites[j]) && color[i]==color[j])ok=false;
                        }
                        if(!ok)continue;
                        int d=(color[0]==color[1])+(color[3]==color[2])-
                              (color[0]==color[2])-(color[3]==color[1]);
                        ref[0]=std::min(ref[0],d);ref[1]=std::max(ref[1],d);
                    }
                    for(int z=0;z<2;++z)total[z]+=ref[z];
                }
                auto r=totals[n][bin-first];
                if(r!=Record{total[0],total[0]*total[0],total[1],total[1]*total[1]})return false;
            }
        }
        return true;
    }
};
int main(int argc,char**argv){
    if(argc!=3){std::cerr<<"usage: critical repetitions seed\n";return 1;}
    if(std::string(argv[1])=="audit"){
        Experiment e(std::stoull(argv[2]));
        if(!e.audit())return 2;
        std::cout<<"independent threshold and four-color checks passed\n";return 0;
    }
    int repetitions=std::stoi(argv[1]);if(repetitions<=0)return 1;
    Experiment e(std::stoull(argv[2]));
    for(int i=0;i<repetitions;++i){e.draw();e.observe();}
    std::cout<<"n\tbin\treps\tplacements\tlo_sum\tlo_sq\thi_sum\thi_sq\n";
    for(int n=3;n<=max_n;++n)for(int k=0;k<bins;++k){
        std::cout<<n<<"\t"<<first+k<<"\t"<<repetitions<<"\t"<<placements;
        for(auto v:e.totals[n][k])std::cout<<"\t"<<v;
        std::cout<<"\n";
    }
}
