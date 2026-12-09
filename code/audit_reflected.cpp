// Independent scalar fingerprint for the signed four-terminal polynomial.
// Sweep individual edges in alternating row directions. Keep all four physical
// terminals in the bag from the start and enumerate outside links at the end.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using Key=uint64_t;
using State=std::array<int,16>;
constexpr uint64_t prime=1000000007;

int main(){
    constexpr int w=7,h=23,n=2,x=3,odds=872963;
    int first=(h-2*n-2)/2;
    std::vector<int> bag;
    for(int offset:{0,n,n+1,2*n+1})bag.push_back((first+offset)*w+x);
    const auto marks=bag;
    std::vector<std::array<int,2>> edges;
    std::array<int,w*h> last{};
    for(int y=0;y<h;++y)for(int j=0;j<w;++j){
        int direction=y%2?-1:1;
        int column=y%2?w-1-j:j, v=y*w+column;
        if(y)edges.push_back({v-w,v});
        if(j)edges.push_back({v-direction,v});
    }
    for(size_t i=0;i<edges.size();++i)for(int v:edges[i])last[v]=i;
    Key initial=0;for(int i=0;i<4;++i)initial|=Key(i)<<(5*i);
    std::unordered_map<Key,uint32_t> states{{initial,1}};
    for(size_t e=0;e<edges.size();++e){
        int original=bag.size();
        int ends[2],at=0;
        for(int v:edges[e]){
            auto pos=std::find(bag.begin(),bag.end(),v);
            if(pos==bag.end()){ends[at++]=bag.size();bag.push_back(v);}
            else ends[at++]=pos-bag.begin();
        }
        std::vector<int> keep,nextbag;
        for(size_t i=0;i<bag.size();++i)if(i<4 || last[bag[i]]>int(e)){
            keep.push_back(i);nextbag.push_back(bag[i]);
        }
        if(bag.size()>15 || keep.size()>12)return 2;
        std::unordered_map<Key,uint32_t> next;
        for(auto [key,weight]:states){
            State s{};
            int fresh=0;
            for(int i=0;i<original;++i){s[i]=(key>>(5*i))&31;fresh=std::max(fresh,(s[i]&15)+1);}
            for(int i=original;i<int(bag.size());++i){
                int v=bag[i];bool bound=v%w==0 || v%w==w-1 || v/w==0 || v/w==h-1;
                s[i]=fresh++ + 16*bound;
            }
            for(int opened=0;opened<=1;++opened){
                if(opened){
                    int a=s[ends[0]],b=s[ends[1]],to=(a&15)|((a|b)&16);
                    for(int i=0;i<int(bag.size());++i)if(s[i]==a || s[i]==b)s[i]=to;
                }
                if(s[0]==s[3] || s[1]==s[2])continue;
                int canon[16],num=0;std::fill_n(canon,16,-1);Key k=0;
                for(size_t j=0;j<keep.size();++j){
                    int v=s[keep[j]],id=v&15;
                    if(canon[id]<0)canon[id]=num++;
                    k|=Key(canon[id]|(v&16))<<(5*j);
                }
                auto& cell=next[k];
                cell=(cell+uint64_t(weight)*(opened?odds:1))%prime;
            }
        }
        bag.swap(nextbag);states.swap(next);
    }
    if(bag!=marks)return 3;
    int64_t total=0;
    for(auto [key,weight]:states){
        int blocks[4];for(int j=0;j<4;++j)blocks[j]=(key>>(5*j))&31;
        int minimum=2;
        for(int links=0;links<64;++links){
            std::array<int,4> groups{};
            for(int j=0;j<4;++j)groups[j]=blocks[j]&15;
            int t=0;
            for(int j=0;j<4;++j)for(int i=0;i<j;++i,++t){
                if(!(links&(1<<t)) || !(blocks[j]&16) || !(blocks[i]&16))continue;
                int a=groups[i],b=groups[j];for(int& u:groups)if(u==a)u=b;
            }
            int d=(groups[0]==groups[1])+(groups[3]==groups[2])-
                  (groups[0]==groups[2])-(groups[3]==groups[1]);
            minimum=std::min(minimum,d);
        }
        total=(total+int64_t(weight)*minimum)%int64_t(prime);
    }
    std::cout<<(total+int64_t(prime))%int64_t(prime)<<"\n";
}
