// Trace-driven LRU cache model of sorted search: L1 48 KiB 12-way, L2 2 MiB 16-way, 64-byte lines.
// Two address mappings: contiguous (huge-page-like) and random 4 KiB pages.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <unordered_map>
#include <vector>
struct Cache{ int sets,ways; std::vector<uint64_t>tag; Cache(int s,int w):sets(s),ways(w),tag(s*w,~0ull){}
  bool hit(uint64_t line){ uint64_t*t=&tag[(line%sets)*ways]; int i=0; while(i<ways-1&&t[i]!=line)i++; bool h=t[i]==line; for(;i>0;i--)t[i]=t[i-1]; t[0]=line; return h; } };
int main(){
  FILE*out=fopen("results/sim.csv","w");
  for(int step=20;step<=52;step++){ size_t n=(size_t)std::floor(std::pow(2.0,step/2.0));
    for(int K:{16,14}) for(int rnd=0;rnd<2;rnd++){
      Cache l1(64,12),l2(2048,16); std::mt19937_64 g(5),pg(11); std::unordered_map<uint64_t,uint64_t>page; std::uniform_int_distribution<long>d(0,2*(long)n+1);
      uint64_t m1=0,m2=0; const int W=100000,Q=100000;
      for(int q=0;q<W+Q;q++){ long x=d(g); size_t base=0,len=n;
        auto touch=[&](size_t idx){ uint64_t a=idx*4; if(rnd){ auto it=page.find(a>>12); if(it==page.end()) it=page.emplace(a>>12,pg()>>20).first; a=(it->second<<12)|(a&4095);} 
          uint64_t line=a>>6; if(!l1.hit(line)){ bool h=l2.hit(line); if(q>=W){ m1++; if(!h)m2++; } } };
        while(len>1){ size_t h=(len*K+16)>>5; touch(base+h-1); bool c=(long)(2*(base+h-1)+1)<x; if(c){base+=h;len-=h;} else len=h; }
        touch(base); }
      fprintf(out,"%zu,%d,%d,%.4f,%.4f\n",n,K,rnd,(double)m1/Q,(double)m2/Q); } }
  fclose(out);
}
