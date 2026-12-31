// Search-layout benchmark. usage: bench first_step last_step  (size n = floor(2^(step/2)))
// Appends raw measurements to results/raw.csv and results/chase.csv
#include <sys/mman.h>
#include <immintrin.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using i32=int32_t;
constexpr i32 INF=INT32_MAX;
constexpr int Q=100000, REPS=15;

struct Buf {                       // 2 MiB aligned, huge pages on or off
  i32*p; size_t bytes;
  Buf(size_t n,bool huge){ bytes=((n*4)/(1<<21)+1)<<21; p=(i32*)std::aligned_alloc(1<<21,bytes);
    if(!p){perror("alloc");exit(1);} madvise(p,bytes,huge?MADV_HUGEPAGE:MADV_NOHUGEPAGE); std::fill(p,p+bytes/4,INF); }
  ~Buf(){ std::free(p); }
  Buf(const Buf&)=delete;
};
static size_t N,NB;
static const i32 *S,*E,*T,*Eh;     // sorted, Eytzinger, B-tree, Eytzinger on huge pages

static inline i32 f_std(i32 x){ return *std::lower_bound(S,S+N,x); }   // S[N]==INF
static inline i32 f_branchless(i32 x){ const i32*b=S; size_t len=N;
  while(len>1){ size_t h=len/2; b = b[h-1]<x ? b+h : b; len-=h; } return b[*b<x]; }
static inline i32 f_prefetch(i32 x){ const i32*b=S; size_t len=N;
  while(len>1){ size_t h=len/2; len-=h; __builtin_prefetch(b+len/2-1); __builtin_prefetch(b+h+len/2-1);
    b = b[h-1]<x ? b+h : b; } return b[*b<x]; }
template<bool PF> static inline i32 eyt(const i32*e,i32 x){ size_t k=1;
  while(k<=N){ if(PF) __builtin_prefetch(e+k*16); k=2*k+(e[k]<x); }
  k>>=__builtin_ffsll(~k); return e[k]; }
static inline i32 f_eyt(i32 x){ return eyt<false>(E,x); }
static inline i32 f_eytpf(i32 x){ return eyt<true>(E,x); }
static inline i32 f_eythuge(i32 x){ return eyt<true>(Eh,x); }
static inline i32 f_btree(i32 x){ size_t k=0; i32 res=INF; const __m256i v=_mm256_set1_epi32(x);
  while(k<NB){ const i32*node=T+16*k;
    __m256i a=_mm256_cmpgt_epi32(v,_mm256_load_si256((const __m256i*)node));
    __m256i b=_mm256_cmpgt_epi32(v,_mm256_load_si256((const __m256i*)(node+8)));
    unsigned m=_mm256_movemask_ps(_mm256_castsi256_ps(a)) | (_mm256_movemask_ps(_mm256_castsi256_ps(b))<<8);
    int i=__builtin_popcount(m); if(i<16) res=node[i]; k=k*17+i+1; }
  return res; }

static size_t te=0,tt=0;
static void build_eyt(i32*e,size_t k){ if(k<=N){ build_eyt(e,2*k); e[k]=S[te++]; build_eyt(e,2*k+1); } }
static void build_bt(i32*t,size_t k){ if(k<NB){ for(int i=0;i<16;i++){ build_bt(t,k*17+i+1); t[16*k+i]= tt<N?S[tt++]:INF; } build_bt(t,k*17+17); } }

using clk=std::chrono::steady_clock;
static volatile i32 sink;
// latency: the next query depends on the previous answer. throughput: queries are independent.
template<i32(*F)(i32), bool LAT> static double run(const std::vector<i32>&q){
  auto t0=clk::now(); i32 r=0;
  for(i32 x:q){ i32 y=F(LAT ? x^(r&2) : x); if(LAT) r=y; else r^=y; }
  auto t1=clk::now(); sink=r; return std::chrono::duration<double,std::nano>(t1-t0).count()/q.size(); }
struct M{ const char*name; i32(*f)(i32); double(*lat)(const std::vector<i32>&); double(*thr)(const std::vector<i32>&); };
#define ROW(n,f) {n,f,run<f,true>,run<f,false>}
static const M meth[]={ROW("std",f_std),ROW("branchless",f_branchless),ROW("branchless_pf",f_prefetch),
  ROW("eytzinger",f_eyt),ROW("eytzinger_pf",f_eytpf),ROW("eytzinger_pf_huge",f_eythuge),ROW("btree",f_btree)};

static double chase(size_t bytes,std::mt19937_64&g){   // dependent random loads, one per 64-byte line
  size_t lines=bytes/64; Buf b(lines*16,false); std::vector<uint32_t> o(lines); std::iota(o.begin(),o.end(),0); std::shuffle(o.begin(),o.end(),g);
  for(size_t i=0;i<lines;i++) b.p[o[i]*16]=(i32)(o[(i+1)%lines]*16);
  size_t j=0; for(size_t i=0;i<std::min<size_t>(lines,4000000);i++) j=b.p[j];
  std::vector<double> t;
  for(int r=0;r<9;r++){ auto a=clk::now(); for(int i=0;i<200000;i++) j=b.p[j]; auto c=clk::now();
    t.push_back(std::chrono::duration<double,std::nano>(c-a).count()/200000); }
  sink=(i32)j; std::sort(t.begin(),t.end()); return t[4]; }

int main(int argc,char**argv){
  int a=atoi(argv[1]), z=atoi(argv[2]); std::mt19937_64 g(12345+a);
  FILE*raw=fopen("results/raw.csv","a"), *ch=fopen("results/chase.csv","a");
  for(int step=a;step<=z;step++){
    N=(size_t)std::floor(std::pow(2.0,step/2.0)); NB=(N+15)/16;
    Buf s(N+1,false),e(N+1,false),t(NB*16,false),eh(N+1,true);
    for(size_t i=0;i<N;i++) s.p[i]=2*(i32)i+1;
    S=s.p; te=0; build_eyt(e.p,1); te=0; build_eyt(eh.p,1); tt=0; build_bt(t.p,0); E=e.p; T=t.p; Eh=eh.p;
    std::uniform_int_distribution<i32> d(0,2*(i32)N+1);
    // correctness against std::lower_bound, including both ends
    size_t checked=0;
    for(int i=0;i<300000;i++){ i32 x = i<4 ? (i32[]){0,1,2*(i32)N-1,2*(i32)N}[i] : d(g); i32 want=f_std(x);
      for(const M&m:meth) if(m.f(x)!=want){ fprintf(stderr,"WRONG %s n=%zu x=%d\n",m.name,N,x); return 1; } checked++; }
    std::vector<i32> q(Q),w(Q); std::vector<int> ord(14); std::iota(ord.begin(),ord.end(),0);
    for(int r=0;r<REPS;r++){
      std::shuffle(ord.begin(),ord.end(),g);               // random method order in every repetition
      for(auto&x:w) x=d(g); for(auto&x:q) x=d(g);          // same queries for all methods
      for(int k:ord){ const M&m=meth[k/2]; bool lat=k&1; 
        (lat?m.lat:m.thr)(w); double ns=(lat?m.lat:m.thr)(q);
        fprintf(raw,"%zu,%s,%s,%d,%.3f\n",N,m.name,lat?"latency":"throughput",r,ns); } }
    fprintf(ch,"%zu,%.3f\n",N*4,chase(std::max<size_t>(N*4,1024),g));
    fflush(raw); fflush(ch); fprintf(stderr,"n=%zu ok (%zu queries checked)\n",N,checked);
  }
}
