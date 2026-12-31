// Intervention tests. usage: hard first_step last_step ; appends to results/rep.csv
#include <immintrin.h>
#include <sys/mman.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <vector>
using i32=int32_t; constexpr i32 INF=INT32_MAX; constexpr int Q=100000, REPS=7;
static i32* alloc(size_t n){ size_t b=((n*4)/(1<<21)+1)<<21; i32*p=(i32*)std::aligned_alloc(1<<21,b); if(!p){perror("alloc");exit(1);}
  madvise(p,b,MADV_NOHUGEPAGE); std::fill(p,p+b/4,INF); return p; }
static size_t N,NB,te,tt; static int D; static i32 *S,*E,*T;
static void eytb(size_t k){ if(k<=N){ eytb(2*k); E[k]=S[te++]; eytb(2*k+1);} }
static void btb(size_t k){ if(k<NB){ for(int i=0;i<16;i++){ btb(k*17+i+1); T[16*k+i]= tt<N?S[tt++]:INF;} btb(k*17+17);} }
template<int K> static inline i32 probe(i32 x){ const i32*b=S; size_t len=N; while(len>1){ size_t h=(len*K+16)>>5; bool c=b[h-1]<x; b=c?b+h:b; len=c?len-h:h;} return b[*b<x]; }
static inline i32 eloop(i32 x){ size_t k=1; while(k<=N){ __builtin_prefetch(E+k*16); k=2*k+(E[k]<x);} k>>=__builtin_ffsll(~k); return E[k]; }
static inline i32 efixed(i32 x){ size_t k=1; for(int d=0;d<D;d++){ __builtin_prefetch(E+k*16); k=2*k+(E[k]<x);} 
  size_t nk=2*k+(E[k<=N?k:0]<x); k = k<=N ? nk : k; k>>=__builtin_ffsll(~k); return E[k]; }
static inline int rank16(const i32*node,__m256i v){ __m256i a=_mm256_cmpgt_epi32(v,_mm256_load_si256((const __m256i*)node)), b=_mm256_cmpgt_epi32(v,_mm256_load_si256((const __m256i*)(node+8)));
  return __builtin_popcount((unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(a))|((unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(b))<<8)); }
static inline i32 bt(i32 x){ size_t k=0; i32 r=INF; __m256i v=_mm256_set1_epi32(x); while(k<NB){ int i=rank16(T+16*k,v); if(i<16) r=T[16*k+i]; k=k*17+i+1;} return r; }
template<int G> static void batch(const i32*q,i32*out){ size_t k[G]={}; i32 r[G]; for(int j=0;j<G;j++) r[j]=INF;
  for(bool live=true;live;){ live=false; for(int j=0;j<G;j++){ if(k[j]>=NB) continue; int i=rank16(T+16*k[j],_mm256_set1_epi32(q[j])); if(i<16) r[j]=T[16*k[j]+i];
      k[j]=k[j]*17+i+1; if(k[j]<NB){ __builtin_prefetch(T+16*k[j]); live=true; } } }
  for(int j=0;j<G;j++) out[j]=r[j]; }
using clk=std::chrono::steady_clock; static volatile i32 sink;
static double ns(clk::time_point a){ return std::chrono::duration<double,std::nano>(clk::now()-a).count()/Q; }
template<i32(*F)(i32),bool LAT> static double run(const std::vector<i32>&q){ auto t=clk::now(); i32 r=0; for(i32 x:q){ i32 y=F(LAT?x^(r&2):x); if(LAT) r=y; else r^=y;} double d=ns(t); sink=r; return d; }
template<int G> static double runb(const std::vector<i32>&q){ i32 o[G],r=0; auto t=clk::now(); for(size_t i=0;i+G<=q.size();i+=G){ batch<G>(&q[i],o); for(int j=0;j<G;j++) r^=o[j]; } double d=ns(t); sink=r; return d*Q/(q.size()/G*G); }
template<int G> static bool checkb(const std::vector<i32>&q){ i32 o[G]; for(size_t i=0;i+G<=q.size();i+=G){ batch<G>(&q[i],o); for(int j=0;j<G;j++) if(o[j]!=*std::lower_bound(S,S+N,q[i+j])) return false; } return true; }
struct M{ const char*name,*mode; double(*f)(const std::vector<i32>&); };
int main(int argc,char**argv){
  const M m[]={{"p16","latency",run<probe<16>,true>},{"p15","latency",run<probe<15>,true>},{"p14","latency",run<probe<14>,true>},{"p12","latency",run<probe<12>,true>},
    {"eloop","throughput",run<eloop,false>},{"efixed","throughput",run<efixed,false>},{"b1","throughput",run<bt,false>},{"b4","throughput",runb<4>},{"b8","throughput",runb<8>},{"b16","throughput",runb<16>},{"b32","throughput",runb<32>},{"b64","throughput",runb<64>}};
  const int run_id=atoi(argv[3]);
  std::mt19937_64 g(999+run_id); FILE*out=fopen("results/rep.csv","a");
  for(int step=atoi(argv[1]);step<=atoi(argv[2]);step++){
    N=(size_t)std::floor(std::pow(2.0,step/2.0)); NB=(N+15)/16; D=63-__builtin_clzll(N);
    S=alloc(N+1); E=alloc(N+1); T=alloc(NB*16); for(size_t i=0;i<N;i++) S[i]=2*(i32)i+1; te=0; eytb(1); tt=0; btb(0);
    std::uniform_int_distribution<i32>d(0,2*(i32)N+1); std::vector<i32> q(Q),w(Q);
    for(auto&x:q)x=d(g); q[0]=0; q[1]=1; q[2]=2*(i32)N-1; q[3]=2*(i32)N;
    for(i32 x:q){ i32 want=*std::lower_bound(S,S+N,x); if(probe<16>(x)!=want||probe<15>(x)!=want||probe<14>(x)!=want||probe<12>(x)!=want||eloop(x)!=want||efixed(x)!=want||bt(x)!=want){fprintf(stderr,"WRONG n=%zu x=%d\n",N,x);return 1;} }
    if(!checkb<4>(q)||!checkb<8>(q)||!checkb<16>(q)||!checkb<32>(q)||!checkb<64>(q)){fprintf(stderr,"WRONG batch n=%zu\n",N);return 1;}
    std::vector<int>o(12); std::iota(o.begin(),o.end(),0);
    for(int r=0;r<REPS;r++){ std::shuffle(o.begin(),o.end(),g); for(auto&x:w)x=d(g); for(auto&x:q)x=d(g);
      for(int k:o){ m[k].f(w); fprintf(out,"%d,%zu,%s,%d,%.3f\n",run_id,N,m[k].name,r,m[k].f(q)); } }
    fflush(out); fprintf(stderr,"%zu ok; ",N); free(S); free(E); free(T);
  }
}
