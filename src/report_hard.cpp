#include "plot.hpp"
int main(){
  std::map<string,std::map<size_t,vector<double>>>D; string line;
  { std::ifstream f("results/hard.csv"); while(getline(f,line)){ std::stringstream s(line); string n,m,md,r,v; getline(s,n,',');getline(s,m,',');getline(s,md,',');getline(s,r,',');getline(s,v);
      auto&x=D[m][std::stoull(n)]; x.resize(11); x[std::stoi(r)]=std::stod(v);} }
  auto ser=[&](const string&m,const char*label,const char*col,const char*dash,int mk){ Series r{label,{},{},{},{},col,dash,mk};
    for(auto&[n,v]:D[m]){Stat q=boot(v); r.x.push_back(4.0*n); r.y.push_back(q.med); r.lo.push_back(q.lo); r.hi.push_back(q.hi);} return r; };
  // power-of-two ratio: size 2^k against the geometric mean of its two half-step neighbours, paired by repetition
  auto ratios=[&](const string&m,bool large){ vector<std::pair<size_t,vector<double>>>a(D[m].begin(),D[m].end()), out;
    for(size_t i=1;i+1<a.size();i++){ size_t n=a[i].first; if(n&(n-1)) continue; if(large? 4*n<(16u<<20) : 4*n>(1u<<20)) continue;
      vector<double>q; for(int r=0;r<11;r++) q.push_back(a[i].second[r]/std::sqrt(a[i-1].second[r]*a[i+1].second[r])); out.push_back({n,q}); } return out; };
  auto pooled=[&](const string&m,bool large){ auto a=ratios(m,large); vector<double>q; for(int r=0;r<11;r++){ double s=0; for(auto&p:a) s+=std::log(p.second[r]); q.push_back(std::exp(s/a.size())); } return boot(q); };
  Panel A{"A. H1: loop exit vs fixed depth (throughput)","ns per search",{ser("eloop","Eytzinger, loop","black","",0),ser("efixed","Eytzinger, fixed depth","#777","6 3",1)},true},
    B{"B. H2: probe at 1/2 vs 7/16 (latency)","ns per search",{ser("half","probe at 1/2","black","",0),ser("skew","probe at 7/16","#777","6 3",1)},true},
    C{"C. H3: interleaved B-tree searches (throughput)","ns per search",{ser("b1","one at a time","black","",0),ser("b4","batch of 4","black","6 3",1),ser("b8","batch of 8","black","2 3",2),ser("b16","batch of 16","#777","",3),ser("b32","batch of 32","#777","6 3",1)},true},
    Dp{"D. H3: speed-up over one at a time","times faster (paired)",{}};
  for(auto [k,l,c,d,mk]:{std::tuple{"b4","batch of 4","black","6 3",1},std::tuple{"b8","batch of 8","black","2 3",2},std::tuple{"b16","batch of 16","#777","",3},std::tuple{"b32","batch of 32","#777","6 3",1}}){
    Series r{l,{},{},{},{},c,d,mk}; for(auto&[n,v]:D["b1"]){ vector<double>q; for(int i=0;i<11;i++) q.push_back(v[i]/D[k][n][i]); Stat z=boot(q); r.x.push_back(4.0*n); r.y.push_back(z.med); r.lo.push_back(z.lo); r.hi.push_back(z.hi);} Dp.s.push_back(r); }
  Dp.ref=1;
  put("<svg xmlns='http://www.w3.org/2000/svg' width='1100' height='920' font-family='DejaVu Sans' font-size='11'><rect width='1100' height='920' fill='white'/>");
  put("<text x='550' y='28' text-anchor='middle' font-size='17'>Three hypotheses, written down first, then tested (C++, 33 sizes, 11 repetitions, 95%% CI)</text>");
  const Panel*P[]={&A,&B,&C,&Dp}; for(int i=0;i<4;i++) draw(*P[i],75+(i%2)*540,75+(i/2)*430,440,340);
  put("</svg>"); std::ofstream("results/hard.svg")<<svg;
  auto say=[&](const char*w,Stat s){ printf("%-22s %.2f [%.2f %.2f]\n",w,s.med,s.lo,s.hi); };
  say("H1 loop small",pooled("eloop",false)); say("H1 fixed small",pooled("efixed",false)); say("H2 half large",pooled("half",true)); say("H2 skew large",pooled("skew",true));
  say("H2 half small",pooled("half",false)); say("H2 skew small",pooled("skew",false));
  for(auto&p:Dp.s) printf("%s: at 4KB %.2f, at 256MB %.2f [%.2f %.2f]\n",p.name.c_str(),p.y.front(),p.y.back(),p.lo.back(),p.hi.back());
  for(const char*m:{"eloop","efixed","half","skew","b1","b16"}) printf("%s 4KB %.1f 256MB %.1f\n",m,median(D[m].begin()->second),median(D[m].rbegin()->second));
}
