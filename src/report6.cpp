#include "plot.hpp"
int main(){
  std::map<std::pair<string,int>,std::map<size_t,vector<double>>>raw; string line;
  { std::ifstream f("results/rep.csv"); while(getline(f,line)){ std::stringstream s(line); string r,n,m,i,v; getline(s,r,',');getline(s,n,',');getline(s,m,',');getline(s,i,',');getline(s,v);
      raw[{m,std::stoi(r)}][std::stoull(n)].push_back(std::stod(v)); } }
  std::map<string,std::map<size_t,vector<double>>>D;           // one median per independent run
  for(auto&[k,x]:raw) for(auto&[n,v]:x) D[k.first][n].push_back(median(v));
  auto mm=[&](vector<double>v){ std::sort(v.begin(),v.end()); return Stat{median(v),v.front(),v.back()}; };
  auto add=[&](Series&r,double x,Stat q){ r.x.push_back(x); r.y.push_back(q.med); r.lo.push_back(q.lo); r.hi.push_back(q.hi); };
  auto ser=[&](const string&m,const char*l,const char*c,const char*d,int mk){ Series r{l,{},{},{},{},c,d,mk}; for(auto&[n,v]:D[m]) add(r,4.0*n,mm(v)); return r; };
  auto pow2=[&](const string&m,bool large,int run){ vector<std::pair<size_t,vector<double>>>a(D[m].begin(),D[m].end()); double s=0; int c=0;
    for(size_t i=1;i+1<a.size();i++){ size_t n=a[i].first; if(n&(n-1))continue; if(large?4*n<(16u<<20):4*n>(1u<<20))continue;
      s+=std::log(a[i].second[run]/std::sqrt(a[i-1].second[run]*a[i+1].second[run])); c++; } return std::exp(s/c); };
  Panel A{"A. H1 rejected: fixing the loop depth keeps the zigzag","throughput, ns per search",{ser("eloop","Eytzinger, loop","black","",0),ser("efixed","fixed depth","#777","6 3",1)},true};
  Panel B{"B. H2: probe position changes the power-of-two penalty","latency, ns per search",{ser("p16","probe at 1/2","black","",0),ser("p14","probe at 7/16","#777","6 3",1)},true};
  Panel C{"C. Dose-response: penalty by probe position","time at 2^k / neighbours",{}}; C.ref=1;
  const char*pm[]={"p16","p15","p14","p12"}; const char*pl[]={"1/2","15/32","7/16","3/8"};
  for(int large=1;large>=0;large--){ Series r{large?"arrays 16 MB and up":"arrays up to 1 MB",{},{},{},{},large?"black":"#777",large?"":"6 3",large?0:1};
    for(int i=0;i<4;i++){ vector<double>v; for(int k=0;k<5;k++) v.push_back(pow2(pm[i],large,k)); Stat q=mm(v); add(r,i+1,q); printf("probe %-5s %s %.2f [%.2f %.2f]\n",pl[i],large?"large":"small",q.med,q.lo,q.hi);} C.s.push_back(r); }
  // simulator
  std::map<std::pair<int,int>,std::map<size_t,double>>S;
  { std::ifstream f("results/sim.csv"); while(getline(f,line)){ size_t n; int K,rnd; double a,b; sscanf(line.c_str(),"%zu,%d,%d,%lf,%lf",&n,&K,&rnd,&a,&b); S[{K,rnd}][n]=b; } }
  Panel Dp{"D. H4: simulated L2 misses (random 4 KB pages)","misses per search",{}};
  for(int K:{16,14}){ Series r{K==16?"probe at 1/2":"probe at 7/16",{},{},{},{},K==16?"black":"#777",K==16?"":"6 3",K==16?0:1}; for(auto&[n,v]:S[{K,1}]){ r.x.push_back(4.0*n); r.y.push_back(v);} Dp.s.push_back(r); }
  for(int K:{16,14}) for(int rnd:{0,1}){ vector<std::pair<size_t,double>>a(S[{K,rnd}].begin(),S[{K,rnd}].end()); double s=0;int c=0;
    for(size_t i=1;i+1<a.size();i++){ size_t n=a[i].first; if(n&(n-1)||4*n<(16u<<20))continue; s+=a[i].second-(a[i-1].second+a[i+1].second)/2; c++; }
    printf("sim K=%d %s pages: extra L2 misses at 2^k (large) %.2f\n",K,rnd?"random":"contiguous",s/c); }
  Panel E{"E. Batched B-tree: speed-up vs batch size","times faster than one at a time",{}}; E.ref=1;
  const int G[]={1,4,8,16,32,64}; size_t szs[]={4096,1048576,16777216,67108864}; const char*sl[]={"16 KB","4 MB","64 MB","256 MB"}; const char*col[]={"#777","#777","black","black"},*dash[]={"2 3","6 3","6 3",""};
  for(int j=0;j<4;j++){ Series r{sl[j],{},{},{},{},col[j],dash[j],j}; for(int g:G){ vector<double>v; for(int k=0;k<5;k++) v.push_back(D["b1"][szs[j]][k]/D["b"+std::to_string(g)][szs[j]][k]); Stat q=mm(v); add(r,g,q); if(g>=16) printf("batch %d %s %.2f [%.2f %.2f]\n",g,sl[j],q.med,q.lo,q.hi);} E.s.push_back(r); }
  Panel F{"F. Replication: spread between 5 independent runs","(max - min) / median, %",{}};
  for(auto [m,l,c,d,mk]:{std::tuple{"p16","probe at 1/2","black","",0},std::tuple{"p14","probe at 7/16","#777","6 3",1},std::tuple{"b1","B-tree, one at a time","black","2 3",2}}){ Series r{l,{},{},{},{},c,d,mk}; double worst=0;
    for(auto&[n,v]:D[m]){ Stat q=mm(v); double s=100*(q.hi-q.lo)/q.med; r.x.push_back(4.0*n); r.y.push_back(s); worst=std::max(worst,s);} F.s.push_back(r); vector<double>y=r.y; printf("spread %s median %.1f%% worst %.0f%%\n",m,median(y),worst); }
  for(auto m:{"eloop","efixed"}){ vector<double>v; for(int k=0;k<5;k++)v.push_back(pow2(m,false,k)); Stat q=mm(v); printf("H1 %s %.2f [%.2f %.2f]\n",m,q.med,q.lo,q.hi); }
  put("<svg xmlns='http://www.w3.org/2000/svg' width='1500' height='900' font-family='DejaVu Sans' font-size='11'><rect width='1500' height='900' fill='white'/>");
  put("<text x='750' y='28' text-anchor='middle' font-size='18'>Why do some array sizes search slowly? Interventions, a cache model and 5 independent runs (C++; bands show the min-max of runs)</text>");
  // panels C and E have non-size x axes, so they are relabelled after drawing
  const Panel*P[]={&A,&B,&C,&Dp,&E,&F};
  for(int i=0;i<6;i++){ size_t at=svg.size(); double X=70+(i%3)*495,Y=75+(i/3)*420; draw(*P[i],X,Y,405,330);
    if(i==2||i==4){ size_t p=svg.find(">array size</text>",at); svg.replace(p,18,i==2?">probe position</text>":">batch size</text>");
      for(int j=0;j<(i==2?4:6);j++){ double x = i==2? X+405*std::log2(j+1.0)/2.0 : X+405*std::log2((double)G[j])/6.0; put("<text x='%.1f' y='%.1f' text-anchor='middle'>%s</text>",x,Y+346,i==2?pl[j]:std::to_string(G[j]).c_str()); } } }
  put("</svg>"); std::ofstream("results/six.svg")<<svg;
}
