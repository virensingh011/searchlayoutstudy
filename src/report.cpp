// Statistics, hardware-only model and SVG figure, all in C++. Reads results/*.csv
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>
using std::string; using std::vector;
struct Stat{double med,lo,hi;};
static std::mt19937 rng(7);
static double median(vector<double>v){ std::sort(v.begin(),v.end()); size_t n=v.size(); return n&1?v[n/2]:(v[n/2-1]+v[n/2])/2; }
static Stat boot(const vector<double>&v){ vector<double>m,s(v.size()); std::uniform_int_distribution<size_t>d(0,v.size()-1);
  for(int b=0;b<2000;b++){ for(auto&x:s)x=v[d(rng)]; m.push_back(median(s)); } std::sort(m.begin(),m.end()); return {median(v),m[50],m[1949]}; }
struct Series{ string name; vector<double>x,y,lo,hi; string col,dash; int mark; bool line=true; };
struct Panel{ string title,ylab; vector<Series>s; bool logy=false; double ymin=0,ymax=0; double ref=NAN; };
static string svg;
static void put(const char*f,...) __attribute__((format(printf,1,2)));
#include <cstdarg>
static void put(const char*f,...){ char b[2048]; va_list a; va_start(a,f); vsnprintf(b,sizeof b,f,a); va_end(a); svg+=b; }
static void marker(double x,double y,int m,const char*c){
  if(m==0) put("<circle cx='%.1f' cy='%.1f' r='2.6' fill='%s'/>",x,y,c);
  if(m==1) put("<rect x='%.1f' y='%.1f' width='5' height='5' fill='white' stroke='%s'/>",x-2.5,y-2.5,c);
  if(m==2) put("<path d='M%.1f %.1f l3.2 5.6 h-6.4 z' fill='white' stroke='%s'/>",x,y-3.6,c);
  if(m==3) put("<path d='M%.1f %.1f l3.4 3.4 l-3.4 3.4 l-3.4 -3.4 z' fill='%s'/>",x,y-3.4,c); }
static void draw(const Panel&p,double X,double Y,double W,double H){
  double x0=1e300,x1=0,lo=1e300,hi=-1e300;
  for(auto&s:p.s) for(size_t i=0;i<s.x.size();i++){ x0=std::min(x0,s.x[i]); x1=std::max(x1,s.x[i]);
    lo=std::min(lo,s.lo.empty()?s.y[i]:s.lo[i]); hi=std::max(hi,s.hi.empty()?s.y[i]:s.hi[i]); }
  if(p.ymax>p.ymin){lo=p.ymin;hi=p.ymax;} else if(p.logy){lo*=0.8;hi*=1.25;} else {lo=0;hi*=1.08;}
  auto px=[&](double x){return X+W*(std::log2(x)-std::log2(x0))/(std::log2(x1)-std::log2(x0));};
  auto py=[&](double y){return p.logy? Y+H-H*std::log(y/lo)/std::log(hi/lo) : Y+H-H*(y-lo)/(hi-lo);};
  put("<rect x='%.1f' y='%.1f' width='%.1f' height='%.1f' fill='none' stroke='black'/>",X,Y,W,H);
  put("<text x='%.1f' y='%.1f' text-anchor='middle' font-size='13'>%s</text>",X+W/2,Y-10,p.title.c_str());
  for(int e=12;e<=28;e+=4){ double v=std::pow(2.0,e); if(v<x0*0.99||v>x1*1.01)continue; const char*l= e==12?"4 KB":e==16?"64 KB":e==20?"1 MB":e==24?"16 MB":"256 MB";
    put("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='#ddd'/><text x='%.1f' y='%.1f' text-anchor='middle'>%s</text>",px(v),Y,px(v),Y+H,px(v),Y+H+16,l); }
  vector<double>ticks; if(p.logy){ for(double d=1;d<1e5;d*=10) for(double m:{1.,2.,5.}) if(d*m>=lo&&d*m<=hi) ticks.push_back(d*m); }
  else { double st=std::pow(10,std::floor(std::log10(hi-lo))); if((hi-lo)/st<2) st/=4; else if((hi-lo)/st<5) st/=2; for(double v=std::ceil(lo/st)*st;v<=hi;v+=st) ticks.push_back(v); }
  for(double v:ticks) put("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='black'/><text x='%.1f' y='%.1f' text-anchor='end'>%g</text>",X-4,py(v),X,py(v),X-7,py(v)+4,v);
  put("<text transform='translate(%.1f %.1f) rotate(-90)' text-anchor='middle'>%s</text>",X-44,Y+H/2,p.ylab.c_str());
  put("<text x='%.1f' y='%.1f' text-anchor='middle'>array size</text>",X+W/2,Y+H+33);
  if(!std::isnan(p.ref)) put("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='black' stroke-dasharray='2 3'/>",X,py(p.ref),X+W,py(p.ref));
  for(auto&s:p.s){ const char*c=s.col.c_str();
    if(!s.lo.empty()){ put("<path fill='%s' fill-opacity='0.15' d='M",c); for(size_t i=0;i<s.x.size();i++) put("%.1f %.1f L",px(s.x[i]),py(s.hi[i]));
      for(size_t i=s.x.size();i-->0;) put("%.1f %.1f %s",px(s.x[i]),py(s.lo[i]),i?"L":"Z'/>"); }
    if(s.line){ put("<polyline fill='none' stroke='%s' stroke-width='1.4' stroke-dasharray='%s' points='",c,s.dash.c_str()); for(size_t i=0;i<s.x.size();i++) put("%.1f,%.1f ",px(s.x[i]),py(s.y[i])); put("'/>"); }
    if(s.mark>=0) for(size_t i=0;i<s.x.size();i++) marker(px(s.x[i]),py(s.y[i]),s.mark,c); }
  double ly=Y+14; for(auto&s:p.s){ if(s.name.empty())continue; if(s.line) put("<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='%s' stroke-width='1.4' stroke-dasharray='%s'/>",X+10,ly-4,X+38,ly-4,s.col.c_str(),s.dash.c_str());
    if(s.mark>=0) marker(X+24,ly-4,s.mark,s.col.c_str()); put("<text x='%.1f' y='%.1f' font-size='10.5'>%s</text>",X+44,ly,s.name.c_str()); ly+=14; } }
int main(){
  std::map<std::pair<string,string>,std::map<size_t,vector<double>>>D; std::map<double,double>C; string line;
  { std::ifstream f("results/raw.csv"); while(getline(f,line)){ std::stringstream s(line); string n,m,md,r,v; getline(s,n,',');getline(s,m,',');getline(s,md,',');getline(s,r,',');getline(s,v);
      auto&x=D[{m,md}][std::stoull(n)]; x.resize(15); x[std::stoi(r)]=std::stod(v); } }
  { std::ifstream f("results/chase.csv"); double a,b; char c; while(f>>a>>c>>b) C[a]=b; }
  auto L=[&](double w){ auto h=C.lower_bound(w); if(h==C.begin())return h->second; if(h==C.end())return std::prev(h)->second; auto l=std::prev(h);
    double t=std::log(w/l->first)/std::log(h->first/l->first); return l->second+t*(h->second-l->second); };
  auto predict=[&](size_t n,bool eytz){ double T=0; int depth=eytz?(int)std::floor(std::log2((double)n))+1:(int)std::ceil(std::log2((double)n));
    for(int d=0;d<depth;d++){ double w; if(eytz) w=std::min(std::pow(2.0,d+1)*4,4.0*n); else w= (n/std::pow(2.0,d))>16? std::min(std::pow(2.0,d+1)*64,4.0*n):4096; T+=L(w);} return T; };
  struct St{const char*key,*label,*col,*dash;int mark;};
  const St st[]={{"std","std::lower_bound","black","",0},{"branchless","branchless","black","6 3",1},{"branchless_pf","branchless + prefetch","#777","6 3",1},
    {"eytzinger","Eytzinger","black","2 3",2},{"eytzinger_pf","Eytzinger + prefetch","#777","2 3",2},{"btree","static B-tree (AVX2)","#777","",3}};
  auto series=[&](const string&m,const string&md,const St&s){ Series r{s.label,{},{},{},{},s.col,s.dash,s.mark};
    for(auto&[n,v]:D[{m,md}]){ Stat q=boot(v); r.x.push_back(4.0*n); r.y.push_back(q.med); r.lo.push_back(q.lo); r.hi.push_back(q.hi);} return r; };
  auto ratio=[&](const string&a,const string&b,const string&md,Series r){ for(auto&[n,v]:D[{a,md}]){ vector<double>q; for(int i=0;i<15;i++) q.push_back(v[i]/D[{b,md}][n][i]);
      Stat z=boot(q); r.x.push_back(4.0*n); r.y.push_back(z.med); r.lo.push_back(z.lo); r.hi.push_back(z.hi);} return r; };
  Panel A{"A. Latency: each search waits for the last","ns per search",{},true}, B{"B. Throughput: independent searches","ns per search",{},true},
    Cp{"C. The hardware: one dependent random load","ns per load",{},true}, Dp{"D. Prediction from panel C alone (no fitting)","latency, ns per search",{},true},
    E{"E. Latency speed-up over std::lower_bound","times faster (paired)",{}}, F{"F. What huge pages buy (Eytzinger + prefetch)","time without / time with",{}};
  for(auto&s:st){ A.s.push_back(series(s.key,"latency",s)); B.s.push_back(series(s.key,"throughput",s)); if(string(s.key)!="std") E.s.push_back(ratio("std",s.key,"latency",{s.label,{},{},{},{},s.col,s.dash,s.mark})); }
  E.ref=1; F.ref=1;
  Series c{"pointer chase",{},{},{},{},"black","",0}; for(auto&[w,v]:C){c.x.push_back(w);c.y.push_back(v);} Cp.s.push_back(c);
  FILE*out=fopen("results/model.csv","w"); fprintf(out,"n,layout,measured_ns,predicted_ns\n");
  for(int k=0;k<2;k++){ const char*key=k?"eytzinger":"branchless"; Series m{k?"Eytzinger, measured":"branchless, measured",{},{},{},{},k?"#777":"black","",k?2:1,false}, p{k?"Eytzinger, predicted":"branchless, predicted",{},{},{},{},k?"#777":"black",k?"2 3":"6 3",-1};
    for(auto&[n,v]:D[{key,"latency"}]){ double me=median(v),pr=predict(n,k); m.x.push_back(4.0*n); m.y.push_back(me); p.x.push_back(4.0*n); p.y.push_back(pr); fprintf(out,"%zu,%s,%.3f,%.3f\n",n,key,me,pr);} Dp.s.push_back(m); Dp.s.push_back(p); }
  fclose(out);
  F.s.push_back(ratio("eytzinger_pf","eytzinger_pf_huge","latency",{"latency",{},{},{},{},"black","",0}));
  F.s.push_back(ratio("eytzinger_pf","eytzinger_pf_huge","throughput",{"throughput",{},{},{},{},"#777","6 3",1}));
  put("<svg xmlns='http://www.w3.org/2000/svg' width='1500' height='900' font-family='DejaVu Sans' font-size='11'><rect width='1500' height='900' fill='white'/>");
  put("<text x='750' y='28' text-anchor='middle' font-size='18'>Same data, same answer, different speed: how memory layout decides search cost (C++, 33 sizes, 4 KB to 256 MB, 15 repetitions, 95%% CI)</text>");
  const Panel*P[]={&A,&B,&Cp,&Dp,&E,&F}; for(int i=0;i<6;i++) draw(*P[i],70+(i%3)*495,75+(i/3)*420,405,330);
  put("</svg>"); std::ofstream("results/figure.svg")<<svg;
  // key numbers
  for(auto&[k,m]:D){ if(k.second!="latency")continue; printf("%-18s",k.first.c_str()); for(size_t n:{1024ul,1048576ul,67108864ul}) printf(" %8.1f",median(m[n])); puts(""); }
  for(int k=0;k<2;k++){ double e=0,em=0; int cnt=0; for(auto&[n,v]:D[{k?"eytzinger":"branchless","latency"}]){ double r=predict(n,k)/median(v); e+=std::fabs(r-1); em+=r; cnt++; }
    printf("model %d: mean abs rel error %.3f, mean pred/meas %.3f; at max n %.1f vs %.1f\n",k,e/cnt,em/cnt,predict(67108864,k),median(D[{k?"eytzinger":"branchless","latency"}][67108864])); }
  auto h=ratio("eytzinger_pf","eytzinger_pf_huge","latency",{}); printf("huge ratio at max %.2f [%.2f %.2f]\n",h.y.back(),h.lo.back(),h.hi.back());
  for(int k=0;k<2;k++){ double e=0,r=0; int c=0; for(auto&[n,v]:D[{k?"eytzinger":"branchless","latency"}]) if(4.0*n>=16e6){ double q=predict(n,k)/median(v); e+=std::fabs(q-1); r+=q; c++; }
    printf("model %d, arrays >=16MB: mean abs rel error %.3f, pred/meas %.3f (%d sizes)\n",k,e/c,r/c,c); }
  // exact powers of two against the geometric mean of the two neighbouring half-step sizes
  for(const char*m:{"std","branchless","eytzinger","eytzinger_pf","btree"}) for(const char*md:{"latency","throughput"}){
    auto&x=D[{m,md}]; vector<std::pair<size_t,double>>a; for(auto&[n,v]:x) a.push_back({n,median(v)});
    double lg=0,sm=0; int cl=0,cs=0; for(size_t i=1;i+1<a.size();i++){ size_t n=a[i].first; if(n&(n-1))continue; double q=a[i].second/std::sqrt(a[i-1].second*a[i+1].second);
      if(4*n>=(16u<<20)){lg+=std::log(q);cl++;} else if(4*n<=(1u<<20)){sm+=std::log(q);cs++;} }
    printf("pow2 effect %-13s %-10s small %.2f  large %.2f\n",m,md,std::exp(sm/cs),std::exp(lg/cl)); }
}
