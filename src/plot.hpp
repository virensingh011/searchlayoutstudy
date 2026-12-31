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
