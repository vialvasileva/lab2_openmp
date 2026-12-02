#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;
using Clock = chrono::steady_clock;
static double seconds(Clock::time_point t) { return chrono::duration<double>(Clock::now()-t).count(); }
static uint64_t number(const char* s) { size_t p=0; auto v=stoull(s,&p); if (s[p] || !v) throw invalid_argument("Expected a positive integer"); return v; }
struct Point { double x,y; };
static bool less_point(Point a,Point b) { return a.x<b.x || (a.x==b.x && a.y<b.y); }
static double cross(Point a,Point b,Point c) { return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x); }
static vector<Point> hull(vector<Point> p) {
 sort(p.begin(),p.end(),less_point); p.erase(unique(p.begin(),p.end(),[](Point a,Point b){return a.x==b.x&&a.y==b.y;}),p.end());
 if(p.size()<3) return p;
 vector<Point> h; h.reserve(p.size()*2);
 for(auto q:p) { while(h.size()>1 && cross(h[h.size()-2],h.back(),q)<=0) h.pop_back(); h.push_back(q); }
 size_t lower=h.size();
 for(size_t i=p.size()-1;i>0;--i) { auto q=p[i-1]; while(h.size()>lower && cross(h[h.size()-2],h.back(),q)<=0) h.pop_back(); h.push_back(q); }
 h.pop_back(); return h;
}
static vector<Point> merge_hulls(const vector<Point>& left,const vector<Point>& right) {
 if(left.size()<3 || right.size()<3) { vector<Point> p=left; p.insert(p.end(),right.begin(),right.end()); return hull(std::move(p)); }
 if(max_element(left.begin(),left.end(),[](Point a,Point b){return a.x<b.x;})->x >= min_element(right.begin(),right.end(),[](Point a,Point b){return a.x<b.x;})->x) { vector<Point> p=left; p.insert(p.end(),right.begin(),right.end()); return hull(std::move(p)); }
 auto tangent = [&](bool upper) {
  int l=0,r=0;
  for(int i=1;i<int(left.size());++i)
   if(left[i].x>left[l].x || (left[i].x==left[l].x && (upper ? left[i].y>left[l].y : left[i].y<left[l].y))) l=i;
  for(int j=1;j<int(right.size());++j)
   if(right[j].x<right[r].x || (right[j].x==right[r].x && (upper ? right[j].y>right[r].y : right[j].y<right[r].y))) r=j;
  for(size_t step=0;step<4*(left.size()+right.size())+8;++step) {
   bool moved=false;
   int ln=upper?(l+1)%left.size():(l+left.size()-1)%left.size();
   if(upper ? cross(left[l],right[r],left[ln])>0 : cross(left[l],right[r],left[ln])<0) { l=ln; moved=true; }
   int rn=upper?(r+right.size()-1)%right.size():(r+1)%right.size();
   if(upper ? cross(left[l],right[r],right[rn])>0 : cross(left[l],right[r],right[rn])<0) { r=rn; moved=true; }
   if(!moved) return pair<int,int>{l,r};
  }
  return pair<int,int>{-1,-1};
 };
 auto [lu,ru]=tangent(true);
 auto [ll,rl]=tangent(false);
 if(lu<0 || ll<0) { vector<Point> p=left; p.insert(p.end(),right.begin(),right.end()); return hull(std::move(p)); }
 vector<Point> p; int i=rl;
 while(true) { p.push_back(right[i]); if(i==ru) break; i=(i+1)%right.size(); }
 i=lu;
 while(true) { p.push_back(left[i]); if(i==ll) break; i=(i+1)%left.size(); }
 return hull(std::move(p));
}
static vector<Point> divide_hull(const vector<Point>& p,size_t lo,size_t hi,int depth) {
 if(hi-lo<=4096) return hull(vector<Point>(p.begin()+lo,p.begin()+hi));
 size_t mid=(lo+hi)/2; vector<Point> a,b;
 #pragma omp task shared(a) if(depth<4)
 a=divide_hull(p,lo,mid,depth+1);
 b=divide_hull(p,mid,hi,depth+1);
 #pragma omp taskwait
 return merge_hulls(a,b);
}
int main(int argc,char** argv) {
 try {
 cout<<setprecision(12);
   if(argc!=2) throw invalid_argument("Usage: hull threads < points.txt"); int nt=int(number(argv[1])); size_t n; if(!(cin>>n) || n==0 || n>100000000) throw invalid_argument("Point count must be between 1 and 100000000"); vector<Point> p(n);
   for(auto& q:p) if(!(cin>>q.x>>q.y) || !isfinite(q.x) || !isfinite(q.y)) throw invalid_argument("Invalid point");
   auto t=Clock::now(); sort(p.begin(),p.end(),less_point); vector<Point> out;
   #pragma omp parallel num_threads(nt)
   #pragma omp single
   out=divide_hull(p,0,p.size(),0);
   cerr<<"seconds "<<seconds(t)<<'\n'; cout<<out.size()<<'\n'; for(auto q:out) cout<<q.x<<' '<<q.y<<'\n';
  
 } catch(const exception& e) { cerr<<e.what()<<'\n'; return 1; }
}
