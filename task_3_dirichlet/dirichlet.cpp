#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <fstream>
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
static double real(const char* s) { size_t p=0; auto v=stod(s,&p); if (s[p] || !isfinite(v)) throw invalid_argument("Expected a finite number"); return v; }
static double source(double x,double y) { return -2*M_PI*M_PI*sin(M_PI*x)*sin(M_PI*y); }
static pair<int,double> plate(int n,int block,double tol,int max_iter,int nt,double boundary,const char* output) {
 int side=n+2, nb=(n+block-1)/block; double h=1.0/(n+1), h2=h*h; vector<double> u(size_t(side)*side,boundary); int it=0; double delta=0;
 vector<double> changes(nt,0.0);
 #pragma omp parallel num_threads(nt) shared(it,delta,u,changes)
 for(int k=0;k<max_iter;++k) {
  double change=0;
  for(int wave=0;wave<=2*(nb-1);++wave) {
   int first=max(0,wave-(nb-1)), last=min(nb-1,wave);
   #pragma omp for schedule(static)
   for(int bi=first;bi<=last;++bi) {
    int bj=wave-bi;
    for(int i=1+bi*block;i<=min(n,(bi+1)*block);++i)
     for(int j=1+bj*block;j<=min(n,(bj+1)*block);++j) {
      size_t z=size_t(i)*side+j; double old=u[z];
      double now=.25*(u[z-side]+u[z+side]+u[z-1]+u[z+1]-h2*source(i*h,j*h));
      u[z]=now; change=max(change,abs(now-old));
     }
   }
  }
  #ifdef _OPENMP
  changes[omp_get_thread_num()]=change;
  #else
  changes[0]=change;
  #endif
  #pragma omp barrier
  #pragma omp single
  { delta=*max_element(changes.begin(),changes.end()); it=k+1; }
  #pragma omp barrier
  if(delta<tol) break;
 }
 double err=0;
 #pragma omp parallel for reduction(max:err) num_threads(nt)
 for(int i=1;i<=n;++i) for(int j=1;j<=n;++j) err=max(err,abs(u[size_t(i)*side+j]-boundary-sin(M_PI*i*h)*sin(M_PI*j*h)));
 if(delta>=tol) throw runtime_error("Iteration limit reached before convergence");
 if(output) {
  ofstream file(output);
  if(!file) throw runtime_error("Cannot open output file");
  file<<setprecision(12);
  for(int i=0;i<side;++i) {
   for(int j=0;j<side;++j) { if(j) file<<','; file<<u[size_t(i)*side+j]; }
   file<<'\n';
  }
  if(!file) throw runtime_error("Cannot write output file");
 }
 cout<<"iterations "<<it<<" delta "<<delta<<" max_error "<<err<<'\n'; return {it,err};
}
int main(int argc,char** argv) {
 try {
 cout<<setprecision(12);
   if(argc<6 || argc>8) throw invalid_argument("Usage: dirichlet N block tolerance max_iter threads [boundary] [output.csv]"); int n=int(number(argv[1])), block=int(number(argv[2])), mi=int(number(argv[4])),nt=int(number(argv[5])); double tol=real(argv[3]); if(tol<=0 || n>10000) throw invalid_argument("Invalid grid or tolerance"); double boundary=argc>=7?real(argv[6]):0.0; const char* output=argc==8?argv[7]:nullptr; auto t=Clock::now(); plate(n,block,tol,mi,nt,boundary,output); cout<<"seconds "<<seconds(t)<<'\n';
  
 } catch(const exception& e) { cerr<<e.what()<<'\n'; return 1; }
}
