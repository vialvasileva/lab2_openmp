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
static uint64_t mix(uint64_t x) { x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31); }
static double uniform(uint64_t x) { return (mix(x)>>11)*0x1.0p-53; }
int main(int argc,char** argv) {
 try {
 cout<<setprecision(12);
   if(argc!=3) throw invalid_argument("Usage: pi N threads"); uint64_t n=number(argv[1]); int nt=int(number(argv[2])); uint64_t inside=0; auto t=Clock::now();
   #pragma omp parallel for reduction(+:inside) num_threads(nt) schedule(static)
   for(uint64_t i=0;i<n;++i) { double x=2*uniform(2*i)-1,y=2*uniform(2*i+1)-1; inside+=x*x+y*y<=1; }
   cout<<"pi "<<4.0*inside/n<<" error "<<abs(4.0*inside/n-M_PI)<<" seconds "<<seconds(t)<<'\n';
  
 } catch(const exception& e) { cerr<<e.what()<<'\n'; return 1; }
}
