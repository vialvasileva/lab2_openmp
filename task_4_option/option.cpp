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
static double real(const char* s) { size_t p=0; auto v=stod(s,&p); if (s[p] || !isfinite(v)) throw invalid_argument("Expected a finite number"); return v; }
static uint64_t mcg(uint64_t index) {
 const uint64_t mask=(1ULL<<59)-1, multiplier=302875106592253ULL;
 uint64_t result=1, power=multiplier;
 while(index) { if(index&1) result=(__uint128_t(result)*power)&mask; power=(__uint128_t(power)*power)&mask; index>>=1; }
 return result;
}
static double normal(uint64_t i,uint64_t seed) { double a=max(double(mcg(seed+2*i))/double(1ULL<<59),1e-15), b=double(mcg(seed+2*i+1))/double(1ULL<<59); return sqrt(-2*log(a))*cos(2*M_PI*b); }
static double radical2(uint64_t n) { n=(n<<32)|(n>>32); n=((n&0x5555555555555555ULL)<<1)|((n&0xaaaaaaaaaaaaaaaaULL)>>1); n=((n&0x3333333333333333ULL)<<2)|((n&0xccccccccccccccccULL)>>2); n=((n&0x0f0f0f0f0f0f0f0fULL)<<4)|((n&0xf0f0f0f0f0f0f0f0ULL)>>4); n=((n&0x00ff00ff00ff00ffULL)<<8)|((n&0xff00ff00ff00ff00ULL)>>8); n=((n&0x0000ffff0000ffffULL)<<16)|((n&0xffff0000ffff0000ULL)>>16); return (n>>11)*0x1.0p-53; }
static double inv_norm(double p) {
 static const double a[]={-3.969683028665376e1,2.209460984245205e2,-2.759285104469687e2,1.383577518672690e2,-3.066479806614716e1,2.506628277459239}, b[]={-5.447609879822406e1,1.615858368580409e2,-1.556989798598866e2,6.680131188771972e1,-1.328068155288572e1}, c[]={-7.784894002430293e-3,-3.223964580411365e-1,-2.400758277161838,-2.549732539343734,4.374664141464968,2.938163982698783}, d[]={7.784695709041462e-3,3.224671290700398e-1,2.445134137142996,3.754408661907416};
 p=clamp(p,1e-15,1-1e-15); double q,r;
 if(p<.02425) { q=sqrt(-2*log(p)); return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
 if(p>1-.02425) return -inv_norm(1-p);
 q=p-.5; r=q*q; return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q/(((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
}
static double cdf(double x) { return .5*erfc(-x/sqrt(2.0)); }
int main(int argc,char** argv) {
 try {
 cout<<setprecision(12);
   if(argc<8 || argc>9) throw invalid_argument("Usage: option N threads S K r sigma T [mcg|sobol]"); uint64_t n=number(argv[1]); int nt=int(number(argv[2])); double S=real(argv[3]),K=real(argv[4]),r=real(argv[5]),sig=real(argv[6]),T=real(argv[7]); if(S<=0||K<=0||sig<=0||T<=0) throw invalid_argument("Invalid option parameters"); string gen=argc==9?argv[8]:"mcg"; if(gen!="mcg"&&gen!="sobol") throw invalid_argument("Generator must be mcg or sobol");
   double d1=(log(S/K)+(r+.5*sig*sig)*T)/(sig*sqrt(T)), exact=S*cdf(d1)-K*exp(-r*T)*cdf(d1-sig*sqrt(T)); double sum=0; auto t=Clock::now();
   #pragma omp parallel for reduction(+:sum) num_threads(nt) schedule(static)
   for(uint64_t i=0;i<n;++i) { double z=gen=="sobol"?inv_norm(radical2(i+1)):normal(i,12345); double st=S*exp((r-.5*sig*sig)*T+sig*sqrt(T)*z); sum+=max(0.0,st-K); }
   double price=exp(-r*T)*sum/n; cout<<"method "<<gen<<" price "<<price<<" exact "<<exact<<" error "<<abs(price-exact)<<" seconds "<<seconds(t)<<'\n';
  
 } catch(const exception& e) { cerr<<e.what()<<'\n'; return 1; }
}
