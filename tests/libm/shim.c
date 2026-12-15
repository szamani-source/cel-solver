/* LD_PRELOAD shim: route libm's double functions to another glibc's libm.so.6
   (decision 0152). Used by CI to run the test suite with the math library of
   glibc 2.34 (Rocky/RHEL 9, the cluster) on Ubuntu's glibc 2.39:

     SHIM_LIBM=/path/libm.so.6 SHIM_FUNCS=all LD_PRELOAD=libcelshim.so tests/run_tests.sh

   SHIM_FUNCS: "all", or a comma list ("hypot,atan"); functions not listed, or all of
   them when SHIM_FUNCS is unset, go to the normal libm. Build:
     gcc -O2 -shared -fPIC -o libcelshim.so shim.c -ldl
   Checked bit for bit against a real glibc 2.34 container (decision 0152). */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
static const char* shim_libm(void){ const char* p = getenv("SHIM_LIBM"); if(!p){ fprintf(stderr, "shim: set SHIM_LIBM to the libm.so.6 to use\n"); abort(); } return p; }
static void* H; static const char* sel;
static int want(const char*n){ if(!sel) sel=getenv("SHIM_FUNCS"); if(!sel) return 0; if(!strcmp(sel,"all")) return 1; char b[512]; snprintf(b,512,",%s,",sel); char k[64]; snprintf(k,64,",%s,",n); return strstr(b,k)!=0; }
static void* get(const char*n){ if(!H){H=dlopen(shim_libm(),RTLD_NOW|RTLD_LOCAL); if(!H){fprintf(stderr,"shim: %s\n",dlerror());abort();}} return dlsym(want(n)?H:RTLD_NEXT,n);}
double exp(double x){ static double(*p)(double); if(!p) p=get("exp"); return p(x);}
double log(double x){ static double(*p)(double); if(!p) p=get("log"); return p(x);}
double sin(double x){ static double(*p)(double); if(!p) p=get("sin"); return p(x);}
double cos(double x){ static double(*p)(double); if(!p) p=get("cos"); return p(x);}
double tan(double x){ static double(*p)(double); if(!p) p=get("tan"); return p(x);}
double atan(double x){ static double(*p)(double); if(!p) p=get("atan"); return p(x);}
double acos(double x){ static double(*p)(double); if(!p) p=get("acos"); return p(x);}
double asin(double x){ static double(*p)(double); if(!p) p=get("asin"); return p(x);}
double cbrt(double x){ static double(*p)(double); if(!p) p=get("cbrt"); return p(x);}
double log10(double x){ static double(*p)(double); if(!p) p=get("log10"); return p(x);}
double exp2(double x){ static double(*p)(double); if(!p) p=get("exp2"); return p(x);}
double log2(double x){ static double(*p)(double); if(!p) p=get("log2"); return p(x);}
double sinh(double x){ static double(*p)(double); if(!p) p=get("sinh"); return p(x);}
double cosh(double x){ static double(*p)(double); if(!p) p=get("cosh"); return p(x);}
double tanh(double x){ static double(*p)(double); if(!p) p=get("tanh"); return p(x);}
double expm1(double x){ static double(*p)(double); if(!p) p=get("expm1"); return p(x);}
double log1p(double x){ static double(*p)(double); if(!p) p=get("log1p"); return p(x);}
double erf(double x){ static double(*p)(double); if(!p) p=get("erf"); return p(x);}
double erfc(double x){ static double(*p)(double); if(!p) p=get("erfc"); return p(x);}
double tgamma(double x){ static double(*p)(double); if(!p) p=get("tgamma"); return p(x);}
double lgamma(double x){ static double(*p)(double); if(!p) p=get("lgamma"); return p(x);}
double asinh(double x){ static double(*p)(double); if(!p) p=get("asinh"); return p(x);}
double acosh(double x){ static double(*p)(double); if(!p) p=get("acosh"); return p(x);}
double atanh(double x){ static double(*p)(double); if(!p) p=get("atanh"); return p(x);}
double sqrt(double x){ static double(*p)(double); if(!p) p=get("sqrt"); return p(x);}
double pow(double x,double y){ static double(*p)(double,double); if(!p) p=get("pow"); return p(x,y);}
double atan2(double x,double y){ static double(*p)(double,double); if(!p) p=get("atan2"); return p(x,y);}
double hypot(double x,double y){ static double(*p)(double,double); if(!p) p=get("hypot"); return p(x,y);}
double fmod(double x,double y){ static double(*p)(double,double); if(!p) p=get("fmod"); return p(x,y);}
