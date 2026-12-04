#include "type_ii.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// Exact Bayesian channel-shape population DE. Each posterior is represented
// modulo translations, under the UNCONDITIONAL channel-output distribution.
// All truth orientations of a stored posterior are retained analytically.
// Finite-population loss of rare *shapes* can still occur. There is no floor.
using Msg=std::array<double,8>;
struct Opt {int e=2,n=100000,iters=3000,eval=25,seed=1;double p=.043,target=0;std::string out;};
struct Met {double z=0,bit=0,symbol=0,entropy=0,centered_bit=0,z_second=0;};
struct Row {int it;double sec;Met cavity,posterior;};
struct Sim {
  Opt o;int q;std::mt19937_64 rng;int mul[8][8],inv[8];double psi[8][8];
  Sim(Opt a):o(a),q(1<<a.e),rng(a.seed){
    const auto table=type_ii_multiplication(o.e);
    for(int x=0;x<q;++x)for(int y=0;y<q;++y){
      mul[x][y]=table[x*q+y];
      if(mul[x][y]==q-1)inv[x]=y;
    }
    for(int x=0;x<q;++x)for(int z=0;z<q;++z){double a=1;for(int j=0;j<o.e;++j)a*=((x|z)&(1<<j))?o.p/3:1-o.p;psi[x][z]=a;}
  }
  double uniform(){return (rng()>>11)*0x1.0p-53;}
  int index(int n){uint64_t cutoff=uint64_t(-uint64_t(n))%uint64_t(n),r;do{r=rng();}while(r<cutoff);return r%n;}
  int draw(const Msg&m){double u=uniform(),s=0;for(int i=0;i<q-1;++i){s+=m[i];if(u<s)return i;}return q-1;}
  void canonical(Msg&m){double s=0;int k=0;for(int i=0;i<q;++i){if(!std::isfinite(m[i])||m[i]<0)throw std::runtime_error("invalid mass");s+=m[i];if(m[i]>m[k])k=i;}if(!(s>0))throw std::runtime_error("zero normalization");Msg a=m;for(int i=0;i<q;++i)m[i]=a[i^k]/s;}
  Msg conv(const Msg&a,const Msg&b){Msg c{};for(int i=0;i<q;++i)for(int j=0;j<q;++j)c[i^j]+=a[i]*b[j];return c;}
  Msg transformed(const Msg&m,int g){Msg r{};for(int i=0;i<q;++i)r[mul[g][i]]=m[i];return r;}
  int label() {return 1 << index(o.e);}
  Msg check(const std::vector<Msg>&v){
    const int denominator_inverse=inv[label()];
    Msg c=transformed(v[index(o.n)],mul[label()][denominator_inverse]);
    for(int k=1;k<5;++k)c=conv(c,transformed(v[index(o.n)],mul[label()][denominator_inverse]));
    canonical(c);
    return c;
  }
  std::pair<int,int> noise(){int x=0,z=0;for(int j=0;j<o.e;++j){double u=uniform();if(u<o.p/3)x|=1<<j;else if(u<2*o.p/3)z|=1<<j;else if(u<o.p){x|=1<<j;z|=1<<j;}}return{x,z};}
  Msg variable(const Msg&a,const Msg&b,const Msg&c){
    // Gauge the same-X and first-Z observations to zero. u,v are sampled
    // from their posterior laws; w is the independent additive noise of
    // the second-Z channel. The sampled outcome has its exact evidence law.
    int u=draw(a),v=draw(b),w=draw(c);auto[nx,nz]=noise();int d=v^w,yx=u^nx,yz=v^nz;
    Msg r{};for(int x=0;x<q;++x)for(int z=0;z<q;++z)r[x]+=a[x]*b[z]*c[z^d]*psi[yx^x][yz^z];canonical(r);return r;
  }
  Msg posterior(const Msg&a,const Msg&b,const Msg&c,const Msg&d){
    // Two gauges use first-X/first-Z observations, then sample the two
    // remaining check-channel observations and the physical-channel pair.
    int u=draw(a),v=draw(c),wx=draw(b),wz=draw(d);auto[nx,nz]=noise();int dx=u^wx,dz=v^wz,yx=u^nx,yz=v^nz;
    Msg r{};for(int x=0;x<q;++x)for(int z=0;z<q;++z)r[x]+=a[x]*b[x^dx]*c[z]*d[z^dz]*psi[yx^x][yz^z];canonical(r);return r;
  }
  Met metric(const Msg&m){Met a;for(int i=1;i<q;++i)a.symbol+=m[i];for(int i=0;i<q;++i){if(m[i]>0)a.entropy-=m[i]*std::log2(m[i]);for(int j=i+1;j<q;++j)a.z+=2*std::sqrt(m[i]*m[j])/(q-1);}a.z_second=a.z*a.z;for(int j=0;j<o.e;++j){double s0=0,s1=0;for(int i=0;i<q;++i)((i&(1<<j))?s1:s0)+=m[i];a.bit+=std::min(s0,s1)/o.e;a.centered_bit+=2*s0*s1/o.e;}return a;}
  static void accum(Met&a,Met b,double s){a.z+=s*b.z;a.bit+=s*b.bit;a.symbol+=s*b.symbol;a.entropy+=s*b.entropy;a.centered_bit+=s*b.centered_bit;a.z_second+=s*b.z_second;}
  static void metjson(std::ostream&s,Met a){s<<"{\"bhattacharyya\":"<<a.z<<",\"bhattacharyya_second_moment\":"<<a.z_second<<",\"bhattacharyya_variance\":"<<std::max(0.,a.z_second-a.z*a.z)<<",\"bayes_bit_risk\":"<<a.bit<<",\"bayes_symbol_risk\":"<<a.symbol<<",\"entropy_bits\":"<<a.entropy<<",\"centered_wrong_bit_mass\":"<<a.centered_bit<<'}';}
  void run(){Msg m{};double r=2*o.p/3;for(int x=0;x<q;++x){int w=__builtin_popcount((unsigned)x);m[x]=std::pow(r,w)*std::pow(1-r,o.e-w);}canonical(m);std::vector<Msg>v(o.n,m),c(o.n);std::vector<Row>rows;int streak=0;auto start=std::chrono::steady_clock::now();
    for(int it=1;it<=o.iters;++it){for(int i=0;i<o.n;++i)c[i]=check(v);for(int i=0;i<o.n;++i)v[i]=variable(c[index(o.n)],c[index(o.n)],c[index(o.n)]);
      if(it==1||it%o.eval==0||it==o.iters){Row row{};row.it=it;row.sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();for(auto&m:v)accum(row.cavity,metric(m),1./o.n);auto saved=rng;for(int i=0;i<o.n;++i)accum(row.posterior,metric(posterior(c[index(o.n)],c[index(o.n)],c[index(o.n)],c[index(o.n)])),1./o.n);rng=saved;rows.push_back(row);if(o.target>0&&row.cavity.z<o.target)++streak;else streak=0;if(streak>=3)break;}
    }
    std::ofstream f;if(!o.out.empty())f.open(o.out);std::ostream&s=o.out.empty()?std::cout:f;s<<std::setprecision(17)<<"{\"engine\":\"unconditional posterior shape DE\",\"e\":"<<o.e<<",\"q\":"<<q<<",\"p\":"<<o.p<<",\"population\":"<<o.n<<",\"seed\":"<<o.seed<<",\"iterations\":"<<rows.back().it<<",\"tail_policy\":\"all posterior translations integrated exactly; no probability floor; direct positive convolution\",\"history\":[";for(size_t i=0;i<rows.size();++i){if(i)s<<',';auto&r=rows[i];s<<"{\"iteration\":"<<r.it<<",\"elapsed_seconds\":"<<r.sec<<",\"cavity\":";metjson(s,r.cavity);s<<",\"posterior\":";metjson(s,r.posterior);s<<'}';}s<<"]}\n";if(!o.out.empty())std::cout<<"e="<<o.e<<" p="<<o.p<<" iter="<<rows.back().it<<" Z="<<rows.back().cavity.z<<" sec="<<rows.back().sec<<" output="<<o.out<<'\n';
  }
};
int main(int argc,char**argv){try{Opt o;for(int i=1;i<argc;++i){std::string k=argv[i];if(i+1==argc)throw std::runtime_error("missing value");std::string v=argv[++i];if(k=="--e")o.e=std::stoi(v);else if(k=="--p")o.p=std::stod(v);else if(k=="--pop")o.n=std::stoi(v);else if(k=="--iters")o.iters=std::stoi(v);else if(k=="--seed")o.seed=std::stoi(v);else if(k=="--eval-every")o.eval=std::stoi(v);else if(k=="--target")o.target=std::stod(v);else if(k=="--output")o.out=v;else throw std::runtime_error("unknown argument "+k);}if(o.e<1||o.e>3||o.n<1||o.iters<1||o.eval<1||o.p<0||o.p>.75)throw std::runtime_error("invalid options");Sim s(o);s.run();return 0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
