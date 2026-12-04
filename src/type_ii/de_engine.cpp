#include "type_ii.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Population density evolution for independent regular (2,6) X and Z graphs.
// All probability messages are centered on the actual error, so index zero
// means the true error. No probability floor or positive regularizer is used.
using Vec = std::vector<double>;
struct Options {
  int e=1, J=2, L=6, pop=10000, iters=1000, eval_every=10, eval_samples=0;
  double p=.05, target=1e-9;
  uint64_t seed=1;
  std::string output="", dump_test="";
  bool test_only=false;
};
struct Metrics {
  double wrong_bit_mass=0, bayes_bit_risk=0, map_bit_error=0;
  double wrong_symbol_mass=0, bayes_symbol_risk=0, map_symbol_error=0;
  double entropy_bits=0;
};
struct Row {int iteration; Metrics cavity, posterior; double elapsed;};
struct Numerics {
  uint64_t negative_clamps=0, severe_negative=0, zero_normalizations=0;
  double minimum_preclamp=0, minimum_positive=1, largest_normalization_error=0;
};

struct Engine {
  Options o; int q;
  std::mt19937_64 rng, eval_rng;
  std::vector<int> mult, inverse, frequency_permutation;
  Numerics numeric;
  explicit Engine(Options opts):o(opts),q(1<<opts.e),
     rng(opts.seed),eval_rng(opts.seed^UINT64_C(0x9e3779b97f4a7c15)) {
    mult=type_ii_multiplication(o.e);
    inverse.resize(q); frequency_permutation.resize(q*q);
    // The sum of the type-II basis elements is the multiplicative unit.
    for(int a=1;a<q;++a) for(int b=1;b<q;++b) {
      if(mult[a*q+b]==q-1) inverse[a]=b;
    }
    for(int a=1;a<q;++a) {
      if(!inverse[a]) throw std::runtime_error("Type-II multiplication yielded a non-invertible element");
      for(int u=0;u<q;++u) {
        int v=0;
        for(int j=0;j<o.e;++j) v|=(__builtin_parity(unsigned(u&mult[a*q+(1<<j)]))<<j);
        frequency_permutation[a*q+u]=v;
      }
    }
  }
  static double uniform(std::mt19937_64& g) {
    return (g()>>11)*0x1.0p-53;
  }
  static int random_index(std::mt19937_64&g,int n) {
    // Rejection removes modulo bias, including for random field coefficients.
    uint64_t cutoff=uint64_t(-uint64_t(n))%uint64_t(n),r;
    do {r=g();}while(r<cutoff);
    return int(r%uint64_t(n));
  }
  static void fwht(double* x,int n) {
    for(int h=1;h<n;h*=2) for(int i=0;i<n;i+=2*h)
      for(int j=i;j<i+h;++j) {double a=x[j],b=x[j+h];x[j]=a+b;x[j+h]=a-b;}
  }
  void normalize(double* x,bool convolution=false) {
    double sum=0;
    for(int i=0;i<q;++i) {
      if(x[i]<0) {
        numeric.minimum_preclamp=std::min(numeric.minimum_preclamp,x[i]);
        ++numeric.negative_clamps;
        if(x[i]<-1e-11)++numeric.severe_negative;
        x[i]=0;
      }
      sum+=x[i];
    }
    if(!(sum>0)||!std::isfinite(sum)) {
      ++numeric.zero_normalizations;
      throw std::runtime_error("Zero/nonfinite probability normalization");
    }
    if(convolution) numeric.largest_normalization_error=std::max(numeric.largest_normalization_error,std::abs(sum-1.));
    for(int i=0;i<q;++i) {
      x[i]/=sum;
      if(x[i]>0)numeric.minimum_positive=std::min(numeric.minimum_positive,x[i]);
    }
  }
  std::pair<int,int> true_error(std::mt19937_64& g) const {
    int x=0,z=0;
    for(int j=0;j<o.e;++j) {
      double u=uniform(g);
      if(u<o.p/3) x|=1<<j;
      else if(u<2*o.p/3)z|=1<<j;
      else if(u<o.p){x|=1<<j;z|=1<<j;}
    }
    return {x,z};
  }
  // Tensor product channel multiplication, with independent XOR shifts in X/Z.
  // out[dx] = sum_dz Psi(tx XOR dx,tz XOR dz) * input[dz].
  void channel_product(const double* input,int tx,int tz,double* out) const {
    std::copy(input,input+q,out);
    const double a=1-o.p,b=o.p/3;
    for(int bit=0;bit<o.e;++bit) {
      int h=1<<bit, sx=(tx>>bit)&1, sz=(tz>>bit)&1;
      double k00=((sx==0)&&(sz==0))?a:b;
      double k01=((sx==0)&&(sz==1))?a:b;
      double k10=((sx==1)&&(sz==0))?a:b;
      double k11=((sx==1)&&(sz==1))?a:b;
      for(int i=0;i<q;i+=2*h)for(int j=i;j<i+h;++j) {
        double u=out[j],v=out[j+h];
        out[j]=k00*u+k01*v;out[j+h]=k10*u+k11*v;
      }
    }
  }
  void scaled_product(const double*a,const double*b,double*out) {
    // Scaling by maxima protects very small likelihood products. Zeros remain zero.
    double ma=*std::max_element(a,a+q),mb=*std::max_element(b,b+q);
    if(!(ma>0&&mb>0))throw std::runtime_error("Empty incoming message");
    for(int j=0;j<q;++j)out[j]=(a[j]/ma)*(b[j]/mb);
  }
  void sampled_product(const Vec&population,int count,std::mt19937_64&g,double*out) {
    std::fill(out,out+q,1.);
    for(int k=0;k<count;++k) {
      const double*m=&population[random_index(g,o.pop)*q];
      double mm=*std::max_element(m,m+q),mo=*std::max_element(out,out+q);
      if(!(mm>0&&mo>0))throw std::runtime_error("Empty multiple-input product");
      for(int j=0;j<q;++j)out[j]=(out[j]/mo)*(m[j]/mm);
    }
  }
  void variable(const double* same,const double* cross1,const double* cross2,
      int tx,int tz,double* out,double* scratch) {
    scaled_product(cross1,cross2,scratch);
    channel_product(scratch,tx,tz,out);
    double ms=*std::max_element(same,same+q),mo=*std::max_element(out,out+q);
    if(!(ms>0&&mo>0))throw std::runtime_error("Empty channel product");
    for(int j=0;j<q;++j)out[j]=(out[j]/mo)*(same[j]/ms);
    normalize(out);
  }
  void posterior(const double*x1,const double*x2,const double*z1,const double*z2,
      int tx,int tz,double*out,double*scratch,double*scratch2) {
    scaled_product(z1,z2,scratch);
    channel_product(scratch,tx,tz,out);
    scaled_product(x1,x2,scratch2);
    double mo=*std::max_element(out,out+q);
    if(!(mo>0))throw std::runtime_error("Empty posterior channel product");
    for(int j=0;j<q;++j)out[j]=(out[j]/mo)*scratch2[j];
    normalize(out);
  }
  void check_from_inputs(const std::vector<Vec>& inputs,const std::vector<int>& ratios,Vec& out) {
    out.assign(q,1.);
    for(int k=0;k<5;++k) {
      Vec f=inputs[k];fwht(f.data(),q);
      const int* perm=&frequency_permutation[ratios[k]*q];
      for(int j=0;j<q;++j)out[j]*=f[perm[j]];
    }
    fwht(out.data(),q);for(auto&x:out)x/=q;normalize(out.data(),true);
  }
  void initialize(Vec& v) {
    v.resize(o.pop*q); double r=2*o.p/3;
    Vec prior(q);
    for(int x=0;x<q;++x) {int w=__builtin_popcount(unsigned(x));prior[x]=std::pow(r,w)*std::pow(1-r,o.e-w);}
    for(int i=0;i<o.pop;++i) {
      int tx=true_error(rng).first;
      for(int j=0;j<q;++j)v[i*q+j]=prior[j^tx];
    }
  }
  void make_checks(const Vec& v,Vec& c,Vec& fv) {
    fv=v;
    for(int i=0;i<o.pop;++i)fwht(&fv[i*q],q);
    c.resize(o.pop*q);
    std::vector<const double*> f(o.L-1);std::vector<const int*>perm(o.L-1);
    for(int i=0;i<o.pop;++i) {
      // Draw one target coefficient for the entire check-to-variable update.
      // The five ratios share this denominator.
      const int denominator_inverse=inverse[1 << random_index(rng,o.e)];
      for(int k=0;k<o.L-1;++k) {
        f[k]=&fv[random_index(rng,o.pop)*q];
        const int coefficient=1 << random_index(rng,o.e);
        int ratio=mult[coefficient*q+denominator_inverse];
        perm[k]=&frequency_permutation[ratio*q];
      }
      double* out=&c[i*q];
      if(o.L==6)for(int j=0;j<q;++j)out[j]=f[0][perm[0][j]]*f[1][perm[1][j]]*f[2][perm[2][j]]*f[3][perm[3][j]]*f[4][perm[4][j]];
      else {std::fill(out,out+q,1.);for(int k=0;k<o.L-1;++k)for(int j=0;j<q;++j)out[j]*=f[k][perm[k][j]];}
      fwht(out,q);for(int j=0;j<q;++j)out[j]/=q;normalize(out,true);
    }
  }
  void make_variables(const Vec& c,Vec& v) {
    Vec scratch(q),scratch2(q);
    for(int i=0;i<o.pop;++i) {
      if(o.J!=2) {
        sampled_product(c,o.J-1,rng,scratch.data());
        sampled_product(c,o.J,rng,scratch2.data());
        auto[tx,tz]=true_error(rng);double*out=&v[i*q];
        channel_product(scratch2.data(),tx,tz,out);
        double mo=*std::max_element(out,out+q);
        if(!(mo>0))throw std::runtime_error("Empty variable product");
        for(int j=0;j<q;++j)out[j]=(out[j]/mo)*scratch[j];normalize(out);
        continue;
      }
      const double* same=&c[random_index(rng,o.pop)*q];
      const double* c1=&c[random_index(rng,o.pop)*q];
      const double* c2=&c[random_index(rng,o.pop)*q];
      auto [tx,tz]=true_error(rng);
      variable(same,c1,c2,tx,tz,&v[i*q],scratch.data());
    }
  }
  Metrics one_metrics(const double* m) const {
    Metrics r;double mx=*std::max_element(m,m+q);
    int ties=0;for(int j=0;j<q;++j)if(m[j]==mx)++ties;
    r.wrong_symbol_mass=1-m[0];r.bayes_symbol_risk=1-mx;
    r.map_symbol_error=(m[0]==mx)?1.-1./ties:1.;
    for(int j=0;j<q;++j)if(m[j]>0)r.entropy_bits-=m[j]*std::log2(m[j]);
    for(int bit=0;bit<o.e;++bit) {
      double s=0;for(int j=0;j<q;++j)if(j&(1<<bit))s+=m[j];
      r.wrong_bit_mass+=s/o.e;
      r.bayes_bit_risk+=std::min(s,1-s)/o.e;
      r.map_bit_error+=(s>.5?1.:(s==.5?.5:0.))/o.e;
    }
    return r;
  }
  static void accumulate(Metrics&a,const Metrics&b,double scale) {
    a.wrong_bit_mass+=scale*b.wrong_bit_mass;a.bayes_bit_risk+=scale*b.bayes_bit_risk;
    a.map_bit_error+=scale*b.map_bit_error;a.wrong_symbol_mass+=scale*b.wrong_symbol_mass;
    a.bayes_symbol_risk+=scale*b.bayes_symbol_risk;a.map_symbol_error+=scale*b.map_symbol_error;
    a.entropy_bits+=scale*b.entropy_bits;
  }
  Row evaluate(int iteration,const Vec&v,const Vec&c,double elapsed) {
    Row r{iteration,{}, {},elapsed};
    for(int i=0;i<o.pop;++i)accumulate(r.cavity,one_metrics(&v[i*q]),1./o.pop);
    int n=o.eval_samples?o.eval_samples:o.pop;
    Vec out(q),scratch(q),scratch2(q);
    for(int i=0;i<n;++i) {
      if(o.J!=2) {
        sampled_product(c,o.J,eval_rng,scratch.data());sampled_product(c,o.J,eval_rng,scratch2.data());
        auto[tx,tz]=true_error(eval_rng);channel_product(scratch2.data(),tx,tz,out.data());
        double mo=*std::max_element(out.begin(),out.end());
        if(!(mo>0))throw std::runtime_error("Empty posterior product");
        for(int j=0;j<q;++j)out[j]=(out[j]/mo)*scratch[j];normalize(out.data());
        accumulate(r.posterior,one_metrics(out.data()),1./n);continue;
      }
      const double*x1=&c[random_index(eval_rng,o.pop)*q];
      const double*x2=&c[random_index(eval_rng,o.pop)*q];
      const double*z1=&c[random_index(eval_rng,o.pop)*q];
      const double*z2=&c[random_index(eval_rng,o.pop)*q];
      auto[tx,tz]=true_error(eval_rng);
      posterior(x1,x2,z1,z2,tx,tz,out.data(),scratch.data(),scratch2.data());
      accumulate(r.posterior,one_metrics(out.data()),1./n);
    }
    return r;
  }
  static void vector_json(std::ostream&out,const Vec&v) {
    out<<'[';for(size_t i=0;i<v.size();++i){if(i)out<<',';out<<v[i];}out<<']';
  }
  void dump_test() {
    std::ofstream out(o.dump_test);if(!out)throw std::runtime_error("Cannot open test dump");out<<std::setprecision(17);
    auto randmsg=[&](){Vec v(q);for(auto&x:v)x=.01+uniform(rng);normalize(v.data());return v;};
    std::vector<Vec> inputs;std::vector<int>coeff,truth,ratios;
    int h0=1 << random_index(rng,o.e),t0=random_index(rng,q),syndrome=mult[h0*q+t0];
    for(int k=0;k<5;++k){inputs.push_back(randmsg());int h=1 << random_index(rng,o.e),t=random_index(rng,q);coeff.push_back(h);truth.push_back(t);ratios.push_back(mult[h*q+inverse[h0]]);syndrome^=mult[h*q+t];}
    Vec co;check_from_inputs(inputs,ratios,co);
    out<<"{\"e\":"<<o.e<<",\"p\":"<<o.p<<",\"basis\":\"type-II optimal normal basis, residue order\""<<",\"check\":{\"central_coefficient\":"<<h0<<",\"central_true_error\":"<<t0<<",\"syndrome\":"<<syndrome<<",\"neighbors\":[";
    for(int k=0;k<5;++k){if(k)out<<',';out<<"{\"coefficient\":"<<coeff[k]<<",\"true_error\":"<<truth[k]<<",\"message_delta\":";vector_json(out,inputs[k]);out<<'}';}
    out<<"],\"output_delta\":";vector_json(out,co);out<<"},\"butterfly\":{";
    std::vector<Vec>cx={randmsg(),randmsg()},cz={randmsg(),randmsg()};
    int tx=random_index(rng,q),tz=random_index(rng,q);
    Vec vx(q),vz(q),px(q),pz(q),scratch(q),scratch2(q);
    variable(cx[0].data(),cz[0].data(),cz[1].data(),tx,tz,vx.data(),scratch.data());
    variable(cz[0].data(),cx[0].data(),cx[1].data(),tz,tx,vz.data(),scratch.data());
    posterior(cx[0].data(),cx[1].data(),cz[0].data(),cz[1].data(),tx,tz,px.data(),scratch.data(),scratch2.data());
    posterior(cz[0].data(),cz[1].data(),cx[0].data(),cx[1].data(),tz,tx,pz.data(),scratch.data(),scratch2.data());
    out<<"\"true_x\":"<<tx<<",\"true_z\":"<<tz<<",\"cx\":[";vector_json(out,cx[0]);out<<',';vector_json(out,cx[1]);out<<"],\"cz\":[";vector_json(out,cz[0]);out<<',';vector_json(out,cz[1]);out<<"]";
    out<<",\"vx_delta\":";vector_json(out,vx);out<<",\"vz_delta\":";vector_json(out,vz);out<<",\"posterior_x_delta\":";vector_json(out,px);out<<",\"posterior_z_delta\":";vector_json(out,pz);out<<"},\"field_examples\":[";
    for(int i=0;i<16;++i){int a=random_index(rng,q),b=random_index(rng,q);if(i)out<<',';out<<"{\"a\":"<<a<<",\"b\":"<<b<<",\"product\":"<<mult[a*q+b]<<'}';}out<<"]}\n";
  }
  static void metrics_json(std::ostream&out,const Metrics&m) {
    out<<"{\"wrong_bit_mass\":"<<m.wrong_bit_mass<<",\"bayes_bit_risk\":"<<m.bayes_bit_risk<<",\"map_bit_error\":"<<m.map_bit_error<<",\"wrong_symbol_mass\":"<<m.wrong_symbol_mass<<",\"bayes_symbol_risk\":"<<m.bayes_symbol_risk<<",\"map_symbol_error\":"<<m.map_symbol_error<<",\"entropy_bits\":"<<m.entropy_bits<<'}';
  }
  void run() {
    if(!o.dump_test.empty())dump_test();if(o.test_only)return;
    // Test fixture generation must not alter the DE random stream.
    rng.seed(o.seed);numeric=Numerics{};
    Vec v,c,fv;initialize(v);
    std::vector<Row> rows;
    auto start=std::chrono::steady_clock::now();
    int streak=0;bool converged=false;
    for(int it=1;it<=o.iters;++it) {
      make_checks(v,c,fv);make_variables(c,v);
      if(it==1||it%o.eval_every==0||it==o.iters) {
        double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        Row r=evaluate(it,v,c,elapsed);rows.push_back(r);
        if(r.posterior.wrong_bit_mass<=o.target&&r.cavity.wrong_bit_mass<=std::sqrt(o.target))++streak;else streak=0;
        if(o.target>0&&streak>=3){converged=true;break;}
      }
    }
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::ofstream file;if(!o.output.empty()){file.open(o.output);if(!file)throw std::runtime_error("Cannot open output");}
    std::ostream&out=o.output.empty()?std::cout:file;out<<std::setprecision(17);
    out<<"{\"schema\":1,\"model\":\"independent type-II basis-element labels, nonorthogonal X/Z population DE\",\"decoder\":\"joint X/Z sum-product\",\"e\":"<<o.e<<",\"q\":"<<q<<",\"basis\":\"type-II optimal normal basis, residue order\""<<",\"J\":"<<o.J<<",\"L\":"<<o.L<<",\"p\":"<<o.p<<",\"population\":"<<o.pop<<",\"seed\":"<<o.seed<<",\"max_iterations\":"<<o.iters<<",\"iterations\":"<<rows.back().iteration<<",\"eval_every\":"<<o.eval_every<<",\"eval_samples\":"<<(o.eval_samples?o.eval_samples:o.pop)<<",\"target\":"<<o.target<<",\"converged\":"<<(converged?"true":"false")<<",\"stopping_rule\":\"posterior centered wrong-bit mass <= target and cavity centered wrong-bit mass <= sqrt(target), on three consecutive evaluations\",\"elapsed_seconds\":"<<elapsed<<",\"numerics\":{\"negative_roundoff_clamps\":"<<numeric.negative_clamps<<",\"severe_negative_count\":"<<numeric.severe_negative<<",\"minimum_preclamp\":"<<numeric.minimum_preclamp<<",\"minimum_positive\":"<<numeric.minimum_positive<<",\"zero_normalizations\":"<<numeric.zero_normalizations<<",\"largest_check_normalization_error\":"<<numeric.largest_normalization_error<<"},\"history\":[";
    for(size_t i=0;i<rows.size();++i){if(i)out<<',';auto&r=rows[i];out<<"{\"iteration\":"<<r.iteration<<",\"elapsed_seconds\":"<<r.elapsed<<",\"cavity\":";metrics_json(out,r.cavity);out<<",\"posterior\":";metrics_json(out,r.posterior);out<<'}';}out<<"]}\n";
    if(!o.output.empty())std::cout<<"e="<<o.e<<" p="<<o.p<<" iterations="<<rows.back().iteration<<" posterior_wrong_bit_mass="<<rows.back().posterior.wrong_bit_mass<<" elapsed="<<elapsed<<"s output="<<o.output<<'\n';
  }
};

int main(int argc,char**argv) {
  try {
    Options o;
    for(int i=1;i<argc;++i) {
      std::string k=argv[i];
      if(k=="--test-only"){o.test_only=true;continue;}
      if(k=="--help") {std::cout<<"de_engine --e 1,2,3,5,6,9 --J 2 --L 6 --p 0..0.75 --pop N --iters N --target T --seed N --eval-every N --eval-samples N --output FILE [--dump-test FILE --test-only]\n";return 0;}
      if(i+1==argc)throw std::runtime_error("Missing value for "+k);std::string v=argv[++i];
      if(k=="--e")o.e=std::stoi(v);else if(k=="--J")o.J=std::stoi(v);else if(k=="--L")o.L=std::stoi(v);else if(k=="--p")o.p=std::stod(v);
      else if(k=="--pop")o.pop=std::stoi(v);else if(k=="--iters")o.iters=std::stoi(v);
      else if(k=="--target")o.target=std::stod(v);else if(k=="--seed")o.seed=std::stoull(v);
      else if(k=="--eval-every")o.eval_every=std::stoi(v);else if(k=="--eval-samples")o.eval_samples=std::stoi(v);
      else if(k=="--output")o.output=v;else if(k=="--dump-test")o.dump_test=v;
      else throw std::runtime_error("Unknown option "+k);
    }
    if(!supports_type_ii(o.e)||o.J<1||o.L<2||o.J>32||o.L>64||o.p<0||o.p>.75||o.pop<1||o.iters<1||o.eval_every<1||o.target<0||o.eval_samples<0)throw std::runtime_error("Invalid parameter range");
    Engine engine(o);engine.run();return 0;
  }catch(const std::exception&e){std::cerr<<"ERROR: "<<e.what()<<'\n';return 2;}
}
