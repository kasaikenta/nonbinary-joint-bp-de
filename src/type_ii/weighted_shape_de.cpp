#define main unweighted_shape_engine_cli_main
#include "shape_de.cpp"
#undef main
#include <map>

// Stratified importance population. This is still a numerical DE scheme,
// not a rigorous density bound. All importance likelihood ratios are exact.
struct WOpt {int e=2,n=50000,cap=1000,width=2,iters=1000,eval=10,seed=20261026,app=10000;double p=.0435,target=0;std::string out,fixture;};
struct Particle {Msg m{};double w=0,b=0;};
double beta(const Msg&m,int q){double z=0;for(int i=0;i<q;++i)for(int j=i+1;j<q;++j)z+=2*std::sqrt(m[i])*std::sqrt(m[j])/(q-1);return z;}
struct Alias {
  std::vector<double>prob;std::vector<int>alias;
  void build(const std::vector<double>&w){int n=w.size();prob.resize(n);alias.resize(n);std::vector<int>small,large;long double sum=0;for(auto a:w)sum+=a;if(!(sum>0))throw std::runtime_error("empty alias law");for(int i=0;i<n;++i){prob[i]=(long double)w[i]*n/sum;(prob[i]<1?small:large).push_back(i);alias[i]=i;}while(!small.empty()&&!large.empty()){int a=small.back();small.pop_back();int b=large.back();large.pop_back();alias[a]=b;prob[b]-=1-prob[a];(prob[b]<1?small:large).push_back(b);}for(auto i:small)prob[i]=1;for(auto i:large)prob[i]=1;}
  int sample(Sim&s)const{int i=s.index(prob.size());return s.uniform()<prob[i]?i:alias[i];}
};
struct Density {
  std::vector<Particle>p;Alias regular,tilted;double mu=0,prenorm=1,ess=0,minmass=1,maxmass=0;int bins=0;
  std::map<int,std::pair<double,int>>bin_info;
  void index(int q){std::vector<double>w,r;w.reserve(p.size());r.reserve(p.size());long double sum=0,bs=0;for(auto&a:p){a.b=beta(a.m,q);sum+=a.w;bs+=(long double)a.w*a.b;}if(!(sum>0))throw std::runtime_error("empty density");for(auto&a:p){a.w/=(double)sum;w.push_back(a.w);r.push_back(a.w*a.b);}mu=(double)(bs/sum);regular.build(w);if(mu>0)tilted.build(r);else tilted=regular;}
  const Particle&sample(Sim&s,bool tilt)const{return p[(tilt?tilted:regular).sample(s)];}
};
struct WRow {int it;double sec;Density vstats,cstats;Met cavity,posterior;};
struct WSim {
  WOpt o;Sim s;
  WSim(WOpt opts):o(opts),s([&](){Opt z;z.e=opts.e;z.p=opts.p;z.seed=opts.seed;return z;}()){}
  int bin(double b)const{return b==0?1000000000:int(std::floor(std::log2(b)/o.width));}
  Density compress(std::vector<Particle>&raw){
    Density d;std::map<int,std::vector<int>>groups;long double sw=0,sw2=0;
    for(int i=0;i<(int)raw.size();++i)if(raw[i].w>0){raw[i].b=beta(raw[i].m,s.q);groups[bin(raw[i].b)].push_back(i);sw+=raw[i].w;sw2+=(long double)raw[i].w*raw[i].w;}
    if(!(sw>0))throw std::runtime_error("zero importance batch");d.prenorm=(double)(sw/raw.size());d.ess=(double)(sw*sw/sw2);d.bins=groups.size();
    for(auto&[k,indices]:groups){long double sum=0;for(auto i:indices)sum+=raw[i].w;double mass=(double)(sum/sw);d.minmass=std::min(d.minmass,mass);d.maxmass=std::max(d.maxmass,mass);int count=std::min(o.cap,int(indices.size()));d.bin_info[k]={mass,count};
      if((int)indices.size()<=o.cap){for(auto i:indices){auto a=raw[i];a.w/=(double)sw;d.p.push_back(a);}}
      else {std::vector<double>weights;for(auto i:indices)weights.push_back(raw[i].w);Alias a;a.build(weights);for(int j=0;j<count;++j){auto p=raw[indices[a.sample(s)]];p.w=mass/count;d.p.push_back(p);}}
    }d.index(s.q);return d;
  }
  double tuple(const Density&d,int k,std::array<const Particle*,5>&a){bool anchor=s.uniform()<.5&&d.mu>0;int which=anchor?s.index(k):-1;double sum=0;for(int j=0;j<k;++j){a[j]=&d.sample(s,j==which);sum+=a[j]->b;}return d.mu>0?1./(.5+.5*sum/(k*d.mu)):1.;}
  Particle check_one(const Density&v) {
    std::array<const Particle*,5> a;
    const double weight=tuple(v,5,a);
    const int denominator_inverse=s.inv[s.label()];
    Msg c=s.transformed(a[0]->m,s.mul[s.label()][denominator_inverse]);
    for(int i=1;i<5;++i)c=s.conv(c,s.transformed(a[i]->m,s.mul[s.label()][denominator_inverse]));
    s.canonical(c);
    return {c,weight,0};
  }
  struct Phase {int a,b,d,dx;double z,correction;Msg out;};
  Phase variable_phase(const Msg&x,const Msg&z1,const Msg&z2){Phase r{};if(s.uniform()<.5){int u=s.draw(x),v=s.draw(z1),w=s.draw(z2);auto[nx,nz]=s.noise();r.a=u^nx;r.b=v^nz;r.d=v^w;}else{r.a=s.index(s.q);r.b=s.index(s.q);r.d=s.index(s.q);}for(int xj=0;xj<s.q;++xj)for(int zj=0;zj<s.q;++zj)r.out[xj]+=x[xj]*z1[zj]*z2[zj^r.d]*s.psi[xj^r.a][zj^r.b];for(int i=0;i<s.q;++i)r.z+=r.out[i];r.correction=r.z/(.5*r.z+.5/double(s.q*s.q*s.q));if(r.z>0)s.canonical(r.out);return r;}
  Particle variable_one(const Density&c){std::array<const Particle*,5>a;double w=tuple(c,3,a);auto r=variable_phase(a[0]->m,a[1]->m,a[2]->m);return{r.out,w*r.correction,0};}
  Particle posterior_one(const Density&c){std::array<const Particle*,5>a;double wt=tuple(c,4,a);auto&x=a[0]->m;auto&x2=a[1]->m;auto&z1=a[2]->m;auto&z2=a[3]->m;int ya,yb,dx,dz;if(s.uniform()<.5){int u=s.draw(x),v=s.draw(z1),wx=s.draw(x2),wz=s.draw(z2);auto[nx,nz]=s.noise();ya=u^nx;yb=v^nz;dx=u^wx;dz=v^wz;}else{ya=s.index(s.q);yb=s.index(s.q);dx=s.index(s.q);dz=s.index(s.q);}Msg m{};double z=0;for(int i=0;i<s.q;++i)for(int j=0;j<s.q;++j)m[i]+=x[i]*x2[i^dx]*z1[j]*z2[j^dz]*s.psi[i^ya][j^yb];for(int i=0;i<s.q;++i)z+=m[i];double w=wt*z/(.5*z+.5/double(s.q*s.q*s.q*s.q));if(z>0)s.canonical(m);return{m,w,0};}
  Met metric(const Density&d){Met m;for(auto&a:d.p){auto b=s.metric(a.m);b.z=a.b;b.z_second=a.b*a.b;s.accum(m,b,a.w);}return m;}
  Met app_metric(const Density&d){auto saved=s.rng;Met m;long double sw=0;for(int i=0;i<o.app;++i){auto a=posterior_one(d);if(a.w>0){auto b=s.metric(a.m);b.z=beta(a.m,s.q);b.z_second=b.z*b.z;s.accum(m,b,a.w);sw+=a.w;}}s.rng=saved;if(sw>0){Met r;s.accum(r,m,1./(double)sw);return r;}return m;}
  static void stats(std::ostream&f,const Density&d){int count=0;for(auto&[b,a]:d.bin_info)count+=a.second;f<<"{\"particles\":"<<count<<",\"mean_bhattacharyya\":"<<d.mu<<",\"bins\":"<<d.bins<<",\"mean_importance_weight\":"<<d.prenorm<<",\"proposal_ess\":"<<d.ess<<",\"minimum_bin_mass\":"<<d.minmass<<",\"maximum_bin_mass\":"<<d.maxmass<<",\"bin_masses\":[";bool first=true;for(auto&[b,a]:d.bin_info){if(!first)f<<',';first=false;f<<"["<<b<<','<<a.first<<','<<a.second<<']';}f<<"]}";}
  void fixture(){std::ofstream f(o.fixture);f<<std::setprecision(17)<<"{\"e\":"<<o.e<<",\"q\":"<<s.q<<",\"p\":"<<o.p<<",\"fixtures\":[";auto ar=[&](const Msg&m){f<<'[';for(int i=0;i<s.q;++i){if(i)f<<',';f<<m[i];}f<<']';};for(int k=0;k<20;++k){Msg x{},z1{},z2{};for(auto*m:{&x,&z1,&z2}){for(int i=0;i<s.q;++i)(*m)[i]=.001+s.uniform();s.canonical(*m);}auto r=variable_phase(x,z1,z2);if(k)f<<',';f<<"{\"x\":";ar(x);f<<",\"z1\":";ar(z1);f<<",\"z2\":";ar(z2);f<<",\"a\":"<<r.a<<",\"b\":"<<r.b<<",\"d\":"<<r.d<<",\"evidence\":"<<r.z<<",\"phase_correction\":"<<r.correction<<",\"output\":";ar(r.out);f<<'}';}f<<"]}\n";}
  void run(){if(!o.fixture.empty()){fixture();return;}Density v;Msg m{};double r=2*o.p/3;for(int i=0;i<s.q;++i){int w=__builtin_popcount((unsigned)i);m[i]=std::pow(r,w)*std::pow(1-r,o.e-w);}s.canonical(m);v.p.push_back({m,1,0});v.index(s.q);std::vector<WRow>rows;std::vector<Particle>raw(o.n);auto start=std::chrono::steady_clock::now();int streak=0;for(int it=1;it<=o.iters;++it){for(auto&a:raw)a=check_one(v);Density c=compress(raw);for(auto&a:raw)a=variable_one(c);v=compress(raw);if(it==1||it%o.eval==0||it==o.iters){WRow row;row.it=it;row.sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();row.cavity=metric(v);if(o.app)row.posterior=app_metric(c);row.vstats=v;row.cstats=c;row.vstats.p.clear();row.vstats.p.shrink_to_fit();row.cstats.p.clear();row.cstats.p.shrink_to_fit();row.vstats.regular=Alias{};row.vstats.tilted=Alias{};row.cstats.regular=Alias{};row.cstats.tilted=Alias{};rows.push_back(std::move(row));if(o.target>0&&rows.back().cavity.z<o.target)++streak;else streak=0;if(streak>=3)break;}}
    std::ofstream file;if(!o.out.empty())file.open(o.out);auto&f=o.out.empty()?std::cout:file;f<<std::setprecision(17)<<"{\"engine\":\"weighted stratified posterior shape DE with type-II basis-element labels\",\"e\":"<<o.e<<",\"p\":"<<o.p<<",\"proposals\":"<<o.n<<",\"bin_cap\":"<<o.cap<<",\"log2_beta_bin_width\":"<<o.width<<",\"seed\":"<<o.seed<<",\"iterations\":"<<rows.back().it<<",\"target\":"<<o.target<<",\"importance_mixture_weight\":0.5,\"phase_proposal\":\"0.5 exact evidence plus0.5 uniform\",\"history\":[";for(size_t i=0;i<rows.size();++i){if(i)f<<',';auto&r=rows[i];f<<"{\"iteration\":"<<r.it<<",\"elapsed_seconds\":"<<r.sec<<",\"cavity\":";s.metjson(f,r.cavity);f<<",\"posterior\":";s.metjson(f,r.posterior);f<<",\"variable_population\":";stats(f,r.vstats);f<<",\"check_population\":";stats(f,r.cstats);f<<'}';}f<<"]}\n";if(!o.out.empty())std::cout<<"weighted e="<<o.e<<" p="<<o.p<<" it="<<rows.back().it<<" beta="<<rows.back().cavity.z<<" seconds="<<rows.back().sec<<" output="<<o.out<<'\n';
  }
};
int main(int argc,char**argv){try{WOpt o;for(int i=1;i<argc;++i){std::string k=argv[i];if(i+1==argc)throw std::runtime_error("missing value");std::string v=argv[++i];if(k=="--e")o.e=std::stoi(v);else if(k=="--p")o.p=std::stod(v);else if(k=="--proposals")o.n=std::stoi(v);else if(k=="--bin-cap")o.cap=std::stoi(v);else if(k=="--bin-width")o.width=std::stoi(v);else if(k=="--iters")o.iters=std::stoi(v);else if(k=="--eval-every")o.eval=std::stoi(v);else if(k=="--seed")o.seed=std::stoi(v);else if(k=="--target")o.target=std::stod(v);else if(k=="--output")o.out=v;else if(k=="--eval-samples")o.app=std::stoi(v);else if(k=="--dump-fixture")o.fixture=v;else throw std::runtime_error("unknown option "+k);}if(o.e<1||o.e>3||o.n<1||o.cap<1||o.width<1||o.iters<1||o.eval<1||o.p<0||o.p>.75)throw std::runtime_error("invalid options");WSim s(o);s.run();return 0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
