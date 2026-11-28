#ifndef A2_HYBRID_KERNEL_HPP
#define A2_HYBRID_KERNEL_HPP
#include <random>
#include <functional>
#include <map>
#include <stan/mcmc/hmc/nuts/adapt_diag_e_nuts.hpp>
#include <stan/services/util/run_adaptive_sampler.hpp>
namespace hybrid {
using V=Eigen::VectorXd;using Mat=Eigen::MatrixXd;
inline void check(bool b,const char* m){if(!b)throw std::runtime_error(m);}
inline Mat inverse(const Mat& q){Eigen::LLT<Mat> ch(q);check(ch.info()==Eigen::Success,"HYBRID_PRECISION_SPD");Mat ans=ch.solve(Mat::Identity(q.rows(),q.cols()));check(ans.allFinite(),"HYBRID_INVERSE_FINITE");return ans;}
inline V gaussian(const Mat& q,const V& h,const V& eps){Eigen::LLT<Mat> ch(q);check(ch.info()==Eigen::Success,"HYBRID_GAUSSIAN_SPD");V ans=ch.solve(h)+ch.matrixU().solve(eps);check(ans.allFinite(),"HYBRID_GAUSSIAN_FINITE");return ans;}

inline bool accept_candidate(V& q,const V& proposal,double& current_lp,double proposed_lp,double uniform){
 check(q.size()==proposal.size() && q.allFinite() && proposal.allFinite(),"HYBRID_HANDOFF_COORDINATES");
 check(std::isfinite(current_lp)&&std::isfinite(proposed_lp)&&std::isfinite(proposed_lp-current_lp),"HYBRID_HANDOFF_DENSITY");
 check(std::isfinite(uniform)&&uniform>=0&&uniform<1,"HYBRID_HANDOFF_UNIFORM");
 bool yes=std::log(uniform)<std::min(0.,proposed_lp-current_lp);
 if(yes){q=proposal;current_lp=proposed_lp;}
 return yes;
}
template<class Model> struct Kernel {
 Model& model;const rapidjson::Value& data;std::map<std::string,int> ci,ui;stan::rng_t conversion_rng;
 int n;double m;V last_detail;
 Kernel(Model& md,const rapidjson::Value& d):model(md),data(d),conversion_rng(stan::services::util::create_rng(17,1)),n(d["N"].GetInt()),m(d["m"].GetDouble()){
  std::vector<std::string> cn,un;model.constrained_param_names(cn,false,false);model.unconstrained_param_names(un,false,false);
  for(size_t i=0;i<cn.size();++i)check(ci.emplace(cn[i],int(i)).second,"HYBRID_C_NAMES");
  for(size_t i=0;i<un.size();++i)check(ui.emplace(un[i],int(i)).second,"HYBRID_U_NAMES");
 }
 double lp(V& q){double ans=model.template log_prob<false,true>(q,&std::cerr);check(std::isfinite(ans),"HYBRID_LP_FINITE");return ans;}
 void gaussian_step(V& u,const V& eps){
  check(eps.size()==1+200+n && eps.allFinite(),"HYBRID_NOISE_DIM");
  std::vector<double> pp(u.data(),u.data()+u.size()),values;std::vector<int> ints;
  // Parameter-only conversion has no generated quantities and consumes no output RNG.
  model.write_array(conversion_rng,pp,ints,values,false,false);
  auto get=[&](const std::string& s){return values.at(ci.at(s));};
  auto vget=[&](const std::string& s,int len){V v(len);for(int i=0;i<len;i++)v(i)=get(s+"."+std::to_string(i+1));return v;};
  auto set=[&](const std::string& s,const V& v){for(int i=0;i<v.size();i++)u(ui.at(s+"."+std::to_string(i+1)))=v(i);};
  V alpha=vget("alpha",100),b=vget("b",100),z(n);z.head(n-1)=vget("z_free",n-1);z(n-1)=-z.head(n-1).sum();
  V sig=vget("sigma_free",2),mu=vget("mu_free",2),hf=vget("h_free",99);Mat L(3,3),xlr(n,2),q(n,100),load=Mat::Zero(100,2);
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)L(i,j)=get("L_Omega."+std::to_string(i+1)+"."+std::to_string(j+1))*(i<2?sig(i):1.);
  for(int i=0;i<n;i++){
   for(int j=0;j<2;j++)xlr(i,j)=get("xLR."+std::to_string(i+1)+"."+std::to_string(j+1));
   for(int g=0;g<100;g++)q(i,g)=get("q_program."+std::to_string(i+1)+"."+std::to_string(g+1));
  }
  load(0,0)=get("lambda_diag.1");load(1,1)=get("lambda_diag.2");
  for(int g=1;g<100;g++)load(g,0)=get("lambda_col1."+std::to_string(g));
  for(int g=2;g<100;g++)load(g,1)=get("lambda_col2."+std::to_string(g-1));
  V h=V::Zero(100);
  for(int k=1;k<100;k++){double den=std::sqrt(double(k*(k+1)));for(int i=0;i<k;i++)h(i)+=hf(k-1)/den;h(k)-=k*hf(k-1)/den;}
  h*=std::sqrt(100./99.);V ds=(V::Constant(100,get("mu_d"))+.5*h).array().exp();
  Mat cov=load*load.transpose();cov.diagonal().array()+=ds.array().square();Mat R=inverse(cov);
  double rp=get("rp"),h2=L(2,2)*L(2,2);check(h2>0 && rp>0 && rp<1,"HYBRID_SUPPORT");Mat K(n,n);V v(n),ones=V::Ones(n);
  for(int i=0;i<n;i++){
   for(int j=0;j<n;j++)K(i,j)=(i==j?1-rp:0)+(data["patient"][i].GetInt()==data["patient"][j].GetInt()?rp:0);
   V centered=xlr.row(i).transpose()-mu;V e=L.topLeftCorner(2,2).template triangularView<Eigen::Lower>().solve(centered);v(i)=L.row(2).head(2).dot(e);
  }
  Mat H=inverse(K);double Ac=b.squaredNorm()/2.25+ones.dot(H*ones)/h2;
  double Bc=b.dot(alpha-V::Constant(100,m))/2.25+ones.dot(H*(v-z))/h2;
  check(Ac>0&&std::isfinite(Bc),"HYBRID_C_CONDITIONAL");
  double c=Bc/Ac+eps(0)/std::sqrt(Ac);V a=alpha-b*c;V xd=z+ones*c;
  Mat Q=Mat::Zero(200,200);double sx=xd.sum(),sxx=xd.squaredNorm();
  Q.topLeftCorner(100,100)=n*R;Q.topLeftCorner(100,100).diagonal().array()+=1./2.25;
  Q.topRightCorner(100,100)=sx*R;Q.bottomLeftCorner(100,100)=sx*R;
  Q.bottomRightCorner(100,100)=sxx*R;Q.bottomRightCorner(100,100).diagonal().array()+=4.;
  V linear(200);linear.head(100)=R*q.colwise().sum().transpose()+V::Constant(100,m/2.25);linear.tail(100)=R*(q.transpose()*xd);
  V ab=gaussian(Q,linear,eps.segment(1,200));a=ab.head(100);b=ab.tail(100);
  Mat Qx=H/h2;Qx.diagonal().array()+=b.dot(R*b);V hx=H*v/h2+(q.rowwise()-a.transpose())*(R*b);
  xd=gaussian(Qx,hx,eps.tail(n));c=xd.mean();z=xd-V::Constant(n,c);alpha=a+b*c;
  set("alpha",alpha);set("b",b);set("z_free",z.head(n-1));check(u.allFinite(),"HYBRID_MAPPED_FINITE");
  // Deterministic diagnostics used by fixed acceptance, no hidden kernel draw is retained as a sample.
  last_detail.resize(4+200+n);last_detail(0)=Ac;last_detail(1)=Bc;last_detail(2)=c;last_detail(3)=h2;
  last_detail.segment(4,200)=ab;last_detail.tail(n)=xd;
 }

 double positive_normal(double mu,double sd,const std::function<double()>& normal_draw,const std::function<double()>& uniform_draw){
  check(std::isfinite(mu)&&std::isfinite(sd)&&sd>0,"AUX_TRUNCATED_PARAMETERS");
  double lower=-mu/sd;check(std::isfinite(lower),"AUX_TRUNCATED_LOWER");
  for(int attempt=0;attempt<256;++attempt){
   if(lower<0){double z=normal_draw();if(z>lower){double out=mu+sd*z;check(std::isfinite(out)&&out>0,"AUX_POSITIVE_NORMAL");return out;}}
   else{
    double rate=.5*lower+.5*std::hypot(lower,2.);
    double u1=uniform_draw(),u2=uniform_draw();check(u1>0&&u1<1&&u2>0&&u2<1,"AUX_OPEN_UNIFORM");
    double excess=-std::log(u1)/rate,z=lower+excess;
    if(std::log(u2)<=-.5*(z-rate)*(z-rate)){double out=sd*excess;check(std::isfinite(out)&&out>0,"AUX_POSITIVE_TAIL");return out;}
   }
  }
  throw std::runtime_error("AUX_TRUNCATED_REJECTION_LIMIT");
 }
 V joint_gene(const Mat& precision,const V& linear,int anchor,const std::function<double()>& normal_draw,const std::function<double()>& uniform_draw){
  int size=linear.size();V out(size);
  if(anchor<0){V eps(size);for(int j=0;j<size;j++)eps(j)=normal_draw();return gaussian(precision,linear,eps);}
  Mat cov=inverse(precision);V mean=cov*linear;
  out(anchor)=positive_normal(mean(anchor),std::sqrt(cov(anchor,anchor)),normal_draw,uniform_draw);
  std::vector<int> other;for(int j=0;j<size;j++)if(j!=anchor)other.push_back(j);
  Mat pc(size-1,size-1);V hc(size-1),eps(size-1);
  for(int j=0;j<size-1;j++){hc(j)=linear(other[j])-precision(other[j],anchor)*out(anchor);eps(j)=normal_draw();for(int k=0;k<size-1;k++)pc(j,k)=precision(other[j],other[k]);}
  V rest=gaussian(pc,hc,eps);for(int j=0;j<size-1;j++)out(other[j])=rest(j);
  return out;
 }
 V last_aux_detail;
 void auxiliary_step(V& u,const std::function<double()>& normal_draw,const std::function<double()>& uniform_draw){
  std::vector<double> pp(u.data(),u.data()+u.size()),values;std::vector<int> ints;
  // Parameter-only conversion has no generated quantities and consumes no output RNG.
  model.write_array(conversion_rng,pp,ints,values,false,false);
  auto get=[&](const std::string& s){return values.at(ci.at(s));};
  auto vget=[&](const std::string& s,int len){V v(len);for(int i=0;i<len;i++)v(i)=get(s+"."+std::to_string(i+1));return v;};
  auto set=[&](const std::string& s,const V& v){for(int i=0;i<v.size();i++)u(ui.at(s+"."+std::to_string(i+1)))=v(i);};
  V alpha=vget("alpha",100),b=vget("b",100),z(n);z.head(n-1)=vget("z_free",n-1);z(n-1)=-z.head(n-1).sum();
  V sig=vget("sigma_free",2),mu=vget("mu_free",2),hf=vget("h_free",99);Mat L(3,3),xlr(n,2),q(n,100),load=Mat::Zero(100,2);
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)L(i,j)=get("L_Omega."+std::to_string(i+1)+"."+std::to_string(j+1))*(i<2?sig(i):1.);
  for(int i=0;i<n;i++){
   for(int j=0;j<2;j++)xlr(i,j)=get("xLR."+std::to_string(i+1)+"."+std::to_string(j+1));
   for(int g=0;g<100;g++)q(i,g)=get("q_program."+std::to_string(i+1)+"."+std::to_string(g+1));
  }
  load(0,0)=get("lambda_diag.1");load(1,1)=get("lambda_diag.2");
  for(int g=1;g<100;g++)load(g,0)=get("lambda_col1."+std::to_string(g));
  for(int g=2;g<100;g++)load(g,1)=get("lambda_col2."+std::to_string(g-1));
  V h=V::Zero(100);
  for(int k=1;k<100;k++){double den=std::sqrt(double(k*(k+1)));for(int i=0;i<k;i++)h(i)+=hf(k-1)/den;h(k)-=k*hf(k-1)/den;}
  h*=std::sqrt(100./99.);V ds=(V::Constant(100,get("mu_d"))+.5*h).array().exp();
  Mat cov=load*load.transpose();cov.diagonal().array()+=ds.array().square();Mat R=inverse(cov);
  double rp=get("rp"),h2=L(2,2)*L(2,2);check(h2>0 && rp>0 && rp<1,"HYBRID_SUPPORT");Mat K(n,n);V v(n),ones=V::Ones(n);
  for(int i=0;i<n;i++){
   for(int j=0;j<n;j++)K(i,j)=(i==j?1-rp:0)+(data["patient"][i].GetInt()==data["patient"][j].GetInt()?rp:0);
   V centered=xlr.row(i).transpose()-mu;V e=L.topLeftCorner(2,2).template triangularView<Eigen::Lower>().solve(centered);v(i)=L.row(2).head(2).dot(e);
  }

  Mat H=inverse(K);double Ac=b.squaredNorm()/2.25+ones.dot(H*ones)/h2;
  double Bc=b.dot(alpha-V::Constant(100,m))/2.25+ones.dot(H*(v-z))/h2;
  check(Ac>0&&std::isfinite(Bc),"AUX_C_CONDITIONAL");
  double c=Bc/Ac+normal_draw()/std::sqrt(Ac);V aa=alpha-b*c,xd=z+ones*c;
  V weight=ds.array().square().inverse();check(weight.allFinite()&&(weight.array()>0).all(),"AUX_RESIDUAL_WEIGHT");
  Mat wf=weight.asDiagonal()*load;
  Mat pf=Mat::Identity(2,2)+load.transpose()*wf;Mat fac(n,2);
  for(int i=0;i<n;i++){V ep(2);for(int j=0;j<2;j++)ep(j)=normal_draw();V lin=wf.transpose()*(q.row(i).transpose()-aa-b*xd(i));fac.row(i)=gaussian(pf,lin,ep).transpose();}
  for(int g=0;g<100;g++){
   int dim=(g==0?3:4);Mat design(n,dim);design.col(0)=ones;design.col(1)=xd;design.col(2)=fac.col(0);if(dim==4)design.col(3)=fac.col(1);
   Mat prec=weight(g)*design.transpose()*design;prec(0,0)+=1./2.25;prec(1,1)+=4;prec(2,2)+=4;if(dim==4)prec(3,3)+=16;
   V lin=weight(g)*design.transpose()*q.col(g);lin(0)+=m/2.25;
   int anchor=(g==0?2:(g==1?3:-1));V row=joint_gene(prec,lin,anchor,normal_draw,uniform_draw);
   aa(g)=row(0);b(g)=row(1);load(g,0)=row(2);load(g,1)=(dim==4?row(3):0.);
  }
  Mat design(100,3);design.col(0)=b;design.rightCols(2)=load;
  Mat block=design.transpose()*weight.asDiagonal()*design;block(1,1)+=1;block(2,2)+=1;
  Mat precision=Mat::Zero(3*n,3*n);V linear=V::Zero(3*n),eps(3*n),prior=H*v/h2;
  for(int i=0;i<n;i++){
   precision.block(3*i,3*i,3,3)=block;
   linear.segment(3*i,3)=design.transpose()*weight.asDiagonal()*(q.row(i).transpose()-aa);
   linear(3*i)+=prior(i);
   for(int j=0;j<n;j++)precision(3*i,3*j)+=H(i,j)/h2;
  }
  for(int j=0;j<3*n;j++)eps(j)=normal_draw();
  V joint=gaussian(precision,linear,eps);
  for(int i=0;i<n;i++){xd(i)=joint(3*i);fac.row(i)=joint.segment(3*i+1,2).transpose();}
  c=xd.mean();z=xd-V::Constant(n,c);alpha=aa+b*c;
  set("alpha",alpha);set("b",b);set("z_free",z.head(n-1));
  check(load(0,0)>0&&load(1,1)>0&&load(0,1)==0,"AUX_ANCHOR_SUPPORT");
  u(ui.at("lambda_diag.1"))=std::log(load(0,0));u(ui.at("lambda_diag.2"))=std::log(load(1,1));
  for(int g=1;g<100;g++)u(ui.at("lambda_col1."+std::to_string(g)))=load(g,0);
  for(int g=2;g<100;g++)u(ui.at("lambda_col2."+std::to_string(g-1)))=load(g,1);
  check(u.allFinite(),"AUX_FINAL_COORDINATES");
  last_aux_detail.resize(4+400+3*n);last_aux_detail.head(4)<<Ac,Bc,c,h2;
  last_aux_detail.segment(4,100)=aa;last_aux_detail.segment(104,100)=b;
  for(int g=0;g<100;g++){last_aux_detail(204+2*g)=load(g,0);last_aux_detail(205+2*g)=load(g,1);}
  last_aux_detail.tail(3*n)=joint;
 }

 V reflected(const V& q)const{V out=q;for(int i=1;i<=98;i++)out(ui.at("lambda_col2."+std::to_string(i)))*=-1;return out;}
};
template<class Model> class Sampler:public stan::mcmc::adapt_diag_e_nuts<Model,stan::rng_t>{
 using Base=stan::mcmc::adapt_diag_e_nuts<Model,stan::rng_t>;
 Kernel<Model> kernel;std::mt19937_64 hrng;std::normal_distribution<double> normal{0,1};int warm;long steps=0,accepted=0;bool frozen_seen=false;double frozen_step=0;V frozen_metric;
 public:
 Sampler(Model& m,stan::rng_t& r,const rapidjson::Value& d,unsigned seed,int w):Base(m,r),kernel(m,d),hrng(seed),warm(w){}
 stan::mcmc::sample transition(stan::mcmc::sample& current,stan::callbacks::logger& logger) override{
  V q=current.cont_params(),noise(1+200+kernel.n);for(int i=0;i<noise.size();++i)noise(i)=normal(hrng);
  kernel.gaussian_step(q,noise);
  auto nd=[&](){return normal(hrng);};
  auto ud=[&](){return (double(hrng()>>12)+.5)/4503599627370496.;};
  kernel.auxiliary_step(q,nd,ud);double old=kernel.lp(q);V proposal=kernel.reflected(q);double proposed_lp=kernel.lp(proposal);
  double unif=std::generate_canonical<double,53>(hrng);bool accept=accept_candidate(q,proposal,old,proposed_lp,unif);
  if(accept)accepted++;
  stan::mcmc::sample updated(q,old,0.);
  auto result=Base::transition(updated,logger);++steps;
  if(steps>warm){
   check(!this->adapt_flag_,"HYBRID_ADAPTATION_AFTER_WARMUP");
   if(!frozen_seen){frozen_seen=true;frozen_step=this->get_nominal_stepsize();frozen_metric=this->z_.inv_e_metric_;}
   check(this->get_nominal_stepsize()==frozen_step && this->z_.inv_e_metric_==frozen_metric,"HYBRID_FROZEN_METRIC_DRIFT");
  }
  if(steps==warm || steps==warm+8 || steps==warm+1024)logger.info("HYBRID_COUNTS gaussian="+std::to_string(steps)+" reflection="+std::to_string(steps)+" mh_accept="+std::to_string(accepted)+" auxiliary="+std::to_string(steps)+" nuts="+std::to_string(steps));
  return result;
 }
};
template<class Model>
int run(Model& model,const stan::io::var_context& init,const rapidjson::Value& job,stan::callbacks::interrupt& interrupt,
stan::callbacks::logger& logger,stan::callbacks::writer& init_writer,stan::callbacks::writer& writer,stan::callbacks::writer& diagnostic_writer){
 auto rng=stan::services::util::create_rng(job["seed"].GetUint(),job["chain"].GetUint());
 auto cont=stan::services::util::initialize(model,init,rng,0.,true,logger,init_writer);
 int warm=job["warmup"].GetInt();Sampler<Model> sampler(model,rng,job["data"],job["hybrid_seed"].GetUint(),warm);
 V initial_metric=V::Ones(model.num_params_r());sampler.set_metric(initial_metric);sampler.set_nominal_stepsize(job["stepsize"].GetDouble());sampler.set_stepsize_jitter(job["stepsize_jitter"].GetDouble());sampler.set_max_depth(12);
 auto& ad=sampler.get_stepsize_adaptation();ad.set_mu(std::log(10*job["stepsize"].GetDouble()));ad.set_delta(.99);ad.set_gamma(.05);ad.set_kappa(.75);ad.set_t0(10.);
 sampler.set_window_params(warm,job["init_buffer"].GetUint(),job["term_buffer"].GetUint(),job["window"].GetUint(),logger);
 stan::callbacks::structured_writer metric_writer;
 stan::services::util::run_adaptive_sampler(sampler,model,cont,warm,job["post_warmup_transitions"].GetInt(),1,100,false,rng,interrupt,logger,writer,diagnostic_writer,metric_writer);
 return 0;
}
}
#endif
