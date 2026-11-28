// Fixed-case frontend only. No sample, optimize, diagnose, or generate_quantities CLI.
#define USING_R
#define stan_model a1_base_type
#include "baseline.hpp"
#undef stan_model
#define stan_model a1_post_type
#include "conditional.hpp"
#undef stan_model
#undef USING_R
#include <stan/io/json/json_data.hpp>
#include <stan/model/log_prob_grad.hpp>
#include <stan/services/util/create_rng.hpp>
#include <rapidjson/document.h>
#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>
#include <CommonCrypto/CommonDigest.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <set>
using Vec=Eigen::VectorXd;
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
std::string serialize(const rapidjson::Value& v){rapidjson::StringBuffer b;rapidjson::Writer<rapidjson::StringBuffer> w(b);v.Accept(w);return b.GetString();}
std::string hash(const std::string& s){unsigned char out[CC_SHA256_DIGEST_LENGTH];CC_SHA256(s.data(),CC_LONG(s.size()),out);std::ostringstream q;q<<std::hex<<std::setfill('0');for(auto c:out)q<<std::setw(2)<<unsigned(c);return q.str();}
template<class Model> void evaluate(const rapidjson::Value& cas) {
 std::string ds=serialize(cas["data"]),is=serialize(cas["init"]);std::istringstream din(ds),iin(is);
 stan::json::json_data dc(din),ic(iin);
 Model model(dc,12345,&std::cerr);Vec q;model.transform_inits(ic,q,&std::cerr);check(q.allFinite(),"INIT_FINITE");
 Vec grad;double lp=stan::model::log_prob_grad<false,false>(model,q,grad,&std::cerr);
 check(std::isfinite(lp)&&grad.allFinite(),"TARGET_GRAD_FINITE");
 Vec direction(q.size());for(int i=0;i<q.size();++i)direction[i]=.02*std::sin(double(i+1));
 double ad=grad.dot(direction),h=1e-5;Vec plus=q+h*direction,minus=q-h*direction,gg;
 double fd=(stan::model::log_prob_grad<false,false>(model,plus,gg,&std::cerr)-stan::model::log_prob_grad<false,false>(model,minus,gg,&std::cerr))/(2*h);
 auto rng=stan::services::util::create_rng(12345,1);std::vector<double> position(q.data(),q.data()+q.size()),values;std::vector<int> integers;
 model.write_array(rng,position,integers,values,true,true,&std::cerr);
 std::vector<std::string> names;model.constrained_param_names(names,true,true);
 check(names.size()==values.size()&&std::set<std::string>(names.begin(),names.end()).size()==names.size(),"OUTPUT_COLUMNS");
 std::string schema;for(const auto& n:names)schema+=n+"\n";
 std::vector<size_t> selected;
 for(size_t i=0;i<names.size();++i) {
  const auto& n=names[i];check(std::isfinite(values[i]),"OUTPUT_FINITE");
  if(n=="c_mean"||n=="c_sd"||n=="c"||n=="t"||n.rfind("Z.",0)==0||n.rfind("a.",0)==0||n.rfind("x.",0)==0||n.rfind("u.",0)==0||n.rfind("v.",0)==0||n.rfind("rho.",0)==0||n.rfind("mu0.",0)==0||n.rfind("L_Sigma.",0)==0)selected.push_back(i);
 }
 std::cout<<"lp,nparams,ncolumns,directional_ad,directional_fd,schema_sha256";
 for(auto i:selected)std::cout<<","<<names[i];std::cout<<"\n";
 std::cout<<std::setprecision(17)<<lp<<","<<q.size()<<","<<names.size()<<","<<ad<<","<<fd<<","<<hash(schema);
 for(auto i:selected)std::cout<<","<<values[i];std::cout<<"\n";
}
int main(int argc,char** argv) {
 try {
  check(argc==4&&std::string(argv[1])=="density","OFFLINE_DENSITY_ONLY");
  std::ifstream in(argv[2]);check(in.good(),"PLAN_OPEN");std::string source((std::istreambuf_iterator<char>(in)),{});check(source.size()<=524288,"PLAN_CAP");
  rapidjson::Document p;p.Parse<rapidjson::kParseFullPrecisionFlag>(source.c_str());check(!p.HasParseError()&&p.IsObject(),"PLAN_JSON");
  char* end=nullptr;long k=std::strtol(argv[3],&end,10);check(end&&*end==0&&k>=0&&size_t(k)<p["fixed_cases"].Size(),"CASE_INDEX");
  const auto& c=p["fixed_cases"][k];std::string kind=c["kind"].GetString();
  if(kind=="baseline"){check(c["data"]["recovery_rng"].GetInt()==0,"NO_RANDOM_RECOVERY");evaluate<a1_base_type>(c);}
  else {check(kind=="conditional","KIND");evaluate<a1_post_type>(c);}
  return 0;
 }catch(const std::exception& e){std::cerr<<"A1_NATIVE_ERROR: "<<e.what()<<"\n";return 1;}
}
