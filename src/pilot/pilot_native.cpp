// One source compiled into baseline, conditional and main translation units.
// Only this native callback writes samples; stdout is a framed binary64 pipe.
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <string>
#include <set>
#include <iomanip>
#include <CommonCrypto/CommonDigest.h>
#include <stdexcept>
#include <rapidjson/document.h>
#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>
#ifndef A1_PART
#error A1_PART must be 0(main), 1(baseline), or 2(conditional)
#endif
namespace {
void need(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
std::string json_text(const rapidjson::Value& x){rapidjson::StringBuffer b;rapidjson::Writer<rapidjson::StringBuffer> w(b);x.Accept(w);return b.GetString();}
rapidjson::Document read_jobs(const std::string& path){
 std::string leaf=path.substr(path.find_last_of('/')+1);size_t cap=0;
 if(leaf=="PLAN.json")cap=1048576;
 else if(leaf=="omega_1.json"||leaf=="omega_2.json"||leaf=="omega_3.json"||leaf=="omega_4.json"||leaf=="omega_5.json"||leaf=="omega_6.json"||leaf=="omega_7.json"||leaf=="omega_8.json"||leaf=="omega_9.json"||leaf=="omega_10.json"||leaf=="omega_11.json"||leaf=="omega_12.json"||leaf=="omega_13.json"||leaf=="omega_14.json"||leaf=="omega_15.json"||leaf=="omega_16.json")cap=524288;
 need(cap>0,"JOB_FILE_ROLE");
 std::ifstream f(path,std::ios::binary);need(bool(f),"JOB_FILE_OPEN");f.seekg(0,std::ios::end);
 auto length=f.tellg();need(length>=0&&static_cast<size_t>(length)<=cap,"JOB_FILE_CAP");f.seekg(0);
 std::string s((std::istreambuf_iterator<char>(f)),{});need(s.size()<=cap,"JOB_FILE_CAP");rapidjson::Document p;p.Parse<rapidjson::kParseFullPrecisionFlag>(s.c_str());
 need(!p.HasParseError()&&p.IsObject()&&p.HasMember("jobs")&&p["jobs"].IsArray(),"JOB_JSON");return p;
}
const rapidjson::Value& select_job(const rapidjson::Document& p,const std::string& id){
 const rapidjson::Value* found=nullptr;
 for(const auto& j:p["jobs"].GetArray())if(j.IsObject()&&j.HasMember("id")&&j["id"].GetString()==id){need(found==nullptr,"DUPLICATE_JOB");found=&j;}
 need(found!=nullptr,"JOB_NOT_FOUND");need(json_text(*found).size()<=524288,"SELECTED_JOB_CAP");return *found;
}
}
#if A1_PART==0
int run_baseline(const std::string&,const std::string&);
int run_conditional(const std::string&,const std::string&);
void eval_new_baseline(const rapidjson::Value&,const rapidjson::Value&,int);
void eval_new_post(const rapidjson::Value&,const rapidjson::Value&,int);
int main(int argc,char** argv){
 try{
  need(argc==3,"ONLY_JOB_FILE_AND_ID");auto p=read_jobs(argv[1]);
  if(std::string(argv[2])=="FIXED_POINTS"){
   need(p.HasMember("fixed_cases")&&p["fixed_cases"].Size()==23,"FIXED_CASE_COUNT");
   std::cout.write("A1DENSITY1\n",11);
   for(int i=0;i<23;++i){const auto& c=p["fixed_cases"][i];const auto& d=p["fixed_data"][c["data_key"].GetString()];
    if(std::string(c["kind"].GetString())=="baseline")eval_new_baseline(c,d,i);
    else {need(std::string(c["kind"].GetString())=="conditional","FIXED_KIND");eval_new_post(c,d,i);}
   }
   std::cout.put('E');std::cout.flush();return 0;
  }
  const auto& j=select_job(p,argv[2]);
  std::string kind=j["kind"].GetString();
  if(kind=="baseline")return run_baseline(argv[1],argv[2]);
  need(kind=="conditional","JOB_KIND");return run_conditional(argv[1],argv[2]);
 }catch(const std::exception& e){std::cerr<<"A1_PRODUCER_ERROR: "<<e.what()<<"\n";return 1;}
}

#elif A1_PART==5
void eval_new_baseline(const rapidjson::Value&,const rapidjson::Value&,int);
void eval_new_post(const rapidjson::Value&,const rapidjson::Value&,int);
void eval_ref_baseline(const rapidjson::Value&,const rapidjson::Value&,int);
void eval_ref_post(const rapidjson::Value&,const rapidjson::Value&,int);
int main(int argc,char** argv){
 try{
  need(argc==2,"DENSITY_PLAN_ONLY");auto p=read_jobs(argv[1]);
  need(p.HasMember("fixed_cases")&&p["fixed_cases"].Size()==23,"FIXED_CASE_COUNT");
  std::cout.write("A1DENSITY1\n",11);
  for(int i=0;i<23;++i){
   const auto& c=p["fixed_cases"][i];const auto& d=p["fixed_data"][c["data_key"].GetString()];
   bool base=std::string(c["kind"].GetString())=="baseline";
   if(base){eval_ref_baseline(c,d,i);eval_new_baseline(c,d,i);}
   else {need(std::string(c["kind"].GetString())=="conditional","CASE_KIND");eval_ref_post(c,d,i);eval_new_post(c,d,i);}
  }
  std::cout.put('E');std::cout.flush();return 0;
 }catch(const std::exception& e){std::cerr<<"DENSITY_BATCH_ERROR: "<<e.what()<<"\n";return 1;}
}
#else
#define USING_R
#define stan_model a1_selected_model
#if A1_PART==1
#include "../model/baseline.hpp"
#elif A1_PART==2
#include "../model/conditional.hpp"
#elif A1_PART==3
#include "../reference_model/baseline.hpp"
#elif A1_PART==4
#include "../reference_model/conditional.hpp"
#else
#error Invalid A1_PART
#endif
#undef stan_model
#undef USING_R
#include <stan/io/json/json_data.hpp>
#include <stan/model/log_prob_grad.hpp>
#include <stan/services/util/create_rng.hpp>
#include <stan/services/sample/hmc_nuts_diag_e_adapt.hpp>
#include <stan/callbacks/stream_logger.hpp>
#if A1_PART==1
#include "../baseline_kernel/hybrid_kernel.hpp"
#endif
namespace {
void u32(uint32_t n){char b[4];for(int i=0;i<4;++i)b[i]=char((n>>(8*i))&255);std::cout.write(b,4);}
void binary_double(double x){
 static_assert(sizeof(double)==8&&std::numeric_limits<double>::is_iec559,"binary64 required");
 uint64_t n;std::memcpy(&n,&x,8);char b[8];for(int i=0;i<8;++i)b[i]=char((n>>(8*i))&255);std::cout.write(b,8);
}
#if A1_PART<=2
class BinaryWriter final:public stan::callbacks::writer{
 const rapidjson::Value& job_;std::vector<std::string> expected_;int expected_rows_;
 bool header_=false;int rows_=0;int seen_=0;double emean_=0,em2_=0,ediff_=0,elast_=0;int div_=0,depth_=0;
 public:
 BinaryWriter(const rapidjson::Value& job,const std::vector<std::string>& expected):job_(job),expected_(expected),expected_rows_(job["saved"].GetInt()){}
 void operator()(const std::vector<std::string>& names) override{
  need(!header_&&names==expected_&&names.size()<=static_cast<size_t>(A1_PART==1?6000:1300)&&std::set<std::string>(names.begin(),names.end()).size()==names.size(),"NATIVE_SCHEMA");
  rapidjson::Document h;h.SetObject();auto& a=h.GetAllocator();
  for(const char* key:{"id","kind","data_sha256","seed","chain","warmup","saved"}){
   rapidjson::Value k(key,a),v;v.CopyFrom(job_[key],a);h.AddMember(k,v,a);
  }
#if A1_PART==1
  for(const char* key:{"transaction_id","transition","hybrid_seed","thin","post_warmup_transitions","first_saved_transition","save_phase","adapt_delta"}){
   rapidjson::Value k(key,a),v;v.CopyFrom(job_[key],a);h.AddMember(k,v,a);
  }
#endif
  h.AddMember("format","A1_STREAM_LE_V1",a);rapidjson::Value cols(rapidjson::kArrayType);
  for(const auto& n:names)cols.PushBack(rapidjson::Value(n.c_str(),a),a);
  h.AddMember("columns",cols,a);auto text=json_text(h);need(text.size()<=131072,"STREAM_HEADER_CAP");
  std::cout.write("A1STREAM1\n",10);u32(uint32_t(text.size()));std::cout.write(text.data(),text.size());std::cout.flush();
  need(bool(std::cout),"HEADER_PIPE");header_=true;
 }
 void operator()(const std::vector<double>& row) override{
  need(header_&&row.size()==expected_.size()&&rows_<expected_rows_,"NATIVE_ROW_SHAPE_OR_COUNT");
  for(double x:row)need(std::isfinite(x),"NONFINITE_COMPLETE_NATIVE_ROW");
#if A1_PART==1
  ++seen_;const int thin=job_["thin"].GetInt();
  need(seen_<=job_["post_warmup_transitions"].GetInt(),"ALL_TRANSITION_COUNT_LIMIT");
  need(row[1]>=0&&row[1]<=1&&row[2]>0&&row[3]==std::floor(row[3])&&row[3]>=0&&row[3]<=12&&row[4]==std::floor(row[4])&&row[4]>=0&&(row[5]==0||row[5]==1),"ALL_TRANSITION_SAMPLER_DOMAIN");
  div_+=int(row[5]);depth_+=(row[3]>=12);
  double energy=row[6],delta=energy-emean_;emean_+=delta/seen_;em2_+=delta*(energy-emean_);
  if(seen_>1)ediff_+=(energy-elast_)*(energy-elast_);elast_=energy;
  need(std::isfinite(emean_)&&std::isfinite(em2_)&&std::isfinite(ediff_),"ALL_TRANSITION_ENERGY_ACCUMULATOR");
  if(job_["warmup"].GetInt()==1500&&(div_||depth_)){
   rapidjson::Document evidence(rapidjson::kObjectType);auto& al=evidence.GetAllocator();
   evidence.AddMember("scope","returned_sample_not_failing_integrator_position",al);
   evidence.AddMember("failing_integrator_position","UNKNOWN",al);
   evidence.AddMember("trajectory_energy_error","UNKNOWN",al);
   for(const char* k:{"id","seed","chain","thin","adapt_delta"}){
    rapidjson::Value value;value.CopyFrom(job_[k],al);evidence.AddMember(rapidjson::Value(k,al),value,al);
   }
   evidence.AddMember("post_warmup_transition",seen_,al);evidence.AddMember("saved_before_failure",rows_,al);
   evidence.AddMember("would_save",seen_%thin==0,al);evidence.AddMember("columns_count",uint32_t(row.size()),al);
   std::string hex;hex.reserve(row.size()*16);const char* digit="0123456789abcdef";
   for(double x:row){uint64_t bits;std::memcpy(&bits,&x,8);for(int k=0;k<8;++k){unsigned b=unsigned((bits>>(8*k))&255);hex.push_back(digit[b>>4]);hex.push_back(digit[b&15]);}}
   evidence.AddMember("row_binary64_le_hex",rapidjson::Value(hex.c_str(),al),al);
   auto payload=json_text(evidence);need(payload.size()<=262144,"FAILURE_EVIDENCE_CAP");
   std::cerr<<"DIAGNOSTIC_FAILURE_JSON "<<payload<<"\n";std::cerr.flush();
   std::cerr<<"ALL_TRANSITION_FAILURE step="<<seen_<<" divergence="<<row[5]<<" treedepth="<<row[3]<<"\n";
   throw std::runtime_error("UNSAVED_OR_SAVED_POSTWARMUP_DIAGNOSTIC_FAILURE");
  }
  if(seen_%thin!=0)return;
#endif
  std::cout.put('R');u32(uint32_t(row.size()));for(double x:row)binary_double(x);std::cout.flush();
  need(bool(std::cout),"ROW_PIPE");++rows_;
 }
 void operator()(const std::string& text) override{std::cerr<<"SAMPLER_INFO: "<<text<<"\n";}
 void operator()() override{}
 bool is_valid()const noexcept override{return bool(std::cout);}
 void complete(){
  need(header_&&rows_==expected_rows_,"NATIVE_INCOMPLETE_SAVED_ROWS");
#if A1_PART==1
  need(seen_==job_["post_warmup_transitions"].GetInt()&&seen_==rows_*job_["thin"].GetInt(),"INCOMPLETE_ALL_TRANSITIONS");
  std::cerr<<std::setprecision(17)<<"THIN_DIAGNOSTICS {\"seen\":"<<seen_<<",\"saved\":"<<rows_<<",\"thin\":"<<job_["thin"].GetInt()<<",\"first_saved_transition\":"<<job_["thin"].GetInt()<<",\"last_saved_transition\":"<<seen_<<",\"divergences\":"<<div_<<",\"depth_hits\":"<<depth_<<",\"energy_bfmi\":";
  if(seen_>1&&em2_>0)std::cerr<<(ediff_/(seen_-1))/(em2_/seen_);else std::cerr<<"null";
  std::cerr<<"}\n";
#endif
  std::cout.put('E');u32(uint32_t(rows_));std::cout.flush();need(bool(std::cout),"END_PIPE");
 }
};
#if A1_PART==1
void thin_writer_negative_fixtures(const rapidjson::Value& job,const std::vector<std::string>& columns){
 for(int test=0;test<4;++test){
  rapidjson::Document fake;fake.CopyFrom(job,fake.GetAllocator());fake["warmup"].SetInt(1500);fake["thin"].SetInt(4);fake["saved"].SetInt(8);fake["post_warmup_transitions"].SetInt(32);fake["first_saved_transition"].SetInt(4);
  BinaryWriter w(fake,columns);std::ostringstream capture,errors;auto* old=std::cout.rdbuf(capture.rdbuf());auto* olderr=std::cerr.rdbuf(errors.rdbuf());bool rejected=false;
  std::vector<double> row(columns.size(),0.);row[1]=.5;row[2]=.1;row[3]=2;row[4]=3;row[6]=10.;
  if(test==0)row[5]=1.;if(test==1)row[3]=12.;if(test==2)row.back()=std::numeric_limits<double>::quiet_NaN();if(test==3)row[1]=-1.;
  try{w(columns);w(row);}
  catch(const std::runtime_error& e){std::string what=e.what();rejected=(test<=1?what=="UNSAVED_OR_SAVED_POSTWARMUP_DIAGNOSTIC_FAILURE":test==2?what=="NONFINITE_COMPLETE_NATIVE_ROW":what=="ALL_TRANSITION_SAMPLER_DOMAIN");}
  catch(...){std::cout.rdbuf(old);std::cerr.rdbuf(olderr);throw;}
  std::cout.rdbuf(old);std::cerr.rdbuf(olderr);need(rejected,"THIN_WRITER_NEGATIVE_FIXTURE_NOT_REJECTED");
  std::string stream=capture.str();need(stream.size()>=14,"FIXTURE_HEADER_MISSING");uint32_t n=0;for(int k=0;k<4;++k)n|=uint32_t(uint8_t(stream[10+k]))<<(8*k);
  need(stream.size()==14+n,"FAILED_ROW_MUST_NOT_ENTER_SAMPLE_STREAM");
  if(test<=1){
   std::string text=errors.str(),prefix="DIAGNOSTIC_FAILURE_JSON ";auto pos=text.find(prefix);need(pos!=std::string::npos,"FIXTURE_FAILURE_EVIDENCE_MISSING");
   auto end=text.find('\n',pos);auto payload=text.substr(pos+prefix.size(),end-pos-prefix.size());rapidjson::Document d;d.Parse(payload.c_str());
   need(!d.HasParseError()&&d["post_warmup_transition"].GetInt()==1&&!d["would_save"].GetBool()&&d["saved_before_failure"].GetInt()==0,"FIXTURE_FAILURE_IDENTITY");
   need(std::string(d["scope"].GetString())=="returned_sample_not_failing_integrator_position"&&d["columns_count"].GetUint()==row.size(),"FIXTURE_FAILURE_SCOPE");
   std::string h=d["row_binary64_le_hex"].GetString(),expected;const char* digit="0123456789abcdef";
   for(double x:row){uint64_t bits;std::memcpy(&bits,&x,8);for(int k=0;k<8;++k){unsigned b=unsigned((bits>>(8*k))&255);expected.push_back(digit[b>>4]);expected.push_back(digit[b&15]);}}
   need(h==expected,"FIXTURE_FAILURE_BINARY64_EXACT");
  }
 }
 std::cerr<<"THIN_WRITER_FIXTURES_PASS unsaved_divergence=1 unsaved_depth=1 unsaved_nonfinite=1 unsaved_domain=1 failure_payload_exact=2 failure_row_not_emitted=4\n";
}
#endif
int run_model(const std::string& file,const std::string& id){
 auto p=read_jobs(file);const auto& j=select_job(p,id);
 const int warm=j["warmup"].GetInt(),saved=j["saved"].GetInt();
 #if A1_PART==1
 need((warm==16&&(saved==8||saved==32))||(warm==1500&&saved==1024),"FROZEN_ITERATION_PROFILE");
 need((j["thin"].GetInt()==1||j["thin"].GetInt()==4)&&j["post_warmup_transitions"].GetInt()==saved*j["thin"].GetInt()&&j["first_saved_transition"].GetInt()==j["thin"].GetInt(),"FROZEN_THIN_PROFILE");
 need(warm!=1500||j["thin"].GetInt()==4,"REAL_THIN4_ONLY");
#else
 need((warm==16&&saved==8)||(warm==1500&&saved==1024),"FROZEN_ITERATION_PROFILE");
 need(j["thin"].GetInt()==1,"FROZEN_CONDITIONAL_THIN1");
#endif
 need(!j["save_warmup"].GetBool()&&j["max_depth"].GetInt()==12,"FROZEN_SAMPLER_OPTIONS");
#if A1_PART==1
 need(j["adapt_delta"].GetDouble()==.99,"FROZEN_BASELINE_DELTA099");
#else
 need(j["adapt_delta"].GetDouble()==.95,"FROZEN_CONDITIONAL_DELTA095");
#endif
 need(j["seed"].IsUint()&&j["chain"].GetInt()>=1&&j["chain"].GetInt()<=4,"SEED_CHAIN");
#if A1_PART==1
 need(std::string(j["kind"].GetString())=="baseline"&&j["data"]["recovery_rng"].GetInt()==1,"BASELINE_ACTUAL_RECOVERY_RNG");
#else
 need(std::string(j["kind"].GetString())=="conditional"&&j["data"]["beta_recovery_rng"].GetInt()==1,"CONDITIONAL_KIND_AND_RECOVERY");
#endif
 std::istringstream ds(json_text(j["data"])),is(json_text(j["init"]));stan::json::json_data data(ds),init(is);
 a1_selected_model model(data,j["seed"].GetUint(),&std::cerr);
 std::vector<std::string> columns={"lp__","accept_stat__","stepsize__","treedepth__","n_leapfrog__","divergent__","energy__"};
 std::vector<std::string> model_columns;model.constrained_param_names(model_columns,true,true);columns.insert(columns.end(),model_columns.begin(),model_columns.end());
 #if A1_PART==1
 if(id=="interface_baseline32")thin_writer_negative_fixtures(j,columns);
#endif
 BinaryWriter writer(j,columns);stan::callbacks::writer init_writer,diagnostic_writer;stan::callbacks::interrupt interrupt;
 stan::callbacks::stream_logger logger(std::cerr,std::cerr,std::cerr,std::cerr,std::cerr);
#if A1_PART==1
 const int rc=hybrid::run(model,init,j,interrupt,logger,init_writer,writer,diagnostic_writer);
#else
 const int rc=stan::services::sample::hmc_nuts_diag_e_adapt(model,init,j["seed"].GetUint(),j["chain"].GetUint(),0.,
  warm,saved,1,false,100,j["stepsize"].GetDouble(),j["stepsize_jitter"].GetDouble(),12,.95,j["gamma"].GetDouble(),j["kappa"].GetDouble(),j["t0"].GetDouble(),
  j["init_buffer"].GetUint(),j["term_buffer"].GetUint(),j["window"].GetUint(),interrupt,logger,init_writer,writer,diagnostic_writer);
#endif
 need(rc==0,"STAN_SERVICE_RETURN_CODE");writer.complete();return 0;
}
#endif
std::string schema_hash(const std::vector<std::string>& names){
 std::string s;for(const auto& n:names)s+=n+"\n";
 unsigned char out[CC_SHA256_DIGEST_LENGTH];CC_SHA256(s.data(),CC_LONG(s.size()),out);
 std::ostringstream q;q<<std::hex<<std::setfill('0');for(auto c:out)q<<std::setw(2)<<unsigned(c);return q.str();
}
template<bool Jac> double density(a1_selected_model& model,Eigen::VectorXd& q){
 return model.template log_prob<false,Jac>(q,&std::cerr);
}
template<bool Jac> void mode(a1_selected_model& model,const Eigen::VectorXd& original,const std::vector<std::string>& names,bool base,std::vector<double>& answer,std::vector<double>& fd){
 Eigen::VectorXd q=original,grad;
 double lp=stan::model::log_prob_grad<false,Jac>(model,q,grad,&std::cerr);
 need(std::isfinite(lp)&&grad.allFinite(),"DENSITY_GRAD_FINITE");
 answer.push_back(lp);answer.insert(answer.end(),grad.data(),grad.data()+grad.size());
 // Four fixed directions, centered finite differences. Exactly eight density calls per mode.
 for(int k=0;k<4;++k){
  Eigen::VectorXd direction(q.size());
  for(int i=0;i<q.size();++i)direction[i]=0.02*std::sin(double((i+1)*(k+1)));
  Eigen::VectorXd plus=original+1e-5*direction,minus=original-1e-5*direction;
  fd.push_back(density<Jac>(model,plus));fd.push_back(density<Jac>(model,minus));
 }
}
void frame(char tag,const rapidjson::Document& h,const std::vector<double>& values){
 auto s=json_text(h);need(s.size()<=4096&&values.size()<=20000,"DENSITY_FRAME_CAP");
 std::cout.put(tag);u32(s.size());u32(values.size());std::cout.write(s.data(),s.size());
 for(double v:values){need(std::isfinite(v),"DENSITY_OUTPUT_FINITE");binary_double(v);}
 std::cout.flush();need(bool(std::cout),"DENSITY_PIPE");
}
void evaluate(const rapidjson::Value& c,const rapidjson::Value& d,int idx){
 constexpr bool is_new=A1_PART<=2;constexpr bool base=A1_PART==1||A1_PART==3;
 rapidjson::Document h;h.SetObject();auto& a=h.GetAllocator();h.AddMember("index",idx,a);h.AddMember("version",rapidjson::Value(is_new?"new":"old",a),a);
 h.AddMember("id",rapidjson::Value(c["id"].GetString(),a),a);h.AddMember("kind",rapidjson::Value(base?"baseline":"conditional",a),a);
 const bool reject=idx>=21;
 try{
  if(base)need(d["recovery_rng"].GetInt()==0,"FIXED_RECOVERY_ONLY");
  std::istringstream ds(json_text(d)),is(json_text(c[is_new?"new_init":"old_init"]));
  stan::json::json_data dc(ds),ic(is);a1_selected_model model(dc,12345,&std::cerr);
  // Expected rejects must be data-domain errors at construction, not later numerical failures.
  need(!reject,"EXPECTED_DATA_REJECTION_NOT_OBSERVED");
  Eigen::VectorXd q;model.transform_inits(ic,q,&std::cerr);need(q.allFinite(),"INIT_FINITE");
  std::vector<std::string> un,names;model.unconstrained_param_names(un,false,false);model.constrained_param_names(names,true,true);
  need(un.size()==size_t(q.size())&&std::set<std::string>(un.begin(),un.end()).size()==un.size(),"UNCONSTRAINED_SCHEMA");
  std::vector<double> m0,m1,fd;mode<false>(model,q,un,base,m0,fd);mode<true>(model,q,un,base,m1,fd);
  auto rng=stan::services::util::create_rng(12345,1);std::vector<double> pos(q.data(),q.data()+q.size()),values;std::vector<int> ints;
  model.write_array(rng,pos,ints,values,true,true,&std::cerr);
  need(values.size()==names.size(),"CONSTRAINED_SCHEMA");
  std::vector<double> output={m0[0],m1[0]};output.insert(output.end(),pos.begin(),pos.end());
  output.insert(output.end(),m0.begin()+1,m0.end());output.insert(output.end(),m1.begin()+1,m1.end());
  output.insert(output.end(),values.begin(),values.end());output.insert(output.end(),fd.begin(),fd.end());
  h.AddMember("nparams",unsigned(q.size()),a);h.AddMember("nvalues",unsigned(values.size()),a);
  h.AddMember("unconstrained_sha256",rapidjson::Value(schema_hash(un).c_str(),a),a);
  h.AddMember("output_sha256",rapidjson::Value(schema_hash(names).c_str(),a),a);frame('D',h,output);
 }catch(const std::domain_error& e){
  if(!reject)throw;
  std::string error=e.what();need(error.size()<=2048&&error.find("TR")!=std::string::npos&&error.find("0")!=std::string::npos,"WRONG_EXPECTED_REJECTION");
  h.AddMember("error",rapidjson::Value(error.c_str(),a),a);frame('X',h,{});
 }
}
}

#if A1_PART==1
void hybrid_fixed_checks(){
 static bool done=false;if(done)return;done=true;
 std::string input;std::getline(std::cin,input);need(input.size()>0 && input.size()<=2097152,"HYBRID_FIXED_STDIN_CAP");
 rapidjson::Document p;p.Parse<rapidjson::kParseFullPrecisionFlag>(input.c_str());need(!p.HasParseError()&&p["cases"].IsArray()&&p["cases"].Size()==16,"HYBRID_FIXED_INPUT");
 std::istringstream ds(json_text(p["data"]));stan::json::json_data dc(ds);a1_selected_model model(dc,12345,&std::cerr);
 hybrid::Kernel<a1_selected_model> kernel(model,p["data"]);
 {
  Eigen::VectorXd cur=Eigen::VectorXd::Zero(2),prop=Eigen::VectorXd::Ones(2);double lp0=0;
  need(!hybrid::accept_candidate(cur,prop,lp0,-100,.5)&&cur.isZero()&&lp0==0,"HYBRID_REJECT_HANDOFF");
  need(hybrid::accept_candidate(cur,prop,lp0,1,.5)&&cur==prop&&lp0==1,"HYBRID_ACCEPT_HANDOFF");
  bool rejected=false;try{hybrid::accept_candidate(cur,prop,lp0,std::numeric_limits<double>::quiet_NaN(),.5);}catch(const std::runtime_error&){rejected=true;}need(rejected,"HYBRID_NONFINITE_DENSITY_REJECT");
  rejected=false;auto bad=prop;bad(0)=std::numeric_limits<double>::infinity();try{hybrid::accept_candidate(cur,bad,lp0,1,.5);}catch(const std::runtime_error&){rejected=true;}need(rejected,"HYBRID_NONFINITE_POSITION_REJECT");
 }

 {
  auto nd=[](){return 0.;};auto ud=[](){return .37;};
  need(kernel.positive_normal(2.,1.,nd,ud)==2.,"AUX_TRUNCATED_CENTRAL");
  need(kernel.positive_normal(-40.,1.,nd,ud)>0.,"AUX_TRUNCATED_FAR_TAIL");
  bool rejected=false;
  try{kernel.positive_normal(0.,0.,nd,ud);}catch(const std::runtime_error&){rejected=true;}
  need(rejected,"AUX_TRUNCATED_INVALID_REJECT");
  rejected=false;auto badnormal=[](){return -1e100;};
  try{kernel.positive_normal(1.,1.,badnormal,ud);}catch(const std::runtime_error& e){rejected=std::string(e.what())=="AUX_TRUNCATED_REJECTION_LIMIT";}
  need(rejected,"AUX_TRUNCATED_LIMIT_STOP");
  Eigen::MatrixXd qp(2,2);qp<<2.,.7,.7,1.;Eigen::VectorXd lin(2);lin<<2.,.7;
  auto draw=kernel.joint_gene(qp,lin,0,nd,ud);
  need(std::abs(draw(0)-1.)<1e-12&&std::abs(draw(1))<1e-12,"AUX_ANCHOR_MARGINAL_THEN_CONDITIONAL");
 }

 for(int i=0;i<16;i++){
  auto& cas=p["cases"][i];std::istringstream is(json_text(cas["init"]));stan::json::json_data ic(is);Eigen::VectorXd q;model.transform_inits(ic,q,&std::cerr);
  Eigen::VectorXd noise(1+200+kernel.n);for(int j=0;j<noise.size();j++)noise(j)=.125*std::sin(double((i+1)*(j+1)));
  Eigen::VectorXd original=q;kernel.gaussian_step(q,noise);
  for(const auto& kv:kernel.ui){bool changed=kv.first.rfind("alpha.",0)==0||kv.first.rfind("b.",0)==0||kv.first.rfind("z_free.",0)==0;need(changed||q(kv.second)==original(kv.second),"HYBRID_UNTOUCHED_COORDINATE");}
  double lp=kernel.lp(q);stan::mcmc::sample handoff(q,lp,0.);need(handoff.cont_params()==q&&handoff.log_prob()==lp,"HYBRID_SAMPLE_HANDOFF");auto reflected=kernel.reflected(q);double delta=kernel.lp(reflected)-lp;
  auto twice=kernel.reflected(reflected);need(twice==q,"HYBRID_DOUBLE_REFLECTION");
  rapidjson::Document h;h.SetObject();auto& a=h.GetAllocator();h.AddMember("index",i,a);h.AddMember("id",rapidjson::Value(cas["id"].GetString(),a),a);h.AddMember("nparams",unsigned(q.size()),a);h.AddMember("detail",unsigned(kernel.last_detail.size()),a);
  std::vector<double> values={lp,delta};values.insert(values.end(),q.data(),q.data()+q.size());values.insert(values.end(),kernel.last_detail.data(),kernel.last_detail.data()+kernel.last_detail.size());
  frame('K',h,values);

  q=original;int ni=0;
  auto nd=[&](){return .125*std::sin(double((i+1)*(++ni)));};auto ud=[](){return .37;};
  kernel.auxiliary_step(q,nd,ud);
  for(const auto& kv:kernel.ui){
   bool changed=kv.first.rfind("alpha.",0)==0||kv.first.rfind("b.",0)==0||kv.first.rfind("z_free.",0)==0||kv.first.rfind("lambda_",0)==0;
   need(changed||q(kv.second)==original(kv.second),"AUX_UNTOUCHED_COORDINATE");
  }
  double alp=kernel.lp(q);auto aprop=kernel.reflected(q);double adelta=kernel.lp(aprop)-alp;
  rapidjson::Document ah;ah.SetObject();auto& al=ah.GetAllocator();
  ah.AddMember("index",i,al);ah.AddMember("id",rapidjson::Value(cas["id"].GetString(),al),al);
  ah.AddMember("nparams",unsigned(q.size()),al);ah.AddMember("detail",unsigned(kernel.last_aux_detail.size()),al);ah.AddMember("normal_calls",ni,al);
  std::vector<double> av={alp,adelta};av.insert(av.end(),q.data(),q.data()+q.size());av.insert(av.end(),kernel.last_aux_detail.data(),kernel.last_aux_detail.data()+kernel.last_aux_detail.size());
  frame('A',ah,av);

 }
}
#endif

#if A1_PART==1
int run_baseline(const std::string& f,const std::string& id){return run_model(f,id);}
void eval_new_baseline(const rapidjson::Value& c,const rapidjson::Value& d,int idx){hybrid_fixed_checks();evaluate(c,d,idx);}
#elif A1_PART==2
int run_conditional(const std::string& f,const std::string& id){return run_model(f,id);}
void eval_new_post(const rapidjson::Value& c,const rapidjson::Value& d,int idx){evaluate(c,d,idx);}
#elif A1_PART==3
void eval_ref_baseline(const rapidjson::Value& c,const rapidjson::Value& d,int idx){evaluate(c,d,idx);}
#elif A1_PART==4
void eval_ref_post(const rapidjson::Value& c,const rapidjson::Value& d,int idx){evaluate(c,d,idx);}
#endif
#endif

// One conditional+main object; original main logic, no old main object linked.
#if A1_PART==2
int run_baseline(const std::string&,const std::string&);
int run_conditional(const std::string&,const std::string&);
void eval_new_baseline(const rapidjson::Value&,const rapidjson::Value&,int);
void eval_new_post(const rapidjson::Value&,const rapidjson::Value&,int);
int main(int argc,char** argv){
 try{
  need(argc==3,"ONLY_JOB_FILE_AND_ID");auto p=read_jobs(argv[1]);
  if(std::string(argv[2])=="FIXED_POINTS"){
   need(p.HasMember("fixed_cases")&&p["fixed_cases"].Size()==23,"FIXED_CASE_COUNT");
   std::cout.write("A1DENSITY1\n",11);
   for(int i=0;i<23;++i){const auto& c=p["fixed_cases"][i];const auto& d=p["fixed_data"][c["data_key"].GetString()];
    if(std::string(c["kind"].GetString())=="baseline")eval_new_baseline(c,d,i);
    else {need(std::string(c["kind"].GetString())=="conditional","FIXED_KIND");eval_new_post(c,d,i);}
   }
   std::cout.put('E');std::cout.flush();return 0;
  }
  const auto& j=select_job(p,argv[2]);
  std::string kind=j["kind"].GetString();
  if(kind=="baseline")return run_baseline(argv[1],argv[2]);
  need(kind=="conditional","JOB_KIND");return run_conditional(argv[1],argv[2]);
 }catch(const std::exception& e){std::cerr<<"A1_PRODUCER_ERROR: "<<e.what()<<"\n";return 1;}
}

#endif
