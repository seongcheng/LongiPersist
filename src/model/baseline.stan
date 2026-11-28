functions {
 real residual_lpdf(vector q, vector loc, vector ds, matrix load) {
  int g=num_elements(q);
  matrix[g,2] U;
  vector[g] rr=(q-loc) ./ ds;
  matrix[2,2] A;
  vector[2] v;
  for(j in 1:g) U[j]=load[j]/ds[j];
  A=diag_matrix(rep_vector(1.0,2))+crossprod(U);
  v=mdivide_left_spd(A,U'*rr);
  return -0.5*(g*log(2*pi())+2*sum(log(ds))+2*sum(log(diagonal(cholesky_decompose(A))))+dot_self(rr-U*v)+dot_self(v));
 }
}
data {
 int<lower=1> P; int<lower=1> J; int<lower=1> N; int<lower=100,upper=100> G;
 array[N] int<lower=1,upper=P> patient; array[N] int<lower=1,upper=J> site;
 array[N] int<lower=1> TS; array[N] int<lower=1> TR;
 array[N] int<lower=0> NL; array[N,G+2] int<lower=0> nR;
 int<lower=0,upper=1> recovery_rng;
 vector[1+3*P+3*J] recovery_normals;
 real<lower=0,upper=1> recovery_t;
 vector<lower=0>[G] w; real m; real<lower=0> b_sd; real<lower=0> kappa;
}
transformed data {
 matrix[G,G-1] Hsum=rep_matrix(0.0,G,G-1);
 for(k in 1:(G-1)) {for(i in 1:k) Hsum[i,k]=inv_sqrt(1.0*k*(k+1));Hsum[k+1,k]=-k*inv_sqrt(1.0*k*(k+1));}
 array[P] int count=rep_array(0,P);
 if(N!=J) reject("ONE_BASELINE_PER_SITE_REQUIRED");
 if(recovery_t<=0 || recovery_t>=1) reject("RECOVERY_T_SUPPORT");
 if(b_sd!=0.5 || kappa!=10000) reject("FROZEN_SCIENTIFIC_CONSTANT");
 for(n in 1:N) {
  if(site[n]!=n || NL[n]>TS[n] || sum(nR[n])!=TR[n]) reject("BASELINE_SUPPORT");
  count[patient[n]]+=1;
 }
 for(p in 1:P) if(count[p]<1) reject("ALL_PATIENTS_BASELINE_REQUIRED");
}
parameters {
 vector[G] alpha; vector[G] b; vector[2] mu_free; vector<lower=0>[2] sigma_free;
 cholesky_factor_corr[3] L_Omega; real<lower=0,upper=1> rp;
 matrix[N,2] xLR; vector[N-1] z_free;
 real mu_d;vector[G-1] h_free;vector<lower=0>[2] lambda_diag;vector[G-1] lambda_col1;vector[G-2] lambda_col2;matrix[N,G] q_program;
}
transformed parameters {
 vector[N] z;
 vector[G] h=sqrt(1.0*G/(G-1))*Hsum*h_free;
 vector[G] log_d=rep_vector(mu_d,G)+0.5*h;
 vector[G] d_scale=exp(log_d);
 matrix[G,2] Lambda;
 real<lower=0> tau=exp(mu_d);
 matrix[N,G] xi;
 Lambda[1,1]=lambda_diag[1];Lambda[1,2]=0;Lambda[2,2]=lambda_diag[2];
 for(g in 2:G) Lambda[g,1]=lambda_col1[g-1];
 for(g in 3:G) Lambda[g,2]=lambda_col2[g-2];
 if(N>1) z[1:(N-1)]=z_free;
 z[N]=-sum(z_free);
 for(n in 1:N) xi[n]=(q_program[n]-alpha'-z[n]*b')/tau;
}
model {
 matrix[3,3] L=diag_pre_multiply(append_row(sigma_free,1.0),L_Omega);
 matrix[N,N] K;
 matrix[N,2] eLR;
 vector[N] v;
 real h2=square(L[3,3]);
 real logdetK;
 real Ac; real Bc; real chat; real q;
 matrix[N,N] H;
 vector[N] ones=rep_vector(1.0,N);
 for(n in 1:N) {
  for(k in 1:N) K[n,k]=(n==k ? 1-rp : 0)+(patient[n]==patient[k] ? rp : 0);
  eLR[n]=(mdivide_left_tri_low(L[1:2,1:2],xLR[n]'-mu_free))';
  v[n]=dot_product(eLR[n],L[3,1:2]);
 }
 H=inverse_spd(K);logdetK=2*sum(log(diagonal(cholesky_decompose(K))));
 Ac=dot_self(b)/square(1.5)+dot_product(ones,H*ones)/h2;
 Bc=dot_product(b,alpha-rep_vector(m,G))/square(1.5)+dot_product(ones,H*(v-z))/h2;
 chat=Bc/Ac;
 q=dot_self(alpha-b*chat-rep_vector(m,G))/square(1.5)+dot_product(z+chat*ones-v,H*(z+chat*ones-v))/h2;
 // p(X_LR), then the exact integral of p(a)*p(d|X_LR) dc, including Jacobian N.
 target += -0.5*trace(eLR'*H*eLR)-logdetK-N*sum(log(diagonal(L[1:2,1:2])))-N*log(2*pi());
 target += -G*log(1.5)-0.5*G*log(2*pi())-0.5*N*log(2*pi())-0.5*N*log(h2)-0.5*logdetK
           +log(1.0*N)+0.5*log(2*pi())-0.5*log(Ac)-0.5*q;
 b ~ normal(0,b_sd);mu_free ~ normal(m,1.5);
 sigma_free ~ normal(0,0.75);target += 2*log(2.0);
 L_Omega ~ lkj_corr_cholesky(2);rp ~ beta(2,4);
 mu_d ~ normal(0,0.75);h_free ~ std_normal();
 lambda_diag[1] ~ normal(0,0.5);lambda_diag[2] ~ normal(0,0.25);target+=2*log(2.0);
 lambda_col1 ~ normal(0,0.5);lambda_col2 ~ normal(0,0.25);
 for(n in 1:N) target+=residual_lpdf(q_program[n]' | alpha+b*z[n],d_scale,Lambda);
 for(n in 1:N) {
  vector[G+2] eta;
  eta[1]=xLR[n,2];eta[2:(G+1)]=q_program[n]';eta[G+2]=0;
  target += binomial_logit_lpmf(NL[n]|TS[n],xLR[n,1]);
  target += multinomial_logit_lpmf(nR[n]|eta);
 }
}
generated quantities {
 matrix[N,3] Z;
 real c_mean;real c_sd;
 real c;real t;vector[G] a;matrix[N,3] x;matrix[3,3] L_Sigma;vector[3] mu0;matrix[3,P] u;matrix[3,J] v;vector[3] rho;
 {
  matrix[3,3] L=diag_pre_multiply(append_row(sigma_free,1.0),L_Omega);
  matrix[N,N] K;matrix[N,N] H;vector[N] v_cond;vector[N] ones=rep_vector(1.0,N);
  real Ac;real Bc;
  for(n in 1:N) {
   row_vector[2] e=(mdivide_left_tri_low(L[1:2,1:2],xLR[n]'-mu_free))';
   v_cond[n]=dot_product(e,L[3,1:2]);
   for(k in 1:N) K[n,k]=(n==k ? 1-rp : 0)+(patient[n]==patient[k] ? rp : 0);
  }
  H=inverse_spd(K);
  Ac=dot_self(b)/square(1.5)+dot_product(ones,H*ones)/square(L[3,3]);
  Bc=dot_product(b,alpha-rep_vector(m,G))/square(1.5)+dot_product(ones,H*(v_cond-z))/square(L[3,3]);
  c_mean=Bc/Ac;c_sd=inv_sqrt(Ac);
 }
 L_Sigma=diag_pre_multiply(append_row(sigma_free,1.0),L_Omega);
 mu0=append_row(mu_free,0.0);
 c=c_mean+c_sd*(recovery_rng==1 ? normal_rng(0,1) : recovery_normals[1]);
 t=recovery_rng==1 ? beta_rng(2,2) : recovery_t;
 rho[1]=rp;rho[2]=(1-rp)*t;rho[3]=(1-rp)*(1-t);
 a=alpha-b*c;
 for(n in 1:N) {x[n,1:2]=xLR[n];x[n,3]=z[n]+c;}
 for(p in 1:P) {
  vector[3] total=rep_vector(0.0,3);vector[3] noise;int np=0;
  for(n in 1:N) if(patient[n]==p) {total+=x[n]'-mu0;np+=1;}
  for(k in 1:3) noise[k]=recovery_rng==1 ? normal_rng(0,1) : recovery_normals[1+3*(p-1)+k];
  u[,p]=rp/(1+(np-1)*rp)*total+sqrt(rp*(1-rp)/(1+(np-1)*rp))*L_Sigma*noise;
 }
 for(n in 1:N) {
  vector[3] noise;
  for(k in 1:3) noise[k]=recovery_rng==1 ? normal_rng(0,1) : recovery_normals[1+3*P+3*(site[n]-1)+k];
  v[,site[n]]=t*(x[n]'-mu0-u[,patient[n]])+sqrt((1-rp)*t*(1-t))*L_Sigma*noise;
 }
 for(n in 1:N) {
  vector[G+2] eta;vector[G+2] prob;vector[G] program=q_program[n]';
  eta[1]=xLR[n,2];eta[2:(G+1)]=program;eta[G+2]=0;prob=softmax(eta);
  Z[n,1]=xLR[n,1];Z[n,2]=xLR[n,2]-log_sum_exp(append_row(program,0.0));
  Z[n,3]=dot_product(w,log1p(kappa*prob[2:(G+1)]));
 }
}
