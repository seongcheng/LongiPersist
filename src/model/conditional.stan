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
 int<lower=1> P;int<lower=1> J;int<lower=1> N;int<lower=100,upper=100> G;
 array[N] int<lower=1,upper=P> patient;array[N] int<lower=1,upper=J> site;
 array[N] int<lower=1> TS;array[N] int<lower=1> TR;
 array[N] int<lower=0> NL;array[N,G+2] int<lower=0> nR;
 vector<lower=0>[G] w;real<lower=0> kappa;
 vector[G] a;vector[G] b;vector[3] mu0;
 matrix[3,3] L_Sigma;simplex[3] rho;matrix[3,P] u;matrix[3,J] v;
 real<lower=0> tau;vector<lower=0>[G] d_scale;matrix[G,2] Lambda;
 int<lower=0,upper=1> beta_recovery_rng;vector[3] beta_recovery_normals;
}
transformed data {
 matrix[3,3] S=rho[3]*multiply_lower_tri_self_transpose(L_Sigma);
 matrix[3,3] Si=inverse_spd(S);
 matrix[3,3] V=inverse_spd(4*diag_matrix(rep_vector(1.0,3))+N*Si);
 matrix[3,3] LV=cholesky_decompose(V);
 matrix[N,3] site_offset;
 real norm_constant=3*N*log(2*pi())+N*log_determinant(S)+3*log(0.25)-log_determinant(V);
 if(kappa!=10000 || tau<=0 || min(d_scale)<=0 || min(rho)<=0 || min(diagonal(L_Sigma))<=0) reject("OMEGA_SUPPORT");
 for(i in 1:3) for(j in 1:3) if(j>i && L_Sigma[i,j]!=0) reject("LOWER_CHOLESKY_REQUIRED");
 if(Lambda[1,2]!=0 || Lambda[1,1]<=0 || Lambda[2,2]<=0) reject("LAMBDA_ANCHOR");
 for(n in 1:N) {
  if(NL[n]>TS[n] || sum(nR[n])!=TR[n]) reject("POST_COUNT_SUPPORT");
  site_offset[n]=(mu0+u[,patient[n]]+v[,site[n]])';
 }
}
parameters {matrix[N,3] x;matrix[N,G] q_program;}
transformed parameters {
 matrix[N,G] xi;
 for(n in 1:N) xi[n]=(q_program[n]-a'-x[n,3]*b')/tau;
}
model {
 vector[3] total=rep_vector(0.0,3);
 vector[3] bm;
 real quadratic;
 for(n in 1:N) total+=Si*(x[n]-site_offset[n])';
 bm=V*total;
 quadratic=4*dot_self(bm);
 for(n in 1:N) quadratic+=quad_form(Si,(x[n]-site_offset[n])'-bm);
 target+=-0.5*(norm_constant+quadratic);
 for(n in 1:N) {
  vector[G+2] eta;
  target+=residual_lpdf(q_program[n]' | a+b*x[n,3],d_scale,Lambda);
  eta[1]=x[n,2];eta[2:(G+1)]=q_program[n]';eta[G+2]=0;
  target+=binomial_logit_lpmf(NL[n]|TS[n],x[n,1]);
  target+=multinomial_logit_lpmf(nR[n]|eta);
 }
}
generated quantities {
 vector[3] beta;matrix[3,N] z_unit;matrix[N,3] Z;
 vector[3] beta_mean;matrix[3,3] beta_chol;
 {
  vector[3] total=rep_vector(0.0,3);
  vector[3] noise;
  for(n in 1:N) total+=Si*(x[n]-site_offset[n])';
  beta_mean=V*total;beta_chol=LV;
  for(k in 1:3) noise[k]=beta_recovery_rng==1 ? normal_rng(0,1) : beta_recovery_normals[k];
  beta=beta_mean+LV*noise;
 }
 for(n in 1:N) {
  vector[G+2] eta;vector[G+2] prob;vector[G] program=q_program[n]';
  z_unit[,n]=mdivide_left_tri_low(L_Sigma,(x[n]-site_offset[n])'-beta)/sqrt(rho[3]);
  eta[1]=x[n,2];eta[2:(G+1)]=program;eta[G+2]=0;prob=softmax(eta);
  Z[n,1]=x[n,1];Z[n,2]=x[n,2]-log_sum_exp(append_row(program,0.0));
  Z[n,3]=dot_product(w,log1p(kappa*prob[2:(G+1)]));
 }
}
