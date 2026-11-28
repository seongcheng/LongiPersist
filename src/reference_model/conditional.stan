// A1 cut conditional: all baseline omega, including tau, is DATA.
data {
 int<lower=1> P;int<lower=1> J;int<lower=1> N;int<lower=100,upper=100> G;
 array[N] int<lower=1,upper=P> patient;array[N] int<lower=1,upper=J> site;
 array[N] int<lower=1> TS;array[N] int<lower=1> TR;
 array[N] int<lower=0> NL;array[N,G+2] int<lower=0> nR;
 vector<lower=0>[G] w;real<lower=0> kappa;
 vector[G] a;vector[G] b;vector[3] mu0;
 matrix[3,3] L_Sigma;simplex[3] rho;matrix[3,P] u;matrix[3,J] v;
 real<lower=0> tau;
}
transformed data {
 if(kappa!=10000 || tau<=0 || min(rho)<=0 || min(diagonal(L_Sigma))<=0) reject("OMEGA_SUPPORT");
 for(i in 1:3) for(j in 1:3) if(j>i && L_Sigma[i,j]!=0) reject("LOWER_CHOLESKY_REQUIRED");
 for(n in 1:N) if(NL[n]>TS[n] || sum(nR[n])!=TR[n]) reject("POST_COUNT_SUPPORT");
}
parameters {vector[3] beta;matrix[3,N] z_unit;matrix[N,G] xi;}
transformed parameters {
 matrix[N,3] x;
 for(n in 1:N) x[n]=(mu0+beta+u[,patient[n]]+v[,site[n]]+sqrt(rho[3])*L_Sigma*z_unit[,n])';
}
model {
 beta ~ normal(0,0.5);to_vector(z_unit) ~ std_normal();to_vector(xi) ~ std_normal();
 for(n in 1:N) {
  vector[G+2] eta;eta[1]=x[n,2];eta[2:(G+1)]=a+b*x[n,3]+tau*xi[n]';eta[G+2]=0;
  target += binomial_logit_lpmf(NL[n]|TS[n],x[n,1]);
  target += multinomial_logit_lpmf(nR[n]|eta);
 }
}
generated quantities {
 matrix[N,3] Z;
 for(n in 1:N) {
  vector[G+2] eta;vector[G+2] prob;vector[G] program=a+b*x[n,3]+tau*xi[n]';
  eta[1]=x[n,2];eta[2:(G+1)]=program;eta[G+2]=0;prob=softmax(eta);
  Z[n,1]=x[n,1];Z[n,2]=x[n,2]-log_sum_exp(append_row(program,0.0));
  Z[n,3]=dot_product(w,log1p(kappa*prob[2:(G+1)]));
 }
}
