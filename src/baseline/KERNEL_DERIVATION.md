# Baseline auxiliary joint update: target and numerical checks

The mathematical target and conditional updates below describe the retained baseline kernels. Kernel implementations and sampling profiles are kept separately. Invariance does not imply finite-time convergence.

## Target and transition

The A2 target remains the constrained model in the immutable baseline.stan and conditional.stan. In particular residual covariance is Sigma = D² + Lambda Lambda'; D has the existing log-scale parameterization, column1 loadings N(0,0.5²), column2 loadings N(0,0.25²), lambda11/lambda22 positive and lambda12 exactly zero. No priors, observations or scientific gates change.

Each complete baseline transition is the existing Gaussian c/a/b/x block, the new auxiliary block below, existing anchor-preserving column2 reflection with full-target MH correction, then the existing marginal NUTS transition. Only the final state/GQ is saved. The auxiliary factors are temporary algorithm state, not additional observations or posterior samples. Each component preserves the same target; their composition is invariant, not necessarily reversible. No finite-time error or convergence guarantee is implied.

Recover c from its current exact conditional:
Ac = b'b/2.25 + 1'H1/h²;
Bc = b'(alpha-m1)/2.25 + 1'H(v-z)/h².
Draw c ~ N(Bc/Ac,1/Ac), put a=alpha-bc, x=z+c1. H=K^-1 and v,h² are unchanged conditional xD mean and scale from existing xLR/correlation parameters. The count predictors q_program and xLR remain fixed during this block.

Introduce f_n ~ N(0,I2), with q_n|a,b,x,f ~ N(a+b*x_n+Lambda*f_n,D²). Integrating f yields exactly Sigma. With W=D^-2, each f_n has precision I+Lambda'W Lambda and linear term Lambda'W(q_n-a-b*x_n).

For each gene jointly draw [a_g,b_g,lambda_g1,lambda_g2], omitting fixed lambda12 at gene1. Its design is [1,x,f1,f2], precision X'X/d_g²+diag(1/2.25,4,4,16), linear X'q_g/d_g²+[m/2.25,0,0,0]. Gene1 has positive coordinate lambda11, gene2 positive lambda22; all remaining loading coordinates unrestricted. For an anchored joint normal, first draw the anchor from its MARGINAL normal truncated at0, using mean (Q^-1h)_j and variance (Q^-1)_jj; then draw the remaining coordinates conditional on that anchor with precision Q_RR and linear h_R-Q_Rj*t. Truncating or taking absolute value of an untruncated joint draw is forbidden.

For standardized lower bound l<0, normal rejection has acceptance>1/2. For l>=0 use exponential proposal with rate (l+hypot(l,2))/2, excess=-log(U1)/rate; accept if log(U2)<=-(l+excess-rate)²/2. Return sd*excess in the positive-tail branch to avoid cancellation. A hard256-proposal cap causes an engineering stop; it never substitutes an approximate draw. Open uniforms derive from 52 random bits plus0.5, avoiding0 and1.

Finally jointly draw site-major (x_n,f_n1,f_n2), dimension3N=57. Set V=[b,Lambda]. Each diagonal block gets V'WV+diag(0,1,1), x-x cross-site precision gets H/h², each linear block gets V'W(q_n-a), and x entries get Hv/h². The Schur complement eliminating f equals H/h²+(b'Sigma^-1b)I with linear Hv/h²+(q-a)Sigma^-1b. Recenter c=mean(x), z=x-c1, alpha=a+bc, map positive anchors to their logarithmic unconstrained coordinates, and discard temporary c/f. The c mapping has the same constant Jacobian N as the existing collapsed model.

## Numerical implementation checks

The algorithm checks include serialization, stream layout, fixed densities and gradients, atom-platform behavior and the hybrid transition. Sixteen fixed auxiliary-state cases use chain1..4 by saved indices0/255/511/1023 of the complete predecessor chains. Native A frames are compared to an independently written dense Python reference at original derived tolerances (atol1e-8/rtol1e-10). Checks include:
- exact factor marginal/conditional density identity;
- all100 per-gene joint-density quadratics, positive anchor support;
- full57D Schur precision and linear identities;
- unchanged q/xLR/unmodified coordinates, log anchor mapping and recentering;
- full-target reflection density difference versus residual density difference (atol1e-7/rtol1e-10);
- fixed RNG call counts and existing final NUTS/GQ state handoff.
Native direct fixtures also cover truncated-normal central and far-tail support, invalid parameters, exact rejection-cap stop, and known marginal-anchor/conditional-remainder calculation.
These are implementation/target checks, not repeated scientific simulations. Two short interfaces remain warm16/save8, excluded from scientific evidence.

## Published long baseline profile

The final baseline uses four chains with warmup 1500 and 8192 retained states per chain. Its native part selection, thinning and seeds are specified in PLAN.json. Conditional fitting has a separate profile. Diagnostic targets retain their original arithmetic, including exact Fraction margins. C.8/M.8 and other undefined diagnostics are retained. Successful implementation checks do not establish full-cut precision, calibration or resolution of missing patient measurements.
