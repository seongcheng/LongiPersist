"""Scientific calculations and input validation for LongiPersist."""
import math, json, struct, hashlib, io, csv, copy, time
from pathlib import Path
from fractions import Fraction as F
from collections.abc import Mapping
from types import SimpleNamespace
import numpy as np
def need(value, message):
    if not value: raise ValueError(message)
I = SimpleNamespace(need=need)
from core import need,finite,lse,sigmoid,validate_counts

def readout(omega,x,w,kappa=10000):
    xl,xr,xd=x
    logits=[a+b*xd for a,b in zip(omega["a"],omega["b"])]
    norm=lse([xr]+logits+[0.0])
    out=[xl,xr-lse(logits+[0.0]),math.fsum(wi*math.log1p(kappa*math.exp(z-norm)) for wi,z in zip(w,logits))]
    finite(out);return out

class Conditional:
    def __init__(self,data,omega):
        validate_counts(data);self.data=data;self.omega=omega;self.N=data["N"];self.d=3+3*self.N
        need(len(omega["a"])==len(omega["b"])==100,"OMEGA_PROGRAM")
        need(len(omega["mu0"])==3 and len(omega["rho"])==3,"OMEGA_SHAPE")
        L=omega["L_Sigma"];need(len(L)==3 and all(len(v)==3 for v in L),"OMEGA_MATRIX")
        finite([x for v in L for x in v]+omega["a"]+omega["b"]+omega["mu0"]+omega["rho"])
        need(all(x>0 for x in omega["rho"]) and abs(sum(omega["rho"])-1)<1e-10,"RHO")
        need(all(L[i][i]>0 and all(L[i][j]==0 for j in range(i+1,3)) for i in range(3)),"CHOLESKY")
        need(abs(sum(x*x for x in L[2])-1)<1e-10,"SIGMA_D_FIXED")
        need(all(len(omega[k])==3 and all(len(row)==data[n] for row in omega[k]) for k,n in (("u","P"),("v","J"))),"OMEGA_RANDOM_EFFECTS")
        finite([x for k in ("u","v") for row in omega[k] for x in row])
        self.C=[[math.sqrt(omega["rho"][2])*x for x in row] for row in L]
        self.base=[[omega["mu0"][c]+omega["u"][c][data["patient"][n]-1]+omega["v"][c][data["site"][n]-1] for c in range(3)] for n in range(self.N)]
        self.constant=math.fsum(math.lgamma(data["TS"][n]+1)-math.lgamma(data["NL"][n]+1)-math.lgamma(data["TS"][n]-data["NL"][n]+1)+math.lgamma(data["TR"][n]+1)-math.fsum(math.lgamma(x+1) for x in data["nR"][n]) for n in range(self.N))
        local=max(max(data["TS"])/4,max(data["TR"])*max(1,max(x*x for x in omega["b"])))
        self.smooth_bound=1+(self.N/4+sum(x*x for row in self.C for x in row))*local
    def coordinates(self,q):
        need(len(q)==self.d,"PARTICLE_DIMENSION");finite(q)
        return [[self.base[n][c]+q[c]/2+math.fsum(self.C[c][j]*q[3+3*n+j] for j in range(3)) for c in range(3)] for n in range(self.N)]
    def likelihood(self,q):
        logl=self.constant;grad=[0.0]*self.d;d=self.data;o=self.omega
        for n,(xl,xr,xd) in enumerate(self.coordinates(q)):
            eta=[xr]+[a+b*xd for a,b in zip(o["a"],o["b"])]+[0.0]
            norm=lse(eta);p=[math.exp(v-norm) for v in eta]
            logl+=d["NL"][n]*xl-d["TS"][n]*lse([0.0,xl])
            logl+=math.fsum(k*v for k,v in zip(d["nR"][n],eta))-d["TR"][n]*norm
            gx=[d["NL"][n]-d["TS"][n]*sigmoid(xl),d["nR"][n][0]-d["TR"][n]*p[0],math.fsum(o["b"][g]*(d["nR"][n][g+1]-d["TR"][n]*p[g+1]) for g in range(100))]
            for c in range(3):grad[c]+=.5*gx[c]
            for j in range(3):grad[3+3*n+j]=math.fsum(self.C[c][j]*gx[c] for c in range(3))
        finite([logl]+grad);return logl,grad
    def projection(self,q):return [readout(self.omega,x,self.data["w"],self.data["kappa"]) for x in self.coordinates(q)]

class Bridge:
    def __init__(self,old,new,t):
        need(0<=t<=1 and (old is None or old.d==new.d),"BRIDGE_DIMENSION")
        self.old,self.new,self.t,self.d=old,new,t,new.d
    def evaluate(self,q):
        ln,gn=self.new.likelihood(q)
        lo,go=(0.0,[0.0]*self.d) if self.old is None else self.old.likelihood(q)
        v=-.5*math.fsum(x*x for x in q)-self.d*.5*math.log(2*math.pi)+(1-self.t)*lo+self.t*ln
        g=[-x+(1-self.t)*a+self.t*b for x,a,b in zip(q,go,gn)]
        finite([v]+g);return v,g
    def increment(self,q,dt):
        ln,_=self.new.likelihood(q);lo=0.0 if self.old is None else self.old.likelihood(q)[0]
        return dt*(ln-lo)
