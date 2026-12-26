/* Independent linear Boltzmann solver, NEWTONIAN gauge, khronometric gravity (c2, c14) + aether-seesaw relics.
   Equations: Derivation 2 (derive_action/EQUATIONS.md secs 3-6), re-expressed. No tight-coupling, no streaming, no fluid approximations.
   Integrator: ESDIRK4(3)6L[2]SA (Kennedy & Carpenter) in x=ln a; every stage is an exact O(N) linear solve
   (hierarchy tails eliminated by back-substitution into a small dense core).
   Units Mpc; densities are omega_i = rho_i/(3M^2)/H100^2. K = a^2/M^2 * (3M^2 H100^2) = 3 a^2 H100^2.
   Variables: photon F_l,G_l (MB), u=theta/k, relics X_l = -4 Psi_l/(dlnf0/dlnq) (so X_l=F_l for massless). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define H100 (1.0/2997.92458)
#define NCMAX 17
typedef struct { int nq; double *q,*m,*w,*D; double del,c2,c14,ob,oc,og,oL; int nx; double x0,dx; double *tau,*kd,*cs; } Cos;
enum {PHI,DC,UC,DB,UB,F0,F1,F2,G0,G1,G2,PD,PSI,TH,US,AS};  /* PD=phi', TH=theta_u/k ; US=theta_u/k, AS=A_u/k only for c14>0 */
typedef struct { double a,H,dH,K,W0,kd,cs,tau,rho,P; double *ep,*v,*wr; } Bg;
static double itp(const double*t,const Cos*c,double x){ double s=(x-c->x0)/c->dx; int i=(int)floor(s)-1; if(i<0)i=0; if(i>c->nx-4)i=c->nx-4; double u=s-i;
  return -t[i]*(u-1)*(u-2)*(u-3)/6+t[i+1]*u*(u-2)*(u-3)/2-t[i+2]*u*(u-1)*(u-3)/2+t[i+3]*u*(u-1)*(u-2)/6; }
static void bg(const Cos*c,double x,Bg*b,int rec){ int nq=c->nq; double a=exp(x),r=0,P=0,W=0,a4=a*a*a*a; 
  for(int j=0;j<nq;j++){ double p=c->q[j]/a,h=.5*c->del*p,R=sqrt(h*h+c->m[j]*c->m[j]),s=c->m[j]*c->m[j]/(R+h);
    double e=c->q[j]-a*s,v=1+.5*c->del*s/R,w=s*s*(1+.5*c->del)/(R*p); b->ep[j]=e;b->v[j]=v;b->wr[j]=w; r+=c->w[j]*e;P+=c->w[j]*c->q[j]*v/3;W-=c->w[j]*c->D[j]*e*w/3; }
  r=r/a4+c->og/a4+(c->ob+c->oc)/(a*a*a); P=P/a4+c->og/a4/3; double g=1+1.5*c->c2;
  b->a=a;b->rho=r+c->oL;b->P=P-c->oL;b->H=a*H100*sqrt((r+c->oL)/g);b->dH=-1.5*a*a*H100*H100*(r+P)/g;b->W0=W/a4;b->K=3*a*a*H100*H100;
  if(rec){b->kd=exp(itp(c->kd,c,x));b->cs=itp(c->cs,c,x);b->tau=itp(c->tau,c,x);} }
void background(const Cos*c,int n,const double*x,double*o){ Bg b; b.ep=malloc(24*c->nq);b.v=b.ep+c->nq;b.wr=b.v+c->nq; for(int i=0;i<n;i++){bg(c,x[i],&b,0);double*p=o+6*i;p[0]=b.H;p[1]=b.dH;p[2]=b.rho;p[3]=b.P;p[4]=b.W0;p[5]=b.K;} free(b.ep); }
/* layout of state: core (NC doubles incl. aux), photon tails F_3..F_lg, G_3..G_lg, relics X[l*nq+j], l=0..ln */
typedef struct { const Cos*c; double k; int lg,ln,nc,n,iF,iG,iX; int naive; double *al,*be,*pP,*pS,*pT; } Sys;
/* metric functionals given state -> fills aux PD,PSI,TH. */
typedef struct {double Q,kS1,S,dr;} Mom;
static Mom moments(const Sys*s,const Bg*b,const double*y){ const Cos*c=s->c; int nq=c->nq; double a4=pow(b->a,4),k=s->k,og=c->og/a4,ob=c->ob/pow(b->a,3),oc=c->oc/pow(b->a,3); Mom m;
  const double*X=y+s->iX; double q=0,s1=0,sg=0,dr=0; for(int j=0;j<nq;j++){double z=-c->w[j]*c->D[j]/4; dr+=z*b->ep[j]*X[j]; double t=z*c->q[j]*X[nq+j]; q+=t; s1+=t*b->wr[j]; sg+=z*c->q[j]*b->v[j]*X[2*nq+j];}
  m.dr=dr/a4+og*y[F0]+ob*y[DB]+oc*y[DC]; m.Q=k*(q/a4+og*y[F1]+ob*y[UB]+oc*y[UC]); m.kS1=k*s1/a4; m.S=2./3*(sg/a4+og*y[F2]); if(s->naive)m.kS1=0; return m; }
static void aux(const Sys*s,const Bg*b,double*y){ const Cos*c=s->c; double k=s->k,g=1+1.5*c->c2,c2=c->c2; Mom m=moments(s,b,y); double th; double W0=s->naive?0:b->W0;
  if(c->c14>0) th=y[US]*k; else if(c2>0) th=(1.5*c2*b->K*m.Q/g-b->K*m.kS1)/(c2*k*k/g-3*c2*b->dH-b->K*W0); else th=0;
  y[TH]=th/k; y[PSI]=y[PHI]-1.5*b->K*m.S/(k*k); y[PD]=(b->K*m.Q/(k*k)+c2*th)/(2*g)-b->H*y[PSI]; }
/* f = dy/dtau */
static void deriv(const Sys*s,const Bg*b,double*y,double*f){ const Cos*c=s->c; int nq=c->nq,lg=s->lg,ln=s->ln; double k=s->k,kd=b->kd,H=b->H; aux(s,b,y);
  double pd=y[PD],ps=y[PSI],th=y[TH]*k,Pi=y[F2]+y[G0]+y[G2],R=4*c->og/(3*c->ob*b->a); const double*F=y+s->iF-3,*G=y+s->iG-3; double*fF=f+s->iF-3,*fG=f+s->iG-3;
  f[PHI]=pd; f[DC]=-k*y[UC]+3*pd; f[UC]=-H*y[UC]+k*ps; f[DB]=-k*y[UB]+3*pd; f[UB]=-H*y[UB]+b->cs*k*y[DB]+k*ps+R*kd*(.75*y[F1]-y[UB]);
  f[F0]=-k*y[F1]+4*pd; f[F1]=k/3*(y[F0]-2*y[F2])+4*k/3*ps+kd*(4./3*y[UB]-y[F1]); f[F2]=k/5*(2*y[F1]-3*F[3])-kd*y[F2]+kd*Pi/10;
  f[G0]=-k*y[G1]-kd*(y[G0]-Pi/2); f[G1]=k/3*(y[G0]-2*y[G2])-kd*y[G1]; f[G2]=k/5*(2*y[G1]-3*G[3])-kd*(y[G2]-Pi/10); f[PD]=f[PSI]=f[TH]=0;
  if(c->c14>0){ double c2=c->c2,g=1+1.5*c2; Mom m=moments(s,b,y); double F_=(b->K*m.Q/(k*k)+c2*th)/(2*g); 
    f[US]=y[AS]-H*y[US]+k*ps; f[AS]=-H*y[AS]+(-c2*(k*k*(th-3*F_)-3*b->dH*th)+b->K*(b->W0*th-m.kS1))/(k*c->c14); }
  for(int l=3;l<=lg;l++){ double Fm=l==3?y[F2]:F[l-1],Gm=l==3?y[G2]:G[l-1]; if(l<lg){fF[l]=k/(2*l+1)*(l*Fm-(l+1)*F[l+1])-kd*F[l];fG[l]=k/(2*l+1)*(l*Gm-(l+1)*G[l+1])-kd*G[l];}
    else {fF[l]=k*Fm-((l+1)/b->tau+kd)*F[l];fG[l]=k*Gm-((l+1)/b->tau+kd)*G[l];} }
  const double*X=y+s->iX;double*fX=f+s->iX; for(int j=0;j<nq;j++){ double kv=k*b->v[j],w=s->naive?0:b->wr[j];
    fX[j]=-kv*X[nq+j]+4*pd-4./3*w*th; fX[nq+j]=kv/3*(X[j]-2*X[2*nq+j])+4*k/3*b->ep[j]/c->q[j]*ps; fX[2*nq+j]=kv/5*(2*X[nq+j]-3*X[3*nq+j])+8./15*w*th; }
  for(int l=3;l<=ln;l++) for(int j=0;j<nq;j++){ double kv=k*b->v[j]; fX[l*nq+j]= l<ln? kv/(2*l+1)*(l*X[(l-1)*nq+j]-(l+1)*X[(l+1)*nq+j]) : kv*X[(l-1)*nq+j]-(l+1)/b->tau*X[l*nq+j]; } }
static void lu(int n,double A[NCMAX][NCMAX],double*r){ for(int i=0;i<n;i++){int p=i;for(int j=i+1;j<n;j++)if(fabs(A[j][i])>fabs(A[p][i]))p=j; if(p!=i){for(int l=i;l<n;l++){double t=A[i][l];A[i][l]=A[p][l];A[p][l]=t;}double t=r[i];r[i]=r[p];r[p]=t;}
   for(int j=i+1;j<n;j++){double z=A[j][i]/A[i][i]; if(z!=0){for(int l=i+1;l<n;l++)A[j][l]-=z*A[i][l]; r[j]-=z*r[i];}}} for(int i=n-1;i>=0;i--){for(int l=i+1;l<n;l++)r[i]-=A[i][l]*r[l]; r[i]/=A[i][i];} }
/* solve y - G*f(y) = r  (G has dimension of conformal time) ; result in y */
static void solve(const Sys*s,const Bg*b,double Gm,const double*r,double*y){ const Cos*c=s->c; int nq=c->nq,lg=s->lg,ln=s->ln,nc=s->nc; double k=s->k,kd=b->kd,H=b->H,c2=c->c2,g=1+1.5*c2,K=b->K;
  double A[NCMAX][NCMAX]; memset(A,0,sizeof A); double R[NCMAX]; double al[2][64],be[64];
  /* photon tails */ 
  for(int l=lg;l>=3;l--){ const double*rF=r+s->iF-3,*rG=r+s->iG-3; double d,u; if(l==lg){d=1+Gm*((l+1)/b->tau+kd);u=Gm*k;al[0][l]=rF[l]/d;al[1][l]=rG[l]/d;}
    else {double z=Gm*k*(l+1)/(2*l+1);d=1+Gm*kd+z*be[l+1];u=Gm*k*l/(2*l+1);al[0][l]=(rF[l]-z*al[0][l+1])/d;al[1][l]=(rG[l]-z*al[1][l+1])/d;} be[l]=u/d; }
  /* relic tails + low l with metric columns */ 
  double *a=s->al,*be2=s->be,*cP=s->pP,*cS=s->pS,*cT=s->pT; const double*rX=r+s->iX;
  for(int l=ln;l>=0;l--){ const double*rr=rX+l*nq; double*aa=a+l*nq,*bb=be2+l*nq,*P=cP+l*nq,*S=cS+l*nq,*T=cT+l*nq; const double*an=aa+nq,*bn=bb+nq,*Pn=P+nq,*Sn=S+nq,*Tn=T+nq;
    if(l==ln) for(int j=0;j<nq;j++){double d=1/(1+Gm*(l+1)/b->tau);aa[j]=rr[j]*d;bb[j]=Gm*k*b->v[j]*d;P[j]=S[j]=T[j]=0;}
    else if(l>=3) for(int j=0;j<nq;j++){double gv=Gm*k*b->v[j]/(2*l+1),z=gv*(l+1),d=1/(1+z*bn[j]);aa[j]=(rr[j]-z*an[j])*d;bb[j]=gv*l*d;P[j]=S[j]=T[j]=0;}
    else for(int j=0;j<nq;j++){double w=s->naive?0:b->wr[j],gv=Gm*k*b->v[j]/(2*l+1),z=gv*(l+1),d=1/(1+z*bn[j]);aa[j]=(rr[j]-z*an[j])*d;bb[j]=gv*l*d;
      P[j]=(-z*Pn[j]+(l==0?4*Gm:0))*d; S[j]=(-z*Sn[j]+(l==1?4*Gm*k/3*b->ep[j]/c->q[j]:0))*d; T[j]=(-z*Tn[j]+Gm*k*w*(l==0?-4./3:l==2?8./15:0))*d; } }
  double q[4]={0},s1[4]={0},sg[4]={0}; for(int j=0;j<nq;j++){ double x0[4]={a[j],cP[j],cS[j],cT[j]},x1[4],x2[4]; int i1=nq+j,i2=2*nq+j; double c1[4]={a[i1],cP[i1],cS[i1],cT[i1]},c2_[4]={a[i2],cP[i2],cS[i2],cT[i2]};
    double z=-c->w[j]*c->D[j]/4*c->q[j]; for(int i=0;i<4;i++){x1[i]=c1[i]+be2[i1]*x0[i];x2[i]=c2_[i]+be2[i2]*x1[i];q[i]+=z*x1[i];s1[i]+=z*b->wr[j]*x1[i];sg[i]+=z*b->v[j]*x2[i];} }
  double a4=pow(b->a,4),a3=pow(b->a,3),og=c->og/a4,ob=c->ob/a3,oc=c->oc/a3,Rb=4*c->og/(3*c->ob*b->a); int aP[4]={-1,PD,PSI,TH}; for(int i=0;i<4;i++){q[i]/=a4;s1[i]/=a4;sg[i]*=2/(3*a4); if(s->naive)s1[i]=0;}
  for(int i=0;i<nc;i++){A[i][i]=1;R[i]=r[i];} R[PD]=R[PSI]=R[TH]=0;
#define M(i,j,z) A[i][j]-=Gm*(z)
  M(PHI,PD,1); M(DC,UC,-k);M(DC,PD,3); M(UC,UC,-H);M(UC,PSI,k); M(DB,UB,-k);M(DB,PD,3); M(UB,UB,-H-Rb*kd);M(UB,DB,b->cs*k);M(UB,PSI,k);M(UB,F1,Rb*kd*.75);
  M(F0,F1,-k);M(F0,PD,4); M(F1,F0,k/3);M(F1,F2,-2*k/3);M(F1,PSI,4*k/3);M(F1,UB,kd*4/3);M(F1,F1,-kd);
  M(F2,F1,.4*k);M(F2,F2,-.6*k*be[3]-.9*kd);M(F2,G0,kd/10);M(F2,G2,kd/10);R[F2]-=Gm*.6*k*al[0][3];
  M(G0,G1,-k);M(G0,G0,-kd/2);M(G0,F2,kd/2);M(G0,G2,kd/2); M(G1,G0,k/3);M(G1,G2,-2*k/3);M(G1,G1,-kd);
  M(G2,G1,.4*k);M(G2,G2,-.6*k*be[3]-.9*kd);M(G2,F2,kd/10);M(G2,G0,kd/10);R[G2]-=Gm*.6*k*al[1][3];
  /* aux rows */ double ck[4]={og,ob,oc,0}; int cq[3]={F1,UB,UC};
  double fq=K/(k*2*g); /* PD + H PSI - K Q/(2 g k^2) - c2 k TH/(2g) = 0, Q=k*(...) */
  A[PD][PSI]+=H; A[PD][TH]-=c2*k/(2*g); for(int i=0;i<3;i++)A[PD][cq[i]]-=fq*ck[i]; R[PD]+=fq*q[0]; for(int i=1;i<4;i++)A[PD][aP[i]]-=fq*q[i];
  double fs=1.5*K/(k*k); A[PSI][PHI]-=1; A[PSI][F2]+=fs*2./3*og; R[PSI]-=fs*sg[0]; for(int i=1;i<4;i++)A[PSI][aP[i]]+=fs*sg[i];
  double W0=s->naive?0:b->W0; if(c->c14>0){ A[TH][US]=-1; M(US,US,-H);M(US,AS,1);M(US,PSI,k); M(AS,AS,-H); double e=1/c->c14; M(AS,TH,e*(-c2*(k*k-3*b->dH)+K*W0+1.5*c2*k*k*c2/g));
      double t=e*1.5*c2*K/g; for(int i=0;i<3;i++)M(AS,cq[i],t*ck[i]); R[AS]+=Gm*(t*q[0]-e*K*s1[0]); for(int i=1;i<4;i++)M(AS,aP[i],t*q[i]-e*K*s1[i]); }
  else if(c2>0){ double De=(c2*k*k/g-3*c2*b->dH-K*W0),t=1.5*c2*K/g; /* normalise row by c2 k^2 */ double n=1/(c2*k*k); A[TH][TH]=De*n; for(int i=0;i<3;i++)A[TH][cq[i]]-=n*t*ck[i]; R[TH]=n*(t*q[0]-K*s1[0]); for(int i=1;i<4;i++)A[TH][aP[i]]-=n*(t*q[i]-K*s1[i]); }
  lu(nc,A,R); for(int i=0;i<nc;i++)y[i]=R[i];
  double *F=y+s->iF-3,*G=y+s->iG-3; for(int l=3;l<=lg;l++){F[l]=al[0][l]+be[l]*(l==3?y[F2]:F[l-1]);G[l]=al[1][l]+be[l]*(l==3?y[G2]:G[l-1]);}
  double*X=y+s->iX; double P=y[PD],S=y[PSI],T=y[TH]; for(int l=0;l<=ln;l++){double*xl=X+l*nq,*xm=xl-nq; int o=l*nq; if(l==0)for(int j=0;j<nq;j++)xl[j]=a[j]+cP[j]*P+cS[j]*S+cT[j]*T; else if(l<3)for(int j=0;j<nq;j++)xl[j]=a[o+j]+be2[o+j]*xm[j]+cP[o+j]*P+cS[o+j]*S+cT[o+j]*T; else for(int j=0;j<nq;j++)xl[j]=a[o+j]+be2[o+j]*xm[j];} }
/* adiabatic IC: synchronous series of EQUATIONS.md sec 7 transformed to Newtonian gauge */
static void ic(const Sys*s,const Bg*b,double*y,int leading){ const Cos*c=s->c; int nq=c->nq; double k=s->k,g=1+1.5*c->c2,t=b->tau,x=k*t,on=0; for(int j=0;j<nq;j++)on+=c->w[j]*c->q[j]; double or_=on+c->og,R=on/or_,om=c->ob+c->oc,Rb=c->ob/om; double Y=H100*om/sqrt(g*or_)*t; if(leading)Y=0; 
  double D1=15+4*g*R,D2=15+2*g*R,x2=x*x,x3=x2*x; double h=x2/(2*g)*(1-Y/5),e0=-(15-10*g+4*g*R)/(12*g*D1),e1=(16*g*g*R*R+100*g*g*R+180*g*R-125*g+450)/(120*g*D2*D1); double eta=1+x2*(e0+Y*e1);
  double hp=k*x/g*(1-.3*Y),ep=k*x*(2*e0+3*Y*e1); double thg=-(k*x3/(36*g))*(1-3*Y*(1-R+5*Rb)/(20*(1-R))),thn=k*x3*(-(4*g*R+8*g+15)/(36*g*D1)+Y*(8*g*g*R*R-40*g*g*R+90*g*R+50*g+225)/(240*g*D2*D1));
  double sn=x2*(2/(3*D1)+Y*(4*g*R-5)/(6*D2*D1)),f3=x3*(4/(21*D1)+Y*(4*g*R-5)/(28*D2*D1)); double al=(hp+6*ep)/(2*k*k),H=b->H; double thu=-(k*x3/(12*g))*(1-11*Y/20);
  memset(y,0,8*s->n); y[PHI]=eta-H*al; y[DC]=y[DB]=-h/2-3*H*al; y[UC]=k*al; y[UB]=thg/k+k*al; y[F0]=-2*h/3-4*H*al; y[F1]=4./3*(thg/k+k*al);
  /* tight-coupling quadrupole */ double sg2=8./15*(k*y[F1])/b->kd; y[F2]=sg2; y[G0]=1.25*sg2; y[G2]=.25*sg2;
  double*X=y+s->iX; for(int j=0;j<nq;j++){double eq=b->ep[j]/c->q[j]; X[j]=-2*h/3-4*H*al; X[nq+j]=4./3*eq*(thn/k+k*al); X[2*nq+j]=2*sn; X[3*nq+j]=f3;}
  if(c->c14>0){ y[US]=thu/k+k*al; /* A gauge inv: sync theta_u'+H theta_u */ y[AS]=(3*thu/t*(1)+H*thu)/k-k*0; } }
static const double gam=.25, C_[6]={0,.5,83./250,31./50,17./20,1};
static const double A_[6][6]={{0},{.25,.25},{8611./62500,-1743./31250,.25},{5012029./34652500,-654441./2922500,174375./388108,.25},{15267082809./155376265600.,-71443401./120774400,730878875./902184768,2285395./8070912,.25},{82889./524892,0,15625./83664,69875./102672,-2260./8211,.25}};
static const double Bh[6]={4586570599./29645900160.,0,178811875./945068544,814220225./1159782912,-3700637./11593932,61727./225920};
#define NOUT 24
/* returns number of steps, <0 on failure. out[nout][NOUT] */
long evolve(const Cos*c,double k,int lg,int ln,double xs,int nout,const double*xo,double rtol,double atol,int flags,double*out,double*yfin){
  Sys s={c,k,lg,ln}; s.naive=flags&1; s.nc=c->c14>0?16:14; s.iF=s.nc;s.iG=s.iF+lg-2;s.iX=s.iG+lg-2;s.n=s.iX+(ln+1)*c->nq; int n=s.n,nq=c->nq; int tl=(ln+2)*nq; double*tail=calloc(5*tl,8); s.al=tail;s.be=tail+tl;s.pP=s.be+tl;s.pS=s.pP+tl;s.pT=s.pS+tl;
  double*mem=calloc(9L*n,8),*y=mem,*r=y+n,*Y=r+n,*Kk[6]; for(int i=0;i<6;i++)Kk[i]=Y+n+i*(long)n; Bg b; b.ep=malloc(24*nq);b.v=b.ep+nq;b.wr=b.v+nq;
  double x=xs; bg(c,x,&b,1); ic(&s,&b,y,flags&2); deriv(&s,&b,y,Kk[0]); for(int i=0;i<n;i++)Kk[0][i]/=b.H;
  double h=1e-4,hlast; long st=0,rej=0; int io=0; double eprev=1;
  while(io<nout){ int hit=0; hlast=h; if(h>.1)h=.1; if(x+h>=xo[io]-1e-12){h=xo[io]-x;hit=1;} 
    double err=0; if(h>1e-13){
    for(int q=1;q<6;q++){ bg(c,x+C_[q]*h,&b,1); memcpy(r,y,8*n); for(int p=0;p<q;p++){double z=h*A_[q][p]; if(z!=0)for(int i=0;i<n;i++)r[i]+=z*Kk[p][i];} double G=h*gam/b.H; solve(&s,&b,G,r,Y); double ih=1/(h*gam); for(int i=0;i<n;i++)Kk[q][i]=(Y[i]-r[i])*ih; }
    for(int i=0;i<n;i++){ if(i>=PD&&i<=TH)continue; double e=0; for(int q=0;q<6;q++)e+=(A_[5][q]-Bh[q])*Kk[q][i]; e*=h; double sc=atol+rtol*fmax(fabs(y[i]),fabs(Y[i])); e=fabs(e)/sc; if(e>err)err=e; }
    if(!(err<1e300)){free(mem);free(tail);free(b.ep);return -1;}
    if(err>1){h*=fmax(.2,.9*pow(err,-.25));rej++; if(h<1e-12){free(mem);free(tail);free(b.ep);return -2;}continue;}
    x+=h; memcpy(y,Y,8*n); memcpy(Kk[0],Kk[5],8*n); st++; }
    double fac=err>0?.9*pow(err,-.25*.7)*pow(eprev,.25*.4):4; if(fac>4)fac=4; if(fac<.3)fac=.3; eprev=fmax(err,1e-4); double hn=h*fac; h=hit?fmax(hn,hlast):hn; if(hit&&err>.9)h=hlast*.9;
    if(hit){ bg(c,x,&b,1); aux(&s,&b,y); Mom m=moments(&s,&b,y); double*o=out+(long)NOUT*io; double g=1+1.5*c->c2; const double*X=y+s.iX; double a4=pow(b.a,4),drn=0,qn=0; for(int j=0;j<nq;j++){double z=-c->w[j]*c->D[j]/4;drn+=z*b.ep[j]*X[j];qn+=z*c->q[j]*X[nq+j];}
      o[0]=y[PHI];o[1]=y[PSI];o[2]=y[PD];o[3]=k*y[TH];o[4]=y[DC];o[5]=k*y[UC];o[6]=y[DB];o[7]=k*y[UB];o[8]=y[F0];o[9]=y[F1];o[10]=y[F2];o[11]=y[F2]+y[G0]+y[G2];
      o[12]=drn/a4; o[13]=k*qn/a4; o[14]=m.dr;o[15]=m.Q;o[16]=m.S; 
      double F=y[PD]+b.H*y[PSI],Au=c->c14>0?k*y[AS]:0; double T1=2*k*k*y[PHI],T2=6*g*b.H*F,T3=-3*c->c2*b.H*k*y[TH],T4=b.K*m.dr; o[17]=(T1+T2+T3+T4+c->c14*Au)/fmax(fmax(fabs(T1),fabs(T2)),fabs(T4)); /* 00 residual, not used in evolution */
      o[18]=m.kS1;o[19]=b.H;o[20]=b.K;o[21]=b.W0;o[22]=c->c2>0?(c->c2*k*k/g-3*c->c2*b.dH-b.K*b.W0)/(c->c2*(k*k/g-3*b.dH)):0;o[23]=b.tau; io++; } }
  if(yfin){memcpy(yfin,y,8*n);} free(mem);free(tail);free(b.ep); return st+rej; }
/* self test: |y-G f(y)-r|/|r| for random r */
double selftest(const Cos*c,double k,int lg,int ln,double x,double Gx,int naive){ Sys s={c,k,lg,ln}; s.naive=naive; s.nc=c->c14>0?16:14; s.iF=s.nc;s.iG=s.iF+lg-2;s.iX=s.iG+lg-2;s.n=s.iX+(ln+1)*c->nq; int n=s.n,nq=c->nq,tl=(ln+2)*nq; double*t=calloc(5*tl,8); s.al=t;s.be=t+tl;s.pP=s.be+tl;s.pS=s.pP+tl;s.pT=s.pS+tl;
  double*r=calloc(3*n,8),*y=r+n,*f=y+n; Bg b; b.ep=malloc(24*nq);b.v=b.ep+nq;b.wr=b.v+nq; bg(c,x,&b,1); srand(1); for(int i=0;i<n;i++)r[i]=(i>=PD&&i<=TH)?0:rand()/(double)RAND_MAX-.5; double G=Gx/b.H; solve(&s,&b,G,r,y); double aP=y[PD],aS=y[PSI],aT=y[TH]; deriv(&s,&b,y,f); double e=0,m=0; for(int i=0;i<n;i++)if(i<PD||i>TH){double z=fabs(y[i]-G*f[i]-r[i])/(fabs(y[i])+fabs(G*f[i])+fabs(r[i])+1e-30);if(z>e)e=z;}
  m=fabs(aP-y[PD])/(fabs(aP)+1e-30)+fabs(aS-y[PSI])/(fabs(aS)+1e-30)+fabs(aT-y[TH])/(fabs(aT)+1e-30); free(t);free(r);free(b.ep); return e+m; }
void rktable(double*A,double*bh,double*cc){memcpy(A,A_,sizeof A_);memcpy(bh,Bh,sizeof Bh);memcpy(cc,C_,sizeof C_);}
/* Line of sight. src S0,S1,S2,SE,SP on [nk][nt] (source k grid), interpolated in k by natural spline on fine kf grid by the caller blockwise.
   jl table: jt[2*(ix)] = j_l, j_l' for one l on uniform x grid dxj */
void los(int nt,const double*chi,const double*wt,int nkf,const double*kf,const double*S0,const double*S1,const double*S2,const double*SE,const double*SP,int nl,const int*l,const double*jt,long nxj,double dxj,double*DT,double*DE,double*DP){
  for(int ik=0;ik<nkf;ik++) for(int i=0;i<nl;i++){ const double*J=jt+2*nxj*i; double L=l[i],t=0,e=0,p=0,LL=L*(L+1); double xmin=L>30?L-6*pow(L,.40)-4:0; long o=(long)ik*nt;
    for(int n=0;n<nt;n++){ double x=kf[ik]*chi[n]; if(x<1e-6||x<xmin*.8)continue; double u=x/dxj; long m=(long)u; if(m>=nxj-1)continue; u-=m; const double*z=J+2*m; double h=dxj,u2=u*u,u3=u2*u,v=1-u; double j=(1+2*u)*v*v*z[0]+u*v*v*h*z[1]+u2*(3-2*u)*z[2]+u2*(u-1)*h*z[3];
      double d=(6*u2-6*u)/h*(z[0]-z[2])+(3*u2-4*u+1)*z[1]+(3*u2-2*u)*z[3]; (void)u3; double jpp=-2*d/x-(1-LL/(x*x))*j; double w=wt[n];
      t+=w*(S0[o+n]*j+S1[o+n]*d+S2[o+n]*(3*jpp+j)*.5); e+=w*SE[o+n]*j/(x*x); p+=w*SP[o+n]*j; }
    DT[(long)ik*nl+i]=t; DE[(long)ik*nl+i]=e*sqrt((L+2)*(L+1)*L*(L-1)); DP[(long)ik*nl+i]=p; } }
