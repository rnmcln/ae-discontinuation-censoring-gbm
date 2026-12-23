// Trial generator and estimators for the survival-ascertainment simulations.
// Time unit: months. One replicate = one trial cohort + one external cohort.
#include <Rcpp.h>
#include <random>
#include <algorithm>
#include <vector>
#include <cmath>
using namespace Rcpp;
typedef std::vector<double> dv; typedef std::vector<int> iv;
static const double INF = 1e300;

struct Rng { std::mt19937_64 g; Rng(uint64_t s): g(s) {}
  double u(){ return (((g() >> 11) + 0.5) * 1.1102230246251565e-16); }
  double e(){ return -std::log(u()); }
  double z(){ double a = u(), b = u(); return std::sqrt(-2*std::log(a))*std::cos(6.283185307179586*b); } };

// h(t) = (k/b)(t/b)^(k-1) exp(bA A + bX X + bU U) psi^{t > D}
static inline double dtime(double E, double lp, double D, double psi, double k, double b){
  double cH = std::exp(lp), HD = D < INF ? std::pow(D/b, k) : INF;
  if (E <= cH*HD) return b*std::pow(E/cH, 1/k);
  return b*std::pow(HD + (E - cH*HD)/(cH*psi), 1/k); }

struct Par { double pX,bX,bU,k,b,window,fmin,fmax,gX,gU,aX,aU,a0,lamT,lamC,psiT,psiC,bA,lag; int nT,nC,nH,loseC; };
static Par rd(List p){ Par q;
#define G(n) q.n = as<double>(p[#n]);
  G(pX)G(bX)G(bU)G(k)G(b)G(window)G(fmin)G(fmax)G(gX)G(gU)G(aX)G(aU)G(a0)G(lamT)G(lamC)G(psiT)G(psiC)G(bA)G(lag)
  q.nT = as<int>(p["nT"]); q.nC = as<int>(p["nC"]); q.nH = as<int>(p["nH"]); q.loseC = as<int>(p["loseC"]); return q; }

struct Sub { int A, X, disc, lost; double T, C, D, tf, t; int sf, s; };
static Sub gen(Rng &r, const Par &p, int A, bool lose){ Sub d; d.A = A;
  d.X = r.u() < p.pX; double U = r.z(), lam = A ? p.lamT : p.lamC, psi = A ? p.psiT : p.psiC;
  double er = r.e(); d.D = lam > 0 ? er/(lam*std::exp(p.gX*d.X + p.gU*U)) : INF; if (d.D > p.window) d.D = INF;
  d.T = dtime(r.e(), p.bA*A + p.bX*d.X + p.bU*U, d.D, psi, p.k, p.b);
  d.C = p.fmin + (p.fmax - p.fmin)*r.u(); double ul = r.u();
  d.tf = std::min(d.T, d.C); d.sf = d.T <= d.C; d.disc = d.D < d.tf;
  d.lost = lose && d.disc && (p.a0 >= 1e9 || ul < 1/(1 + std::exp(-(p.a0 + p.aX*d.X + p.aU*U))));
  if (d.lost && d.D + p.lag >= d.tf) d.lost = 0;             // lag = months of continued ascertainment after stopping
  d.t = d.lost ? d.D + p.lag : d.tf; d.s = d.lost ? 0 : d.sf; return d; }

// Weighted data: weight 1 until cut, w afterwards (cut = INF when no change).
struct Obs { double t, cut, w, f; int s, A; };   // f = frequency (bootstrap) weight
struct Est { double b, se, s12, s12se, med, rm, rmse, hr_ok; };

// Cox model for one binary covariate (Breslow ties), model or robust variance.
static void cox(const std::vector<Obs> &d, bool robust, double &beta, double &se){
  int n = d.size(); iv o(n); for (int i=0;i<n;i++) o[i]=i;
  std::sort(o.begin(),o.end(),[&](int a,int b){return d[a].t<d[b].t;});
  dv et, ew1, ew0, R1, R0;                                   // distinct event times
  for (int i=0;i<n;){ int j=i; double w1=0,w0=0; while(j<n && d[o[j]].t==d[o[i]].t){ const Obs&q=d[o[j]];
      if(q.s){ double w=q.f*(q.t>q.cut?q.w:1); (q.A?w1:w0)+=w; } j++; }
    if (w1+w0>0){ et.push_back(d[o[i]].t); ew1.push_back(w1); ew0.push_back(w0);} i=j; }
  int m=et.size(); R1.assign(m,0); R0.assign(m,0); beta=NAN; se=NAN; if(!m) return;
  // risk-set weights: contribution f on (0, min(t,cut)] and f*w on (cut, t]
  dv a1(m+1,0), a0(m+1,0);
  for (const Obs&q : d){ int e = std::upper_bound(et.begin(),et.end(),q.t)-et.begin(); dv &a = q.A?a1:a0;
    if (q.cut<q.t){ int c = std::upper_bound(et.begin(),et.end(),q.cut)-et.begin(); a[0]+=q.f; a[c]-=q.f; a[c]+=q.f*q.w; a[e]-=q.f*q.w; }
    else { a[0]+=q.f; a[e]-=q.f; } }
  double c1=0,c0=0; for(int j=0;j<m;j++){ c1+=a1[j]; c0+=a0[j]; R1[j]=c1; R0[j]=c0; }
  double b=0; bool ok=false;
  for(int it=0;it<40;it++){ double U=0,I=0,eb=std::exp(b); for(int j=0;j<m;j++){ double p=eb*R1[j]/(eb*R1[j]+R0[j]), dn=ew1[j]+ew0[j]; U+=ew1[j]-dn*p; I+=dn*p*(1-p);}
    if(!(I>1e-12)) return; double st=U/I; if(st>1)st=1; if(st<-1)st=-1; b+=st; if(std::fabs(st)<1e-9){ok=true;break;} if(std::fabs(b)>12) return; }
  if(!ok) return; double eb=std::exp(b), I=0; dv P(m), L(m+1,0), LP(m+1,0);
  for(int j=0;j<m;j++){ double S0=eb*R1[j]+R0[j]; P[j]=eb*R1[j]/S0; double dn=ew1[j]+ew0[j]; I+=dn*P[j]*(1-P[j]); L[j+1]=L[j]+dn/S0; LP[j+1]=LP[j]+dn/S0*P[j]; }
  beta=b; if(!robust){ se=std::sqrt(1/I); return; }
  double V=0; for(const Obs&q:d){ int e=std::upper_bound(et.begin(),et.end(),q.t)-et.begin(); double r=q.A?eb:1, s=0;
    int c = q.cut<q.t ? std::upper_bound(et.begin(),et.end(),q.cut)-et.begin() : e;
    s -= r*(q.A*L[c]-LP[c]); s -= q.w*r*(q.A*(L[e]-L[c])-(LP[e]-LP[c]));
    if(q.s) s += (q.t>q.cut?q.w:1)*(q.A-P[e-1]); V += q.f*s*s; }
  se=std::sqrt(V)/I; }

// Kaplan-Meier at tau, median, restricted mean to tau; Greenwood or infinitesimal-jackknife SE.
static void km(const std::vector<Obs> &d, int arm, double tau, bool robust, double &s, double &sse, double &med, double &rm, double &rse){
  std::vector<const Obs*> v; for(const Obs&q:d) if(q.A==arm && q.f>0) v.push_back(&q);
  std::sort(v.begin(),v.end(),[](const Obs*a,const Obs*b){return a->t<b->t;});
  dv et,dN; for(auto q:v) if(q->s){ double w=q->f*(q->t>q->cut?q->w:1); if(et.size()&&et.back()==q->t) dN.back()+=w; else {et.push_back(q->t);dN.push_back(w);} }
  int m=et.size(); dv a(m+1,0),Y(m);
  for(auto q:v){ int e=std::upper_bound(et.begin(),et.end(),q->t)-et.begin();
    if(q->cut<q->t){int c=std::upper_bound(et.begin(),et.end(),q->cut)-et.begin(); a[0]+=q->f;a[c]-=q->f;a[c]+=q->f*q->w;a[e]-=q->f*q->w;} else {a[0]+=q->f;a[e]-=q->f;} }
  double c=0; for(int j=0;j<m;j++){c+=a[j];Y[j]=c;}
  double S=1,gw=0,last=0; s=1; rm=0; med=NA_REAL; int mt=0; dv Sv(m);
  for(int j=0;j<m;j++){ double h=dN[j]/Y[j]; if(h>1-1e-12) h=1; if(et[j]<=tau){ rm+=S*(et[j]-last); last=et[j]; mt=j+1; if(h<1) gw+=dN[j]/(Y[j]*(Y[j]-dN[j])); }
    double Sn=S*(1-h); Sv[j]=Sn;
    if(R_IsNA(med)){ if(std::fabs(Sn-.5)<1e-9){ med=(j+1<m)?(et[j]+et[j+1])/2:et[j]; } else if(Sn<.5) med=et[j]; }
    S=Sn; if(et[j]<=tau) s=S; }
  rm += s*(tau-last);
  // influence functions for S(tau) and RMST(tau)
  dv Q(mt+1,0),H(mt+1,0),QR(mt+1,0),HR_(mt+1,0),A(mt+1,0);   // A[j] = area from et[j] to tau
  for(int j=mt-1;j>=0;j--){ double nx = j+1<mt?et[j+1]:tau; A[j]=A[j+1]+Sv[j]*(nx-et[j]); }
  for(int j=0;j<mt;j++){ double h=dN[j]/Y[j], g=(h<1-1e-12)?1/(Y[j]*(1-h)):0; Q[j+1]=g; H[j+1]=H[j]+g*h; QR[j+1]=g*A[j]; HR_[j+1]=HR_[j]+g*h*A[j]; }
  double V=0,VR=0; for(auto q:v){ int e=std::upper_bound(et.begin(),et.begin()+mt,q->t)-et.begin(); int c2=q->cut<q->t?std::upper_bound(et.begin(),et.begin()+mt,q->cut)-et.begin():e;
    double x=-(H[c2]+q->w*(H[e]-H[c2])), y=-(HR_[c2]+q->w*(HR_[e]-HR_[c2])); if(q->s && q->t<=tau){ double w=q->t>q->cut?q->w:1; x+=w*Q[e]; y+=w*QR[e]; }
    V+=q->f*x*x; VR+=q->f*y*y; }
  sse = robust ? s*std::sqrt(V) : s*std::sqrt(gw); rse=std::sqrt(VR); }

static Est fit(const std::vector<Obs>&d,bool robust,double tau){ Est e; double r1,r1s,r0,r0s,x,y,z; cox(d,robust,e.b,e.se);
  km(d,1,tau,robust,e.s12,e.s12se,e.med,r1,r1s); km(d,0,tau,false,x,y,z,r0,r0s); e.rm=r1-r0; e.rmse=std::sqrt(r1s*r1s+r0s*r0s); return e; }

// mode: 0 complete, 1 conventional, 2 pooled weights, 3 stratified weights; fr = optional bootstrap frequencies
static bool build(const std::vector<Sub>&d,int mode,const iv*fr,std::vector<Obs>&o,double*ess,double*mw){
  double nr[2]={0,0},nl[2]={0,0}; int n=d.size();
  for(int i=0;i<n;i++) if(d[i].A&&d[i].disc){ double f=fr?(*fr)[i]:1; (d[i].lost?nl:nr)[d[i].X]+=f; }
  double w[2]={1,1}; double L=nl[0]+nl[1], R=nr[0]+nr[1];
  if(mode>=2 && L>0){ if(mode==2){ if(R==0) return false; w[0]=w[1]=(R+L)/R; } else for(int x=0;x<2;x++){ if(nl[x]>0&&nr[x]==0) return false; if(nr[x]>0) w[x]=(nr[x]+nl[x])/nr[x]; }
    if(ess){ double s=0,s2=0; for(int x=0;x<2;x++){s+=nr[x]*w[x];s2+=nr[x]*w[x]*w[x];} *ess=s2>0?s*s/s2:NA_REAL; *mw=0; for(int x=0;x<2;x++) if(nr[x]>0) *mw=std::max(*mw,w[x]); } }
  o.clear(); for(int i=0;i<n;i++){ double f=fr?(*fr)[i]:1; if(f==0) continue; const Sub&q=d[i]; Obs b; b.A=q.A;b.f=f; b.cut=INF;b.w=1;
    if(mode==0){b.t=q.tf;b.s=q.sf;} else {b.t=q.t;b.s=q.s; if(mode>=2&&q.A&&q.disc&&!q.lost){b.cut=q.D;b.w=w[q.X];}} o.push_back(b);} return true; }

static std::vector<Sub> trial(Rng&r,const Par&p){ std::vector<Sub> d; d.reserve(p.nT+p.nC); for(int i=0;i<p.nT;i++) d.push_back(gen(r,p,1,true)); for(int i=0;i<p.nC;i++) d.push_back(gen(r,p,0,p.loseC)); return d; }
static uint64_t mix(double seed,int r){ uint64_t z=(uint64_t)seed*0x9E3779B97F4A7C15ULL+(uint64_t)(r+1)*0xBF58476D1CE4E5B9ULL; z^=z>>31; z*=0x94D049BB133111EBULL; z^=z>>29; return z; }
static void put(NumericMatrix&M,int r,int c,const Est&e){ M(r,c)=e.b;M(r,c+1)=e.se;M(r,c+2)=e.s12;M(r,c+3)=e.s12se;M(r,c+4)=e.med;M(r,c+5)=e.rm;M(r,c+6)=e.rmse; }

// [[Rcpp::export]]
NumericMatrix sim_trials(List par,int reps,double seed,double tau=12,int boot=0){
  Par p=rd(par); NumericMatrix M(reps,48); std::fill(M.begin(),M.end(),NA_REAL); std::vector<Obs> o;
  for(int r=0;r<reps;r++){ Rng g(mix(seed,r)); std::vector<Sub> d=trial(g,p);
    double ess[4]={NA_REAL,NA_REAL,NA_REAL,NA_REAL},mw[4]={NA_REAL,NA_REAL,NA_REAL,NA_REAL};
    for(int m=0;m<4;m++) if(build(d,m,0,o,&ess[m],&mw[m])) put(M,r,7*m,fit(o,m>=2,tau));
    int nd=0,nl=0,al=0,de=0; for(int i=0;i<p.nT;i++){nd+=d[i].disc;nl+=d[i].lost; if(d[i].t>=tau&&!(d[i].t==tau&&d[i].s)) al++; else if(d[i].s) de++;}
    M(r,28)=nd;M(r,29)=nl;M(r,30)=ess[2];M(r,31)=ess[3];M(r,32)=mw[2];M(r,33)=mw[3];M(r,34)=al;M(r,35)=p.nT-al-de;
    if(p.nH>0){ std::vector<Obs> h; for(int i=0;i<p.nH;i++){Sub q=gen(g,p,0,false); Obs b;b.t=q.tf;b.s=q.sf;b.A=0;b.f=1;b.cut=INF;b.w=1;h.push_back(b);} double s,ss,me,rm,rs; km(h,0,tau,false,s,ss,me,rm,rs); M(r,36)=s;M(r,37)=ss; }
    if(boot>0) for(int m=2;m<4;m++){ if(R_IsNA(M(r,7*m))) continue; int N=d.size(); dv bb,bs; int fail=0; iv f(N);
      for(int k=0;k<boot;k++){ std::fill(f.begin(),f.end(),0); for(int i=0;i<p.nT;i++) f[(int)(g.u()*p.nT)]++; for(int i=0;i<p.nC;i++) f[p.nT+(int)(g.u()*p.nC)]++;
        if(!build(d,m,&f,o,0,0)){fail++;continue;} double b,s; cox(o,false,b,s); double s12,x,me,rm,rs; km(o,1,tau,false,s12,x,me,rm,rs); if(std::isfinite(b)){bb.push_back(b);bs.push_back(s12);} else fail++; }
      auto sd=[](dv&v){double a=0,q=0;for(double x:v)a+=x;a/=v.size();for(double x:v)q+=(x-a)*(x-a);return std::sqrt(q/(v.size()-1));};
      int c=38+5*(m-2); M(r,c+4)=(double)fail/boot; if(bb.size()>20){ M(r,c)=sd(bb); M(r,c+1)=sd(bs); std::sort(bb.begin(),bb.end()); int K=bb.size(); M(r,c+2)=bb[(int)(.025*(K-1))]; M(r,c+3)=bb[(int)std::ceil(.975*(K-1))]; } } }
  return M; }

// One simulated trial as a data frame (for validation and the worked example)
// [[Rcpp::export]]
DataFrame one_trial(List par,double seed,int r){ Par p=rd(par); Rng g(mix(seed,r)); std::vector<Sub> d=trial(g,p); int n=d.size(); IntegerVector A(n),X(n),di(n),lo(n),s(n),sf(n); NumericVector t(n),tf(n),D(n),C(n);
  for(int i=0;i<n;i++){A[i]=d[i].A;X[i]=d[i].X;di[i]=d[i].disc;lo[i]=d[i].lost;s[i]=d[i].s;sf[i]=d[i].sf;t[i]=d[i].t;tf[i]=d[i].tf;C[i]=d[i].C;D[i]=d[i].disc?d[i].D:NA_REAL;}
  return DataFrame::create(_["A"]=A,_["X"]=X,_["disc"]=di,_["lost"]=lo,_["D"]=D,_["C"]=C,_["time"]=t,_["status"]=s,_["time_full"]=tf,_["status_full"]=sf); }

// Weibull regression log T = b0 + b1 X + sigma W: Newton-Raphson; returns estimate and Cholesky factor of the covariance
static bool wei(const std::vector<Sub>&d,double th[3],double R[3][3]){
  double sm=0;int ev=0; int n=0; for(auto&q:d) if(q.A){n++; sm+=q.t; ev+=q.s;} if(ev<3) return false; th[0]=std::log(sm/ev);th[1]=0;th[2]=0; double H[3][3];
  auto ll=[&](double*t,double*g,double(*h)[3]){ double l=0,sg=std::exp(t[2]); if(g)for(int i=0;i<3;i++){g[i]=0;for(int j=0;j<3;j++)h[i][j]=0;}
    for(auto&q:d) if(q.A){ double z=(std::log(q.t)-t[0]-t[1]*q.X)/sg,e=std::exp(z); l+=q.s*(z-t[2])-e; if(g){ double x[3]={-1/sg,-(double)q.X/sg,-z}; double a=q.s-e; for(int i=0;i<3;i++)g[i]+=a*x[i]; g[2]-=q.s;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)h[i][j]+=e*x[i]*x[j]; h[0][2]-=a/sg;h[2][0]-=a/sg;h[1][2]-=a*q.X/sg;h[2][1]-=a*q.X/sg;h[2][2]-=a*z; } } return l; };
  auto inv=[](double a[3][3],double b[3][3]){ double c00=a[1][1]*a[2][2]-a[1][2]*a[2][1],c01=a[1][2]*a[2][0]-a[1][0]*a[2][2],c02=a[1][0]*a[2][1]-a[1][1]*a[2][0],D=a[0][0]*c00+a[0][1]*c01+a[0][2]*c02; if(!(std::fabs(D)>1e-14))return false;
    b[0][0]=c00/D;b[0][1]=(a[0][2]*a[2][1]-a[0][1]*a[2][2])/D;b[0][2]=(a[0][1]*a[1][2]-a[0][2]*a[1][1])/D;b[1][0]=c01/D;b[1][1]=(a[0][0]*a[2][2]-a[0][2]*a[2][0])/D;b[1][2]=(a[0][2]*a[1][0]-a[0][0]*a[1][2])/D;b[2][0]=c02/D;b[2][1]=(a[0][1]*a[2][0]-a[0][0]*a[2][1])/D;b[2][2]=(a[0][0]*a[1][1]-a[0][1]*a[1][0])/D;return true;};
  double g[3],B[3][3]; bool ok=false; for(int it=0;it<60;it++){ double l=ll(th,g,H); if(!inv(H,B)) return false; double st[3],mx=0; for(int i=0;i<3;i++){st[i]=0;for(int j=0;j<3;j++)st[i]+=B[i][j]*g[j];mx=std::max(mx,std::fabs(st[i]));}
    double f=1,t2[3]; for(int k=0;k<25;k++){for(int i=0;i<3;i++)t2[i]=th[i]+f*st[i]; if(ll(t2,0,0)>=l-1e-12)break; f/=2;} for(int i=0;i<3;i++)th[i]=t2[i]; if(mx<1e-8){ok=true;break;} }
  if(!ok) return false; ll(th,g,H); if(!inv(H,B)) return false;
  for(int i=0;i<3;i++)for(int j=0;j<=i;j++){double s=B[i][j];for(int k=0;k<j;k++)s-=R[i][k]*R[j][k]; if(i==j){if(s<=0)return false;R[i][i]=std::sqrt(s);}else R[i][j]=s/R[j][j];} return true; }

// Delta-adjusted imputation for participants lost at discontinuation, grid of multipliers, shared draws
static bool impute(const std::vector<Sub>&d,const dv&grid,int K,Rng&g,double tau,NumericMatrix&out,int row,std::vector<Obs>&o){
  double th[3],R[3][3]={{0}}; if(!wei(d,th,R)) return false; int G=grid.size(),n=d.size(); std::vector<dv> B(G),S(G),M(G); dv W(G,0);
  dv z(3); for(int k=0;k<K;k++){ for(int i=0;i<3;i++)z[i]=g.z(); double t[3]; for(int i=0;i<3;i++){t[i]=th[i];for(int j=0;j<=i;j++)t[i]+=R[i][j]*z[j];} double kk=std::exp(-t[2]); dv ex(n); for(int i=0;i<n;i++) if(d[i].lost) ex[i]=g.e();
    for(int q=0;q<G;q++){ o.clear(); for(int i=0;i<n;i++){ Obs b;b.A=d[i].A;b.f=1;b.cut=INF;b.w=1;b.t=d[i].t;b.s=d[i].s; if(d[i].lost){ double sc=std::exp(t[0]+t[1]*d[i].X); double T=sc*std::pow(std::pow(d[i].D/sc,kk)+ex[i]/grid[q],1/kk); b.t=std::min(T,d[i].C); b.s=T<=d[i].C; } o.push_back(b);} 
      double b,s,s12,x,me,rm,rs; cox(o,false,b,s); km(o,1,tau,false,s12,x,me,rm,rs); if(!std::isfinite(b)) return false; B[q].push_back(b);W[q]+=s*s/K;S[q].push_back(s12);if(!R_IsNA(me))M[q].push_back(me); } }
  auto mean=[](dv&v){double a=0;for(double x:v)a+=x;return a/v.size();};
  for(int q=0;q<G;q++){ double m=mean(B[q]),v=0;for(double x:B[q])v+=(x-m)*(x-m);v/=(K-1); out(row,4*q)=m;out(row,4*q+1)=std::sqrt(W[q]+(1+1.0/K)*v);out(row,4*q+2)=mean(S[q]);out(row,4*q+3)=M[q].size()?mean(M[q]):NA_REAL; } return true; }

// [[Rcpp::export]]
NumericMatrix sim_impute(List par,int reps,double seed,NumericVector grid,int K=30,double tau=12){ Par p=rd(par); dv gr(grid.begin(),grid.end()); int G=gr.size(); NumericMatrix M(reps,4*G); std::fill(M.begin(),M.end(),NA_REAL); std::vector<Obs> o;
  for(int r=0;r<reps;r++){ Rng g(mix(seed,r)); std::vector<Sub> d=trial(g,p); Rng h(mix(seed+7777,r)); impute(d,gr,K,h,tau,M,r,o);} return M; }

// Large-sample limits: complete and conventional survival summaries in one cohort (n draws)
// [[Rcpp::export]]
NumericVector limits(List par,int arm,double n,double seed,double tau=12){ Par p=rd(par); Rng g(mix(seed,0)); int N=(int)n; std::vector<Obs> a,b; a.reserve(N);b.reserve(N); double nd=0,nl=0,ne=0;
  Par q=p; for(int i=0;i<N;i++){ Sub d=gen(g,q,arm,true); Obs o;o.A=1;o.f=1;o.cut=INF;o.w=1; o.t=d.T;o.s=1; a.push_back(o); o.t=(d.D+p.lag<d.T&&d.lost)?d.D+p.lag:d.T;o.s=!(d.D+p.lag<d.T&&d.lost); b.push_back(o); nd+=d.disc;nl+=d.lost; ne+=d.lost&&d.D+p.lag<tau; }
  double s,ss,m,r,rs,s2,m2,r2; km(a,1,tau,false,s,ss,m,r,rs); km(b,1,tau,false,s2,ss,m2,r2,rs);
  return NumericVector::create(_["s12"]=s,_["med"]=m,_["rmst"]=r,_["s12_c"]=s2,_["med_c"]=m2,_["rmst_c"]=r2,_["disc"]=nd/N,_["lost"]=nl/N); }

// Calibration helpers: median of T and cumulative incidence of discontinuation by 12 months (arm 0)
// [[Rcpp::export]]
NumericVector med_cif(List par,double n,double seed,int arm=0){ Par p=rd(par); Rng g(mix(seed,1)); int N=(int)n; dv T(N); double c=0; for(int i=0;i<N;i++){ Sub d=gen(g,p,arm,false); T[i]=d.T; c+=d.D<std::min(d.T,12.0);} std::nth_element(T.begin(),T.begin()+N/2,T.end()); return NumericVector::create(T[N/2],c/N); }
// [[Rcpp::export]]
double mean_loss(List par,double n,double seed,double a0){ Par p=rd(par); p.a0=a0; Rng g(mix(seed,2)); int N=(int)n; double a=0,b=0; for(int i=0;i<N;i++){Sub d=gen(g,p,1,true); a+=d.disc;b+=d.lost;} return b/a; }
