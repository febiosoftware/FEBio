// Standalone check of FERigidDamping.h. Build from the repo root:
//   g++ -std=c++17 -O1 "-DISNAN(x)=std::isnan(x)" -include cmath -I. -o /tmp/rdc FEBioMech/checks/rigid_damping_check.cpp FECore/mat3d.cpp FECore/quatd.cpp FECore/eig3.cpp && /tmp/rdc
#include <FEBioMech/FERigidDamping.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
using namespace std;

struct Body {
  vec3d m_rt, m_rp, m_vt, m_vp, m_wt, m_wp; quatd m_qp, m_qt;
  const quatd& GetRotation() const { return m_qt; }
};
struct Mat12 { double a[12][12]; Mat12(){ for(auto&r:a)for(auto&x:r)x=0; }
  void add(int i,int j,const mat3d& m){ for(int r=0;r<3;++r)for(int c=0;c<3;++c)a[i+r][j+c]+=m[r][c]; } };

static double rnd(){ return 2.0*rand()/RAND_MAX-1.0; }
static vec3d rv(double s=1){ return vec3d(rnd()*s,rnd()*s,rnd()*s); }
static quatd rq(double ang){ vec3d a=rv(); a.unit(); return quatd(ang*fabs(rnd()),a); }
static double dot(const vec3d&a,const vec3d&b){return a.x*b.x+a.y*b.y+a.z*b.z;}

// residual of the damper (same formulas as FERigidDamper::LoadVector)
static void resid(Body&A,Body&B,const vec3d&qa0,const vec3d&qb0,double c,double al,double be,double ga,double dt,double R[12],vec3d*Fout=0,FERigidDamping::Eval*eo=0){
  auto s=FERigidDamping::Evaluate(A,B,qa0,qb0,al,be,ga,dt,false);
  vec3d F=s.rate*c; vec3d Ma=(s.za^F)+(s.g^F); vec3d Mb=-(s.zb^F);
  R[0]=F.x;R[1]=F.y;R[2]=F.z;R[3]=Ma.x;R[4]=Ma.y;R[5]=Ma.z;
  R[6]=-F.x;R[7]=-F.y;R[8]=-F.z;R[9]=Mb.x;R[10]=Mb.y;R[11]=Mb.z;
  if(Fout)*Fout=F; if(eo)*eo=s;
}
static vec3d cvec(const Body&b){ quatd q=b.m_qt*b.m_qp.Inverse(); q.MakeUnit(); return q.GetVector()*(2*tan(q.GetAngle()/2)); }

int main(){
  srand(7);
  double c=2.3, al=0.6, be=0.25, ga=0.5, dt=0.1, G=ga/be/dt;
  vec3d qa0=rv(), qb0=rv();
  // ---------- T1: tangent finite-difference check
  Body A,B;
  for(Body* b : {&A,&B}){ b->m_rp=rv(); b->m_rt=b->m_rp+rv(0.2); b->m_vp=rv(); b->m_vt=rv(); b->m_wp=rv(); b->m_wt=rv();
    b->m_qp=rq(0.5); b->m_qt=quatd(0.2*fabs(rnd())+0.05,rv())* b->m_qp; b->m_qt.MakeUnit(); }
  { vec3d t=rv(); t.unit(); }
  auto base=[&](Body&X){return X;};
  // analytic K
  auto s=FERigidDamping::Evaluate(A,B,qa0,qb0,al,be,ga,dt,true);
  vec3d F=s.rate*c;
  mat3d J[4]; for(int i=0;i<4;++i) J[i]=s.dR[i]*c;
  Mat12 K; FERigidDamping::AddStiffness(K,s,J,F);
  K.add(3,3, skew(F)*s.zathat*(-1.0));
  K.add(9,9, skew(F)*s.zbthat);
  for(auto&r:K.a)for(auto&x:r)x*=al;
  // FD
  Body A0=A,B0=B; vec3d cA0=cvec(A0), cB0=cvec(B0);
  double maxerr=0,maxK=0;
  for(int dof=0;dof<12;++dof){
    int body=dof/6, k=dof%6; bool rot=k>=3; int ax=k%3;
    double Rp[12],Rm[12];
    for(int sgn=-1;sgn<=1;sgn+=2){
      Body X=A0,Y=B0; Body& T = body==0?X:Y; double h=1e-6*sgn;
      vec3d e(ax==0,ax==1,ax==2);
      if(!rot){ T.m_rt=T.m_rt+e*h; T.m_vt=T.m_vt+e*(G*h); }
      else { T.m_qt=quatd(h,e)*T.m_qt; T.m_qt.MakeUnit(); vec3d dc=cvec(T)-(body==0?cA0:cB0); T.m_wt=(body==0?A0:B0).m_wt+dc*G; }
      resid(X,Y,qa0,qb0,c,al,be,ga,dt, sgn<0?Rm:Rp);
    }
    for(int r=0;r<12;++r){ double fd=-(Rp[r]-Rm[r])/(2e-6); double err=fabs(fd-K.a[r][dof]); maxerr=max(maxerr,err); maxK=max(maxK,fabs(fd)); }
  }
  printf("T1 tangent FD: max|K_fd-K|=%.3e (max|K|=%.3e)\n",maxerr,maxK);

  // ---------- T2: common rigid motion with changing spin
  {
    quatd Wp=rq(1.0), Wt=rq(1.5); vec3d Tp=rv(),Tt=rv(),Vp=rv(),Vt=rv(),wp=rv(3),wt=rv(3); // wt != wp
    vec3d r0a=rv(), r0b=rv(); quatd Q0a=rq(1), Q0b=rq(1);
    Body A,B; auto mk=[&](Body&X,vec3d r0,quatd Q0){
      vec3d rp=r0; Wp.RotateVector(rp); rp=rp+Tp; vec3d rt=r0; Wt.RotateVector(rt); rt=rt+Tt;
      X.m_rp=rp; X.m_rt=rt; X.m_qp=Wp*Q0; X.m_qt=Wt*Q0; X.m_wp=wp; X.m_wt=wt;
      X.m_vp=Vp+(wp^(rp-Tp)); X.m_vt=Vt+(wt^(rt-Tt)); };
    mk(A,r0a,Q0a); mk(B,r0b,Q0b);
    double R[12]; FERigidDamping::Eval e;
    double worst=0;
    for(double a: {1.0,0.6,0.0}){ resid(A,B,qa0,qb0,c,a,be,ga,dt,R,0,&e); double m=0; for(int i=0;i<12;++i)m=max(m,fabs(R[i])); worst=max(worst,m);}
    printf("T2 new law, common rigid motion, changing spin: max|residual|=%.3e (alpha=1,0.6,0)\n",worst);
    // old law for comparison: blend w and g separately
    double al2=0.6;
    vec3d zat=qa0; A.m_qt.RotateVector(zat); vec3d zap=qa0; A.m_qp.RotateVector(zap);
    vec3d zbt=qb0; B.m_qt.RotateVector(zbt); vec3d zbp=qb0; B.m_qp.RotateVector(zbp);
    vec3d va=(A.m_vt+(A.m_wt^zat))*al2+(A.m_vp+(A.m_wp^zap))*(1-al2);
    vec3d vb=(B.m_vt+(B.m_wt^zbt))*al2+(B.m_vp+(B.m_wp^zbp))*(1-al2);
    vec3d wa=A.m_wt*al2+A.m_wp*(1-al2);
    vec3d g=((B.m_rt+zbt)-(A.m_rt+zat))*al2+((B.m_rp+zbp)-(A.m_rp+zap))*(1-al2);
    vec3d old=(vb-va-(wa^g))*c;
    printf("T2 old law, same motion, alpha=0.6: |F|=%.3e\n",old.norm());
  }
  // ---------- T3: relative motion: net moment, net force, power
  {
    double worstM=0,worstF=0,maxP=-1e9,maxP6=-1e9;
    for(int trial=0;trial<200;++trial){
      Body A,B; for(Body* b:{&A,&B}){ b->m_rp=rv(); b->m_rt=b->m_rp+rv(0.3); b->m_vp=rv(); b->m_vt=rv(); b->m_wp=rv(2); b->m_wt=rv(2);
        b->m_qp=rq(1); b->m_qt=quatd(0.3*fabs(rnd()),rv())*b->m_qp; b->m_qt.MakeUnit(); }
      for(double a:{1.0,0.6}){
        double R[12]; vec3d F; FERigidDamping::Eval e; resid(A,B,qa0,qb0,c,a,be,ga,dt,R,&F,&e);
        vec3d fa(R[0],R[1],R[2]),ma(R[3],R[4],R[5]),fb(R[6],R[7],R[8]),mb(R[9],R[10],R[11]);
        vec3d ra=A.m_rt*a+A.m_rp*(1-a), rb=B.m_rt*a+B.m_rp*(1-a);
        vec3d Mnet=(ra^fa)+ma+(rb^fb)+mb; vec3d Fnet=fa+fb;
        worstM=max(worstM,Mnet.norm()); worstF=max(worstF,Fnet.norm());
        // power with blended velocities at the same state
        vec3d wa=A.m_wt*a+A.m_wp*(1-a), wb=B.m_wt*a+B.m_wp*(1-a), va=A.m_vt*a+A.m_vp*(1-a), vb=B.m_vt*a+B.m_vp*(1-a);
        double P=dot(fa,va)+dot(ma,wa)+dot(fb,vb)+dot(mb,wb);
        if(a==1.0) maxP=max(maxP,P); else maxP6=max(maxP6,P);
      }
    }
    printf("T3 net force max=%.3e, net moment about origin max=%.3e\n",worstF,worstM);
    printf("T3 power (alpha=1) max over 200 random cases = %.3e (should be <=0)\n",maxP);
    printf("T3 power (alpha=0.6, blended velocities) max = %.3e\n",maxP6);
  }
  // T3b: power equals -F.rate exactly at alpha=1
  {
    Body A,B; for(Body* b:{&A,&B}){ b->m_rp=rv(); b->m_rt=b->m_rp+rv(0.3); b->m_vp=rv(); b->m_vt=rv(); b->m_wp=rv(2); b->m_wt=rv(2);
      b->m_qp=rq(1); b->m_qt=quatd(0.3,rv())*b->m_qp; b->m_qt.MakeUnit(); }
    double R[12]; vec3d F; FERigidDamping::Eval e; resid(A,B,qa0,qb0,c,1.0,be,ga,dt,R,&F,&e);
    double P=dot(vec3d(R[0],R[1],R[2]),A.m_vt)+dot(vec3d(R[3],R[4],R[5]),A.m_wt)+dot(vec3d(R[6],R[7],R[8]),B.m_vt)+dot(vec3d(R[9],R[10],R[11]),B.m_wt);
    printf("T3b alpha=1: power=%.12f  -F.rate=%.12f\n",P,-dot(F,e.rate));
  }

  // ---------- T4: axis-projected damper (prismatic force_damping) tangent FD check
  {
    vec3d e0=rv(); e0.unit();
    Body A,B; for(Body* b:{&A,&B}){ b->m_rp=rv(); b->m_rt=b->m_rp+rv(0.2); b->m_vp=rv(); b->m_vt=rv(); b->m_wp=rv(); b->m_wt=rv();
      b->m_qp=rq(0.5); b->m_qt=quatd(0.3,rv())*b->m_qp; b->m_qt.MakeUnit(); }
    auto proj=[&](Body&X,double a){ vec3d et=e0; X.m_qt.RotateVector(et); vec3d ep=e0; X.m_qp.RotateVector(ep); vec3d ea=et*a+ep*(1-a); return ea; };
    auto res=[&](Body&X,Body&Y,double R[12]){
      auto s=FERigidDamping::Evaluate(X,Y,qa0,qb0,al,be,ga,dt,false); vec3d ea=proj(X,al);
      vec3d F=(s.rate-ea*dot(ea,s.rate))*c; vec3d Ma=(s.za^F)+(s.g^F); vec3d Mb=-(s.zb^F);
      R[0]=F.x;R[1]=F.y;R[2]=F.z;R[3]=Ma.x;R[4]=Ma.y;R[5]=Ma.z;R[6]=-F.x;R[7]=-F.y;R[8]=-F.z;R[9]=Mb.x;R[10]=Mb.y;R[11]=Mb.z; };
    auto s=FERigidDamping::Evaluate(A,B,qa0,qb0,al,be,ga,dt,true);
    vec3d ea=proj(A,al); mat3d P=mat3dd(1)-dyad(ea);
    vec3d F=P*s.rate*c; mat3d J[4]; for(int i=0;i<4;++i) J[i]=(P*s.dR[i])*c;
    vec3d eat=e0; A.m_qt.RotateVector(eat);
    J[1]+=(((ea&s.rate)+mat3dd(1)*(ea*s.rate))*skew(eat))*c;
    Mat12 K; FERigidDamping::AddStiffness(K,s,J,F);
    K.add(3,3, skew(F)*s.zathat*(-1.0)); K.add(9,9, skew(F)*s.zbthat);
    for(auto&r:K.a)for(auto&x:r)x*=al;
    Body A0=A,B0=B; vec3d cA0=cvec(A0), cB0=cvec(B0); double maxerr=0,maxK=0;
    for(int dof=0;dof<12;++dof){ int body=dof/6,k=dof%6; bool rot=k>=3; int ax=k%3; double Rp[12],Rm[12];
      for(int sg=-1;sg<=1;sg+=2){ Body X=A0,Y=B0; Body&T=body==0?X:Y; double h=1e-6*sg; vec3d e(ax==0,ax==1,ax==2);
        if(!rot){T.m_rt=T.m_rt+e*h;T.m_vt=T.m_vt+e*(G*h);} else {T.m_qt=quatd(h,e)*T.m_qt;T.m_qt.MakeUnit();vec3d dc=cvec(T)-(body==0?cA0:cB0);T.m_wt=(body==0?A0:B0).m_wt+dc*G;}
        res(X,Y,sg<0?Rm:Rp);}
      for(int r=0;r<12;++r){double fd=-(Rp[r]-Rm[r])/2e-6; maxerr=max(maxerr,fabs(fd-K.a[r][dof])); maxK=max(maxK,fabs(fd));} }
    printf("T4 projected (prismatic-style) tangent FD: max err=%.3e (max|K|=%.3e)\n",maxerr,maxK);
  }
}
