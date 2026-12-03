/* PyMININEC-derived, free-space multiwire research engine.
 * Source: Ralf Schlatterbeck, PyMININEC MIT, revision
 * 3b0b3b836f0c785c30a6d78bf30028b8eff88c5b. No MMANA code.
 */
#include "special.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {
constexpr int kMaxSegments=512, kMaxPulses=2048;
constexpr double kC=299.8, kMu0=1.25663706127e-6;
struct V3 { double x,y,z; };
V3 vadd(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
V3 vsub(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
V3 vmul(V3 a,double b){return {a.x*b,a.y*b,a.z*b};}
V3 image_z(V3 a,int k){a.z*=k;return a;}
double dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
double norm(V3 a){return std::sqrt(dot(a,a));}
V3 unit(V3 a){return vmul(a,1.0/norm(a));}
struct Wire {int tag,nseg;V3 p1,p2;double radius,length,dl;std::vector<int> seg,pulse;};
struct Segment {int wire;V3 p1,p2,dir;double len,radius,i6;};
struct Pulse {V3 point,end[2];int seg[2],wire[2],sign[2],main_wire,index;};
struct Model {double f,wave,k,m,srm,w2;std::vector<Wire>wires;std::vector<Segment>segs;std::vector<Pulse>pulses;std::vector<std::vector<bool>>connected;};
Segment make_segment(int w,V3 a,V3 b,double r){Segment s{};s.wire=w;s.p1=a;s.p2=b;s.len=norm(vsub(b,a));s.dir=vmul(vsub(b,a),1.0/s.len);s.radius=r;s.i6=(1.0+std::log(16.0*r/s.len))/(kPi*r);return s;}
int add_pulse(Model&m,V3 point,V3 e0,V3 e1,int s0,int s1,int sign0=1,int sign1=1){
 Pulse p{};p.point=point;p.end[0]=e0;p.end[1]=e1;p.seg[0]=s0;p.seg[1]=s1;p.wire[0]=m.segs[s0].wire;p.wire[1]=m.segs[s1].wire;p.sign[0]=sign0;p.sign[1]=sign1;p.main_wire=std::max(p.wire[0],p.wire[1]);p.index=static_cast<int>(m.pulses.size());m.pulses.push_back(p);return p.index;
}
bool build(Model&m){
 if(m.wires.empty())return false;
 double minseg=1e99;
 for(int wi=0;wi<(int)m.wires.size();++wi){Wire&w=m.wires[wi];if(w.nseg<1||w.nseg>kMaxSegments||!(w.radius>0))return false;V3 d=vsub(w.p2,w.p1);w.length=norm(d);if(!(w.length>0))return false;w.dl=w.length/w.nseg;minseg=std::min(minseg,w.dl);V3 u=vmul(d,1.0/w.length),s0=w.p1;for(int q=0;q<w.nseg;++q){V3 s1=vadd(w.p1,vmul(u,(q+1)*w.dl));w.seg.push_back((int)m.segs.size());Segment seg=make_segment(wi,s0,s1,w.radius);seg.len=w.dl;seg.dir=u;seg.i6=(1.0+std::log(16.0*w.radius/w.dl))/(kPi*w.radius);m.segs.push_back(seg);s0=s1;}}
 // Endpoint matching follows PyMININEC's 1e-3*minimum-segment criterion.
 // Its end dictionary keeps the first wire at a node as the connection
 // reference; every later branch gets one overlap pulse to that reference.
 const int nw=(int)m.wires.size();m.connected.assign(nw,std::vector<bool>(nw,false));
 std::vector<int> node(2*nw);for(int e=0;e<2*nw;++e)node[e]=e;
 for(int a=0;a<2*nw;++a){
  const Wire&wa=m.wires[a/2];const V3 pa=(a%2)?wa.p2:wa.p1;
  for(int b=0;b<a;++b){
   if(a/2==b/2)continue;
   const Wire&wb=m.wires[b/2];const V3 pb=(b%2)?wb.p2:wb.p1;
   if(norm(vsub(pa,pb))>minseg*1e-3)continue;
   const int root=node[b];
   // A conductor contributes at most one end to a junction. This retains
   // the former rejection of a wire folded back onto the same connection.
   for(int c=0;c<a;++c)if(node[c]==root&&c/2==a/2)return false;
   node[a]=root;break;
  }
 }
 for(int a=0;a<2*nw;++a)for(int b=0;b<a;++b)
  if(a/2!=b/2&&node[a]==node[b])m.connected[a/2][b/2]=m.connected[b/2][a/2]=true;
 // PyMININEC orders each wire's start connection, internal pulses, then
 // end connection. Connections are emitted once by the later wire.
 for(int wi=0;wi<nw;++wi){Wire&w=m.wires[wi];
  auto emit_connection=[&](int ep){const int e=2*wi+ep,root=node[e];if(root==e)return;const int ow=root/2,oe=root%2,s=(oe==ep)?-1:1;Wire&o=m.wires[ow];int si,so;V3 point=ep?w.p2:w.p1;
   if(ep==0){so=o.seg[s<0?0:o.nseg-1];si=w.seg[0];V3 end0=vsub(point,vmul(m.segs[so].dir,m.segs[so].len*s));V3 end1=m.segs[si].p2;int p=add_pulse(m,point,end0,end1,so,si,s,1);w.pulse.push_back(p);o.pulse.push_back(p);}
   else{si=w.seg[w.nseg-1];so=o.seg[s<0?o.nseg-1:0];V3 end0=m.segs[si].p1;V3 end1=vadd(point,vmul(m.segs[so].dir,m.segs[so].len*s));int p=add_pulse(m,point,end0,end1,si,so,1,s);w.pulse.push_back(p);o.pulse.push_back(p);}
  };
  emit_connection(0);
  for(int q=0;q<w.nseg-1;++q){int a=w.seg[q],b=w.seg[q+1];V3 p=m.segs[a].p2;int id=add_pulse(m,p,m.segs[a].p1,m.segs[b].p2,a,b);w.pulse.push_back(id);}
  emit_connection(1);
 }
 if(m.pulses.empty()||(int)m.pulses.size()>kMaxPulses)return false;
 for(auto&w:m.wires)std::sort(w.pulse.begin(),w.pulse.end());
 return true;
}
int side_seg(const Pulse&p,double ds){return p.seg[ds>0?1:0];}
V3 side_endpoint(const Pulse&p,double ds){return p.end[ds>0?1:0];}
V3 endseg(const Pulse&p,double ds){return vadd(p.point,vmul(vsub(side_endpoint(p,ds),p.point),std::abs(ds)));}
bool exact_pair(const Model&m,const Pulse&a,const Pulse&b){
 // PyMININEC Geo.is_connected() treats two wires as related when they are
 // identical, directly joined, or share a neighboring connected wire.
 // A pulse spans one or two wires, so compare the complete pulse geometry
 // rather than only its numerically greatest wire index.
 for(int ia=0;ia<2;++ia)for(int ib=0;ib<2;++ib){
  const int wa=a.wire[ia],wb=b.wire[ib];
  if(wa==wb||m.connected[wa][wb])return true;
  for(int k=0;k<(int)m.wires.size();++k)
   if(m.connected[wa][k]&&m.connected[wb][k])return true;
 }
 return false;
}
Cx kernel(const Model&m,V3 v,double radius,bool exact){const double d2=dot(v,v);const bool thick=radius>m.srm;const double d=std::sqrt(d2+(thick?radius*radius:0));Cx z{std::cos(m.k*d)/d,-std::sin(m.k*d)/d};if(exact&&thick){const double b=d2/(d2+4*radius*radius),em=1-b;const double corr=(ellipk_parameter(em)*std::sqrt(em)+0.5*std::log(d2/(64*radius*radius)))/(kPi*radius)-1.0/d;z.re+=corr;}return z;}
Cx scale_c(Cx a,double s);
Cx psi(const Model&m,V3 v0,V3 v1,double scale,int src,double ds,bool exact,bool scalar){const Pulse&p=m.pulses[src];const Segment&s=m.segs[side_seg(p,ds)];const double r=s.radius,sl=s.len;double d0=norm(v0),d1=norm(v1),t=(d0+d1)/sl;exact=exact&&(t<=1.1);const double fvs=scalar?2.0:1.0;if(exact&&r<=m.srm)return {fvs*std::log(sl/r),-0.5*fvs*m.k*sl};const double f2=exact?2.0*std::abs(scale):1.0,upper=1.0/f2;int n=8;if(!exact&&t>10)n=2;else if(!exact&&t>6)n=4;GaussRule q=gauss_legendre(n);Cx sum{0,0};for(int i=0;i<n;++i){double u=(q.x[i]+1)*0.5*upper;V3 x=vadd(v0,vmul(vsub(v1,v0),u));sum=add(sum,scale_c(kernel(m,x,r,exact),q.w[i]*0.5));}double i6=exact&&r>m.srm?s.i6:0.0;return scale_c(add(sum,{i6,0}),std::abs(scale)*sl);}
Cx scale_c(Cx a,double s){return {a.re*s,a.im*s};}
Cx vecpot(const Model&m,int oi,int sj,double ds,int image=1){const Pulse&o=m.pulses[oi],&s=m.pulses[sj];const Segment&sg=m.segs[side_seg(s,ds)];if(image==1&&oi==sj&&sg.radius<m.srm)return {std::log(sg.len/sg.radius),-m.k*sg.len/2};const V3 mid=endseg(s,ds);V3 e0=ds>0?s.point:mid,e1=ds>0?mid:s.point;e0=image_z(e0,image);e1=image_z(e1,image);return psi(m,vsub(e0,o.point),vsub(e1,o.point),ds,sj,ds,exact_pair(m,o,s),false);}
Cx scalarpot(const Model&m,int oi,int sj,double ds1,double ds2,int image=1){const Pulse&o=m.pulses[oi],&s=m.pulses[sj];const Segment&ss=m.segs[side_seg(s,ds2)];const bool analytic=image==1&&(oi+ds1==sj+ds2/2.0)&&(o.main_wire==s.main_wire)&&(ss.radius<m.srm);if(analytic)return {2*std::log(ss.len/ss.radius),-m.k*ss.len};V3 obs=endseg(o,ds1);V3 a=ds2>0?s.point:side_endpoint(s,ds2),b=ds2>0?side_endpoint(s,ds2):s.point;a=image_z(a,image);b=image_z(b,image);return psi(m,vsub(a,obs),vsub(b,obs),ds2,sj,ds2,exact_pair(m,o,s),true);}
bool same_symmetric(const Model&m,const Pulse&p){const Segment&a=m.segs[p.seg[0]],&b=m.segs[p.seg[1]];return p.wire[0]==p.wire[1]&&std::abs(a.len-b.len)<1e-12*std::max(a.len,b.len)&&norm(vsub(a.dir,b.dir))<1e-12;}
Cx matrix_entry(const Model&m,int i,int j,int image=1){
 const Pulse&o=m.pulses[i],&s=m.pulses[j];
 const bool straight_same=image==1&&same_symmetric(m,o)&&same_symmetric(m,s)&&o.main_wire==s.main_wire;
 const Cx vp=vecpot(m,i,j,.5,image);Cx up=scale_c(vp,s.sign[1]);
 Cx um=scale_c(vecpot(m,i,j,-.5,image),s.sign[0]);
 V3 zzz=vadd(vmul(m.segs[o.seg[0]].dir,m.segs[o.seg[0]].len*o.sign[0]),vmul(m.segs[o.seg[1]].dir,m.segs[o.seg[1]].len*o.sign[1]));
 V3 d1=image_z(m.segs[s.seg[1]].dir,image),d0=image_z(m.segs[s.seg[0]].dir,image);
 V3 vr=vadd(vmul(d1,up.re),vmul(d0,um.re));V3 vi=vadd(vmul(d1,up.im),vmul(d0,um.im));
 Cx d{m.w2*dot(vr,zzz),m.w2*dot(vi,zzz)},st{0,0};
 if(straight_same){if(i==j){Cx sp=scalarpot(m,i,j,-.5,1,image);st=scale_c(sub(scale_c(sp,2),scale_c(vp,4)),1.0/m.segs[s.seg[1]].len);}else{Cx sp1=scalarpot(m,i,j,-.5,1,image),u34=scalarpot(m,i,j,.5,-1,image),vpminus=vecpot(m,i,j,-.5,image),u56=add(vp,vpminus);st=add(scale_c(sub(sp1,u56),1.0/m.segs[s.seg[1]].len),scale_c(sub(u34,u56),1.0/m.segs[s.seg[0]].len));}}
 else{Cx u56=scalarpot(m,i,j,.5,1,image),sp1=scalarpot(m,i,j,-.5,1,image);st=scale_c(sub(sp1,u56),1.0/m.segs[s.seg[1]].len);Cx u34=scalarpot(m,i,j,.5,-1,image),sp2=scalarpot(m,i,j,-.5,-1,image);st=add(st,scale_c(sub(u34,sp2),1.0/m.segs[s.seg[0]].len));}
 return scale_c(add(d,st),image);
}
void apply_py_matrix_symmetry(const Model&m,std::vector<Cx>&z){
 const int n=(int)m.pulses.size();
 auto eligible=[&](const Pulse&p){const Segment&a=m.segs[p.seg[0]],&b=m.segs[p.seg[1]];return p.wire[0]==p.wire[1]&&a.len==b.len&&a.dir.x==b.dir.x&&a.dir.y==b.dir.y&&a.dir.z==b.dir.z;};
 // PyMININEC reuses the first equivalent upper-diagonal entry for pulses
 // on the same geometry, then mirrors eligible entries into the lower half.
 for(int d=0;d<n;++d)for(int i=0;i+d<n;++i){
  const Pulse&a=m.pulses[i];if(!eligible(a))continue;bool earlier=false;
  for(int p=0;p<i&&p+d<n;++p){const Pulse&b=m.pulses[p],&c=m.pulses[p+d];if(eligible(b)&&eligible(c)&&b.wire[0]==a.wire[0]&&c.wire[0]==a.wire[0]){earlier=true;break;}}
  if(earlier)continue;
  for(int q=i+1;q+d<n;++q){const Pulse&b=m.pulses[q],&c=m.pulses[q+d];if(eligible(b)&&eligible(c)&&b.wire[0]==a.wire[0]&&c.wire[0]==a.wire[0])z[q*n+q+d]=z[i*n+i+d];}
 }
 for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){const Pulse&a=m.pulses[i],&b=m.pulses[j];if(eligible(a)&&eligible(b)&&a.wire[0]==b.wire[0])z[j*n+i]=z[i*n+j];}
}
void debug_pair(const Model&m,int i,int j){Cx up=vecpot(m,i,j,.5),um=vecpot(m,i,j,-.5),sp1=scalarpot(m,i,j,-.5,1),sp2=scalarpot(m,i,j,.5,-1),z=matrix_entry(m,i,j);std::printf("%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",i,j,up.re,up.im,um.re,um.im,sp1.re,sp1.im,sp2.re,sp2.im,z.re,z.im);}
bool solve(std::vector<Cx>&a,std::vector<Cx>&b,int n){for(int k=0;k<n;++k){int p=k;double best=std::hypot(a[k*n+k].re,a[k*n+k].im);for(int i=k+1;i<n;++i){double x=std::hypot(a[i*n+k].re,a[i*n+k].im);if(x>best){best=x;p=i;}}if(!(best>0)||!std::isfinite(best))return false;if(p!=k){for(int j=k;j<n;++j)std::swap(a[k*n+j],a[p*n+j]);std::swap(b[k],b[p]);}for(int i=k+1;i<n;++i){Cx f=divc(a[i*n+k],a[k*n+k]);a[i*n+k]={0,0};for(int j=k+1;j<n;++j)a[i*n+j]=sub(a[i*n+j],mul(f,a[k*n+j]));b[i]=sub(b[i],mul(f,b[k]));}}for(int i=n-1;i>=0;--i){Cx x=b[i];for(int j=i+1;j<n;++j)x=sub(x,mul(a[i*n+j],b[j]));b[i]=divc(x,a[i*n+i]);}return true;}
bool parse_wire(const char*text,Wire&w){char buf[512];std::snprintf(buf,sizeof(buf),"%s",text);char*tok=std::strtok(buf,",");double v[9];for(int i=0;i<9;++i){if(!tok)return false;v[i]=std::strtod(tok,nullptr);tok=std::strtok(nullptr,",");}if(tok)return false;w.tag=(int)v[0];w.nseg=(int)v[1];w.p1={v[2],v[3],v[4]};w.p2={v[5],v[6],v[7]};w.radius=v[8];return true;}
bool write_csv(const char*path,const char*header,const std::vector<Cx>&v,int n,bool matrix){if(!path)return true;FILE*f=std::fopen(path,"w");if(!f)return false;std::fprintf(f,"%s\n",header);if(matrix){for(int i=0;i<n;++i)for(int j=0;j<n;++j)std::fprintf(f,"%d,%d,%.17g,%.17g\n",i,j,v[i*n+j].re,v[i*n+j].im);}else for(int i=0;i<n;++i)std::fprintf(f,"%d,%.17g,%.17g\n",i,v[i].re,v[i].im);return std::fclose(f)==0;}
Cx sqrt_complex(Cx z){const double r=std::hypot(z.re,z.im);return {std::sqrt(std::max(0.0,(r+z.re)*.5)),std::copysign(std::sqrt(std::max(0.0,(r-z.re)*.5)),z.im)};}
Cx skin_impedance(double f,double radius,double conductivity){const double omega=2*kPi*f*1e6;const Cx kval=sqrt_complex({0,-omega*kMu0*conductivity}),kr=scale_c(kval,radius);Cx b{0,1};if(std::hypot(kr.re,kr.im)<110)b=divc(bessel_j_integer(0,kr),bessel_j_integer(1,kr));return scale_c(mul(kval,b),1/(2*kPi*radius*conductivity));}
struct AngularGrid { double start, step; int count; };
bool write_pattern_grid(FILE*f,FILE*native,const Model&m,const std::vector<Cx>&current,int source,bool ground,bool real_ground,double eps,double sigma,AngularGrid tg,AngularGrid pg,double&eff,double&gainmax,double&maxTheta,double&maxPhi,bool frequencyColumn){
 eff=0;gainmax=-999;maxTheta=maxPhi=0;const double power=.5*current[source].re;if(!(power>0))return false;Cx zg{0,0};if(real_ground){const double t=2*kPi*m.f*8.85e-6;zg=divc({1,0},sqrt_complex({eps,-sigma/t}));}
 double integral=0;const double dtheta=tg.step*kPi/180,dphi=pg.step*kPi/180;
 for(int pi=0;pi<pg.count;++pi){const double phi=pg.start+pi*pg.step;const double ph=phi*kPi/180,cp=std::cos(ph),sp=std::sin(ph);for(int ti=0;ti<tg.count;++ti){const double theta=tg.start+ti*tg.step;const double th=theta*kPi/180,ct=std::cos(th),st=std::sin(th);const V3 rv{st*cp,st*sp,ct},et{ct*cp,ct*sp,-st};Cx g[3]{};const int images=ground?2:1;
  for(int im=0;im<images;++im){const int k=im?-1:1;Cx rvcoef{1,0},rhcoef{1,0};if(im&&real_ground){const Cx wt=sqrt_complex(sub({1,0},scale(mul(mul(zg,zg),{st*st,0}),1)));rvcoef=divc(sub({ct,0},mul(wt,zg)),add({ct,0},mul(wt,zg)));rhcoef=sub(divc(sub(wt,{ct*zg.re,ct*zg.im}),add(wt,{ct*zg.re,ct*zg.im})),rvcoef);}
   for(const Pulse&p:m.pulses){const V3 q=image_z(p.point,k);const double phase=m.k*dot(q,rv);const Cx phs{std::cos(phase),std::sin(phase)};for(int side=0;side<2;++side){const Segment&seg=m.segs[p.seg[side]];const double fac=p.sign[side]*m.k*seg.len*.5;const Cx b=scale_c(mul(current[p.index],phs),fac);const V3 d=seg.dir,kv=k<0?V3{-1,-1,1}:V3{1,1,1};if(im&&real_ground){const double proj=-sp*d.x+cp*d.y;const Cx bv=mul(b,rvcoef),bh=mul(b,rhcoef);g[0]=add(g[0],scale_c(bv,-d.x));g[1]=add(g[1],scale_c(bv,-d.y));g[2]=add(g[2],scale_c(bv,d.z));g[0]=add(g[0],scale_c(bh,sp*proj));g[1]=add(g[1],scale_c(bh,-cp*proj));}else{g[0]=add(g[0],scale_c(b,d.x*kv.x));g[1]=add(g[1],scale_c(b,d.y*kv.y));g[2]=add(g[2],scale_c(b,d.z*kv.z));}}}}
  Cx eT=scale_c({dot(V3{g[0].re,g[1].re,g[2].re},et),dot(V3{g[0].im,g[1].im,g[2].im},et)},29.979221);Cx eP=scale_c(add(scale_c(g[0],-sp),scale_c(g[1],cp)),29.979221);eT={eT.im,-eT.re};eP={eP.im,-eP.re};const double nt=eT.re*eT.re+eT.im*eT.im,np=eP.re*eP.re+eP.im*eP.im,factor=4*kPi/(2*376.730313412*power),linear=factor*(nt+np);auto db=[&](double x){return x>1e-30?10*std::log10(factor*x):-999.0;};if(linear>0){const double gain=10*std::log10(linear);if(gain>gainmax){gainmax=gain;maxTheta=theta;maxPhi=phi;}integral+=linear*st*((theta==0||theta==180)?.5:1.0);}if(f){if(frequencyColumn)std::fprintf(f,"%.12g,",m.f);std::fprintf(f,"%.12g,%.12g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",theta,phi,eT.re,eT.im,eP.re,eP.im,db(nt),db(np),db(nt+np));}if(native)std::fprintf(native,"%.12g %.12g %.17g %.17g %.17g\n",theta,phi,db(nt),db(np),db(nt+np));
 }}eff=integral*dtheta*dphi/(4*kPi);return (!f||!std::ferror(f))&&(!native||!std::ferror(native));
}
bool write_pattern(const char*path,const Model&m,const std::vector<Cx>&current,int source,bool ground,bool real_ground,double eps,double sigma,int step,double&eff,double&gainmax){
 eff=0;gainmax=-999;if(!path)return true;if(step<=0||180%step||360%step)return false;FILE*f=std::fopen(path,"w");if(!f)return false;std::fprintf(f,"theta_deg,phi_deg,e_theta_re,e_theta_im,e_phi_re,e_phi_im,gain_v_dbi,gain_h_dbi,gain_total_dbi\n");double th,ph;bool ok=write_pattern_grid(f,nullptr,m,current,source,ground,real_ground,eps,sigma,{0.,double(step),180/step+1},{0.,double(step),360/step},eff,gainmax,th,ph,false);return std::fclose(f)==0&&ok;
}bool write_pulses(const char*path,const Model&m){if(!path)return true;FILE*f=std::fopen(path,"w");if(!f)return false;std::fprintf(f,"pulse,x,y,z,e0x,e0y,e0z,e1x,e1y,e1z,w0,w1,sgn0,sgn1,seg0,seg1\n");for(const Pulse&p:m.pulses)std::fprintf(f,"%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d,%d,%d,%d\n",p.index,p.point.x,p.point.y,p.point.z,p.end[0].x,p.end[0].y,p.end[0].z,p.end[1].x,p.end[1].y,p.end[1].z,m.wires[p.wire[0]].tag,m.wires[p.wire[1]].tag,p.sign[0],p.sign[1],p.seg[0],p.seg[1]);return std::fclose(f)==0;}
}
int main(int argc,char**argv){double freq=14.2;int source=-1,debug_i=-1,debug_j=-1,default_segments=40,load_pulse=0;double default_radius=.001,load_r=0,load_x=0,skin_sigma=0;bool has_load=false;const char*mp=nullptr,*ip=nullptr,*pp=nullptr,*pat=nullptr;int pattern_step=5;double ground_eps=0,ground_sigma=0;bool json=false,ground=false,real_ground=false;Model m{};for(int i=1;i<argc;++i){if(!std::strcmp(argv[i],"--frequency")&&i+1<argc)freq=std::atof(argv[++i]);else if(!std::strcmp(argv[i],"--segments")&&i+1<argc)default_segments=std::atoi(argv[++i]);else if(!std::strcmp(argv[i],"--radius")&&i+1<argc)default_radius=std::atof(argv[++i]);else if(!std::strcmp(argv[i],"--load-r")&&i+1<argc){load_r=std::atof(argv[++i]);has_load=true;}else if(!std::strcmp(argv[i],"--load-x")&&i+1<argc){load_x=std::atof(argv[++i]);has_load=true;}else if(!std::strcmp(argv[i],"--load-pulse")&&i+1<argc)load_pulse=std::atoi(argv[++i]);else if(!std::strcmp(argv[i],"--skin-conductivity")&&i+1<argc)skin_sigma=std::atof(argv[++i]);else if(!std::strcmp(argv[i],"--source-pulse")&&i+1<argc)source=std::atoi(argv[++i])-1;else if(!std::strcmp(argv[i],"--debug-pair")&&i+2<argc){debug_i=std::atoi(argv[++i]);debug_j=std::atoi(argv[++i]);}else if(!std::strcmp(argv[i],"--wire")&&i+1<argc){Wire w{};if(!parse_wire(argv[++i],w)){std::fprintf(stderr,"invalid --wire record\n");return 2;}m.wires.push_back(w);}else if(!std::strcmp(argv[i],"--ground"))ground=true;else if(!std::strcmp(argv[i],"--medium")&&i+1<argc){if(std::sscanf(argv[++i],"%lf,%lf",&ground_eps,&ground_sigma)!=2){std::fprintf(stderr,"invalid --medium\\n");return 2;}ground=true;real_ground=true;}else if(!std::strcmp(argv[i],"--matrix-file")&&i+1<argc)mp=argv[++i];else if(!std::strcmp(argv[i],"--currents-file")&&i+1<argc)ip=argv[++i];else if(!std::strcmp(argv[i],"--pulse-file")&&i+1<argc)pp=argv[++i];else if(!std::strcmp(argv[i],"--pattern-file")&&i+1<argc)pat=argv[++i];else if(!std::strcmp(argv[i],"--pattern-step")&&i+1<argc)pattern_step=std::atoi(argv[++i]);else if(!std::strcmp(argv[i],"--json"))json=true;}
 if(m.wires.empty()){Wire w{};w.tag=1;w.nseg=default_segments;w.p1={-5,0,0};w.p2={5,0,0};w.radius=default_radius;m.wires.push_back(w);}if(!(freq>0)||!std::isfinite(freq)){std::fprintf(stderr,"frequency must be finite and positive\n");return 2;}m.f=freq;m.wave=kC/freq;m.k=2*kPi/m.wave;m.m=4.77783352*m.wave;m.srm=.0001*m.wave;m.w2=m.k*m.k/2;if(!build(m)){std::fprintf(stderr,"invalid or unsupported wire topology\n");return 2;}const int n=(int)m.pulses.size();if(source<0||source>=n)source=n/2;if(debug_i>=0&&debug_j>=0){debug_pair(m,debug_i,debug_j);return 0;}if(!write_pulses(pp,m)){std::fprintf(stderr,"cannot write pulses\n");return 3;}std::vector<Cx>Z(n*n),rhs(n);for(int i=0;i<n;++i)for(int j=0;j<n;++j)Z[i*n+j]=matrix_entry(m,i,j,1);apply_py_matrix_symmetry(m,Z);if(ground){std::vector<Cx>im(n*n);for(int i=0;i<n;++i)for(int j=0;j<n;++j)im[i*n+j]=matrix_entry(m,i,j,-1);for(int q=0;q<n*n;++q)Z[q]=add(Z[q],im[q]);}if(has_load){if(load_pulse<1||load_pulse>n){std::fprintf(stderr,"--load-pulse outside model\\n");return 2;}const Cx delta=mul({load_r,load_x},{0,-1.0/m.m});Z[(load_pulse-1)*n+load_pulse-1]=add(Z[(load_pulse-1)*n+load_pulse-1],delta);}if(skin_sigma<0||!std::isfinite(skin_sigma)){std::fprintf(stderr,"invalid skin conductivity\\n");return 2;}if(skin_sigma>0){for(const Pulse&p:m.pulses)for(int side=0;side<2;++side){const Segment&seg=m.segs[p.seg[side]];const Cx zload=scale_c(skin_impedance(freq,seg.radius,skin_sigma),seg.len*.5);const Cx delta=mul(zload,{0,-1.0/m.m});Z[p.index*n+p.index]=add(Z[p.index*n+p.index],delta);}}if(!write_csv(mp,"row,col,re,im",Z,n,true)){std::fprintf(stderr,"cannot write matrix\n");return 3;}rhs[source]={0,-1.0/m.m};if(!solve(Z,rhs,n)){std::fprintf(stderr,"singular impedance matrix\n");return 4;}if(!write_csv(ip,"pulse,re,im",rhs,n,false)){std::fprintf(stderr,"cannot write currents\n");return 3;}double efficiency=0,gain_max=-999;if(!write_pattern(pat,m,rhs,source,ground,real_ground,ground_eps,ground_sigma,pattern_step,efficiency,gain_max)){std::fprintf(stderr,"cannot write pattern\\n");return 3;}Cx zin=divc({1,0},rhs[source]);double skin_loss=0,point_loss=0;if(has_load){const Cx ii=rhs[load_pulse-1];point_loss=.5*(ii.re*ii.re+ii.im*ii.im)*load_r;}if(skin_sigma>0){for(const Pulse&p:m.pulses){const Cx ii=rhs[p.index];const double i2=ii.re*ii.re+ii.im*ii.im;for(int side=0;side<2;++side){const Segment&seg=m.segs[p.seg[side]];skin_loss+=.5*i2*scale_c(skin_impedance(freq,seg.radius,skin_sigma),seg.len*.5).re;}}}if(json)std::printf("{\"frequency_MHz\":%.12g,\"wires\":%zu,\"pulses\":%d,\"source_index_0based\":%d,\"R_ohm\":%.17g,\"X_ohm\":%.17g,\"I_real_A\":%.17g,\"I_imag_A\":%.17g,\"input_power_W\":%.17g,\"pattern_integral_gain_ratio\":%.17g,\"gain_max_dbi\":%.17g,\"directivity_max_dbi\":%.17g,\"skin_effect_loss_W\":%.17g,\"point_load_loss_W\":%.17g}\n",freq,m.wires.size(),n,source,zin.re,zin.im,rhs[source].re,rhs[source].im,.5*rhs[source].re,efficiency,gain_max,pat?gain_max-10*std::log10(efficiency):0.0,skin_loss,point_loss);else std::printf("R+jX %.17g%+.17gj\n",zin.re,zin.im);return 0;}
