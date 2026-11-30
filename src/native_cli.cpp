#define main mininec_legacy_cli_main
#include "multiwire.cpp"
#undef main

#include <cerrno>
#include <chrono>
#include <cctype>
#include <filesystem>
#include <limits>
#include <string>

namespace {
struct Deck {
    std::vector<Wire> wires;
    std::vector<double> frequencies;
    int source = -1;
    bool ground = false, real_ground = false, pattern = false;
    double eps = 0, sigma = 0, ref = 50;
    double conductivity = 0; // zero denotes PEC when omitted
    double insulation_radius = 0, insulation_eps = 1;
    struct Load { int pulse; double r, x; };
    std::vector<Load> loads;
    AngularGrid theta{0,5,37}, phi{0,5,72};
    bool have_theta=false, have_phi=false;
    std::string out = ".";
};

bool parse_deck(const char *path, Deck &d, std::string &error) {
    FILE *f = std::fopen(path, "r");
    if (!f) { error = "cannot read input file"; return false; }
    int number = 0; bool have_freq = false, have_exc = false, have_conductivity = false;
    char text[2048];
    while (std::fgets(text, sizeof text, f)) {
        ++number; if (char *p = std::strchr(text, '#')) *p = 0;
        char *key=text; while(*key && std::isspace((unsigned char)*key)) ++key;
        if(!*key) continue;
        char *save=key; while(*save && !std::isspace((unsigned char)*save)) ++save;
        if(*save) *save++=0;
        while(*save && std::isspace((unsigned char)*save)) ++save;
        for (char *p=key; *p; ++p) *p=(char)std::toupper((unsigned char)*p);
        if (!std::strcmp(key,"FREQ")) {
            double x; char extra;
            if (std::sscanf(save,"%lf %c",&x,&extra)!=1 || !(x>0) || !std::isfinite(x) || have_freq) { error="invalid or duplicate FREQ at line "+std::to_string(number); goto fail; }
            d.frequencies.push_back(x); have_freq=true;
        } else if (!std::strcmp(key,"WIRE")) {
            Wire w{}; int n=0; double x1,y1,z1,x2,y2,z2,r; char extra;
            if (std::sscanf(save,"%d %d %lf %lf %lf %lf %lf %lf %lf %c",&w.tag,&n,&x1,&y1,&z1,&x2,&y2,&z2,&r,&extra)!=9 || w.tag<1 || n<2 || n>kMaxSegments || !(r>0) || !std::isfinite(r)) { error="invalid WIRE at line "+std::to_string(number); goto fail; }
            for (const auto &q:d.wires) if(q.tag==w.tag){error="duplicate WIRE tag at line "+std::to_string(number);goto fail;}
            w.nseg=n;w.p1={x1,y1,z1};w.p2={x2,y2,z2};w.radius=r;
            if(norm(vsub(w.p1,w.p2))==0){error="zero-length WIRE at line "+std::to_string(number);goto fail;}d.wires.push_back(w);
        } else if (!std::strcmp(key,"EXCITATION")) {
            char extra; if(have_exc||std::sscanf(save,"%d %c",&d.source,&extra)!=1||d.source<1){error="invalid or duplicate EXCITATION at line "+std::to_string(number);goto fail;}--d.source;have_exc=true;
        } else if (!std::strcmp(key,"CONDUCTIVITY")) {
            char extra; double value;
            if(have_conductivity || std::sscanf(save,"%lf %c",&value,&extra)!=1 || !(value>0) || !std::isfinite(value)){error="invalid or duplicate CONDUCTIVITY at line "+std::to_string(number);goto fail;}
            d.conductivity=value;have_conductivity=true;
        } else if (!std::strcmp(key,"INSULATION")) {
            char extra;
            if(d.insulation_radius>0 || std::sscanf(save,"%lf %lf %c",&d.insulation_radius,&d.insulation_eps,&extra)!=2 || !std::isfinite(d.insulation_radius) || !std::isfinite(d.insulation_eps) || !(d.insulation_radius>0) || d.insulation_eps<1){error="invalid or duplicate INSULATION at line "+std::to_string(number);goto fail;}
        } else if (!std::strcmp(key,"LOAD")) {
            Deck::Load l{}; char extra;
            if(std::sscanf(save,"%d %lf %lf %c",&l.pulse,&l.r,&l.x,&extra)!=3 || l.pulse<1 || !std::isfinite(l.r) || !std::isfinite(l.x)){error="invalid LOAD at line "+std::to_string(number);goto fail;}
            d.loads.push_back(l);
        } else if (!std::strcmp(key,"GROUND")) {
            double h; char extra; if(std::sscanf(save,"%lf %lf %lf %c",&d.eps,&d.sigma,&h,&extra)!=3||!std::isfinite(d.eps)||!std::isfinite(d.sigma)||!std::isfinite(h)){error="invalid GROUND at line "+std::to_string(number);goto fail;}
            if(d.eps==0&&d.sigma==0&&h==0){d.ground=true;}else if(d.eps>=1&&d.sigma>=0&&h==0){d.ground=true;d.real_ground=true;}else{error="GROUND supports only 0 0 0 or epsilon>=1, sigma>=0, height=0";goto fail;}
        } else if (!std::strcmp(key,"SWEEP")) {
            double step; int count; char extra; if(!have_freq||d.frequencies.size()!=1||std::sscanf(save,"%lf %d %c",&step,&count,&extra)!=2||!(step>0)||!std::isfinite(step)||count<2||count>10000){error="invalid SWEEP at line "+std::to_string(number);goto fail;}
            const double first=d.frequencies[0];for(int i=1;i<count;++i)d.frequencies.push_back(first+step*i);
        } else if (!std::strcmp(key,"THETA") || !std::strcmp(key,"PHI")) {
            double start,step;int count;char extra;
            if(std::sscanf(save,"%lf %lf %d %c",&start,&step,&count,&extra)!=3||!std::isfinite(start)||!(step>0)||count<1){error="invalid angular grid at line "+std::to_string(number);goto fail;}
            const bool theta=!std::strcmp(key,"THETA");
            const double limit=theta?180.:360.;
            if(!std::isfinite(step)||start<0||count>10000||start+step*(count-1)>limit+1e-9||(theta?d.have_theta:d.have_phi)){error="invalid or duplicate angular grid at line "+std::to_string(number);goto fail;}
            if(theta){d.theta={start,step,count};d.have_theta=true;}
            else {d.phi={start,step,count};d.have_phi=true;}
            d.pattern=true;
        } else { error="unknown instruction at line "+std::to_string(number)+": "+key; goto fail; }
    }
    std::fclose(f);
    if(!have_freq||!have_exc||d.wires.empty()){error="FREQ, WIRE and EXCITATION are required";return false;}
    if(d.insulation_radius>0) for(const auto&w:d.wires) if(d.insulation_radius<=w.radius){error="INSULATION outer radius must exceed conductor radius";return false;}
    if(d.pattern){
        if(d.ground&&!d.have_theta)d.theta={0,5,19};
        if(d.ground&&d.theta.start+d.theta.step*(d.theta.count-1)>90.+1e-9){error="ground pattern must be in upper hemisphere";return false;}
        if((long long)d.theta.count*d.phi.count*d.frequencies.size()>5000000){error="pattern grid exceeds 5000000 rows";return false;}
    }
    return true;
fail:
    std::fclose(f); return false;
}

bool solve_frequency(const Deck&d,double freq,FILE*pattern,FILE*native,
                     double&re,double&im,double&secs,double&gainmax,double&maxTheta,double&maxPhi) {
    const auto t0=std::chrono::steady_clock::now(); Model m{};m.wires=d.wires;m.f=freq;m.wave=kC/freq;m.k=2*kPi/m.wave;m.m=4.77783352*m.wave;m.srm=.0001*m.wave;m.w2=m.k*m.k/2;
    // PyMININEC Geo.r: equivalent electromagnetic radius; retain original metal radius in d.wires.
    if(d.insulation_radius>0) for(auto&w:m.wires)
        w.radius=d.insulation_radius*std::pow(w.radius/d.insulation_radius,1.0/d.insulation_eps);
    if(!build(m)){std::fprintf(stderr,"invalid or unsupported wire topology\n");return false;}
    const int n=(int)m.pulses.size();if(d.source<0||d.source>=n){std::fprintf(stderr,"EXCITATION pulse outside model\n");return false;}
    std::vector<Cx>Z(n*n),cur(n);for(int i=0;i<n;++i)for(int j=0;j<n;++j)Z[i*n+j]=matrix_entry(m,i,j,1);apply_py_matrix_symmetry(m,Z);
    if(d.ground){std::vector<Cx>im(n*n);for(int i=0;i<n;++i)for(int j=0;j<n;++j)im[i*n+j]=matrix_entry(m,i,j,-1);for(int q=0;q<n*n;++q)Z[q]=add(Z[q],im[q]);}
    if(d.conductivity>0 || d.insulation_radius>0){
        // Same half-segment internal impedance contribution as the legacy CLI.
        for(const Pulse&p:m.pulses) for(int side=0;side<2;++side){
            const Segment&seg=m.segs[p.seg[side]];
            const double a=d.wires[seg.wire].radius;
            Cx zload{0,0};
            if(d.conductivity>0) zload=scale_c(skin_impedance(freq,a,d.conductivity),seg.len*.5);
            // PyMININEC Insulation_Load.impedance: series inductance, no dielectric loss.
            if(d.insulation_radius>0) zload.im += (2*kPi*freq*1e6)*(kMu0/(2*kPi))*(1-1/d.insulation_eps)*std::log(d.insulation_radius/a)*seg.len*.5;
            if(!std::isfinite(zload.re)||!std::isfinite(zload.im)){std::fprintf(stderr,"non-finite conductor impedance\n");return false;}
            Z[p.index*n+p.index]=add(Z[p.index*n+p.index],mul(zload,{0,-1.0/m.m}));
        }
    }
    for(const auto&l:d.loads){
        if(l.pulse>n){std::fprintf(stderr,"LOAD pulse outside model\n");return false;}
        const int i=l.pulse-1;
        Z[i*n+i]=add(Z[i*n+i],mul({l.r,l.x},{0,-1.0/m.m}));
    }
    cur[d.source]={0,-1.0/m.m};if(!solve(Z,cur,n)){std::fprintf(stderr,"singular impedance matrix\n");return false;}
    const Cx zin=divc({1,0},cur[d.source]);re=zin.re;im=zin.im;
    if(!std::isfinite(re)||!std::isfinite(im))return false;
    gainmax=maxTheta=maxPhi=std::numeric_limits<double>::quiet_NaN();
    std::fprintf(native,"FREQUENCY (MHZ): %.12g\nIMPEDANCE = (%.17g, %.17g J)\n",freq,re,im);
    if(d.pattern){
        double ratio=0;
        std::fprintf(native,"PATTERN DATA\nZENITH AZIMUTH VERTICAL HORIZONTAL TOTAL\n");
        if(!write_pattern_grid(pattern,native,m,cur,d.source,d.ground,d.real_ground,d.eps,d.sigma,d.theta,d.phi,ratio,gainmax,maxTheta,maxPhi,true))return false;
    }
    const auto t1=std::chrono::steady_clock::now();secs=std::chrono::duration<double>(t1-t0).count();return true;
}
}

int main(int argc,char**argv){
    const char *input=nullptr; Deck d; bool timings=false;
    for(int i=1;i<argc;++i){
        if(!std::strcmp(argv[i],"--input")&&i+1<argc)input=argv[++i];
        else if(!std::strcmp(argv[i],"--output")&&i+1<argc)d.out=argv[++i];
        else if(!std::strcmp(argv[i],"--reference-impedance")&&i+1<argc){d.ref=std::strtod(argv[++i],nullptr);if(!(d.ref>0)||!std::isfinite(d.ref)){std::fprintf(stderr,"reference impedance must be positive\n");return 2;}}
        else if(!std::strcmp(argv[i],"--timings"))timings=true;
        else {std::fprintf(stderr,"unsupported option: %s\n",argv[i]);return 2;}
    }
    if(!input){std::fprintf(stderr,"usage: mininec.exe --input FILE [--output DIR] [--timings]\n");return 2;}
    std::string error;if(!parse_deck(input,d,error)){std::fprintf(stderr,"MININEC input error: %s\n",error.c_str());return 2;}
    char dir[2048];std::snprintf(dir,sizeof dir,"%s",d.out.c_str());for(char*p=dir;*p;++p)if(*p=='\\')*p='/';
    std::error_code ec;std::filesystem::create_directories(dir,ec);if(ec){std::fprintf(stderr,"cannot create output directory\n");return 3;}
    std::string param=std::string(dir)+"/parameters.csv",timefile=std::string(dir)+"/timings.csv";FILE*fp=std::fopen(param.c_str(),"w"),*ft=timings?std::fopen(timefile.c_str(),"w"):nullptr;
    if(!fp||(timings&&!ft)){std::fprintf(stderr,"cannot create output CSV\n");if(fp)std::fclose(fp);if(ft)std::fclose(ft);return 3;}
    std::fprintf(fp,"frequency_MHz,resistance_ohm,reactance_ohm,reference_impedance_ohm,reflection_coefficient_magnitude,s11_dB,vswr,mismatch_loss_dB,max_gain_dBi,max_gain_zenith_deg,max_gain_azimuth_deg\n");if(ft)std::fprintf(ft,"frequency_MHz,solver_seconds,scope\n");
    std::string native=std::string(dir)+"/native_output.txt";FILE*fn=std::fopen(native.c_str(),"w");if(!fn){std::fclose(fp);if(ft)std::fclose(ft);return 3;}
    FILE*pattern=nullptr;
    const std::string patternPath=std::string(dir)+"/pattern.csv";
    if(d.pattern){
        pattern=std::fopen(patternPath.c_str(),"w");
        if(!pattern){std::fclose(fp);if(ft)std::fclose(ft);std::fclose(fn);return 3;}
        std::fprintf(pattern,"frequency_MHz,theta_deg,phi_deg,e_theta_re,e_theta_im,e_phi_re,e_phi_im,gain_v_dbi,gain_h_dbi,gain_total_dbi\n");
    }else{
        std::filesystem::remove(patternPath,ec);
        if(ec){std::fclose(fp);if(ft)std::fclose(ft);std::fclose(fn);return 3;}
    }
    const auto total0=std::chrono::steady_clock::now();double lastR=0,lastX=0,lastG=0;
    for(double freq:d.frequencies){
        double r,x,sec,g,th,ph;
        if(!solve_frequency(d,freq,pattern,fn,r,x,sec,g,th,ph)){
            std::fclose(fp);if(ft)std::fclose(ft);std::fclose(fn);if(pattern)std::fclose(pattern);return 4;
        }
        lastR=r;lastX=x;lastG=g;
        const double den=std::hypot(r+d.ref,x);
        const double gamma=den>0?std::hypot(r-d.ref,x)/den:std::numeric_limits<double>::infinity();
        std::fprintf(fp,"%.12g,%.17g,%.17g,%.17g,%.17g,",freq,r,x,d.ref,gamma);
        if(gamma>0&&std::isfinite(gamma))std::fprintf(fp,"%.17g",20*std::log10(gamma));
        std::fprintf(fp,",");
        if(gamma<1)std::fprintf(fp,"%.17g,%.17g",(1+gamma)/(1-gamma),-10*std::log10(1-gamma*gamma));
        else std::fprintf(fp,",");
        if(d.pattern)std::fprintf(fp,",%.17g,%.17g,%.17g\n",g,th,ph);
        else std::fprintf(fp,",,,\n");
        if(ft)std::fprintf(ft,"%.12g,%.9f,per_frequency_compute\n",freq,sec);
    }
    const double total=std::chrono::duration<double>(std::chrono::steady_clock::now()-total0).count();if(ft)std::fprintf(ft,",%.9f,total_engine_call\n",total);
    bool ok=std::fclose(fp)==0;if(ft)ok=(std::fclose(ft)==0)&&ok;ok=(std::fclose(fn)==0)&&ok;if(pattern)ok=(std::fclose(pattern)==0)&&ok;if(!ok)return 3;
    std::string summary=std::string(dir)+"/summary.txt";FILE*fs=std::fopen(summary.c_str(),"w");if(fs){std::fprintf(fs,"Native MININEC sweep\nFrequency points: %zu\nImpedance at final frequency: %.12g + j%.12g ohm\n",d.frequencies.size(),lastR,lastX);if(d.pattern)std::fprintf(fs,"Maximum sampled gain at final frequency: %.9g dBi\n",lastG);if(timings)std::fprintf(fs,"Total elapsed: %.9f s\n",total);std::fclose(fs);}
    return 0;
}
