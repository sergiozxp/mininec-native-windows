/*
 * Numerical helpers for the PyMININEC-derived experimental tracer.
 * Copyright (C) 2022-25 Ralf Schlatterbeck. All rights reserved.
 * https://github.com/schlatterbeck/pymininec
 * Source revision: 3b0b3b836f0c785c30a6d78bf30028b8eff88c5b
 * Derived implementation distributed under MIT; retain the upstream notice
 * and the accompanying LICENSE-PyMININEC file.
 */
#ifndef PYMININEC_PHASE1_SPECIAL_HPP
#define PYMININEC_PHASE1_SPECIAL_HPP

#include <algorithm>
#include <cmath>

constexpr double kPi = 3.141592653589793238462643383279502884;

struct Cx { double re, im; };
static inline Cx add(Cx a, Cx b) { return {a.re+b.re,a.im+b.im}; }
static inline Cx sub(Cx a, Cx b) { return {a.re-b.re,a.im-b.im}; }
static inline Cx mul(Cx a, Cx b) { return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re}; }
static inline Cx scale(Cx a, double b) { return {a.re*b,a.im*b}; }
static inline Cx divc(Cx a, Cx b) {
    const double d=b.re*b.re+b.im*b.im;
    return {(a.re*b.re+a.im*b.im)/d,(a.im*b.re-a.re*b.im)/d};
}

constexpr int kGaussMaxOrder = 32;
struct GaussRule { int n; double x[kGaussMaxOrder], w[kGaussMaxOrder]; };

// Newton roots for Legendre polynomials; weights follow the standard
// 2/((1-x^2)*(P'_n(x))^2) formula. Supported order is explicitly bounded.
inline GaussRule gauss_legendre(int n) {
    GaussRule r{};
    r.n=n;
    if (n<1 || n>kGaussMaxOrder) { r.n=0; return r; }
    for (int i=0;i<(n+1)/2;++i) {
        double z=std::cos(kPi*(i+0.75)/(n+0.5));
        double pp=0.0;
        for (int it=0;it<64;++it) {
            double p1=1.0,p2=0.0;
            for (int j=1;j<=n;++j) {
                const double p3=p2; p2=p1;
                p1=((2.0*j-1.0)*z*p2-(j-1.0)*p3)/j;
            }
            pp=n*(z*p1-p2)/(z*z-1.0);
            const double dz=p1/pp;
            z-=dz;
            if (std::abs(dz)<=2.0*2.2204460492503131e-16*std::max(1.0,std::abs(z))) break;
        }
        double p1=1.0,p2=0.0;
        for (int j=1;j<=n;++j) {
            const double p3=p2; p2=p1;
            p1=((2.0*j-1.0)*z*p2-(j-1.0)*p3)/j;
        }
        pp=n*(z*p1-p2)/(z*z-1.0);
        const double wt=2.0/((1.0-z*z)*pp*pp);
        r.x[i]=-z; r.x[n-1-i]=z;
        r.w[i]=wt; r.w[n-1-i]=wt;
    }
    return r;
}

// SciPy special.ellipk takes parameter m=k^2; C++ comp_ellint_1 takes
// modulus k. This conversion is intentional and tested against SciPy.
inline double ellipk_parameter(double m) {
    if (m<0.0 || m>1.0) return std::nan("");
    if (m==1.0) return INFINITY;
    // AGM form K(m)=pi/(2*AGM(1,sqrt(1-m))) avoids the inaccurate
    // modulus conversion in some libstdc++ implementations near m=1.
    double a=1.0, b=std::sqrt(1.0-m);
    for (int i=0;i<64;++i) {
        const double next_a=0.5*(a+b);
        const double next_b=std::sqrt(a*b);
        a=next_a; b=next_b;
        if (std::abs(a-b)<=2.0*2.2204460492503131e-16*a) break;
    }
    return kPi/(2.0*a);
}

// Integer-order complex J_n from J_n(z)=1/pi * integral_0^pi
// cos(n*t-z*sin(t)) dt. Only n=0,1 and |z|<110 are needed by the
// PyMININEC HF skin-effect route. Composite 16-point Gauss-Legendre panels
// keep phase advance per panel bounded; compensated summation limits loss.
inline Cx bessel_j_integer(int order, Cx z) {
    if (order<0 || order>1) return {NAN,NAN};
    const GaussRule q=gauss_legendre(16);
    const int panels=std::max(1,static_cast<int>(std::ceil(2.0*std::abs(z.re))));
    const double h=kPi/panels;
    double sr=0.0,si=0.0,cr=0.0,ci=0.0;
    for (int p=0;p<panels;++p) {
        const double mid=(p+0.5)*h;
        for (int j=0;j<q.n;++j) {
            const double t=mid+0.5*h*q.x[j];
            const double sn=std::sin(t);
            const double ar=order*t-z.re*sn;
            const double ai=-z.im*sn;
            const double weight=0.5*h*q.w[j]/kPi;
            const double vr=std::cos(ar)*std::cosh(ai)*weight;
            const double vi=-std::sin(ar)*std::sinh(ai)*weight;
            const double yr=vr-cr, tr=sr+yr; cr=(tr-sr)-yr; sr=tr;
            const double yi=vi-ci, ti=si+yi; ci=(ti-si)-yi; si=ti;
        }
    }
    return {sr,si};
}
#endif
