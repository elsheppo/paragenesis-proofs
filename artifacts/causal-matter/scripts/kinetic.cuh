#pragma once
// Include inside tube_detail after Interval and hull. The return value is a
// per-cell mean squared defect. The caller supplies its volume weight.
DEVICE double kinetic(double k, double dt, double w,
                      double a, double b, double c, double d, double xm, double ym,
                      double Ba, double Bb, double Bm, double rawBm,
                      double p0, double p1, double loFree, double hiFree, double high,
                      double da, double db, double dm0) {
    if (k == 1.0) return sq(da) + sq(db) + w * sq(dm0);
    const double dp = (c-a)*(d-b), dm = ym-xm;
    // The first three terms of p-hat are one affine function of u.
    const Interval phat = hull(Ba*b + Bb*a - dp, Ba*d + Bb*c - dp)
                          .plus(hull(0.0, 0.25*Ba*Bb));
    const Interval q = lo(p0,p1) > high ? Interval{loFree,hiFree}
        : hi(p0,p1) < -high ? Interval{1.0-hiFree,1.0-loFree}
        : Interval{lo(loFree,1.0-hiFree),hi(hiFree,1.0-loFree)};
    const double ap0 = std::fabs(p0), ap1 = std::fabs(p1);
    const bool crosses = lo(p0,p1) < 0.0 && hi(p0,p1) > 0.0;
    const Interval absChord{crosses ? 0.0 : lo(ap0,ap1), hi(ap0,ap1)};
    const Interval varying = q.times(phat).plus(absChord.scale(-4.0*Bm));
    const double middle = 0.5*(varying.a + varying.b);
    const double ell = middle + 4.0*dm*(ap1-ap0);
    const double scale = 32.0*dt;
    const double kappa = scale * hi(middle-varying.a, varying.b-middle);
    const double inv = 1.0/k, inv2 = inv*inv;
    const double correction = (Bm-rawBm)*inv;
    const double split = crosses ? lo(k,std::ceil(k*ap0/(ap0+ap1))) : k;
    double total = 0.0;
    // K = min(ap1*u,ap0*(1-u)) on a sign crossing. Its two pieces agree
    // at the continuous crossing. The integer split rounds that crossing up.
#ifdef __CUDACC__
#pragma unroll 1
#endif
    for (int side = 0; side < (crosses ? 2 : 1); ++side) {
        const double first = side == 0 ? 0.0 : split;
        const double m = side == 0 ? split : k-split;
        if (m <= 0.0) continue;
        const double uc = (first + 0.5*(m-1.0))*inv;
        const double t0 = uc*(1.0-uc), t1 = 1.0-2.0*uc;
        const double K1 = !crosses ? 0.0 : side == 0 ? ap1 : -ap0;
        const double K0 = side == 0 ? K1*uc : ap0*(1.0-uc);
        const double M0 = 1.0 - 8.0*(xm + dm*uc), M1 = -8.0*dm;
        const double e0 = scale*(ell*t0 - M0*K0);
        const double e1 = scale*(ell*t1 - M0*K1 - M1*K0);
        const double e2 = scale*(-ell - M1*K1);
        const double d0 = dm0 + correction*(t1-inv);
        const double d1 = -2.0*correction;

        // The centered discrete basis 1, t, t^2-mu2 is orthogonal.
        const double mu2 = (m*m-1.0)*inv2/12.0;
        const double nu = (m*m-1.0)*(m*m-4.0)*inv2*inv2/180.0;
        const double mean = e0 + mu2*e2;
        const double central = sq(da+mean) + sq(db+mean) + w*sq(d0-mean)
            + mu2*(2.0*sq(e1) + w*sq(d1-e1)) + (2.0+w)*nu*sq(e2);
        const double theta2 = sq(t0-mu2) + mu2*sq(t1) + nu;
        // The uncaptured reaction error is bounded by kappa*theta.
        total += m * sq(std::sqrt(central) + kappa*std::sqrt((2.0+w)*theta2));
    }
    return total*inv;
}
