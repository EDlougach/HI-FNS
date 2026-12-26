/* Independent Cartesian Boris integration for the Section 5 benchmark.
 * Internal units are metres and vT. Begin at (R,0,0), backtrack for dt < 0.
 * Use synchronized positions and velocities for the Maxwellian weights. */
#include <math.h>
#include <stddef.h>

#ifndef SHAPED_ORBITS
static inline double radius2(double dr, double z, double a) {
    return dr*dr + z*z;
}
#endif

enum { BLOCK = 64 };

static void integrate(size_t count, const double *velocity, double *output,
                   double R0, double a, double q, double R, double Z, double distance,
                   double omega_over_vt, double field, int steps, int stride,
                   const double *profiles, double *moments, int intervals, int every)
{
    const double h = 0.5 * distance;
    const double half = h * omega_over_vt;
    for (size_t start = 0; start < count; start += BLOCK) {
        double x[BLOCK], y[BLOCK], z[BLOCK], u[BLOCK], v[BLOCK], w[BLOCK];
        double speed2[BLOCK], uniform[BLOCK], peaked[BLOCK];
        const size_t n = count - start < BLOCK ? count - start : BLOCK;
        for (size_t i = 0; i < n; ++i) {
            const double *initial = velocity + 3*(start + i);
            u[i] = initial[0];
            v[i] = initial[1];
            w[i] = initial[2];
            x[i] = R + h*u[i];
            y[i] = h*v[i];
            z[i] = Z + h*w[i];
            speed2[i] = u[i]*u[i] + v[i]*v[i] + w[i]*w[i];
            uniform[i] = peaked[i] = 0.;
        }
        for (int step = 1; step <= steps; ++step) {
            for (size_t i = 0; i < n; ++i) {
                const double r2 = x[i]*x[i] + y[i]*y[i];
                const double r = sqrt(r2);
#ifdef SHAPED_ORBITS
                const double l = z[i]/KAPPA;
                const double U = (r-R0) + TRI*l*l/a;
                const double W = l*(1.+2*TRI*U/a)/KAPPA;
                const double F = KAPPA*correction((U*U+l*l)/(a*a))/q;
#ifdef PROFILE_ER
                const double kick = half*field*electric((U*U+l*l)/(a*a));
                const double e = kick*U/r;
                const double ex = x[i]*e, ey = y[i]*e, ez = kick*W;
#else
                const double e = half*field*U/r;
                const double ex = x[i]*e, ey = y[i]*e, ez = half*field*W;
#endif
                const double tx = half*(F*W*x[i]-R0*y[i])/r2;
                const double ty = half*(F*W*y[i]+R0*x[i])/r2;
                const double tz = -half*F*U/r;
#else
                const double e = half*field*(r-R0)/r;
                const double ex = x[i]*e, ey = y[i]*e, ez = half*field*z[i];
                const double tx = half*(z[i]*x[i]/q - R0*y[i])/r2;
                const double ty = half*(z[i]*y[i]/q + R0*x[i])/r2;
                const double tz = -half*(r-R0)/(q*r);
#endif
                const double scale = 2./(1. + tx*tx + ty*ty + tz*tz);
                const double ax = u[i]+ex, ay = v[i]+ey, az = w[i]+ez;
                const double px = ax + ay*tz - az*ty;
                const double py = ay + az*tx - ax*tz;
                const double pz = az + ax*ty - ay*tx;
                u[i] = ax + (py*tz - pz*ty)*scale + ex;
                v[i] = ay + (pz*tx - px*tz)*scale + ey;
                w[i] = az + (px*ty - py*tx)*scale + ez;
                if (!profiles) {
                    const double xc = x[i]+h*u[i], yc = y[i]+h*v[i], zc = z[i]+h*w[i];
                    const double dr = sqrt(xc*xc + yc*yc) - R0;
                    const double s = 1. - (radius2(dr,zc,a))/(a*a);
                    const double weight = exp(speed2[i] - (u[i]*u[i] + v[i]*v[i] + w[i]*w[i]));
                    uniform[i] += weight;
                    peaked[i] += s > 0. ? s*s*weight : 0.;
                }
                x[i] += distance*u[i];
                y[i] += distance*v[i];
                z[i] += distance*w[i];
            }
            /* A shared orbit samples two pairs (n/nA, T/Tref) tabulated in
             * squared radius. Outside the plasma the source is zero. */
            if (profiles && step % every == 0) {
                for (size_t i = 0; i < n; ++i) {
                    const double xc = x[i]-h*u[i], yc = y[i]-h*v[i], zc = z[i]-h*w[i];
                    const double dr = sqrt(xc*xc + yc*yc) - R0;
                    const double s = (radius2(dr,zc,a))/(a*a);
                    double *out = moments + 9*(start+i);
                    if (!(s <= 1.)) {
                        out[8] += 1.;
                        continue;
                    }
                    const double p = s*intervals;
                    const int j = p < intervals ? (int)p : intervals-1;
                    const double *left = profiles + 4*j;
                    const double w2 = u[i]*u[i]+v[i]*v[i]+w[i]*w[i];
                    for (int k = 0; k < 4; k += 2) {
                        const double g = left[k] + (p-j)*(left[k+4]-left[k]);
                        const double t = left[k+1] + (p-j)*(left[k+5]-left[k+1]);
                        const double t0 = profiles[k+1];
                        const double iso = exp(-w2/t0)/(t0*sqrt(t0));
                        const double local = exp(-w2/t)/(t*sqrt(t));
                        out[2*k] += iso;
                        out[2*k+1] += g*iso;
                        out[2*k+2] += local;
                        out[2*k+3] += g*local;
                    }
                }
            }
            if (step % stride == 0 || step == steps) {
                for (size_t i = 0; i < n; ++i) {
                    const double xc = x[i]-h*u[i], yc = y[i]-h*v[i], zc = z[i]-h*w[i];
                    const double dr = sqrt(xc*xc + yc*yc) - R0;
                    const double initial_radius2 = radius2(R-R0,Z,a);
                    const double delta = radius2(dr,zc,a) - initial_radius2;
#ifdef PROFILE_ER
                    const double work = a*a*(potential(radius2(dr,zc,a)/(a*a))
                                              -potential(initial_radius2/(a*a)));
#else
                    const double work = delta;
#endif
                    const double energy = u[i]*u[i]+v[i]*v[i]+w[i]*w[i] - speed2[i]
                                        - omega_over_vt*field*work;
#ifdef SHAPED_ORBITS
                    const double dpsi = KAPPA*a*a*(flux(radius2(dr,zc,a)/(a*a))
                                                   -flux(initial_radius2/(a*a)));
#else
                    const double dpsi = delta;
#endif
                    const double angular = xc*v[i] - yc*u[i] - R*velocity[3*(start+i)+1]
                                         - omega_over_vt*dpsi/(2*q);
                    double *out = output + 4*(start+i);
                    out[2] = fmax(out[2], fabs(energy));
                    out[3] = fmax(out[3], fabs(angular)/R0);
                }
            }
        }
        for (size_t i = 0; i < n; ++i) {
            output[4*(start+i)] = uniform[i]/steps;
            output[4*(start+i)+1] = peaked[i]/steps;
        }
    }
}

void orbit_weights(size_t count, const double *velocity, double *output,
                   double R0, double a, double q, double R, double Z, double distance,
                   double omega_over_vt, double field, int steps, int stride)
{
    integrate(count, velocity, output, R0, a, q, R, Z, distance, omega_over_vt,
              field, steps, stride, NULL, NULL, 0, 1);
}

void profile_weights(size_t count, const double *velocity, double *output,
                     double R0, double a, double q, double R, double Z, double distance,
                     double omega_over_vt, double field, int steps, int stride,
                     const double *profiles, double *moments, int intervals, int every)
{
    integrate(count, velocity, output, R0, a, q, R, Z, distance, omega_over_vt,
              field, steps, stride, profiles, moments, intervals, every);
}
