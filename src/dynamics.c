#include <math.h>
#include "dynamics.h"

/* imagen minima en 1D (PBC) */
static double min_image_1d(double d, double L) {
    return d - L * round(d / L);
}

/******************************************************************/
// omega(t) bajo  I domega/dt = tau_a - gamma_r * omega
//   gamma_r = 0:  aceleracion angular constante
//   gamma_r > 0:  relajacion exponencial hacia omega_inf = tau_a/gamma_r
/******************************************************************/
double advance_omega(const Particles *p, int i, double t_target,
                     const struct params *par)
{
    double dt = t_target - p->t_last[i];
    double I  = par->kappa * par->m * par->a * par->a;
    if (par->gamma_r <= 0.0) {
        return p->omega[i] + (par->tau_a / I) * dt;
    } else {
        double omega_inf = par->tau_a / par->gamma_r;
        double rate      = par->gamma_r / I;
        return omega_inf + (p->omega[i] - omega_inf) * exp(-rate * dt);
    }
}

/******************************************************************/
// v(t) bajo  m dv/dt = -gamma_t * v
//   gamma_t = 0:  velocidad constante (balistico)
//   gamma_t > 0:  decaimiento exponencial hacia cero
/******************************************************************/
void advance_velocity(const Particles *p, int i, double t_target,
                      const struct params *par,
                      double *vx_out, double *vy_out)
{
    double dt = t_target - p->t_last[i];
    if (par->gamma_t <= 0.0) {
        *vx_out = p->vx[i];
        *vy_out = p->vy[i];
    } else {
        double rate  = par->gamma_t / par->m;
        double decay = exp(-rate * dt);
        *vx_out = p->vx[i] * decay;
        *vy_out = p->vy[i] * decay;
    }
}

/******************************************************************/
// x(t) = x0 + v0 * S(dt),  con
//   S(dt) = (1 - exp(-rate_t*dt)) / rate_t    (rate_t > 0)
//   S(dt) = dt                                 (rate_t = 0)
//
// Se usa expm1 para evitar cancelacion catastrofica cuando rate_t*dt
// es pequeno (casi sin friccion, lo mas habitual).
/******************************************************************/
static double S_of_dt(double dt, double rate_t) {
    if (rate_t <= 0.0) return dt;
    return -expm1(-rate_t * dt) / rate_t;
}

void advance_position(const Particles *p, int i, double t_target,
                      const struct params *par,
                      double *x_out, double *y_out)
{
    double dt     = t_target - p->t_last[i];
    double rate_t = (par->gamma_t > 0.0) ? (par->gamma_t / par->m) : 0.0;
    double s      = S_of_dt(dt, rate_t);
    *x_out = p->x[i] + p->vx[i] * s;
    *y_out = p->y[i] + p->vy[i] * s;
}

/******************************************************************/
// predict_collision_time CON drag traslacional.
//
// Cambio de variable: s = S(dt). Como todos los discos comparten el
// mismo rate_t = gamma_t/m, la separacion relativa es AFIN en s:
//
//     Delta_r(s) = Delta_r_ahora + Delta_v_ahora * s
//
// => misma ecuacion cuadratica que en el caso balistico, en s.
// La raiz s* se convierte a tiempo real al final con un logaritmo.
//
// Limite fisico: si rate_t>0, s esta acotado por s_max = 1/rate_t.
// Si s* >= s_max los discos se frenan antes de tocarse -> INFINITY.
/******************************************************************/
double predict_collision_time(const Particles *p, int i, int j,
                               double t_now, const struct params *par)
{
    double xi, yi, xj, yj, vxi, vyi, vxj, vyj;
    advance_position(p, i, t_now, par, &xi, &yi);
    advance_position(p, j, t_now, par, &xj, &yj);
    advance_velocity(p, i, t_now, par, &vxi, &vyi);
    advance_velocity(p, j, t_now, par, &vxj, &vyj);

    double dx  = min_image_1d(xj - xi, par->L);
    double dy  = min_image_1d(yj - yi, par->L);
    double dvx = vxj - vxi;
    double dvy = vyj - vyi;

    double b = dx*dvx + dy*dvy;
    if (b >= 0.0) return INFINITY;  // se alejan

    double A = dvx*dvx + dvy*dvy;
    if (A < 1e-300) return INFINITY;

    double sigma = 2.0 * par->a;
    double c     = dx*dx + dy*dy - sigma*sigma;
    double disc  = b*b - A*c;
    if (disc <= 0.0) return INFINITY;  // no se cruzan

    double s_star = -(b + sqrt(disc)) / A;
    if (s_star <= 0.0) return INFINITY;

    double rate_t = (par->gamma_t > 0.0) ? (par->gamma_t / par->m) : 0.0;
    if (rate_t > 0.0) {
        double s_max = 1.0 / rate_t;
        if (s_star >= s_max) return INFINITY;  // la friccion los frena antes
        return t_now - log1p(-rate_t * s_star) / rate_t;
    } else {
        return t_now + s_star;  // sin friccion: s_star ya es el tiempo
    }
}

/******************************************************************/
// Regla de colision rugosa (conservacion de momento lineal y angular,
// con coeficientes de restitucion alpha -normal- y beta -tangencial-).
//
// Derivacion estandar (Luding 1995, McNamara-Luding PRE 1998),
// limite de masa infinita para la segunda particula da la regla
// de pared si se necesita en el futuro.
//
// g_n = velocidad relativa normal (positivo = aproximacion)
// g_t = velocidad relativa tangencial en el punto de contacto
//        (incluye contribucion de los espines)
/******************************************************************/
void apply_collision(Particles *p, int i, int j, double t_coll,
                     const struct params *par)
{
    double xi, yi, xj, yj, vxi, vyi, vxj, vyj;
    advance_position(p, i, t_coll, par, &xi, &yi);
    advance_position(p, j, t_coll, par, &xj, &yj);
    advance_velocity(p, i, t_coll, par, &vxi, &vyi);
    advance_velocity(p, j, t_coll, par, &vxj, &vyj);

    double wi = advance_omega(p, i, t_coll, par);
    double wj = advance_omega(p, j, t_coll, par);

    double dx   = min_image_1d(xj - xi, par->L);
    double dy   = min_image_1d(yj - yi, par->L);
    double dist = sqrt(dx*dx + dy*dy);
    double nx   = dx / dist, ny = dy / dist;  // normal i->j
    double tx   = -ny,       ty = nx;          // tangente

    double vijx = vxi - vxj;
    double vijy = vyi - vyj;
    double g_n  = vijx*nx + vijy*ny;
    double g_t  = vijx*tx + vijy*ty + par->a * (wi + wj);

    double kappa = par->kappa;
    double dv_n  = 0.5 * (1.0 + par->alpha) * g_n;
    double dv_t  = 0.5 * (kappa / (kappa + 1.0)) * (1.0 + par->beta) * g_t;

    double dvix = -dv_n*nx - dv_t*tx;
    double dviy = -dv_n*ny - dv_t*ty;

    double domega = -(1.0 + par->beta) * g_t / (2.0 * par->a * (kappa + 1.0));

    vxi += dvix; vyi += dviy;
    vxj -= dvix; vyj -= dviy;
    wi  += domega;
    wj  += domega;

    p->x[i]=xi; p->y[i]=yi; p->vx[i]=vxi; p->vy[i]=vyi;
    p->t_last[i]=t_coll; p->omega[i]=wi; p->n_coll[i]++;

    p->x[j]=xj; p->y[j]=yj; p->vx[j]=vxj; p->vy[j]=vyj;
    p->t_last[j]=t_coll; p->omega[j]=wj; p->n_coll[j]++;
}
