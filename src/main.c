#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "params.h"
#include "particles.h"
#include "dynamics.h"
#include "pqueue_collisions.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* gaussiana estandar via Box-Muller */
static double rand_normal(void) {
    double u1 = (rand() + 1.0) / ((double)RAND_MAX + 2.0);
    double u2 = (rand() + 1.0) / ((double)RAND_MAX + 2.0);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/******************************************************************/
// schedule: calcula la proxima colision de la particula i contra
// TODAS las demas (O(N)) y agenda esa candidata en la cola.
// partner[i] guarda el indice j agendado, para poder reagendar
// luego a cualquier particula k que tuviera a i como objetivo.
/******************************************************************/
static void schedule(struct pqueue *pq, Particles *p,
                     const struct params *par,
                     int *partner, int i, double t_now)
{
    double best_t = INFINITY;
    int    best_j = -1;
    for (int k = 0; k < p->N; k++) {
        if (k == i) continue;
        double tc = predict_collision_time(p, i, k, t_now, par);
        if (tc < best_t) { best_t = tc; best_j = k; }
    }
    partner[i] = best_j;
    if (best_j >= 0) {
        struct collisions ev;
        ev.ct   = best_t;
        ev.p1   = i;
        ev.p2   = best_j;
        ev.gen1 = p->n_coll[i];
        ev.gen2 = p->n_coll[best_j];
        pqueue_insert(pq, ev);
    }
}

/* diagnostico: Ekin traslacional y rotacional por particula, <omega> */
static void write_diagnostics(FILE *out, double t,
                               Particles *p, const struct params *par)
{
    double Ekin_trans = 0.0, Ekin_rot = 0.0, mean_omega = 0.0;
    double I = par->kappa * par->m * par->a * par->a;
    for (int i = 0; i < p->N; i++) {
        double vx, vy;
        /* avanzar velocidad con drag (si gamma_t=0 es la misma) */
        advance_velocity(p, i, t, par, &vx, &vy);
        Ekin_trans += 0.5 * par->m * (vx*vx + vy*vy);
        double w = advance_omega(p, i, t, par);
        Ekin_rot  += 0.5 * I * w * w;
        mean_omega += w;
    }
    fprintf(out, "%g %g %g %g\n",
            t, Ekin_trans/p->N, Ekin_rot/p->N, mean_omega/p->N);
}

int main(void) {
    struct params par;
    params_default(&par);
    srand(par.seed);

    Particles p;
    particles_alloc(&p, par.N);

    /* inicializacion en red regular + velocidades gaussianas */
    int    n_side  = (int)ceil(sqrt((double)par.N));
    double spacing = par.L / n_side;
    if (spacing <= 2.0 * par.a) {
        fprintf(stderr,
                "ERROR: spacing inicial (%g) <= 2a (%g). "
                "Reduce N o aumenta L.\n", spacing, 2.0*par.a);
        return 1;
    }
    int idx = 0;
    for (int ix = 0; ix < n_side && idx < par.N; ix++)
        for (int iy = 0; iy < n_side && idx < par.N; iy++) {
            p.x[idx]      = (ix + 0.5) * spacing;
            p.y[idx]      = (iy + 0.5) * spacing;
            p.vx[idx]     = rand_normal();
            p.vy[idx]     = rand_normal();
            p.omega[idx]  = 0.0;
            p.t_last[idx] = 0.0;
            p.n_coll[idx] = 0;
            idx++;
        }

    struct pqueue pq;
    pqueue_init(&pq, par.N);

    int *partner = malloc(par.N * sizeof(int));
    if (!partner) { fprintf(stderr, "main: malloc partner fallo\n"); return 1; }
    for (int i = 0; i < par.N; i++) schedule(&pq, &p, &par, partner, i, 0.0);

    FILE *diag = fopen("energy.dat", "w");
    if (!diag) { fprintf(stderr, "main: no se pudo abrir energy.dat\n"); return 1; }
    fprintf(diag, "# t Ekin_trans/N Ekin_rot/N <omega>\n");

    double t_now = 0.0, next_save = 0.0;
    long   n_processed = 0;

    struct collisions ev;
    while (pqueue_pop_valid(&pq, p.n_coll, &ev)) {
        t_now = ev.ct;
        if (t_now > par.t_max) break;

        while (next_save <= t_now && next_save <= par.t_max) {
            write_diagnostics(diag, next_save, &p, &par);
            next_save += par.t_save;
        }

        apply_collision(&p, ev.p1, ev.p2, t_now, &par);
        n_processed++;

        schedule(&pq, &p, &par, partner, ev.p1, t_now);
        schedule(&pq, &p, &par, partner, ev.p2, t_now);

        /* reagendar particulas que apuntaban a alguna de las dos */
        for (int k = 0; k < par.N; k++) {
            if (k == ev.p1 || k == ev.p2) continue;
            if (partner[k] == ev.p1 || partner[k] == ev.p2)
                schedule(&pq, &p, &par, partner, k, t_now);
        }
    }

    printf("Colisiones procesadas: %ld   tiempo final: %g\n",
           n_processed, t_now);
    printf("Diagnosticos escritos en energy.dat\n");

    fclose(diag);
    free(partner);
    pqueue_free(&pq);
    particles_free(&p);
    return 0;
}
