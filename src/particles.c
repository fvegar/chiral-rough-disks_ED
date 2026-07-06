#include <stdio.h>
#include <stdlib.h>
#include "particles.h"

void particles_alloc(Particles *p, int N) {
    p->N      = N;
    p->x      = malloc(N * sizeof(double));
    p->y      = malloc(N * sizeof(double));
    p->vx     = malloc(N * sizeof(double));
    p->vy     = malloc(N * sizeof(double));
    p->t_last = malloc(N * sizeof(double));
    p->omega  = malloc(N * sizeof(double));
    p->n_coll = malloc(N * sizeof(int));

    if (!p->x || !p->y || !p->vx || !p->vy ||
        !p->t_last || !p->omega || !p->n_coll) {
        fprintf(stderr, "particles_alloc: malloc fallo\n");
        exit(1);
    }
}

void particles_free(Particles *p) {
    free(p->x);  free(p->y);
    free(p->vx); free(p->vy);
    free(p->t_last);
    free(p->omega);
    free(p->n_coll);
}
