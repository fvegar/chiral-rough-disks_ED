#include <stdio.h>
#include <stdlib.h>
#include "pqueue_collisions.h"

/* referencia ingenua: array plano + busqueda lineal del minimo valido */
#define REF_CAP 200000
static struct collisions ref_events[REF_CAP];
static int               ref_consumed[REF_CAP];
static int               ref_n = 0;

static void ref_insert(struct collisions ev) {
    if (ref_n >= REF_CAP) { fprintf(stderr, "ref_insert: sin capacidad\n"); exit(1); }
    ref_events[ref_n]   = ev;
    ref_consumed[ref_n] = 0;
    ref_n++;
}

static int ref_pop_valid(const int *n_coll, struct collisions *out) {
    int best = -1;
    for (int k = 0; k < ref_n; k++) {
        if (ref_consumed[k]) continue;
        if (ref_events[k].gen1 != n_coll[ref_events[k].p1]) continue;
        if (ref_events[k].gen2 != n_coll[ref_events[k].p2]) continue;
        if (best == -1 || ref_events[k].ct < ref_events[best].ct) best = k;
    }
    if (best == -1) return 0;
    ref_consumed[best] = 1;
    *out = ref_events[best];
    return 1;
}

static struct collisions make_event(double ct, int p1, int p2,
                                     const int *n_coll) {
    struct collisions ev;
    ev.ct = ct; ev.p1 = p1; ev.p2 = p2;
    ev.gen1 = n_coll[p1]; ev.gen2 = n_coll[p2];
    return ev;
}

#define NPART 40

int main(void) {
    int n_coll[NPART] = {0};
    struct pqueue pq;
    pqueue_init(&pq, 8);  // capacidad inicial pequena a proposito -> forza realloc
    srand(42);

    /* siembra inicial */
    for (int e = 0; e < 150; e++) {
        int p1 = rand() % NPART;
        int p2; do { p2 = rand() % NPART; } while (p2 == p1);
        double ct = 1000.0 * ((double)rand() / ((double)RAND_MAX + 1.0));
        struct collisions ev = make_event(ct, p1, p2, n_coll);
        pqueue_insert(&pq, ev);
        ref_insert(ev);
    }

    double last_time = -1.0;
    long   pasos = 0, descartes = 0;
    int    mismatches = 0;

    while (1) {
        struct collisions ev_heap, ev_ref;
        int got_heap = pqueue_pop_valid(&pq, n_coll, &ev_heap);
        int got_ref  = ref_pop_valid(n_coll, &ev_ref);

        if (got_heap != got_ref) {
            printf("DESAJUSTE en existencia: heap=%d ref=%d (paso %ld)\n",
                   got_heap, got_ref, pasos);
            mismatches++; break;
        }
        if (!got_heap) break;

        if (ev_heap.ct != ev_ref.ct ||
            ev_heap.p1 != ev_ref.p1 ||
            ev_heap.p2 != ev_ref.p2) {
            printf("DESAJUSTE de valores en paso %ld\n", pasos);
            mismatches++; break;
        }
        if (ev_heap.ct < last_time) {
            printf("DESAJUSTE de monotonia en paso %ld\n", pasos);
            mismatches++; break;
        }
        last_time = ev_heap.ct;

        n_coll[ev_heap.p1]++;
        n_coll[ev_heap.p2]++;

        for (int who = 0; who < 2; who++) {
            int pa = (who == 0) ? ev_heap.p1 : ev_heap.p2;
            int pb; do { pb = rand() % NPART; } while (pb == pa);
            double ct_new = last_time
                            + 10.0 * ((double)rand() / ((double)RAND_MAX + 1.0))
                            + 1e-6;
            struct collisions ev_new = make_event(ct_new, pa, pb, n_coll);
            pqueue_insert(&pq, ev_new);
            ref_insert(ev_new);
        }

        pasos++;
        if (pasos > 20000) break;
    }

    for (int k = 0; k < ref_n; k++) if (!ref_consumed[k]) descartes++;

    printf("\n--- RESULTADO ---\n");
    printf("Eventos validos procesados : %ld\n", pasos);
    printf("Eventos insertados en total: %d\n", ref_n);
    printf("Eventos obsoletos descartados: %ld\n", descartes);
    printf("Desajustes heap vs referencia: %d\n", mismatches);
    printf("pq.capacity final: %d (demuestra que el realloc funciono)\n", pq.capacity);
    printf("%s\n", mismatches == 0
           ? "TODO OK: heap y referencia coinciden en cada paso"
           : "HAY FALLOS");

    pqueue_free(&pq);
    return mismatches != 0;
}
