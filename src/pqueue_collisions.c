#include <stdio.h>
#include <stdlib.h>
#include "pqueue_collisions.h"

void pqueue_init(struct pqueue *pq, int capacity_inicial) {
    if (capacity_inicial < 1) capacity_inicial = 1;
    pq->data = malloc(capacity_inicial * sizeof(struct collisions));
    if (!pq->data) { fprintf(stderr, "pqueue_init: malloc fallo\n"); exit(1); }
    pq->n        = 0;
    pq->capacity = capacity_inicial;
}

void pqueue_free(struct pqueue *pq) {
    free(pq->data);
    pq->data     = NULL;
    pq->n        = 0;
    pq->capacity = 0;
}

/******************************************************************/
// SIFT UP: el nuevo elemento entra al final y sube comparando con
// su padre (i-1)/2 hasta estar en su sitio. O(log n).
// Solo se usa al insertar.
/******************************************************************/
void pqueue_sift_up(struct pqueue *pq, int i) {
    struct collisions keep = pq->data[i];
    while (i > 0) {
        int padre = (i - 1) / 2;
        if (pq->data[padre].ct <= keep.ct) break;
        pq->data[i] = pq->data[padre];
        i = padre;
    }
    pq->data[i] = keep;
}

/******************************************************************/
// SIFT DOWN (min-heap): hunde el elemento en posicion i comparando
// con el hijo menor en cada nivel, hasta que ya sea <= ambos hijos.
// Hereda la logica de tu demote() original (heapsort_f.c), con dos
// cambios:
//   (a) comparacion invertida: buscamos el hijo MENOR, no el mayor
//   (b) rango = pq->n-1 (el heap "vivo" completo, no un rango fijo)
/******************************************************************/
void pqueue_sift_down_min(struct pqueue *pq, int i) {
    struct collisions keep = pq->data[i];
    int i_keep = i;
    int hijo   = 2 * i + 1;
    int r      = pq->n - 1;

    while (hijo <= r) {
        if (hijo < r && pq->data[hijo + 1].ct < pq->data[hijo].ct)
            hijo++;
        if (keep.ct <= pq->data[hijo].ct) break;
        pq->data[i_keep] = pq->data[hijo];
        i_keep = hijo;
        hijo   = 2 * hijo + 1;
    }
    pq->data[i_keep] = keep;
}

/******************************************************************/
// INSERT: añade al final y sube. Si no hay sitio, dobla la capacidad.
/******************************************************************/
void pqueue_insert(struct pqueue *pq, struct collisions ev) {
    if (pq->n == pq->capacity) {
        pq->capacity *= 2;
        struct collisions *nuevo = realloc(pq->data,
                                   pq->capacity * sizeof(struct collisions));
        if (!nuevo) { fprintf(stderr, "pqueue_insert: realloc fallo\n"); exit(1); }
        pq->data = nuevo;
    }
    pq->data[pq->n] = ev;
    pqueue_sift_up(pq, pq->n);
    pq->n++;
}

/* extrae la raiz (minimo bruto), sin comprobar validez */
static struct collisions pqueue_extract_root(struct pqueue *pq) {
    struct collisions raiz = pq->data[0];
    pq->n--;
    if (pq->n > 0) {
        pq->data[0] = pq->data[pq->n];
        pqueue_sift_down_min(pq, 0);
    }
    return raiz;
}

/******************************************************************/
// POP VALIDO: extrae raices hasta encontrar una cuyo gen1/gen2
// coincida con n_coll[] actual. Las obsoletas se descartan sin mas
// (no se reinsertan, no se buscan): invalidacion perezosa.
/******************************************************************/
int pqueue_pop_valid(struct pqueue *pq, const int *n_coll,
                     struct collisions *out)
{
    while (pq->n > 0) {
        struct collisions ev = pqueue_extract_root(pq);
        if (ev.gen1 == n_coll[ev.p1] && ev.gen2 == n_coll[ev.p2]) {
            *out = ev;
            return 1;
        }
        /* obsoleto: se descarta aqui */
    }
    return 0;
}
