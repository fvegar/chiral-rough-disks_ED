#ifndef PQUEUE_COLLISIONS_H
#define PQUEUE_COLLISIONS_H

/******************************************************************/
// Un evento = una colision candidata.
//
// gen1, gen2: "generacion" de p1 y p2 en el momento de crear el
// evento (= n_coll[p1], n_coll[p2] en ese instante). Sirven para
// invalidacion PEREZOSA: al extraer el evento minimo de la cola,
// se comprueba si gen1==n_coll[p1] y gen2==n_coll[p2]. Si no
// coincide, el evento es obsoleto y se descarta sin reinsertarlo.
// No hace falta buscar activamente los obsoletos ni mantener un
// indice inverso -- se "limpian solos" al salir.
/******************************************************************/
struct collisions {
    double ct;    // tiempo de colision previsto
    int p1;       // particula 1
    int p2;       // particula 2
    int gen1;     // n_coll[p1] cuando se creo el evento
    int gen2;     // n_coll[p2] cuando se creo el evento
};

/* Min-heap incremental sobre struct collisions */
struct pqueue {
    struct collisions *data;
    int n;
    int capacity;
};

/* ciclo de vida */
void pqueue_init(struct pqueue *pq, int capacity_inicial);
void pqueue_free(struct pqueue *pq);

/* insertar un evento nuevo, O(log n) */
void pqueue_insert(struct pqueue *pq, struct collisions ev);

/* extraer el evento valido mas proximo, descartando obsoletos.
   Devuelve 1 y rellena *out si hay evento valido; 0 si cola vacia. */
int pqueue_pop_valid(struct pqueue *pq, const int *n_coll,
                     struct collisions *out);

/* utilidades internas (expuestas para tests) */
void pqueue_sift_up(struct pqueue *pq, int i);
void pqueue_sift_down_min(struct pqueue *pq, int i);

#endif
