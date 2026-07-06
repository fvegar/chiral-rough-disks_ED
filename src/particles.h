#ifndef PARTICLES_H
#define PARTICLES_H

/******************************************************************/
// SoA (Structure of Arrays).
//
// Grupo "caliente" (x,y,vx,vy,t_last): tocado en CADA prediccion
// de colision, el bucle O(N) mas frecuente.
//
// Grupo "frio" (omega, n_coll): solo se toca cuando ocurre una
// colision real.
//
// El indice i es la identidad PERMANENTE de la particula: este
// array nunca se reordena, asi que particles.x[i] es siempre la
// particula i de principio a fin. No hace falta ningun hash.
/******************************************************************/
typedef struct {
    int N;

    /* --- grupo caliente --- */
    double *x, *y;      // posicion valida en t_last[i]
    double *vx, *vy;    // velocidad en t_last[i]
    double *t_last;     // instante al que x,y,vx,vy,omega son validos

    /* --- grupo frio --- */
    double *omega;      // velocidad angular en t_last[i]
    int    *n_coll;     // contador de colisiones (sello de invalidacion del heap)
} Particles;

void particles_alloc(Particles *p, int N);
void particles_free(Particles *p);

#endif
