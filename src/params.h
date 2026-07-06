#ifndef PARAMS_H
#define PARAMS_H

struct params {
    int    N;        // numero de discos
    double L;        // tamano de caja (PBC), debe ser >> 2a
    double a;        // radio del disco
    double m;        // masa
    double kappa;    // I = kappa * m * a^2  (0.5 => disco uniforme)
    double alpha;    // restitucion normal/perpendicular en colisiones, en [0,1]
    double beta;     // restitucion tangencial en colisiones, en [-1,1]
                     //   1: rugoso elastico | 0: rugoso disipativo | -1: liso
    double tau_a;    // torque activo constante (mismo signo en todos => quiral)
    double gamma_r;  // drag ROTACIONAL entre colisiones (0 => par puro)
    double gamma_t;  // drag TRASLACIONAL entre colisiones (0 => balistico)
    double t_max;    // tiempo fisico total a simular
    double t_save;   // intervalo entre diagnosticos
    unsigned seed;
};

void params_default(struct params *par);

#endif
