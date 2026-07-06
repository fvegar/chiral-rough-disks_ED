#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "particles.h"
#include "params.h"

/******************************************************************/
// Disipacion lineal (tipo Stokes) entre colisiones:
//
//   I  domega/dt = tau_a - gamma_r * omega    (rotacional)
//   m  dv/dt     = -gamma_t * v               (traslacional)
//
// Ambas tienen solucion analitica exacta (relajacion exponencial),
// lo que permite resolver el tiempo de colision sin iterar -- ver
// comentario en predict_collision_time.
//
// omega relaja hacia tau_a/gamma_r (si gamma_r>0) o crece
// linealmente (si gamma_r=0, par puro).
// v relaja hacia cero (no hay fuerza activa traslacional en este
// modelo, solo friccion).
/******************************************************************/

/* omega(t_target) bajo torque activo + drag rotacional */
double advance_omega(const Particles *p, int i, double t_target,
                     const struct params *par);

/* v(t_target) bajo drag traslacional */
void advance_velocity(const Particles *p, int i, double t_target,
                      const struct params *par,
                      double *vx_out, double *vy_out);

/* posicion (x,y) en t_target, integrando la trayectoria amortiguada */
void advance_position(const Particles *p, int i, double t_target,
                      const struct params *par,
                      double *x_out, double *y_out);

/* tiempo previsto de colision entre i y j (INFINITY si no colisionan).
   Con gamma_t>0: cambio de variable s=S(dt) que convierte la ecuacion
   en cuadratica exacta -- sin iteracion. */
double predict_collision_time(const Particles *p, int i, int j,
                               double t_now, const struct params *par);

/* aplica la regla de colision rugosa en t_coll:
   actualiza x,y,vx,vy,omega,t_last,n_coll de ambas particulas.
   Coeficientes: alpha (restitucion normal), beta (tangencial). */
void apply_collision(Particles *p, int i, int j, double t_coll,
                     const struct params *par);

#endif
