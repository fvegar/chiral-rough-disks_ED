#include "params.h"

void params_default(struct params *par) {
    par->N       = 400;
    par->L       = 40.0;
    par->a       = 0.5;
    par->m       = 1.0;
    par->kappa   = 0.5;
    par->alpha   = 1.0;
    par->beta    = 0.5;
    par->tau_a   = 1.0;
    par->gamma_r = 0.0;
    par->gamma_t = 0.0;
    par->t_max   = 50.0;
    par->t_save  = 0.5;
    par->seed    = 12345;
}
