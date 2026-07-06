#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "params.h"
#include "particles.h"
#include "dynamics.h"
#include "pqueue_collisions.h"

static void schedule(struct pqueue *pq, Particles *p,
                     const struct params *par,
                     int *partner, int i, double t_now)
{
    double best_t=INFINITY; int best_j=-1;
    for (int k=0;k<p->N;k++){
        if (k==i) continue;
        double tc=predict_collision_time(p,i,k,t_now,par);
        if (tc<best_t){best_t=tc;best_j=k;}
    }
    partner[i]=best_j;
    if (best_j>=0){
        struct collisions ev;
        ev.ct=best_t;ev.p1=i;ev.p2=best_j;
        ev.gen1=p->n_coll[i];ev.gen2=p->n_coll[best_j];
        pqueue_insert(pq,ev);
    }
}

int main(void) {
    struct params par; params_default(&par);
    par.t_max   = 30.0;
    par.tau_a   = 0.0;   // sin torque: con solo friccion, energia debe decaer
    par.gamma_t = 0.5;
    par.gamma_r = 0.5;

    Particles p; particles_alloc(&p, par.N);
    srand(par.seed);

    int n_side=(int)ceil(sqrt((double)par.N));
    double spacing=par.L/n_side;
    int idx=0;
    for (int ix=0;ix<n_side&&idx<par.N;ix++)
        for (int iy=0;iy<n_side&&idx<par.N;iy++){
            p.x[idx]=(ix+0.5)*spacing; p.y[idx]=(iy+0.5)*spacing;
            p.vx[idx]=(double)rand()/RAND_MAX-0.5;
            p.vy[idx]=(double)rand()/RAND_MAX-0.5;
            p.omega[idx]=0.0; p.t_last[idx]=0.0; p.n_coll[idx]=0;
            idx++;
        }

    struct pqueue pq; pqueue_init(&pq,par.N);
    int *partner=malloc(par.N*sizeof(int));
    for (int i=0;i<par.N;i++) schedule(&pq,&p,&par,partner,i,0.0);

    double I=par.kappa*par.m*par.a*par.a;
    double t_checks[]={0.0,5.0,15.0,30.0}; int nc=4, nxt=0;
    double t_now=0.0; long n_proc=0; int n_nan=0;
    struct collisions ev;

    while (pqueue_pop_valid(&pq,p.n_coll,&ev)){
        t_now=ev.ct;
        if (t_now>par.t_max) break;

        while (nxt<nc && t_checks[nxt]<=t_now){
            double Ekin=0.0;
            for (int i=0;i<p.N;i++){
                double vx,vy;
                advance_velocity(&p,i,t_checks[nxt],&par,&vx,&vy);
                double w=advance_omega(&p,i,t_checks[nxt],&par);
                Ekin+=0.5*par.m*(vx*vx+vy*vy)+0.5*I*w*w;
                if (isnan(vx)||isnan(vy)||isnan(w)) n_nan++;
            }
            printf("t=%5.1f  Ekin_total=%.6f\n",t_checks[nxt],Ekin);
            nxt++;
        }

        apply_collision(&p,ev.p1,ev.p2,t_now,&par); n_proc++;
        schedule(&pq,&p,&par,partner,ev.p1,t_now);
        schedule(&pq,&p,&par,partner,ev.p2,t_now);
        for (int k=0;k<par.N;k++){
            if (k==ev.p1||k==ev.p2) continue;
            if (partner[k]==ev.p1||partner[k]==ev.p2)
                schedule(&pq,&p,&par,partner,k,t_now);
        }
    }

    printf("\ncolisiones: %ld  t_final: %g  NaN: %d\n",n_proc,t_now,n_nan);
    int ok=(n_nan==0);
    printf("%s\n", ok?"INTEGRACION CON FRICCION: TODO OK"
                     :"INTEGRACION CON FRICCION: HAY FALLOS");

    free(partner); pqueue_free(&pq); particles_free(&p);
    return ok ? 0 : 1;
}
