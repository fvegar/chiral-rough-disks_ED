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

static double rand_normal(void) {
    double u1=(rand()+1.0)/((double)RAND_MAX+2.0);
    double u2=(rand()+1.0)/((double)RAND_MAX+2.0);
    return sqrt(-2.0*log(u1))*cos(2.0*M_PI*u2);
}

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
    par.tau_a   = 0.0;
    par.gamma_r = 0.0;
    par.gamma_t = 0.0;
    /* Eleccion de parametros: L < lambda_c (longitud critica de la
       inestabilidad de clustering, Goldhirsch-Zanetti 1993).
       Para discos 2D lisos inelasticos:
         lambda_c ~ l_mfp / sqrt(1-alpha^2)
       Al usar alpha -> 1 (inelasticidad suave), lambda_c -> infinito
       independientemente de la densidad, garantizando que el sistema
       permanece en el HCS (Homogeneous Cooling State) durante toda la
       simulacion y la ley de Haff vale sin restriccion de L.
       Con alpha=0.99: sqrt(1-alpha^2) ~ 0.14, lambda_c >> L para
       cualquier densidad razonable. */
    par.alpha   = 0.99;  // inelasticidad suave: lambda_c >> L garantizado
    par.beta    = -1.0;  // liso: acoplo rotacional nulo, Haff clasico
    par.N       = 400;
    par.L       = 40.0;  // densidad estandar: phi ~ 0.20
    par.t_max   = 150.0; // enfriamiento mas lento con alpha~1: tiempo mas largo
    par.t_save  = 1.0;

    Particles p; particles_alloc(&p, par.N);
    srand(par.seed);

    int n_side=(int)ceil(sqrt((double)par.N));
    double spacing=par.L/n_side;
    int idx=0;
    for (int ix=0;ix<n_side&&idx<par.N;ix++)
        for (int iy=0;iy<n_side&&idx<par.N;iy++){
            p.x[idx]=(ix+0.5)*spacing; p.y[idx]=(iy+0.5)*spacing;
            p.vx[idx]=rand_normal(); p.vy[idx]=rand_normal();
            p.omega[idx]=0; p.t_last[idx]=0; p.n_coll[idx]=0;
            idx++;
        }

    struct pqueue pq; pqueue_init(&pq,par.N);
    int *partner=malloc(par.N*sizeof(int));
    for (int i=0;i<par.N;i++) schedule(&pq,&p,&par,partner,i,0.0);

    int max_pts=(int)(par.t_max/par.t_save)+2;
    double *tt=malloc(max_pts*sizeof(double));
    double *yy=malloc(max_pts*sizeof(double)); /* y = 1/sqrt(T) */
    int npts=0;

    double t_now=0.0, next_save=0.0;
    struct collisions ev;
    while (pqueue_pop_valid(&pq,p.n_coll,&ev)){
        t_now=ev.ct;
        if (t_now>par.t_max) break;

        while (next_save<=t_now && next_save<=par.t_max){
            double Ekin=0.0;
            for (int i=0;i<p.N;i++)
                Ekin+=0.5*par.m*(p.vx[i]*p.vx[i]+p.vy[i]*p.vy[i]);
            double T=Ekin/p.N;
            if (T>1e-300 && npts<max_pts){tt[npts]=next_save;yy[npts]=1.0/sqrt(T);npts++;}
            next_save+=par.t_save;
        }

        apply_collision(&p,ev.p1,ev.p2,t_now,&par);
        schedule(&pq,&p,&par,partner,ev.p1,t_now);
        schedule(&pq,&p,&par,partner,ev.p2,t_now);
        for (int k=0;k<par.N;k++){
            if (k==ev.p1||k==ev.p2) continue;
            if (partner[k]==ev.p1||partner[k]==ev.p2)
                schedule(&pq,&p,&par,partner,k,t_now);
        }
    }

    /* regresion lineal de 1/sqrt(T) vs t (descartamos transitorio t<2) */
    double sx=0,sy=0,sxx=0,sxy=0,syy=0; int n=0;
    for (int k=0;k<npts;k++){
        if (tt[k]<2.0) continue;
        sx+=tt[k];sy+=yy[k];sxx+=tt[k]*tt[k];sxy+=tt[k]*yy[k];syy+=yy[k]*yy[k];n++;
    }
    double b=(n*sxy-sx*sy)/(n*sxx-sx*sx);
    double a=(sy-b*sx)/n;
    double ss_res=0,ss_tot=0,ymean=sy/n;
    for (int k=0;k<npts;k++){
        if (tt[k]<2.0) continue;
        double res=yy[k]-(a+b*tt[k]); ss_res+=res*res;
        ss_tot+=(yy[k]-ymean)*(yy[k]-ymean);
    }
    double R2=1.0-ss_res/ss_tot;

    printf("ajuste lineal de 1/sqrt(T) vs t (%d puntos, t>=2.0):\n",n);
    printf("  pendiente b = %.6f  (debe ser > 0)\n",b);
    printf("  R^2 = %.6f  (debe ser ~1 => ley de Haff)\n",R2);

    printf("\nT(t) en algunos instantes:\n");
    int step=npts/8>0?npts/8:1;
    for (int k=0;k<npts;k+=step)
        printf("  t=%6.2f  T=%.6f\n",tt[k],1.0/(yy[k]*yy[k]));

    int ok=(b>0.0)&&(R2>0.99);
    printf("\n%s\n", ok?"LEY DE HAFF: CONFIRMADA":"LEY DE HAFF: NO REPRODUCIDA");

    free(tt);free(yy);free(partner);
    pqueue_free(&pq);particles_free(&p);
    return ok?0:1;
}
