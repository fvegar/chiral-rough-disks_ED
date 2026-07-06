#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "particles.h"
#include "params.h"
#include "dynamics.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define TOL 1e-9

static double total_KE(const Particles *p, int i, int j,
                        const struct params *par) {
    double I = par->kappa * par->m * par->a * par->a;
    return 0.5*par->m*(p->vx[i]*p->vx[i]+p->vy[i]*p->vy[i])
         + 0.5*par->m*(p->vx[j]*p->vx[j]+p->vy[j]*p->vy[j])
         + 0.5*I*p->omega[i]*p->omega[i]
         + 0.5*I*p->omega[j]*p->omega[j];
}

static double total_Lz(const Particles *p, int i, int j,
                        const struct params *par) {
    double I = par->kappa * par->m * par->a * par->a;
    return par->m*(p->x[i]*p->vy[i]-p->y[i]*p->vx[i])
         + par->m*(p->x[j]*p->vy[j]-p->y[j]*p->vx[j])
         + I*(p->omega[i]+p->omega[j]);
}

/* TEST 1: conservacion en colisiones binarias */
static int test_conservation_batch(double alpha, double beta,
                                    int n_trials, int exact_energy)
{
    struct params par;
    params_default(&par);
    par.alpha = alpha; par.beta = beta; par.L = 1000.0;

    int ok_count = 0;
    double max_dp=0, max_dLz=0, max_dE=-1e300, min_dE=1e300;

    for (int trial = 0; trial < n_trials; trial++) {
        srand(5000u + (unsigned)trial);
        Particles p; particles_alloc(&p, 2);

        double theta = 2.0*M_PI*((double)rand()/RAND_MAX);
        double sigma = 2.0*par.a;
        p.x[0]=0; p.y[0]=0; p.t_last[0]=0; p.n_coll[0]=0;
        p.x[1]=sigma*cos(theta); p.y[1]=sigma*sin(theta);
        p.t_last[1]=0; p.n_coll[1]=0;
        for (int k=0;k<2;k++) {
            p.vx[k]   = -2.0+4.0*((double)rand()/RAND_MAX);
            p.vy[k]   = -2.0+4.0*((double)rand()/RAND_MAX);
            p.omega[k]= -2.0+4.0*((double)rand()/RAND_MAX);
        }

        double px0=par.m*(p.vx[0]+p.vx[1]), py0=par.m*(p.vy[0]+p.vy[1]);
        double Lz0=total_Lz(&p,0,1,&par), KE0=total_KE(&p,0,1,&par);

        apply_collision(&p,0,1,0.0,&par);

        double px1=par.m*(p.vx[0]+p.vx[1]), py1=par.m*(p.vy[0]+p.vy[1]);
        double Lz1=total_Lz(&p,0,1,&par), KE1=total_KE(&p,0,1,&par);

        double dpx=fabs(px1-px0), dpy=fabs(py1-py0);
        double dLz=fabs(Lz1-Lz0), dE=KE1-KE0;

        if (dpx>max_dp) max_dp=dpx; if (dpy>max_dp) max_dp=dpy;
        if (dLz>max_dLz) max_dLz=dLz;
        if (dE>max_dE) max_dE=dE; if (dE<min_dE) min_dE=dE;

        int ok = (dpx<TOL)&&(dpy<TOL)&&(dLz<TOL)
                 &&(exact_energy ? fabs(dE)<TOL : dE<TOL);
        if (ok) ok_count++;
        particles_free(&p);
    }

    printf("  alpha=%.2f beta=%.2f%s: %d/%d OK | "
           "max|dp|=%.2e max|dLz|=%.2e dE en [%.2e,%.2e]\n",
           alpha, beta, exact_energy?" (elastica)":"            ",
           ok_count, n_trials, max_dp, max_dLz, min_dE, max_dE);
    return ok_count == n_trials;
}

/* TEST 2: prediccion basica sin friccion */
static int test_predict_basic(void) {
    printf("--- prediccion de colision: casos basicos (sin friccion) ---\n");
    struct params par; params_default(&par);
    par.a=0.5; par.L=1000.0;
    Particles p; particles_alloc(&p,2);
    for (int k=0;k<2;k++){p.omega[k]=0;p.t_last[k]=0;p.n_coll[k]=0;}
    int ok=1;

    p.x[0]=0;p.y[0]=0;p.vx[0]=1;p.vy[0]=0;
    p.x[1]=10;p.y[1]=0;p.vx[1]=-1;p.vy[1]=0;
    double tc=predict_collision_time(&p,0,1,0.0,&par);
    if (fabs(tc-4.5)>1e-9){printf("  FALLO caso frontal: tc=%.6f\n",tc);ok=0;}
    else printf("  caso frontal: tc=%.6f (OK)\n",tc);

    p.x[0]=0;p.vx[0]=-1;p.x[1]=10;p.vx[1]=1;
    tc=predict_collision_time(&p,0,1,0.0,&par);
    if (!isinf(tc)){printf("  FALLO alejandose: tc=%.6f\n",tc);ok=0;}
    else printf("  caso alejandose: tc=INFINITY (OK)\n");

    p.x[0]=0;p.y[0]=0;p.vx[0]=1;p.vy[0]=0;
    p.x[1]=0;p.y[1]=5;p.vx[1]=1;p.vy[1]=0;
    tc=predict_collision_time(&p,0,1,0.0,&par);
    if (!isinf(tc)){printf("  FALLO paralelo: tc=%.6f\n",tc);ok=0;}
    else printf("  caso paralelo: tc=INFINITY (OK)\n");

    printf("  %s\n\n", ok?"OK":"FALLA");
    particles_free(&p); return ok;
}

/* TEST 3: advance_velocity/position vs RK4 independiente */
static int test_drag_single(void) {
    printf("--- decaimiento bajo friccion traslacional (analitico vs RK4) ---\n");
    struct params par; params_default(&par);
    par.m=1.0; par.gamma_t=0.7;
    double rate_t=par.gamma_t/par.m;
    Particles p; particles_alloc(&p,1);
    p.x[0]=0;p.y[0]=0;p.vx[0]=3.0;p.vy[0]=-1.5;
    p.t_last[0]=0;p.omega[0]=0;p.n_coll[0]=0;

    double t_target=2.3; int nsteps=200000; double dt=t_target/nsteps;
    double vx=p.vx[0],vy=p.vy[0],x=0.0,y=0.0;
    for (int s=0;s<nsteps;s++){
        double k1v=-rate_t*vx; double k1x=vx;
        double k2v=-rate_t*(vx+0.5*dt*k1v); double k2x=vx+0.5*dt*k1v;
        double k3v=-rate_t*(vx+0.5*dt*k2v); double k3x=vx+0.5*dt*k2v;
        double k4v=-rate_t*(vx+dt*k3v);     double k4x=vx+dt*k3v;
        double vnx=vx+(dt/6.0)*(k1v+2*k2v+2*k3v+k4v);
        double xnx=x +(dt/6.0)*(k1x+2*k2x+2*k3x+k4x);
        double k1vy=-rate_t*vy; double k1y=vy;
        double k2vy=-rate_t*(vy+0.5*dt*k1vy); double k2y=vy+0.5*dt*k1vy;
        double k3vy=-rate_t*(vy+0.5*dt*k2vy); double k3y=vy+0.5*dt*k2vy;
        double k4vy=-rate_t*(vy+dt*k3vy);     double k4y=vy+dt*k3vy;
        double vny=vy+(dt/6.0)*(k1vy+2*k2vy+2*k3vy+k4vy);
        double yny=y +(dt/6.0)*(k1y+2*k2y+2*k3y+k4y);
        vx=vnx;x=xnx;vy=vny;y=yny;
    }
    double vxa,vya,xa,ya;
    advance_velocity(&p,0,t_target,&par,&vxa,&vya);
    advance_position(&p,0,t_target,&par,&xa,&ya);
    double ev=sqrt((vxa-vx)*(vxa-vx)+(vya-vy)*(vya-vy));
    double ex=sqrt((xa-x)*(xa-x)+(ya-y)*(ya-y));
    printf("  v: err=%.2e  x: err=%.2e\n",ev,ex);
    int ok=(ev<1e-6)&&(ex<1e-6);
    printf("  %s\n\n", ok?"OK":"FALLA");
    particles_free(&p); return ok;
}

static double dist_at(const Particles *p,int i,int j,double t,
                       const struct params *par){
    double xi,yi,xj,yj;
    advance_position(p,i,t,par,&xi,&yi);
    advance_position(p,j,t,par,&xj,&yj);
    double dx=xj-xi,dy=yj-yi;
    return sqrt(dx*dx+dy*dy);
}

/* TEST 4: prediccion con friccion vs biseccion independiente */
static int test_predict_with_drag(void) {
    printf("--- prediccion de colision CON friccion traslacional ---\n");
    struct params par; params_default(&par);
    par.a=0.5;par.L=1000.0;par.m=1.0;par.gamma_t=0.1;
    Particles p; particles_alloc(&p,2);
    for (int k=0;k<2;k++){p.omega[k]=0;p.t_last[k]=0;p.n_coll[k]=0;}
    p.x[0]=0;p.y[0]=0;p.vx[0]=1;p.vy[0]=0;
    p.x[1]=3.0;p.y[1]=0;p.vx[1]=-1;p.vy[1]=0;

    double tc=predict_collision_time(&p,0,1,0.0,&par);
    int ok=1;
    if (isinf(tc)){printf("  FALLO: deberian colisionar\n");ok=0;}
    else {
        double sigma=2.0*par.a;
        double rate_t=par.gamma_t/par.m;
        double Dr0=3.0,Dv0=-2.0;
        double S_zero=-Dr0/Dv0;
        double S_hi=0.95*S_zero;
        double hi=-log1p(-rate_t*S_hi)/rate_t;
        double lo=0.0;
        for (int it=0;it<200;it++){
            double mid=0.5*(lo+hi);
            if (dist_at(&p,0,1,mid,&par)>sigma) lo=mid; else hi=mid;
        }
        double tc_num=0.5*(lo+hi);
        double err=fabs(tc-tc_num);
        printf("  analitico=%.8f  biseccion=%.8f  err=%.2e\n",tc,tc_num,err);
        if (err>1e-6){printf("  FALLO\n");ok=0;}
    }
    printf("  %s\n\n",ok?"OK":"FALLA");
    particles_free(&p); return ok;
}

/* TEST 5: friccion fuerte impide colision */
static int test_drag_prevents(void) {
    printf("--- friccion fuerte: no colisionan ---\n");
    struct params par; params_default(&par);
    par.a=0.5;par.L=1000.0;par.m=1.0;par.gamma_t=1.0;
    Particles p; particles_alloc(&p,2);
    for (int k=0;k<2;k++){p.omega[k]=0;p.t_last[k]=0;p.n_coll[k]=0;}
    p.x[0]=0;p.y[0]=0;p.vx[0]=1;p.vy[0]=0;
    p.x[1]=6.0;p.y[1]=0;p.vx[1]=-1;p.vy[1]=0;

    double tc=predict_collision_time(&p,0,1,0.0,&par);
    int ok=isinf(tc);
    printf("  tc=%s  dist_asintotica=%.4f  sigma=%.2f\n",
           isinf(tc)?"INFINITY":"FINITO",
           dist_at(&p,0,1,500.0,&par), 2.0*par.a);
    printf("  %s\n\n",ok?"OK":"FALLA");
    particles_free(&p); return ok;
}

int main(void) {
    int ok=1;
    ok &= test_predict_basic();

    printf("--- conservacion en colisiones (200 casos aleatorios cada uno) ---\n");
    ok &= test_conservation_batch(1.0,  1.0, 200, 1);
    ok &= test_conservation_batch(1.0,  0.3, 200, 0);
    ok &= test_conservation_batch(0.8,  1.0, 200, 0);
    ok &= test_conservation_batch(0.6, -0.5, 200, 0);
    ok &= test_conservation_batch(1.0, -1.0, 200, 1);
    printf("\n");

    ok &= test_drag_single();
    ok &= test_predict_with_drag();
    ok &= test_drag_prevents();

    printf("=== RESULTADO GLOBAL: %s ===\n", ok?"TODO OK":"HAY FALLOS");
    return ok ? 0 : 1;
}
