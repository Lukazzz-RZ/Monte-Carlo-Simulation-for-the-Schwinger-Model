/* Independent local checks of the weight and observable implementation.
 * Not an equilibrium or Markov-chain validation. */
#include "Lattice.h"
double beta=10.0, m=0.25, theta=0.0, sign=1.0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr,"Check failed: %s (line %d)\n",#c,__LINE__); return 1; } } while (0)

static double log_weight(int p,double b,double th) {
    beta=b; theta=th; clear_lattice();
    return log(comp_weight(p));
}
int main(void) {
    /* Known modified Bessel I_n(1) values. */
    CHECK(fabs(besselmod(0,1.0)-1.2660658777520083)<1e-13);
    CHECK(fabs(besselmod(1,1.0)-0.5651591039924850)<1e-13);
    CHECK(fabs(besselmod(2,1.0)-0.1357476697670383)<1e-13);
    CHECK(fabs(besselmod(-2,1.0)-besselmod(2,1.0))<1e-15);
    init_moves(dx_p,dx_n,dt_p,dt_n);
    beta=10.0; theta=0.0; dimmer_start();
    CHECK(check_lattice());
    CHECK(fabs(measure_rho_d()-0.25)<1e-14);
    CHECK(measure_monomer_density()==0.0);
    CHECK(fabs(measure_q())<1e-14);
    monomer_start();
    CHECK(check_lattice());
    CHECK(measure_rho_d()==0.0);
    CHECK(fabs(measure_monomer_density()-1.0)<1e-14);
    double obs[N_OBS]; measure_all(obs);
    CHECK(fabs(obs[OBS_CHIRAL]-1.0/m)<1e-14);
    const double b=10.0, th=0.7*PI, h=1e-4;
    for(int p=-3;p<=3;++p) {
        double plus=log_weight(p,b,th+h), minus=log_weight(p,b,th-h);
        double dtheta=(plus-minus)/(2*h);
        plus=log_weight(p,b+h,th); minus=log_weight(p,b-h,th);
        double dbeta=(plus-minus)/(2*h);
        (void)log_weight(p,b,th);
        CHECK(fabs(local_q_exact(p)+dtheta)<1e-8);
        CHECK(fabs(local_U_p_exact(p)-dbeta)<1e-8);
        double w=log_weight(p,b,th);
        CHECK(fabs(w-log_weight(-p,b,-th))<1e-12);
    }
    puts("PASS: known Bessel values, exact starting states, weight derivatives and reflection symmetry.");
    return 0;
}
