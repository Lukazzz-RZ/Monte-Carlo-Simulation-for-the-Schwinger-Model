#include "Lattice.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

///////     PHYSICAL DIMENSIONS     ///////////////////

#define X_PHYS (Nx - CONTORNO_X)
#define VOLUME (Nt * X_PHYS)

///////     HELPER FUNCTIONS     ///////////////////

/**
 * Evaluate the modified Bessel function using a nonnegative order.
 *
 * @param n Integer function order.
 * @param x Real function argument.
 * @return Approximate value of I_n(x).
 */
double besselmod_safe(int n, double x)
{
    return besselmod(abs(n), x);
}

///////     DIMER DENSITY     ///////////////////

/**
 * Compute the mean density of horizontal and vertical dimers.
 *
 * @return Mean dimer density.
 */
double measure_rho_d(void)
{
    double count = 0.0;

    if (X_PHYS <= 0) {
        fprintf(
            stderr,
            "Error: invalid spatial volume in measure_rho_d\n"
        );
        return 0.0;
    }

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < X_PHYS; ++x) {
            if (link_h[t][x] == 2) {
                count += 1.0;
            }

            if (link_v[t][x] == 2) {
                count += 1.0;
            }
        }
    }

    return count / (2.0 * Nt * X_PHYS);
}

/**
 * Compute the square of the mean dimer density.
 *
 * @return Square of the mean dimer density.
 */
double measure_rho_d_sqr(void)
{
    const double rho_d = measure_rho_d();

    return rho_d * rho_d;
}

///////     TOPOLOGICAL DENSITY     ///////////////////

/**
 * Compute the exact local contribution to topological density.
 *
 * @param p Plaquette occupation number.
 * @return Local contribution to topological density.
 */
double local_q_exact(int p)
{
    const int order = abs(p);
    const double argument = 2.0 * eta * eta_conj;

    const double bessel = besselmod_safe(order, argument);
    const double bessel_minus = besselmod_safe(order - 1, argument);
    const double bessel_plus = besselmod_safe(order + 1, argument);

    if (bessel == 0.0) {
        fprintf(stderr, "Error: zero Bessel value in local_q_exact\n");
        return 0.0;
    }

    const double term_bessel =
        (1.0 / (8.0 * PI)) *
        (eta_conj / eta - eta / eta_conj) *
        (bessel_minus + bessel_plus) / bessel;

    const double term_occupation =
        ((double)p / (8.0 * PI)) *
        (
            1.0 / (eta * eta) +
            1.0 / (eta_conj * eta_conj)
        );

    return term_bessel + term_occupation;
}

/**
 * Compute the mean lattice topological density.
 *
 * @return Mean topological density.
 */
double measure_q(void)
{
    double q_sum = 0.0;

    if (VOLUME <= 0) {
        fprintf(stderr, "Error: invalid volume in measure_q\n");
        return 0.0;
    }

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < X_PHYS; ++x) {
            q_sum += local_q_exact(plaquette[t][x]);
        }
    }

    return q_sum / (double)VOLUME;
}

/**
 * Compute the square of the mean topological density.
 *
 * @return Square of the mean topological density.
 */
double measure_q_sqr(void)
{
    const double q = measure_q();

    return q * q;
}

///////     MEAN PLAQUETTE     ///////////////////

/**
 * Compute the exact local contribution to the mean plaquette.
 *
 * @param p Plaquette occupation number.
 * @return Local contribution to the mean plaquette.
 */
double local_U_p_exact(int p)
{
    const int order = abs(p);
    const double argument = 2.0 * eta * eta_conj;

    const double bessel = besselmod_safe(order, argument);
    const double bessel_minus = besselmod_safe(order - 1, argument);
    const double bessel_plus = besselmod_safe(order + 1, argument);

    if (bessel == 0.0) {
        fprintf(stderr, "Error: zero Bessel value in local_U_p_exact\n");
        return 0.0;
    }

    const double term_bessel =
        (beta / (4.0 * eta * eta_conj)) *
        (bessel_minus + bessel_plus) / bessel;

    const double term_occupation =
        0.25 * (double)p *
        (
            1.0 / (eta * eta) -
            1.0 / (eta_conj * eta_conj)
        );

    return term_bessel + term_occupation;
}

/**
 * Compute the mean plaquette over the lattice.
 *
 * @return Mean plaquette.
 */
double measure_U_p(void)
{
    double plaquette_sum = 0.0;

    if (VOLUME <= 0) {
        fprintf(stderr, "Error: invalid volume in measure_U_p\n");
        return 0.0;
    }

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < X_PHYS; ++x) {
            plaquette_sum += local_U_p_exact(plaquette[t][x]);
        }
    }

    return plaquette_sum / (double)VOLUME;
}

/**
 * Compute the square of the mean plaquette.
 *
 * @return Square of the mean plaquette.
 */
double measure_U_p_sqr(void)
{
    const double plaquette_mean = measure_U_p();

    return plaquette_mean * plaquette_mean;
}

///////     MONOMER DENSITY     ///////////////////

/**
 * Compute the mean monomer density.
 *
 * @return Mean monomer density.
 */
double measure_monomer_density(void)
{
    double count = 0.0;

    if (VOLUME <= 0) {
        fprintf(
            stderr,
            "Error: invalid volume in measure_monomer_density\n"
        );
        return 0.0;
    }

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < X_PHYS; ++x) {
            if (monomer[t][x] == 1) {
                count += 1.0;
            }
        }
    }

    return count / (double)VOLUME;
}

/**
 * Compute the square of the mean monomer density.
 *
 * @return Square of the mean monomer density.
 */
double measure_monomer_density_sqr(void)
{
    const double rho_m = measure_monomer_density();

    return rho_m * rho_m;
}

///////     OBSERVABLE MEASUREMENTS     ///////////////////

/**
 * Compute the principal observables and their squares for the current configuration.
 *
 * @param obs Output array indexed by OBS constants.
 */
void measure_all(double *obs)
{
    const double rho_d = measure_rho_d();
    const double q = measure_q();
    const double plaquette_mean = measure_U_p();
    const double rho_m = measure_monomer_density();

    double chiral = 0.0;

    if (m == 0.0) {
        fprintf(
            stderr,
            "Error: zero mass when computing the chiral condensate\n"
        );
    } else {
        chiral = rho_m / m;
    }

    obs[OBS_RHO_D] = rho_d;
    obs[OBS_RHO_D_SQR] = rho_d * rho_d;

    obs[OBS_Q] = q;
    obs[OBS_Q_SQR] = q * q;

    obs[OBS_U_P] = plaquette_mean;
    obs[OBS_U_P_SQR] = plaquette_mean * plaquette_mean;

    obs[OBS_RHO_M] = rho_m;
    obs[OBS_RHO_M_SQR] = rho_m * rho_m;

    obs[OBS_CHIRAL] = chiral;
    obs[OBS_CHIRAL_SQR] = chiral * chiral;
}

