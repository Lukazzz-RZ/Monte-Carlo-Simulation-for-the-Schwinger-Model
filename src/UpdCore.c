#include "Lattice.h"

///////     DEBUG CONTROL     ///////////////////

bool WORMCORE_DEBUG = false;

///////     WEIGHTS AND METROPOLIS     ///////////////////

/**
 * Compute the weight for a plaquette occupation number.
 *
 * @param p Plaquette occupation number.
 * @return Plaquette weight.
 */
double comp_weight(int p)
{
    const int order = abs(p);
    const double bessel_argument = 2.0 * eta * eta_conj;

    if (!bessel_used[order]) {
        bessel_used_orders[order] = besselmod(p, bessel_argument);
        bessel_used[order] = true;
    }

    return pow(eta / eta_conj, p) * bessel_used_orders[order];
}

/**
 * Apply the Metropolis criterion to a change in plaquette occupation.
 *
 * @param p_ini Initial occupation.
 * @param p_fin Proposed occupation.
 * @return true if the proposal is accepted, otherwise false.
 */
bool strong_coup_metropolis(int p_ini, int p_fin)
{
    const double initial_weight = comp_weight(p_ini);
    const double final_weight = comp_weight(p_fin);
    const double ratio = final_weight / initial_weight;
    const double acceptance = (ratio < 1.0) ? ratio : 1.0;

    return rand_double() < acceptance;
}

/**
 * Apply the Metropolis criterion to two positive weights.
 *
 * @param p_ini Initial weight.
 * @param p_fin Proposed weight.
 * @return true if the proposal is accepted, otherwise false.
 */
bool metropolis(double p_ini, double p_fin)
{
    if (p_ini < 0.0 || p_fin <= 0.0) {
        return false;
    }

    if (p_ini <= 0.0 || p_fin >= p_ini) {
        return true;
    }

    return rand_double() < (p_fin / p_ini);
}

///////     PLAQUETTE SWEEP     ///////////////////

/**
 * Perform a complete sequential plaquette-update sweep.
 */
void plaquette_sweeep(void)
{
    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx - CONTORNO_X; ++x) {
            selected_plaq_update(t, x);
        }
    }
}

///////     MONTE CARLO STEP     ///////////////////

/**
 * Perform a Monte Carlo step: one plaquette sweep, max(1, V/10) worm attempts, and a second plaquette sweep.
 */
void monte_carlo_step(void)
{
    const int volume = Nt * Nx;
    const int worm_attempts =
        (volume / 10 > 0) ? volume / 10 : 1;

    plaquette_sweeep();

    for (int attempt = 0; attempt < worm_attempts; ++attempt) {
        run_worm();
    }

    plaquette_sweeep();
}

///////     THERMALIZATION     ///////////////////

/**
 * Thermalize using complete Monte Carlo steps and record the mean plaquette and dimer density every ten steps.
 *
 * @param n_steps Number of thermalization Monte Carlo steps.
 * @param spec Identifier used to save data.
 */
void thermalizate(int n_steps, const char *spec)
{
    printf("Thermalizing...\n");

    for (int step = 0; step < n_steps; ++step) {
        monte_carlo_step();

        if (step % 10 == 0) {
            const double plaquette_mean = measure_U_p();
            const double dimer_density = measure_rho_d();

            write_thermal(
                step,
                plaquette_mean,
                dimer_density,
                spec
            );
        }
    }

    printf("Thermalization completed.\n\n");
}

