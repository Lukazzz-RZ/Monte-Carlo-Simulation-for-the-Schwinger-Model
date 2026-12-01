#include "Lattice.h"

///////     LATTICE VARIABLES     ///////////////////

int link_h[Nt][Nx];
int link_v[Nt][Nx];
int plaquette[Nt][Nx];
int monomer[Nt][Nx];
bool fixed[Nt][Nx];
bool block[Nt][Nx];

///////     PRECOMPUTED VARIABLES     ///////////////////

double bessel_used_orders[NORDERS];
bool bessel_used[NORDERS];
double eta;
double eta_conj;
int dx_p[Nx];
int dx_n[Nx];
int dt_p[Nt];
int dt_n[Nt];

///////     NUMERICAL PARAMETERS     ///////////////////

enum { BESSEL_MAX_TERMS = 200 };
static const double BESSEL_TOLERANCE = 1e-64;

///////     PRECOMPUTATION     ///////////////////

/**
 * Initialize displacements to neighboring lattice sites.
 *
 * @param dx_plus Positive spatial displacements.
 * @param dx_minus Negative spatial displacements.
 * @param dt_plus Positive temporal displacements.
 * @param dt_minus Negative temporal displacements.
 */
void init_moves(int *dx_plus, int *dx_minus, int *dt_plus, int *dt_minus)
{
    for (int i = 0; i < Nx - 1; ++i) {
        dx_plus[i] = 1;
        dx_minus[i + 1] = -1;
    }

    dx_plus[Nx - 1] = -(Nx - 1) * (1 - CONTORNO_X);
    dx_minus[0] = (Nx - 1) * (1 - CONTORNO_X);

    for (int i = 0; i < Nt - 1; ++i) {
        dt_plus[i] = 1;
        dt_minus[i + 1] = -1;
    }

    dt_plus[Nt - 1] = -(Nt - 1);
    dt_minus[0] = Nt - 1;
}

/**
 * Evaluate the modified Bessel function of the first kind by its power series.
 *
 * @param n Integer function order.
 * @param x Real function argument.
 * @return Approximation of I_n(x).
 */
double besselmod(int n, double x)
{
    const int order = (n < 0) ? -n : n;
    const double half_x = x / 2.0;
    double term = pow(half_x, order) / tgamma(order + 1);
    double sum = term;

    for (int k = 1; k < BESSEL_MAX_TERMS; ++k) {
        term *= (half_x * half_x) / (k * (order + k));
        sum += term;

        if (fabs(term) < BESSEL_TOLERANCE) {
            break;
        }
    }

    return sum;
}

///////     CONFIGURATION INITIALIZATION     ///////////////////

/**
 * Reset lattice variables and precomputed tables; update beta- and theta-dependent factors.
 */
void clear_lattice(void)
{
    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx; ++x) {
            link_h[t][x] = 0;
            link_v[t][x] = 0;
            plaquette[t][x] = 0;
            monomer[t][x] = 0;
            fixed[t][x] = false;
            block[t][x] = false;
        }
    }

    for (int order = 0; order < NORDERS; ++order) {
        bessel_used_orders[order] = 0.0;
        bessel_used[order] = false;
    }

    eta = sqrt(beta / 2.0 - theta / (4.0 * PI));
    eta_conj = sqrt(beta / 2.0 + theta / (4.0 * PI));
}

/**
 * Insert an oriented elementary loop on a plaquette and update occupied sites.
 *
 * @param t0 temporal coordinate of the plaquette.
 * @param x0 spatial coordinate of the plaquette.
 * @param dir Loop orientation, +1 or -1.
 */
void set_loop_1x1(int t0, int x0, int dir)
{
    const int next_t = t0 + dt_p[t0];
    const int next_x = x0 + dx_p[x0];

    link_h[t0][x0] = dir;
    link_v[t0][next_x] = dir;
    link_h[next_t][x0] = -dir;
    link_v[t0][x0] = -dir;
    plaquette[t0][x0] += dir;

    block[t0][x0] = true;
    block[t0][next_x] = true;
    block[next_t][x0] = true;
    block[next_t][next_x] = true;

    monomer[t0][x0] = 0;
    monomer[t0][next_x] = 0;
    monomer[next_t][x0] = 0;
    monomer[next_t][next_x] = 0;
}

/**
 * Place vertical dimers along a spatial row.
 *
 * @param x0 Initial spatial coordinate.
 * @param t0 temporal coordinate of the row.
 * @param freq Spatial spacing between dimers.
 */
void set_vstrip_spatial(int x0, int t0, int freq)
{
    for (int i = 0; i < Nx / freq; ++i) {
        const int x = (x0 + freq * i) % Nx;
        link_v[t0][x] = 2;
    }
}

/**
 * Place horizontal dimers along a spatial row.
 *
 * @param x0 Initial spatial coordinate.
 * @param t0 temporal coordinate of the row.
 * @param freq Spatial spacing between dimers.
 */
void set_hstrip(int x0, int t0, int freq)
{
    for (int i = 0; i < Nx / freq; ++i) {
        const int x = (x0 + freq * i) % Nx;
        link_h[t0][x] = 2;
    }
}

/**
 * Initialize a configuration of horizontal dimers.
 */
void dimmer_start(void)
{
    clear_lattice();

    for (int t = 0; t < Nt; ++t) {
        set_hstrip(0, t, 2);
    }
}

/**
 * Initialize one monomer per site.
 */
void monomer_start(void)
{
    clear_lattice();

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx; ++x) {
            monomer[t][x] = 1;
        }
    }
}

