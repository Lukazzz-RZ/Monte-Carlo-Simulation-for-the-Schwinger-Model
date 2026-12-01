#pragma once

#define _CRT_SECURE_NO_WARNINGS

///////     LIBRARIES     ///////////////////

#include <stdbool.h>
#include <stdint.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#ifdef _WIN32
#include <direct.h>
#include <windows.h>

#define popen _popen
#define pclose _pclose
#define MAKE_DIR(path) _mkdir(path)
#else
#include <sys/stat.h>
#define MAKE_DIR(path) mkdir(path, 0777)
#endif

///////     LATTICE PARAMETERS     ///////////////////

#ifndef Nx
#define Nx 10
#endif
#ifndef Nt
#define Nt 10
#endif
#define CONTORNO_X 0
#define NORDERS 100

///////     NUMERICAL CONSTANTS     ///////////////////

#define PI 3.14159265358979323846264338327950288419716939937510
#define N_OBS 10

///////     DATA TYPES     ///////////////////

typedef struct {
    double value;
    double error;
} medida;

enum {
    OBS_RHO_D = 0,
    OBS_RHO_D_SQR,
    OBS_Q,
    OBS_Q_SQR,
    OBS_U_P,
    OBS_U_P_SQR,
    OBS_RHO_M,
    OBS_RHO_M_SQR,
    OBS_CHIRAL,
    OBS_CHIRAL_SQR
};

///////     GLOBAL PARAMETERS     ///////////////////

extern double beta;
extern double m;
extern double theta;
extern double eta;
extern double eta_conj;
extern double sign;

extern int K;

extern bool WORM_DEBUG;
extern bool WORMCORE_DEBUG;

///////     LATTICE VARIABLES     ///////////////////

extern int link_h[Nt][Nx];
extern int link_v[Nt][Nx];
extern int plaquette[Nt][Nx];
extern int monomer[Nt][Nx];

extern bool block[Nt][Nx];
extern bool fixed[Nt][Nx];

///////     PRECOMPUTED VARIABLES     ///////////////////

extern double bessel_used_orders[NORDERS];
extern bool bessel_used[NORDERS];

extern int dx_p[Nx];
extern int dx_n[Nx];
extern int dt_p[Nt];
extern int dt_n[Nt];

///////     INITIALIZATION AND PRECOMPUTATION     ///////////////////

/**
 * Initialize displacements between neighboring sites.
 */
void init_moves(
    int *dx_plus,
    int *dx_minus,
    int *dt_plus,
    int *dt_minus
);

/**
 * Reset the lattice and update precomputed factors.
 */
void clear_lattice(void);

double besselmod(int n, double x);
void set_loop_1x1(int t0, int x0, int dir);
void set_vstrip_spatial(int x0, int t0, int freq);
void set_hstrip(int x0, int t0, int freq);
void dimmer_start(void);
void monomer_start(void);

///////     UPDATE CORE     ///////////////////

double comp_weight(int p);
bool strong_coup_metropolis(int p_ini, int p_fin);
bool metropolis(double p_ini, double p_fin);
void plaquette_sweeep(void);

/**
 * Perform one complete Monte Carlo step.
 */
void monte_carlo_step(void);

/**
 * Thermalize the configuration using complete Monte Carlo steps.
 */
void thermalizate(int n_steps, const char *spec);

///////     PLAQUETTE UPDATES     ///////////////////

bool paralel_dimmers_1x1(int t0, int x0, int links[4]);
bool antiparalel_links(int t0, int x0, int links[4]);
bool c_config(int t0, int x0, int links[4]);
bool flip_corner(int t0, int x0, int links[4]);
bool global_jump(void);
bool selected_plaq_update(int t0, int x0);

/**
 * Select a random plaquette and attempt an update.
 */
bool plaq_update(void);

///////     WORM UPDATES     ///////////////////

double clamp_prob(double p);
bool start_worm(int *t0, int *x0);
bool choose_worm_mode(
    int t0,
    int x0,
    double p_add,
    double p_remove
);
int explorar_vecinos(
    int t,
    int x,
    bool next_dimmer,
    int disponibles[4]
);
bool can_stop_mono(
    bool worm_con_monomero,
    bool next_dimmer,
    int t,
    int x
);
bool try_to_stop(
    int t,
    int x,
    double p_add,
    double p_remove
);
void move_worm(int dir, int *t, int *x);
void upd_current_path(bool *next_dimmer, int t, int x);
int worm_decision(int n_dir, int disps[4], bool can_stop);
int choose_end_to_move(int n_head, int n_tail);
bool run_open_worm(
    int t0,
    int x0,
    double p_add,
    double p_remove
);
bool run_closed_worm_head_tail(int t0, int x0);

/**
 * Perform an open or closed worm update.
 */
bool run_worm(void);

///////     MEASUREMENTS     ///////////////////

double besselmod_safe(int n, double x);

double measure_rho_d(void);
double measure_rho_d_sqr(void);

double local_q_exact(int p);
double measure_q(void);
double measure_q_sqr(void);

double local_U_p_exact(int p);
double measure_U_p(void);
double measure_U_p_sqr(void);

double measure_monomer_density(void);
double measure_monomer_density_sqr(void);

/**
 * Compute the main observables of the current configuration.
 */
void measure_all(double *obs);

///////     VISUALIZATION AND OUTPUT     ///////////////////

void show_lattice(void);
void show_probs(void);

/**
 * Write configuration observables to a text file.
 */
void write_results(
    bool overwrite,
    double *obs,
    int n_obs,
    const char *spec
);

void write_thermal(
    int step,
    double U_p,
    double rho_d,
    const char *spec
);

void plot_thermal(const char *spec);
void plot_obs(const char *spec);

///////     HELPER FUNCTIONS     ///////////////////

void seed_rng(uint64_t seed);
double rand_double(void);
int rand_int(int N);

bool check_site(int t, int x);
bool check_plaq(int t, int x);

/**
 * Check fermion saturation and local flux conservation.
 */
bool check_lattice(void);

bool same_loop(
    int t1,
    int x1,
    bool h1,
    int t2,
    int x2,
    bool h2
);

bool plaq_related(
    int t1,
    int x1,
    int t2,
    int x2,
    bool h
);

