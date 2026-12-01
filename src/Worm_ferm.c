#include "Lattice.h"

///////     DEBUG CONTROL     ///////////////////

bool WORM_DEBUG = false;

///////     WORM CONSTANTS     ///////////////////

enum { WORM_STOP = 91 };

///////     PROBABILITIES     ///////////////////

/**
 * Clamp a probability to the closed interval [0, 1].
 *
 * @param p Input probability.
 * @return Probability clamped to the permitted interval.
 */
double clamp_prob(double p)
{
    if (p < 0.0) {
        return 0.0;
    }

    if (p > 1.0) {
        return 1.0;
    }

    return p;
}

/**
 * Randomly select an unblocked site to start a worm.
 *
 * @param t0 temporal coordinate of the selected site.
 * @param x0 spatial coordinate of the selected site.
 * @return true if an available site exists, otherwise false.
 */
bool start_worm(int *t0, int *x0)
{
    int free_sites = 0;

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx; ++x) {
            if (!block[t][x]) {
                ++free_sites;
            }
        }
    }

    if (free_sites == 0) {
        return false;
    }

    const int target = rand_int(free_sites);
    int counter = 0;

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx; ++x) {
            if (block[t][x]) {
                continue;
            }

            if (counter == target) {
                *t0 = t;
                *x0 = x;
                return true;
            }

            ++counter;
        }
    }

    return false;
}

/**
 * Determine whether to use the open or closed worm sector.
 *
 * @param t0 temporal coordinate of the initial site.
 * @param x0 spatial coordinate of the initial site.
 * @param p_add Probability of adding a monomer.
 * @param p_remove Probability of removing a monomer.
 * @return true for an open worm, false for a closed worm.
 */
bool choose_worm_mode(int t0, int x0, double p_add, double p_remove)
{
    const double probability =
        (monomer[t0][x0] == 1) ? p_remove : p_add;

    return rand_double() < probability;
}

///////     LATTICE EXPLORATION     ///////////////////

/**
 * Identify available directions from the current site.
 *
 * @param t Current temporal coordinate.
 * @param x Current spatial coordinate.
 * @param next_dimmer Required state of the next link.
 * @param disponibles Available directions found.
 * @return Number of available directions.
 */
int explorar_vecinos(int t, int x, bool next_dimmer, int disponibles[4])
{
    int n_available = 0;

    if (dx_p[x] != 0 && !block[t][x + dx_p[x]]) {
        const int link = link_h[t][x];

        if (next_dimmer ? link == 0 : link == 2) {
            disponibles[n_available++] = 0;
        }
    }

    if (dx_n[x] != 0 && !block[t][x + dx_n[x]]) {
        const int link = link_h[t][x + dx_n[x]];

        if (next_dimmer ? link == 0 : link == 2) {
            disponibles[n_available++] = 1;
        }
    }

    if (dt_p[t] != 0 && !block[t + dt_p[t]][x]) {
        const int link = link_v[t][x];

        if (next_dimmer ? link == 0 : link == 2) {
            disponibles[n_available++] = 2;
        }
    }

    if (dt_n[t] != 0 && !block[t + dt_n[t]][x]) {
        const int link = link_v[t + dt_n[t]][x];

        if (next_dimmer ? link == 0 : link == 2) {
            disponibles[n_available++] = 3;
        }
    }

    if (WORM_DEBUG) {
        printf("\nVecinos disponibles: %d\n", n_available);
    }

    return n_available;
}

/**
 * Check whether an open worm may stop at the current site.
 *
 * @param worm_con_monomero Whether an open worm is running.
 * @param next_dimmer Required state of the next link.
 * @param t Current temporal coordinate.
 * @param x Current spatial coordinate.
 * @return true if closure is admissible, otherwise false.
 */
bool can_stop_mono(
    bool worm_con_monomero,
    bool next_dimmer,
    int t,
    int x
)
{
    if (!worm_con_monomero) {
        return false;
    }

    return (!next_dimmer && monomer[t][x] == 1) ||
           (next_dimmer && monomer[t][x] == 0);
}

/**
 * Attempt to close an open worm by modifying the site's monomer.
 *
 * @param t Current temporal coordinate.
 * @param x Current spatial coordinate.
 * @param p_add Probability of adding a monomer.
 * @param p_remove Probability of removing a monomer.
 * @return true if closure is accepted, otherwise false.
 */
bool try_to_stop(int t, int x, double p_add, double p_remove)
{
    const double random_value = rand_double();

    if (monomer[t][x] == 0) {
        if (random_value < p_add) {
            monomer[t][x] = 1;
            return true;
        }
    } else if (random_value < p_remove) {
        monomer[t][x] = 0;
        return true;
    }

    return false;
}

///////     WORM MOVEMENT     ///////////////////

/**
 * Move a worm endpoint and toggle the traversed link occupation.
 *
 * @param dir Movement direction.
 * @param t temporal coordinate of the endpoint.
 * @param x spatial coordinate of the endpoint.
 */
void move_worm(int dir, int *t, int *x)
{
    if (dir == 0) {
        link_h[*t][*x] = 2 - link_h[*t][*x];
        *x += dx_p[*x];
    } else if (dir == 1) {
        const int previous_x = *x + dx_n[*x];

        link_h[*t][previous_x] = 2 - link_h[*t][previous_x];
        *x = previous_x;
    } else if (dir == 2) {
        link_v[*t][*x] = 2 - link_v[*t][*x];
        *t += dt_p[*t];
    } else if (dir == 3) {
        const int previous_t = *t + dt_n[*t];

        link_v[previous_t][*x] = 2 - link_v[previous_t][*x];
        *t = previous_t;
    }
}

/**
 * Update the required link type after reaching a new site.
 *
 * @param next_dimmer Required state of the next link.
 * @param t Current temporal coordinate.
 * @param x Current spatial coordinate.
 */
void upd_current_path(bool *next_dimmer, int t, int x)
{
    if (monomer[t][x] == 1) {
        *next_dimmer = false;
    } else {
        *next_dimmer = !*next_dimmer;
    }
}

/**
 * Select an available direction or the option to stop the worm.
 *
 * @param n_dir Number of available directions.
 * @param disps Available directions.
 * @param can_stop Whether stopping may be selected.
 * @return Selected direction, WORM_STOP, or -1 if no moves remain.
 */
int worm_decision(int n_dir, int disps[4], bool can_stop)
{
    const int moves = can_stop ? n_dir + 1 : n_dir;

    if (moves == 0) {
        return -1;
    }

    const int decision = rand_int(moves);

    if (can_stop && decision == n_dir) {
        return WORM_STOP;
    }

    return disps[decision];
}

/**
 * Select which closed-worm endpoint to move.
 *
 * @param n_head Available head moves.
 * @param n_tail Available tail moves.
 * @return Zero for the head, one for the tail, or -1 if neither can move.
 */
int choose_end_to_move(int n_head, int n_tail)
{
    if (n_head > 0 && n_tail > 0) {
        return rand_int(2);
    }

    if (n_head > 0) {
        return 0;
    }

    if (n_tail > 0) {
        return 1;
    }

    return -1;
}

///////     OPEN WORM     ///////////////////

/**
 * Run an open worm connecting two monomer changes along an alternating link path.
 *
 * @param t0 Initial temporal coordinate.
 * @param x0 Initial spatial coordinate.
 * @param p_add Probability of adding a monomer.
 * @param p_remove Probability of removing a monomer.
 * @return true if the worm closes, false if blocked.
 */
bool run_open_worm(int t0, int x0, double p_add, double p_remove)
{
    int t = t0;
    int x = x0;
    int disps[4] = {0, 0, 0, 0};

    monomer[t0][x0] = 1 - monomer[t0][x0];

    bool next_dimmer = monomer[t0][x0] == 0;

    while (true) {
        const int n_dir =
            explorar_vecinos(t, x, next_dimmer, disps);

        const bool can_stop =
            can_stop_mono(true, next_dimmer, t, x);

        if (n_dir == 0 && !can_stop) {
            return false;
        }

        const int action =
            worm_decision(n_dir, disps, can_stop);

        if (action == WORM_STOP) {
            if (try_to_stop(t, x, p_add, p_remove)) {
                return true;
            }
        } else if (action >= 0 && action <= 3) {
            move_worm(action, &t, &x);
            upd_current_path(&next_dimmer, t, x);
        } else {
            return false;
        }
    }
}

///////     CLOSED WORM     ///////////////////

/**
 * Run a closed worm by moving the head and tail until they coincide again.
 *
 * @param t0 Initial temporal coordinate.
 * @param x0 Initial spatial coordinate.
 * @return true if the worm closes, false if both endpoints are blocked.
 */
bool run_closed_worm_head_tail(int t0, int x0)
{
    int head_t = t0;
    int head_x = x0;
    int tail_t = t0;
    int tail_x = x0;

    bool head_next_dimmer = false;
    bool tail_next_dimmer = false;

    int disps_head[4] = {0, 0, 0, 0};
    int disps_tail[4] = {0, 0, 0, 0};
    int step = 0;

    while (true) {
        const int n_head = explorar_vecinos(
            head_t,
            head_x,
            head_next_dimmer,
            disps_head
        );

        const int n_tail = explorar_vecinos(
            tail_t,
            tail_x,
            tail_next_dimmer,
            disps_tail
        );

        ++step;

        const int which_end =
            choose_end_to_move(n_head, n_tail);

        if (which_end < 0) {
            return false;
        }

        if (which_end == 0) {
            const int action =
                worm_decision(n_head, disps_head, false);

            if (action < 0 || action > 3) {
                return false;
            }

            move_worm(action, &head_t, &head_x);
            upd_current_path(
                &head_next_dimmer,
                head_t,
                head_x
            );
        } else {
            const int action =
                worm_decision(n_tail, disps_tail, false);

            if (action < 0 || action > 3) {
                return false;
            }

            move_worm(action, &tail_t, &tail_x);
            upd_current_path(
                &tail_next_dimmer,
                tail_t,
                tail_x
            );
        }

        if (head_t == tail_t &&
            head_x == tail_x &&
            step > 0) {
            if (WORM_DEBUG) {
                printf("Steps totales: %d\n", step);
            }

            return true;
        }
    }
}

///////     WORM EXECUTION     ///////////////////

/**
 * Choose a starting site and run an open or closed worm according to local occupation and fermion mass.
 *
 * @return true if the update completes successfully, otherwise false.
 */
bool run_worm(void)
{
    const double p_add =
        (m != 0.0) ? clamp_prob(2.0 * m) : 0.0;

    const double p_remove =
        (m != 0.0) ? clamp_prob(1.0 / (2.0 * m)) : 0.0;

    int t0;
    int x0;

    if (!start_worm(&t0, &x0)) {
        return false;
    }

    const bool worm_con_monomero =
        choose_worm_mode(t0, x0, p_add, p_remove);

    if (worm_con_monomero) {
        return run_open_worm(t0, x0, p_add, p_remove);
    }

    return run_closed_worm_head_tail(t0, x0);
}

