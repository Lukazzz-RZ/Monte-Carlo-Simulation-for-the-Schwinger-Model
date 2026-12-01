#include "Lattice.h"

///////     RANDOM NUMBER GENERATION     ///////////////////

/* PCG-XSH-RR 32 with a fixed odd stream increment. All arithmetic is
 * explicitly unsigned. The seed can be supplied from the command line.
 * Reference: https://www.pcg-random.org/ */
static uint64_t rng_state;
static uint32_t rng_next(void)
{
    const uint64_t old = rng_state;
    rng_state = old * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    const uint32_t x = (uint32_t)(((old >> 18u) ^ old) >> 27u);
    const uint32_t r = (uint32_t)(old >> 59u);
    return (x >> r) | (x << ((0u - r) & 31u));
}
void seed_rng(uint64_t seed)
{
    rng_state = 0;
    (void)rng_next();
    rng_state += seed;
    (void)rng_next();
}
double rand_double(void)
{
    /* Strictly between zero and one, including for log(u). */
    return ((double)rng_next() + 0.5) / 4294967296.0;
}
int rand_int(int N)
{
    if (N <= 0) {
        fprintf(stderr, "Invalid random integer bound\n");
        abort();
    }
    const uint32_t bound = (uint32_t)N;
    const uint32_t threshold = (0u - bound) % bound;
    uint32_t r;
    do { r = rng_next(); } while (r < threshold);
    return (int)(r % bound);
}

///////     LATTICE VALIDATION     ///////////////////

/**
 * Check the fermion saturation constraint at a site.
 *
 * @param t temporal coordinate of the site.
 * @param x spatial coordinate of the site.
 * @return true if the site satisfies the constraint, otherwise false.
 */
bool check_site(int t, int x)
{
    int connections = 0;

    if (dt_n[t] != 0) {
        const int previous_t = t + dt_n[t];

        connections += abs(link_v[previous_t][x]);
    }

    if (dx_n[x] != 0) {
        const int previous_x = x + dx_n[x];

        connections += abs(link_h[t][previous_x]);
    }

    connections += abs(link_h[t][x]);
    connections += abs(link_v[t][x]);

    if (monomer[t][x] == 1) {
        return connections == 0;
    }

    return connections == 2;
}

/**
 * Check local compatibility between plaquette occupations and oriented links.
 *
 * @param t temporal coordinate of the plaquette.
 * @param x spatial coordinate of the plaquette.
 * @return true if the flux constraint holds, otherwise false.
 */
bool check_plaq(int t, int x)
{
    if (dt_n[t] == 0 || dx_n[x] == 0) {
        return true;
    }

    const int current_p = plaquette[t][x];
    const int previous_t_p = plaquette[t + dt_n[t]][x];
    const int previous_x_p = plaquette[t][x + dx_n[x]];

    const int horizontal_link =
        (link_h[t][x] != 2) ? link_h[t][x] : 0;

    const int vertical_link =
        (link_v[t][x] != 2) ? link_v[t][x] : 0;

    return current_p - previous_t_p == horizontal_link &&
           previous_x_p - current_p == vertical_link;
}

/**
 * Check local saturation and flux constraints across the lattice.
 *
 * @return true if the configuration is valid, otherwise false.
 */
bool check_lattice(void)
{
    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx - CONTORNO_X; ++x) {
            if (!check_site(t, x) || !check_plaq(t, x)) {
                show_lattice();

                printf(
                    "Saturation constraint failed at t: %d, x: %d\n",
                    t,
                    x
                );


                return false;
            }
        }
    }

    return true;
}

///////     LOOP CONNECTIVITY     ///////////////////

/**
 * Check whether two links belong to the same oriented loop.
 *
 * @param t1 temporal coordinate of the first link.
 * @param x1 spatial coordinate of the first link.
 * @param h1 Whether the first link is horizontal.
 * @param t2 temporal coordinate of the second link.
 * @param x2 spatial coordinate of the second link.
 * @param h2 Whether the second link is horizontal.
 * @return true if both links belong to the same loop, otherwise false.
 */
bool same_loop(
    int t1,
    int x1,
    bool h1,
    int t2,
    int x2,
    bool h2
)
{
    int current_t = t1;
    int current_x = x1;

    if (link_h[current_t][current_x] == 1) {
        current_x = (current_x + 1) % Nx;
    } else if (link_v[(current_t - 1 + Nt) % Nt][current_x] == -1) {
        current_t = (current_t - 1 + Nt) % Nt;
    } else if (link_h[current_t][(current_x - 1 + Nx) % Nx] == -1) {
        current_x = (current_x - 1 + Nx) % Nx;
    } else if (link_v[current_t][current_x] == 1) {
        current_t = (current_t + 1) % Nt;
    }

    for (int step = 0; step < 2 * Nt * Nx; ++step) {
        if (h2) {
            if (link_h[current_t][current_x] == link_h[t2][x2]) {
                return true;
            }
        } else if (link_v[current_t][current_x] == link_v[t2][x2]) {
            return true;
        }

        if (h1) {
            if (link_h[current_t][current_x] == link_h[t1][x1]) {
                return false;
            }
        } else if (link_v[current_t][current_x] == link_v[t1][x1]) {
            return false;
        }

        if (link_h[current_t][current_x] == 1) {
            current_x = (current_x + 1) % Nx;
        } else if (
            link_v[(current_t - 1 + Nt) % Nt][current_x] == -1
        ) {
            current_t = (current_t - 1 + Nt) % Nt;
        } else if (
            link_h[current_t][(current_x - 1 + Nx) % Nx] == -1
        ) {
            current_x = (current_x - 1 + Nx) % Nx;
        } else if (link_v[current_t][current_x] == 1) {
            current_t = (current_t + 1) % Nt;
        }
    }

    return false;
}

/**
 * Check whether two plaquettes are connected by the same loop or an oriented line crossing the lattice.
 *
 * @param t1 temporal coordinate of the first plaquette.
 * @param x1 spatial coordinate of the first plaquette.
 * @param t2 temporal coordinate of the second plaquette.
 * @param x2 spatial coordinate of the second plaquette.
 * @param h Whether to check the horizontal direction.
 * @return true if the plaquettes are connected, otherwise false.
 */
bool plaq_related(
    int t1,
    int x1,
    int t2,
    int x2,
    bool h
)
{
    if (same_loop(t1, x1, h, t2, x2, h)) {
        return true;
    }

    if (h) {
        for (int offset = 0; offset < Nx; ++offset) {
            const int first_link = link_h[t1][(x1 + offset) % Nx];
            const int second_link = link_h[t2][(x2 + offset) % Nx];

            if (first_link == 2 || first_link == 0) {
                return false;
            }

            if (second_link == 2 || second_link == 0) {
                return false;
            }
        }
    } else {
        for (int offset = 0; offset < Nt; ++offset) {
            const int first_link = link_v[(t1 + offset) % Nt][x1];
            const int second_link = link_v[(t2 + offset) % Nt][x2];

            if (first_link == 2 || first_link == 0) {
                return false;
            }

            if (second_link == 2 || second_link == 0) {
                return false;
            }
        }
    }

    return true;
}

