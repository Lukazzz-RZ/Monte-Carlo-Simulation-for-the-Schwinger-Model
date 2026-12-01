#include "Lattice.h"

#include <errno.h>
#include <string.h>
#include <inttypes.h>

#ifndef _WIN32
#include <sys/stat.h>
#include <sys/types.h>
#endif

///////     GLOBAL PARAMETERS     ///////////////////

double beta = 10.0;
double m = 0.0;
double theta = 0.0;
double sign = 1.0;

///////     SIMULATION PARAMETERS     ///////////////////

static long N_THERMALIZATION = 100000L;
static long N_MEASUREMENTS = 50176L;
static int STEPS_BETWEEN_MEASUREMENTS = 10;
static const int JACKKNIFE_BLOCK_SIZE = 256;
static uint64_t run_seed;
static long PROGRESS_EVERY = 4096L;

static const double THETA_OVER_PI_VALUES[] = {
    0.00,
    0.25,
    0.50,
    0.75,
    1.00,
    1.25,
    1.50,
    1.75,
    2.00
};

static const double MASS_OVER_G_VALUES[] = {
    1.00
};

static const char *OBSERVABLE_NAMES[N_OBS] = {
    "rho_d",
    "rho_d_sqr",
    "q",
    "q_sqr",
    "U_p",
    "U_p_sqr",
    "rho_m",
    "rho_m_sqr",
    "chiral",
    "chiral_sqr"
};

///////     HELPER FUNCTIONS     ///////////////////

/**
 * Return the number of elements in a static array.
 */
#define ARRAY_SIZE(array) (sizeof(array) / sizeof((array)[0]))

/**
 * Create the results directory if necessary.
 *
 * @return true if the directory is available, otherwise false.
 */
static bool create_results_directory(void)
{
#ifdef _WIN32
    const int status = _mkdir("Results");
#else
    const int status = mkdir("Results", 0777);
#endif

    if (status == 0 || errno == EEXIST) {
        return true;
    }

    perror("Results");
    return false;
}

/**
 * Replace unwanted characters in a file label.
 *
 * @param text String to modify.
 */
static void sanitize_label(char *text)
{
    for (size_t i = 0; text[i] != '\0'; ++i) {
        if (text[i] == '.') {
            text[i] = 'p';
        } else if (text[i] == '-') {
            text[i] = 'm';
        }
    }
}

/**
 * Build a unique label from simulation parameters.
 *
 * @param spec Output string.
 * @param spec_size Output buffer size.
 * @param mass_over_g Fermion mass in units of the coupling.
 * @param theta_over_pi Topological angle in units of pi.
 */
static void build_spec(
    char *spec,
    size_t spec_size,
    double mass_over_g,
    double theta_over_pi
)
{
    snprintf(
        spec,
        spec_size,
        "%dx%d_beta_%.3f_mg_%.3f_theta_%.3fpi",
        Nt,
        Nx,
        beta,
        mass_over_g,
        theta_over_pi
    );

    sanitize_label(spec);
}

/**
 * Check that the parameters admit the dual weights.
 *
 * @return true if the parameters are valid, otherwise false.
 */
static bool validate_parameters(void)
{
    const double lambda = beta / 2.0 - theta / (4.0 * PI);
    const double lambda_conj = beta / 2.0 + theta / (4.0 * PI);

    if (beta <= 0.0) {
        fprintf(stderr, "Error: beta must be positive.\n");
        return false;
    }

    if (m < 0.0) {
        fprintf(stderr, "Error: mass must be nonnegative.\n");
        return false;
    }

    if (lambda <= 0.0 || lambda_conj <= 0.0) {
        fprintf(
            stderr,
            "Error: lambda factors must be positive.\n"
        );
        return false;
    }

    if (Nx % 2 != 0) {
        fprintf(
            stderr,
            "Error: dimmer_start requires an even spatial size.\n"
        );
        return false;
    }

    return true;
}

/**
 * Open the production file for a series.
 *
 * @param spec Series identifier.
 * @param filename Full output filename.
 * @param filename_size Filename buffer size.
 * @return File pointer, or NULL on failure.
 */
static FILE *open_series_file(
    const char *spec,
    char *filename,
    size_t filename_size
)
{
    snprintf(
        filename,
        filename_size,
        "Results/Series_%s.dat",
        spec
    );

    FILE *file = fopen(filename, "w");

    if (file == NULL) {
        fprintf(
            stderr,
            "Error: could not open file %s\n",
            filename
        );
    }

    return file;
}

/**
 * Write the production file header.
 *
 * @param file Output file.
 * @param mass_over_g Fermion mass in units of the coupling.
 * @param theta_over_pi Topological angle in units of pi.
 */
static void write_series_header(
    FILE *file,
    double mass_over_g,
    double theta_over_pi
)
{
    fprintf(file, "# Monte Carlo simulation of the Schwinger model\n");
    fprintf(file, "# seed = %" PRIu64 "\n", run_seed);
    fprintf(file, "# Nt = %d\n", Nt);
    fprintf(file, "# Nx = %d\n", Nx);
    fprintf(file, "# CONTORNO_X = %d\n", CONTORNO_X);
    fprintf(file, "# beta = %.15e\n", beta);
    fprintf(file, "# m = %.15e\n", m);
    fprintf(file, "# m_over_g = %.15e\n", mass_over_g);
    fprintf(file, "# theta = %.15e\n", theta);
    fprintf(file, "# theta_over_pi = %.15e\n", theta_over_pi);
    fprintf(file, "# thermalization_steps = %ld\n", N_THERMALIZATION);
    fprintf(file, "# measurements = %ld\n", N_MEASUREMENTS);
    fprintf(
        file,
        "# steps_between_measurements = %d\n",
        STEPS_BETWEEN_MEASUREMENTS
    );
    fprintf(
        file,
        "# jackknife_block_size = %d\n",
        JACKKNIFE_BLOCK_SIZE
    );

    fprintf(file, "# columns: mc_step");

    for (int observable = 0; observable < N_OBS; ++observable) {
        fprintf(file, " %s", OBSERVABLE_NAMES[observable]);
    }

    fprintf(file, " sign");

    for (int observable = 0; observable < N_OBS; ++observable) {
        fprintf(
            file,
            " sign_%s",
            OBSERVABLE_NAMES[observable]
        );
    }

    fprintf(file, "\n");
}

/**
 * Write one measurement and the products required for reweighting.
 *
 * @param file Output file.
 * @param mc_step Production Monte Carlo step.
 * @param obs Observable array.
 */
static void write_measurement(
    FILE *file,
    long mc_step,
    const double *obs
)
{
    fprintf(file, "%ld", mc_step);

    for (int observable = 0; observable < N_OBS; ++observable) {
        fprintf(file, " %.15e", obs[observable]);
    }

    fprintf(file, " %.15e", sign);

    for (int observable = 0; observable < N_OBS; ++observable) {
        fprintf(file, " %.15e", sign * obs[observable]);
    }

    fprintf(file, "\n");
}

/**
 * Report the progress of a production series.
 *
 * @param measurement Measurement number.
 * @param obs Observable array.
 * @param mean_sign Running mean sign.
 */
static void print_progress(
    long measurement,
    const double *obs,
    double mean_sign
)
{
    printf(
        "Measurement %ld / %ld | U_p = %.9f | rho_d = %.9f | "
        "q = %.9e | mean sign = %.6f\n",
        measurement,
        N_MEASUREMENTS,
        obs[OBS_U_P],
        obs[OBS_RHO_D],
        obs[OBS_Q],
        mean_sign
    );
}

///////     SINGLE PARAMETER POINT     ///////////////////

/**
 * Thermalize and measure a single parameter point.
 *
 * @param mass_over_g Fermion mass in units of the coupling.
 * @param theta_over_pi Topological angle in units of pi.
 * @return true on simulation success, false on failure.
 */
static bool run_parameter_point(
    double mass_over_g,
    double theta_over_pi
)
{
    char spec[256];
    char filename[320];

    theta = theta_over_pi * PI;
    m = mass_over_g / sqrt(beta);
    sign = 1.0;

    if (!validate_parameters()) {
        return false;
    }

    build_spec(
        spec,
        sizeof(spec),
        mass_over_g,
        theta_over_pi
    );

    dimmer_start();

    if (!check_lattice()) {
        fprintf(
            stderr,
            "Error: invalid initial configuration for %s\n",
            spec
        );
        return false;
    }

    printf("\n========================================\n");
    printf("Series: %s\n", spec);
    printf(
        "beta = %.6f | m = %.9f | m/g = %.6f | theta/pi = %.3f\n",
        beta,
        m,
        mass_over_g,
        theta_over_pi
    );
    printf(
        "Thermalization: %ld Monte Carlo steps\n",
        N_THERMALIZATION
    );

    thermalizate((int)N_THERMALIZATION, spec);

    if (!check_lattice()) {
        fprintf(
            stderr,
            "Error: invalid configuration after thermalizing %s\n",
            spec
        );
        return false;
    }

    FILE *series = open_series_file(
        spec,
        filename,
        sizeof(filename)
    );

    if (series == NULL) {
        return false;
    }

    write_series_header(
        series,
        mass_over_g,
        theta_over_pi
    );

    double obs[N_OBS];
    double sign_sum = 0.0;
    long mc_step = 0L;

    for (
        long measurement = 1L;
        measurement <= N_MEASUREMENTS;
        ++measurement
    ) {
        for (
            int step = 0;
            step < STEPS_BETWEEN_MEASUREMENTS;
            ++step
        ) {
            monte_carlo_step();
            ++mc_step;
        }

        measure_all(obs);
        sign_sum += sign;

        write_measurement(series, mc_step, obs);

        if (
            measurement % PROGRESS_EVERY == 0 ||
            measurement == N_MEASUREMENTS
        ) {
            const double mean_sign =
                sign_sum / (double)measurement;

            print_progress(
                measurement,
                obs,
                mean_sign
            );

            fflush(series);
        }
    }

    fclose(series);

    if (!check_lattice()) {
        fprintf(
            stderr,
            "Error: invalid final configuration for %s\n",
            spec
        );
        return false;
    }

    printf("File generated: %s\n", filename);
    printf(
        "Raw mean sign: %.12e\n",
        sign_sum / (double)N_MEASUREMENTS
    );
    printf("Series completed successfully.\n");

    return true;
}

///////     MAIN PROGRAM     ///////////////////

/**
 * Run the mass and topological-angle scan.
 *
 * @return EXIT_SUCCESS if all series complete successfully.
 */
int main(int argc, char **argv)
{
    bool quick = false, pilot = false, explicit_seed = false;
    double pilot_theta = 0.0, pilot_mass = 1.0;
    run_seed = (uint64_t)time(NULL);
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--quick") == 0) {
            quick = true;
        } else if (strcmp(argv[i], "--pilot") == 0 && i + 2 < argc) {
            char *end;
            const char *mass_arg = argv[++i];
            pilot_mass = strtod(mass_arg, &end);
            if (end == mass_arg || *end || !isfinite(pilot_mass) || pilot_mass < 0.0) {
                fprintf(stderr, "Invalid pilot mass\n");
                return EXIT_FAILURE;
            }
            const char *theta_arg = argv[++i];
            pilot_theta = strtod(theta_arg, &end);
            if (end == theta_arg || *end || !isfinite(pilot_theta) || fabs(pilot_theta) > 2.0) {
                fprintf(stderr, "Invalid pilot angle\n");
                return EXIT_FAILURE;
            }
            pilot = true;
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            char *end;
            const char *arg = argv[++i];
            errno = 0;
            uintmax_t value = strtoumax(arg, &end, 10);
            if (arg[0] == '-' || end == arg || *end != '\0' || errno || value > UINT64_MAX) {
                fprintf(stderr, "Invalid seed\n");
                return EXIT_FAILURE;
            }
            run_seed = (uint64_t)value;
            explicit_seed = true;
        } else {
            fprintf(stderr, "Usage: %s [--quick | --pilot MASS_OVER_G THETA_OVER_PI] [--seed INTEGER]\n", argv[0]);
            return EXIT_FAILURE;
        }
    }
    if (quick && pilot) {
        fprintf(stderr, "Choose quick or pilot mode, not both\n");
        return EXIT_FAILURE;
    }
    if (pilot) {
        N_THERMALIZATION = 512L;
        N_MEASUREMENTS = 1024L;
        STEPS_BETWEEN_MEASUREMENTS = 2;
        PROGRESS_EVERY = 1024L;
        if (!explicit_seed) run_seed = 12345;
    }
    if (quick) {
        N_THERMALIZATION = 4L;
        N_MEASUREMENTS = 256L;
        STEPS_BETWEEN_MEASUREMENTS = 1;
        PROGRESS_EVERY = 256L;
        if (!explicit_seed) run_seed = 12345;
    }
    seed_rng(run_seed);
    printf("RNG seed: %" PRIu64 "\n", run_seed);

    if (!create_results_directory()) {
        return EXIT_FAILURE;
    }

    if (N_MEASUREMENTS % JACKKNIFE_BLOCK_SIZE != 0) {
        fprintf(
            stderr,
            "Error: measurement count must be a multiple of %d.\n",
            JACKKNIFE_BLOCK_SIZE
        );
        return EXIT_FAILURE;
    }

    init_moves(dx_p, dx_n, dt_p, dt_n);

    WORM_DEBUG = false;
    WORMCORE_DEBUG = false;

    if (pilot) {
        return run_parameter_point(pilot_mass, pilot_theta) ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    for (
        size_t theta_index = 0;
        theta_index < (quick ? 1 : ARRAY_SIZE(THETA_OVER_PI_VALUES));
        ++theta_index
    ) {
        for (
            size_t mass_index = 0;
            mass_index < ARRAY_SIZE(MASS_OVER_G_VALUES);
            ++mass_index
        ) {
            if (!run_parameter_point(
                    MASS_OVER_G_VALUES[mass_index],
                    THETA_OVER_PI_VALUES[theta_index])) {
                return EXIT_FAILURE;
            }
        }
    }

    printf("\nAll series completed successfully.\n");

    return EXIT_SUCCESS;
}

