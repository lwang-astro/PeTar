#pragma once
#ifdef USE_INTRINSIC_FOR_X86
#include<immintrin.h>
#endif

#include"cstdlib"
#include <cstdio>
#include <algorithm>
#include<cmath>
#include <limits>

#include"AR/symplectic_integrator.h"
#include"Hermite/hermite_integrator.h"
#include"Hermite/hermite_particle.h"
#include"hard_ptcl.hpp"
#include"soft_ptcl.hpp"
#include"hermite_interaction.hpp"
#include"hermite_information.hpp"
#include"hermite_perturber.hpp"
#include"ar_interaction.hpp"
#include"ar_perturber.hpp"
#include"search_group_candidate.hpp"
#include"artificial_particles.hpp"
#include"stability.hpp"
#include"status.hpp"
#include"io.hpp"

typedef H4::ParticleH4<PtclHard> PtclH4;

//! Structure of id ranges for hard dump recording
struct RecordIDRange{
    PS::S64 id_start_one;
    PS::S64 id_end_one;
    PS::S64 id_start_two;
    PS::S64 id_end_two;

    RecordIDRange(): id_start_one(0), id_end_one(0), 
                     id_start_two(0), id_end_two(0) {}

    // return total number of IDs for recording
    PS::S64 getN() const {
        return (id_end_two - id_start_two) + (id_end_one - id_start_one);
    }

    // check whether id is in the id range for recording
    bool isIn(const PS::S64 check_id) {
        return (check_id >= id_start_one && check_id < id_end_one) || (check_id >= id_start_two && check_id < id_end_two);
    }
    
};

//! IO parameters for hard integrator
class IOParamsHard{
public:
    // IO parameters
    IOParamsContainer input_par_store;
#ifdef HARD_CHECK_ENERGY
    IOParams<PS::F64> e_err_hard;
#endif
    IOParams<PS::F64> gravitational_constant;
    IOParams<PS::F64> eps;
    IOParams<PS::F64> r_group;
    IOParams<PS::F64> r_search_group;
    IOParams<PS::F64> r_search_group_safety;
    IOParams<PS::F64> r_out;
    IOParams<PS::F64> r_in_over_out;
    IOParams<PS::F64> acc_offset_sq;
    IOParams<PS::S64> n_step_per_orbit;
    IOParams<PS::S64> tidal_tensor_switcher;
#ifdef ORBIT_SAMPLING
    IOParams<PS::S64> n_split;
#endif
    IOParams<PS::S64> id_offset;
    IOParams<PS::S64> center_id;
    IOParams<PS::F64> eta;
    IOParams<PS::F64> eta_init;
    IOParams<PS::F64> dt_max_hermite;
    IOParams<PS::S64> dt_min_hermite_index;
    IOParams<PS::F64> e_err_ar;
    IOParams<PS::S64> step_limit_ar;
    IOParams<PS::S64> sym_order_ar;
    IOParams<PS::F64> ds_scale_ar;
    IOParams<PS::F64> sd_factor;
#ifdef AR_G_FUNC
    IOParams<PS::S64> ar_g_func;
#endif
#if defined(AR_G_FUNC) && defined(AR_G_FUNC_BTLOGH)
    IOParams<PS::F64> group_switch_tide_sb;
    IOParams<PS::F64> group_switch_tide_bb;
    IOParams<PS::F64> group_switch_tide_slope;
#endif
#ifdef AR_ECC_AUTO_STEP
    IOParams<PS::S64> ecc_auto_step;
    IOParams<PS::F64> ecc_auto_step_e;
    IOParams<PS::F64> ecc_auto_step_de;
#endif
    IOParams<PS::F64> reinit_dt_dm_crit;
    IOParams<PS::F64> reinit_dt_de_crit;
    IOParams<PS::S64> n_neighbor_max;
#ifdef STELLAR_EVOLUTION
    IOParams<PS::S64> interrupt_detection_option;
#ifdef BSE_BASE
    IOParams<PS::S64> stellar_evolution_option;
#endif
#endif
#ifdef ADJUST_GROUP_PRINT
    IOParams<PS::S64> adjust_group_write_option;
#endif
    IOParams<PS::S64> record_id_start_one;
    IOParams<PS::S64> record_id_end_one;
    IOParams<PS::S64> record_id_start_two;
    IOParams<PS::S64> record_id_end_two;
#if (defined HERMITE_PN) || (defined SDAR_PN)
    IOParams<PS::F64> speed_of_light;
#endif
#ifdef HERMITE_PN
    IOParams<PS::F64> h4_speed_criterion;
#endif
#ifdef SDAR_PN
    IOParams<PS::F64> ar_speed_criterion;
#endif
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
    IOParams<PS::S64> kdtree_n_particles_min;
#endif
    IOParams<std::string> fname_par;

    // flag
    bool print_flag; 
    // flags to trace whether the corresponding options are explicitly given in the command line
    // (used to detect stale auto-determined values stored in the restart parameter file)
    bool r_group_opt_flag;
    bool r_search_group_opt_flag;
    bool r_search_group_safety_opt_flag;
    bool acc_offset_sq_opt_flag;
    bool dt_max_hermite_opt_flag;
    
    IOParamsHard(): input_par_store(), 
#ifdef HARD_CHECK_ENERGY
                    e_err_hard   (input_par_store, 1e-4, "energy-err-hard", "Maximum energy error allowed for the hard integrator"),
#endif
                    gravitational_constant (input_par_store, 1.0, "G", "Gravitational constant", NULL, false),
                    eps              (input_par_store, 0.0,  "soft-eps", "Softening epsilon"),
                    r_group          (input_par_store,-1.0,  "r-group", "Tidal tensor box size and the radial criterion for detecting multiple groups (binaries, triples, etc.); = -1: auto-determine by 0.8*r_search_group; = 0: switch off SDAR; > 0: custom criterion value; Note: on restart with -s, -r, --r-ratio or --r-search-group-safety given and this option not, the stored value is re-determined"),
                    r_search_group   (input_par_store,-1.0,  "r-search-group", "The radial criterion for detecting multiple group candidates; = -1: auto-determine by 1.0*r_in (or by sigma_1D based hard-soft boundary if sigma_1D is provided); = 0: switch off SDAR; > 0: custom criterion value; Note: on restart with -s, -r, --r-ratio or --r-search-group-safety given and this option not, the stored value is re-determined"),
                    r_search_group_safety(input_par_store, 1.0, "r-search-group-safety", "Safety factor for physics-based SDAR group search: r_search_group = min(r_in, safety * G * m_avg / sigma_1D^2); only used when r-search-group=-1 and sigma_1D is provided; Note: on restart with this option given, r-search-group and r-group are re-determined"),
                    r_out            (input_par_store, 0.0,  "r", "Outer changeover radius for hard manager initialization; = 0: use external r_out input", NULL, false),
                    r_in_over_out    (input_par_store, 0.0,  "r-ratio", "Inner-to-outer changeover radius ratio (r_in/r_out) for hard manager initialization; must be in (0,1) when used", NULL, false),
                    acc_offset_sq    (input_par_store, -1.0, "hermite-acc-offset-sq", "Square acceleration offset for Hermite time step calculation to avoid too small step when weak acceleration exists; = -1: calculate from mean mass <m> and r_out (G*<m>/r_out^2)^2; = 0: no offset; > 0: custom offset value; Note: on restart with -s or -r given and this option not, the stored value is re-determined"),
                    n_step_per_orbit (input_par_store, 4,    "tt-nstep", "Number of steps per slow-down binary orbits (period/dt_soft) for isolated binaries; also the maximum criterion for activating tidal tensor method"),
                    tidal_tensor_switcher(input_par_store, 1,"tt-switch", "Tidal tensor calculation for (counter-)perturbation (from)on binaries: 0: off, 1: on"),
#ifdef ORBIT_SAMPLING
                    n_split          (input_par_store, 4,    "os-nsplit", "Number of binary sample points for tree perturbation force using orbit-sampling method"),
#endif
                    id_offset        (input_par_store, -1,   "id-offset", "Starting ID for artificial particles, total number of real particles must always be smaller than this","n_glb+1"),
                    center_id        (input_par_store, -1,   "center-id", "id of the central object for a system like a stellar disk", "None"),
                    eta              (input_par_store, 0.1,  "hermite-eta", "Hermite timestep coefficient eta"),
                    eta_init         (input_par_store, 0.001,"hermite-eta-init", "Hermite timestep coefficient eta for initial step in 2nd order"),
                    dt_max_hermite   (input_par_store, 0.0,  "hermite-dt-max", "Maximum hermite timestep; = 0: auto-determine by one tree drift step;      KDKDK tree step (4th/2nd order): 0.5*dt_soft;      KDK tree step (2nd order): dt_soft; > 0: custom value, must not exceed one tree drift step; Note: on restart with -s or -r given and this option not, the stored value is re-determined"),
                    dt_min_hermite_index(input_par_store, 40,"hermite-dt-min-index",  "Power index n for the smallest timestep (0.5^n) allowed in the Hermite integrator"),
                    e_err_ar     (input_par_store, 1e-8,     "ar-max-error", "Maximum energy error allowed for the SDAR integrator"),
                    step_limit_ar(input_par_store, 1000000,  "ar-max-nstep", "Maximum step allowed for the SDAR sym integrator"),
                    sym_order_ar (input_par_store, -6,       "ar-sym-order", "Order of the symplectic integrator for SDAR, should be even number; -6,-8: Yoshida 2nd symplectic method; 4,6,8,...: Yoshida 1st symplectic method"),
                    ds_scale_ar  (input_par_store, 1.0,      "ar-ds-scale", "Scale factor for SDAR step size calculation"),
                    sd_factor    (input_par_store, 1e-4,     "ar-slowdown-factor", "Slowdown perturbation criterion"),
#ifdef AR_G_FUNC
                    ar_g_func    (input_par_store, 1,        "ar-g-func", "SDAR g-function (time transformation) method; 0: standard LogH; 1: BTLogH"),
#endif
#if defined(AR_G_FUNC) && defined(AR_G_FUNC_BTLOGH)
                    group_switch_tide_sb (input_par_store, 3.0e-7, "group-switch-tide-sb",  "tide boundary for single-binary structures; also the root-rule boundary (any candidate type); defaulted value calibrated at ar-ds-scale = 1"),
                    group_switch_tide_bb (input_par_store, 1.0e-6, "group-switch-tide-bb",  "tide boundary for binary-binary and higher-order structures; defaulted value calibrated at ar-ds-scale = 1; with the paper's block-step convention use 1.6e-3"),
                    group_switch_tide_slope (input_par_store, 0.0, "group-switch-tide-slope", "log-log slope of the tide boundary vs the AR substep number; the runtime boundary = value * ar-ds-scale^slope; 0: the boundary does not depend on ar-ds-scale (default)"),
#endif
#ifdef AR_ECC_AUTO_STEP
                    ecc_auto_step      (input_par_store, 0,    "btlogh-ecc-auto-step",    "pericenter step subdivision factor; steps that span a leaf pericenter corridor are split; 0 or 1: off; > 1: number of substeps", "requires --ar-g-func 1"),
                    ecc_auto_step_e    (input_par_store, 0.99, "btlogh-ecc-auto-step-e",  "ecc-auto-step leaf eccentricity threshold; only leaf orbits with eccentricity above it are gated"),
                    ecc_auto_step_de   (input_par_store, 0.3,  "btlogh-ecc-auto-step-de", "ecc-auto-step corridor half-width; in eccentric anomaly, radians"),
#endif
                    reinit_dt_dm_crit(input_par_store, 1e-4, "hermite-dm-crit", "Mass change rate criterion for reinitializing hermite time step"),
                    reinit_dt_de_crit(input_par_store, 1e-4, "hermite-de-crit", "Ekin change rate criterion for reinitializing hermite time step"),
                    n_neighbor_max(input_par_store, 300,     "hermite-n-neighbor-max", "Initial capacity of the group neighbor address lists (auto-grown on demand, not a limit)"),
#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
                    interrupt_detection_option(input_par_store, 1, "detect-interrupt", "Stellar evolution of binaries in SDAR integration; 0: switch off; 1: using BSE based code (if '--stellar-evolution != 0)"),
                    stellar_evolution_option  (input_par_store, 1, "stellar-evolution", "Stellar evolution of stars in Hermite and SDAR integration; 0: switch off; >=1: using SSE/BSE based codes; 2: activate dynamical tide and hyperbolic GW radiation"),
#else // NO BSE_BASE
                    interrupt_detection_option(input_par_store, 0, "detect-interrupt", "Interrupt integration for two objects if their surfaces overlap in SDAR integration; 0: switch off; 1: merge two objects; 2: record information without merger"),
#endif // END BSE_BASE
#endif // END STELLAR_EVOLUTION
#ifdef ADJUST_GROUP_PRINT
                    adjust_group_write_option(input_par_store, 2, "write-group-info", "Write information of new and end groups; 0: no output; 1: ascii output; 2: binary output, files are [data filename prefix].group.[MPI rank].n[N_member]"),
#endif
                    record_id_start_one(input_par_store, 0, "record-id-start-one", "Starting of the first id range for hard dump recording every tree step, save into files <prefix>.object_[id]"),
                    record_id_end_one  (input_par_store, 0, "record-id-end-one", "Ending of the first id range for hard dump; notice that the ending id is not included in hard dump"),
                    record_id_start_two(input_par_store, 0, "record-id-start-two", "Starting of the 2nd id range for hard dump recording every tree step"),
                    record_id_end_two  (input_par_store, 0, "record-id-end-two", "Ending of the 2nd id range for hard dump; notice that the ending id is not included in hard dump"),
#if (defined HERMITE_PN) || (defined SDAR_PN)
                    speed_of_light(input_par_store, 1, "pn-c", "speed of light value for Post Newtonian; if -u 1 is used, auto determined"),
#endif
#ifdef HERMITE_PN
                    h4_speed_criterion(input_par_store, 1e-6, "pn-crit-hermite", "Hermite speed criterion to switch on PN terms, min (v/c)^2"),
#endif
#ifdef SDAR_PN
                    ar_speed_criterion(input_par_store, 1e-6, "pn-crit-ar", "AR speed criterion to switch on PN terms, min (v/c)^2"),
#endif
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
                    kdtree_n_particles_min(input_par_store, 32, "kdtree-n-particles-min", "Minimum number of particles + groups for building kdtree to speed up neighbor search in Hermite-only neighbor force calculation"),
#endif                    
                    fname_par          (input_par_store, "data.par", "p", "Parameter file prefix for hard; the parameter file is [prefix].hard; this option should be used first before any other options; The auto-determined prefix is '[prefix of output filename].par'; in default, it is 'data.par' ('data' is the default output filename prefix)",NULL,false),
                    print_flag(false),
                    r_group_opt_flag(false), r_search_group_opt_flag(false), r_search_group_safety_opt_flag(false),
                    acc_offset_sq_opt_flag(false), dt_max_hermite_opt_flag(false) {}

    //! reading parameters from GNU option API
    /*!
      @param[in] argc: number of options
      @param[in] argv: string of options
      @param[in] print_format_info: print format information
      @param[in] opt_used_pre: already used option number from previous reading, use to correctly count the remaining argument number
      \return -1 if help is used; else the used number of argv
     */
    int read(int argc, char *argv[], const bool print_format_info=true, const bool print_all_flag=false, const int opt_used_pre=0) {
        static int hard_flag=-1;
        static struct option long_options[] = {
#ifdef HARD_CHECK_ENERGY
            {e_err_hard.key,             required_argument, &hard_flag, 1},  
#endif
            {eps.key,                    required_argument, &hard_flag, 2},
            {r_group.key,                required_argument, &hard_flag, 3},
            {r_search_group.key,         required_argument, &hard_flag, 4},
            {r_search_group_safety.key,  required_argument, &hard_flag, 36},
            {r_out.key,                  required_argument, &hard_flag, 34},
            {r_in_over_out.key,          required_argument, &hard_flag, 35},
            {acc_offset_sq.key,          required_argument, &hard_flag, 23},
            {n_step_per_orbit.key,       required_argument, &hard_flag, 5},
            {tidal_tensor_switcher.key,  required_argument, &hard_flag, 6},
#ifdef ORBIT_SAMPLING
            {n_split.key,                required_argument, &hard_flag, 7},
#endif
            {id_offset.key,              required_argument, &hard_flag, 8},
            {center_id.key,              required_argument, &hard_flag, 33},
            {eta.key,                    required_argument, &hard_flag, 9},
            {eta_init.key,               required_argument, &hard_flag, 10},
            {dt_max_hermite.key,         required_argument, &hard_flag, 11},
            {dt_min_hermite_index.key,   required_argument, &hard_flag, 12},
            {e_err_ar.key,               required_argument, &hard_flag, 13},
            {step_limit_ar.key,          required_argument, &hard_flag, 14},
            {sd_factor.key,              required_argument, &hard_flag, 15},
#ifdef AR_G_FUNC
            {ar_g_func.key,               required_argument, &hard_flag, 37},
#endif
#if defined(AR_G_FUNC) && defined(AR_G_FUNC_BTLOGH)
            {group_switch_tide_sb.key,    required_argument, &hard_flag, 38},
            {group_switch_tide_bb.key,    required_argument, &hard_flag, 39},
            {group_switch_tide_slope.key, required_argument, &hard_flag, 40},
#endif
#ifdef AR_ECC_AUTO_STEP
            {ecc_auto_step.key,           required_argument, &hard_flag, 41},
            {ecc_auto_step_e.key,         required_argument, &hard_flag, 42},
            {ecc_auto_step_de.key,        required_argument, &hard_flag, 43},
#endif
            {sym_order_ar.key,           required_argument, &hard_flag, 31},
            {ds_scale_ar.key,            required_argument, &hard_flag, 32},
            {reinit_dt_dm_crit.key,      required_argument, &hard_flag, 24},
            {reinit_dt_de_crit.key,      required_argument, &hard_flag, 25},
            {n_neighbor_max.key,         required_argument, &hard_flag, 26},
#ifdef STELLAR_EVOLUTION
            {interrupt_detection_option.key,  required_argument, &hard_flag, 16},
#ifdef BSE_BASE
            {stellar_evolution_option.key,    required_argument, &hard_flag, 17},
#endif
#endif
#ifdef ADJUST_GROUP_PRINT
            {adjust_group_write_option.key,   required_argument, &hard_flag, 18},
#endif            
            {record_id_start_one.key,  required_argument, &hard_flag, 19},
            {record_id_end_one.key,    required_argument, &hard_flag, 20},
            {record_id_start_two.key,  required_argument, &hard_flag, 21},
            {record_id_end_two.key,    required_argument, &hard_flag, 22},
#if (defined HERMITE_PN) || (defined SDAR_PN)
            {speed_of_light.key,       required_argument, &hard_flag, 27},
#endif
#ifdef HERMITE_PN
            {h4_speed_criterion.key, required_argument, &hard_flag, 28},
#endif
#ifdef SDAR_PN
            {ar_speed_criterion.key, required_argument, &hard_flag, 29},
#endif
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            {kdtree_n_particles_min.key, required_argument, &hard_flag, 30},
#endif            
            {"help",                  no_argument, 0, 'h'},        
            {0,0,0,0}
        };

        int opt_used = opt_used_pre;
        int copt;
        int option_index;
        optind = 0; // reset getopt
        while ((copt = getopt_long(argc, argv, "-G:p:h", long_options, &option_index)) != -1) 
            switch (copt) {
                case 0:
                switch (hard_flag) {
#ifdef HARD_CHECK_ENERGY
                    case 1: 
                        e_err_hard.value = atof(optarg);
                        if(print_flag) e_err_hard.print(std::cout);
                        opt_used += 2;
                        break;
#endif
                    case 2:
                        eps.value = atof(optarg);
                        if(print_flag) eps.print(std::cout);
                        opt_used += 2;
                        assert(eps.value>=0.0);
                        break;
                    case 3:
                        r_group.value = atof(optarg);
                        if(print_flag) r_group.print(std::cout);
                        r_group_opt_flag = true;
                        opt_used += 2;
                        //assert(r_group.value>=0.0);
                        break;
                    case 4:
                        r_search_group.value = atof(optarg);
                        if(print_flag) r_search_group.print(std::cout);
                        r_search_group_opt_flag = true;
                        opt_used += 2;
                        //assert(r_search_group.value>=0.0);
                        break;
                    case 36:
                        r_search_group_safety.value = atof(optarg);
                        if(print_flag) r_search_group_safety.print(std::cout);
                        r_search_group_safety_opt_flag = true;
                        opt_used += 2;
                        assert(r_search_group_safety.value>0.0);
                        break;
                    case 34:
                        r_out.value = atof(optarg);
                        if(print_flag) r_out.print(std::cout);
                        opt_used += 2;
                        assert(r_out.value>=0.0);
                        break;
                    case 35:
                        r_in_over_out.value = atof(optarg);
                        if(print_flag) r_in_over_out.print(std::cout);
                        opt_used += 2;
                        assert(r_in_over_out.value>0.0 && r_in_over_out.value<1.0);
                        break;
                    case 5:
                        n_step_per_orbit.value = atof(optarg);
                        if(print_flag) n_step_per_orbit.print(std::cout);
                        opt_used += 2;
                        assert(n_step_per_orbit.value>=1.0);
                        break;
                    case 6:
                        tidal_tensor_switcher.value = atoi(optarg);
                        if(print_flag) tidal_tensor_switcher.print(std::cout);
                        opt_used += 2;
                        break;
#ifdef ORBIT_SAMPLING
                    case 7:
                        n_split.value = atoi(optarg);
                        if(print_flag) n_split.print(std::cout);
                        opt_used += 2;
                        assert(n_split.value>=0);
                        break;
#endif
                    case 8:
                        id_offset.value = atoi(optarg);
                        if(print_flag) id_offset.print(std::cout);
                        opt_used += 2;
                        break;
                    case 33:
                        center_id.value = atoll(optarg);
                        if(print_flag) center_id.print(std::cout);
                        opt_used += 2;
                        break;
                    case 9:
                        eta.value = atof(optarg);
                        if(print_flag) eta.print(std::cout);
                        opt_used += 2;
                        assert(eta.value>0.0);
                        break;
                    case 10:
                        eta_init.value = atof(optarg);
                        if(print_flag) eta_init.print(std::cout);
                        opt_used += 2;
                        assert(eta_init.value>0.0);
                        break;
                    case 11:
                        dt_max_hermite.value = atof(optarg);
                        if(print_flag) dt_max_hermite.print(std::cout);
                        dt_max_hermite_opt_flag = true;
                        opt_used += 2;
                        assert(dt_max_hermite.value >= 0.0);
                        break;
                    case 12:
                        dt_min_hermite_index.value = atoi(optarg);
                        if(print_flag) dt_min_hermite_index.print(std::cout);
                        opt_used += 2;
                        assert(dt_min_hermite_index.value > 0);
                        break;
                    case 13:
                        e_err_ar.value = atof(optarg);
                        if(print_flag) e_err_ar.print(std::cout);
                        opt_used += 2;
                        assert(e_err_ar.value > 0.0);
                        break;
                    case 14:
                        step_limit_ar.value = atoi(optarg);
                        if(print_flag) step_limit_ar.print(std::cout);
                        opt_used += 2;
                        break;
                    case 15:
                        sd_factor.value = atof(optarg);
                        if(print_flag) sd_factor.print(std::cout);
                        opt_used += 2;
                        assert(sd_factor.value>0.0);
                        break;
#ifdef AR_G_FUNC
                    case 37:
                        ar_g_func.value = atoi(optarg);
                        if(print_flag) ar_g_func.print(std::cout);
                        opt_used += 2;
                        assert(ar_g_func.value==0 || ar_g_func.value==1);
                        break;
#endif
#if defined(AR_G_FUNC) && defined(AR_G_FUNC_BTLOGH)
                    case 38:
                        group_switch_tide_sb.value = atof(optarg);
                        if(print_flag) group_switch_tide_sb.print(std::cout);
                        opt_used += 2;
                        assert(group_switch_tide_sb.value>0.0);
                        break;
                    case 39:
                        group_switch_tide_bb.value = atof(optarg);
                        if(print_flag) group_switch_tide_bb.print(std::cout);
                        opt_used += 2;
                        assert(group_switch_tide_bb.value>0.0);
                        break;
                    case 40:
                        group_switch_tide_slope.value = atof(optarg);
                        if(print_flag) group_switch_tide_slope.print(std::cout);
                        opt_used += 2;
                        assert(group_switch_tide_slope.value>=0.0);
                        break;
#endif
#ifdef AR_ECC_AUTO_STEP
                    case 41:
                        ecc_auto_step.value = atoi(optarg);
                        if(print_flag) ecc_auto_step.print(std::cout);
                        opt_used += 2;
                        assert(ecc_auto_step.value>=0);
                        break;
                    case 42:
                        ecc_auto_step_e.value = atof(optarg);
                        if(print_flag) ecc_auto_step_e.print(std::cout);
                        opt_used += 2;
                        assert(ecc_auto_step_e.value>=0.0 && ecc_auto_step_e.value<1.0);
                        break;
                    case 43:
                        ecc_auto_step_de.value = atof(optarg);
                        if(print_flag) ecc_auto_step_de.print(std::cout);
                        opt_used += 2;
                        assert(ecc_auto_step_de.value>0.0 && ecc_auto_step_de.value<3.14159265);
                        break;
#endif
                    case 31:
                        sym_order_ar.value = atoi(optarg);
                        if(print_flag) sym_order_ar.print(std::cout);
                        opt_used += 2;
                        assert((sym_order_ar.value==-6 || sym_order_ar.value==-8) || (sym_order_ar.value%2==0));
                        break;
                    case 32:
                        ds_scale_ar.value = atof(optarg);
                        if(print_flag) ds_scale_ar.print(std::cout);
                        opt_used += 2;
                        assert(ds_scale_ar.value>0.0);
                        break;
                    case 24:
                        reinit_dt_dm_crit.value = atof(optarg);
                        if(print_flag) reinit_dt_dm_crit.print(std::cout);
                        opt_used += 2;
                        assert(reinit_dt_dm_crit.value>=0.0);
                        break;
                    case 25:
                        reinit_dt_de_crit.value = atof(optarg);
                        if(print_flag) reinit_dt_de_crit.print(std::cout);
                        opt_used += 2;
                        assert(reinit_dt_de_crit.value>=0.0);
                        break;
                    case 26:
                        n_neighbor_max.value = atoi(optarg);
                        if(print_flag) n_neighbor_max.print(std::cout);
                        opt_used += 2;
                        assert(n_neighbor_max.value>0);
                        break;
#ifdef STELLAR_EVOLUTION
                    case 16:
                        interrupt_detection_option.value = atoi(optarg);
                        if(print_flag) interrupt_detection_option.print(std::cout);
                        opt_used += 2;
                        break;
#ifdef BSE_BASE
                    case 17:
                        stellar_evolution_option.value = atoi(optarg);
                        if(print_flag) stellar_evolution_option.print(std::cout);
                        opt_used += 2;
                        break;
#endif
#endif
#ifdef ADJUST_GROUP_PRINT
                    case 18:
                        adjust_group_write_option.value = atoi(optarg);
                        if(print_flag) adjust_group_write_option.print(std::cout);
                        opt_used += 2;
                        break;
#endif
                    case 19:
                        record_id_start_one.value = atoi(optarg);
                        if(print_flag) record_id_start_one.print(std::cout);
                        opt_used += 2;
                        break;
                    case 20:
                        record_id_end_one.value = atoi(optarg);
                        if(print_flag) record_id_end_one.print(std::cout);
                        opt_used += 2;
                        break;
                    case 21:
                        record_id_start_two.value = atoi(optarg);
                        if(print_flag) record_id_start_two.print(std::cout);
                        opt_used += 2;
                        break;
                    case 22:
                        record_id_end_two.value = atoi(optarg);
                        if(print_flag) record_id_end_two.print(std::cout);
                        opt_used += 2;
                        break;
                    case 23:
                        acc_offset_sq.value = atof(optarg);
                        if(print_flag) acc_offset_sq.print(std::cout);
                        acc_offset_sq_opt_flag = true;
                        opt_used += 2;
                        assert(acc_offset_sq.value==-1.0 || acc_offset_sq.value>=0.0);
                        break;
#if (defined HERMITE_PN) || (defined SDAR_PN)
                    case 27:
                        speed_of_light.value = atof(optarg);
                        if(print_flag) speed_of_light.print(std::cout);
                        opt_used += 2;
                        break;
#endif
#ifdef HERMITE_PN
                    case 28:
                        h4_speed_criterion.value = atof(optarg);
                        if(print_flag) h4_speed_criterion.print(std::cout);
                        opt_used += 2;
                        break;
#endif
#ifdef SDAR_PN
                    case 29:
                        ar_speed_criterion.value = atof(optarg);
                        if(print_flag) ar_speed_criterion.print(std::cout);
                        opt_used += 2;
                        break;
#endif
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
                    case 30:
                        kdtree_n_particles_min.value = atoi(optarg);
                        if(print_flag) kdtree_n_particles_min.print(std::cout);
                        opt_used += 2;
                        assert(kdtree_n_particles_min.value>0);
                        break;
#endif
                    default:
                        break;
                    }
                    break;
            case 'G':
                gravitational_constant.value = atof(optarg);
                if(print_flag) gravitational_constant.print(std::cout);
                opt_used += 2;
                assert(gravitational_constant.value>0.0);
                break;
            case 'p':
                fname_par.value = optarg;
                if(print_flag) {
                    std::string fhard_par = fname_par.value+".hard";     
                    FILE* fpar_in;
                    if( (fpar_in = fopen(fhard_par.c_str(),"r")) == NULL) {
                        fprintf(stderr,"Error: Cannot open file %s.\n", fhard_par.c_str());
                        abort();
                    }
                    input_par_store.readAscii(fpar_in);
                    fclose(fpar_in);
                }
                opt_used += 2;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
                input_par_store.mpi_broadcast();
                PS::Comm::barrier();
#endif
                break;
            case 'h':
                if(print_flag){
                    std::cout<<"----- Short-range (hard) integrator options: -----\n";    
                    input_par_store.printHelp(std::cout, print_format_info, print_all_flag);
                }
                return -1;
            case '?':
                opt_used +=2;
                break;
            default:
                break;
            }

        // count used options
        opt_used ++;
        if(print_flag) std::cout<<"----- Finish reading hard options -----\n";
        return opt_used-1;
    }

    //! write hard parameter sets in ASCII format
    /*! 
      @param[in] _filename_prefix: output filename prefix; the actual filename will be _filename_prefix.hard
    */
    void writeModelParamsAscii(const std::string& _filename_prefix) {
        std::string fhard_par = _filename_prefix + ".hard";
        if (print_flag) std::cout << "Save hard parameters to file " << fhard_par << std::endl;
        FILE* fpar_out;
        if ((fpar_out = fopen(fhard_par.c_str(), "w")) == NULL) {
            fprintf(stderr, "Error: Cannot open file %s.\n", fhard_par.c_str());
            abort();
        }
        input_par_store.writeAscii(fpar_out);
        fclose(fpar_out);
    }
};

//! Hard integrator parameter manager
class HardManager{
public:
    FPSoft center;
    PS::S64 center_id;
    PS::F64 energy_error_max;
    PS::F64 eps_sq;
    PS::F64 r_in_base;
    PS::F64 r_out_base;
    PS::F64 n_step_per_orbit;
    bool tidal_tensor_switcher;
    ArtificialParticleManager ap_manager;
    H4::HermiteManager<HermiteInteraction> h4_manager;
    AR::TimeTransformedSymplecticManager<ARInteraction> ar_manager;
    RecordIDRange record_id_range;
    Status* status;

    //! constructor
    HardManager(): center(), center_id(-1), energy_error_max(-1.0), eps_sq(-1.0), r_in_base(-1.0), r_out_base(-1.0), n_step_per_orbit(-1.0), tidal_tensor_switcher(true), ap_manager(), h4_manager(), ar_manager(), status(NULL) {}

    void updateCenter(const FPSoft* system_soft, const int n) {
        if (center_id<=0) {
            if (status!=NULL) {
                center.mass = status->pcm.mass;
                center.pos  = status->pcm.pos;
                center.vel  = status->pcm.vel;
                center.id   = -1;
            }
            return;
        }

        if (center_id>0) {
            bool find_center=false;
            for (int i=0; i<n; i++) {
                if (system_soft[i].id==center_id) {
                    center = system_soft[i];
                    find_center = true;
                    break;
                }
            }
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            int center_mpi_rank_local = find_center? PS::Comm::getRank()+1: 0;
            int center_mpi_rank = PS::Comm::getSum(center_mpi_rank_local);
            if (center_mpi_rank==0) {
                std::cerr<<"Error: Cannot find center particle id="<<center_id<<".\n";
                abort();
            }
            else {
                PS::Comm::broadcast(&center, 1, center_mpi_rank-1);
            }
#else
            if (!find_center) {
                std::cerr<<"Error: Cannot find center particle id="<<center_id<<".\n";
                abort();
            }
#endif
        }
    }
    
    //! set softening
    void setEpsSq(const PS::F64 _eps_sq) {
        eps_sq = _eps_sq;
        h4_manager.interaction.eps_sq = _eps_sq;
        ar_manager.interaction.eps_sq = _eps_sq;
    }

    //! set gravitational constant
    void setGravitationalConstant(const PS::F64 _g) {
        ap_manager.gravitational_constant = _g;
#ifdef ORBIT_SAMPLING
        ap_manager.orbit_manager.gravitational_constant = _g;
#endif
        h4_manager.interaction.gravitational_constant = _g;
        ar_manager.interaction.gravitational_constant = _g;
#ifdef BSE_BASE
        ar_manager.interaction.tide.gravitational_constant = _g;
#endif
#ifdef HERMITE_PN
        h4_manager.interaction.pn.gravitational_constant = _g;
#endif
#ifdef SDAR_PN
        ar_manager.interaction.pn.gravitational_constant = _g;
#endif
    }

    //! set time step range
    void setDtRange(const PS::F64 _dt_max, const PS::S32 _dt_min_index) {
        h4_manager.step.setDtRange(_dt_max, _dt_min_index);
        ar_manager.time_step_min = h4_manager.step.getDtMin();
        ar_manager.time_error_max = 0.25*ar_manager.time_step_min;
    }

    //! initialize parameters
    /*!
        @param[in] _input: input parameters
        @param[in] _input_bse: input parameters for BSE (if stellar evolution and bse is switched on)
        @param[in] _stat: global status
        @param[in] _write_style: write style
        @param[in] _print_flag: print flag
        @param[in] _mass_average: average mass of particles; <=0 means do not override and use only when needed
        @param[in] _vel_disp_1d: 1D velocity dispersion for physics-based SDAR group search radius; <=0 means fallback to r_in based auto
        @param[in] _r_out_base: outer changeover radius override; <=0 means use _input.r_out
        @param[in] _r_in_over_out_base: ratio override (r_in/r_out); <=0 means use _input.r_in_over_out
        @param[in] _dt_soft: softening time step override for dt_max_hermite fallback; <=0 means no override
    */
    void initial(IOParamsHard& _input, 
#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
                 const IOParamsBSE& _input_bse,
#elif DISK_STAR_MERGER
                 const IOParamsDiskStarMerger& _input_dsm,
#endif
#endif
                 Status& _stat,
                 const int _write_style, 
                 const bool _print_flag=false,
                 const PS::F64 _mass_average=0.0, 
                 const PS::F64 _vel_disp_1d=0.0,
                 const PS::F64 _r_out_base=0.0,
                 const PS::F64 _r_in_over_out_base=0.0,
                 const PS::F64 _dt_soft=0.0) {

        // set system hard paramters
#ifdef HARD_CHECK_ENERGY
        energy_error_max = _input.e_err_hard.value;
#else
        energy_error_max = PS::LARGE_FLOAT;
#endif

        setGravitationalConstant(_input.gravitational_constant.value);
        setEpsSq(_input.eps.value*_input.eps.value);

        if (_r_out_base>0.0) _input.r_out.value = _r_out_base;
        if (_r_in_over_out_base>0.0) _input.r_in_over_out.value = _r_in_over_out_base;

        assert(_input.r_out.value>0.0);
        assert(_input.r_in_over_out.value>0.0 && _input.r_in_over_out.value<1.0);

        r_out_base = _input.r_out.value;
        r_in_base = r_out_base * _input.r_in_over_out.value;
        
        // if r_search_group is not defined
        if (_input.r_search_group.value==-1.0) {
            // Physics-based: use hard-soft boundary a_hs = G * m_avg / sigma_1D^2
            if (_vel_disp_1d > 0.0 && _mass_average > 0.0) {
                PS::F64 a_hs = _input.gravitational_constant.value * _mass_average
                               / (_vel_disp_1d * _vel_disp_1d);
                _input.r_search_group.value = std::min(r_in_base,
                    _input.r_search_group_safety.value * a_hs);
            } else {
                // Fallback: use r_in (original behaviour)
                _input.r_search_group.value = r_in_base;
            }
        }
        PtclHard::r_search_group_over_in = _input.r_search_group.value/r_in_base;
        const PS::F64 ratio_eps = 8.0*std::numeric_limits<PS::F64>::epsilon();
        if (PtclHard::r_search_group_over_in < 0.0 && PtclHard::r_search_group_over_in > -ratio_eps) {
            PtclHard::r_search_group_over_in = 0.0;
        }
        else if (PtclHard::r_search_group_over_in > 1.0 && PtclHard::r_search_group_over_in < 1.0 + ratio_eps) {
            PtclHard::r_search_group_over_in = 1.0;
        }

        // if r_group is not defined, set to 0.8*r_search_group; 
        if (_input.r_group.value==-1.0) {
            _input.r_group.value = 0.8*_input.r_search_group.value;
        }
        PtclHard::r_group_over_in = _input.r_group.value/r_in_base;
        if (PtclHard::r_group_over_in < 0.0 && PtclHard::r_group_over_in > -ratio_eps) {
            PtclHard::r_group_over_in = 0.0;
        }
        else if (PtclHard::r_group_over_in > PtclHard::r_search_group_over_in && PtclHard::r_group_over_in < PtclHard::r_search_group_over_in + ratio_eps) {
            PtclHard::r_group_over_in = PtclHard::r_search_group_over_in;
        }

        n_step_per_orbit = _input.n_step_per_orbit.value;
        tidal_tensor_switcher = bool(_input.tidal_tensor_switcher.value);
        ap_manager.r_tidal_tensor = _input.r_group.value;
        ap_manager.id_offset = _input.id_offset.value;
        center_id = _input.center_id.value;
#ifdef ORBIT_SAMPLING
        ap_manager.orbit_manager.setParticleSplitN(_input.n_split.value);
#endif
        h4_manager.step.eta_4th = _input.eta.value;
        h4_manager.step.eta_2nd = _input.eta_init.value;
        if (_input.acc_offset_sq.value<0.0) {
            assert(_mass_average>0.0);
            h4_manager.step.calcAcc0OffsetSq(_mass_average, r_out_base, _input.gravitational_constant.value);
            _input.acc_offset_sq.value = h4_manager.step.acc0_offset_sq;
        }
        else {
            h4_manager.step.acc0_offset_sq = _input.acc_offset_sq.value;
        }
        if (_input.dt_max_hermite.value==0.0) {
            assert(_dt_soft>0.0);
            _input.dt_max_hermite.value = _dt_soft;
        }
        else if (_dt_soft>0.0 && _input.dt_max_hermite.value>_dt_soft && _print_flag) {
            // one tree drift step (_dt_soft here) is the largest safe value: larger block time steps of the
            // Hermite integrator can cross the tree step and miss time interrupts (e.g. stellar evolution
            // or disk-star-merger events), which triggers assertion errors during the integration
            std::cerr<<"Warning: hermite-dt-max ("<<_input.dt_max_hermite.value<<") is larger than one tree drift step ("
                     <<_dt_soft<<"). This may cause missing time interrupts and assertion errors. Unless this is intended, "
                     "use a value <= one tree drift step or let it be auto-determined (hermite-dt-max = 0).\n";
        }
        setDtRange(_input.dt_max_hermite.value, _input.dt_min_hermite_index.value);
        h4_manager.reinitialize_step_dm_criterion = _input.reinit_dt_dm_crit.value;
        h4_manager.reinitialize_step_de_criterion = _input.reinit_dt_de_crit.value;
        h4_manager.n_neighbor_max = _input.n_neighbor_max.value;
#if defined(AR_G_FUNC) && defined(AR_G_FUNC_BTLOGH)
        h4_manager.group_switch_tide_sb = _input.group_switch_tide_sb.value;
        h4_manager.group_switch_tide_bb = _input.group_switch_tide_bb.value;
        h4_manager.group_switch_tide_slope = _input.group_switch_tide_slope.value;
#endif

        ar_manager.step.initialSymplecticCofficients(_input.sym_order_ar.value);
        ar_manager.slowdown_timescale_max = _input.dt_max_hermite.value*n_step_per_orbit;
        ar_manager.slowdown_pert_ratio_ref = _input.sd_factor.value;
        ar_manager.energy_error_relative_max = _input.e_err_ar.value;
        ar_manager.step_count_max = _input.step_limit_ar.value;
        //ar_manager.slowdown_timescale_max = dt_soft;
        ar_manager.ds_scale = _input.ds_scale_ar.value;
#ifdef AR_G_FUNC
        ar_manager.g_func = _input.ar_g_func.value;
#endif
#ifdef AR_ECC_AUTO_STEP
        // ecc-auto-step (default off); designed and validated for the BTLogH product g only
        ar_manager.ecc_auto_step = _input.ecc_auto_step.value>1 ? _input.ecc_auto_step.value : 1;
        ar_manager.ecc_auto_step_e = _input.ecc_auto_step_e.value;
        ar_manager.ecc_auto_step_de = _input.ecc_auto_step_de.value;
#ifdef AR_G_FUNC
        if (ar_manager.ecc_auto_step>1 && _input.ar_g_func.value!=1) {
            std::cerr<<"Error: --ecc-auto-step >1 requires --ar-g-func 1 (BTLogH): the method is designed and validated for the BTLogH product g only.\n";
            abort();
        }
#endif
#endif
#ifdef SLOWDOWN_MASSRATIO
        ar_manager.slowdown_mass_ref = _mass_average;
#endif
#ifdef STELLAR_EVOLUTION
        ar_manager.interaction.interrupt_detection_option = _input.interrupt_detection_option.value;
        ar_manager.interaction.time_interrupt_max = _stat.time + _dt_soft;
#ifdef BSE_BASE
        ar_manager.interaction.stellar_evolution_option = _input.stellar_evolution_option.value;
        if (_input.stellar_evolution_option.value>0) {
            if (_write_style) ar_manager.interaction.stellar_evolution_write_flag = true;
            else ar_manager.interaction.stellar_evolution_write_flag = false;
            ar_manager.interaction.bse_manager.initial(_input_bse, _print_flag);
            ar_manager.interaction.tide.speed_of_light = ar_manager.interaction.bse_manager.getSpeedOfLight();
        }
#elif DISK_STAR_MERGER
        ar_manager.interaction.disk_star_merger_manager.initial(_input_dsm, _print_flag);
#endif
#endif        

#ifdef ADJUST_GROUP_PRINT
        // group information
        if (_write_style && _input.adjust_group_write_option.value>0)
            h4_manager.group_info_output.setWriteEnabled(true);
        else
            h4_manager.group_info_output.setWriteEnabled(false);
#endif

#ifdef HERMITE_PN
        h4_manager.interaction.pn.speed_of_light = _input.speed_of_light.value;
        h4_manager.interaction.pn.speed_criterion = _input.h4_speed_criterion.value;
#endif
#ifdef SDAR_PN
        ar_manager.interaction.pn.speed_of_light = _input.speed_of_light.value;
        ar_manager.interaction.pn.speed_criterion = _input.ar_speed_criterion.value;
#endif

        // record id range
        record_id_range.id_start_one = _input.record_id_start_one.value;
        record_id_range.id_end_one = _input.record_id_end_one.value;
        record_id_range.id_start_two = _input.record_id_start_two.value;
        record_id_range.id_end_two = _input.record_id_end_two.value;

#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
        h4_manager.kdtree_n_particles_min = _input.kdtree_n_particles_min.value;
#endif        

        // link global status 
        status = &_stat;

        // print parameters
        if(_print_flag) {
            std::cout<<"----- Hard Parameter list: -----\n";
            std::cout<<" Mean search group radius:         = "<<_input.r_search_group.value<<std::endl
                     <<" Mean group radius                 = "<<_input.r_group.value       <<std::endl
                     <<" Hermite timestep coefficient 4th  = "<<_input.eta.value <<std::endl
                     <<" Hermite timestep coefficient init = "<<_input.eta_init.value <<std::endl
                     <<" Hermite maximum timestep          = "<<_input.dt_max_hermite.value <<std::endl
                     <<" AR slowdown maximum timescale     = "<<ar_manager.slowdown_timescale_max<<std::endl
                     <<" AR slowdown perturbation criterion= "<<ar_manager.slowdown_pert_ratio_ref<<std::endl
                     <<" Artificial particle ID offset     = "<<ap_manager.id_offset<<std::endl;
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            std::cout<<" KDTree minimum particles+groups   = "<<h4_manager.kdtree_n_particles_min<<std::endl;
#endif                     
        }
    }    

    //! check paramters
    bool checkParams() {
        assert(energy_error_max>0.0);
        assert(eps_sq>=0.0 && eps_sq<=r_out_base*r_out_base); // avoid incorrect self-potential correction after tree force, when eps>r_out, self-potential is G m /r_eps instead of G m/r_cut;
        assert(eps_sq>=0.0);
        assert(r_out_base>0.0);
        assert(r_in_base>0.0 && r_in_base < r_out_base);
        assert(PtclHard::r_search_group_over_in>=0.0 && PtclHard::r_search_group_over_in<=1.0);
        assert(PtclHard::r_group_over_in>=0.0 && PtclHard::r_group_over_in<=PtclHard::r_search_group_over_in);
        assert(n_step_per_orbit>0.0);
        assert(ap_manager.checkParams());
        assert(h4_manager.checkParams());
        assert(ar_manager.checkParams());
        assert(status!=NULL);
        return true;
    }

    //! write class data to file with binary format
    /*! @param[in] _fp: FILE type file for output
     */
    void writeBinary(FILE *_fp) {
        size_t size = sizeof(*this) - sizeof(ap_manager) - sizeof(h4_manager) - sizeof(ar_manager);
        fwrite(this, size, 1, _fp);
        ap_manager.writeBinary(_fp);
        h4_manager.writeBinary(_fp);
        ar_manager.writeBinary(_fp);
    }

    void printColumnBinary(std::ostream& _fout) const {
        size_t size = sizeof(*this) - sizeof(ap_manager) - sizeof(h4_manager) - sizeof(ar_manager);
        _fout.write(reinterpret_cast<const char*>(this), size);
        ap_manager.printColumnBinary(_fout);
        h4_manager.printColumnBinary(_fout);
        ar_manager.printColumnBinary(_fout);
    }

    //! read class data to file with binary format
    /*! @param[in] _fp: FILE type file for reading
     */
    void readBinary(FILE *_fin) {
        size_t size = sizeof(*this) - sizeof(ap_manager) - sizeof(h4_manager) - sizeof(ar_manager);
        size_t rcount = fread(this, size, 1, _fin);
        if (rcount<1) {
            std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
            abort();
        }
        ap_manager.readBinary(_fin);
        h4_manager.readBinary(_fin);
        ar_manager.readBinary(_fin);
#ifdef EXTERNAL_HARD
        ar_manager.interaction.ext_force = &h4_manager.interaction.ext_force;
        h4_manager.interaction.ext_force.bindCenter(center, center_id);
#endif
    }

    void readBinary(std::istream& _fin) {
        size_t size = sizeof(*this) - sizeof(ap_manager) - sizeof(h4_manager) - sizeof(ar_manager);
        _fin.read(reinterpret_cast<char*>(this), size);
        if (!_fin) {
            std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
            abort();
        }
        ap_manager.readBinary(_fin);
        h4_manager.readBinary(_fin);
        ar_manager.readBinary(_fin);
#ifdef EXTERNAL_HARD
        ar_manager.interaction.ext_force = &h4_manager.interaction.ext_force;
        h4_manager.interaction.ext_force.bindCenter(center, center_id);
#endif
    }

    //! print parameters
    void print(std::ostream & _fout) const{
        _fout<<"energy_error_max : "<<energy_error_max<<std::endl
             <<"eps_sq           : "<<eps_sq<<std::endl
             <<"r_in_base        : "<<r_in_base<<std::endl
             <<"r_out_base       : "<<r_out_base<<std::endl;
        ap_manager.print(_fout);
        h4_manager.print(_fout);
        ar_manager.print(_fout);
    }
};

struct HardEnergy{
    PS::F64 de;                 // energy error
    PS::F64 de_change_cum;      // cumulative physical energy change due to interruption and modification of one particle
    PS::F64 de_change_binary_interrupt; // cumulative energy change due to interruption
    PS::F64 de_change_modify_single;   // cumulative energy change due to modification of one particle
    PS::F64 de_sd;              // slowdown energy error
    PS::F64 de_sd_change_cum;   // cumulative Etot_SD change due to the change of slowdown factor and interruption
    PS::F64 de_sd_change_binary_interrupt; // cumulative Etot_SD change due to interruption
    PS::F64 de_sd_change_modify_single; // cumulative Etot_SD change due to modfication of one particle
    PS::F64 ekin_sd_correction; // correction from Ekin to Etot_sd
    PS::F64 epot_sd_correction; // correction from Epot to Etot_sd

    HardEnergy() {clear();}

    void clear() {
        de = de_change_cum = de_change_binary_interrupt = de_change_modify_single = 0.0;
        de_sd = de_sd_change_cum = de_sd_change_binary_interrupt = de_sd_change_modify_single = ekin_sd_correction = epot_sd_correction = 0.0;
    }

    void resetEnergyCorrection() {
        ekin_sd_correction = epot_sd_correction = 0.0;
    }

    HardEnergy& operator +=(const HardEnergy& _energy) {
        de    += _energy.de;
        de_change_cum += _energy.de_change_cum;
        de_change_binary_interrupt += _energy.de_change_binary_interrupt;
        de_change_modify_single += _energy.de_change_modify_single;
        de_sd += _energy.de_sd;
        de_sd_change_cum   += _energy.de_sd_change_cum;
        de_sd_change_binary_interrupt += _energy.de_sd_change_binary_interrupt;
        de_sd_change_modify_single += _energy.de_sd_change_modify_single;
        ekin_sd_correction += _energy.ekin_sd_correction;
        epot_sd_correction += _energy.epot_sd_correction;
        return *this;
    }

};

//! hard integrator 
class HardIntegrator{
public:
    H4::HermiteIntegrator<PtclHard, PtclH4, HermitePerturber, ARPerturber, HermiteInteraction, ARInteraction, HermiteInformation> h4_int; ///> hermite integrator
    AR::TimeTransformedSymplecticIntegrator<PtclHard, PtclH4, ARPerturber, ARInteraction, AR::Information<PtclHard, PtclH4>> sym_int; ///> AR integrator
    HardManager* manager; ///> hard manager

    AR::InterruptBinary<PtclHard> sym_interrupt_binary; // interrupt binary information list
    PS::ReallocatableArray<TidalTensor> tidal_tensor; ///> tidal tensor array
    PS::ReallocatableArray<PS::S64> tidal_tensor_index; ///> tidal tensor index array for each particle in ptcl_origin
    PS::F64 time_origin;  ///> origin physical time
    PtclH4* ptcl_origin;  ///> original particle array

#ifdef HARD_DEBUG_PRINT
    PS::ReallocatableArray<PS::S32> n_group_sub_init; ///> initial sub group number in each groups 
    PS::S32 n_group_sub_tot_init; ///> total sub groups in all groups initially
    PS::S32 n_sd; ///> slowdown number for one group (SDAR) case
    std::string output_filename_prefix; ///> output filename prefix 
    std::ofstream fout_debug; ///> log file for printing 
#endif

#ifdef PROFILE
    PS::S64 sdar_substep_sum;
    PS::S64 sdar_tsyn_step_sum;
    PS::S64 H4_step_sum;
    PS::S64 H4_force_sum;
#endif
    PS::S64 sdar_n_groups_new;
    PS::S64 sdar_n_groups_end;
    PS::S64 sdar_n_groups_arti_change;
    PS::S64 sdar_n_groups_merge;

#ifdef HARD_COUNT_NO_NEIGHBOR
    PS::ReallocatableArray<PS::S32> table_n_neighbors;
    PS::S32 n_neighbor_zero;
#endif

    bool use_sym_int;  ///> use AR integrator flag
    bool is_initialized; ///> indicator whether initialization is done

#ifdef HARD_CHECK_ENERGY
    HardEnergy energy;
#endif

    //! initializer
    HardIntegrator(): h4_int(), sym_int(), manager(NULL), tidal_tensor(), tidal_tensor_index(),time_origin(-1.0), ptcl_origin(NULL), 
#ifdef HARD_DEBUG_PRINT
                      n_group_sub_init(), n_group_sub_tot_init(0),
#endif
#ifdef PROFILE
                      sdar_substep_sum(0), sdar_tsyn_step_sum(0), H4_step_sum(0), H4_force_sum(0),
#endif
                      sdar_n_groups_new(0), sdar_n_groups_end(0), sdar_n_groups_arti_change(0), sdar_n_groups_merge(0),
#ifdef HARD_COUNT_NO_NEIGHBOR
                      table_n_neighbors(), n_neighbor_zero(0),
#endif
                      use_sym_int(true), is_initialized(false) {
#ifdef HARD_CHECK_ENERGY
                          energy.clear();
#endif
                      }

    //! rescale member changeover and r_search to track the freshly recomputed group c.m. values
    /*! Copy the c.m. r_search (c.m.-velocity based) to the members:
        on the tree step where a group first forms, members were still unmarked
        (binaryID==0) at the per-step r_search refresh and thus carry the
        single-particle value computed with their orbital velocity (|v_orb|*dt
        can exceed the cluster size for tight pairs); without the copy that
        value leaks into the SDAR perturber criterion of the first step.
        Members keep their own-mass changeover (all force paths use the member's
        own, not the c.m.'s); the c.m.-velocity r_search can be smaller than a
        member's r_out, so floor it there to preserve r_search >= r_out.
     */
    template <class Tparticles>
    void syncMemberChangeoverScale(Tparticles& _particles, const PS::F64 _dt_tree) {
        auto& pcm = _particles.cm;
        pcm.calcRSearch(_dt_tree);
        for (int k=0; k<_particles.getSize(); k++) {
            _particles[k].r_search = std::max(pcm.r_search, _particles[k].changeover.getRout());
        }
    }

    //! check parameters
    bool checkParams() {
        ASSERT(manager!=NULL);
        ASSERT(ptcl_origin!=NULL);
        ASSERT(time_origin>=0.0);
        ASSERT(is_initialized);
        return true;
    }

    //! initial integration
    /*!
       @param[in,out] _ptcl: particle array
       @param[in] _n_ptcl: particle number in cluster
       @param[in,out] _ptcl_artificial: artificial particle array, c.m. are kicked 
       @param[in] _n_group: group number in cluster
       @param[in] _n_member_in_group: number of members in each group
       @param[in] _manager: hard manager
       @param[in] _time_origin: initial physical time 
       @param[in] _dt: soft time step
     */
    template <class Tsoft>
    void initial(PtclH4 * _ptcl,
                 const PS::S32 _n_ptcl,
                 Tsoft* _ptcl_artificial,
                 const PS::S32 _n_group,
                 const PS::S32* _n_member_in_group,
                 HardManager* _manager,
                 const PS::F64 _time_origin,
                 const PS::F64 _dt) {

        // ensure the integrator is not used
        ASSERT(ptcl_origin==NULL);
        ASSERT(manager==NULL);
        ASSERT(!is_initialized);

        is_initialized = true;

        // set manager
        manager = _manager;
        time_origin = _time_origin;
        ptcl_origin = _ptcl;

        // dump data if particle id is in record_id_range
        if (manager->record_id_range.getN()>0) {
            for (int i=0; i<_n_ptcl; i++) {
                if (manager->record_id_range.isIn(ptcl_origin[i].id)) {
                    DATADUMPAPP((std::string("object_")+std::to_string(ptcl_origin[i].id)+"."+std::to_string(PS::Comm::getRank())+".tmp").c_str());
                }
            }
        }

#ifdef HARD_DEBUG
        if (_n_ptcl>400) {
            std::cerr<<"Large cluster, n_ptcl="<<_n_ptcl<<" n_group="<<_n_group<<std::endl;
            std::pair<PS::S32,PS::F64> r_search_max={-1,0.0};
            for (PS::S32 i=0; i<_n_ptcl; i++) {
                if(ptcl_origin[i].r_search>r_search_max.second) {
                    r_search_max.first = i;
                    r_search_max.second = ptcl_origin[i].r_search;
                }
            }
            std::cerr<<"Maximum rsearch particle i = "<<r_search_max.first<<"; "
                     <<"id = "<<ptcl_origin[r_search_max.first].id<<"; "
                     <<"mass = "<<ptcl_origin[r_search_max.first].mass<<"; "
                     <<"r_search = "<<ptcl_origin[r_search_max.first].r_search;
            std::cerr<<std::endl;
        }
#endif

        // prepare initial groups with artificial particles
        PS::S32 adr_first_ptcl[_n_group+1];
        PS::S32 n_group_offset[_n_group+1]; // ptcl member offset in ptcl_origin
        n_group_offset[0] = 0;
        for(int i=0; i<_n_group; i++) 
            n_group_offset[i+1] = n_group_offset[i] + _n_member_in_group[i];
        
        auto& ap_manager = manager->ap_manager;
        tidal_tensor_index.resizeNoInitialize(0);
        if (_ptcl_artificial!=NULL) {
            tidal_tensor_index.resizeNoInitialize(_n_ptcl);
            for(int i=0; i<_n_ptcl; i++) tidal_tensor_index[i] = -1;

            for(int i=0; i<_n_group; i++) {
                adr_first_ptcl[i] = i*ap_manager.getArtificialParticleN();
                auto* pi = &(_ptcl_artificial[adr_first_ptcl[i]]);
#ifdef HARD_DEBUG
                ASSERT(ap_manager.getMemberN(pi)==_n_member_in_group[i]);
#endif
                // pre-process for c.m. particle
                auto* pcm = ap_manager.getCMParticles(pi);
                // recover mass
                pcm->mass = pcm->group_data.artificial.getMassBackup();

#ifdef ARTIFICIAL_PARTICLE_DEBUG
                ap_manager.checkConsistence(&ptcl_origin[n_group_offset[i]], &(_ptcl_artificial[adr_first_ptcl[i]]));
#endif
            }

#ifdef HARD_DEBUG
            if(_n_group>0) {
                if(n_group_offset[_n_group]<_n_ptcl)
                    ASSERT(ptcl_origin[n_group_offset[_n_group]].group_data.artificial.isSingle());
                if (_ptcl_artificial!=NULL) assert(ptcl_origin[n_group_offset[_n_group]-1].group_data.artificial.isMember());
                else ASSERT(ptcl_origin[n_group_offset[_n_group]-1].group_data.artificial.isSingle());
            }
#endif
        }
#ifdef HARD_DEBUG
        // when tidal tensor method is used or not isolated binary, artificial particles should exist
        else if(_n_group>0) ASSERT(!manager->tidal_tensor_switcher||_n_ptcl==2); 
#endif

        // single particle start index in ptcl_origin
        PS::S32 i_single_start = n_group_offset[_n_group];
        // number of single particles
        PS::S32 n_single_init = _n_ptcl - i_single_start;
#ifdef HARD_DEBUG
        ASSERT(n_single_init>=0);
#endif

#ifdef HARD_DEBUG
        // check member consistence
        for(int i=0; i<i_single_start; i++) {
            ASSERT(ptcl_origin[i].group_data.artificial.isMember());
            ASSERT(ptcl_origin[i].mass>0);
        }
#endif

#ifdef HARD_DEBUG_PRINT
        std::cerr<<"Hard: n_ptcl: "<<_n_ptcl<<" n_group: "<<_n_group<<std::endl;
#endif

        // manager
        auto& h4_manager = manager->h4_manager;
        auto& ar_manager = manager->ar_manager;
        
        // Only one group with all particles in group
        if(_n_group==1&&n_single_init==0) {
            use_sym_int = true;

            sym_int.manager = &ar_manager;
#ifdef AR_G_FUNC
            sym_int.g_func = ar_manager.g_func;
#endif

            sym_int.particles.setMode(COMM::ListMode::copy);
            const PS::S32 n_members = _n_member_in_group[0];
#ifdef HARD_DEBUG
            ASSERT(n_members == _n_ptcl);
#endif
            sym_int.particles.reserveMem(n_members);
            sym_int.info.reserveMem(n_members);
            //sym_int.perturber.r_crit_sq = h4_manager->r_neighbor_crit*h4_manager->r_neighbor_crit;
            for (PS::S32 i=0; i<n_members; i++) {
                sym_int.particles.addMemberAndAddress(ptcl_origin[i]);
                //sym_int.info.particle_index.addMember(i);
                sym_int.info.r_break_crit = std::max(sym_int.info.r_break_crit,ptcl_origin[i].getRGroup());
                Float r_neighbor_crit = ptcl_origin[i].getRNeighbor();
                sym_int.perturber.r_neighbor_crit_sq = std::max(sym_int.perturber.r_neighbor_crit_sq, r_neighbor_crit*r_neighbor_crit);                
            }
            sym_int.reserveIntegratorMem();
#ifdef PETAR_USE_MPFRC
            sym_int.particles.calcCenterOfMass();
            shiftToCenterOfMassFrameWithPosMP(sym_int.particles);
#endif            
            sym_int.info.generateBinaryTree(sym_int.particles, ar_manager.interaction.gravitational_constant);
#ifdef SOFT_PERT
            if (_ptcl_artificial!=NULL) {
                Tsoft* api=&(_ptcl_artificial[adr_first_ptcl[0]]);
                auto* apcm = ap_manager.getCMParticles(api);
                auto* aptt = ap_manager.getTidalTensorParticles(api);

                tidal_tensor.resizeNoInitialize(1);
                auto& tt = tidal_tensor[0];
                tt.fit(aptt, *apcm, ap_manager.r_tidal_tensor);
                sym_int.perturber.soft_pert=&tt;
                // set tt group id to the total number of particles
                sym_int.perturber.soft_pert->group_id = n_members;
            }
#endif

            // calculate soft_pert_min
            sym_int.perturber.calcSoftPertMin(sym_int.info.getBinaryTreeRoot(), ar_manager.interaction.gravitational_constant);

#ifdef EXTERNAL_HARD
            // hard external perturbation
            sym_int.perturber.global_cm = &sym_int.particles.cm;
#endif
            
            // initial cm acc0, acc1, pot, time and dt
            auto& pcm = sym_int.particles.cm;
            pcm.acc0[0] = pcm.acc0[1] = pcm.acc0[2] = 0.0;
            pcm.acc1[0] = pcm.acc1[1] = pcm.acc1[2] = 0.0;
            pcm.pot = 0.0;
            pcm.time = 0.0;
            pcm.dt   = 0.0;

            // initialization 
            sym_int.initialIntegration(0.0);
            sym_int.info.time_offset = time_origin;
            // (plan item 5 fix, 2026-10-22) the ds estimate moved INTO
            // AR::initialIntegration (restores the documented creation
            // sequence, single source); the former explicit call here is
            // removed as a duplicate.

            // calculate c.m. changeover
            PS::F64 m_fac = pcm.mass*Ptcl::mean_mass_inv;
            pcm.changeover.setR(m_fac, manager->r_in_base, manager->r_out_base);
            syncMemberChangeoverScale(sym_int.particles, _dt);

#ifdef HARD_DEBUG
            if(_ptcl_artificial==NULL) {
                PS::F64 period = sym_int.info.getBinaryTreeRoot().period;
                PS::F64 sd_factor = sym_int.info.getBinaryTreeRoot().slowdown.getSlowDownFactor();
                PS::F64 sd_tmax = manager->ar_manager.slowdown_timescale_max;
                if (1.01*sd_factor*period<=sd_tmax) {
                    std::cerr<<"Warning: isolated binary SD ("<<sd_factor<<") * period ("<<period<<") = "<<period*sd_factor<<"< SD_timescale_max = dt_tree*n_step_per_orbit ("<<sd_tmax<<")"<<std::endl;
                }
            }
#endif
            //check paramters
            ASSERT(sym_int.info.checkParams());
            ASSERT(sym_int.perturber.checkParams());

            bool pre_exit_flag = sym_int.info.checkAndSetBinaryPairIDIter(sym_int.info.getBinaryTreeRoot(),false);

#ifdef ADJUST_GROUP_PRINT
            if (manager->h4_manager.group_info_output.isWriteEnabled() && !pre_exit_flag) {
                // print new group information
                sym_int.printGroupInfo(0, manager->h4_manager.group_info_output, WRITE_WIDTH, &pcm);
            }
#endif


#ifdef HARD_DEBUG_PRINT_TITLE
            sym_int.printColumnTitleAscii(std::cerr, WRITE_WIDTH, sym_int.info.binarytree.getSize());
            std::cerr<<std::endl;
#endif
#ifdef HARD_DEBUG_PRINT
            n_sd = sym_int.info.binarytree.getSize();
            fout_debug.open(output_filename_prefix + "_sdar_" + std::to_string(n_members) + "_" + std::to_string(n_sd) + ".log", std::ofstream::out|std::ofstream::app);
            fout_debug<<std::setprecision(WRITE_PRECISION);
            sym_int.printColumnAscii(fout_debug, WRITE_WIDTH, n_sd);
            fout_debug<<std::endl;
#endif
        }
        else { // use hermite
            use_sym_int = false;

            h4_int.manager = &h4_manager;
            h4_int.ar_manager = &ar_manager;

            h4_int.particles.setMode(COMM::ListMode::link);
            h4_int.particles.linkMemberArray(ptcl_origin, _n_ptcl);

            h4_int.step = h4_manager.step;
            PS::F64 mmax = 0.0;
            for (int k=0; k<_n_ptcl; k++) mmax=std::max(mmax, ptcl_origin[k].mass);
            h4_int.step.eta_4th /= std::pow(mmax*Ptcl::mean_mass_inv, 0.25);

            h4_int.particles.calcCenterOfMass();
#ifdef PETAR_USE_MPFRC
            shiftToCenterOfMassFrameWithPosMP(h4_int.particles);
#else
            h4_int.particles.shiftToCenterOfMassFrame();
#endif            

            PS::S32 n_group_size_max = _n_ptcl+_n_group;
            h4_int.groups.setMode(COMM::ListMode::local);
            h4_int.groups.reserveMem(n_group_size_max);
            h4_int.reserveIntegratorMem();

            auto pcm = h4_int.particles.cm;
            pcm.acc0[0] = pcm.acc0[1] = pcm.acc0[2] = 0.0;
            pcm.acc1[0] = pcm.acc1[1] = pcm.acc1[2] = 0.0;
            pcm.pot = 0.0;
            pcm.time = 0.0;
            pcm.dt   = 0.0;
            
            // initial system 
            h4_int.initialSystemSingle(0.0);
            h4_int.setTimeOffset(time_origin);

#ifdef SOFT_PERT
            // Tidal tensor 
            tidal_tensor.resizeNoInitialize(_n_group+1);
#endif
#ifdef HARD_COUNT_NO_NEIGHBOR
            table_n_neighbors.resizeNoInitialize(_n_ptcl);
            for (int k=0; k<_n_ptcl; k++) table_n_neighbors[k] = 0;
#endif
            
            // add groups
            if (_n_group>0) {
                ASSERT(n_group_offset[_n_group]>0);
                PS::S32 ptcl_index_group[n_group_offset[_n_group]];
                for (PS::S32 i=0; i<n_group_offset[_n_group]; i++) ptcl_index_group[i] = i;
                h4_int.addGroups(ptcl_index_group, n_group_offset, _n_group);

                for (PS::S32 i=0; i<_n_group; i++) {
                    auto& groupi = h4_int.groups[i];

#ifdef SOFT_PERT
                    if (_ptcl_artificial!=NULL) {
                        auto* api = &(_ptcl_artificial[adr_first_ptcl[i]]);
                        auto* apcm = ap_manager.getCMParticles(api);
                        auto* aptt = ap_manager.getTidalTensorParticles(api);

                        // correct pos for t.t. cm (cannot correct, need to keep original frame for reusing tree list mode)
                        //apcm->pos -= h4_int.particles.cm.pos;

                        // fit tidal tensor
                        tidal_tensor[i].fit(aptt, *apcm, ap_manager.r_tidal_tensor);

                        // set tidal_tensor pointer
                        groupi.perturber.soft_pert = &tidal_tensor[i];

                        // set group id of tidal tensor to the n_members used to match tidal tensor and group members
                        // (when the group is removed and added again, the n_members should be the same)
                        groupi.perturber.soft_pert->group_id = groupi.particles.getSize();

                        // same tidal_tensor id to member particle group_data for identification later
                        for (PS::S32 k=0; k<groupi.particles.getSize(); k++) {
                            tidal_tensor_index[n_group_offset[i]+k] = i;
                        }
                    }
#endif
                    // calculate soft_pert_min
                    groupi.perturber.calcSoftPertMin(groupi.info.getBinaryTreeRoot(), ar_manager.interaction.gravitational_constant);

#ifdef EXTERNAL_HARD
                    // hard external perturbation
                    groupi.perturber.global_cm = &h4_int.particles.cm;
#endif

                    // calculate c.m. changeover
                    auto& pcm = groupi.particles.cm;
                    PS::F64 m_fac = pcm.mass*Ptcl::mean_mass_inv;

                    ASSERT(m_fac>0.0);
                    pcm.changeover.setR(m_fac, manager->r_in_base, manager->r_out_base);
                    syncMemberChangeoverScale(groupi.particles, _dt);

                }
            }

            // initialization 
            h4_int.initialIntegration(); // get neighbors and min particles

#ifdef HARD_DEBUG_PRINT
            // AR inner slowdown number
            n_group_sub_init.resizeNoInitialize(_n_group);
            n_group_sub_tot_init=0;
            for (int i=0; i<_n_group; i++) {
#ifdef AR_SLOWDOWN_ARRAY
                n_group_sub_init[i] = h4_int.groups[i].binary_slowdown.getSize();
#else
                n_group_sub_init[i] = h4_int.groups[i].info.binarytree.getSize();
#endif
                n_group_sub_tot_init += n_group_sub_init[i];
            }
#endif

            h4_int.adjustGroups(true);

            const PS::S32 n_init = h4_int.getNInitGroup();
            const PS::S32* group_index = h4_int.getSortDtIndexGroup();
            for(int i=0; i<n_init; i++) {
                auto& groupi = h4_int.groups[group_index[i]];
                // calculate c.m. changeover
                auto& pcm = groupi.particles.cm;
                PS::F64 m_fac = pcm.mass*Ptcl::mean_mass_inv;
                ASSERT(m_fac>0.0);
                pcm.changeover.setR(m_fac, manager->r_in_base, manager->r_out_base);
                syncMemberChangeoverScale(groupi.particles, _dt);

#ifdef EXTERNAL_HARD
                // hard external perturbation
                groupi.perturber.global_cm = &h4_int.particles.cm;
#endif

/*  It is not consistent to use tidal tensor for different group
#ifdef SOFT_PERT                
                // check whether all r_out are same (primoridal or not)
                bool primordial_flag = true;
                PS::F64 r_out_cm = groupi.particles.cm.changeover.getRout();
                for (PS::S32 k=0; k<groupi.particles.getSize(); k++) 
                    if (abs(groupi.particles[k].changeover.getRout()-r_out_cm)>1e-10) {
                        primordial_flag =false;
                        break;
                    }
                if (_n_group>0 && primordial_flag) {
                    // check closed tt and only find consistent changeover 
                    PS::F32 tt_index=groupi.perturber.findCloseSoftPert(tidal_tensor, n_tt, n_group_size_max, groupi.particles.cm, r_out_cm);
                    ASSERT(tt_index<n_tt);
                    // calculate soft_pert_min
                    if (tt_index>=0) 
                        groupi.perturber.calcSoftPertMin(groupi.info.getBinaryTreeRoot(), ar_manager.interaction.gravitational_constant);
#ifdef HARD_DEBUG_PRINT
                    std::cerr<<"Find tidal tensor, group i: "<<group_index[i]<<" pcm.r_out: "<<r_out_cm;
                    std::cerr<<" member.r_out: ";
                    for (PS::S32 k=0; k<groupi.particles.getSize(); k++) 
                        std::cerr<<groupi.particles[k].changeover.getRout()<<" ";
                    std::cerr<<" tidal tensor index: "<<tt_index;
                    std::cerr<<std::endl;
#endif
                    tt_index=0;
                }
#endif
*/
            }

            // changeover-crossing step constraint: the SDAR estimator is changeover-agnostic
            // and returns no limit for force-free particles (outside r_out); without a bound such
            // a particle can cross the whole r_in..r_out ramp in one dt_max step (2026-09-13 IMBH
            // slingshot). Pass the particle's own changeover r_in as the per-slot dt-limit radius;
            // SDAR keeps each step below eta times the flying time across that radius,
            // recomputed from the current c.m.-frame velocity, so the bound stays fresh as
            // the particle moves.
            {
                const PS::S32 n_ptcl_h4 = h4_int.particles.getSize();
                auto* ptcl_h4 = h4_int.particles.getDataAddress();
                for (PS::S32 k=0; k<n_ptcl_h4; k++) {
                    const PS::F64 r_in = ptcl_h4[k].changeover.getRin();
                    if (r_in>0.0) h4_int.setRDtLimitOne(k, r_in);
                }
                const PS::S32 n_group_h4 = h4_int.groups.getSize();
                const PS::S32 offset_group = h4_int.getIndexOffsetGroup();
                auto* group_h4 = h4_int.groups.getDataAddress();
                for (PS::S32 k=0; k<n_group_h4; k++) {
                    const PS::F64 r_in = group_h4[k].particles.cm.changeover.getRin();
                    if (r_in>0.0) h4_int.setRDtLimitOne(k+offset_group, r_in);
                }
            }

            h4_int.initialIntegration();
            h4_int.sortDtAndSelectActParticle();

#ifdef HARD_CHECK_ENERGY
            h4_int.calcEnergySlowDown(true);
#endif

#ifdef HARD_DEBUG_PRINT_TITLE
            h4_int.printColumnTitleAscii(std::cerr, WRITE_WIDTH, n_group_sub_init.getPointer(), n_group_sub_init.size(), n_group_sub_tot_init);
            std::cerr<<std::endl;
#endif
#ifdef HARD_DEBUG_PRINT
            PS::S32 n_members = h4_int.particles.getSize();
            fout_debug.open(output_filename_prefix + "_h4_" + std::to_string(n_members) + "_" + std::to_string(n_group_sub_tot_init) + ".log", std::ofstream::out|std::ofstream::app);
            fout_debug<<std::setprecision(WRITE_PRECISION);
            h4_int.printColumnAscii(fout_debug, WRITE_WIDTH, n_group_sub_init.getPointer(), n_group_sub_init.size(), n_group_sub_tot_init);
            fout_debug<<std::endl;
#endif
        }
        
    }

    //! Integrate system to time
    /*!
      @param [in] _time_end: time to integrate
     */
    void integrateToTime(const PS::F64 _time_end) {
        ASSERT(checkParams());

#ifdef HARD_DUMP
        // dump flag
        bool dump_flag=false;
#endif
        // integration
        if (use_sym_int) {
            sym_interrupt_binary = sym_int.integrateToTime(_time_end);
            auto& bink = sym_int.info.getBinaryTreeRoot();
            
            // case of binary disruption            
            bool reset_flag = (bink.semi < 0 ) && (bink.ecca > 0);

#ifdef STELLAR_EVOLUTION
            if (sym_interrupt_binary.status!=AR::InterruptStatus::none) {
                if (manager->ar_manager.interaction.interrupt_detection_option==1) {
                      if (sym_interrupt_binary.status==AR::InterruptStatus::merge||sym_interrupt_binary.status==AR::InterruptStatus::destroy) {
                            reset_flag = true;
                            sdar_n_groups_merge ++;
                      }
                }

#ifndef BSE_BASE
                // backup binary information if record option is used
                if(manager->ar_manager.interaction.interrupt_detection_option == 2) 
                    sym_interrupt_binary.backupBinaryTreeLocal();
#endif
            }
#endif

            sym_int.info.checkAndSetBinaryPairIDIter(bink, reset_flag);
            if (reset_flag) sdar_n_groups_end ++;

#ifdef ADJUST_GROUP_PRINT
            if (manager->h4_manager.group_info_output.isWriteEnabled() && reset_flag) {
                // print break group information
                auto& pcm = sym_int.particles.cm;
                sym_int.printGroupInfo(1, manager->h4_manager.group_info_output, WRITE_WIDTH, &pcm);
            }
#endif


#ifdef PROFILE
#ifdef HARD_DUMP
            if (sym_int.profile.step_count>manager->ar_manager.step_count_max&&!dump_flag) {
                std::cerr<<"Large isolated AR step cluster found (dump): step: "<<sym_int.profile.step_count<<std::endl;
                std::string dump_name = "dump_large_step_ar_n" + std::to_string(sym_int.particles.getSize());
                DATADUMP(dump_name.c_str());
                dump_flag=true;
            }
#endif
#endif

#ifdef HARD_DEBUG_PRINT
            sym_int.printColumnAscii(fout_debug, WRITE_WIDTH, n_sd);
            fout_debug<<std::endl;
#endif
        }
        else {
#ifdef SOFT_PERT
            PS::S32 n_tt = tidal_tensor.size();
#endif
            // integration loop
            while (h4_int.getTimeInt()<_time_end) {
#ifdef HARD_DEBUG_PRINT
                // count steps
                h4_int.countStepHist();
#endif

                // integrate groups
                h4_int.integrateGroupsOneStep();

#ifdef HARD_COUNT_NO_NEIGHBOR
                checkNeighborExist();
#endif

                // integrate singles
                h4_int.integrateSingleOneStepAct();
                h4_int.adjustGroups(false);

                const PS::S32 n_init_group = h4_int.getNInitGroup();
                const PS::S32* group_index = h4_int.getSortDtIndexGroup();
                for(int i=0; i<n_init_group; i++) {
                    auto& groupi = h4_int.groups[group_index[i]];
                    // calculate c.m. changeover
                    auto& pcm = groupi.particles.cm;
                    PS::F64 m_fac = pcm.mass*Ptcl::mean_mass_inv;
                    ASSERT(m_fac>0.0);
                    pcm.changeover.setR(m_fac, manager->r_in_base, manager->r_out_base);
                    syncMemberChangeoverScale(groupi.particles, _time_end);
                    // crossing bound for the new group c.m. slot (see initial())
                    h4_int.setRDtLimitOne(group_index[i]+h4_int.getIndexOffsetGroup(), pcm.changeover.getRin());

#ifdef EXTERNAL_HARD
                    // hard external perturbation
                    groupi.perturber.global_cm = &h4_int.particles.cm;
#endif

#ifdef SOFT_PERT                
                    if (tidal_tensor_index.size()>0) {
                        // find corresponding tidal tensor if exist
                        PS::S32 first_member_index = getParticleIndexFromGroupMember(groupi, 0);
                        ASSERT(first_member_index>=0&&first_member_index<h4_int.particles.getSize());

                        PS::S32 tt_index = tidal_tensor_index[first_member_index];
                        ASSERT(tt_index>=-1&&tt_index<n_tt);

                        if (tt_index>=0&&tt_index<n_tt) {
                            PS::S32 n_members = groupi.particles.getSize();
                            TidalTensor* tidal_tensor_i = &tidal_tensor[tt_index];

                            // check whether n member is consistent
                            if (int(tidal_tensor_i->group_id) == n_members) {
                                // check member group_data to find whether all member has the same tidal tensor id
                                bool tt_consistent = true;
                                for (PS::S32 k=1; k<n_members; k++) {
                                    PS::S32 member_index = getParticleIndexFromGroupMember(groupi, k);
                                    ASSERT(member_index>=0&&member_index<h4_int.particles.getSize());
                                    if (tt_index != tidal_tensor_index[member_index]) {
                                        tt_consistent = false;
                                        break;
                                    }
                                }

                                // if all match, set group tidal tensor 
                                if (tt_consistent) groupi.perturber.soft_pert = tidal_tensor_i;
                            }
                        }
                    }

                    /* not used anymore 
                    // check whether all r_out are same (primoridal or not)
                    bool primordial_flag = true;
                    PS::F64 r_out_cm = groupi.particles.cm.changeover.getRout();
                    for (PS::S32 k=0; k<groupi.particles.getSize(); k++) 
                        if (abs(groupi.particles[k].changeover.getRout()-r_out_cm)>1e-10) {
                            primordial_flag =false;
                            break;
                        }

                    if (n_tt>0 && primordial_flag) {
                        // check closed tt and only find consistent changeover 
                        PS::F32 tt_index=groupi.perturber.findCloseSoftPert(tidal_tensor, n_tt, n_group_size_max, groupi.particles.cm, r_out_cm);
                        ASSERT(tt_index<n_tt);
                        // calculate soft_pert_min
                        if (tt_index>=0) 
                            groupi.perturber.calcSoftPertMin(groupi.info.getBinaryTreeRoot(),ar_manager.interaction.gravitational_constant);
#ifdef HARD_DEBUG_PRINT
                        std::cerr<<"Find tidal tensor, group i: "<<group_index[i]<<" pcm.r_out: "<<groupi.particles.cm.changeover.getRout();
                        std::cerr<<" member.r_out: ";
                        for (PS::S32 k=0; k<groupi.particles.getSize(); k++) 
                            std::cerr<<groupi.particles[k].changeover.getRout()<<" ";
                        std::cerr<<" tidal tensor index: "<<tt_index;
                        std::cerr<<std::endl;
#endif

                    }
                    */
#endif
                }
                ASSERT(n_init_group<=h4_int.getNActGroup());

/* Not consistent, should not shift
#ifdef SOFT_PERT
                // update c.m. for Tidal tensor
                if (n_tt>0) {
                    for(int i=n_init_group; i<n_act_group; i++) {
                        auto& groupi = h4_int.groups[group_index[i]];
                        if (groupi.perturber.soft_pert!=NULL) 
                            groupi.perturber.soft_pert->shiftCM(groupi.particles.cm.pos);
                    }
                }
#endif
*/
                // initial after groups are modified
                h4_int.initialIntegration();
                h4_int.modifySingleParticles();
                h4_int.sortDtAndSelectActParticle();

#ifdef PROFILE
#ifdef HARD_DUMP
                if (h4_int.profile.ar_step_count>manager->ar_manager.step_count_max&&!dump_flag) {
                    std::cerr<<"Large H4-AR step cluster found (dump): step: "<<h4_int.profile.ar_step_count<<std::endl;
                    std::string dump_name = "dump_large_step_h4_n" + std::to_string(h4_int.particles.getSize()) + "_g" + std::to_string(h4_int.getNGroup());
                    DATADUMP(dump_name.c_str());
                    dump_flag=true;
                } 
#endif
#endif                

#ifdef HARD_DEBUG_PRINT
                PS::F64 dt_max = 0.0;
                PS::S32 n_group = h4_int.getNGroup();
                PS::S32 n_single = h4_int.getNSingle();
                if (n_group>0) dt_max = h4_int.groups[h4_int.getSortDtIndexGroup()[n_group-1]].particles.cm.dt;
                if (n_single>0) dt_max = std::max(dt_max, h4_int.particles[h4_int.getSortDtIndexSingle()[n_single-1]].dt);
                ASSERT(dt_max>0.0);
                PS::F64 time_ratio = std::llround(h4_int.getTimeInt()/dt_max)*HARD_DEBUG_PRINT_FEQ;
                if ( int(time_ratio) - time_ratio == 0) {
                    h4_int.calcEnergySlowDown(false);

                    h4_int.printColumnAscii(fout_debug, WRITE_WIDTH, n_group_sub_init.getPointer(), n_group_sub_init.size(), n_group_sub_tot_init);
                    fout_debug<<std::endl;

                    PS::F64 de_sd   = h4_int.getEnergyErrorSlowDown();
                    if (abs(de_sd/std::max(1.0,abs(h4_int.getEtotSlowDownRef()))) > manager->energy_error_max) {
                        std::cerr<<"Hard energy significant!"
                                 <<"  dE_SD/Etot_SD "<<de_sd/h4_int.getEtotSlowDownRef()
                                 <<"  Ekin: "<<h4_int.getEkin()
                                 <<"  Epot: "<<h4_int.getEpot()
                                 <<"  Ekin_SD: "<<h4_int.getEkinSlowDown()
                                 <<"  Epot_SD: "<<h4_int.getEpotSlowDown()
                                 <<"  Etot_SD_ref: "<<h4_int.getEtotSlowDownRef()
                                 <<"  dE: "<<h4_int.getEnergyError()
                                 <<"  dE_change: "<<h4_int.getDEChangeCum()
                                 <<"  dE_change_binary: "<<h4_int.getDEChangeBinaryInterrupt()
                                 <<"  dE_change_single: "<<h4_int.getDEChangeModifySingle()
                                 <<"  dE_SD: "<<de_sd
                                 <<"  dE_SD_change: "<<h4_int.getDESlowDownChangeCum()
                                 <<"  dE_SD_change_binary: "<<h4_int.getDESlowDownChangeBinaryInterrupt()
                                 <<"  dE_SD_change_single: "<<h4_int.getDESlowDownChangeModifySingle()
                                 <<std::endl;
#ifdef HARD_DUMP
                        DATADUMP("hard_dump");
#endif
                        ///abort();
                    }
                    h4_int.printStepHist();
                    h4_int.profile.stephist.clear();
                }
#endif
            }

        }
    }

#ifdef HARD_COUNT_NO_NEIGHBOR
    //! check whether the closest neighbor is < r_out
    void checkNeighborExist() {
        PS::S32 index_offset_group = h4_int.getIndexOffsetGroup();
        PS::S32 n_act_single = h4_int.getNActSingle();
        PS::S32* act_single_index = h4_int.getSortDtIndexSingle();
        for (int k=0; k<n_act_single; k++) {
            PS::S32 i = act_single_index[k];
            ASSERT(i>=0&&i<h4_int.particles.getSize());
            PS::S32 j = h4_int.neighbors[i].r_min_index;
            ASSERT(j<h4_int.particles.getSizeMax()+h4_int.groups.getSize());
            if (j<0) continue;
            PS::F64 rij2 = h4_int.neighbors[i].r_min_sq;
            PS::F64 r_out_i = h4_int.particles[i].changeover.getRout();
            PS::F64 r_out_j = (j<index_offset_group)? h4_int.particles[j].changeover.getRout() : h4_int.groups[j-index_offset_group].particles.cm.changeover.getRout();
            if (rij2<std::max(r_out_i, r_out_j)) table_n_neighbors[i]++;
        }
        PS::S32 n_act_group = h4_int.getNActGroup();
        PS::S32* act_group_index = h4_int.getSortDtIndexGroup();
        for (int k=0; k<n_act_group; k++) {
            PS::S32 i = act_group_index[k];
            ASSERT(i>=0&&i<h4_int.particles.getSizeMax()+h4_int.groups.getSize());
            PS::S32 j = h4_int.groups[i].perturber.r_min_index;
            ASSERT(j<h4_int.particles.getSizeMax()+h4_int.groups.getSize());
            if (j<0) continue;
            PS::F64 rij2 = h4_int.groups[i].perturber.r_min_sq;
            PS::F64 r_out_i = h4_int.groups[i].particles.cm.changeover.getRout();
            PS::F64 r_out_j = (j<index_offset_group)? h4_int.particles[j].changeover.getRout() : h4_int.groups[j-index_offset_group].particles.cm.changeover.getRout();
            if (rij2<std::max(r_out_i, r_out_j)) {
                for (int ki=0; ki<h4_int.groups[i].particles.getSize(); ki++) {
                    PS::S32 ki_index = h4_int.groups[i].info.particle_index[ki];
                    ASSERT(ki_index>=0&&ki_index<table_n_neighbors.size());
                    table_n_neighbors[ki_index]++;
                }
            }
        }
    }
#endif

#ifdef PETAR_USE_MPFRC
    // shift to c.m. frame with quadruple-precision position vecotor pos_mp
    /*! @param[in,out] particles: particle group to do the c.m .shift, update pos
    */
    template <class Tpgroup>
    void shiftToCenterOfMassFrameWithPosMP(Tpgroup& particles) {
        mprealVec cm_pos = {particles.cm.pos.x, particles.cm.pos.y, particles.cm.pos.z};
        mprealVec pi_pos;
        for (int k=0; k < particles.getSize(); k++) {
            pi_pos.combine(particles[k].pos, particles[k].pos_high);
            particles[k].pos = pi_pos - cm_pos;
            particles[k].vel -= particles.cm.vel;
        }
        particles.setIsOriginFrameFlag(false);
    }

    // shift to original frame with quadruple-precision position vecotor pos_mp
    /*! @param[in,out] particles: particle group to do the c.m .shift, update pos
    */
    template <class Tpgroup>
    void shiftToOriginFrameWithPosMP(Tpgroup& particles) {
        mprealVec pi_pos;    
        for (int k=0; k < particles.getSize(); k++){
            pi_pos = particles[k].pos;
            pi_pos += particles.cm.pos;
            pi_pos.split(particles[k].pos, particles[k].pos_high);
            particles[k].vel += particles.cm.vel;
        }
        particles.setIsOriginFrameFlag(true);
    }
#endif

    //! drift c.m. of the cluster and of artifical particles and write back data to original particle array
    /*!
       @param[in] _time_end: integration ending time (initial time is fixed to 0)
       @param[in,out] _ptcl_artificial: artificial particle array
       @param[in] _n_group: number of groups with artificial particles
     */
    template <class Tsoft>
    void driftClusterAndArtificialCMAndWriteBack(const PS::F64 _time_end,
                                                Tsoft* _ptcl_artificial,
                                                const PS::S32 _n_group) {
        ASSERT(checkParams());
#ifdef HARD_CHECK_ENERGY
        PS::F64 ekin, epot, ekin_sd, epot_sd;
#endif
        if (use_sym_int) {

            auto& pcm = sym_int.particles.cm;
            auto& bink = sym_int.info.getBinaryTreeRoot();
            pcm.pos += pcm.vel * _time_end;

            ASSERT(!std::isinf(pcm.vel[0]));
            ASSERT(!std::isnan(pcm.vel[0]));

#ifdef HARD_CHECK_ENERGY
            // correct cm kinetic energy
            auto& vcm = pcm.vel;
            Float dm = bink.mass - pcm.mass;
            Float de_kin = 0.5*dm*(vcm[0]*vcm[0]+vcm[1]*vcm[1]+vcm[2]*vcm[2]);
            auto& vbin = bink.vel;
            de_kin += bink.mass*(vbin[0]*vcm[0]+vbin[1]*vcm[1]+vbin[2]*vcm[2]);
#ifdef RECORD_CM_IN_HEADER
            {
                PS::F64vec vcm_s(vcm[0], vcm[1], vcm[2]);
                PS::F64vec vbin_s(vbin[0], vbin[1], vbin[2]);
                de_kin += manager->status->pcm.calcDEKinFrameShift(bink.mass, vcm_s + vbin_s, pcm.mass, vcm_s);
            }
#endif
#endif
            // copyback

#ifdef PETAR_USE_MPFRC
            shiftToOriginFrameWithPosMP(sym_int.particles);
#else
            sym_int.particles.shiftToOriginFrame();
#endif
            sym_int.particles.template writeBackMemberAll<PtclH4>();

            PS::S32 n_members = sym_int.particles.getSize();
/*            
#ifdef DISK_STAR_MERGER
            // 2026-09-16 fix (tsalm2p3 NaN crash, see PETAR_HARD_DEBUG_NOTES case 2):
            // Do NOT overwrite the remnant position/velocity with the whole-cluster c.m.
            // When the cluster contains the SMBH, the c.m. is dominated by the SMBH, so the
            // remnant is placed next to the SMBH; redistributeStar() then spawns the new
            // star at |cm - center| ~ 0.1 AU from the SMBH and the AR integration of such a
            // 1e8:1 pair produces NaN.
            // writeBackMemberAll() already restores the correct merger-site position, and
            // the drift before redistributeStar() is limited to < 1 tree step (measured
            // ~2 AU at r~9000 AU, negligible for the rebirth radius).
            // If the c.m. velocity is ever needed to orient the rebirth orbital plane,
            // use the merging *pair* c.m. (local disk motion) instead of the cluster c.m.
            for (PS::S32 i=0; i<n_members; i++) {
                auto& pi = ptcl_origin[i];
                if (pi.mass==0.0) {
                    manager->ar_manager.interaction.disk_star_merger_manager.setRemnantOrbitToCM(pi, pcm);
                }
            }
#endif
*/

            // drift artificial particles and move particle mass to backup mass
            if (_ptcl_artificial!=NULL) {
                // in case of merge or destroy, need to indicate that artificial particle is changed (removed)
                if (sym_interrupt_binary.status==AR::InterruptStatus::merge ||
                    sym_interrupt_binary.status==AR::InterruptStatus::destroy) {
                    sdar_n_groups_arti_change ++;
                }
                else {
                    auto& ap_manager = manager->ap_manager;
                    if (bink.semi > 0.0) {
                        // update new cm. pos and vel for binarytree root                
                        bink.pos = pcm.pos;
                        bink.vel = pcm.vel;
                        ap_manager.updateArtificialParticles(_ptcl_artificial, bink);
#ifdef ARTIFICIAL_PARTICLE_DEBUG                
                        ap_manager.checkConsistence(ptcl_origin, _ptcl_artificial);
#endif

                        // set mass back to backup mass                
                        for (int i=0; i<n_members; i++) {
                            auto& pi = ptcl_origin[i];
                            ASSERT(!pi.group_data.artificial.isUnused());
                            pi.group_data.artificial.setMassBackup(pi.mass);
                            pi.mass = 0.0; // set mass to zero
                        }
                    } else {
                        // binary became unbound (semi <= 0), mark for group dissolution
                        sdar_n_groups_arti_change ++;
                    }
                }
            }    

#ifdef HARD_DEBUG
            for (PS::S32 i=0; i<n_members; i++) {
                auto& pi = ptcl_origin[i];
#ifdef STELLAR_EVOLUTION
                if (pi.mass==0.0) {
                    ASSERT(pi.group_data.artificial.isMember() || pi.group_data.artificial.isUnused());
                    continue;
                }
#ifdef BSE_BASE
                ASSERT(pi.star.tphys<=time_origin+_time_end);
#endif

#endif

                ASSERT(!std::isinf(pi.pos[0]));
                ASSERT(!std::isnan(pi.pos[0]));
                ASSERT(!std::isinf(pi.vel[0]));
                ASSERT(!std::isnan(pi.vel[0]));
            }
#endif

#ifdef PROFILE
            sdar_substep_sum += sym_int.profile.step_count;
#endif
#ifdef HARD_CHECK_ENERGY
            ekin    = sym_int.getEkin();
            epot    = sym_int.getEpot();
            energy.de = sym_int.getEnergyError();
            ASSERT(!std::isnan(energy.de));
            energy.de_change_cum = sym_int.getDEChangeBinaryInterrupt() + de_kin;
            energy.de_change_binary_interrupt = sym_int.getDEChangeBinaryInterrupt();
#if (defined AR_SLOWDOWN_ARRAY) || (defined AR_SLOWDOWN_TREE)
            ekin_sd = sym_int.getEkinSlowDown();
            epot_sd = sym_int.getEpotSlowDown();
            energy.de_sd = sym_int.getEnergyErrorSlowDown();
            energy.de_sd_change_cum = sym_int.getDESlowDownChangeCum() + de_kin;
            energy.de_sd_change_binary_interrupt = sym_int.getDESlowDownChangeBinaryInterrupt();
#else
            ekin_sd = ekin;
            epot_sd = epot;
            energy.de_sd = energy.de;
            energy.de_sd_change_cum = energy.de_change_cum;
            energy.de_sd_change_binary_interrupt = energy.de_change_binary_interrupt;
#endif
#endif
        }
        else {
#ifdef HARD_CHECK_ENERGY
            // PS: writeBackGroupMembers is done inside calcEnergySlowDown
            h4_int.calcEnergySlowDown(false);
#else
            h4_int.writeBackGroupMembers();
#endif
            auto& pcm = h4_int.particles.cm;
            pcm.pos += pcm.vel * _time_end;

#ifdef PETAR_USE_MPFRC
            shiftToOriginFrameWithPosMP(h4_int.particles);
#else
            h4_int.particles.shiftToOriginFrame();
#endif

/*
#ifdef DISK_STAR_MERGER
            // 2026-09-16 fix (tsalm2p3 NaN crash, see PETAR_HARD_DEBUG_NOTES case 2):
            // Do NOT overwrite the remnant position/velocity with the whole-cluster c.m.
            // When the cluster contains the SMBH, the c.m. is dominated by the SMBH, so the
            // remnant is placed next to the SMBH; redistributeStar() then spawns the new
            // star at |cm - center| ~ 0.1 AU from the SMBH and the AR integration of such a
            // 1e8:1 pair produces NaN.
            // writeBackMemberAll() already restores the correct merger-site position, and
            // the drift before redistributeStar() is limited to < 1 tree step (measured
            // ~2 AU at r~9000 AU, negligible for the rebirth radius).
            // If the c.m. velocity is ever needed to orient the rebirth orbital plane,
            // use the merging *pair* c.m. (local disk motion) instead of the cluster c.m.
            auto& h4_pcm = h4_int.particles.cm;
            for (PS::S32 i=0; i<h4_int.particles.getSize(); i++) {
                auto& pi = ptcl_origin[i];
                if (pi.mass==0.0) 
                    manager->ar_manager.interaction.disk_star_merger_manager.setRemnantOrbitToCM(pi, h4_pcm);
            }
#endif
*/

            // back up center of mass pos and vel
            PS::F64vec cm_pos_org = pcm.pos;
            PS::F64vec cm_vel_org = pcm.vel;
#ifdef  HARD_CHECK_ENERGY
            // update cm kinetic energy change
            Float mcm_bk = pcm.mass;
            h4_int.particles.calcCenterOfMass();
            Float dm = pcm.mass - mcm_bk;
            Float de_kin = 0.5*dm*(cm_vel_org[0]*cm_vel_org[0]+cm_vel_org[1]*cm_vel_org[1]+cm_vel_org[2]*cm_vel_org[2]);
            Float dcm_vel[3] = {pcm.vel[0] - cm_vel_org[0], pcm.vel[1] - cm_vel_org[1], pcm.vel[2] - cm_vel_org[2]};
            de_kin += pcm.mass*(dcm_vel[0]*cm_vel_org[0]+dcm_vel[1]*cm_vel_org[1]+dcm_vel[2]*cm_vel_org[2]);
            // quadratic completion (same rationale as the Hermite interrupt-side de_kin):
            // exact c.m. kinetic change needs + 0.5*pcm.mass*|dcm_vel|^2, which is of the
            // natal-kick energy scale when the c.m. is recoiled by a kick (2026-11-03)
            de_kin += 0.5*pcm.mass*(dcm_vel[0]*dcm_vel[0]+dcm_vel[1]*dcm_vel[1]+dcm_vel[2]*dcm_vel[2]);
#ifdef RECORD_CM_IN_HEADER
            de_kin += manager->status->pcm.calcDEKinFrameShift(pcm.mass, PS::F64vec(pcm.vel[0], pcm.vel[1], pcm.vel[2]),
                                                               mcm_bk, cm_vel_org);
#endif

            ekin    = h4_int.getEkin();
            epot    = h4_int.getEpot();
            energy.de += h4_int.getEnergyError(); // notice += should be used since de may change before when changeover potential energy correction exist
            ASSERT(!std::isnan(energy.de));
            energy.de_change_cum = h4_int.getDEChangeCum() + de_kin;
            energy.de_change_binary_interrupt = h4_int.getDEChangeBinaryInterrupt();
            energy.de_change_modify_single = h4_int.getDEChangeModifySingle();
#if (defined AR_SLOWDOWN_ARRAY) || (defined AR_SLOWDOWN_TREE)
            ekin_sd = h4_int.getEkinSlowDown();
            epot_sd = h4_int.getEpotSlowDown();
            energy.de_sd += h4_int.getEnergyErrorSlowDown();
            energy.de_sd_change_cum = h4_int.getDESlowDownChangeCum() + de_kin;
            energy.de_sd_change_binary_interrupt = h4_int.getDESlowDownChangeBinaryInterrupt();
            energy.de_sd_change_modify_single = h4_int.getDESlowDownChangeModifySingle();
#else
            ekin_sd = ekin;
            epot_sd = epot;
            energy.de_sd = energy.de;
            energy.de_sd_change_cum = energy.de_change_cum;
            energy.de_sd_change_binary_interrupt = energy.de_change_binary_interrupt;
            energy.de_sd_change_modify_single = energy.de_change_modify_single;
#endif
#endif
            if (_ptcl_artificial!=NULL) {
                bool group_arti_update_list[_n_group];
                for (PS::S32 i=0; i<_n_group; i++) group_arti_update_list[i] = false;

                auto& ap_manager = manager->ap_manager;
                for (PS::S32 k=0; k<h4_int.getNGroup(); k++) {
                    auto& groupk = h4_int.groups[k];

                    // check whether soft_pert exist                    
                    if (groupk.perturber.soft_pert != NULL) {

                        // check whether group match artifical particles
                        PS::S32 first_member_index = getParticleIndexFromGroupMember(groupk, 0);
                        ASSERT(first_member_index>=0&&first_member_index<h4_int.particles.getSize());
                        PS::S32 index_arti = tidal_tensor_index[first_member_index];
                        PS::S32 adr_arti = index_arti*ap_manager.getArtificialParticleN();
                        PS::S32 n_member_from_arti = ap_manager.getMemberN(&_ptcl_artificial[adr_arti]);
                        PS::S32 n_member_from_group = groupk.particles.getSize();

                        // check n_member match
                        if (n_member_from_arti != n_member_from_group) {
                            continue;
                        }

                        // check member tidal tensor id match
                        bool unmatch_flag = false;
                        for (int i=0; i<n_member_from_group; i++) {
                            PS::S32 member_index = getParticleIndexFromGroupMember(groupk, i);
                            ASSERT(member_index>=0&&member_index<h4_int.particles.getSize());
                            PS::S32 tt_index = tidal_tensor_index[member_index];
                            if (tt_index != index_arti) {
                                unmatch_flag = true;
                                break;
                            }
                        }
                        if (unmatch_flag) continue;

                        // open (hyperbolic) roots have no valid elliptic artificial-particle
                        // sampling; skip the refresh (like the isolated path) and leave
                        // group_arti_update_list unset so the artificial set is flagged
                        // changed and genuinely regenerated next adjustment
                        auto& bink = groupk.info.getBinaryTreeRoot();
                        if (bink.semi <= 0.0) continue;

                        // update new cm. pos and vel for binarytree root
                        bink.pos += groupk.particles.cm.pos + cm_pos_org;
                        bink.vel += groupk.particles.cm.vel + cm_vel_org;

                        ap_manager.updateArtificialParticles(&_ptcl_artificial[adr_arti], groupk.info.getBinaryTreeRoot());

                        // set mass back to backup mass                
                        const int n_members = groupk.particles.getSize();
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                        PtclHard ptcl_origin_list[n_members];
                        for (int i=0; i<n_members; i++) {
                            ptcl_origin_list[i] = *groupk.particles.getMemberOriginAddress(i);
                        }
                        ap_manager.checkConsistence(ptcl_origin_list, &_ptcl_artificial[adr_arti]);
#endif
                        for (int i=0; i<n_members; i++) {
                            auto* pi = groupk.particles.getMemberOriginAddress(i);
                            pi->group_data.artificial.setMassBackup(pi->mass);
                            pi->mass = 0.0; // set mass to zero
                        }

                        group_arti_update_list[index_arti] = true;
                    }
                }

                // count number of artificial particles not updated (disrupted/changed groups)        
                for (PS::S32 i=0; i<_n_group; i++) {
                    if (!group_arti_update_list[i]) sdar_n_groups_arti_change ++;
                }
                        
            }

#ifdef HARD_DEBUG
            const PS::S32* group_index = h4_int.getSortDtIndexGroup();
            for(PS::S32 i=0; i<h4_int.getNGroup(); i++) {
                const PS::S32 k =group_index[i];
                ASSERT(h4_int.groups[k].particles.cm.changeover.getRout()>0);

                const PS::S32 n_member = h4_int.groups[k].particles.getSize();
                //const PS::S32 id_first = h4_int.groups[k].particles.getMemberOriginAddress(0)->id;
                for (PS::S32 j=0; j<n_member; j++) {
                    auto* pj = h4_int.groups[k].particles.getMemberOriginAddress(j);
#ifdef STELLAR_EVOLUTION
                    if (pj->mass==0.0) {
                        ASSERT(pj->group_data.artificial.getMassBackup()!=0.0);
                    }
                    //    ASSERT(pj->group_data.artificial.isUnused());
                    //    continue;
                    //}
#ifdef BSE_BASE
                    ASSERT(pj->star.tphys<=time_origin+_time_end);
#endif

#endif
                    ASSERT(!std::isinf(pj->pos[0]));
                    ASSERT(!std::isnan(pj->pos[0]));
                    ASSERT(!std::isinf(pj->vel[0]));
                    ASSERT(!std::isnan(pj->vel[0]));
                }
            }

            const PS::S32* single_index = h4_int.getSortDtIndexSingle();
            for (PS::S32 i=0; i<h4_int.getNSingle(); i++) {
                auto& pi = h4_int.particles[single_index[i]];
#ifdef STELLAR_EVOLUTION
                if (pi.mass==0.0) {
                    ASSERT(pi.group_data.artificial.isUnused());
#ifdef BSE_BASE
                    ASSERT(pi.star.tphys<=time_origin+_time_end);
#endif
                    continue;
                }

#endif
                ASSERT(!std::isinf(pi.pos[0]));
                ASSERT(!std::isnan(pi.pos[0]));
                ASSERT(!std::isinf(pi.vel[0]));
                ASSERT(!std::isnan(pi.vel[0]));
            }
#endif

#ifdef PROFILE
            //sdar_substep_sum += Aint.getNsubstep();
            H4_step_sum += h4_int.profile.hermite_single_step_count + h4_int.profile.hermite_group_step_count;
            H4_force_sum += h4_int.profile.hermite_single_interact_count + h4_int.profile.hermite_group_interact_count;
            sdar_substep_sum += h4_int.profile.ar_step_count;
            sdar_tsyn_step_sum += h4_int.profile.ar_step_count_tsyn;

            if (h4_int.profile.ar_step_count>manager->ar_manager.step_count_max) {
                std::cerr<<"Large AR step cluster found: total step: "<<h4_int.profile.ar_step_count<<std::endl;
                //DATADUMP("dump_large_step");
            } 
#endif
            sdar_n_groups_new += h4_int.profile.new_group_count;
            sdar_n_groups_end += h4_int.profile.break_group_count;
            sdar_n_groups_merge += h4_int.profile.merge_group_count;

#ifdef HARD_COUNT_NO_NEIGHBOR
            for (PS::S32 i=0; i<table_n_neighbors.size(); i++) {
                if(table_n_neighbors[i] == 0) n_neighbor_zero++;
            }
#endif

#ifdef AR_DEBUG_PRINT
            for (PS::S32 i=0; i<h4_int.getNGroup(); i++) {
                const PS::S32 k= group_index[i];
                auto& groupk = h4_int.groups[k];
                auto& bink = groupk.info.getBinaryTreeRoot();
                std::cerr<<"Group k:"<<std::setw(2)<<k
                         <<" N_member: "<<std::setw(4)<<groupk.particles.getSize()
                         <<" step: "<<std::setw(12)<<groupk.profile.step_count_sum
                         <<" step(tsyn): "<<std::setw(10)<<groupk.profile.step_count_tsyn_sum
//                         <<" step(sum): "<<std::setw(12)<<h4_int.profile.ar_step_count
//                         <<" step_tsyn(sum): "<<std::setw(12)<<h4_int.profile.ar_step_count_tsyn
                         <<" Soft_Pert: "<<std::setw(20)<<groupk.perturber.soft_pert_min
                         <<" Pert_In: "<<std::setw(20)<<bink.slowdown.getPertIn()
                         <<" Pert_Out: "<<std::setw(20)<<bink.slowdown.getPertOut()
                         <<" SD: "<<std::setw(20)<<bink.slowdown.getSlowDownFactor()
                         <<" SD(org): "<<std::setw(20)<<bink.slowdown.getSlowDownFactorOrigin()
                         <<" semi: "<<std::setw(20)<<bink.semi
                         <<" ecc: "<<std::setw(20)<<bink.ecc
                         <<" period: "<<std::setw(20)<<bink.period
                         <<" NB: "<<std::setw(4)<<groupk.perturber.neighbor_address.getSize()
                         <<std::endl;
#ifdef HARD_DUMP
                if (groupk.profile.step_count_tsyn_sum>10000) {
                    DATADUMP("hard_dump");
                }
#endif
            }
#endif
        }

#ifdef HARD_CHECK_ENERGY
        energy.ekin_sd_correction = ekin_sd - ekin;
        energy.epot_sd_correction = epot_sd - epot;
        // exclude the slowdown energy change due to the turn off of slowdown
        energy.de_sd_change_cum  -= energy.ekin_sd_correction + energy.epot_sd_correction;

#ifdef HARD_DEBUG_PRINT
        std::cerr<<"Hard Energy: "
                 <<"  Ekin: "<<ekin
                 <<"  Ekin_SD: "<<ekin_sd
                 <<"  Epot: "<<epot
                 <<"  Epot_SD: "<<epot_sd
                 <<"  dE: "<<energy.de
                 <<"  dE_change: "<<energy.de_change_cum
                 <<"  dE_change_binary: "<<energy.de_change_binary_interrupt
                 <<"  dE_change_single: "<<energy.de_change_modify_single
                 <<"  dE_SD: "<<energy.de_sd
                 <<"  dE_SD_change: "<<energy.de_sd_change_cum
                 <<"  dE_SD_change_binary: "<<energy.de_sd_change_binary_interrupt
                 <<"  dE_SD_change_single: "<<energy.de_sd_change_modify_single
                 <<"  H4_step_sum: "<<H4_step_sum
                 <<"  H4_force_sum: "<<H4_force_sum
                 <<"  sdar_substep_sum: "<<sdar_substep_sum
                 <<"  sdar_tsyn_step_sum: "<<sdar_tsyn_step_sum
                 <<std::endl;
        fout_debug.close();
#endif        
        if (abs(energy.de_sd/std::max(1.0,abs(ekin_sd+epot_sd))) > manager->energy_error_max) {
            std::cerr<<"Hard energy significant !"
                     <<" dE_SD: "<<energy.de_sd
                     <<" dE_SD/Etot_SD: "<<energy.de_sd/(ekin_sd+epot_sd)
                     <<std::endl;
#ifdef HARD_DUMP
            // one pathological system can trip this every tree step; dump at most
            // once per system per output interval (set from -o in petar.hpp).
            // Fingerprint = order-independent 64-bit hash of the bound-group member
            // ids (all cluster ids when no group exists): distinct from other
            // systems yet stable against single-particle membership wobble
            auto splitmix64 = [](PS::S64 x) -> PS::S64 {
                x += 0x9e3779b97f4a7c15LL;
                x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9LL;
                x = (x ^ (x >> 27)) * 0x94d049bb133111ebLL;
                return x ^ (x >> 31);
            };
            PS::S64 event_key = 0;
            if (!use_sym_int && h4_int.getNGroup()>0) {
                for (int k=0; k<h4_int.getNGroup(); k++) {
                    auto& groupk = h4_int.groups[k];
                    for (int j=0; j<groupk.particles.getSize(); j++)
                        event_key += splitmix64(static_cast<PtclH4*>(groupk.particles.getMemberOriginAddress(j))->id);
                }
            }
            else {
                const int n_event = use_sym_int ? sym_int.particles.getSize() : h4_int.particles.getSize();
                for (int i=0; i<n_event; i++) event_key += splitmix64(ptcl_origin[i].id);
            }
            if (hard_dump.allowEventDump(event_key, time_origin)) {
                // expose the system fingerprint in the filename to distinguish events of different systems
                char key_hex[19];
                std::snprintf(key_hex, sizeof(key_hex), "%016llx", static_cast<unsigned long long>(event_key));
                std::string dump_name = "hard_large_energy";
                if (use_sym_int)
                    dump_name += "_ar_" + std::to_string(sym_int.particles.getSize());
                else
                    dump_name += "_h4_n" + std::to_string(h4_int.particles.getSize()) + "_g" + std::to_string(h4_int.getNGroup());
                dump_name += "_k";
                dump_name += key_hex;
                DATADUMP(dump_name.c_str());
            }
#endif
            //abort();
        }
#endif

    }

    //! record interrupt binary information to a list
    /*! 
        @param[out] interrput_list: the list to store interrupted binaries
     */
    void recordInterruptBinaries(PS::ReallocatableArray<AR::InterruptBinary<PtclHard>> & interrupt_list) {
        if (use_sym_int) {
            if (sym_interrupt_binary.status!=AR::InterruptStatus::none) { 
#pragma omp critical
                {
                    interrupt_list.push_back(sym_interrupt_binary);
                }
            }
        }
        else {
            int n_interrupt = h4_int.getNInterrupt();
            for (int i=0; i<n_interrupt; i++) {
                auto& interrupt_binary = h4_int.getInterruptInfo(i);
#pragma omp critical
                {
                    interrupt_list.push_back(interrupt_binary);
                }
            }
        }
    }

    //! Get particle index from a group member address
    /*!
        @param[in] member_addr: address of the group member particle
        @return particle index in the original particle array
        */
    template <class Tgroup>
    PS::S32 getParticleIndexFromGroupMember(const Tgroup& group, const PS::S32 index) {
        return static_cast<PS::S32>((PtclH4*)group.particles.getMemberOriginAddress(index) - ptcl_origin);
    }
    

    //! clear function
    void clear() {
        sym_int.clear();
        h4_int.clear();
        manager = NULL;
        tidal_tensor.resizeNoInitialize(0);
        tidal_tensor_index.resizeNoInitialize(0);
        time_origin = 0;
        ptcl_origin = NULL;
        is_initialized = false;

#ifdef PROFILE
        sdar_substep_sum = 0;
        sdar_tsyn_step_sum = 0;
        H4_step_sum = 0;
        H4_force_sum = 0;
#endif
        sdar_n_groups_new = 0;
        sdar_n_groups_end = 0;
        sdar_n_groups_arti_change = 0;
        sdar_n_groups_merge = 0;
#ifdef HARD_COUNT_NO_NEIGHBOR
        table_n_neighbors.resizeNoInitialize(0);
        n_neighbor_zero = 0;
#endif
#ifdef HARD_CHECK_ENERGY
        energy.clear();
#endif

    }       

};

//! Hard system
class SystemHard{
private:
    PS::F64 time_origin_; // physical origin time
    PS::F64 time_write_back_; // time of writing back data
    
    PS::ReallocatableArray<PtclH4> ptcl_hard_;                        // particle data
    PS::ReallocatableArray<PS::F64vec> ptcl_soft_acc_cache_;          // soft acceleration cache aligned with ptcl_hard_
    PS::ReallocatableArray<PS::S32> n_ptcl_in_cluster_;               // number of particles in one cluster
    PS::ReallocatableArray<PS::S32> n_ptcl_in_cluster_disp_;          // boundary of particle cluster
    PS::ReallocatableArray<PS::S32> n_group_in_cluster_;              // number of groups in one cluster
    PS::ReallocatableArray<PS::S32> n_group_in_cluster_offset_;       // boundary of groups in n_member_in_group_ and adr_first_ptcl_arti_in_cluster_
    PS::ReallocatableArray<PS::S32> n_member_in_group_;               // number of members in each group
    PS::ReallocatableArray<PS::S32> n_member_in_group_offset_;        // number of members in group index offest in each cluster (for n_meber_in_group_, notice in each cluster, the first offset is zero)
    PS::ReallocatableArray<PS::S32> adr_first_ptcl_arti_in_cluster_;  // address of the first artificial particle in each groups
    PS::ReallocatableArray<PS::S32> i_cluster_changeover_update_;     // cluster index that has member need changeover update
    PS::ReallocatableArray<AR::InterruptBinary<PtclHard>> interrupt_list_; // interrupt binary information list
    PS::S32 n_group_member_remote_; // number of members in groups but in remote nodes

    struct OPLessIDCluster{
        template<class T> bool operator() (const T & left, const T & right) const {
            return left.id_cluster < right.id_cluster;
        }
    };


public:
    PS::ReallocatableArray<COMM::BinaryTree<PtclH4,COMM::Binary>> binary_table;
    HardManager* manager;

#ifdef HARD_DEBUG_PRINT
    std::string output_filename_prefix;
#endif

#ifdef PROFILE
    PS::S64 sdar_substep_sum;
    PS::S64 sdar_tsyn_step_sum;
    PS::S64 sdar_n_groups;
    PS::S64 sdar_n_groups_iso;
    PS::S64 H4_step_sum;
    PS::S64 H4_force_sum;
#endif
    PS::S64 sdar_n_groups_new;
    PS::S64 sdar_n_groups_end;
    PS::S64 sdar_n_groups_arti_change;
    PS::S64 sdar_n_groups_merge;
#ifdef HARD_COUNT_NO_NEIGHBOR
    PS::S64 n_neighbor_zero;
#endif
#ifdef HARD_CHECK_ENERGY
    HardEnergy energy;
#endif

    //! check paramters
    bool checkParams() {
        ASSERT(manager!=NULL);
        ASSERT(manager->checkParams());
        return true;
    }

private:

    //! collect member particle index, set member parameters
    /*! Set type to member (backup mass) and mass to zero, update changeover and rsearch
      Collect member particle address (index) in _par.group_list;
      backup mass of member particle and set mass to zero
      @param[in,out] _par: parameter container 
      @param[in,out] _ptcl: member particle
     */
    template <class Tchp, class Tptcl>
    static void collectGroupMemberAdrAndSetMemberParametersIter(Tchp& _par, Tptcl*& _ptcl) {
        _par.group_list[_par.n++] = _ptcl - _par.adr_ref;
#ifdef HARD_DEBUG
        assert(_ptcl->mass>0.0);
#endif
        if (_par.pcm_id<0) { // isolated binary case
            _ptcl->group_data.artificial.setParticleTypeToMember(_ptcl->mass);
        }
        else { // with artificial particles
            _ptcl->group_data.artificial.setParticleTypeToMember(_ptcl->mass, - (_par.pcm_id+1));
            _ptcl->mass = 0.0;
        }
        // Members keep their own-mass changeover throughout the group lifetime:
        // all force paths (AR perturbation, Hermite resolved/CM-mode) use the member's
        // own changeover; the CM-mode weight takes max(CM.rout, member.rout) = CM's,
        // so the member's smaller r_out only sharpens its own resolved-mode transition.
        // This removes the formation/breakup changeover jump and the ex-member rescale.
    }


    //! calculate binary parameters
    /*! get new changeover, rsearch, id for c.m.
     */
    template <class Tchp, class Tptcl>    static PS::S64 calcBinaryIDChangeOverAndRSearchIter (Tchp& _par, const PS::S64& _id1, const PS::S64& _id2, COMM::BinaryTree<Tptcl,COMM::Binary>& _bin) {
        // set bin id as the left member id
        // _id1==-1 is the initial status, once id is obtained, it is bin.id of left member
        if (_id1<0) _bin.id = _bin.getLeftMember()->id;
        else _bin.id = _id1;
        if (_id2<0) _bin.id = std::min(_bin.id, _bin.getRightMember()->id);
        else _bin.id = std::min(_bin.id, _id2);
#ifdef ARTIFICIAL_PARTICLE_DEBUG
        assert(_bin.id>0);
#endif
        //set changeover to the same (root) one
        _bin.changeover.setR(_bin.mass*_par.mean_mass_inv, _par.rin, _par.rout);

        // calculate rsearch
        assert(!std::isinf(_bin.vel[0]));
        assert(!std::isnan(_bin.vel[0]));
        _bin.Ptcl::calcRSearch(_par.dt_tree);
        
        return _bin.id;
    }

    //! correct force and potential for soft force with changeover function
    /*!
      @param[in,out] _pi: particle for correction
      @param[in] _pj: j particle to calculate correction
     */
    template <class Tpi, class Tpj>
    static void calcAccPotShortWithLinearCutoff(Tpi& _pi,
                                                const Tpj& _pj) {
        const PS::F64 G = ForceSoft::grav_const;
        const PS::F64 eps_sq = EPISoft::eps * EPISoft::eps;

        const PS::F64vec dr = _pi.pos - _pj.pos;
        const PS::F64 dr2 = dr * dr;
        const PS::F64 dr2_eps = dr2 + eps_sq;
        const PS::F64 drinv = 1.0/sqrt(dr2_eps);
        PS::F64 gmor = G*_pj.mass * drinv;
        const PS::F64 drinv2 = drinv * drinv;
        const PS::F64 gmor3 = gmor * drinv2;
        const PS::F64 dr_eps = drinv * dr2_eps;
        const PS::F64 k = 1.0 - ChangeOver::calcAcc0WTwo(_pi.changeover, _pj.changeover, dr_eps);

        // linear cutoff 
#if  (! defined P3T_64BIT)  || (defined USE_GPU)
        const PS::F32 r_out_32 = EPISoft::r_out;
        const PS::F32 r_out2_32 = r_out_32 * r_out_32;
        PS::F32vec ri_32 = PS::F32vec(_pi.pos.x, _pi.pos.y, _pi.pos.z);
        PS::F32vec rj_32 = PS::F32vec(_pj.pos.x, _pj.pos.y, _pj.pos.z);
        PS::F32vec dr_32 = ri_32 - rj_32;
        PS::F32 dr2_eps_32 = dr_32*dr_32 + (PS::F32)eps_sq;
        const PS::F32 dr2_max_32 = (dr2_eps_32 > r_out2_32) ? dr2_eps_32 : r_out2_32;
        const PS::F32 drinv_max_32 = 1.0/sqrt(dr2_max_32);
        const PS::F32 gmor_max = (PS::F32)G * (PS::F32)_pj.mass * drinv_max_32;
        const PS::F32 drinv2_max_32 = drinv_max_32*drinv_max_32;
        const PS::F32 gmor3_max = gmor_max * drinv2_max_32;

        // correct to changeover soft acceleration
        _pi.acc -= gmor3*k*dr - gmor3_max*dr_32;
#else
        const PS::F64 r_out = EPISoft::r_out;
        const PS::F64 r_out2 = r_out * r_out;
        const PS::F64 dr2_max = (dr2_eps > r_out2) ? dr2_eps : r_out2;
        const PS::F64 drinv_max = 1.0/sqrt(dr2_max);
        const PS::F64 gmor_max = G*_pj.mass * drinv_max;
        const PS::F64 drinv2_max = drinv_max*drinv_max;
        const PS::F64 gmor3_max = gmor_max * drinv2_max;

        // correct to changeover soft acceleration
        _pi.acc -= (gmor3*k - gmor3_max)*dr;
#endif

        auto& pj_artificial = _pj.group_data.artificial;
        const PS::F64 kpot  = 1.0 - ChangeOver::calcPotWTwo(_pi.changeover, _pj.changeover, dr_eps, true);
        // single, remove linear cutoff, obtain changeover soft and total potential
        if (pj_artificial.isSingle()) {
            //_pi.pot_soft -= dr2_eps>r_out2? 0.0: (gmor*kpot  - gmor_max);   
            _pi.pot_soft -= gmor*kpot  - gmor_max;
            _pi.pot_tot -= (gmor - gmor_max);
        }
        // member, mass is zero, use backup mass
        else if (pj_artificial.isMember()) {
            gmor = G*pj_artificial.getMassBackup()*drinv;
            //_pi.pot_soft -= dr2_eps>r_out2? 0.0: (gmor*kpot  - gmor_max);   
            _pi.pot_soft -= gmor*kpot  - gmor_max;
            _pi.pot_tot -= (gmor  - gmor_max);
        }
        // (orbitial) artificial, should be excluded in potential calculation, since it is inside neighbor, gmor_max cancel it to 0.0
        else {
            _pi.pot_soft += gmor_max; 
            _pi.pot_tot  += gmor_max; 
        }
#ifdef ONLY_SOFT
        _pi.pot_tot = _pi.pot_soft;
#endif
    }

    //! correct force and potential for changeover function change
    /*!
      @param[in,out] _pi: particle for correction
      @param[in] _pj: j particle to calculate correction
     */
    template <class Tpi, class Tpj>
    static void calcAccChangeOverCorrection(Tpi& _pi,
                                            const Tpj& _pj) {
        const PS::F64 G = ForceSoft::grav_const;
        const PS::F64 eps_sq = EPISoft::eps * EPISoft::eps;

        const PS::F64vec dr = _pi.pos - _pj.pos;
        const PS::F64 dr2 = dr * dr;
#ifdef HARD_DEBUG
        assert(dr2>0.0);
#endif
        const PS::F64 dr2_eps = dr2 + eps_sq;
        const PS::F64 drinv = 1.0/sqrt(dr2_eps);
        const PS::F64 gmor = G*_pj.mass * drinv;
        const PS::F64 drinv2 = drinv * drinv;
        const PS::F64 gmor3 = gmor * drinv2;
        const PS::F64 dr_eps = drinv * dr2_eps;

        // old
        const PS::F64 kold = 1.0 - ChangeOver::calcAcc0WTwo(_pi.changeover, _pj.changeover, dr_eps);

        // new
        ChangeOver chinew, chjnew;
        chinew.setR(_pi.changeover.getRin()*_pi.changeover.r_scale_next, _pi.changeover.getRout()*_pi.changeover.r_scale_next);
        chjnew.setR(_pj.changeover.getRin()*_pj.changeover.r_scale_next, _pj.changeover.getRout()*_pj.changeover.r_scale_next);
        const PS::F64 knew = 1.0 - ChangeOver::calcAcc0WTwo(chinew, chjnew, dr_eps);

        // correct to changeover soft acceleration
        _pi.acc -= gmor3*(knew-kold)*dr;
    }

#ifdef KDKDK_4TH
    template <class Tpi, class Tpj>
    static void calcAcorrShortWithLinearCutoff(Tpi& _pi,
                                               const Tpj& _pj) {
        const PS::F64 G = ForceSoft::grav_const;
        const PS::F64 eps_sq = EPISoft::eps * EPISoft::eps;

        const PS::F64vec dr = _pi.pos - _pj.pos;
        const PS::F64vec da = _pi.acc - _pj.acc;
        const PS::F64 dr2 = dr * dr;
        const PS::F64 dr2_eps = dr2 + eps_sq;
        const PS::F64 drda = dr*da;
        const PS::F64 drinv = 1.0/sqrt(dr2_eps);
        const PS::F64 gmor = G*_pj.mass * drinv;
        const PS::F64 drinv2 = drinv * drinv;
        const PS::F64 gmor3 = gmor * drinv2;
        const PS::F64 dr_eps = drinv * dr2_eps;
        const PS::F64 alpha = drda*drinv2;

        const PS::F64 k = 1.0 - ChangeOver::calcAcc0WTwo(_pi.changeover, _pj.changeover, dr_eps);
        // drdot should not be included here (thus set to 1.0), since kdot is used for gradient not time derivative
        const PS::F64 kdot = - ChangeOver::calcAcc1WTwo(_pi.changeover, _pj.changeover, dr_eps, 1.0); 

        // linear cutoff
#if  (! defined P3T_64BIT) || (defined USE_GPU)
        const PS::F32 r_out_32 = EPISoft::r_out;
        const PS::F32 r_out2_32 = r_out_32 * r_out_32;
        PS::F32vec ri_32 = PS::F32vec(_pi.pos.x, _pi.pos.y, _pi.pos.z);
        PS::F32vec rj_32 = PS::F32vec(_pj.pos.x, _pj.pos.y, _pj.pos.z);
        PS::F32vec ai_32 = PS::F32vec(_pi.acc.x, _pi.acc.y, _pi.acc.z);
        PS::F32vec aj_32 = PS::F32vec(_pj.acc.x, _pj.acc.y, _pj.acc.z);
        PS::F32vec dr_32 = ri_32 - rj_32;
        PS::F32vec da_32 = ai_32 - aj_32;
        PS::F32 dr2_eps_32 = dr_32*dr_32 + (PS::F32)eps_sq;
        const PS::F32 drda_32 = dr_32*da_32;
        const PS::F32 dr2_max_32 = (dr2_eps_32 > r_out2_32) ? dr2_eps_32 : r_out2_32;
        const PS::F32 drinv_max_32 = 1.0/sqrt(dr2_max_32);
        const PS::F32 gmor_max_32 = (PS::F32)G * (PS::F32)_pj.mass * drinv_max_32;
        const PS::F32 drinv2_max_32 = drinv_max_32*drinv_max_32;
        const PS::F32 gmor3_max_32 = gmor_max_32 * drinv2_max_32;
        const PS::F32 alpha_max_32 = drda_32 * drinv2_max_32;
        const PS::F32vec acorr_max = gmor3_max_32 * (da_32 - 3.0*alpha_max_32 * dr_32);
#else
        const PS::F64 r_out = EPISoft::r_out;
        const PS::F64 r_out2 = r_out * r_out;
        const PS::F64 dr2_max = (dr2_eps > r_out2) ? dr2_eps : r_out2;
        const PS::F64 drinv_max = 1.0/sqrt(dr2_max);
        const PS::F64 gmor_max = G*_pj.mass * drinv_max;
        const PS::F64 drinv2_max = drinv_max*drinv_max;
        const PS::F64 gmor3_max = gmor_max * drinv2_max;
        const PS::F64 alpha_max = drda * drinv2_max;
        const PS::F64vec acorr_max = gmor3_max * (da - 3.0*alpha_max * dr);
#endif

        const PS::F64vec acorr_k = gmor3 * (k*da - (3.0*k - kdot*dr_eps)*alpha * dr);

        _pi.acorr -= 2.0 * (acorr_k - acorr_max);
        //acci + dt_kick * dt_kick * acorri /48; 
    }
#endif

    //! soft force correction use tree neighbor search for one particle
    /*
      @param[in,out] _psoft: particle in global system need to be corrected for acc and pot
      @param[in] _tree: tree for force
      @param[in] _acorr_flag: flag to do acorr for KDKDK_4TH case
     */
    template <class Tpsoft, class Ttree, class Tepj>
    static void correctForceWithCutoffTreeNeighborOneParticleImp(Tpsoft& _psoft, 
                                                                 Ttree& _tree,
                                                                 const bool _acorr_flag=false) {
        PS::F64 G = ForceSoft::grav_const;
        Tepj * ptcl_nb = NULL;
        PS::S32 n_ngb = _tree.getNeighborListOneParticle(_psoft, ptcl_nb);
#ifdef HARD_DEBUG
        assert(n_ngb >= 1);
#endif
        // self-potential correction 
        // no correction for orbital artificial particles because the potential are not used for any purpose
        // no correction for member particles because their mass is zero during the soft force calculation, the self-potential contribution is also zero.
        // for binary without artificial particles, correction is needed.
        if (_psoft.group_data.artificial.isSingle() || (_psoft.group_data.artificial.isMember() && _psoft.getParticleCMAddress()<0)) {
            PS::F64 pot_cor = G*_psoft.mass/EPISoft::r_out;
            _psoft.pot_tot  += pot_cor;
            _psoft.pot_soft += pot_cor;
            
        }

        // loop neighbors
        for(PS::S32 k=0; k<n_ngb; k++){
            if (ptcl_nb[k].id == _psoft.id) continue;

#ifdef KDKDK_4TH
            if(_acorr_flag) 
                calcAcorrShortWithLinearCutoff(_psoft, ptcl_nb[k]);
            else
#endif
                calcAccPotShortWithLinearCutoff(_psoft, ptcl_nb[k]);
        }
//#ifdef STELLAR_EVOLUTION
//        // correct soft potential energy of one particle change due to mass change
//        correctSoftPotMassChangeOneParticle(_psoft);
//#endif
    }

    //! soft force correction for artificial particles in one cluster
    /* 1. Correct cutoff for artificial particles
       2. The c.m. force is substracted from tidal tensor force
       @param[in,out] _sys: global particle system, acc is updated
       @param[in] _ptcl_local: particle in systme_hard
       @param[in] _adr_real_start: real particle start address in _ptcl_local
       @param[in] _adr_real_end:   real particle end (+1) address in _ptcl_local
       @param[in] _n_group:  number of groups in cluster
       @param[in] _adr_first_ptcl_arti_in_cluster: address of the first artificial particle in each groups
       @param[in] _acorr_flag: flag to do acorr for KDKDK_4TH case
     */
    template <class Tsys>
    void correctForceWithCutoffArtificialOneClusterImp(Tsys& _sys, 
                                                       const PtclH4* _ptcl_local,
                                                       const PS::S32 _adr_real_start,
                                                       const PS::S32 _adr_real_end,
                                                       const PS::S32 _n_group,
                                                       const PS::S32* adr_first_ptcl_arti_in_cluster_,
                                                       const bool _acorr_flag) {

        auto& ap_manager = manager->ap_manager;
        for (int j=0; j<_n_group; j++) {  // j: j_group
            PS::S32 j_start = adr_first_ptcl_arti_in_cluster_[j];
#ifdef ARTIFICIAL_PARTICLE_DEBUG
            // if tidal tensor is used, only one group with a binary can avoid using tidal tensor
            if (j_start<0) assert(!manager->tidal_tensor_switcher||(_n_group==1&&_adr_real_end-_adr_real_start==2));
#endif
            if (j_start<0) continue;
            auto* p_arti_j = &(_sys[j_start]);
            auto* pj = ap_manager.getTidalTensorParticles(p_arti_j);

            auto correctionLoop = [&](const PS::S32 k) {
                // loop orbital artificial particle
                for (int kj=0; kj<_n_group; kj++) { // group
                    PS::S32 kj_start = adr_first_ptcl_arti_in_cluster_[kj];
                    if (kj_start<0) continue;
                    auto* porb_kj = ap_manager.getOrbitalParticles(&_sys[kj_start]);

                    // particle arti orbital
                    for (int kk=0; kk<ap_manager.getOrbitalParticleN(); kk++) {
                        if(&porb_kj[kk]==&(pj[k])) continue; //avoid same particle
#ifdef KDKDK_4TH
                        if(_acorr_flag) 
                            calcAcorrShortWithLinearCutoff(pj[k], porb_kj[kk]);
                        else
#endif
                            calcAccPotShortWithLinearCutoff(pj[k], porb_kj[kk]);
                    }
                }

                // loop real particle
                for (int kj=_adr_real_start; kj<_adr_real_end; kj++) {
#ifdef KDKDK_4TH
                    if(_acorr_flag) {
                        PS::S64 adr_kj = _ptcl_local[kj].adr_org;
                        if (adr_kj>=0) {
                            calcAcorrShortWithLinearCutoff(pj[k], _sys[adr_kj]);
                        }
                        else {
                            FPSoft pj_loc;
                            pj_loc.DataCopy(_ptcl_local[kj]);
                            pj_loc.acc = ptcl_soft_acc_cache_[kj];
                            calcAcorrShortWithLinearCutoff(pj[k], pj_loc);
                        }
                    }
                    else
#endif
                        calcAccPotShortWithLinearCutoff(pj[k], _ptcl_local[kj]);
                }
            };

            // loop all tidal tensor particles 
            for (int k=0; k<ap_manager.getTidalTensorParticleN(); k++) {  
                // k: k_ptcl_arti
                correctionLoop(k);
            }

            // for c.m. particle
            pj = ap_manager.getCMParticles(p_arti_j);
            correctionLoop(0);
            
            // The c.m.-force subtraction belongs to the force-evaluation phase only:
            // the measure-point accs are refreshed once per tree step (kick-phase
            // correction). The KDKDK_4TH gradient pass (treeSoftGradient, acorr_flag=true)
            // runs at the half step reusing the tree and must NOT subtract again —
            // a second subtraction on the not-yet-refreshed accs leaks the c.m.
            // acceleration into the 3rd-order tensor with gain ~1/dc^2
            // (plan-tt-tree-channel-inner-binary-degradation F13; 2026-10-27).
            if (!_acorr_flag) ap_manager.correctArtficialParticleForce(p_arti_j);
        }
    }

    //! soft force correction completely use tree neighbor search
    /* @param[in,out] _sys: global particle system, acc is updated
       @param[in] _tree: tree for force
       @param[in] _ptcl_local: particle in systme_hard, only used to get adr_org
       @param[in] _n_ptcl: total number of particles in all clusters
       @param[in] _adr_ptcl_artificial_start: start address of artificial particle in _sys
       @param[in] _acorr_flag: flag to do acorr for KDKDK_4TH case
    */
    template <class Tsys, class Tpsoft, class Ttree, class Tepj>
    void correctForceWithCutoffTreeNeighborImp(Tsys& _sys, 
                                               Ttree& _tree, 
                                               const PtclH4* _ptcl_local,
                                               const PS::S32 _n_ptcl,
                                               const PS::S32 _adr_ptcl_artificial_start,
                                               const bool _acorr_flag=false) { 
        // for real particle
#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<_n_ptcl; i++) {
            PS::S64 adr = _ptcl_local[i].adr_org;
            if(adr>=0) correctForceWithCutoffTreeNeighborOneParticleImp<Tpsoft, Ttree, Tepj>(_sys[adr], _tree, _acorr_flag);
        }

        // for artificial particle
        const PS::S32 n_tot = _sys.getNumberOfParticleLocal();
#pragma omp parallel for schedule(dynamic)
        for (int i=_adr_ptcl_artificial_start; i<n_tot; i++) 
            correctForceWithCutoffTreeNeighborOneParticleImp<Tpsoft, Ttree, Tepj>(_sys[i], _tree, _acorr_flag);

        auto& ap_manager = manager->ap_manager;
        const PS::S32 n_artificial_per_group = ap_manager.getArtificialParticleN();
#ifdef HARD_DEBUG
        assert((n_tot-_adr_ptcl_artificial_start)%n_artificial_per_group==0);
#endif
#pragma omp parallel for schedule(dynamic)
        for (int i=_adr_ptcl_artificial_start; i<n_tot; i+=n_artificial_per_group)
            // c.m. subtraction only in the force-evaluation phase (see
            // correctForceWithCutoffArtificialOneClusterImp for the acorr rationale)
            if (!_acorr_flag) ap_manager.correctArtficialParticleForce(&(_sys[i]));

    }

public:

    SystemHard(){
        manager = NULL;
#ifdef PROFILE
        sdar_substep_sum = 0;
        sdar_tsyn_step_sum =0;
        sdar_n_groups = 0;
        sdar_n_groups_iso = 0;
        H4_step_sum = 0;
        H4_force_sum = 0;
#endif
        sdar_n_groups_new = 0;
        sdar_n_groups_end = 0;
        sdar_n_groups_arti_change = 0;
        sdar_n_groups_merge = 0;
#ifdef HARD_COUNT_NO_NEIGHBOR
        n_neighbor_zero = 0;
#endif
#ifdef HARD_CHECK_ENERGY
        energy.clear();
#endif
        //        PS::S32 n_threads = PS::Comm::getNumberOfThread();
    }


    void initializeForOneCluster(const PS::S32 n){
#ifdef HARD_DEBUG
        assert(n<ARRAY_ALLOW_LIMIT);
#endif        
        ptcl_hard_.resizeNoInitialize(n);
    }

    ////////////////////////
    // for NON-ISOLATED CLUSTER
    template<class Tsys, class Tptcl, class Tmediator>
    void setPtclForConnectedCluster(const Tsys & sys,
                                    const PS::ReallocatableArray<Tmediator> & med,
                                    const PS::ReallocatableArray<Tptcl> & ptcl_recv){
        ptcl_hard_.clearSize();
        ptcl_soft_acc_cache_.clearSize();
        n_ptcl_in_cluster_.clearSize(); // clear befor break this function
        for(PS::S32 i=0; i<med.size(); i++){
            if(med[i].adr_sys_ < 0) continue;
            if(med[i].rank_send_ != PS::Comm::getRank()) continue;
            const auto & p = sys[med[i].adr_sys_];
            ptcl_hard_.push_back(PtclHard(p, med[i].id_cluster_, med[i].adr_sys_));
#ifdef HARD_DEBUG
            assert(med[i].adr_sys_<sys.getNumberOfParticleLocal());
            if(p.mass==0&&p.group_data.artificial.isUnused()) {
                std::cerr<<"Error: unused particle is selected! i="<<i<<"; med[i].adr_sys="<<med[i].adr_sys_<<std::endl;
                abort();
            }
#endif
        }

        for(PS::S32 i=0; i<ptcl_recv.size(); i++){
            const Tptcl & p = ptcl_recv[i];
            ptcl_hard_.push_back(PtclHard(p, p.id_cluster, -(i+1)));
#ifdef HARD_DEBUG
            if(p.mass==0&&p.group_data.artificial.isUnused()) {
                std::cerr<<"Error: receive usused particle! i="<<i<<std::endl;
                abort();
            }
#endif
        }

        if(ptcl_hard_.size() == 0) return;
        std::sort(ptcl_hard_.getPointer(), ptcl_hard_.getPointer(ptcl_hard_.size()), 
                  OPLessIDCluster());
        PS::S32 n_tot = ptcl_hard_.size();
        ptcl_soft_acc_cache_.resizeNoInitialize(n_tot);
        for(PS::S32 i=0; i<n_tot; i++) {
            const PS::S64 adr = ptcl_hard_[i].adr_org;
            if (adr>=0) ptcl_soft_acc_cache_[i] = sys[adr].acc;
            else        ptcl_soft_acc_cache_[i] = ptcl_recv[-(adr+1)].acc;
        }
        PS::S32 id_cluster_ref = -999;
        for(PS::S32 i=0; i<n_tot; i++){
            if(id_cluster_ref != ptcl_hard_[i].id_cluster){
                id_cluster_ref = ptcl_hard_[i].id_cluster;
                n_ptcl_in_cluster_.push_back(0);
            }
            n_ptcl_in_cluster_.back()++;
        }
        PS::S32 n_cluster = n_ptcl_in_cluster_.size();
#ifdef HARD_DEBUG
        assert(n_cluster<ARRAY_ALLOW_LIMIT);
#endif        
        n_ptcl_in_cluster_disp_.resizeNoInitialize(n_cluster+1);
        n_ptcl_in_cluster_disp_[0] = 0;
        for(PS::S32 i=0; i<n_cluster; i++){
#ifdef HARD_DEBUG
            assert(n_ptcl_in_cluster_[i]>1);
#endif
            n_ptcl_in_cluster_disp_[i+1] = n_ptcl_in_cluster_disp_[i] + n_ptcl_in_cluster_[i];
        }

        interrupt_list_.resizeNoInitialize(0);
    }


    // for NON-ISOLATED CLUSTER
    ////////////////////////

    PS::S32 getGroupPtclRemoteN() const{
        return n_group_member_remote_;
    }

    PS::ReallocatableArray<PtclH4> & getPtcl() {
        return ptcl_hard_;
    }

    PS::S32 getNumberOfClusters() const{
        return n_ptcl_in_cluster_.size();
    }

    PS::S32 getNumberOfInterruptBinaries() const {
        return interrupt_list_.size();
    }

    const AR::InterruptBinary<PtclHard>& getInterruptBinary(const std::size_t i) const {
        return interrupt_list_[i];
    }

    PS::S32* getClusterNumberOfMemberList(const std::size_t i=0) const{
        return n_ptcl_in_cluster_.getPointer(i);
    }

    PS::S32* getClusterNumberOfMemberListOffset(const std::size_t i=0) const{
        return n_ptcl_in_cluster_disp_.getPointer(i);
    }

    PS::S32* getGroupNumberOfMemberList(const std::size_t i=0) const{
        return n_group_in_cluster_.getPointer(i);
    }

    PS::S32* getGroupNumberOfMemberListOffset(const std::size_t i=0) const{
        return n_group_in_cluster_offset_.getPointer(i);
    }

    PS::S32* getAdrPtclArtFirstList(const std::size_t i=0) const{
        return adr_first_ptcl_arti_in_cluster_.getPointer(i);
    }

    PS::S32 getNClusterChangeOverUpdate() const {
        return i_cluster_changeover_update_.size();
    }

    void setTimeOrigin(const PS::F64 _time_origin){
        time_origin_ = _time_origin;
    }

    void updateTimeWriteBack() {
        time_write_back_ = time_origin_;
    }

    PS::F64 getTimeOrigin() const {
        return time_origin_;
    }

    //void setParam(const PS::F64 _rbin,
    //              const PS::F64 _rout,
    //              const PS::F64 _rin,
    //              const PS::F64 _eps,
    //              const PS::F64 _dt_limit_hard,
    //              const PS::F64 _dt_min_hard,
    //              const PS::F64 _eta,
    //              const PS::F64 _time_origin,
    //              const PS::F64 _sd_factor,
    //              const PS::F64 _v_max,
    //              // const PS::F64 _gmin,
    //              // const PS::F64 _m_avarage,
    //              const PS::S64 _id_offset,
    //              const PS::S32 _n_split){
    //    /// Set chain pars (L.Wang)
    //    Int_pars_.rin  = _rin;
    //    Int_pars_.rout = _rout;
    //    Int_pars_.r_oi_inv = 1.0/(_rout-_rin);
    //    Int_pars_.r_A      = (_rout-_rin)/(_rout+_rin);
    //    Int_pars_.pot_off  = (1.0+Int_pars_.r_A)/_rout;
    //    Int_pars_.eps2  = _eps*_eps;
    //    Int_pars_.r_group = _rbin;
    //    /// Set chain pars (L.Wang)
    //    dt_limit_hard_ = _dt_limit_hard;
    //    dt_min_hard_   = _dt_min_hard;
    //    eta_s_ = _eta*_eta;
    //    sdfactor_ = _sd_factor;
    //    v_max_ = _v_max;
    //    time_origin_ = _time_origin;
    //  //      gamma_ = std::pow(1.0/_gmin,0.33333);
    //    // r_search_single_ = _rsearch; 
    //    //r_group_           = _rbin;
    //    // m_average_ = _m_avarage;
    //    manager->n_split = _n_split;
    //    id_offset_ = _id_offset;
    //}

//    void updateRSearch(PtclH4* ptcl_org,
//                       const PS::S32* ptcl_list,
//                       const PS::S32 n_ptcl,
//                       const PS::F64 dt_tree) {
//        for (PS::S32 i=0; i<n_ptcl; i++) {
//            ptcl_org[ptcl_list[i]].calcRSearch(dt_tree);
//        }
//    }

//////////////////
// for one cluster
    template<class Tsys>
    void setPtclForOneClusterOMP(const Tsys & sys, 
                                 const PS::ReallocatableArray<PS::S32> & adr_array){
        // for one cluster
        const PS::S32 n = adr_array.size();
        //ptcl_hard_.resizeNoInitialize(n);
        //n_ptcl_in_cluster_.resizeNoInitialize(n);
#pragma omp parallel for 
        for(PS::S32 i=0; i<n; i++){
            PS::S32 adr = adr_array[i];
            ptcl_hard_[i].DataCopy(sys[adr]);
            // the soft system never maintains the Hermite state (acc0/acc1/pot/time/dt);
            // unset fields (observed NaN from IC) poison paths that do not re-initialize them
            ptcl_hard_[i].acc0[0] = ptcl_hard_[i].acc0[1] = ptcl_hard_[i].acc0[2] = 0.0;
            ptcl_hard_[i].acc1[0] = ptcl_hard_[i].acc1[1] = ptcl_hard_[i].acc1[2] = 0.0;
            ptcl_hard_[i].pot = 0.0;
            ptcl_hard_[i].time = 0.0;
            ptcl_hard_[i].dt = 0.0;
            ptcl_hard_[i].adr_org = adr;
            //n_ptcl_in_cluster_[i] = 1;
        }
    }


    //! integrate one isolated particle
    /*! integrate one isolated particle and calculate new r_search
      @param[in] _dt: tree time step
     */
    void driveForOneClusterOMP(const PS::F64 _dt) {
        const PS::S32 n = ptcl_hard_.size();

#pragma omp parallel for
        for(PS::S32 i=0; i<n; i++){
            auto& pi = ptcl_hard_[i];

#ifdef EXTERNAL_HARD
            auto& ext_force = manager->h4_manager.interaction.ext_force;
            if (ext_force.isEnabled()) {
                H4::ForceH4 fi;
                PS::F64 ti = 0;
                assert(_dt>=0);
                while(ti<_dt) { 
                    PS::F64 dt = ext_force.calcAccJerkExternal(fi.acc0, fi.acc1, pi, false);
                    dt = std::min(dt, _dt-ti);
                    ti += dt;
                    pi.vel[0] += fi.acc0[0]*dt;
                    pi.vel[1] += fi.acc0[1]*dt;
                    pi.vel[2] += fi.acc0[2]*dt;
                    PS::F64vec dr = pi.vel * _dt;
#ifdef PETAR_USE_MPFRC
                    mprealVec pos_mp(pi.pos, pi.pos_high);
                    pos_mp += dr;
                    pos_mp.split(pi.pos, pi.pos_high);
#else
                    pi.pos += dr;
#endif                
                }
            }
            else {
#endif
                PS::F64vec dr = pi.vel * _dt;
#ifdef PETAR_USE_MPFRC
                mprealVec pos_mp(pi.pos, pi.pos_high);
                pos_mp += dr;
                pos_mp.split(pi.pos, pi.pos_high);
#else
                pi.pos += dr;
#endif                
#ifdef EXTERNAL_HARD
            }
#endif

#ifdef STELLAR_EVOLUTION
            PS::F64 mbk = pi.mass;

            PS::F64vec vbk = pi.vel; //back up velocity in case of change
            assert(!std::isinf(vbk.x));
            assert(!std::isnan(vbk.x));
            int modify_flag = manager->ar_manager.interaction.modifyOneParticle(pi, time_origin_, time_origin_ + _dt);
            if (modify_flag) {
                auto& v = pi.vel;
                Float de_kin = 0.5*(pi.mass*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]) - mbk*(vbk[0]*vbk[0]+vbk[1]*vbk[1]+vbk[2]*vbk[2]));
#ifdef RECORD_CM_IN_HEADER
                de_kin += manager->status->pcm.calcDEKinFrameShift(pi.mass, pi.vel, mbk, vbk);
#endif
                energy.de_sd_change_cum += de_kin;
                energy.de_sd_change_modify_single += de_kin;
                energy.de_change_cum += de_kin;
                energy.de_change_modify_single += de_kin;
            }
            // shift time interrupt in order to get consistent time for stellar evolution in the next drift
            //pi.time_record    -= _dt;
            //pi.time_interrupt -= _dt;
#endif

            //// to avoid issue in cluster search with velocity
            //auto& pi_cm = pi.group_data.cm;
            //pi_cm.mass = pi_cm.vel.x = pi_cm.vel.y = pi_cm.vel.z = 0.0;

#ifdef HARD_DEBUG
            // to avoid issue in cluster search with velocity
            if (!pi.group_data.artificial.isUnused()) {
                auto& pcm = pi.group_data.cm;
                assert(pcm.mass==0.0);
                assert(pcm.vel.x==0.0);
                assert(pcm.vel.y==0.0);
                assert(pcm.vel.z==0.0);
            }
#endif
            assert(!std::isinf(pi.vel.x));
            assert(!std::isnan(pi.vel.x));
            pi.Ptcl::calcRSearch(_dt);
            /*
              DriveKeplerRestricted(mass_sun_, 
              pos_sun_, pi.pos, 
              vel_sun_, pi.vel, dt); 
            */
        }

        time_origin_ += _dt;
    }

    //! write back hard particles to global system, check mass modification and update time of write back
    /*! 
      @param[in,out] _sys: particle system
      @param[out] _mass_modify_list: address on _sys of particles where mass is modified
     */
    template<class Tsys>
    void writeBackPtclForOneCluster(Tsys & sys, 
                                    PS::ReallocatableArray<PS::S32> & _mass_modify_list) {
        const PS::S32 n = ptcl_hard_.size();
        //PS::ReallocatableArray<PS::S32> removelist(n);
        for(PS::S32 i=0; i<n; i++){
            //PS::S32 adr = adr_array[i];
            PS::S32 adr = ptcl_hard_[i].adr_org;
#ifdef HARD_DEBUG
            assert(sys[adr].id == ptcl_hard_[i].id);
#endif
#ifdef STELLAR_EVOLUTION
            PS::F64 mass_bk = sys[adr].group_data.artificial.isMember()? sys[adr].group_data.artificial.getMassBackup(): sys[adr].mass;
            // a ptcl marked unused is pending removal: this writeback is part of the
            // removal pipeline (sys.mass may already be 0 from the previous writeback,
            // between the stellar-evolution vanish and removeParticles()); dm is 0 for
            // such particles, so the energy bookkeeping below is unaffected (same
            // rationale as the MPI send-back path, SearchCluster::writeAndSendBackPtcl)
            if (!ptcl_hard_[i].group_data.artificial.isUnused()) assert(mass_bk!=0.0);
#endif
            sys[adr].DataCopy(ptcl_hard_[i]);

#ifdef STELLAR_EVOLUTION
            //// record mass change for later energy correction
            PS::F64 mass_new = sys[adr].group_data.artificial.isMember()? sys[adr].group_data.artificial.getMassBackup(): sys[adr].mass;
            sys[adr].dm = mass_new - mass_bk;
            if (sys[adr].dm!=0.0) _mass_modify_list.push_back(adr);
#endif
            assert(!std::isinf(sys[adr].pos[0]));
            assert(!std::isnan(sys[adr].pos[0]));
            assert(!std::isinf(sys[adr].vel[0]));
            assert(!std::isnan(sys[adr].vel[0]));
        }
        updateTimeWriteBack();
    }

    //! write back hard particles to global system and update time of write back OMP version
    /*! 
      @param[in,out] _sys: particle system
      @param[out] _mass_modify_list: address on _sys of particles where mass is modified
     */
    template<class Tsys>
    void writeBackPtclForOneClusterOMP(Tsys & sys,
                                       PS::ReallocatableArray<PS::S32> & _mass_modify_list) {
        const PS::S32 n = ptcl_hard_.size();
        const PS::S32 num_thread = PS::Comm::getNumberOfThread();
        PS::ReallocatableArray<PS::S32> mass_modify_list_thx[num_thread];
        for (int i=0; i<num_thread; i++) mass_modify_list_thx[i].resizeNoInitialize(0);

#pragma omp parallel 
        {
#ifdef STELLAR_EVOLUTION
            const PS::S32 ith = PS::Comm::getThreadNum();
#endif
#pragma omp for 
            for(PS::S32 i=0; i<n; i++){
                PS::S32 adr = ptcl_hard_[i].adr_org;
                //PS::S32 adr = adr_array[i];
#ifdef HARD_DEBUG
                assert(sys[adr].id == ptcl_hard_[i].id);
#endif
#ifdef STELLAR_EVOLUTION
                PS::F64 mass_bk = sys[adr].group_data.artificial.isMember()? sys[adr].group_data.artificial.getMassBackup(): sys[adr].mass;
                // unused ptcl = pending removal, sys.mass may already be 0 (see the
                // non-OMP writeBackPtclForOneCluster above for the rationale)
                if (!ptcl_hard_[i].group_data.artificial.isUnused()) assert(mass_bk!=0.0);
#endif
                sys[adr].DataCopy(ptcl_hard_[i]);

#ifdef STELLAR_EVOLUTION
                // record mass change for later energy correction
                PS::F64 mass_new = sys[adr].group_data.artificial.isMember()? sys[adr].group_data.artificial.getMassBackup(): sys[adr].mass;
                sys[adr].dm = mass_new - mass_bk;
                if (sys[adr].dm!=0.0) mass_modify_list_thx[ith].push_back(adr);
#endif
                assert(!std::isinf(sys[adr].pos[0]));
                assert(!std::isnan(sys[adr].pos[0]));
                assert(!std::isinf(sys[adr].vel[0]));
                assert(!std::isnan(sys[adr].vel[0]));
            }
        }

        for (int i=0; i<num_thread; i++) {
            for (int k=0; k<mass_modify_list_thx[i].size(); k++) _mass_modify_list.push_back(mass_modify_list_thx[i][k]);
        }
        updateTimeWriteBack();
    }

    //! write back hard particles to global system, check mass modification and update time of write back
    /*! 
      @param[in,out] _sys: particle system
      @param[out] _mass_modify_list: address on _sys of particles where mass is modified
     */
    template<class Tsys>
    void writeBackPtclForMultiCluster(Tsys & _sys, 
                                      PS::ReallocatableArray<PS::S32> & _mass_modify_list) {
        writeBackPtclForOneCluster(_sys, _mass_modify_list);
    }

    //! write back hard particles to global system and update time of write back OMP version
    /*! 
      @param[in,out] _sys: particle system
      @param[out] _mass_modify_list: address on _sys of particles where mass is modified
     */
    template<class Tsys>
    void writeBackPtclForMultiClusterOMP(Tsys & _sys,
                                         PS::ReallocatableArray<PS::S32> & _mass_modify_list) {
        writeBackPtclForOneClusterOMP(_sys, _mass_modify_list);
    }

//    template<class Tsys>
//    void writeBackPtclLocalOnlyOMP(Tsys & sys) {
//        const PS::S32 n = ptcl_hard_.size();
//#pragma omp parallel for schedule(dynamic)
//        for(PS::S32 i=0; i<n; i++){
//            PS::S32 adr = ptcl_hard_[i].adr_org;
//            //PS::S32 adr = adr_array[i];
//#ifdef HARD_DEBUG
//            if(adr>=0) assert(sys[adr].id == ptcl_hard_[i].id);
//#endif
//            if(adr>=0) sys[adr].DataCopy(ptcl_hard_[i]);
//        }
//    }
// for one cluster
//////////////////


//////////////////
// for isolated multi cluster only
    template<class Tsys>
    void setPtclForIsolatedMultiClusterOMP(const Tsys & sys,
                                           const PS::ReallocatableArray<PS::S32> & _adr_array,
                                           const PS::ReallocatableArray<PS::S32> & _n_ptcl_in_cluster){
        const PS::S32 n_cluster = _n_ptcl_in_cluster.size();
#ifdef HARD_DEBUG
        assert(n_cluster<ARRAY_ALLOW_LIMIT);
#endif        
        n_ptcl_in_cluster_.resizeNoInitialize(n_cluster);
        n_ptcl_in_cluster_disp_.resizeNoInitialize(n_cluster+1);
        n_ptcl_in_cluster_disp_[0] = 0;
        for(PS::S32 i=0; i<n_cluster; i++){
            n_ptcl_in_cluster_[i] = _n_ptcl_in_cluster[i];
#ifdef HARD_DEBUG
            assert(n_ptcl_in_cluster_[i]>1);
#endif
            n_ptcl_in_cluster_disp_[i+1] = n_ptcl_in_cluster_disp_[i] + n_ptcl_in_cluster_[i];
        }
        const PS::S32 n_ptcl = _adr_array.size();
#ifdef HARD_DEBUG
        assert(n_ptcl<ARRAY_ALLOW_LIMIT);
#endif        
        ptcl_hard_.resizeNoInitialize(n_ptcl);
#pragma omp parallel for 
        for(PS::S32 i=0; i<n_ptcl; i++){
            PS::S32 adr = _adr_array[i];
            ptcl_hard_[i].DataCopy(sys[adr]);
            // the soft system never maintains the Hermite state (acc0/acc1/pot/time/dt);
            // unset fields (observed NaN from IC) poison paths that do not re-initialize them
            ptcl_hard_[i].acc0[0] = ptcl_hard_[i].acc0[1] = ptcl_hard_[i].acc0[2] = 0.0;
            ptcl_hard_[i].acc1[0] = ptcl_hard_[i].acc1[1] = ptcl_hard_[i].acc1[2] = 0.0;
            ptcl_hard_[i].pot = 0.0;
            ptcl_hard_[i].time = 0.0;
            ptcl_hard_[i].dt = 0.0;
            ptcl_hard_[i].adr_org = adr;
            //  ptcl_hard_[i].n_ngb= sys[adr].n_ngb;
        }

        interrupt_list_.resizeNoInitialize(0);
    }


    //! Hard integration for clusters
    /*! Integrate (drift) all clusters with OpenMP
      If interrupt integration exist, record in the interrupt_list_;
       @param[in] _dt: integration ending time (initial time is fixed to 0)
       @param[in] _ptcl_soft: global particle array which contains the artificial particles for constructing tidal tensors.
     */
    template<class Tpsoft>
    void driveForMultiClusterOMP(const PS::F64 dt, Tpsoft* _ptcl_soft){
        const PS::S32 n_cluster = n_ptcl_in_cluster_.size();

        if (n_cluster == 0) {
            time_origin_ += dt;
            return;
        }

        //PS::ReallocatableArray<PtclH4> extra_ptcl[num_thread];
        //// For test
        //PS::ReallocatableArray<std::pair<PS::S32,PS::S32>> n_sort_list;
        //n_sort_list.resizeNoInitialize(n_cluster);
        //for(PS::S32 i=0; i<n_cluster; i++) {
        //    n_sort_list[i].first = n_ptcl_in_cluster_[i];
        //    n_sort_list[i].second= i;
        //}
        //std::sort(n_sort_list.getPointer(),n_sort_list.getPointer()+n_cluster,[](const std::pair<PS::S32,PS::S32> &a, const std::pair<PS::S32,PS::S32> &b){return a.first<b.first;});
        const PS::S32 num_thread = PS::Comm::getNumberOfThread();
#ifdef OMP_PROFILE        
        PS::F64 time_thread[num_thread];
        PS::S64 num_cluster[num_thread];
        for (PS::S32 i=0; i<num_thread; i++) {
            time_thread[i] = 0;
            num_cluster[i] = 0;
        }
#endif

#ifndef ONLY_SOFT
        HardIntegrator hard_int_thread[num_thread];

#ifdef HARD_DEBUG_PRINT
        for (PS::S32 i = 0; i < num_thread; ++i) {
            hard_int_thread[i].output_filename_prefix = this->output_filename_prefix;
        }
#endif

#ifdef PROFILE
        PS::S64 sdar_n_groups_threads[num_thread], sdar_substep_sum_threads[num_thread];
        PS::S64 sdar_tsyn_step_sum_threads[num_thread], H4_step_sum_threads[num_thread];
        PS::S64 H4_force_sum_threads[num_thread];
        for (PS::S32 i=0; i<num_thread; i++) {
            sdar_n_groups_threads[i] = 0;
            sdar_substep_sum_threads[i] = 0;
            sdar_tsyn_step_sum_threads[i] = 0;
            H4_step_sum_threads[i] = 0;
            H4_force_sum_threads[i] = 0;
        }
#endif
        PS::S64 sdar_n_groups_new_threads[num_thread];
        PS::S64 sdar_n_groups_end_threads[num_thread];
        PS::S64 sdar_n_groups_arti_change_threads[num_thread];
        PS::S64 sdar_n_groups_merge_threads[num_thread];
        for (PS::S32 i=0; i<num_thread; i++) {
            sdar_n_groups_new_threads[i] = 0;
            sdar_n_groups_end_threads[i] = 0;
            sdar_n_groups_arti_change_threads[i] = 0;
            sdar_n_groups_merge_threads[i] = 0;
        }
#ifdef HARD_COUNT_NO_NEIGHBOR
        PS::S64 n_neighbor_zero_threads[num_thread];
        for (PS::S32 i=0; i<num_thread; i++) n_neighbor_zero_threads[i] = 0;
#endif

        // integrate one cluster function
        auto integrateOneCluster = [&](const PS::S32 i) {
#ifdef PARTICLE_SIMULATOR_THREAD_PARALLEL
            const PS::S32 ith = PS::Comm::getThreadNum();
            hard_dump.omp_level = omp_get_level();
#else
            const PS::S32 ith = 0;
#endif

#ifdef OMP_PROFILE
            time_thread[ith] -= PS::GetWtime();
#endif
            //const PS::S32 i   = n_sort_list[k].second;
            const PS::S32 adr_head = n_ptcl_in_cluster_disp_[i];
            const PS::S32 n_ptcl = n_ptcl_in_cluster_[i];

            // Hermite + AR integration
            const PS::S32 n_group = n_group_in_cluster_[i];
            //#pragma omp critical                
            //std::cout<<"N_threads: "<<omp_get_num_threads()<<"; n_group: "<<n_group<<std::endl;
            
            Tpsoft* ptcl_artificial_ptr=NULL;
            PS::S32* n_member_in_group_ptr=NULL;
            if(n_group>0) {
                PS::S32 ptcl_arti_first_index = adr_first_ptcl_arti_in_cluster_[n_group_in_cluster_offset_[i]];
                if (ptcl_arti_first_index>=0) ptcl_artificial_ptr = &(_ptcl_soft[ptcl_arti_first_index]);
#ifdef PROFILE
                else sdar_n_groups_iso += 1;
#endif // END PROFILE
                n_member_in_group_ptr = &(n_member_in_group_[n_group_in_cluster_offset_[i]]);
            }
#ifdef OMP_PROFILE
            num_cluster[ith] += n_ptcl;
#endif // END OMP_PROFILE
#ifdef PROFILE
            sdar_n_groups_threads[ith] += n_group;
#endif // END PROFILE

#ifdef HARD_DUMP
            assert(ith<hard_dump.size);
            auto& pcm = manager->status->pcm; // global system c.m.
            hard_dump[ith].backup(ptcl_hard_.getPointer(adr_head), n_ptcl, ptcl_artificial_ptr, n_group, n_member_in_group_ptr, time_origin_, dt, pcm.mass, pcm.pos, pcm.vel, manager->ap_manager.getArtificialParticleN());
#endif // END HARD_DUMP

#ifdef HARD_DEBUG_PROFILE
            PS::F64 tstart = PS::GetWtime();
#endif 
            // For test hard dump
            if (n_ptcl > 1000) {
                std::cout<<"Dump large cluster: n_ptcl="<<n_ptcl<<"; n_group="<<n_group<<std::endl;   
                std::string dump_name = "dump_large_cluster_n"+std::to_string(n_ptcl)+"_g"+std::to_string(n_group);
                DATADUMP(dump_name.c_str());
            }

            // if interrupt exist, escape initial
            hard_int_thread[ith].initial(ptcl_hard_.getPointer(adr_head), n_ptcl, ptcl_artificial_ptr, n_group, n_member_in_group_ptr, manager, time_origin_, dt);

            hard_int_thread[ith].integrateToTime(dt);

            hard_int_thread[ith].driftClusterAndArtificialCMAndWriteBack(dt, ptcl_artificial_ptr, n_group);

#ifdef STELLAR_EVOLUTION
#ifndef BSE_BASE
            if (manager->ar_manager.interaction.interrupt_detection_option == 2) 
                hard_int_thread[ith].recordInterruptBinaries(interrupt_list_);
#endif
#endif

#ifdef PROFILE
            sdar_substep_sum_threads[ith]    += hard_int_thread[ith].sdar_substep_sum;
            sdar_tsyn_step_sum_threads[ith]  += hard_int_thread[ith].sdar_tsyn_step_sum;
            H4_step_sum_threads[ith]        += hard_int_thread[ith].H4_step_sum;
            H4_force_sum_threads[ith]       += hard_int_thread[ith].H4_force_sum;
#endif
            sdar_n_groups_new_threads[ith] += hard_int_thread[ith].sdar_n_groups_new;
            sdar_n_groups_end_threads[ith] += hard_int_thread[ith].sdar_n_groups_end;
            sdar_n_groups_arti_change_threads[ith] += hard_int_thread[ith].sdar_n_groups_arti_change;
            sdar_n_groups_merge_threads[ith] += hard_int_thread[ith].sdar_n_groups_merge;

#ifdef HARD_COUNT_NO_NEIGHBOR
            n_neighbor_zero_threads[ith]    += hard_int_thread[ith].n_neighbor_zero;
#endif
#ifdef HARD_CHECK_ENERGY
            energy += hard_int_thread[ith].energy;
#endif
                
            hard_int_thread[ith].clear();

#ifdef OMP_PROFILE
            time_thread[ith] += PS::GetWtime();
#endif

#ifdef HARD_DEBUG_PROFILE
            PS::F64 tend = PS::GetWtime();
            std::cerr<<"HT: "<<i<<" "<<ith<<" "<<n_cluster<<" "<<n_ptcl<<" "<<tend-tstart<<std::endl;
#endif
        };

        // separate large and small (n_group<3) cluster 
        PS::S32 small_cluster_list[n_cluster];
        PS::S32 large_cluster_list[n_cluster];
        PS::S32 n_small_cluster = 0;
        PS::S32 n_large_cluster = 0;

        for (PS::S32 i=0; i<n_cluster; i++) {
            const PS::S32 n_group = n_group_in_cluster_[i];
            if (n_group<3) {
                small_cluster_list[n_small_cluster] = i;
                n_small_cluster++;
            }
            else {
                large_cluster_list[n_large_cluster] = i;
                n_large_cluster++;
            }
        }

        // integrate all clusters
#pragma omp parallel for schedule(dynamic) 
        for (PS::S32 k=0; k<n_small_cluster; k++) {
            PS::S32 i = small_cluster_list[k];
            integrateOneCluster(i);
        }

        // integrate all clusters
        for (PS::S32 k=0; k<n_large_cluster; k++) {
            PS::S32 i = large_cluster_list[k];
            integrateOneCluster(i);
        }

#ifdef PROFILE
        for (PS::S32 i=0; i<num_thread; i++) {
            sdar_n_groups += sdar_n_groups_threads[i];
            sdar_substep_sum += sdar_substep_sum_threads[i];
            sdar_tsyn_step_sum += sdar_tsyn_step_sum_threads[i];
            H4_step_sum += H4_step_sum_threads[i];
            H4_force_sum += H4_force_sum_threads[i];
        }
#endif
        for (PS::S32 i=0; i<num_thread; i++) {
            sdar_n_groups_new += sdar_n_groups_new_threads[i];
            sdar_n_groups_end += sdar_n_groups_end_threads[i];
            sdar_n_groups_arti_change += sdar_n_groups_arti_change_threads[i];
            sdar_n_groups_merge += sdar_n_groups_merge_threads[i];
        }
#ifdef HARD_COUNT_NO_NEIGHBOR
        for (PS::S32 i=0; i<num_thread; i++) n_neighbor_zero += n_neighbor_zero_threads[i];
#endif

#else // ONLY SOFT

        // Only soft drift
#pragma omp parallel for schedule(dynamic)
        for (PS::S32 i=0; i<n_cluster; i++) {
            const PS::S32 ith = PS::Comm::getThreadNum();
#ifdef OMP_PROFILE
            time_thread[ith] -= PS::GetWtime();
#endif
            //const PS::S32 i   = n_sort_list[k].second;
            const PS::S32 adr_head = n_ptcl_in_cluster_disp_[i];
            const PS::S32 n_ptcl = n_ptcl_in_cluster_[i];

            auto* pi = ptcl_hard_.getPointer(adr_head);
            for (PS::S32 j=0; j<n_ptcl; j++) {
                PS::F64vec dr = pi[j].vel * dt;
#ifdef PETAR_USE_MPFRC
                mprealVec pos_mp(pi[j].pos, pi[j].high);
                pos_mp += dr;
                pos_mp.split(pi[j].pos, pi[j].high);
#else                
                pi[j].pos += dr;
#endif                
#ifdef CLUSTER_VELOCITY
                auto& pij_cm = pi[j].group_data.cm;
                pij_cm.mass = pij_cm.vel.x = pij_cm.vel.y = pij_cm.vel.z = 0.0;
#endif
                ASSERT(!std::isinf(pi[j].vel[0]));
                ASSERT(!std::isnan(pi[j].vel[0]));
                pi[j].calcRSearch(dt);
            }
        }
#endif

        // advance time_origin if all clusters finished
        time_origin_ += dt;
    }

    struct GroupIndexInfo{
        PS::S32 cluster_index, group_index, n_members, n_member_offset, isolated_case;
        GroupIndexInfo() {}
        GroupIndexInfo(PS::S32 _cluster, PS::S32 _group, PS::S32 _member, PS::S32 _offset, PS::S32 _isolated_case):
            cluster_index(_cluster), group_index(_group), n_members(_member), n_member_offset(_offset), isolated_case(_isolated_case) {}
    };

    //! generate artificial particles,
    /*  
        @param[in]     _i_cluster: cluster index
        @param[in,out] _ptcl_in_cluster: particle data
        @param[in]     _n_ptcl: total number of particle in _ptcl_in_cluster.
        @param[out]    _ptcl_artificial: artificial particles that will be added
        @parma[out]    _binary_table: binary information table 
        @param[out]    _n_groups: number of groups in current cluster
        @param[out]    _n_members_in_groups: number of members in each group, (cluster_index, group_index, n_members)
        @param[out]    _changeover_update_list: cluster index list for particles with changeover updates
        @param[in,out] _groups: searchGroupCandidate class, which contain 1-D group member index array, will be reordered by the minimum distance chain for each group
        @param[in]     _dt_tree: tree time step for calculating r_search and set stablility checker period limit
     */
    template <class Tptcl>
    void findGroupsAndCreateArtificialParticlesOneCluster(const PS::S32 _i_cluster,
                                                          Tptcl* _ptcl_in_cluster,
                                                          const PS::S32 _n_ptcl,
                                                          PS::ReallocatableArray<Tptcl> & _ptcl_artificial,
                                                          PS::ReallocatableArray<COMM::BinaryTree<PtclH4,COMM::Binary>> & _binary_table,
                                                          PS::S32 &_n_groups,
                                                          PS::ReallocatableArray<GroupIndexInfo>& _n_member_in_group,
                                                          PS::ReallocatableArray<PS::S32>& _changeover_update_list,
                                                          SearchGroupCandidate<Tptcl>& _groups,
                                                          const PS::F64 _dt_tree) {

        PS::S32 group_ptcl_adr_list[_n_ptcl];
        PS::S32 group_ptcl_adr_offset=0;
        bool changeover_update_flag = false;
        _n_groups = 0;
        auto& ap_manager = manager->ap_manager;

        for (int i=0; i<_groups.getNumberOfGroups(); i++) {
            PS::ReallocatableArray<COMM::BinaryTree<Tptcl,COMM::Binary>> binary_tree;   // hierarch binary tree

            const PS::S32 n_members = _groups.getNumberOfGroupMembers(i);
            binary_tree.reserve(n_members);

#ifdef ARTIFICIAL_PARTICLE_DEBUG
            assert(n_members<ARRAY_ALLOW_LIMIT);
#endif        
            PS::S32* member_list = _groups.getMemberList(i);
            binary_tree.resizeNoInitialize(n_members-1);
            // build hierarch binary tree from the minimum distant neighbors

            COMM::BinaryTree<Tptcl,COMM::Binary>::generateBinaryTree(binary_tree.getPointer(), member_list, n_members, _ptcl_in_cluster, ap_manager.gravitational_constant);

            struct {PS::F64 mean_mass_inv, rin, rout, dt_tree; } changeover_rsearch_pars = {Tptcl::mean_mass_inv, manager->r_in_base, manager->r_out_base, _dt_tree};
            // get new changeover and rsearch for c.m.
            binary_tree.back().processTreeIter(changeover_rsearch_pars, (PS::S64)-1, (PS::S64)-1, calcBinaryIDChangeOverAndRSearchIter);
            
            // stability check and break groups
            Stability<Tptcl> stable_checker;
            
            // find closed Kepler hierarchical systems
            stable_checker.stable_binary_tree.reserve(n_members);
            stable_checker.findClosedTree(binary_tree.back());

            // save group information to binary table.
            for (int k=0; k<stable_checker.stable_binary_tree.size(); k++) {
                auto& closed_binary_tree_k = *stable_checker.stable_binary_tree[k];
                const PS::S32 n_members = closed_binary_tree_k.getMemberN();
                PS::S32 start_index_binary_table = _binary_table.size();
                _binary_table.increaseSize(n_members);
                closed_binary_tree_k.getherBinaryTreeIter(_binary_table.getPointer(start_index_binary_table));
            }


            // be careful, here t_crit should be >= hard slowdown_timescale_max to avoid using slowdown for wide binaries
            stable_checker.t_crit = manager->ar_manager.slowdown_timescale_max;
            stable_checker.findStableTree(binary_tree.back());

            // if no TT mode
            // Set member particle type, backup mass, collect member particle index to group_ptcl_adr_list
            //use _ptcl_in_cluster as the first particle address as reference to calculate the particle index.
            if (!manager->tidal_tensor_switcher) {
                // one AR group per stable sub-tree of this candidate group; the outer
                // loop index (candidate id) must not index stable_binary_tree
                for (int k=0; k<stable_checker.stable_binary_tree.size(); k++) {
                    auto& bin = *stable_checker.stable_binary_tree[k];
                    const PS::S32 n_members = bin.getMemberN();

                    struct { Tptcl* adr_ref; PS::S32* group_list; PS::S32 n; PS::S64 pcm_id; ChangeOver* changeover_cm; PS::F64 rsearch_cm; bool changeover_update_flag;}
                        group_index_pars = { _ptcl_in_cluster,  &group_ptcl_adr_list[group_ptcl_adr_offset], 0, -1, &bin.changeover, bin.r_search, false};
                    bin.processLeafIter(group_index_pars, collectGroupMemberAdrAndSetMemberParametersIter);
                    if (group_index_pars.changeover_update_flag) changeover_update_flag = true;
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    assert(group_index_pars.n==n_members);
#endif
                    _n_member_in_group.push_back(GroupIndexInfo(_i_cluster, _n_groups, n_members, group_ptcl_adr_offset, 1));
                    _n_groups++;
                    group_ptcl_adr_offset += n_members;
                }
                continue;
            }
            
            // in isolated binary case, if the slowdown period can be larger than tree step * N_step_per_orbit, it is fine without tidal tensor
            if (_n_ptcl==2&&stable_checker.stable_binary_tree.size()==1) {
                auto& bin = *stable_checker.stable_binary_tree[i];
                const PS::S32 n_members = bin.getMemberN();

                /* old criterion
                   P k / dt > ns
                   P^2/a^3 = 4 pi^2 / (G (m1 + m2))
                   k = kr pert_in/pert_out  = rs^3/a^3 kr (assume no mass and ecc dependence)
                   => P < 4pi^2 kr rs^3 / (G (m1 + m2) dt ns)  

                   //PS::F64 pot_ch_inv = bin.r_search*bin.r_search*bin.r_search/(ap_manager.gravitational_constant*bin.mass);
                   //if (bin.period < 4.93480220054 * manager->ar_manager.slowdown_pert_ratio_ref * pot_ch_inv / dt_nstep) {
                */
                
                // directly estimate slowdown based on perturbation calculation method for more general cases
                AR::SlowDown sd;
                sd.initialSlowDownReference(manager->ar_manager.slowdown_pert_ratio_ref,manager->ar_manager.slowdown_timescale_max);
                sd.pert_in = COMM::Binary::calcPertFromBinary(bin);
                sd.pert_out = COMM::Binary::calcPertFromMR(bin.r_search, bin.mass, 1.0/Ptcl::mean_mass_inv);
                sd.period = bin.period;
                // here use twice to ensure the period*sd can be larger than dt_nstep
                sd.timescale = 2*manager->ar_manager.slowdown_timescale_max;
                sd.calcSlowDownFactor();

                PS::F64 dt_nstep = _dt_tree*manager->n_step_per_orbit;

                //std::cerr<<"GROUP_SEL_RECORD: "<<sd.pert_in<<" "<<sd.pert_out<<" "<<sd.getSlowDownFactor()<<" "<<sd.getSlowDownFactorOrigin()<<" "<<bin.m1<<" "<<bin.m2<<" "<<bin.semi<<" "<<bin.ecc<<" "<<bin.period<<" "<<dt_nstep<<" "<<(bin.period*sd.getSlowDownFactor() > dt_nstep)<<std::endl;

                if (bin.period*sd.getSlowDownFactor() > dt_nstep) {
                    // Set member particle type, backup mass, collect member particle index to group_ptcl_adr_list
                    //use _ptcl_in_cluster as the first particle address as reference to calculate the particle index.
                    struct { Tptcl* adr_ref; PS::S32* group_list; PS::S32 n; PS::S64 pcm_id; ChangeOver* changeover_cm; PS::F64 rsearch_cm; bool changeover_update_flag;}
                        group_index_pars = { _ptcl_in_cluster,  &group_ptcl_adr_list[group_ptcl_adr_offset], 0, -1, &bin.changeover, bin.r_search, false};
                    bin.processLeafIter(group_index_pars, collectGroupMemberAdrAndSetMemberParametersIter);
                    if (group_index_pars.changeover_update_flag) changeover_update_flag = true;
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    assert(group_index_pars.n==n_members);
#ifdef ARTIFICIAL_PARTICLE_DEBUG_PRINT
                    std::cerr<<"Isolated binary case: "
                             <<" period: "<<bin.period
                             <<" semi: "<<bin.semi
                             <<" ecc: "<<bin.ecc
                             <<" r_serach: "<<bin.r_search
                             <<" tree_step: "<<_dt_tree
                             <<" n_step_per_orbit: "<<manager->n_step_per_orbit
                             <<std::endl;
#endif
#endif                
                    _n_member_in_group.push_back(GroupIndexInfo(_i_cluster, _n_groups, n_members, group_ptcl_adr_offset, 1));
                    _n_groups++;
                    group_ptcl_adr_offset += n_members;
                    continue;
                }
            }

            // save cluster and group index in artificial particle data as identification for later collection to global sys
            PS::F64 index_group[2];
            index_group[0] = (PS::F64)(_i_cluster+1);

            for (int i=0; i<stable_checker.stable_binary_tree.size(); i++) {
                index_group[1] = (PS::F64)(_n_groups+1);

                auto& binary_stable_i = *stable_checker.stable_binary_tree[i];
                const PS::S32 n_members = binary_stable_i.getMemberN();

                // Make sure the _ptcl_new will not make new array due to none enough capacity during the following loop
                const int n_ptcl_artificial = _ptcl_artificial.size();
                _ptcl_artificial.increaseSize(ap_manager.getArtificialParticleN());
                Tptcl* ptcl_artificial_i = &_ptcl_artificial[n_ptcl_artificial];

                // Set member particle type to member, set mass to zero, backup mass and collect member particle index to group_ptcl_adr_list
                // set rsearch and changeover for members
                //use _ptcl_in_cluster as the first particle address as reference to calculate the particle index.
                struct { Tptcl* adr_ref; PS::S32* group_list; PS::S32 n; PS::S64 pcm_id; ChangeOver* changeover_cm; PS::F64 rsearch_cm; bool changeover_update_flag;}
                    group_index_pars = { _ptcl_in_cluster,  &group_ptcl_adr_list[group_ptcl_adr_offset], 0, n_ptcl_artificial, &binary_stable_i.changeover, binary_stable_i.r_search, false};
                binary_stable_i.processLeafIter(group_index_pars, collectGroupMemberAdrAndSetMemberParametersIter);
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                assert(group_index_pars.n==n_members);
#endif                
                if (group_index_pars.changeover_update_flag) changeover_update_flag = true;

                // generate artificial particles
                ap_manager.createArtificialParticles(ptcl_artificial_i, binary_stable_i, index_group, 2);
#ifdef PETAR_USE_MPFRC_DEBUG
                // check pos_high initialization
                for (int j=0; j<ap_manager.getArtificialParticleN(); j++) {
                    assert(ptcl_artificial_i[j].pos_high[0]==0.0);
                }
#endif
                // set rsearch and changeover for c.m. particle
                auto* pcm = ap_manager.getCMParticles(ptcl_artificial_i);
                pcm->r_search   = binary_stable_i.r_search;
                pcm->r_search  += binary_stable_i.semi*(1+binary_stable_i.ecc);  // depend on the mass ratio, the upper limit distance to c.m. from all members and artificial particles is apo-center distance
                pcm->changeover = binary_stable_i.changeover;
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                assert(pcm->r_search > pcm->changeover.getRout());
#endif                

                // set rsearch and changeover for tidal tensor particles
                Tptcl* ptcl_tt = ap_manager.getTidalTensorParticles(ptcl_artificial_i);
                // use c.m. r_search and changeover
                for (int j=0; j<ap_manager.getTidalTensorParticleN(); j++) {
                    Tptcl& pj = ptcl_tt[j];
                    pj.r_search   = binary_stable_i.r_search;
                    pj.changeover = binary_stable_i.changeover;

#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    //check rsearch consistence:
                    PS::F64 rsearch_bin = pcm->r_search;
                    PS::F64vec dp = pj.pos - binary_stable_i.pos;
                    PS::F64 dr = dp*dp;
                    assert(dr<=rsearch_bin*rsearch_bin);
#endif
                }

                // set rsearch and changeover for orbitial sample particles
                Tptcl* ptcl_orbit=ap_manager.getOrbitalParticles(ptcl_artificial_i);
                PS::S32 n_orbit = ap_manager.getOrbitalParticleN();
                for (int j=0; j<n_orbit; j++) {
#ifdef ORBIT_SAMPLING
                    // sample pairs carry the member masses (m1*w, m2*w), so the
                    // member changeover matches the mass each particle carries
                    Tptcl& pj = ptcl_orbit[j];
                    pj.changeover =  binary_stable_i.getMember(j%2)->changeover;

                    PS::F64 pj_r_in  = pj.changeover.getRin();
                    PS::F64 bin_r_in = binary_stable_i.changeover.getRin();
                    if (abs( pj_r_in - bin_r_in)>1e-10) {
                        pj.changeover.r_scale_next = bin_r_in/pj_r_in;
                        pj.r_search = std::max(pj.r_search, binary_stable_i.r_search);
                        // not necessary true since the member changeover may inherient from other binaries which can be larger than the new one here.
                        //assert(_bin.changeover.getRin()>=pj->changeover.getRin());

                        // in case the new changeover is small, r_search may be smaller than the previous r_out, which should be avoided
                        if (pj.r_search < pj.changeover.getRout()) {
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                            assert( pj.r_search > pj.changeover.getRout()*pj.changeover.r_scale_next);
#endif 
                            pj.r_search = pj.changeover.getRout(); 
                        }
                    }
                    else pj.r_search = binary_stable_i.r_search;
#else
                    // pseudo multipole: three equal-mass (M/3) particles represent the
                    // orbit-averaged binary field and carry the whole group mass; use
                    // the group c.m. changeover like the tidal tensor particles
                    Tptcl& pj = ptcl_orbit[j];
                    pj.changeover = binary_stable_i.changeover;
                    pj.r_search   = binary_stable_i.r_search;
#endif

#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    //check rsearch consistence:
                    PS::F64 rsearch_bin = pcm->r_search;
                    PS::F64vec dp = pj.pos - binary_stable_i.pos;
                    PS::F64 dr = dp*dp;
                    assert(dr<=rsearch_bin*rsearch_bin);
#endif
                }

                _n_member_in_group.push_back(GroupIndexInfo(_i_cluster, _n_groups, n_members, group_ptcl_adr_offset, 0));
                group_ptcl_adr_offset += n_members;
                _n_groups++;
            }
        }

        assert(group_ptcl_adr_offset<=_n_ptcl);

        // Reorder the ptcl that group member come first
        PS::S32 ptcl_list_reorder[_n_ptcl];
        for (int i=0; i<_n_ptcl; i++) ptcl_list_reorder[i] = i;
 
        // shift single after group members
        PS::S32 i_single_front=group_ptcl_adr_offset;
        PS::S32 i_group = 0;
        while (i_group<group_ptcl_adr_offset) {
            // if single find inside group_ptcl_adr_offset, exchange single with group member out of the offset
            if(_ptcl_in_cluster[i_group].group_data.artificial.isSingle()) {
                while(_ptcl_in_cluster[i_single_front].group_data.artificial.isSingle()) {
                    i_single_front++;
                    assert(i_single_front<_n_ptcl);
                }
                // Swap index
                PS::S32 plist_tmp = ptcl_list_reorder[i_group];
                ptcl_list_reorder[i_group] = ptcl_list_reorder[i_single_front];
                ptcl_list_reorder[i_single_front] = plist_tmp;
                i_single_front++; // avoild same particle be replaced
            }
            i_group++;
        }

#ifdef ARTIFICIAL_PARTICLE_DEBUG
        // check whether the list is correct
        if (group_ptcl_adr_offset>0) {
            PS::S32 plist_new[group_ptcl_adr_offset];
            for (int i=0; i<group_ptcl_adr_offset; i++) plist_new[i] = group_ptcl_adr_list[i];
            std::sort(plist_new, plist_new+group_ptcl_adr_offset, [](const PS::S32 &a, const PS::S32 &b) {return a < b;});
            std::sort(ptcl_list_reorder, ptcl_list_reorder+group_ptcl_adr_offset, [](const PS::S32 &a, const PS::S32 &b) {return a < b;});
            for (int i=0; i<group_ptcl_adr_offset; i++) assert(ptcl_list_reorder[i]==plist_new[i]);
        }
#endif        

        // overwrite the new ptcl list for group members by reorderd list
        for (int i=0; i<group_ptcl_adr_offset; i++) ptcl_list_reorder[i] = group_ptcl_adr_list[i];

        // templately copy ptcl data, use heap-backed containers to avoid OMP stack overflow
        PS::ReallocatableArray<Tptcl> ptcl_tmp;
        ptcl_tmp.resizeNoInitialize(_n_ptcl);
        for (int i=0; i<_n_ptcl; i++) ptcl_tmp[i]=_ptcl_in_cluster[i];

        // reorder ptcl
        for (int i=0; i<_n_ptcl; i++) _ptcl_in_cluster[i]=ptcl_tmp[ptcl_list_reorder[i]];

        // changeover update
        if (changeover_update_flag) _changeover_update_list.push_back(_i_cluster);
    }

    //! Find groups and create aritfical particles to sys
    /* @param[in,out] _sys: global particle system
       @param[in]     _dt_tree: tree time step for calculating r_search
     */
    template<class Tsys, class Tptcl>
    void findGroupsAndCreateArtificialParticlesOMP(Tsys & _sys,
                                                   const PS::F64 _dt_tree) {
        const PS::S32 n_cluster = n_ptcl_in_cluster_.size();
#ifdef ARTIFICIAL_PARTICLE_DEBUG
        assert(n_cluster<ARRAY_ALLOW_LIMIT);
#endif        
        n_group_in_cluster_.resizeNoInitialize(n_cluster);
        n_group_member_remote_=0;

        const PS::S32 num_thread = PS::Comm::getNumberOfThread();
        PS::ReallocatableArray<PtclH4> ptcl_artificial_thread[num_thread];
        PS::ReallocatableArray<COMM::BinaryTree<PtclH4,COMM::Binary>> binary_table_thread[num_thread];
        PS::ReallocatableArray<GroupIndexInfo> n_member_in_group_thread[num_thread];
        PS::ReallocatableArray<PS::S32> i_cluster_changeover_update_threads[num_thread];
        for (PS::S32 i=0; i<num_thread; i++) {
            ptcl_artificial_thread[i].resizeNoInitialize(0);
            binary_table_thread[i].resizeNoInitialize(0);
            n_member_in_group_thread[i].resizeNoInitialize(0);
            i_cluster_changeover_update_threads[i].resizeNoInitialize(0);
        }
        auto& ap_manager = manager->ap_manager;

#pragma omp parallel for schedule(dynamic)
        for (PS::S32 i=0; i<n_cluster; i++){
            const PS::S32 ith = PS::Comm::getThreadNum();
            PtclH4* ptcl_in_cluster = ptcl_hard_.getPointer() + n_ptcl_in_cluster_disp_[i];
            const PS::S32 n_ptcl = n_ptcl_in_cluster_[i];
            // reset particle type to single
            for(PS::S32 j=0; j<n_ptcl; j++) {
                // ensure both hard local and global system have reset status, otherwise singles in global system may have wrong status
                ptcl_in_cluster[j].group_data.artificial.setParticleTypeToSingle();
                PS::S64 adr=ptcl_in_cluster[j].adr_org;
                if(adr>=0) _sys[adr].group_data = ptcl_in_cluster[j].group_data;
            }
            // search group_candidates
            SearchGroupCandidate<PtclH4> group_candidate;
            // merge group_candidates
            group_candidate.searchAndMerge(ptcl_in_cluster, n_ptcl);

            // find groups and generate artificial particles for cluster i
            findGroupsAndCreateArtificialParticlesOneCluster(i, ptcl_in_cluster, n_ptcl, ptcl_artificial_thread[ith], binary_table_thread[ith], n_group_in_cluster_[i], n_member_in_group_thread[ith], i_cluster_changeover_update_threads[ith], group_candidate, _dt_tree);
        }

        // gether binary table
        PS::S32 n_binary_table_offset_thread[num_thread+1];
        n_binary_table_offset_thread[0] = 0;
        for (PS::S32 i=0; i<num_thread; i++) 
            n_binary_table_offset_thread[i+1] = n_binary_table_offset_thread[i] + binary_table_thread[i].size();
        binary_table.resizeNoInitialize(n_binary_table_offset_thread[num_thread]);
#pragma omp parallel for 
        for (PS::S32 i=0; i<num_thread; i++) {
            for (PS::S32 k=n_binary_table_offset_thread[i]; k<n_binary_table_offset_thread[i+1]; k++) {
                binary_table[k] = binary_table_thread[i][k-n_binary_table_offset_thread[i]];
            }
        }

        // n_group_in_cluster_offset
        n_group_in_cluster_offset_.resizeNoInitialize(n_cluster+1);
        n_group_in_cluster_offset_[0] = 0;
        for (PS::S32 i=0; i<n_cluster; i++) {
            n_group_in_cluster_offset_[i+1] = n_group_in_cluster_offset_[i] + n_group_in_cluster_[i];
        }
        n_member_in_group_.resizeNoInitialize(n_group_in_cluster_offset_[n_cluster]);
        n_member_in_group_offset_.resizeNoInitialize(n_group_in_cluster_offset_[n_cluster]);

        // artificial particle first address array
        adr_first_ptcl_arti_in_cluster_.resizeNoInitialize(n_group_in_cluster_offset_[n_cluster]);
        for (PS::S32 i=0; i<adr_first_ptcl_arti_in_cluster_.size(); i++) adr_first_ptcl_arti_in_cluster_[i] = -1;

#ifdef ARTIFICIAL_PARTICLE_DEBUG
        for (PS::S32 i=0; i<n_member_in_group_.size(); i++) n_member_in_group_[i] = 0;
#endif

#pragma omp parallel for 
        for (PS::S32 i=0; i<num_thread; i++) {
            for (PS::S32 k=0; k<n_member_in_group_thread[i].size(); k++) {
                PS::S32 i_cluster = n_member_in_group_thread[i][k].cluster_index;
                PS::S32 j_group = n_member_in_group_thread[i][k].group_index;
                PS::S32 n_members = n_member_in_group_thread[i][k].n_members;
                PS::S32 n_member_offset = n_member_in_group_thread[i][k].n_member_offset;
                n_member_in_group_[n_group_in_cluster_offset_[i_cluster]+j_group] =  n_members;
                n_member_in_group_offset_[n_group_in_cluster_offset_[i_cluster]+j_group] =  n_member_offset;
                // update system soft
                if (n_member_in_group_thread[i][k].isolated_case) {
                    for (PS::S32 j=0; j<n_members; j++) {
                        auto& p_loc = ptcl_hard_[n_ptcl_in_cluster_disp_[i_cluster]+n_member_offset+j];
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                        assert(p_loc.group_data.artificial.isMember());
                        assert(p_loc.getParticleCMAddress()<0);
                        assert(adr_first_ptcl_arti_in_cluster_[n_group_in_cluster_offset_[i_cluster]+j_group]<0);
#endif
                        const PS::S64 p_glb_adr= p_loc.adr_org;
                        if(p_glb_adr>=0) {
                            auto& p_glb = _sys[p_glb_adr];
                            p_glb.group_data= p_loc.group_data;
                            p_glb.changeover= p_loc.changeover;
                            p_glb.r_search  = p_loc.r_search;
                        }
                        else {
                            // this is remoted member;
                            n_group_member_remote_++;
                        }
                    }
                }
            }
        }


#ifdef ARTIFICIAL_PARTICLE_DEBUG
        assert(n_group_in_cluster_offset_[n_cluster]<ARRAY_ALLOW_LIMIT);
        for (PS::S32 i=0; i<n_member_in_group_.size(); i++) assert(n_member_in_group_[i] > 0);
#endif        

        // add artificial particle to particle system
        PS::S32 rank = PS::Comm::getRank();
        // Get the address offset for new artificial ptcl array in each thread in _sys
        PS::S64 sys_ptcl_artificial_thread_offset[num_thread+1];
        sys_ptcl_artificial_thread_offset[0] = _sys.getNumberOfParticleLocal();
        for(PS::S32 i=0; i<num_thread; i++) {
            sys_ptcl_artificial_thread_offset[i+1] = sys_ptcl_artificial_thread_offset[i] + ptcl_artificial_thread[i].size();
        }
        _sys.setNumberOfParticleLocal(sys_ptcl_artificial_thread_offset[num_thread]);
        
        const PS::S32 n_artificial_per_group = ap_manager.getArtificialParticleN();
#pragma omp parallel for        
        for(PS::S32 i=0; i<num_thread; i++) {
            // ptcl_artificial should be integer times of n_partificial_per_group
            assert(ptcl_artificial_thread[i].size()%n_artificial_per_group==0);
            // Add particle to ptcl sys
            for (PS::S32 j=0; j<ptcl_artificial_thread[i].size(); j++) {
                PS::S32 adr = j+sys_ptcl_artificial_thread_offset[i];
                ptcl_artificial_thread[i][j].adr_org=adr;
                _sys[adr]=Tptcl(ptcl_artificial_thread[i][j],rank,adr);
            }
            // Update the status of group members to c.m. address in ptcl sys. Notice c.m. is at the end of an artificial particle group
            PS::S32 group_offset=0, j_group_recored=-1;
            for (PS::S32 j=0; j<ptcl_artificial_thread[i].size(); j+=n_artificial_per_group) {
                auto* pj = &ptcl_artificial_thread[i][j];
                auto* pcm = ap_manager.getCMParticles(pj);
                PS::S32 n_members = ap_manager.getMemberN(pj);
                PS::S32 i_cluster = ap_manager.getStoredData(pj,0,true)-1; 
                PS::S32 j_group = ap_manager.getStoredData(pj,1,true)-1;
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                assert(n_member_in_group_[n_group_in_cluster_offset_[i_cluster]+j_group]==n_members);
#endif                
                // make sure group index increase one by one
                assert(j_group==j_group_recored+1);
                j_group_recored=j_group;

#ifdef ARTIFICIAL_PARTICLE_DEBUG
                // check whether ID is consistent.
                PS::S64 id_cm = ap_manager.getCMID(pj);
                bool id_match_flag=false;
#endif
                for (PS::S32 k=0; k<n_members; k++) {
                    PS::S32 kl = n_ptcl_in_cluster_disp_[i_cluster]+group_offset+k;
                    auto& p_loc = ptcl_hard_.getPointer()[kl];
                    // save c.m. address
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    assert(group_offset == n_member_in_group_offset_[n_group_in_cluster_offset_[i_cluster]+j_group]);
                    assert(p_loc.getParticleCMAddress()==j+1);
                    assert(p_loc.group_data.artificial.isMember());
#endif                    
                    p_loc.setParticleCMAddress(pcm->adr_org);

#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    if(p_loc.id == id_cm) id_match_flag=true;
#endif
                    // update global particle to be consistent
                    const PS::S64 p_glb_adr= p_loc.adr_org;
                    if(p_glb_adr>=0) {
                        auto& p_glb = _sys[p_glb_adr];
                        p_glb.mass      = p_loc.mass;
                        p_glb.group_data= p_loc.group_data;
                        p_glb.changeover= p_loc.changeover;
                        p_glb.r_search  = p_loc.r_search;
                    }
                    else {
                        // this is remoted member;
                        n_group_member_remote_++;
                    }

                }

#ifdef ARTIFICIAL_PARTICLE_DEBUG
                assert(id_match_flag);
#endif
                // shift cluster
                if(j_group==n_group_in_cluster_[i_cluster]-1) {
                    group_offset=0;
                    j_group_recored=-1;
                }
                else group_offset += n_members; // group offset in the ptcl list index of one cluster
                // j_group should be consistent with n_group[i_cluster];
                assert(j_group<=n_group_in_cluster_[i_cluster]);

                // save first address of artificial particle
                adr_first_ptcl_arti_in_cluster_[n_group_in_cluster_offset_[i_cluster]+j_group] = ptcl_artificial_thread[i][j].adr_org;
            }
        }
        
        // merge i_cluster_changeover
        i_cluster_changeover_update_.resizeNoInitialize(0);
        for(PS::S32 i=0; i<num_thread; i++) {
            for (PS::S32 j=0; j<i_cluster_changeover_update_threads[i].size();j++) 
                i_cluster_changeover_update_.push_back(i_cluster_changeover_update_threads[i][j]);
        }
#ifdef ARTIFICIAL_PARTICLE_DEBUG
        if (i_cluster_changeover_update_.size()>0) 
            std::cerr<<"Changeover change cluster found: T="<<time_origin_<<" n_cluster_change="<<i_cluster_changeover_update_.size()<<std::endl;
#endif
        /*
        // sort data
        PS::S32 i_cluster_size = i_cluster_changeover_update_.size();
        if (i_cluster_size>0) {
            PS::S32* i_cluster_data = i_cluster_changeover_update_.getPointer();
            std::sort(i_cluster_data, i_cluster_data+i_cluster_size, [] (const PS::S32 &a, const PS::S32 &b) { return a<b; });
            // remove dup
            PS::S32* i_end = std::unique(i_cluster_data, i_cluster_data+i_cluster_size);
#ifdef ARTIFICIAL_PARTICLE_DEBUG
            assert(i_end-i_cluster_data>=0&&i_end-i_cluster_data<=i_cluster_size);
            std::cerr<<"Changeover change cluster found: T="<<time_origin_<<" n_cluster_change="<<int(i_end-i_cluster_data)<<std::endl;
#endif
            i_cluster_changeover_update_.resizeNoInitialize(i_end-i_cluster_data);
        }
        */
        
        Ptcl::group_data_mode = GroupDataMode::artificial;
    }

#ifdef CLUSTER_VELOCITY
    //! clear particle group_data.cm to zero
    /*! update both local and global 
       @param[in,out] _ptcl_soft: global particle
     */
    template <class Tsoft>
    void resetParticleGroupData(Tsoft& _ptcl_soft) {
        Ptcl::group_data_mode = GroupDataMode::cm;
        const PS::S32 n = ptcl_hard_.size();
#pragma omp parallel for 
        for(PS::S32 i=0; i<n; i++){
            // preserve the artificial bits of vanished (mass-0) particles:
            // removeParticles() removes them by the (mass==0 && isUnused)
            // criterion; zeroing the cm view here would erase the 'unused'
            // marker and leave a mass-0 ghost
            if (ptcl_hard_[i].mass==0.0) continue;
            // to avoid issue in cluster search with velocity
            auto& pi_cm = ptcl_hard_[i].group_data.cm;
            pi_cm.mass = pi_cm.vel.x = pi_cm.vel.y = pi_cm.vel.z = 0.0;
            PS::S32 adr = ptcl_hard_[i].adr_org;
#ifdef HARD_DEBUG
            assert(adr>=0);
#endif
            _ptcl_soft[adr].group_data.cm  = pi_cm;
        }
    }

    //! update rsearch, recover member backuped mass and set group member particle group_data.cm to c.m. data for search cluster
    /*! update both local and global 
       @param[in,out] _ptcl_soft: global particle
    */
    template <class Tsoft>
    void calcRsearchAndGetMassBackupAndsetGroupDataToCM(Tsoft& _ptcl_soft, const PS::F64 _dt_tree) {
        Ptcl::group_data_mode = GroupDataMode::cm;
        const PS::S32 n_cluster = n_ptcl_in_cluster_.size();
#pragma omp parallel for schedule(dynamic)
        for(PS::S32 i=0; i<n_cluster; i++){
            const PS::S32 adr_head = n_ptcl_in_cluster_disp_[i];
            const PS::S32 n_ptcl = n_ptcl_in_cluster_[i];
            PtclH4* ptcl_local = ptcl_hard_.getPointer(adr_head);

            std::map<PS::S64, std::vector<PS::S64>> bid_index_map;

            for (int k=0; k<n_ptcl; k++) {
                // reset all particles first
                auto bid = AR::Information<PtclHard,PtclH4>::getBinaryID(ptcl_local[k]);
                if (bid ==0 ) {
                    auto& pj_cm = ptcl_local[k].group_data.cm;    
#ifdef STELLAR_EVOLUTION
                    if (ptcl_local[k].mass==0.0) {
                        ASSERT(ptcl_local[k].group_data.artificial.isUnused());
                    }
                    else {
#endif
                        pj_cm.mass  = pj_cm.vel.x = pj_cm.vel.y = pj_cm.vel.z = 0.0;
                        ptcl_local[k].calcRSearch(_dt_tree);
#ifdef STELLAR_EVOLUTION
                    }
#endif
                    PS::S32 adr = ptcl_local[k].adr_org;
                    if(adr>=0) {
                        assert(ptcl_local[k].id==_ptcl_soft[adr].id);
                        _ptcl_soft[adr].group_data.cm = pj_cm;
                        _ptcl_soft[adr].r_search = ptcl_local[k].r_search;
                    }
                }
                else {
                    bid_index_map[bid].push_back(k);
                }
            }

            for (auto it = bid_index_map.begin(); it != bid_index_map.end(); ++it) {
                const auto& indices = it->second;
                // calculate c.m. data and recover mass for members of group
                PS::F64 mass_cm=0.0;
                PS::F64vec vel_cm=PS::F64vec(0.0);
                if (indices.size() <2) {
                    // this is the case of single particle in broken group in previous steps.
                    auto& pj = ptcl_local[indices[0]];
                    // should not be a member with zero mass
                    assert (!(pj.mass == 0.0 && pj.group_data.artificial.isMember()));
                    pj.setBinaryPairID(0);
                    pj.setBinaryInterruptState(BinaryInterruptState::none);
                    pj.calcRSearch(_dt_tree);
                    PS::S32 adr = pj.adr_org;
                    if(adr>=0) {
                        assert(ptcl_local[indices[0]].id==_ptcl_soft[adr].id);
                        _ptcl_soft[adr].binary_state = ptcl_local[indices[0]].binary_state;
                        // a mass-0 (vanished) particle keeps its 'unused' marker
                        // for the removeParticles() mass+type criterion (no cm overwrite)
                        if (pj.mass>0.0) {
                            _ptcl_soft[adr].group_data.cm.mass  = pj.mass;
                            _ptcl_soft[adr].group_data.cm.vel   = pj.vel;
                        }
                        _ptcl_soft[adr].r_search = pj.r_search;
                    }
                    continue;
                }

                PS::F64 r_out_max=0.0;
                for (const auto& idx : indices) {
                    auto& pj = ptcl_local[idx];
                    if (pj.mass == 0.0 && pj.group_data.artificial.isMember()) {
                        pj.mass = pj.group_data.artificial.getMassBackup();
                        assert(pj.mass>0.0);
                    }
                    mass_cm += pj.mass;
                    vel_cm.x += pj.mass*pj.vel.x;
                    vel_cm.y += pj.mass*pj.vel.y;
                    vel_cm.z += pj.mass*pj.vel.z;
                    r_out_max = std::max(r_out_max, pj.changeover.getRout());
                }
                vel_cm /= mass_cm;
                
                // update r_search of c.m. and group_data.cm
                Ptcl pcm;
                pcm.mass = mass_cm;
                pcm.vel = vel_cm;
                PS::F64 m_fac = pcm.mass*Ptcl::mean_mass_inv;
                pcm.changeover.setR(m_fac, manager->r_in_base, manager->r_out_base);
                // in case the member has larger r_out due to previously existing binaries, use largest r_out among members to determine r_search
                Float r_ratio = r_out_max/pcm.changeover.getRout();
                if (r_ratio>1.0) {
                    // set r_out exactly to r_out_max: rescaling by the ratio re-rounds and can
                    // fall one ULP below the member value, failing the assert below when the
                    // c.m. velocity (and thus the r_search cushion) is near zero
                    pcm.changeover.setR(pcm.changeover.getRin()*r_ratio, r_out_max);
                }
                pcm.calcRSearch(_dt_tree);
                for (const auto& idx : indices) {
                    assert(pcm.r_search >= ptcl_local[idx].changeover.getRout());
                    ptcl_local[idx].r_search = pcm.r_search;
                    auto& pj_cm = ptcl_local[idx].group_data.cm;
                    // a mass-0 (vanished) particle keeps its 'unused' marker
                    // (both ptcl and sys side) for the removeParticles() criterion
                    if (ptcl_local[idx].mass>0.0) {
                        pj_cm.mass = mass_cm;
                        pj_cm.vel = vel_cm;
                    }
                    PS::S32 adr = ptcl_local[idx].adr_org;
                    if(adr>=0) {
                        assert(ptcl_local[idx].id==_ptcl_soft[adr].id);
                        _ptcl_soft[adr].mass = ptcl_local[idx].mass; // recover mass
                        if (ptcl_local[idx].mass>0.0) _ptcl_soft[adr].group_data.cm = pj_cm;
                        _ptcl_soft[adr].r_search = pcm.r_search;
                    }
                }
            }
        }
    }
#endif

    //! potential correction for single cluster
    /* The force kernel have self-interaction on the potential contribution, need to be excluded. _sys acc is updated
       @param[in,out] _sys: global particle system, acc is updated
       @param[in] _ptcl_list: list of single particle in _ptcl
       @param[in] _n_ptcl: number of single particles
     */
    template <class Tsys> 
    void correctPotWithCutoffOMP(Tsys& _sys, 
                                 const PS::ReallocatableArray<PS::S32>& _ptcl_list) {
        PS::F64 G = ForceSoft::grav_const;
        const PS::S32 n_ptcl = _ptcl_list.size();
#pragma omp parallel for 
        for (int i=0; i<n_ptcl; i++) {
            const PS::S32 k =_ptcl_list[i];
            PS::F64 pot_cor = G*_sys[k].mass/manager->r_out_base;
            _sys[k].pot_tot  += pot_cor;
            _sys[k].pot_soft += pot_cor;
//#ifdef STELLAR_EVOLUTION
//            // correct soft potential energy of one particle change due to mass change
//            correctSoftPotMassChangeOneParticle(_sys[k]);
//#endif
        }
    }

    //! Soft force correction due to different cut-off function
    /*! Use tree neighbor search
      1. first correct for artificial particles use cluster information, 
      2. The c.m. force is substracted from tidal tensor force
      3. c.m. force is replaced by the averaged force on orbital particles
      4. then use tree neighbor search for local cluster real member. 

      @param[in] _sys: global particle system, acc is updated
      @param[in] _tree: tree for force
      @param[in] _adr_send: particle in sending list of connected clusters
      @param[in] _acorr_flag: flag to do acorr for KDKDK_4TH case
    */
    template <class Tsys, class Tpsoft, class Ttree, class Tepj>
    void correctForceWithCutoffTreeNeighborAndClusterOMP(Tsys& _sys,
                                                         Ttree& _tree,
                                                         const PS::ReallocatableArray<PS::S32>& _adr_send,
                                                         const bool _acorr_flag=false) {
        const PS::S32 n_cluster = n_ptcl_in_cluster_.size();
        const PtclH4* ptcl_local = ptcl_hard_.getPointer();

#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<n_cluster; i++) {  // i: i_cluster
            PS::S32 adr_real_start= n_ptcl_in_cluster_disp_[i];
            PS::S32 adr_real_end= n_ptcl_in_cluster_disp_[i+1];
            // artificial particle group number
            PS::S32 n_group = n_group_in_cluster_[i];
            //PS::S32 n_group_offset = n_group_in_cluster_offset_[i];
            const PS::S32* adr_first_ptcl_arti = &adr_first_ptcl_arti_in_cluster_[n_group_in_cluster_offset_[i]];

            // correction for artificial particles
            correctForceWithCutoffArtificialOneClusterImp(_sys, ptcl_local, adr_real_start, adr_real_end, n_group, adr_first_ptcl_arti, _acorr_flag);

            // obtain correction for real particles in clusters use tree neighbor search
            for (int j=adr_real_start; j<adr_real_end; j++) {
                PS::S64 adr = ptcl_local[j].adr_org;
                // only do for local particles
#ifdef HARD_DEBUG
                if(adr>=0) assert(_sys[adr].id==ptcl_local[j].id);
#endif
                if(adr>=0) correctForceWithCutoffTreeNeighborOneParticleImp<Tpsoft, Ttree, Tepj>(_sys[adr], _tree, _acorr_flag);
            }
        }

        const PS::S32 n_send = _adr_send.size();
#pragma omp parallel for 
        // sending list to other nodes need also be corrected.
        for (int i=0; i<n_send; i++) {
            PS::S64 adr = _adr_send[i];
            correctForceWithCutoffTreeNeighborOneParticleImp<Tpsoft, Ttree, Tepj>(_sys[adr], _tree, _acorr_flag); 
        }
    }

    //! Soft force correction due to different cut-off function
    /* Use cluster member, 
       1. first correct for artificial particles, then for cluster member. 
       2. The c.m. force is substracted from tidal tensor force
       3. c.m. force is replaced by the averaged force on orbital particles

       @param[in] _sys: global particle system, acc is updated
       @param[in] _acorr_flag: flag to do acorr for KDKDK_4TH case
    */
    template <class Tsys>
    void correctForceWithCutoffClusterOMP(Tsys& _sys, const bool _acorr_flag=false) { 
        assert(Ptcl::group_data_mode == GroupDataMode::artificial);

        PS::F64 G = ForceSoft::grav_const;
        const PS::S32 n_cluster = n_ptcl_in_cluster_.size();
        auto& ap_manager = manager->ap_manager;
        const PtclH4* ptcl_local = ptcl_hard_.getPointer();
#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<n_cluster; i++) {  // i: i_cluster
            PS::S32 adr_real_start= n_ptcl_in_cluster_disp_[i];
            PS::S32 adr_real_end= n_ptcl_in_cluster_disp_[i+1];
            // artificial particle group number
            PS::S32 n_group = n_group_in_cluster_[i];
            //PS::S32 n_group_offset = n_group_in_cluster_offset_[i];
            const PS::S32* adr_first_ptcl_arti = n_group>0? &adr_first_ptcl_arti_in_cluster_[n_group_in_cluster_offset_[i]] : NULL;

            // correction for artificial particles
            correctForceWithCutoffArtificialOneClusterImp(_sys, ptcl_hard_.getPointer(), adr_real_start, adr_real_end, n_group, adr_first_ptcl_arti, _acorr_flag);

            // obtain correction for real particles in clusters
            for (int j=adr_real_start; j<adr_real_end; j++) {
                PS::S64 adr = ptcl_local[j].adr_org;
                assert(adr>=0);
#ifdef HARD_DEBUG
                assert(_sys[adr].id==ptcl_local[j].id);
#endif
                //self-potential correction for non-group member, group member has mass zero, so no need correction
                // for binary without artificial particles, correction is needed.
                if (_sys[adr].group_data.artificial.isSingle()
                    || (_sys[adr].group_data.artificial.isMember() && _sys[adr].getParticleCMAddress()<0)) {
                    PS::F64 pot_cor = G*_sys[adr].mass/manager->r_out_base;
                    _sys[adr].pot_tot += pot_cor;
                    _sys[adr].pot_soft += pot_cor;
                }

                // cluster member
                for (int k=adr_real_start; k<adr_real_end; k++) {
                    if(k==j) continue;
#ifdef KDKDK_4TH
                    if(_acorr_flag) {
                        PS::S64 adr_k = ptcl_local[k].adr_org;
                        assert(adr_k>=0);
                        calcAcorrShortWithLinearCutoff(_sys[adr], _sys[adr_k]);
                    }
                    else
#endif
                        calcAccPotShortWithLinearCutoff(_sys[adr], ptcl_local[k]);
                }

                // orbital artificial particle
                for (int k=0; k<n_group; k++) {
                    // loop artificial particle orbital
                    PS::S32 k_start = adr_first_ptcl_arti[k];
#ifdef ARTIFICIAL_PARTICLE_DEBUG
                    if (k_start<0) assert(!manager->tidal_tensor_switcher||(n_group==1&&adr_real_end-adr_real_start==2));
#endif
                    if (k_start<0) continue;
                    auto* porb_k = ap_manager.getOrbitalParticles(&(_sys[k_start]));
                    for (int ki=0; ki<ap_manager.getOrbitalParticleN(); ki++) {
#ifdef KDKDK_4TH
                        if(_acorr_flag) 
                            calcAcorrShortWithLinearCutoff(_sys[adr], porb_k[ki]);
                        else
#endif
                            calcAccPotShortWithLinearCutoff(_sys[adr], porb_k[ki]);
                    }
                }
//#ifdef STELLAR_EVOLUTION
//                // correct soft potential energy of one particle change due to mass change
//                correctSoftPotMassChangeOneParticle(_sys[adr]);
//#endif
            }
        }
    }

    //! Correct force due to change over factor change
    /*!
       @param[in,out] _sys: global particle system, acc is updated
       @param[in] _tree: tree for force, to get neighbor list
       @param[in] _adr_send: for connected case, correct sending list
       @param[in] _n_send: sending particle number
     */
    template <class Tsys, class Ttree, class Tepj>
    void correctForceForChangeOverUpdateOMP(Tsys& _sys, Ttree& _tree, 
                                            const PS::S32*  _adr_send=NULL, const PS::S32 _n_send=0) {
        const PS::S32 n_cluster = i_cluster_changeover_update_.size();
        //auto& ap_manager = manager->ap_manager;
#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<n_cluster; i++) {  // i: i_cluster
            PS::S32 i_cluster = i_cluster_changeover_update_[i];
            PS::S32 adr_real_start= n_ptcl_in_cluster_disp_[i_cluster];
            PS::S32 adr_real_end= n_ptcl_in_cluster_disp_[i_cluster+1];
            
            // correction for artificial particles
            /* c.m. force is not sum of orbital force anymore, suppress this part
            // artificial particle group number
            PS::S32 n_group = n_group_in_cluster_[i_cluster];
            const PS::S32* adr_first_ptcl_arti = n_group>0? &adr_first_ptcl_arti_in_cluster_[n_group_in_cluster_offset_[i_cluster]] : NULL;
            for (int j=0; j<n_group; j++) {  // j: j_group
                PS::S32 j_start = adr_first_ptcl_arti[j];
                auto* pj = &(_sys[j_start]);
                
                // loop orbital particles
                auto* porb_j = ap_manager.getOrbitalParticles(pj);
                const PS::S32 n_orb = ap_manager.getOrbitalParticleN();
                for (int k=0; k<n_orb; k++) { 
                    // k: k_ptcl_arti
                    bool changek = porb_j[k].changeover.r_scale_next!=1.0;

                    // loop orbital artificial particle
                    // group
                    for (int kj=0; kj<n_group; kj++) { // group
                        PS::S32 kj_start = adr_first_ptcl_arti[kj];
                        auto* porb_kj = ap_manager.getOrbitalParticles(&_sys[kj_start]);

                        // particle arti orbital
                        if (porb_kj[0].changeover.r_scale_next!=1.0 || changek) {
                            for (int kk=0; kk<n_orb; kk++) {
                                if(&porb_kj[kk]==&porb_j[k]) continue; //avoid same particle
                                // in rare case, equal mass systems with circular orbit can have two members locating at the same positions, this can result in dr2=0 and NaN
                                calcAccChangeOverCorrection(porb_j[k], porb_kj[kk]);
                            }
                        }
                    }

                    //loop real particle
                    for (int kj=adr_real_start; kj<adr_real_end; kj++) {
                        if (ptcl_hard_[kj].changeover.r_scale_next!=1.0 || changek) {
                            calcAccChangeOverCorrection(porb_j[k], ptcl_hard_[kj]);
                        }
                    }
                }

                // correct c.m. average force
                ap_manager.correctOrbitalParticleForce(pj);
            }
            */

            // correction for real particles
            for (int j=adr_real_start; j<adr_real_end; j++) {
                PS::S64 adr = ptcl_hard_[j].adr_org;
                if(adr>=0) {
                    bool change_i = _sys[adr].changeover.r_scale_next!=1.0;
                    Tepj * ptcl_nb = NULL;
                    PS::S32 n_ngb = _tree.getNeighborListOneParticle(_sys[adr], ptcl_nb);
                    for(PS::S32 k=0; k<n_ngb; k++){
                        if (ptcl_nb[k].id == _sys[adr].id) continue;

                        if (ptcl_nb[k].changeover.r_scale_next!=1.0 || change_i) 
                            calcAccChangeOverCorrection(_sys[adr], ptcl_nb[k]);
                    }
                }
                // update changeover; keep the r_search >= r_out invariant
                // (mass changes and pending rescales can grow r_out after the
                // last calcRSearch)
                ptcl_hard_[j].changeover.updateWithRScale();
                if (ptcl_hard_[j].r_search < ptcl_hard_[j].changeover.getRout())
                    ptcl_hard_[j].r_search = ptcl_hard_[j].changeover.getRout();
                if(adr>=0) {
                    _sys[adr].changeover.updateWithRScale();
                    if (_sys[adr].r_search < _sys[adr].changeover.getRout())
                        _sys[adr].r_search = _sys[adr].changeover.getRout();
                }
            }
            
        }
#pragma omp parallel for 
        // sending list to other nodes need also be corrected.
        for (int i=0; i<_n_send; i++) {
            PS::S64 adr = _adr_send[i];
            bool change_i = _sys[adr].changeover.r_scale_next!=1.0;
            Tepj * ptcl_nb = NULL;
            PS::S32 n_ngb = _tree.getNeighborListOneParticle(_sys[adr], ptcl_nb);
            for(PS::S32 k=0; k<n_ngb; k++){
                if (ptcl_nb[k].id == _sys[adr].id) continue;
                
                if (ptcl_nb[k].changeover.r_scale_next!=1.0 || change_i) 
                    calcAccChangeOverCorrection(_sys[adr], ptcl_nb[k]);
            }
            _sys[adr].changeover.updateWithRScale();
        }
        
    }


    //! Soft force correction due to different cut-off function
    /*! Use tree neighbor search for all particles.
       c.m. force is replaced by the averaged force on orbital particles
       Tidal tensor particle subtract the c.m. acc
       @param[in] _sys: global particle system, acc is updated
       @param[in] _tree: tree for force
       @param[in] _adr_ptcl_artificial_start: start address of artificial particle in _sys
       @param[in] _ap_manager: artificial particle manager
     */
    template <class Tsys, class Tpsoft, class Ttree, class Tepj>
    static void correctForceWithCutoffTreeNeighborOMP(Tsys& _sys,
                                                      Ttree& _tree,
                                                      const PS::S32 _adr_ptcl_artificial_start,
                                                      ArtificialParticleManager& _ap_manager,
                                                      const bool _acorr_flag=false) {
        // for artificial particle
        const PS::S32 n_tot = _sys.getNumberOfParticleLocal();

#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<n_tot; i++) {
            correctForceWithCutoffTreeNeighborOneParticleImp<Tpsoft, Ttree, Tepj>(_sys[i], _tree, _acorr_flag);
        }
        const PS::S32 n_artificial = _ap_manager.getArtificialParticleN();
#ifdef HARD_DEBUG
        assert((n_tot-_adr_ptcl_artificial_start)%n_artificial==0);
#endif
#pragma omp parallel for schedule(dynamic)
        for (int i=_adr_ptcl_artificial_start; i<n_tot; i+=n_artificial)
            // c.m. subtraction only in the force-evaluation phase (see
            // correctForceWithCutoffArtificialOneClusterImp for the acorr rationale)
            if (!_acorr_flag) _ap_manager.correctArtficialParticleForce(&(_sys[i]));
    }

};

