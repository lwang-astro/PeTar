#pragma once
#ifdef P3T_64BIT
#define CALC_EP_64bit
#define CALC_SP_64bit
#define RSQRT_NR_EPJ_X4
#define RSQRT_NR_SPJ_X4

#elif P3T_MIXBIT
#define CALC_EP_64bit
#define RSQRT_NR_EPJ_X4

#else
#define RSQRT_NR_EPJ_X2
#define RSQRT_NR_SPJ_X2
#endif 

#if defined(INTRINSIC_K) || defined(INTRINSIC_X86)
#define INTRINSIC
#endif

#include<iostream>
#include<iomanip>
#include<fstream>
#include<string>
#include<sstream>
#include<vector>
#include<dirent.h>
#include<sys/stat.h>
#include<cstdio>
#include<cstdlib>
#include<utility>
#include<algorithm>
#include<unistd.h>
//#include<unistd.h>
#include<cstring>
#include<getopt.h>

#ifdef MPI_DEBUG
#include <mpi.h>
// Send recv debug
int MPI_Isend(void* buffer, int count, MPI_Datatype datatype, int dest, int tag, MPI_Comm comm, MPI_Request* req)
{
   int ret;

   int size;
   MPI_Type_size(datatype, &size);
   std::cerr<<"MPI_ISend count "<<count<<" dest "<<dest<<" datatype "<<size<<" tag "<<tag<<std::endl;

   ret = PMPI_Isend(buffer, count, datatype, dest, tag, comm, req);

   return ret;
}

// Debug
int MPI_Irecv(void* buffer, int count, MPI_Datatype datatype, int dest, int tag, MPI_Comm comm, MPI_Request* req)
{
   int ret;

   int size;
   MPI_Type_size(datatype, &size);
   std::cerr<<"MPI_IRecv count "<<count<<" dest "<<dest<<" datatype "<<size<<" tag "<<tag<<std::endl;

   ret = PMPI_Irecv(buffer, count, datatype, dest, tag, comm, req);

   return ret;
}
#endif

#include<get_version.hpp>
#include<particle_simulator.hpp>
#include"hard_assert.hpp"
#include"soft_ptcl.hpp"
#include"soft_force.hpp"
#include"astro_units.hpp"
#ifdef USE_GPU
#include"force_gpu_cuda.hpp"
#endif
#ifdef USE_FUGAKU
#include "force_fugaku.hpp"
#endif
#ifdef USE_TSV110
#include "force_tsv110.hpp"
#endif
#include"energy.hpp"
#include"hard.hpp"
#include"io.hpp"
#include"status.hpp"
#include"particle_distribution_generator.hpp"
#include"domain.hpp"
#include"cluster_list.hpp"
#include"kickdriftstep.hpp"
#include"output_commit_manager.hpp"
#ifdef PROFILE
#include"profile.hpp"
#endif
#include"static_variables.hpp"
#include"escaper.hpp"
#ifdef GALPY
#include"galpy_interface.h"
#endif
#if defined(BSE_BASE) || defined(DISK_STAR_MERGER)
#include"rand_interface.hpp"
#endif
#ifdef AGAMA
#include "agama_interface.h"
#endif

//! IO parameters for Petar
class IOParamsPeTar{
public:
    // IO parameters
    IOParamsContainer input_par_store;
    IOParams<PS::F64> theta;
    IOParams<PS::S64> tree_nleaf_limit;
    IOParams<PS::S64> tree_ngroup_limit;
    IOParams<PS::S64> tree_nstep_mklist;
    IOParams<PS::S64> n_smp_ave;
    IOParams<PS::S64> n_bin;
    IOParams<PS::F64> time_end;
    IOParams<PS::S64> unit_set;
    IOParams<PS::F64> gravitational_constant;
    IOParams<PS::S64> n_glb;
    IOParams<PS::F64> dt_soft;
    IOParams<PS::F64> r_out;
    IOParams<PS::F64> r_in_over_out;
    IOParams<PS::F64> dt_soft_kepler_nstep;
    IOParams<PS::F64> dt_soft_sigma_factor; // factor for dt_soft based on sigma_1D
    IOParams<PS::F64> r_search_vel_factor;
    IOParams<PS::F64> r_search_peri_factor;
    IOParams<PS::F64> r_search_min;
    IOParams<PS::F64> r_escape;
    IOParams<PS::F64> dt_snap;
    IOParams<PS::S64> data_format;
    IOParams<PS::S64> write_style;
    IOParams<PS::F64> pack_volume_size;
    IOParams<PS::S64> append_switcher;
    IOParams<PS::S64> keep_tmp_on_startup;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
    IOParams<PS::S64> domain_weight_mode;
    IOParams<PS::S64> domain_nstep;
#endif
    IOParams<std::string> fname_snp;
    IOParams<std::string> fname_par;
    IOParams<std::string> fname_inp;

    // flag
    bool print_flag; 
    bool update_changeover_flag;
    bool update_rsearch_flag;
    // flags to trace whether the corresponding options are explicitly given in the command line
    // (used to detect stale auto-determined values stored in the restart parameter file)
    bool dt_soft_opt_flag;
    bool r_out_opt_flag;
    bool r_search_min_opt_flag;

    IOParamsPeTar(): input_par_store(), 
                     theta            (input_par_store, 0.3,  "T",  "Particle-tree opening angle theta"),
                     tree_nleaf_limit     (input_par_store, 20,   "tree-nleaf-limit", "Particle-tree leaf number limit; Optimal value should be slightly >= artificial particle number (tidal tensor 8 + anti-force sample 3) + 2 (binary member) + 1 (binary c.m.)"),
#ifdef USE__AVX512
                     tree_ngroup_limit    (input_par_store, 1024, "tree-ngroup-limit", "Particle-tree group number limit; Optimal value for x86-AVX512 is 1024"),    
#else
                     tree_ngroup_limit    (input_par_store, 512,  "tree-ngroup-limit", "Particle-tree group number limit; Optimal value for x86-AVX2 is 512"),
#endif
                     tree_nstep_mklist    (input_par_store, 2,    "tree-nstep-mklist", "Particle-tree make-list interval in number of soft-step"),
                     n_smp_ave        (input_par_store, 100,  "n-sample-average", "Average target number of sample particles per process"),
                     n_bin            (input_par_store, 0,    "b", "Number of primordial binaries (n_bin) for initialization (assuming the binaries' IDs are 1,2*n_bin)"),
                     time_end         (input_par_store, 10.0, "t", "End time of simulation"),
                     unit_set         (input_par_store, 0,    "u", "Input data unit; 0: based on the value of G; 1: mass:Msun, length:pc, time:Myr, velocity:pc/Myr, modify G to fit this unit set"),
                     gravitational_constant (input_par_store, 1.0, "G", "Gravitational constant, if -u 1, G = " XSTRINGIFY(G_ASTRO) " pc^3/(Msun*Myr^2)"),
                     n_glb            (input_par_store, 100000, "n", "Total number of particles, used only when the input data filename is __Plummer"),
                     dt_soft          (input_par_store, 0.0,  "s", "Tree timestep (dt_soft); > 0: custom dt_soft value, regularized to 0.5^n, where n is an integer; = 0: check '-r r_out':;      r_out = 0 (default): dt_soft = 2.6E-4*GM/sigma_3D^3, and is regularized to 0.5^n;          sigma_3D: global 3D velocity dispersion;      r_out > 0: check '--dt-soft-sigma-factor alpha':;          alpha > 0: dt_soft = alpha*r_in/(sqrt(3)*sigma);              r_in: determined by --r-ratio and r_out;          alpha = 0 (default): dt_soft = P(r_in)/nstep;              P(r_in): the binary period with the semi-major axis of r_in;              nstep: defined by --dt-soft-kepler-nstep; Note: on restart with this option given, hermite-dt-max, r-search-min and r_out (if -r not given) are re-determined"),
                     r_out            (input_par_store, 0.0,  "r", "Outer changeover radius (r_out); > 0: custom r_out value and check '-s dt_soft';      dt_soft = 0: calculate dt_soft and then adjust r_out by dt_soft;      dt_soft > 0: use custom r_out directly; = 0 (default): check '--dt-soft-sigma-factor alpha':;      alpha > 0: r_out = alpha*dt_soft*sigma_3D/r-ratio;          sigma_3D: global 3D velocity dispersion;          r-ratio: defined by --r-ratio;      alpha = 0 (default): r_out = a(r_in)/r-ratio;          a(r_in): the binary semi-major axis with the period of nstep*dt_soft;          nstep: defined by --dt-soft-kepler-nstep; Note: on restart with this option given, r-search-min, r-search-group, r-group,;      hermite-acc-offset-sq and dt_soft (if -s not given) are re-determined"),
                     r_in_over_out    (input_par_store, 0.1,  "r-ratio", "Ratio between inner (r_in) and outer (r_out) changeover radii; Note: on restart with this option given, r-search-group and r-group are re-determined"),
#ifdef KDKDK_4TH
                     dt_soft_kepler_nstep(input_par_store, 16.0, "dt-soft-kepler-nstep", "Factor 'nstep' to determine dt_soft by P(r_in)/nstep, see option '-s' and '-r'"),
#else
                     dt_soft_kepler_nstep(input_par_store, 64.0, "dt-soft-kepler-nstep", "Factor 'nstep' to determine dt_soft by P(r_in)/nstep, see option '-s' and '-r'"),
#endif
                     dt_soft_sigma_factor(input_par_store, 0.0, "dt-soft-sigma-factor", "Factor 'alpha' to determine dt_soft by alpha*r_in/sigma_3D, see option '-s' and '-r'; = 0: not used, apply --dt-soft-kepler-nstep; > 0: use this option instead of '--dt-soft-kepler-nstep'"),
                     r_search_vel_factor (input_par_store, 3.0,  "r-search-vel-factor", "Neighbor search coefficient for velocity check (v*dt)"),
                     r_search_peri_factor(input_par_store, 1.5, "r-search-peri-factor", "Neighbor search coefficient for periapsis check"),
                     r_search_min     (input_par_store, 0.0,  "r-search-min", "Minimum neighbor search radius for hard clusters; = 0: auto-determine by max(search-vel-factor*sigma_1D*dt_soft + rout, 1.2 r_out); > 0: custom search radius value; Note: on restart with -s, -r or --r-search-vel-factor given, the stored value is re-determined"),
                     r_escape         (input_par_store, PS::LARGE_FLOAT,  "r-escape", "Object escape radius criterion; < 0: remove objects when r>-r_escape; >= 0: remove objects when r>r_escape and energy>0"),
                     dt_snap          (input_par_store, 1.0,  "o", "Output time interval for particle dataset snapshots"),
                     data_format      (input_par_store, 2,    "i", "Data file reading and writing format; snapshots, status and escaper outputs follow the write mode selected here; 0: read and write in BINARY; 1: read and write in ASCII; 2: read in ASCII, write in BINARY; 3: read in BINARY, write in ASCII"),
                     write_style      (input_par_store, 1,    "w", "Data file writing style; 0: no output; 1: write all files separately; 2. write snapshots in status files in one line per step (no MPI support); 3. write files except snapshots; 4: write snapshots in the packed append-only container [prefix].pack.<id> with the index [prefix].pack.idx (BINARY snapshot write format only, see --pack-volume-size)"),
                     pack_volume_size (input_par_store, 0.0, "pack-volume-size", "Maximum size (GiB) of one packed snapshot volume file used by the packed output style (-w 4); when the next snapshot record would exceed it, a new volume [prefix].pack.<id> is started; 0: no limit (single volume)"),
                     append_switcher  (input_par_store, 1,    "a", "Data file output mode; 0: overwrite files except object dump files, include header lines; 1: append files except snapshots, no header line"),
                     keep_tmp_on_startup(input_par_store, 0, "keep-tmp-on-startup", "Startup tmp handling for transactional outputs; 0: auto-remove residual tmp files before run (default); 1: keep residual tmp files and only print warning"),
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
                     domain_weight_mode(input_par_store, 0, "domain-weight-mode", "Domain decomposition weight mode for MPI parallel; 0: equal weight for each MPI processor; 1: use force calculation time as weight to obtain better load balance with losing simulation reproducibility"),
                     domain_nstep      (input_par_store, 16, "domain-nstep", "Number of steps between domain decompositions"),
#endif                     
                     fname_snp        (input_par_store, "data", "f", "Prefix of filenames for output data: [prefix].**"),
                     fname_par        (input_par_store, "data.par", "p", "Input parameter file (this option should be used first before any other options); The auto-determined filename is '[prefix of output filename].par', in default, the prefix is 'data'."),
                     fname_inp        (input_par_store, "__NONE__", "snap-filename", "Input data file", NULL, false),
                     print_flag(false), update_changeover_flag(false), update_rsearch_flag(false),
                     dt_soft_opt_flag(false), r_out_opt_flag(false), r_search_min_opt_flag(false) {}

    
    //! reading parameters from GNU option API
    /*!
      @param[in] argc: number of options
      @param[in] argv: string of options
      @param[in] opt_used_pre: already used option number from previous reading, use to correctly count the remaining argument number
      \return -1 if help is used; else the used number of argv
     */
    int read(int argc, char *argv[], const int opt_used_pre=0) {
        static int petar_flag=-1;
        static struct option long_options[] = {
            {tree_nleaf_limit.key,         required_argument, &petar_flag, 1},
            {tree_ngroup_limit.key,        required_argument, &petar_flag, 2},
            {tree_nstep_mklist.key,      required_argument, &petar_flag, 3},
            {n_smp_ave.key,            required_argument, &petar_flag, 4},
            {r_in_over_out.key,        required_argument, &petar_flag, 5},
            {dt_soft_kepler_nstep.key, required_argument, &petar_flag, 6},
            {dt_soft_sigma_factor.key, required_argument, &petar_flag, 7},
            {r_search_vel_factor.key,    required_argument, &petar_flag, 8},  
            {r_search_peri_factor.key,   required_argument, &petar_flag, 9}, 
            {r_search_min.key,         required_argument, &petar_flag, 10},
            {r_escape.key,             required_argument, &petar_flag, 11},
            {keep_tmp_on_startup.key,  required_argument, &petar_flag, 15},
            {pack_volume_size.key,     required_argument, &petar_flag, 16},
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            {domain_weight_mode.key,   required_argument, &petar_flag, 12},
            {domain_nstep.key,        required_argument, &petar_flag, 13},
#endif
            {"disable-print-info",     no_argument,       &petar_flag, 14},
            {"help",                  no_argument, 0, 'h'},        
            {0,0,0,0}
        };

        int opt_used = opt_used_pre;
        int copt;
        int option_index;
        optind = 0; // reset getopt
        while ((copt = getopt_long(argc, argv, "-i:a:t:s:r:o:b:n:u:G:T:f:p:w:h", long_options, &option_index)) != -1) 
            switch (copt) {
            case 0:
                switch (petar_flag) {
                case 1:
                    tree_nleaf_limit.value = atoi(optarg);
                    if(print_flag) tree_nleaf_limit.print(std::cout);
                    opt_used += 2;
                    assert(tree_nleaf_limit.value>0);
                    break;
                case 2:
                    tree_ngroup_limit.value = atoi(optarg);
                    if(print_flag) tree_ngroup_limit.print(std::cout);
                    opt_used += 2;
                    assert(tree_ngroup_limit.value>0);
                    break;
                case 15:
                    keep_tmp_on_startup.value = atoi(optarg);
                    if(print_flag) keep_tmp_on_startup.print(std::cout);
                    opt_used += 2;
                    assert(keep_tmp_on_startup.value==0 || keep_tmp_on_startup.value==1);
                    break;
                case 16:
                    pack_volume_size.value = atof(optarg);
                    if(print_flag) pack_volume_size.print(std::cout);
                    opt_used += 2;
                    assert(pack_volume_size.value>=0.0);
                    break;
                case 3:
                    tree_nstep_mklist.value = atoi(optarg);
                    if(print_flag) tree_nstep_mklist.print(std::cout);
                    opt_used += 2;
                    assert(tree_nstep_mklist.value>0);
                    break;
                case 4:
                    n_smp_ave.value = atoi(optarg);
                    if(print_flag) n_smp_ave.print(std::cout);
                    opt_used += 2;
                    assert(n_smp_ave.value>0.0);
                    break;
                case 5:
                    r_in_over_out.value = atof(optarg);
                    if(print_flag) r_in_over_out.print(std::cout);
                    update_changeover_flag = true;
                    opt_used += 2;
                    assert(r_in_over_out.value>0.0);
                    assert(r_in_over_out.value<1.0);
                    break;
                case 6:
                    dt_soft_kepler_nstep.value = atof(optarg);
                    if(print_flag) dt_soft_kepler_nstep.print(std::cout);
                    opt_used += 2;
                    assert(dt_soft_kepler_nstep.value>0.0);
                    break;
                case 7:
                    dt_soft_sigma_factor.value = atof(optarg);
                    if(print_flag) dt_soft_sigma_factor.print(std::cout);
                    opt_used += 2;
                    assert(dt_soft_sigma_factor.value>0.0);
                    break;
                case 8:
                    r_search_vel_factor.value = atof(optarg);
                    if(print_flag) r_search_vel_factor.print(std::cout);
                    opt_used += 2;
                    update_rsearch_flag = true;
                    assert(r_search_vel_factor.value>0.0);
                    break;
                case 9:
                    r_search_peri_factor.value = atof(optarg);
                    if(print_flag) r_search_peri_factor.print(std::cout);
                    opt_used += 2;
                    assert(r_search_peri_factor.value>=1.0);
                    break;
                case 10:
                    r_search_min.value = atof(optarg);
                    if(print_flag) r_search_min.print(std::cout);
                    update_rsearch_flag = true;
                    r_search_min_opt_flag = true;
                    opt_used += 2;
                    break;
                case 11:
                    r_escape.value = atof(optarg);
                    if(print_flag) r_escape.print(std::cout);
                    opt_used += 2;
                    break;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
                case 12:
                    domain_weight_mode.value = atoi(optarg);
                    if(print_flag) domain_weight_mode.print(std::cout);
                    opt_used += 2;
                    break;
                case 13:
                    domain_nstep.value = atoi(optarg);
                    if(print_flag) domain_nstep.print(std::cout);
                    opt_used += 2;
                    assert(domain_nstep.value>0);
                    break;
#endif
                case 14:
                    print_flag = false;
                    opt_used ++;
                    break;
                default:
                    break;
                }
                break;
            case 'i':
                data_format.value = atoi(optarg);
                if(print_flag) data_format.print(std::cout);
                assert(data_format.value>=0&&data_format.value<=3);
                opt_used += 2;
                break;
            case 'a':
                append_switcher.value=atoi(optarg);
                if(print_flag) append_switcher.print(std::cout);
                assert(append_switcher.value>=0&&append_switcher.value<=1);
                opt_used += 2;
                break;
            case 't':
                time_end.value = atof(optarg);
                if(print_flag) time_end.print(std::cout);
                opt_used += 2;
                assert(time_end.value>=0.0);
                break;
            case 's':
                dt_soft.value = atof(optarg);
                if(print_flag) dt_soft.print(std::cout);
                update_rsearch_flag = true;
                dt_soft_opt_flag = true;
                opt_used += 2;
                assert(dt_soft.value>=0.0);
                break;
            case 'r':
                r_out.value = atof(optarg);
                if(print_flag) r_out.print(std::cout);
                update_rsearch_flag = true;
                update_changeover_flag = true;
                r_out_opt_flag = true;
                opt_used += 2;
                assert(r_out.value>=0.0);
                break;
            case 'o':
                dt_snap.value = atof(optarg);
                if(print_flag) dt_snap.print(std::cout);
                opt_used += 2;
                assert(dt_snap.value>0.0);
                break;
            case 'b':
                n_bin.value = atoi(optarg);
                if(print_flag) n_bin.print(std::cout);
                opt_used += 2;
                assert(n_bin.value>=0);
                break;
            case 'n':
                n_glb.value = atol(optarg);
                if(print_flag) n_glb.print(std::cout);
                opt_used += 2;
                assert(n_glb.value>0);
                break;
            case 'u':
                unit_set.value = atoi(optarg);
                if(print_flag) unit_set.print(std::cout);
                opt_used += 2;
                assert(unit_set.value>=0);
                break;
            case 'G':
                gravitational_constant.value = atof(optarg);
                if(print_flag) gravitational_constant.print(std::cout);
                opt_used += 2;
                assert(gravitational_constant.value>0.0);
                break;
            case 'T':
                theta.value = atof(optarg);
                if(print_flag) theta.print(std::cout);
                opt_used += 2;
                assert(theta.value>=0.0);
                break;
            case 'f':
                fname_snp.value = optarg;
                if(print_flag) fname_snp.print(std::cout);
                opt_used += 2;
                break;
            case 'p':
                fname_par.value = optarg;
                if(print_flag) {
                    std::string fpetar_par = fname_par.value;
                    FILE* fpar_in;
                    if( (fpar_in = fopen(fpetar_par.c_str(),"r")) == NULL) {
                        fprintf(stderr,"Error: Cannot open file %s.\n", fpetar_par.c_str());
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
            case 'w':
                write_style.value = atoi(optarg);
                if(print_flag) write_style.print(std::cout);
                opt_used += 2;
                break;
            case 'h':
                if(print_flag){
                    std::cout<<"Usage: petar [option] filename"<<std::endl;
                    std::cout<<"       filename: initial or restart data (snapshot) filename\n"
                             <<"       Data file content:\n"
                             <<"            First line: \n"
                             <<"             1. File_ID: 0 for initialization, else for restarting\n"
                             <<"             2. N_particle \n"
                             <<"             3. Time\n"
#ifdef RECORD_CM_IN_HEADER
                             <<"             4-6: offset of system centeral position (assuming galactic center is the coordiante origin in the case of Galpy)\n"
                             <<"             7-9: offset of system centeral velocity\n"
#endif
                             <<"            Following lines:\n";
                    FPSoft::printTitleWithMeaning(std::cout,0,13);
                    std::cout<<"** PS: (*) show initialization values which should be used together with FILE_ID = 0"<<std::endl;
                    std::cout<<"       [formatted] indicates that the value is only for save, cannot be directly read"<<std::endl;
                    std::cout<<"----- Main Options: -----\n";
                    std::cout<<"  -h(--help):  print help"<<std::endl;
                    input_par_store.printHelp(std::cout, true);
                    std::cout<<"  --disable-print-info:        Do not print information"<<std::endl;
                    //std::cout<<"        --disable-write-info:  "<<"Do not write information"<<std::endl;
                }
                return -1;
            case 1:
                // non-option argument (returned one by one because the
                // optstring starts with '-'): the input data filename.
                // Capturing it here instead of taking argv[argc-1] keeps the
                // filename detected when options (in particular their negative
                // values, e.g. --rlo_gamma_angmom -1) appear after it, and
                // when the last argument is a negative option value.
                fname_inp.value = optarg;
                opt_used++;
                if(print_flag) std::cout<<"Reading data file name: "<<fname_inp.value<<std::endl;
                break;
            case '?':
                // unknown option: when it is a long option given without an
                // attached '=' value (e.g. --rlo_gamma_angmom), the next argv
                // element that does not start with '-' is its value; skip it
                // so that it is not mistaken for the input data filename
                if (optind>0 && optind<argc
                    && strncmp(argv[optind-1],"--",2)==0
                    && strchr(argv[optind-1],'=')==NULL
                    && argv[optind][0]!='-') optind++;
                opt_used +=2;
                break;
            default:
                break;
            }

        // count used options
        opt_used ++;
        //std::cout<<"Opt used:"<<opt_used<<std::endl;

        // arguments after a '--' terminator are literal (e.g. filenames
        // starting with '-'); take the first remaining one as the input data
        // filename if none was captured in the option loop
        if (fname_inp.value=="__NONE__" && optind<argc) {
            fname_inp.value = argv[optind];
            opt_used++;
            if(print_flag) std::cout<<"Reading data file name: "<<fname_inp.value<<std::endl;
        }

        if(print_flag) std::cout<<"----- Finish reading main options -----\n";

        return opt_used-1;
    }

    //! write PeTar parameter sets in ASCII format
    /*! 
      @param[in] _filename_prefix: output filename prefix; the actual filename will be _filename_prefix.petar
    */
    void writeModelParamsAscii(const std::string& _filename_prefix) {
        std::string fpetar_par = _filename_prefix;
        if (print_flag) std::cout << "Save PeTar parameters to file " << fpetar_par << std::endl;
        FILE* fpar_out;
        if ((fpar_out = fopen(fpetar_par.c_str(), "w")) == NULL) {
            fprintf(stderr, "Error: Cannot open file %s.\n", fpetar_par.c_str());
            abort();
        }
        input_par_store.writeAscii(fpar_out);
        fclose(fpar_out);
    }

    //! check paramters
    bool checkParams() {
#ifdef ORBIT_SAMPLING
        assert(n_split.value>=0);
#endif
        assert(r_search_vel_factor.value>0.0);
        assert(r_search_peri_factor.value>=1.0);
        assert(data_format.value>=0 && data_format.value<=3);
        assert(time_end.value>=0.0);
        assert(dt_soft.value>=0.0);
        assert(dt_snap.value>0.0);
        assert(n_bin.value>=0);
        assert(n_glb.value>0);
        assert(tree_ngroup_limit.value>0);
        assert(tree_nleaf_limit.value>0);
        assert(tree_nstep_mklist.value>0);
        assert(n_smp_ave.value>0.0);
        assert(theta.value>=0.0);
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        assert(domain_weight_mode.value>=0 && domain_weight_mode.value<=1);
        assert(domain_nstep.value>0);
#endif
        return true;
    }

};


//! main control class
class PeTar {
public:
#ifdef USE_QUAD
    typedef PS::TreeForForce<PS::SEARCH_MODE_LONG_SYMMETRY, ForceSoft, EPISoft, EPJSoft, MomentQuadrupole, MomentQuadrupole, PS::SPJQuadrupole> TreeForce;
    //typedef PS::TreeForForceLong<ForceSoft, EPISoft, EPJSoft>::QuadrupoleWithSymmetrySearch TreeForce; 
#else
    typedef PS::TreeForForce<PS::SEARCH_MODE_LONG_SYMMETRY, ForceSoft, EPISoft, EPJSoft, MomentMonopole, MomentMonopole, PS::SPJMonopole> TreeForce;
    //typedef PS::TreeForForceLong<ForceSoft, EPISoft, EPJSoft>::MonopoleWithSymmetrySearch TreeForce;
#endif
    typedef PS::ParticleSystem<FPSoft> SystemSoft;

    // For neighbor searching
    typedef PS::TreeForForceShort<ForceSoft, EPISoft, EPJSoft>::Symmetry TreeNB;

    // IO
    IOParamsPeTar input_parameters;
    IOParamsHard hard_parameters;
#ifdef BSE_BASE
    IOParamsBSE bse_parameters;
    std::string fbse_par_suffix = BSEManager::getBSEOutputFilenameSuffix();
    std::string fsse_par_suffix = BSEManager::getSSEOutputFilenameSuffix();
#endif // BSE_BASE
#ifdef DISK_STAR_MERGER
    IOParamsDiskStarMerger disk_star_merger_parameters;
#endif
#if (defined(BSE_BASE) || defined(DISK_STAR_MERGER))
    IOParamsRand rand_parameters;
#endif
#ifdef GALPY
    IOParamsGalpy galpy_parameters;
#endif
#ifdef AGAMA
    IOParamsAgama agama_parameters;
#endif
#ifdef EXTERNAL_HARD
    IOParamsExternalHard external_hard_parameters;
#endif

#ifdef PROFILE
    PS::S32 dn_loop;
    SysProfile profile;
    SysCounts  n_count;
    SysCounts  n_count_sum;
    FDPSProfile  tree_soft_profile;
    FDPSProfile  tree_nb_profile;
    std::ofstream fprofile;
#endif

    Status stat;
    std::ofstream fstatus;
    std::ofstream fsnaplst;
    // packed snapshot container state (-w 4): current volume id and the
    // committed byte count within that volume (rank 0 authoritative)
    std::ofstream fpackidx;
    PS::S64 pack_volume_id;
    PS::S64 pack_volume_bytes;
    bool pack_state_recovered;
    // last committed index record seen at recovery (readParameters time);
    // used by initialParameters for the stale-trailing-records warning after
    // the restart snapshot header has actually been read
    PS::S64 pack_idx_last_nfile;
    PS::F64 pack_idx_last_time;
    PS::F64 time_kick;
    OutputCommitManager output_commit_manager;

    // escaper
    Escaper escaper;
    std::ofstream fesc;

    // file system
    FileHeader file_header;
    SystemSoft system_soft;

    // particle index map
    std::map<PS::S64, PS::S32> id_adr_map;

    // domain
    PS::S64 n_loop; // count for domain decomposition
    PS::F64 domain_decompose_weight;
    PS::DomainInfo dinfo;
    PS::F64ort * pos_domain;
#ifdef FDPS_COMM
    PS::CommInfo comm_info; // MPI communicator
#endif

    // tree time step manager
    KickDriftStep dt_manager;

    // tree
    TreeNB tree_nb;
    TreeForce tree_soft;
    bool tree_mklist_flag;

    // random manager
#if (defined(BSE_BASE) || defined(DISK_STAR_MERGER))      
    RandomManager rand_manager;
#endif

#ifdef GALPY
    GalpyManager galpy_manager;
#endif
#ifdef AGAMA
    AgamaManager agama_manager;
#endif

    // hard integrator
    HardManager hard_manager;
    SystemHard system_hard_one_cluster;
    SystemHard system_hard_isolated;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
    SystemHard system_hard_connected;
#endif
    int n_interrupt_glb;

    // mass change particle list
    PS::ReallocatableArray<PS::S32> mass_modify_list;

    // remove list
    PS::ReallocatableArray<PS::S32> remove_list;
    PS::ReallocatableArray<PS::S64> remove_id_record;
    PS::S32 n_remove;

    // search cluster
    SearchCluster search_cluster;

    // safety check flag
    bool read_parameters_flag;
    bool read_data_flag;
    bool initial_parameters_flag;
    bool initial_step_flag;

    // MPI 
    PS::S32 my_rank;
    PS::S32 n_proc;

    // FPDS flag
    static bool initial_fdps_flag;

    bool isOutputBinary() const {
        return (input_parameters.data_format.value==0 || input_parameters.data_format.value==2);
    }

    static std::string makeTmpPath(const std::string& path) {
        return path + ".tmp";
    }

    //! packed-container volume filename ([prefix].pack.<zero-padded id>)
    std::string packVolumePath(const PS::S64 _volume_id) const {
        char suffix[32];
        std::snprintf(suffix, sizeof(suffix), ".pack.%04lld", (long long)_volume_id);
        return input_parameters.fname_snp.value + std::string(suffix);
    }

    //! discover packed-container volume files ([prefix].pack.<digits>),
    //! supporting a directory component in the prefix; returns (volume id,
    //! path) pairs sorted by id
    static std::vector<std::pair<PS::S64,std::string>> listPackedVolumes(const std::string& _prefix) {
        std::string dir_part = ".";
        std::string base = _prefix;
        const auto pos = _prefix.find_last_of('/');
        if (pos != std::string::npos) {
            dir_part = (pos==0) ? std::string("/") : _prefix.substr(0, pos);
            base = _prefix.substr(pos+1);
        }
        const std::string volume_prefix = base + ".pack.";
        std::vector<std::pair<PS::S64,std::string>> vols;
        DIR* dir = opendir(dir_part.c_str());
        if (dir==NULL) return vols;
        struct dirent* ent = NULL;
        while ((ent = readdir(dir)) != NULL) {
            const std::string name = ent->d_name;
            if (!hasPrefix(name, volume_prefix)) continue;
            const std::string tail = name.substr(volume_prefix.size());
            if (tail.empty()) continue;
            bool digits = true;
            for (const char c: tail) {
                if (c<'0' || c>'9') { digits = false; break; }
            }
            if (!digits) continue;
            char* end = NULL;
            const long long int vol = std::strtoll(tail.c_str(), &end, 10);
            if (end==tail.c_str()) continue;
            vols.push_back(std::make_pair((PS::S64)vol,
                          dir_part==std::string(".") ? name : dir_part+"/"+name));
        }
        closedir(dir);
        std::sort(vols.begin(), vols.end());
        return vols;
    }

    //! remove all packed-container volume files ([prefix].pack.<digits>);
    //! the index file ([prefix].pack.idx) is removed separately
    void removePackedVolumes() const {
        for (const auto& item: listPackedVolumes(input_parameters.fname_snp.value)) {
            std::remove(item.second.c_str());
        }
    }

    //! recover the packed-volume rolling state from the last committed index
    //! line; warn when the index carries records beyond the restart snapshot
    //! (trailing packed records are stale until petar.pack trim is used).
    //! \return true when the index existed and provided at least one record
    bool recoverPackStateFromIndex(const std::string& _idx_final) {
        pack_volume_id = 0;
        pack_volume_bytes = 0;
        pack_idx_last_nfile = -1;
        pack_idx_last_time = 0.0;
        std::FILE* fin = std::fopen(_idx_final.c_str(), "r");
        if (fin==NULL) {
            // append restart without an existing container: the pack starts
            // empty; snapshot numbering continues from the restart header
            return false;
        }
        char line[512];
        long long int last_nfile = -1;
        long long int last_volume = 0;
        long long int last_offset = 0;
        long long int last_nbytes = 0;
        double last_time = 0.0;
        while (std::fgets(line, sizeof(line), fin) != NULL) {
            long long int nfile, n_body, volume, nbytes, offset;
            double time;
            if (std::sscanf(line, "%lld %lf %lld %lld %lld %lld", &nfile, &time, &n_body, &volume, &nbytes, &offset)==6) {
                last_nfile = nfile; last_time = time;
                last_volume = volume; last_nbytes = nbytes; last_offset = offset;
            }
        }
        std::fclose(fin);
        if (last_nfile>=0) {
            pack_volume_id = last_volume;
            pack_volume_bytes = last_offset + last_nbytes;
            pack_idx_last_nfile = last_nfile;
            pack_idx_last_time = last_time;
            return true;
        }
        return false;
    }

    static bool hasPrefix(const std::string& text, const std::string& prefix) {
        return text.size() >= prefix.size() && text.compare(0, prefix.size(), prefix) == 0;
    }

    static bool hasSuffix(const std::string& text, const std::string& suffix) {
        return text.size() >= suffix.size() && text.compare(text.size()-suffix.size(), suffix.size(), suffix) == 0;
    }

    static bool contains(const std::string& text, const std::string& token) {
        return text.find(token) != std::string::npos;
    }

    void warnResidualTmpFilesOnStartup() const {
        if (my_rank != 0) return;

        const std::string& fname_snp = input_parameters.fname_snp.value;
        std::vector<std::string> tmp_files;

        DIR* dir = opendir(".");
        if (dir==NULL) {
            std::cerr<<"Warning! failed to scan working directory for residual .tmp files.\n";
            return;
        }

        struct dirent* ent = NULL;
        while ((ent = readdir(dir)) != NULL) {
            const std::string name = ent->d_name;
            if (name=="." || name=="..") continue;

            struct stat st;
            if (::stat(name.c_str(), &st)!=0) continue;
            if (!S_ISREG(st.st_mode)) continue;
            if (!hasSuffix(name, ".tmp") && !contains(name, ".tmp.n")) continue;

            // Restart policy: tmp files are treated as uncommitted residues and never auto-merged.
            const bool is_output_tmp = hasPrefix(name, fname_snp + ".");
            const bool is_object_tmp = hasPrefix(name, "object_");
            if (is_output_tmp || is_object_tmp) tmp_files.push_back(name);
        }
        closedir(dir);

        if (!tmp_files.empty()) {
            std::cerr<<"Warning! detected "<<tmp_files.size()<<" residual uncommitted tmp file(s).\n"
                     <<"         These files are NOT auto-merged on restart.\n"
                     <<"         Use --keep-tmp-on-startup 0 (default) to auto-remove them, or run petar.data.clear --clear-tmp manually.\n";
            const size_t n_show = std::min<size_t>(tmp_files.size(), 8);
            for (size_t i=0; i<n_show; i++) {
                std::cerr<<"         tmp["<<i<<"]: "<<tmp_files[i]<<"\n";
            }
            if (tmp_files.size() > n_show) {
                std::cerr<<"         ... ("<<(tmp_files.size()-n_show)<<" more)\n";
            }
        }
    }

    void removeResidualTmpFilesOnStartup() const {
        if (my_rank != 0) return;

        const std::string& fname_snp = input_parameters.fname_snp.value;
        int n_removed = 0;
        DIR* dir = opendir(".");
        if (dir==NULL) return;

        struct dirent* ent = NULL;
        while ((ent = readdir(dir)) != NULL) {
            const std::string name = ent->d_name;
            if (name=="." || name=="..") continue;

            struct stat st;
            if (::stat(name.c_str(), &st)!=0) continue;
            if (!S_ISREG(st.st_mode)) continue;
            if (!hasSuffix(name, ".tmp") && !contains(name, ".tmp.n")) continue;

            const bool is_output_tmp = hasPrefix(name, fname_snp + ".");
            const bool is_object_tmp = hasPrefix(name, "object_");
            if (!(is_output_tmp || is_object_tmp)) continue;

            if (std::remove(name.c_str())==0) n_removed++;
        }
        closedir(dir);

        if (n_removed > 0) {
            std::cerr<<"Info: removed "<<n_removed<<" residual tmp file(s) on startup."<<std::endl;
        }
    }

    void cleanupEmptyTmpFilesOnExit() const {
        if (my_rank != 0) return;

        const std::string& fname_snp = input_parameters.fname_snp.value;
        int n_removed = 0;
        DIR* dir = opendir(".");
        if (dir==NULL) return;

        struct dirent* ent = NULL;
        while ((ent = readdir(dir)) != NULL) {
            const std::string name = ent->d_name;
            if (name=="." || name=="..") continue;

            struct stat st;
            if (::stat(name.c_str(), &st)!=0) continue;
            if (!S_ISREG(st.st_mode)) continue;
            if (!hasSuffix(name, ".tmp") && !contains(name, ".tmp.n")) continue;

            const bool is_output_tmp = hasPrefix(name, fname_snp + ".");
            const bool is_object_tmp = hasPrefix(name, "object_");
            if (!(is_output_tmp || is_object_tmp)) continue;
            if (st.st_size != 0) continue;

            if (std::remove(name.c_str())==0) n_removed++;
        }
        closedir(dir);

        if (n_removed > 0) {
            std::cerr<<"Info: removed "<<n_removed<<" empty tmp file(s) on exit."<<std::endl;
        }
    }

    void registerTransactionalOutputs() {
        const int write_style = input_parameters.write_style.value;
        const std::string& fname_snp = input_parameters.fname_snp.value;

        if (write_style>0) {
            const std::string status_final = fname_snp + ".status";
            const std::string esc_final = fname_snp + ".esc";
            if (my_rank==0) {
                output_commit_manager.registerTmp("status", my_rank, makeTmpPath(status_final), status_final, OutputCommitManager::CommitMode::Append);
            }
            output_commit_manager.registerTmp("escaper", my_rank, makeTmpPath(fname_snp + ".esc." + std::to_string(my_rank)), esc_final, OutputCommitManager::CommitMode::Append);
        }

        if (write_style==1 && my_rank==0) {
            const std::string snaplst_final = fname_snp + ".snap.lst";
            output_commit_manager.registerTmp("snap_list", my_rank, makeTmpPath(snaplst_final), snaplst_final, OutputCommitManager::CommitMode::Append);
        }

        if (write_style==4 && my_rank==0) {
            // the packed index tmp accumulates index lines (including the
            // window-less initial t=0 output) and is committed with the
            // window: the index line is the commit record of a packed
            // snapshot (record bytes are appended at output time)
            const std::string pack_idx_final = fname_snp + ".pack.idx";
            output_commit_manager.registerTmp("pack_index", my_rank, makeTmpPath(pack_idx_final), pack_idx_final, OutputCommitManager::CommitMode::Append);
        }

#ifdef PROFILE
    if (write_style>0) {
            const std::string profile_final = fname_snp + ".prof.rank." + std::to_string(my_rank);
            output_commit_manager.registerTmp("profile", my_rank, makeTmpPath(profile_final), profile_final, OutputCommitManager::CommitMode::Append);
        }
#endif

#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
        if (hard_parameters.stellar_evolution_option.value>0) {
            const std::string my_rank_str = std::to_string(my_rank);
            const char* sse_tags[] = {"type_change", "sn_kick"};
            for (const auto* tag: sse_tags) {
                const std::string tmp_base = fname_snp + fsse_par_suffix + "." + tag + "." + my_rank_str;
                const std::string final_path = fname_snp + fsse_par_suffix + "." + tag;
                output_commit_manager.registerTmp(std::string("sse_") + tag, my_rank, makeTmpPath(tmp_base), final_path, OutputCommitManager::CommitMode::Append);
            }

            const char* bse_tags[] = {"type_change", "sn_kick", "gw_kick", "dynamic_merge", "binary_merge", "hyperbolic_tde", "binary_tde", "tide", "gw_tide_merge"};
            for (const auto* tag: bse_tags) {
                const std::string tmp_base = fname_snp + fbse_par_suffix + "." + tag + "." + my_rank_str;
                const std::string final_path = fname_snp + fbse_par_suffix + "." + tag;
                output_commit_manager.registerTmp(std::string("bse_") + tag, my_rank, makeTmpPath(tmp_base), final_path, OutputCommitManager::CommitMode::Append);
            }
        }
#else
        if (hard_parameters.interrupt_detection_option.value>0) {
            const std::string my_rank_str = std::to_string(my_rank);
            const std::string finterrupt_tmp_final = fname_snp + ".interrupt." + my_rank_str;
            const std::string finterrupt_final = fname_snp + ".interrupt";
            output_commit_manager.registerTmp("interrupt", my_rank, makeTmpPath(finterrupt_tmp_final), finterrupt_final, OutputCommitManager::CommitMode::Append);
        }
#endif
#endif

#ifdef ADJUST_GROUP_PRINT
    if (hard_parameters.adjust_group_write_option.value>0 && write_style>0) {
            const std::string my_rank_str = std::to_string(my_rank);
            const std::string group_tmp_prefix = fname_snp + ".group." + my_rank_str + ".tmp.n";

            DIR* dir = opendir(".");
            if (dir!=NULL) {
                struct dirent* ent = NULL;
                while ((ent = readdir(dir)) != NULL) {
                    const std::string path = ent->d_name;
                    if (path=="." || path=="..") continue;

                    struct stat st;
                    if (::stat(path.c_str(), &st)!=0) continue;
                    if (!S_ISREG(st.st_mode)) continue;
                    if (!hasPrefix(path, group_tmp_prefix)) continue;

                    std::string final_path = path;
                    const std::string token = ".tmp.n";
                    const auto pos = final_path.find(token);
                    if (pos==std::string::npos) continue;
                    final_path.replace(0, group_tmp_prefix.size(), fname_snp + ".group.n");

                    output_commit_manager.registerTmp("group", my_rank, path, final_path, OutputCommitManager::CommitMode::Append);
                }
                closedir(dir);
            }
        }
#endif

#ifdef HARD_DUMP
        const auto hard_dump_records = hard_dump.fetchPendingRenameRecords();
        for (const auto& record: hard_dump_records) {
            output_commit_manager.registerTmp("hard_dump", my_rank, record.tmp_path, record.final_path, OutputCommitManager::CommitMode::Rename);
        }
#endif

        if (hard_manager.record_id_range.getN()>0) {
            const std::string rank_suffix = "." + std::to_string(my_rank);
            const auto register_object_range = [&](const PS::S64 id_start, const PS::S64 id_end) {
                for (PS::S64 id = id_start; id < id_end; ++id) {
                    // dumpThread prefixes DATADUMPAPP names with fname_snp, so tmp/final must carry the same prefix
                    const std::string object_final = fname_snp + ".object_" + std::to_string(id);
                    const std::string object_tmp = object_final + rank_suffix + ".tmp";
                    output_commit_manager.registerTmp("object_id", my_rank, object_tmp, object_final, OutputCommitManager::CommitMode::Append);
                }
            };

            register_object_range(hard_manager.record_id_range.id_start_one, hard_manager.record_id_range.id_end_one);
            register_object_range(hard_manager.record_id_range.id_start_two, hard_manager.record_id_range.id_end_two);
        }
    }

    void reopenTransactionalOutputsAfterCommit() {
        const int write_style = input_parameters.write_style.value;
        const std::string& fname_snp = input_parameters.fname_snp.value;
        const std::ofstream::openmode status_mode = isOutputBinary() ? std::ofstream::binary : std::ofstream::openmode(0);
        const std::ofstream::openmode esc_mode = isOutputBinary() ? std::ofstream::binary : std::ofstream::openmode(0);

        if (write_style>0) {
            if (fstatus.is_open()) fstatus.close();
            if (fesc.is_open()) fesc.close();
            if (my_rank==0) {
                fstatus.open(makeTmpPath(fname_snp + ".status").c_str(), std::ofstream::out|status_mode);
                fstatus<<std::setprecision(WRITE_PRECISION);
            }
            fesc.open(makeTmpPath(fname_snp + ".esc." + std::to_string(my_rank)).c_str(), std::ofstream::out|esc_mode);
            fesc<<std::setprecision(WRITE_PRECISION);
        }

        if (write_style==1 && my_rank==0) {
            if (fsnaplst.is_open()) fsnaplst.close();
            fsnaplst.open(makeTmpPath(input_parameters.fname_snp.value + ".snap.lst").c_str(), std::ofstream::out);
        }

        if (write_style==4 && my_rank==0) {
            // truncate the index staging buffer for the next output window
            if (fpackidx.is_open()) fpackidx.close();
            fpackidx.open(makeTmpPath(input_parameters.fname_snp.value + ".pack.idx").c_str(), std::ofstream::out);
            fpackidx<<std::setprecision(WRITE_PRECISION);
        }

#ifdef PROFILE
        if (write_style>0) {
            const std::string fproname = fname_snp + ".prof.rank." + std::to_string(my_rank);
            if (fprofile.is_open()) fprofile.close();
            const std::string fproname_tmp = makeTmpPath(fproname);
            // no column-name header: output streams are uniformly headerless
            // (status/lagr/core/esc); the layout is recovered by the reader
            fprofile.open(fproname_tmp.c_str(), std::ofstream::out);
            fprofile<<std::setprecision(WRITE_PRECISION);
        }
#endif

#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
        if (hard_parameters.stellar_evolution_option.value>0) {
            const std::string my_rank_str = std::to_string(my_rank);
            auto& interaction = hard_manager.ar_manager.interaction;
            interaction.closeStellarEventStreams();

            interaction.fout_sse_type_change.open(makeTmpPath(fname_snp + fsse_par_suffix + ".type_change." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_sse_sn_kick.open(makeTmpPath(fname_snp + fsse_par_suffix + ".sn_kick." + my_rank_str).c_str(), std::ofstream::out);

            interaction.fout_bse_type_change.open(makeTmpPath(fname_snp + fbse_par_suffix + ".type_change." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_sn_kick.open(makeTmpPath(fname_snp + fbse_par_suffix + ".sn_kick." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_gw_kick.open(makeTmpPath(fname_snp + fbse_par_suffix + ".gw_kick." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_dynamic_merge.open(makeTmpPath(fname_snp + fbse_par_suffix + ".dynamic_merge." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_binary_merge.open(makeTmpPath(fname_snp + fbse_par_suffix + ".binary_merge." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_hyperbolic_tde.open(makeTmpPath(fname_snp + fbse_par_suffix + ".hyperbolic_tde." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_binary_tde.open(makeTmpPath(fname_snp + fbse_par_suffix + ".binary_tde." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_tide.open(makeTmpPath(fname_snp + fbse_par_suffix + ".tide." + my_rank_str).c_str(), std::ofstream::out);
            interaction.fout_bse_gw_tide_merge.open(makeTmpPath(fname_snp + fbse_par_suffix + ".gw_tide_merge." + my_rank_str).c_str(), std::ofstream::out);

            interaction.fout_sse_type_change<<std::setprecision(WRITE_PRECISION);
            interaction.fout_sse_sn_kick<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_type_change<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_sn_kick<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_gw_kick<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_dynamic_merge<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_binary_merge<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_hyperbolic_tde<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_binary_tde<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_tide<<std::setprecision(WRITE_PRECISION);
            interaction.fout_bse_gw_tide_merge<<std::setprecision(WRITE_PRECISION);
        }
#else
        if (hard_parameters.interrupt_detection_option.value>0) {
            const std::string my_rank_str = std::to_string(my_rank);
            const std::string finterrupt_final = fname_snp + ".interrupt." + my_rank_str;
            if (hard_manager.ar_manager.interaction.fout_interrupt.is_open()) hard_manager.ar_manager.interaction.fout_interrupt.close();
            hard_manager.ar_manager.interaction.fout_interrupt.open(makeTmpPath(finterrupt_final).c_str(), std::ofstream::out);
            hard_manager.ar_manager.interaction.fout_interrupt<<std::setprecision(WRITE_PRECISION);
        }
#endif
#endif

#ifdef ADJUST_GROUP_PRINT
    if (hard_parameters.adjust_group_write_option.value>0 && write_style>0) {
            const std::string my_rank_str = std::to_string(my_rank);
            const std::string fgroup_tmp_base = fname_snp + ".group." + my_rank_str + ".tmp";
            // Transactional tmp files are per-window staging buffers; always truncate.
            const bool append_flag = false;
            const bool binary_flag = (hard_parameters.adjust_group_write_option.value==2);
            hard_manager.h4_manager.group_info_output.close();
            hard_manager.h4_manager.group_info_output.setup(fgroup_tmp_base, append_flag, binary_flag, WRITE_PRECISION);
        }
#endif
    }

    void closeTransactionalOutputsBeforeCommit() {
        const int write_style = input_parameters.write_style.value;

        if (write_style>0) {
            if (fstatus.is_open()) fstatus.close();
            if (fesc.is_open()) fesc.close();
            if (fsnaplst.is_open()) fsnaplst.close();
        }
        if (write_style==4 && fpackidx.is_open()) fpackidx.close();

#ifdef PROFILE
        if (write_style>0 && fprofile.is_open()) fprofile.close();
#endif

#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
        if (hard_parameters.stellar_evolution_option.value>0) {
            hard_manager.ar_manager.interaction.closeStellarEventStreams();
        }
#else
        if (hard_parameters.interrupt_detection_option.value>0) {
            if (hard_manager.ar_manager.interaction.fout_interrupt.is_open()) hard_manager.ar_manager.interaction.fout_interrupt.close();
        }
#endif
#endif

#ifdef ADJUST_GROUP_PRINT
        if (hard_parameters.adjust_group_write_option.value>0 && write_style>0) {
            hard_manager.h4_manager.group_info_output.close();
        }
#endif
    }

    //! initialization
    PeTar(): 
        input_parameters(),
        hard_parameters(),
#ifdef BSE_BASE
        bse_parameters(),
#endif
#ifdef DISK_STAR_MERGER
        disk_star_merger_parameters(),
#endif
#if (defined BSE_BASE) || (defined DISK_STAR_MERGER)
        rand_parameters(),
#endif
#ifdef GALPY
        galpy_parameters(),
#endif
#ifdef AGAMA
        agama_parameters(),
#endif
#ifdef EXTERNAL_HARD
        external_hard_parameters(),
#endif
#ifdef PROFILE
        // profile
        dn_loop(0), profile(), n_count(), n_count_sum(), tree_soft_profile(), fprofile(), 
#endif
    stat(), fstatus(), fpackidx(), pack_volume_id(0), pack_volume_bytes(0), pack_state_recovered(false), pack_idx_last_nfile(-1), pack_idx_last_time(0.0), time_kick(0.0), output_commit_manager(),
        escaper(), fesc(),
        file_header(), system_soft(), id_adr_map(),
        n_loop(0), domain_decompose_weight(1.0), dinfo(), pos_domain(NULL), 
        dt_manager(),
        tree_nb(), tree_soft(), tree_mklist_flag(true),
#if (defined BSE_BASE) || (defined DISK_STAR_MERGER)
        rand_manager(),
#endif
#ifdef GALPY
        galpy_manager(),
#endif
#ifdef AGAMA
        agama_manager(),
#endif
        hard_manager(), system_hard_one_cluster(), system_hard_isolated(), 
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        system_hard_connected(), 
#endif
        n_interrupt_glb(0),
        mass_modify_list(), remove_list(), remove_id_record(),
        search_cluster(),
        read_parameters_flag(false), read_data_flag(false), initial_parameters_flag(false), initial_step_flag(false) {
        assert(initial_fdps_flag);
        my_rank = PS::Comm::getRank();
        n_proc = PS::Comm::getNumberOfProc();
     }

    //! tree for neighbor searching.
    void treeNeighborSearch() {
#ifdef PROFILE
        profile.tree_nb.start();
        tree_nb.clearNumberOfInteraction();
        tree_nb.clearTimeProfile();
#endif
        const auto mklist_mode = tree_mklist_flag ? PS::MAKE_LIST_FOR_REUSE : PS::REUSE_LIST;

#ifdef USE_SIMD
        tree_nb.calcForceAllAndWriteBack(SearchNeighborEpEpSimd(), system_soft, dinfo, true, mklist_mode);
#elif USE_FUGAKU
        tree_nb.calcForceAllAndWriteBack(SearchNeighborEpEpFugaku(), system_soft, dinfo, true, mklist_mode);
#elif USE_TSV110
        tree_nb.calcForceAllAndWriteBack(SearchNeighborEpEpTsv110(), system_soft, dinfo, true, mklist_mode);
#else
        tree_nb.calcForceAllAndWriteBack(SearchNeighborEpEpNoSimd(), system_soft, dinfo, true, mklist_mode);
#endif
        
#ifdef PROFILE
        tree_nb_profile += tree_nb.getTimeProfile();
        //profile.tree_nb.barrier();
        //PS::Comm::barrier();
        profile.tree_nb.end();
        profile.tree_nb.tbar = profile.tree_nb.time - tree_nb_profile.getTotalTime();
#endif
    }

    //! search clusters
    void searchCluster() {
#ifdef PROFILE
        profile.search_cluster.start();
#endif
        // >2.1 search clusters ----------------------------------------
        search_cluster.searchNeighborOMP<SystemSoft, TreeNB, EPJSoft>
            (system_soft, tree_nb, pos_domain, 1.0, input_parameters.r_search_peri_factor.value);

        search_cluster.searchClusterLocal();
        search_cluster.setIdClusterLocal();

        // >2.2 Send/receive connect cluster
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        search_cluster.connectNodes(pos_domain,tree_nb);
        search_cluster.setIdClusterGlobalIteration();
        search_cluster.sendAndRecvCluster(system_soft);
#endif

#ifdef PROFILE
        profile.search_cluster.barrier();
        PS::Comm::barrier();
        profile.search_cluster.end();
#endif    
    }

    //! and ground and create artificial particles
    /*! @param[in] _dt_tree: tree time step for calculating r_search and set stablility checker period limit
     */
    void createGroup(const PS::F64 _dt_tree) {
#ifdef PROFILE
        profile.create_group.start();
#endif

        // >2.3 Find sdar groups and create artificial particles
        // Set local ptcl_hard for isolated  clusters
        system_hard_isolated.setPtclForIsolatedMultiClusterOMP(system_soft, search_cluster.adr_sys_multi_cluster_isolated_, search_cluster.n_ptcl_in_multi_cluster_isolated_);

//#ifdef CLUSTER_DEBUG
//        for (PS::S32 i=0; i<n_loc; i++) system_soft[i].status = -1000000;
//#endif

        // Find groups and add artificial particles to global particle system
        system_hard_isolated.findGroupsAndCreateArtificialParticlesOMP<SystemSoft, FPSoft>(system_soft, _dt_tree);

//#ifdef CLUSTER_DEBUG
//        not correct check, isolated clusters are not reset above
//        for (PS::S32 i=0; i<n_loc; i++) {
//            if (system_soft[i].status ==-1000000) {
//                std::cerr<<"Find un initialized status i="<<i<<" status="<<system_soft[i].status<<std::endl;
//            }
//        }
//#endif
        // update n_loc_iso, n_glb_iso for isolated clusters
        //PS::S64 n_loc_iso = system_soft.getNumberOfParticleLocal();
        //PS::S64 n_glb_iso = system_soft.getNumberOfParticleGlobal();

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        // For connected clusters
        system_hard_connected.setPtclForConnectedCluster(system_soft, search_cluster.mediator_sorted_id_cluster_, search_cluster.ptcl_recv_);
        system_hard_connected.findGroupsAndCreateArtificialParticlesOMP<SystemSoft, FPSoft>(system_soft, _dt_tree);
        // send updated particle back to original (set zero mass particle to origin)
        search_cluster.writeAndSendBackPtcl(system_soft, system_hard_connected.getPtcl(), mass_modify_list);
        mass_modify_list.resizeNoInitialize(0);
        system_hard_connected.updateTimeWriteBack();
#endif

        // update total particle number including artificial particles
        stat.n_all_loc = system_soft.getNumberOfParticleLocal();
        stat.n_all_glb = system_soft.getNumberOfParticleGlobal();
            
        // >2.4 set adr/rank for artificial particles in GPS
#pragma omp parallel for
        for(PS::S32 i=stat.n_real_loc; i<stat.n_all_loc; i++){
            system_soft[i].rank_org = my_rank;
            system_soft[i].adr = i;
#ifdef HARD_DEBUG
            assert(system_soft[i].group_data.artificial.isArtificial());
#endif
        }
        // >3 Tree for force ----------------------------------------
#ifdef PROFILE
        profile.create_group.barrier();
        PS::Comm::barrier();
        profile.create_group.end();
#endif
    }

    //! calculate tree solf force
    void treeSoftForce() {
#ifdef PROFILE
        profile.tree_soft.start();

        tree_soft.clearNumberOfInteraction();
        tree_soft.clearTimeProfile();
#endif
        const auto mklist_mode = tree_mklist_flag ? PS::MAKE_LIST_FOR_REUSE : PS::REUSE_LIST;

#ifdef USE_GPU
        const PS::S32 n_walk_limit = 200;
        const PS::S32 tag_max = 1;
        PS::F64 eps2 = EPISoft::eps*EPISoft::eps;
        PS::F64 rout2 = EPISoft::r_out*EPISoft::r_out;
        PS::F64 G= ForceSoft::grav_const;
#ifdef PARTICLE_SIMULATOR_GPU_MULIT_WALK_INDEX
        tree_soft.calcForceAllAndWriteBackMultiWalkIndex(CalcForceWithLinearCutoffCUDAMultiWalk(my_rank, eps2, rout2, G),
                                                         RetrieveForceCUDA,
                                                         tag_max,
                                                         system_soft,
                                                         dinfo,
                                                         n_walk_limit,
                                                         true, //clear force
                                                         mklist_mode);
#else // no multi-walk index
        tree_soft.calcForceAllAndWriteBackMultiWalk(CalcForceWithLinearCutoffCUDA(my_rank, eps2, rout2, G),
                                                    RetrieveForceCUDA,
                                                    tag_max,
                                                    system_soft,
                                                    dinfo,
                                                    n_walk_limit,
                                                    true, //clear force,
                                                    mklist_mode);
#endif // multi-walk index

#elif USE_FUGAKU
        PS::F64 eps2 = EPISoft::eps*EPISoft::eps;
        PS::F64 rout2 = EPISoft::r_out*EPISoft::r_out;
        PS::F64 G= ForceSoft::grav_const;
        tree_soft.calcForceAllAndWriteBack(CalcForceEpEpWithLinearCutoffFugaku(eps2, rout2, G),
#ifdef USE_QUAD
                                           CalcForceEpSpQuadFugaku(eps2, G),
#else // no quad
                                           CalcForceEpSpMonoFugaku(eps2, G),
#endif // end quad
                                           system_soft,
                                           dinfo,
                                           true, // clear force
                                           mklist_mode);

#elif USE_TSV110
        PS::F64 eps2 = EPISoft::eps*EPISoft::eps;
        PS::F64 rout2 = EPISoft::r_out*EPISoft::r_out;
        PS::F64 G= ForceSoft::grav_const;
        tree_soft.calcForceAllAndWriteBack(CalcForceEpEpWithLinearCutoffTsv110(eps2, rout2, G),
#ifdef USE_QUAD
                                           CalcForceEpSpQuadTsv110(eps2, G),
#else // no quad
                                           CalcForceEpSpMonoTsv110(eps2, G),
#endif // end quad
                                           system_soft,
                                           dinfo,
                                           true, // clear force
                                           mklist_mode);

#elif USE_SIMD // end use_gpu
        tree_soft.calcForceAllAndWriteBack(CalcForceEpEpWithLinearCutoffSimd(),
#ifdef USE_QUAD
                                           CalcForceEpSpQuadSimd(),
#else // no quad
                                           CalcForceEpSpMonoSimd(),
#endif // end quad
                                           system_soft,
                                           dinfo,
                                           true, // clear force
                                           mklist_mode);
#else // end use_simd
        tree_soft.calcForceAllAndWriteBack(CalcForceEpEpWithLinearCutoffNoSimd(),
#ifdef USE_QUAD
                                           CalcForceEpSpQuadNoSimd(),
#else
                                           CalcForceEpSpMonoNoSimd(),
#endif
                                           system_soft,
                                           dinfo,
                                           true, // clear force
                                           mklist_mode);
#endif // end else

#ifdef PROFILE
        n_count.ep_ep_interact     += tree_soft.getNumberOfInteractionEPEPLocal();
        n_count_sum.ep_ep_interact += tree_soft.getNumberOfInteractionEPEPGlobal();
        n_count.ep_sp_interact     += tree_soft.getNumberOfInteractionEPSPLocal();
        n_count_sum.ep_sp_interact += tree_soft.getNumberOfInteractionEPSPGlobal(); 

        tree_soft_profile += tree_soft.getTimeProfile();
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        if (input_parameters.domain_weight_mode.value == 1)
            // use force calculation time as weight
#ifdef FDPS_V8
            domain_decompose_weight = tree_soft_profile.calc_force_all;
#else            
            domain_decompose_weight = tree_soft_profile.calc_force;
#endif
#endif

        //profile.tree_soft.barrier();
        //PS::Comm::barrier();
        profile.tree_soft.end();
        profile.tree_soft.tbar = profile.tree_soft.time - tree_soft_profile.getTotalTime();
#endif
    }

    //! correct force due to change over function by using particle tree neighbor search
    void treeForceCorrectChangeoverTreeNeighbor() {
        // all particles
        SystemHard::correctForceWithCutoffTreeNeighborOMP<SystemSoft, FPSoft, TreeForce, EPJSoft>(system_soft, tree_soft, system_soft.getNumberOfParticleLocal(), hard_manager.ap_manager);        
    }

    //! correct force due to change over function
    void treeForceCorrectChangeover() {
#ifdef PROFILE
        profile.force_correct.start();
#endif

#ifdef CORRECT_FORCE_DEBUG
        // backup particle data
        PS::S64 n_loc_all = system_soft.getNumberOfParticleLocal();

        FPSoft psys_bk[n_loc_all];
#pragma omp parallel for
        for (int i=0; i<n_loc_all; i++) 
            psys_bk[i] = system_soft[i];
#endif

        // single 
        system_hard_one_cluster.correctPotWithCutoffOMP(system_soft, search_cluster.getAdrSysOneCluster());

        // Isolated clusters
        system_hard_isolated.correctForceWithCutoffClusterOMP(system_soft);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        // Connected clusters
        system_hard_connected.correctForceWithCutoffTreeNeighborAndClusterOMP<SystemSoft, FPSoft, TreeForce, EPJSoft>(system_soft, tree_soft, search_cluster.getAdrSysConnectClusterSend());
#endif

#ifdef CORRECT_FORCE_DEBUG
        // switch backup and sys particle data
#pragma omp parallel for
        for (int i=0; i<n_loc_all; i++) {
            FPSoft ptmp = psys_bk[i];
            psys_bk[i] = system_soft[i];
            system_soft[i] = ptmp;
        }

        // all particles
        SystemHard::correctForceWithCutoffTreeNeighborOMP<SystemSoft, FPSoft, TreeForce, EPJSoft>(system_soft, tree_soft, n_loc, hard_manager.ap_manager);

        // single 
        //system_hard_one_cluster.correctPotWithCutoffOMP(system_soft, search_cluster.getAdrSysOneCluster());
        // Isolated clusters
        //system_hard_isolated.correctForceWithCutoffTreeNeighborOMP<SystemSoft, FPSoft, TreeForce, EPJSoft>(system_soft, tree_soft, n_loc);
//#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
//        // Connected clusters
//        system_hard_connected.correctForceWithCutoffTreeNeighborOMP<SystemSoft, FPSoft, TreeForce, EPJSoft>(system_soft, tree_soft, n_loc_all);
//#endif

        for (int i=0; i<n_loc_all; i++) {
            PS::F64vec dacci=psys_bk[i].acc- system_soft[i].acc;
            PS::F64 dpoti = psys_bk[i].pot_tot- system_soft[i].pot_tot;
            if(dacci*dacci/(system_soft[i].acc*system_soft[i].acc)>1e-8) {
                std::cerr<<"Corrected Acc diff >1e-8: i "<<i<<" acc(tree): "<<system_soft[i].acc<<" acc(cluster): "<<psys_bk[i].acc<<std::endl;
                abort();
            }
            // Notice, the cluster members can include particles are not in the tree neighbor searching. If the extra neighbors in clusters are group members. The correct from clusters will be more accurate than tree neighbor correction. Since the potential is calculated from the real members instead of artificial particles. This can result in different potential
            if(abs(dpoti/system_soft[i].pot_tot)>1e-6) {
                std::cerr<<"Corrected pot diff >1e-6: i "<<i<<" pot(tree): "<<system_soft[i].pot_tot<<" pot(cluster): "<<psys_bk[i].pot_tot<<std::endl;
                abort();
            }
        }
        
#endif
#ifdef PROFILE
        profile.force_correct.barrier();
        PS::Comm::barrier();
        profile.force_correct.end();
#endif
    }

    //! calculate external force
    void externalForce() {
#ifdef PROFILE
        profile.other.start();
#endif

#ifdef GALPY
        // external force and potential
        // update the types and arguments 
        galpy_manager.updatePotential(stat.time, true);

        galpy_manager.resetPotAcc();
#endif

#if (defined GALPY || defined AGAMA)
        PS::S64 n_loc_all = system_soft.getNumberOfParticleLocal();
#pragma omp parallel for
        for (int i=0; i<n_loc_all; i++) {
            auto& pi = system_soft[i];
            PS::F64vec acc;
            PS::F64 pot;
#ifdef RECORD_CM_IN_HEADER
            PS::F64vec pos_origin = pi.pos + stat.pcm.pos;
            auto& pos_cluster = pi.pos;
#else
            auto& pos_origin = pi.pos;
            PS::F64vec pos_cluster = pi.pos - stat.pcm.pos;
#endif
#ifdef GALPY
            galpy_manager.calcAccPot(&acc.x, pot, stat.time, hard_parameters.gravitational_constant.value*pi.mass, &pos_origin[0], &pos_cluster[0]);
#elif AGAMA
            agama_manager.calcAccPot(&acc.x, pot, stat.time, hard_parameters.gravitational_constant.value*pi.mass, &pos_origin[0], &pos_cluster[0]);
#endif
            assert(!std::isinf(acc[0]));
            assert(!std::isnan(acc[0]));
            assert(!std::isinf(pot));
            assert(!std::isnan(pot));
            pi.acc[0] += acc[0]; 
            pi.acc[1] += acc[1]; 
            pi.acc[2] += acc[2]; 
            pi.pot_tot += pot;
            pi.pot_soft += pot;
#ifdef EXTERNAL_POT_IN_PTCL
            pi.pot_ext = pot;
#endif
        }
#endif //GALPY||AGAMA

#ifdef GALPY
        // the anti-acceleration of moving potentials is accumulated from the local particles only; sum it over ranks
        // before adding the acceleration from the other potentials, which is already identical on all ranks
        galpy_manager.sumPotAccMPI();
        galpy_manager.calcMovePotAccFromPot(stat.time, &stat.pcm.pos[0]);
#endif

#ifdef EXTERNAL_HARD
#ifndef GALPY
        // update time and gas density
        hard_manager.h4_manager.interaction.ext_force.updateTime(stat.time);
#endif
        hard_manager.updateCenter(&system_soft[0], stat.n_real_loc);
#endif
        
#ifdef PROFILE
        profile.other.barrier();
        PS::Comm::barrier();
        profile.other.end();
#endif
    }

#ifdef KDKDK_4TH
    //! calculate external force gradient
    void externalForceGradient() {
#ifdef PROFILE
        profile.other.start();
#endif

#if (defined GALPY || defined AGAMA)
        PS::S64 n_loc_all = system_soft.getNumberOfParticleLocal();

#pragma omp parallel for
        for (int i=0; i<n_loc_all; i++) {
            auto& pi = system_soft[i];
            PS::F64 pot;
#ifdef RECORD_CM_IN_HEADER
            PS::F64vec pos_origin = pi.pos + stat.pcm.pos;
            auto& pos_cluster = pi.pos;
#else
            auto& pos_origin = pi.pos;
            PS::F64vec pos_cluster = pi.pos - stat.pcm.pos;
#endif

            PS::F64 dr = 1e-4;
            PS::F64vec pos_origin_box[6], pos_cluster_box[6], acc_box[6];
            PS::F64 acc2_box[6];
            for (int k=0; k<6; k++) {
                pos_origin_box[k] = pos_origin;
                pos_cluster_box[k] = pos_cluster;
                acc_box[k] = 0.0;
            }
            pos_origin_box[0][0] += dr;
            pos_origin_box[1][0] -= dr;
            pos_origin_box[2][1] += dr;
            pos_origin_box[3][1] -= dr;
            pos_origin_box[4][2] += dr;
            pos_origin_box[5][2] -= dr;
            pos_cluster_box[0][0] += dr;
            pos_cluster_box[1][0] -= dr;
            pos_cluster_box[2][1] += dr;
            pos_cluster_box[3][1] -= dr;
            pos_cluster_box[4][2] += dr;
            pos_cluster_box[5][2] -= dr;

            for (int k=0; k<6; k++) {
#ifdef GALPY            
                // zero mass: the offset probe positions must not add a reaction force to moving potential sets
                galpy_manager.calcAccPot(&(acc_box[k].x), pot, stat.time, 0, &pos_origin_box[k][0], &pos_cluster_box[k][0]);
#elif AGAMA
                agama_manager.calcAccPot(&(acc_box[k].x), pot, stat.time, input_parameters.gravitational_constant.value*pi.mass, &pos_origin_box[k][0], &pos_cluster_box[k][0]);
#endif
                acc2_box[k] = acc_box[k]*acc_box[k];
            }
                
            pi.acorr[0] += (acc2_box[0]-acc2_box[1])/(2*dr);
            pi.acorr[1] += (acc2_box[2]-acc2_box[3])/(2*dr);
            pi.acorr[2] += (acc2_box[4]-acc2_box[5])/(2*dr);
        }
#endif //GALPY

#ifdef PROFILE
        profile.other.barrier();
        PS::Comm::barrier();
        profile.other.end();
#endif
    }
#endif // KDKDK_4TH 

    // correct c.m. vel due to external potential to avoid large rsearch 
    void correctPtclVelCM(const PS::F64& _dt) {
        PS::F64vec dv=PS::F64vec(0.0);
 
#if (defined GALPY || defined AGAMA)
        PS::F64vec acc;
        PS::F64 pot;
        // evaluate center of mass acceleration
        PS::F64vec pos_zero=PS::F64vec(0.0);
        // set zero mass to avoid duplicate anti force to potential set
#ifdef GALPY
        galpy_manager.calcAccPot(&acc[0], pot, stat.time, 0, &stat.pcm.pos[0], &pos_zero[0]);
#elif AGAMA
        agama_manager.calcAccPot(&acc[0], pot, stat.time, 0, &stat.pcm.pos[0], &pos_zero[0]);
#endif
        dv = acc*_dt;
#endif        

        stat.pcm.vel += dv;
        for (int i=0; i<stat.n_all_loc; i++) system_soft[i].vel -= dv;

        //auto& adr = search_cluster.getAdrSysOneCluster();
        //for (int i=0; i<adr.size(); i++) system_soft[adr[i]].vel -= dv;

        auto& ptcl_iso=system_hard_isolated.getPtcl();
        for (int i=0; i<ptcl_iso.size(); i++) ptcl_iso[i].vel -= dv;

        //const PS::S64 n_tot= system_soft.getNumberOfParticleLocal();
        //const PS::S32 n_artifical_per_group = hard_manager.ap_manager.getArtificialParticleN();
        //for(PS::S32 i=stat.n_real_loc; i<n_tot; i+= n_artifical_per_group) {
        //    auto* pcm = hard_manager.ap_manager.getCMParticles(&(system_soft[i]));
        //    pcm->vel -= dv;
        //}        

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        auto& ptcl_con=system_hard_connected.getPtcl();
        for (int i=0; i<ptcl_con.size(); i++) ptcl_con[i].vel -= dv;
#endif

      //Ptcl::vel_cm += dv;
//#ifdef PETAR_DEBUG
//        if (my_rank==0) std::cerr<<"Ptcl::vel_cm: "<<Ptcl::vel_cm<<std::endl;
//#endif
    }

#ifdef KDKDK_4TH
    //! calculate gradient correction for KDKDK_4TH method
    void treeSoftGradient() {
#ifdef PROFILE
        profile.tree_soft.start();
        tree_nb.clearNumberOfInteraction();
        tree_nb.clearTimeProfile();
#endif
        // correction calculation
        //tree_soft.setParticaleLocalTree(system_soft, false);

        // Since artificial particles are not included in tree_nb neighbor search, should remake tree if necessary
        const auto mklist_mode = tree_mklist_flag ? PS::MAKE_LIST_FOR_REUSE : PS::REUSE_LIST;

#ifdef USE_SIMD
        tree_nb.calcForceAllAndWriteBack(CalcCorrectEpEpWithLinearCutoffSimd(), system_soft, dinfo, true, mklist_mode);
#else
        tree_nb.calcForceAllAndWriteBack(CalcCorrectEpEpWithLinearCutoffNoSimd(), system_soft, dinfo, true, mklist_mode);
#endif

#ifdef PROFILE
        tree_soft_profile += tree_nb.getTimeProfile();
        profile.tree_soft.barrier();
        PS::Comm::barrier();
        profile.tree_soft.end();
        profile.force_correct.start();
#endif 

        // Isolated clusters
        system_hard_isolated.correctForceWithCutoffClusterOMP(system_soft, true);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        // Connected clusters
        system_hard_connected.correctForceWithCutoffTreeNeighborAndClusterOMP<SystemSoft, FPSoft, TreeNB, EPJSoft>(system_soft, tree_nb, search_cluster.getAdrSysConnectClusterSend(), true);
#endif

#ifdef PROFILE
        profile.force_correct.barrier();
        PS::Comm::barrier();
        profile.force_correct.end();
#endif
    }
#endif

    //!leap frog kick for single----------------------------------------------
    /* modify the velocity of particle in global system
       reset particle type to single
       @param[in,out] _sys: particle system
       @param[in]: _dt: tree step
       @param[in]; _adr: address for single particles
    */
    void kickOne(SystemSoft & _sys, 
                 const PS::F64 _dt, 
                 const PS::ReallocatableArray<PS::S32>& _adr) {
        const PS::S64 n= _adr.size();
#pragma omp parallel for
        for(PS::S32 i=0; i<n; i++){
            const PS::S32 k=_adr[i];
#ifdef KDKDK_4TH
            _sys[k].vel  += _dt*(_sys[k].acc + 9.0/192.0*_dt*_dt*_sys[k].acorr); 
#else
            _sys[k].vel  += _sys[k].acc * _dt;
#endif
            // do not reset the type of a vanished (pending-removal) particle:
            // removeParticles() removes it by (mass==0 && isUnused); erasing
            // the 'unused' marker here would leave a mass-0 ghost
            if (!_sys[k].group_data.artificial.isUnused())
                _sys[k].group_data.artificial.setParticleTypeToSingle();
        }
    }

    //!leap frog kick for clusters
    /*! modify the velocity of particle in local, if particle is from remote note and is not group member, do nothing, need MPI receive to update data
       Recover the mass of members for energy calculation
       @param[in,out] _sys: particle system
       @param[in,out] _ptcl: local particle array in system hard
       @param[in]: _dt: tree step
    */
    template<class Tptcl>
    void kickClusterAndRecoverGroupMemberMass(SystemSoft& _sys,
                                              PS::ReallocatableArray<Tptcl>& _ptcl,
                                              const PS::F64 _dt) {
        assert(Ptcl::group_data_mode == GroupDataMode::artificial);
        const PS::S64 n= _ptcl.size();
#pragma omp parallel for
        for(PS::S32 i=0; i<n; i++) {
            auto& pi_artificial = _ptcl[i].group_data.artificial;
            // if is group member, recover mass and kick due to c.m. force
            if (pi_artificial.isMember()) {
                const PS::S64 cm_adr = _ptcl[i].getParticleCMAddress(); 
                if (cm_adr>0) {
#ifdef HARD_DEBUG
                    assert(pi_artificial.getMassBackup()>0); 
                    assert(cm_adr<stat.n_all_loc);
#endif
                    _ptcl[i].mass = pi_artificial.getMassBackup();
#ifdef KDKDK_4TH
                    _ptcl[i].vel  += _dt*(_sys[cm_adr].acc + 9.0/192.0*_dt*_dt*_sys[cm_adr].acorr); 
#else
#ifdef NAN_CHECK_DEBUG
                    assert(!std::isnan(_sys[cm_adr].acc[0]));
                    assert(!std::isnan(_sys[cm_adr].acc[1]));
                    assert(!std::isnan(_sys[cm_adr].acc[2]));
#endif
                    _ptcl[i].vel += _sys[cm_adr].acc * _dt;
#endif
                    continue;
                }
            }
            // non-member particle
            const PS::S64 i_adr =_ptcl[i].adr_org;
            if(i_adr>=0) {
                // not remote particles
#ifdef HARD_DEBUG
                assert(pi_artificial.getStatus()==_sys[i_adr].group_data.artificial.getStatus());
#endif

#ifdef KDKDK_4TH
                _ptcl[i].vel  += _dt*(_sys[i_adr].acc + 9.0/192.0*_dt*_dt*_sys[i_adr].acorr); 
#else
                _ptcl[i].vel += _sys[i_adr].acc * _dt;
#endif
            }
        }
    }

    //!leap frog kick for sending list
    /*! Kick single particles in sending list 
       @param[in,out] _sys: particle system
       @param[in,out] _ptcl: local particle array in system hard
       @param[in]: _dt: tree step
    */
    void kickSend(SystemSoft& _sys,
                  const PS::ReallocatableArray<PS::S32>& _adr_ptcl_send,
                  const PS::F64 _dt) {
        assert(Ptcl::group_data_mode == GroupDataMode::artificial);
        const PS::S64 n= _adr_ptcl_send.size();
#pragma omp parallel for
        for(PS::S32 i=0; i<n; i++) {
            const PS::S64 adr = _adr_ptcl_send[i];
            // if it is group member with artificial particles, should not do kick since the required c.m. forces is on remote nodes;
            // if it is group member without artificial particles, also kick
            if(_sys[adr].group_data.artificial.isSingle() || (_sys[adr].group_data.artificial.isMember() && _sys[adr].getParticleCMAddress()<0)) {
                _sys[adr].vel += _sys[adr].acc * _dt;
#ifdef KDKDK_4TH
                _sys[adr].vel += 9.0/192.0*_dt*_dt* _sys[adr].acorr;
#endif
            }

#ifdef HARD_DEBUG
            // a mass-0 non-member particle is pending removal (vanishing stellar
            // remnant): the mass/mass_backup checks below do not apply between the
            // vanish writeback and removeParticles() (same rationale as the writeback
            // assert fix in hard.hpp)
            if (!(_sys[adr].mass==0.0 && !_sys[adr].group_data.artificial.isMember())) {
                if(_sys[adr].group_data.artificial.isSingle()) assert(_sys[adr].mass>0);
                else assert(_sys[adr].group_data.artificial.getMassBackup()>0);
            }
#endif
        }
    }

    //! kick for artifical c.m. particles
    /*! Kick c.m. velocity (both isolated and connected clusters)
      @param[in,out] _sys: particle system
      @param[in] _adr_artificial_start: c.m. particle starting address
      @param[in] _ap_manager: artificial particle manager
      @param[in] _dt: tree step
    */
    void kickCM(SystemSoft& _sys,
                const PS::S32 _adr_artificial_start,
                ArtificialParticleManager& _ap_manager,
                const PS::F64 _dt) {
        const PS::S64 n_tot= _sys.getNumberOfParticleLocal();
        const PS::S32 n_artifical_per_group = _ap_manager.getArtificialParticleN();
#pragma omp parallel for
        for(PS::S32 i=_adr_artificial_start; i<n_tot; i+= n_artifical_per_group) {
            auto* pcm = _ap_manager.getCMParticles(&(_sys[i]));
            pcm->vel += pcm->acc * _dt;
#ifdef KDKDK_4TH
            pcm->vel += 9.0/192.0*_dt*_dt* pcm->acorr;
#endif
#ifdef HARD_DEBUG
            assert(pcm->group_data.artificial.isCM());
#endif
        }
    }

    //! drift for single particles
    void driftSingle(SystemSoft & system,
                     const PS::F64 dt){
        const PS::S32 n = system.getNumberOfParticleLocal();
#pragma omp parallel for
        for(PS::S32 i=0; i<n; i++){
            if(system[i].n_ngb <= 0){
                system[i].pos  += system[i].vel * dt;
//#ifdef STELLAR_EVOLUTION
                // shift time interrupt in order to get consistent time for stellar evolution in the next drift
                //system[i].time_record    -= dt;
                //system[i].time_interrupt -= dt;
//#endif
            }
        }
    }

    //! kick
    void kick(const PS::F64 _dt_kick) {
#ifdef PROFILE
        profile.kick.start();
#endif

        /// Member mass are recovered
        // single and reset particle type to single (due to binary disruption)
        kickOne(system_soft, _dt_kick, search_cluster.getAdrSysOneCluster());
        // isolated
        kickClusterAndRecoverGroupMemberMass(system_soft, system_hard_isolated.getPtcl(), _dt_kick);
        // c.m. artificial
        kickCM(system_soft, stat.n_real_loc, hard_manager.ap_manager, _dt_kick);
        
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        // connected
        kickClusterAndRecoverGroupMemberMass(system_soft, system_hard_connected.getPtcl(), _dt_kick);
        // sending list for connected clusters
        kickSend(system_soft, search_cluster.getAdrSysConnectClusterSend(), _dt_kick);
        // send kicked particle from sending list, and receive remote single particle
        search_cluster.SendSinglePtcl(system_soft, system_hard_connected.getPtcl());
#endif

#ifdef GALPY
        galpy_manager.kickMovePot(_dt_kick);
#endif

#ifdef RECORD_CM_IN_HEADER
        // correct Ptcl:vel_cm
        correctPtclVelCM(_dt_kick);
#endif


        time_kick += _dt_kick;

#ifdef HARD_DEBUG
        PS::S32 kick_regist[stat.n_real_loc];
        for(int i=0; i<stat.n_real_loc; i++) kick_regist[i] = 0;
        for(int i=0; i<search_cluster.getAdrSysOneCluster().size(); i++) {
            kick_regist[search_cluster.getAdrSysOneCluster()[i]]++;
        }
        for(int i=0; i<system_hard_isolated.getPtcl().size(); i++) {
            PS::S64 adr= system_hard_isolated.getPtcl()[i].adr_org;
            assert(adr>=0);
            kick_regist[adr]++;
        }
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        for(int i=0; i<system_hard_connected.getPtcl().size(); i++) {
            PS::S64 adr= system_hard_connected.getPtcl()[i].adr_org;
            if(adr>=0) kick_regist[adr]++;
        }
        for(int i=0; i<search_cluster.getAdrSysConnectClusterSend().size(); i++) {
            PS::S64 adr= search_cluster.getAdrSysConnectClusterSend()[i];
            kick_regist[adr]++;
        }
#endif
        for(int i=0; i<stat.n_real_loc; i++) {
            assert(kick_regist[i]==1);
        }
#endif

#ifdef PROFILE
        profile.kick.barrier();
        PS::Comm::barrier();
        profile.kick.end();
#endif
    }

    //! hard drift
    /*! 
     */
    void drift(const PS::F64 _dt_drift) {
        ////// set time
        //system_hard_one_cluster.setTimeOrigin(stat.time);
        //system_hard_isolated.setTimeOrigin(stat.time);
        //system_hard_connected.setTimeOrigin(stat.time);
        ////// set time
#ifdef STELLAR_EVOLUTION
        hard_manager.ar_manager.interaction.time_interrupt_max = stat.time + _dt_drift;
#endif            

#ifdef PROFILE
        profile.hard_single.start();
#endif
        ////// integrater one cluster
        system_hard_one_cluster.initializeForOneCluster(search_cluster.getAdrSysOneCluster().size());
        system_hard_one_cluster.setPtclForOneClusterOMP(system_soft, search_cluster.getAdrSysOneCluster());
        system_hard_one_cluster.driveForOneClusterOMP(_dt_drift);
        //system_hard_one_cluster.writeBackPtclForOneClusterOMP(system_soft, search_cluster.getAdrSysOneCluster());
        system_hard_one_cluster.writeBackPtclForOneClusterOMP(system_soft, mass_modify_list);
        ////// integrater one cluster

#ifdef PROFILE
        profile.hard_single.barrier();
        PS::Comm::barrier();
        profile.hard_single.end();
#endif
        ////////////////

        /////////////
#ifdef PROFILE
        profile.hard_isolated.start();
#endif
#ifdef HARD_CHECK_ENERGY
        // reset slowdown energy correction
        system_hard_isolated.energy.resetEnergyCorrection();
#endif
        // integrate multi cluster A
        system_hard_isolated.driveForMultiClusterOMP(_dt_drift, &(system_soft[0]));
        //system_hard_isolated.writeBackPtclForMultiCluster(system_soft, search_cluster.adr_sys_multi_cluster_isolated_,remove_list);
        system_hard_isolated.writeBackPtclForMultiCluster(system_soft, mass_modify_list);
        // integrate multi cluster A

#ifdef PROFILE
        profile.hard_isolated.barrier();
        profile.hard_isolated.end();
#endif
        /////////////

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        /////////////
#ifdef PROFILE
        profile.hard_connected.start();
#endif
        // reset slowdown energy correction
        system_hard_connected.energy.resetEnergyCorrection();
        // integrate multi cluster B
        system_hard_connected.driveForMultiClusterOMP(_dt_drift, &(system_soft[0]));
        
        search_cluster.writeAndSendBackPtcl(system_soft, system_hard_connected.getPtcl(), mass_modify_list);
        system_hard_connected.updateTimeWriteBack();

        // integrate multi cluster B
#ifdef PROFILE
        profile.hard_connected.barrier();
        PS::Comm::barrier();
        profile.hard_connected.end();
#endif
#endif
        // drift cm
        stat.pcm.pos += stat.pcm.vel*_dt_drift;

#ifdef GALPY
        galpy_manager.driftMovePot(_dt_drift);
#endif
    }

    //! check whether need to rebuild tree and neighbor list
    /*! 1. check whether group is modified (new group formed or group ended)
        if yes, set tree_mklist_flag to true; 
        2. also check the regular interval to rebuild tree and neighbor list
        3. reset the new/end group counter to zero in system_hard_isolated and system_hard_connected
    */    
    void checkTreeMakeListPossible() {
        // check whether group is modified
        PS::S64 n_groups_new=0, n_groups_end=0, n_groups_arti_change=0, n_groups_merge=0;
        n_groups_new += system_hard_isolated.sdar_n_groups_new;
        n_groups_end += system_hard_isolated.sdar_n_groups_end;
        n_groups_arti_change += system_hard_isolated.sdar_n_groups_arti_change;
        n_groups_merge += system_hard_isolated.sdar_n_groups_merge;
        system_hard_isolated.sdar_n_groups_new =0;
        system_hard_isolated.sdar_n_groups_end =0;
        system_hard_isolated.sdar_n_groups_arti_change =0;
        system_hard_isolated.sdar_n_groups_merge =0;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        n_groups_new += system_hard_connected.sdar_n_groups_new;
        n_groups_end += system_hard_connected.sdar_n_groups_end;
        n_groups_arti_change += system_hard_connected.sdar_n_groups_arti_change;
        n_groups_merge += system_hard_connected.sdar_n_groups_merge;
        system_hard_connected.sdar_n_groups_new =0;
        system_hard_connected.sdar_n_groups_end =0;
        system_hard_connected.sdar_n_groups_arti_change =0;
        system_hard_connected.sdar_n_groups_merge =0;
#endif
        n_count.sdar_n_groups_new += n_groups_new;
        n_count.sdar_n_groups_end += n_groups_end;
        n_count.sdar_n_groups_arti_change += n_groups_arti_change;
        n_count.sdar_n_groups_merge += n_groups_merge;

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        n_groups_new = PS::Comm::getSum(n_groups_new);
        n_groups_end = PS::Comm::getSum(n_groups_end);
        n_groups_arti_change = PS::Comm::getSum(n_groups_arti_change);
        n_groups_merge = PS::Comm::getSum(n_groups_merge);
#endif
        n_count_sum.sdar_n_groups_new += n_groups_new;
        n_count_sum.sdar_n_groups_end += n_groups_end;
        n_count_sum.sdar_n_groups_arti_change += n_groups_arti_change;
        n_count_sum.sdar_n_groups_merge += n_groups_merge;

        tree_mklist_flag = (n_loop % input_parameters.tree_nstep_mklist.value == 0);

        // if new/end group exist, or merger exists, need to rebuild tree and neighbor list
        if (n_groups_arti_change >0 || n_groups_merge >0) tree_mklist_flag = true;

        // also check if particle need to be removed, if so need to rebuild tree and neighbor list
        //if (remove_list.size()>0) tree_mklist_flag = true;

#ifdef PETAR_DEBUG_PRINT
        if (my_rank==0) {
            std::cerr<<"[Debug] n_loop: "<<n_loop
                     <<" tree_mklist_flag="<<tree_mklist_flag
                     <<" n_group_new = "<<n_groups_new
                     <<" n_group_end = "<<n_groups_end
                     <<" n_group_arti_change = "<<n_groups_arti_change
                     <<" n_group_merge = "<<n_groups_merge
                     //<<" remove_list.size() = "<<remove_list.size()
                     <<std::endl;
        }
#endif
    }    


    //! Calculate the maximum time step limit for next block step
    /*! Get the maximum time step allown for next block step
      Basic algorithm: the integer of time/dt_min is the binary tree for block step, counting from the minimum digital, the last zero indicate the maximum block step level allown for next step
      @param[in] _time: current time
      @param[in] _dt_max: maximum time step allown
      @param[in] _dt_min: minimum time step allown
    */
    inline PS::F64 calcDtLimit(const PS::F64 _time,
                               const PS::F64 _dt_max,
                               const PS::F64 _dt_min){
        // for first step, the maximum time step is OK
        if(_time==0.0) return _dt_max;
        else {
            // the binary tree for current time position in block step 
            PS::U64 bitmap = _time/_dt_min;
//#ifdef __GNUC__ 
//        PS::S64 dts = __builtin_ctz(bitmap) ;
//        PS::U64 c = (1<<dts);
////        std::cerr<<"time = "<<_time<<"  dt_min = "<<_dt_min<<"  bitmap = "<<bitmap<<"  dts = "<<dts<<std::endl;
//#else

            // block step multiply factor 
            PS::U64 c=1;
            // find the last zero in the binary tree to obtain the current block step level
            while((bitmap&1)==0) {
                bitmap = (bitmap>>1);
                c = (c<<1);
            }
//#endif
            // return the maximum step allown
            return std::min(c*_dt_min,_dt_max);
        }
    }
    
    //! check time consistence
    bool checkTimeConsistence() {
        PS::F64 dt_tree = dt_manager.getStep();    
        if (abs(time_kick-stat.time)/dt_tree>1e-2) {
            std::cerr<<"Error: kick time ("<<time_kick<<") and system time ("<<stat.time<<") are inconsistent!"<<std::endl;
            abort();
        }
        time_kick = stat.time; // escape the problem of round-off error
        if (stat.n_real_glb>1) {
            assert(stat.time == system_hard_one_cluster.getTimeOrigin());
            assert(stat.time == system_hard_isolated.getTimeOrigin());
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            assert(stat.time == system_hard_connected.getTimeOrigin());
#endif
        }
        return true;
    }
    
    //! write back hard particles to global system
    void writeBackHardParticles() {
#ifdef PROFILE
        profile.output.start();
#endif
        system_hard_isolated.writeBackPtclForMultiCluster(system_soft, mass_modify_list);
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        // update gloabl particle system and send receive remote particles
        search_cluster.writeAndSendBackPtcl(system_soft, system_hard_connected.getPtcl(), mass_modify_list);
        system_hard_connected.updateTimeWriteBack();
#endif        
        mass_modify_list.resizeNoInitialize(0);

#ifdef PROFILE
        profile.output.barrier();
        PS::Comm::barrier();
        profile.output.end();
#endif
    }

    // update group_data.cm to pcm data for search cluster after restart
    void calcRsearchAndGetMassBackupAndsetGroupDataToCM() {
        PS::F64 dt_tree = dt_manager.getStep();
#ifdef PROFILE
        profile.search_cluster.start();
#endif
#ifdef CLUSTER_VELOCITY
        // update status and mass_bk to pcm data for search cluster after restart
        system_hard_one_cluster.resetParticleGroupData(system_soft);
        system_hard_isolated.calcRsearchAndGetMassBackupAndsetGroupDataToCM(system_soft, dt_tree);
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        system_hard_connected.calcRsearchAndGetMassBackupAndsetGroupDataToCM(system_soft, dt_tree);
        search_cluster.writeAndSendBackPtcl(system_soft, system_hard_connected.getPtcl(), mass_modify_list);
        system_hard_connected.updateTimeWriteBack();
        // this writeback is a pure data round-trip (dm==0), so clearing without
        // the correctSoftPotMassChange() energy correction is safe; a future
        // caller that records real dm here must consume the list instead
        mass_modify_list.resizeNoInitialize(0);
#endif
#endif    
#ifdef PROFILE
        profile.search_cluster.barrier();
        PS::Comm::barrier();
        profile.search_cluster.end();
#endif
    }
    
    //! correct force due to the change over update
    void correctForceChangeOverUpdate() {
#ifdef PROFILE
        profile.force_correct.start();
#endif
        // correct changeover for first step
        // Isolated clusters
        system_hard_isolated.correctForceForChangeOverUpdateOMP<SystemSoft, TreeForce, EPJSoft>(system_soft, tree_soft);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        // Connected clusters
        auto& adr_send = search_cluster.getAdrSysConnectClusterSend();
        system_hard_connected.correctForceForChangeOverUpdateOMP<SystemSoft, TreeForce, EPJSoft>(system_soft, tree_soft, adr_send.getPointer(), adr_send.size());
#endif

#ifdef PROFILE
        profile.force_correct.barrier();
        PS::Comm::barrier();
        profile.force_correct.end();
#endif

    }

    //! domain decomposition
    /*!
      @param[in] _enforce: do domain decompose without check n_loop (false)
     */
    void domainDecompose(const bool _enforce=false) {
#ifdef PROFILE
        // > 6. Domain decomposition
        profile.mpi_comm.start();
#endif

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        // Domain decomposition, parrticle exchange and force calculation
        if(n_loop % input_parameters.domain_nstep.value == 0 || _enforce) {
            dinfo.decomposeDomainAll(system_soft,domain_decompose_weight);
            //std::cout<<"rank: "<<my_rank<<" weight: "<<domain_decompose_weight<<std::endl;
        }
#endif
#ifdef PROFILE
        profile.mpi_comm.barrier();
        PS::Comm::barrier();
        profile.mpi_comm.end();
#endif
    }

    //! adjust dt_reduce_factor for tree time step
    /*!
      \return true: if tree time need update
     */
    bool adjustDtTreeReduce(PS::F64& _dt_reduce_factor, const PS::F64 _dt_tree_base, const PS::F64 _dt_tree_now) {
        bool dt_mod_flag = false;
        PS::F64 dt_tree_new = _dt_tree_base / _dt_reduce_factor;
        if(_dt_tree_now!= dt_tree_new) {
            // in increasing case, need to make sure the time is consistent with block step time/dt_tree
            if(_dt_tree_now<dt_tree_new) {
                PS::F64 dt_tree_max = calcDtLimit(stat.time, _dt_tree_base, _dt_tree_now);
                if (dt_tree_max == _dt_tree_now) {
                    // no modificatoin, recover original reduce factor
                    _dt_reduce_factor= _dt_tree_base/_dt_tree_now;
                }
                else {
                    dt_mod_flag = true;
                    // limit dt_reduce_factor to the maximum block step allown
                    _dt_reduce_factor = std::min(_dt_tree_base/dt_tree_max, _dt_reduce_factor);

                }
            }
            else dt_mod_flag = true;
        }

        return dt_mod_flag;
    }

    //! update system status
    void updateStatus(const bool _initial_flag) {
#ifdef PROFILE
        profile.status.start();
#endif
//        stat.shiftToOriginFrame(&system_soft[0], stat.n_real_loc);
        if (_initial_flag) {
            // calculate initial energy
            stat.energy.clear();
#ifdef RECORD_CM_IN_HEADER
            stat.energy.calc(&system_soft[0], stat.n_real_loc, true, &(stat.pcm.pos), &(stat.pcm.vel));
#else
            stat.energy.calc(&system_soft[0], stat.n_real_loc, true);
#endif
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            stat.energy.getSumMultiNodes(true);
#endif
#ifdef HARD_CHECK_ENERGY
            stat.energy.ekin_sd = stat.energy.ekin;
            stat.energy.epot_sd = stat.energy.epot;
#endif
#ifndef RECORD_CM_IN_HEADER
            stat.calcCenterOfMass(&system_soft[0], stat.n_real_loc);
#endif
            //Ptcl::vel_cm = stat.pcm.vel;

        }
        else {
#ifdef HARD_CHECK_ENERGY
            // reset sd energy reference to no slowdown case
            PS::F64 energy_old = stat.energy.ekin + stat.energy.epot;
            stat.energy.etot_sd_ref -= stat.energy.ekin_sd + stat.energy.epot_sd - energy_old;
#endif
#ifdef RECORD_CM_IN_HEADER
            stat.energy.calc(&system_soft[0], stat.n_real_loc,false, &(stat.pcm.pos), &(stat.pcm.vel));
#else
            stat.energy.calc(&system_soft[0], stat.n_real_loc);
#endif
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            stat.energy.getSumMultiNodes();
#endif

#ifdef HARD_CHECK_ENERGY
            HardEnergy energy_local = system_hard_one_cluster.energy;
            energy_local += system_hard_isolated.energy;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            energy_local += system_hard_connected.energy;
#endif
            // hard energy error
            stat.energy.error_hard_cum += PS::Comm::getSum(energy_local.de);
            stat.energy.error_hard_sd_cum += PS::Comm::getSum(energy_local.de_sd);
            // energy correction due to slowdown 
            PS::F64 ekin_sd_correction = PS::Comm::getSum(energy_local.ekin_sd_correction);
            stat.energy.ekin_sd = stat.energy.ekin + ekin_sd_correction;
            PS::F64 epot_sd_correction = PS::Comm::getSum(energy_local.epot_sd_correction);
            stat.energy.epot_sd = stat.energy.epot + epot_sd_correction;
            PS::F64 etot_sd_correction = ekin_sd_correction + epot_sd_correction;
            PS::F64 de_change_cum = PS::Comm::getSum(energy_local.de_change_cum);
            PS::F64 de_change_binary_interrupt = PS::Comm::getSum(energy_local.de_change_binary_interrupt);
            PS::F64 de_change_modify_single = PS::Comm::getSum(energy_local.de_change_modify_single);
            stat.energy.etot_ref += de_change_cum;
            stat.energy.de_change_cum += de_change_cum;
            stat.energy.de_change_binary_interrupt += de_change_binary_interrupt;
            stat.energy.de_change_modify_single += de_change_modify_single;
            // for total energy reference, first add the cumulative change due to slowdown change in the integration (referring to no slowdown case), then add slowdown energy correction from current time
            PS::F64 de_sd_change_cum  = PS::Comm::getSum(energy_local.de_sd_change_cum) + etot_sd_correction;
            PS::F64 de_sd_change_binary_interrupt = PS::Comm::getSum(energy_local.de_sd_change_binary_interrupt);
            PS::F64 de_sd_change_modify_single = PS::Comm::getSum(energy_local.de_sd_change_modify_single);
            stat.energy.etot_sd_ref += de_sd_change_cum; 
            stat.energy.de_sd_change_cum += de_sd_change_cum;
            stat.energy.de_sd_change_binary_interrupt += de_sd_change_binary_interrupt;
            stat.energy.de_sd_change_modify_single += de_sd_change_modify_single;

            system_hard_one_cluster.energy.clear();
            system_hard_isolated.energy.clear();
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
            system_hard_connected.energy.clear();
#endif
#endif
#ifndef RECORD_CM_IN_HEADER
            stat.calcCenterOfMass(&system_soft[0], stat.n_real_loc);
#endif
            //Ptcl::vel_cm = stat.pcm.vel;
        }
        //stat.shiftToCenterOfMassFrame(&system_soft[0], stat.n_real_loc);

#ifdef PROFILE
        profile.status.barrier();
        PS::Comm::barrier();
        profile.status.end();
#endif
    }

    //! output data
    void output(const bool _write_file_flag=true) {
#ifdef PROFILE
        profile.output.start();
#endif
        bool print_flag = input_parameters.print_flag;
        int write_style = input_parameters.write_style.value;
        if (!_write_file_flag) write_style = 0;

        std::cout<<std::setprecision(PRINT_PRECISION);

        // print status
        if(print_flag) {
            std::cout<<std::endl;
            stat.print(std::cout);
        }
        const bool output_binary_flag = isOutputBinary();
#ifdef GALPY
        if (print_flag) galpy_manager.printData(std::cout);
#endif
        // write status, output to separate snapshots
        if(write_style==1) {

            // data output
            file_header.n_body = stat.n_real_glb;
            file_header.time = stat.time;
            file_header.nfile++;
#ifdef RECORD_CM_IN_HEADER
            file_header.pos_offset = stat.pcm.pos;
            file_header.vel_offset = stat.pcm.vel;
#endif

            std::string fname = input_parameters.fname_snp.value+"."+std::to_string(file_header.nfile);
#ifdef PETAR_DEBUG
            assert(system_soft.getNumberOfParticleLocal()== stat.n_all_loc);
#endif
            system_soft.setNumberOfParticleLocal(stat.n_real_loc);
            if (input_parameters.data_format.value==1||input_parameters.data_format.value==3)
                system_soft.writeParticleAscii(fname.c_str(), file_header);
            else if(input_parameters.data_format.value==0||input_parameters.data_format.value==2)
                system_soft.writeParticleBinary(fname.c_str(), file_header);
            system_soft.setNumberOfParticleLocal(stat.n_all_loc);

            if(my_rank==0) {
                // status output
                if (output_binary_flag) {
                    stat.printColumnBinary(fstatus);
                }
                else {
                    stat.printColumnAscii(fstatus, WRITE_WIDTH);
                    fstatus<<std::endl;
                }

#ifdef GALPY
                // for External potential
                galpy_manager.writePotentialPars(fname+".galpy", stat.time);
#endif

                if (write_style==1) {
                    fsnaplst<<fname<<std::endl;
                }
            }
#if (defined BSE_BASE) || (defined DISK_STAR_MERGER)
            std::string fname_seed = fname+".randseeds";
            rand_manager.writeRandSeeds(fname_seed.c_str());
#endif
        }
        // packed snapshot container (-w 4): stage the complete snapshot
        // record (header + particles, BINARY) in a tmp file, then commit it
        // by append to the pack volume plus one index line; see
        // doc/packed-output_notes.md for the container/index layout
        else if(write_style==4) {
            // data output
            file_header.n_body = stat.n_real_glb;
            file_header.time = stat.time;
            file_header.nfile++;
#ifdef RECORD_CM_IN_HEADER
            file_header.pos_offset = stat.pcm.pos;
            file_header.vel_offset = stat.pcm.vel;
#endif
#ifdef PETAR_DEBUG
            assert(system_soft.getNumberOfParticleLocal()== stat.n_all_loc);
#endif
            // stage the snapshot record; the FDPS writer gathers particles
            // to rank 0 (MPI) and writes a complete standalone-record file.
            // One staging file PER RECORD (keyed by nfile): the initial
            // t=0 output() call happens outside a commit window, so a
            // shared staging file would be truncated by the next record
            // before its commit; per-record staging appends in call order.
            const std::string staging_base = input_parameters.fname_snp.value + ".pack.staging." + std::to_string(file_header.nfile);
            const std::string staging_tmp = makeTmpPath(staging_base);
            system_soft.setNumberOfParticleLocal(stat.n_real_loc);
            system_soft.writeParticleBinary(staging_tmp.c_str(), file_header);
            system_soft.setNumberOfParticleLocal(stat.n_all_loc);

            if(my_rank==0) {
                // measure the staged record; roll the volume when the size
                // limit would be exceeded (0: single unlimited volume)
                struct stat stage_st;
                if (::stat(staging_tmp.c_str(), &stage_st)!=0) {
                    std::cerr<<"Error: cannot stat the packed snapshot staging file "<<staging_tmp<<".\n";
                    abort();
                }
                const PS::S64 nbytes = stage_st.st_size;
                const double limit_bytes = input_parameters.pack_volume_size.value*1024.0*1024.0*1024.0;
                if (pack_volume_bytes>0 && limit_bytes>0.0
                    && static_cast<double>(pack_volume_bytes)+static_cast<double>(nbytes) > limit_bytes) {
                    pack_volume_id++;
                    pack_volume_bytes = 0;
                }
                const PS::S64 offset = pack_volume_bytes;
                const std::string volume_final = packVolumePath(pack_volume_id);
                // Append the record bytes to the volume IMMEDIATELY. The
                // initial t=0 output() runs outside a commit window, and
                // beginWindow() discards uncommitted registrations, so a
                // batched staging file would be silently dropped (observed:
                // every index row misaligned by one). Instead the index line
                // is the commit record: it rides the windowed tmp commit
                // together with the status row, and the startup truncation
                // (see initialParameters) drops any volume tail beyond the
                // last committed index record.
                if (!OutputCommitManager::appendFile(staging_tmp, volume_final)) {
                    std::cerr<<"Error: cannot append the packed snapshot record to "<<volume_final<<".\n";
                    abort();
                }
                OutputCommitManager::removeFileSafe(staging_tmp);
                fpackidx<<file_header.nfile<<" "<<file_header.time<<" "<<file_header.n_body<<" "
                        <<pack_volume_id<<" "<<nbytes<<" "<<offset<<std::endl;
                pack_volume_bytes = offset + nbytes;

                // status output (same cadence as the separate-file style)
                if (output_binary_flag) {
                    stat.printColumnBinary(fstatus);
                }
                else {
                    stat.printColumnAscii(fstatus, WRITE_WIDTH);
                    fstatus<<std::endl;
                }

#ifdef GALPY
                // external-potential parameters stay per-snapshot sidecar
                // files (not packed); the name matches the separate-file style
                const std::string fname_side = input_parameters.fname_snp.value+"."+std::to_string(file_header.nfile);
                galpy_manager.writePotentialPars(fname_side+".galpy", stat.time);
#endif
            }
#if (defined BSE_BASE) || (defined DISK_STAR_MERGER)
            // random seeds stay per-snapshot sidecar files (restart RNG
            // continuity); not packed
            const std::string fname_seed = input_parameters.fname_snp.value+"."+std::to_string(file_header.nfile)+".randseeds";
            rand_manager.writeRandSeeds(fname_seed.c_str());
#endif
        }
        // write all information in to fstatus
        else if(write_style==2&&my_rank==0) {
            // write snapshot with one line
            if (output_binary_flag) {
                stat.printColumnBinary(fstatus);
            }
            else {
                stat.printColumnAscii(fstatus, WRITE_WIDTH);
            }
            for (int i=0; i<stat.n_real_loc; i++) {
#ifdef RECORD_CM_IN_HEADER
                if (output_binary_flag) {
                    FPSoft pi = system_soft[i];
                    pi.pos += stat.pcm.pos;
                    pi.vel += stat.pcm.vel;
                    pi.printColumnBinary(fstatus);
                }
                else {
                    system_soft[i].printColumnAsciiWithOffset(stat.pcm, fstatus, WRITE_WIDTH);
                }
#else
                if (output_binary_flag) {
                    system_soft[i].printColumnBinary(fstatus);
                }
                else {
                    system_soft[i].printColumnAscii(fstatus, WRITE_WIDTH);
                }
#endif
            }
            if (!output_binary_flag) fstatus<<std::endl;
        }
        // write status only
        else if(write_style==3&&my_rank==0) {
            if (output_binary_flag) {
                stat.printColumnBinary(fstatus);
            }
            else {
                stat.printColumnAscii(fstatus, WRITE_WIDTH);
                fstatus<<std::endl;
            }
        }

        // save current error
        stat.energy.saveEnergyError();


#ifdef PROFILE
        profile.output.barrier();
        PS::Comm::barrier();
        profile.output.end();
#endif
    }

#ifdef PROFILE
    //! measure profiles
    void calcProfile() {
        
        // profile analysis

        PS::S32 n_hard_single     = system_hard_one_cluster.getPtcl().size();
        PS::S32 n_hard_isolated   = system_hard_isolated.getPtcl().size();

        n_count.hard_single      += n_hard_single;
        n_count.hard_isolated    += n_hard_isolated;

        n_count_sum.hard_single      += PS::Comm::getSum(n_hard_single);
        n_count_sum.hard_isolated    += PS::Comm::getSum(n_hard_isolated);

        PS::S64 sdar_substep_sum   = system_hard_isolated.sdar_substep_sum;
        PS::S64 sdar_tsyn_step_sum   = system_hard_isolated.sdar_tsyn_step_sum;
        PS::S64 sdar_n_groups      = system_hard_isolated.sdar_n_groups;
        PS::S64 sdar_n_groups_iso  = system_hard_isolated.sdar_n_groups_iso;
        PS::S64 H4_step_sum       = system_hard_isolated.H4_step_sum;
#ifdef HARD_COUNT_NO_NEIGHBOR
        PS::S64 n_neighbor_zero   = system_hard_isolated.n_neighbor_zero;
#endif

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        PS::S32 n_hard_connected  = system_hard_connected.getPtcl().size();
        n_count.hard_connected   += n_hard_connected;
        n_count_sum.hard_connected += PS::Comm::getSum(n_hard_connected);

        sdar_substep_sum += system_hard_connected.sdar_substep_sum;
        sdar_tsyn_step_sum += system_hard_connected.sdar_tsyn_step_sum;
        sdar_n_groups += system_hard_connected.sdar_n_groups;
        sdar_n_groups_iso += system_hard_connected.sdar_n_groups_iso;
        H4_step_sum +=  system_hard_connected.H4_step_sum;
#ifdef HARD_COUNT_NO_NEIGHBOR
        n_neighbor_zero+= system_hard_connected.n_neighbor_zero;
#endif
#endif
                                           
        n_count.sdar_substep_sum  += sdar_substep_sum;
        n_count.sdar_tsyn_step_sum+= sdar_tsyn_step_sum;
        n_count.sdar_n_groups     += sdar_n_groups;
        n_count.sdar_n_groups_iso += sdar_n_groups_iso;
        n_count.H4_step_sum      += H4_step_sum;
#ifdef HARD_COUNT_NO_NEIGHBOR
        n_count.n_neighbor_zero  += n_neighbor_zero;
#endif

        n_count_sum.sdar_substep_sum  += PS::Comm::getSum(sdar_substep_sum);
        n_count_sum.sdar_tsyn_step_sum+= PS::Comm::getSum(sdar_tsyn_step_sum);
        n_count_sum.sdar_n_groups     += PS::Comm::getSum(sdar_n_groups);
        n_count_sum.sdar_n_groups_iso     += PS::Comm::getSum(sdar_n_groups_iso);
        n_count_sum.H4_step_sum      += PS::Comm::getSum(H4_step_sum);
#ifdef HARD_COUNT_NO_NEIGHBOR
        n_count_sum.n_neighbor_zero  += PS::Comm::getSum(n_neighbor_zero);
#endif

        system_hard_isolated.sdar_substep_sum = 0;
        system_hard_isolated.sdar_tsyn_step_sum=0;
        system_hard_isolated.sdar_n_groups = 0;
        system_hard_isolated.sdar_n_groups_iso = 0;
        system_hard_isolated.H4_step_sum = 0;
#ifdef HARD_COUNT_NO_NEIGHBOR
        system_hard_isolated.n_neighbor_zero = 0;
#endif

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        system_hard_connected.sdar_substep_sum = 0;
        system_hard_connected.sdar_tsyn_step_sum=0;
        system_hard_connected.sdar_n_groups = 0;
        system_hard_connected.sdar_n_groups_iso = 0;
        system_hard_connected.H4_step_sum = 0;
#ifdef HARD_COUNT_NO_NEIGHBOR
        system_hard_connected.n_neighbor_zero = 0;
#endif
#endif
        
        n_count.clearClusterCount();
        n_count.clusterCount(1, n_hard_single);

        const PS::S32  n_isolated_cluster = system_hard_isolated.getNumberOfClusters();
        n_count.cluster_isolated += n_isolated_cluster;
        n_count_sum.cluster_isolated += PS::Comm::getSum(n_isolated_cluster);

        const PS::S32* isolated_cluster_n_list = system_hard_isolated.getClusterNumberOfMemberList();
        for (PS::S32 i=0; i<n_isolated_cluster; i++) n_count.clusterCount(isolated_cluster_n_list[i]);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        const PS::S32  n_connected_cluster = system_hard_connected.getNumberOfClusters();
        n_count.cluster_connected += n_connected_cluster;
        n_count_sum.cluster_connected += PS::Comm::getSum(n_connected_cluster);
        const PS::S32* connected_cluster_n_list = system_hard_connected.getClusterNumberOfMemberList();
        for (PS::S32 i=0; i<n_connected_cluster; i++) n_count.clusterCount(connected_cluster_n_list[i]);
#endif

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        PS::S32 cluster_hist_size_loc = n_count.n_cluster.size();
        PS::S32 n_member_in_cluster_loc[cluster_hist_size_loc];
        PS::S32 n_cluster_loc[cluster_hist_size_loc];
        n_count.getherClusterCount(n_member_in_cluster_loc, n_cluster_loc, cluster_hist_size_loc);
        PS::S32 cluster_hist_size_recv[n_proc];
        PS::S32 cluster_hist_size_disp[n_proc+1];
        PS::Comm::allGather(&cluster_hist_size_loc, 1, cluster_hist_size_recv);
        cluster_hist_size_disp[0] = 0;
        for (PS::S32 i=0; i<n_proc; i++){
            cluster_hist_size_disp[i+1] = cluster_hist_size_recv[i] + cluster_hist_size_disp[i];
        }
        PS::S32 cluster_hist_size_total = cluster_hist_size_disp[n_proc];
        PS::S32 n_member_in_cluster_recv[cluster_hist_size_total];
        PS::S32 n_cluster_recv[cluster_hist_size_total];
        PS::Comm::allGatherV(n_member_in_cluster_loc, cluster_hist_size_loc, 
                             n_member_in_cluster_recv, cluster_hist_size_recv, cluster_hist_size_disp);
        PS::Comm::allGatherV(n_cluster_loc, cluster_hist_size_loc, 
                             n_cluster_recv, cluster_hist_size_recv, cluster_hist_size_disp);
        for (PS::S32 i=0; i<cluster_hist_size_total; i++) {
            n_count_sum.clusterCount(n_member_in_cluster_recv[i], n_cluster_recv[i]);
        }
#else
        n_count_sum.addClusterCount(n_count);
#endif

        dn_loop++;

    }

    //! clear profile
    void clearProfile() {
        profile.clear();
        tree_soft_profile.clear();
        tree_nb_profile.clear();
#if defined(USE_GPU) && defined(GPU_PROFILE)
        gpu_profile.clear();
        gpu_counter.clear();
#endif
        n_count.clear();
        n_count_sum.clear();
        dn_loop=0;
    }

    //! output profile data
    void printProfile() {

        const SysProfile& profile_min = profile.getMin();
        
        if(input_parameters.print_flag) {
            std::cout<<std::setprecision(5);
            std::cout<<"Tree step number: "<<dn_loop<<std::endl;
                

            std::cout<<"**** Wallclock time per step (local): [Min/Max]\n";
            //std::cout<<std::setw(PRINT_WIDTH)<<"Rank";
            profile.dumpName(std::cout);
            std::cout<<std::endl;

            //std::cout<<std::setw(PRINT_WIDTH)<<my_rank;
            profile_min.dump(std::cout,dn_loop);
            std::cout<<std::endl;
            profile.dump(std::cout,dn_loop);
            std::cout<<std::endl;

            std::cout<<"**** FDPS tree soft force time profile (local):\n";
            tree_soft_profile.dumpName(std::cout);
            std::cout<<std::endl;
            tree_soft_profile.dump(std::cout,dn_loop);
            std::cout<<std::endl;

            std::cout<<"**** Tree neighbor time profile (local):\n";
            tree_nb_profile.dumpName(std::cout);
            std::cout<<std::endl;
            tree_nb_profile.dump(std::cout,dn_loop);
            std::cout<<std::endl;

#if defined(USE_GPU) && defined(GPU_PROFILE)
            std::cout<<"**** GPU time profile (local):\n";
            gpu_profile.dumpName(std::cout);
            gpu_counter.dumpName(std::cout);
            std::cout<<std::endl;
            gpu_profile.dump(std::cout,dn_loop);
            gpu_counter.dump(std::cout,dn_loop);
            std::cout<<std::endl;
#endif

            std::cout<<"**** Number per step (global):\n";
            for (PS::S32 ipart=1; ipart<=2; ipart++) {
                n_count_sum.dumpName(std::cout, ipart);
                std::cout<<std::endl;
                n_count_sum.dump(std::cout,dn_loop, ipart);
                std::cout<<std::endl;
            }
                
            std::cout<<"**** Number of members in clusters (global):\n";
            n_count_sum.printHist(std::cout, dn_loop, 12);
        }

        if(input_parameters.write_style.value>0) {
            fprofile<<std::setprecision(WRITE_PRECISION);
            fprofile<<std::setw(WRITE_WIDTH)<<my_rank;
            fprofile<<std::setw(WRITE_WIDTH)<<stat.time
                    <<std::setw(WRITE_WIDTH)<<dn_loop
                    <<std::setw(WRITE_WIDTH)<<stat.n_real_loc;
            profile.dump(fprofile, dn_loop, WRITE_WIDTH);
            profile.dumpBarrier(fprofile, dn_loop, WRITE_WIDTH);
            tree_soft_profile.dump(fprofile, dn_loop, WRITE_WIDTH);
            tree_nb_profile.dump(fprofile, dn_loop, WRITE_WIDTH);
#if defined(USE_GPU) && defined(GPU_PROFILE)
            gpu_profile.dump(fprofile, dn_loop, WRITE_WIDTH);
            gpu_counter.dump(fprofile, dn_loop, WRITE_WIDTH);
#endif
            n_count.dump(fprofile, dn_loop, 0, WRITE_WIDTH);
            fprofile<<std::endl;
        }
    }
#endif

    //! get address of particle from an id, if not found, return -1
    PS::S32 getParticleAdrFromID(const PS::S64 _id) {
        auto item = id_adr_map.find(_id);
        if (item==id_adr_map.end()) return -1;
        else return item->second;
    }

    //! regist a particle 
    void addParticleInIdAdrMap(FPSoft& _ptcl) {
        id_adr_map[_ptcl.id] = _ptcl.adr;
    }

    //! reconstruct ID-address map
    void reconstructIdAdrMap() {
        id_adr_map.clear();
        for (PS::S32 i=0; i<stat.n_real_loc; i++) id_adr_map[system_soft[i].id] = i;
    }

#ifdef STELLAR_EVOLUTION
    //! Correct potential energy due to modificaiton of particle mass
    void correctSoftPotMassChange() {
        // correct soft potential energy due to mass change
		PS::F64 depot_sum = 0;
#pragma omp parallel for reduction(+:depot_sum)
        for (int k=0; k<mass_modify_list.size(); k++)  {
            PS::S32 i = mass_modify_list[k];
            auto& pi = system_soft[i];
			depot_sum += pi.dm*pi.pot_soft;
            pi.dm = 0.0;
            // mass-0 (vanished) particles are removed by removeParticles()
            // via the (mass==0 && isUnused) criterion; the 'unused' marker is
            // preserved by kickOne()/resetParticleGroupData()/calcRsearch...()
        }
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
		PS::F64 global_depot_sum = PS::Comm::getSum(depot_sum);
#else
        PS::F64 global_depot_sum = depot_sum;
#endif
		stat.energy.etot_ref += global_depot_sum;
		stat.energy.de_change_cum += global_depot_sum;
		stat.energy.etot_sd_ref += global_depot_sum;
		stat.energy.de_sd_change_cum += global_depot_sum;
        mass_modify_list.resizeNoInitialize(0);
    }
#endif

    //! remove particle with id from map, return particle index, if not found return -1
    PS::S32 removeParticleFromIdAdrMap(const PS::S64 _id) {
        auto item = id_adr_map.find(_id);
        if (item==id_adr_map.end()) return -1;
        else {
            PS::S32 adr = item->second;
            id_adr_map.erase(item);
            return adr;
        }
    }

    //! remove artificial and unused particles
    void removeParticles() {
        /////////////
        assert(n_interrupt_glb==0);
#ifdef PROFILE
        profile.other.start();
#endif

        // first remove artificial particles
        system_soft.setNumberOfParticleLocal(stat.n_real_loc);

        // set flag for particles in remove_list
        PS::S32 n_remove = remove_list.size();
        for (PS::S32 i=0; i<n_remove; i++) {
            auto& pi = system_soft[remove_list[i]];
            pi.group_data.artificial.setParticleTypeToUnused(); // sign for removing
            // if mass is not zero, correct energy
            if (pi.mass>0) {
                PS::F64 dpot = pi.mass*pi.pot_tot;
                PS::F64 dkin = 0.5*pi.mass*(pi.vel*pi.vel);
                PS::F64 eloss = dpot + dkin;
                stat.energy.etot_ref -= eloss;
#ifdef HARD_CHECK_ENERGY
                stat.energy.de_change_cum -= eloss;
                stat.energy.etot_sd_ref -= eloss;
                stat.energy.de_sd_change_cum -= eloss;
#endif
                pi.mass = 0.0;
            }
        }
        remove_list.resizeNoInitialize(0);

        // check all particles escaper status and remove
        const PS::S32 num_thread = PS::Comm::getNumberOfThread();
        PS::ReallocatableArray<PS::S32> remove_list_thx[num_thread];
        for (PS::S32 i=0; i<num_thread; i++) remove_list_thx[i].resizeNoInitialize(0);

#pragma omp parallel
        { 
            const PS::S32 ith = PS::Comm::getThreadNum();
#pragma omp for 
            for (PS::S32 i=0; i<stat.n_real_loc; i++) {
                auto& pi = system_soft[i];
                if (escaper.isEscaper(pi,stat.pcm)) {
                    remove_list_thx[ith].push_back(i);
                    PS::F64 dpot = pi.mass*pi.pot_tot;
                    PS::F64 dkin = 0.5*pi.mass*(pi.vel*pi.vel);
#ifdef RECORD_CM_IN_HEADER
                    dkin -= stat.pcm.calcDEKinFrameShift(0.0, pi.vel, pi.mass, pi.vel);
#endif
                    PS::F64 eloss = dpot + dkin;
                    stat.energy.etot_ref -= eloss;
#ifdef HARD_CHECK_ENERGY
                    stat.energy.de_change_cum -= eloss;
                    stat.energy.etot_sd_ref -= eloss;
                    stat.energy.de_sd_change_cum -= eloss;
#endif                    
                }
                // Registered removed particles have already done energy correction
                else if (pi.mass==0.0&&pi.group_data.artificial.isUnused()) {
#ifdef DISK_STAR_MERGER
                    int modify_flag = hard_manager.ar_manager.interaction.disk_star_merger_manager.redistributeStar(&pi, &hard_manager.center, &system_soft[0], stat.n_real_loc);
                    if (modify_flag == 1) pi.group_data.artificial.setParticleTypeToSingle(); 
                    else remove_list_thx[ith].push_back(i);
#else
                    remove_list_thx[ith].push_back(i);
#endif                
                }
            }
        }

        // gether remove indices
        int n_esc=0;
        for (PS::S32 i=0; i<num_thread; i++) 
            for (PS::S32 k=0; k<remove_list_thx[i].size(); k++) {
                PS::S32 index=remove_list_thx[i][k];
                remove_list.push_back(index);
                remove_id_record.push_back(system_soft[index].id);
                if (system_soft[index].mass>0) {
                    if (input_parameters.write_style.value>0) {
                        if (isOutputBinary()) {
                            const PS::F64 time_out = stat.time;
                            fesc.write(reinterpret_cast<const char*>(&time_out), sizeof(time_out));
                            system_soft[index].printColumnBinary(fesc);
                        }
                        else {
                            fesc<<std::setw(WRITE_WIDTH)<<stat.time;
                            system_soft[index].printColumnAscii(fesc,WRITE_WIDTH);
                            fesc<<std::endl;
                        }
                    }
                    n_esc++;
                }
            }

        // Remove particles
        n_remove = remove_list.size();
        system_soft.removeParticle(remove_list.getPointer(), remove_list.size());

        stat.n_escape_glb += PS::Comm::getSum(n_esc);
        stat.n_remove_glb += PS::Comm::getSum(n_remove);

        // reset particle number
        stat.n_real_loc = stat.n_real_loc-remove_list.size();
        system_soft.setNumberOfParticleLocal(stat.n_real_loc);
        stat.n_real_glb = system_soft.getNumberOfParticleGlobal();
        remove_list.resizeNoInitialize(0);

#ifdef PETAR_DEBUG
#pragma omp parallel for
        for(PS::S32 i=0; i<stat.n_real_loc; i++){
            assert(system_soft[i].mass!=0.0);
            assert(!std::isinf(system_soft[i].pos[0]));
            assert(!std::isnan(system_soft[i].pos[0]));
            assert(!std::isinf(system_soft[i].vel[0]));
            assert(!std::isnan(system_soft[i].vel[0]));
        }
#endif

#ifdef PROFILE
        profile.other.barrier();
        PS::Comm::barrier();
        profile.other.end();
#endif
    }


    //! get number of removed particles in local
    PS::S32 getNumberOfRemovedParticlesLocal() const {
        return remove_id_record.size();
    }

    //! get number of removed particles in global
    PS::S32 getNumberOfRemovedParticlesGlobal() const {
        PS::S32 n_remove_loc = remove_id_record.size();
        return PS::Comm::getSum(n_remove_loc);
    }

    //! get removed particle ID list local
    PS::S64* getRemovedIDListLocal() const {
        return remove_id_record.getPointer();
    }

    //! clear removed particle ID list
    void clearRemovedIDList() {
        remove_id_record.resizeNoInitialize(0);
    }

    //! exchange particles
    void exchangeParticle() {
        assert(n_interrupt_glb==0);

#ifdef PROFILE
        profile.mpi_comm.start();
#endif
        system_soft.exchangeParticle(dinfo);

        const PS::S32 n_loc = system_soft.getNumberOfParticleLocal();

#pragma omp parallel for
        for(PS::S32 i=0; i<n_loc; i++){
            system_soft[i].rank_org = my_rank;
            system_soft[i].adr = i;
        }

        // record real particle n_loc/glb
        stat.n_real_loc = n_loc;
#ifdef PETAR_DEBUG
        assert(stat.n_real_glb==system_soft.getNumberOfParticleGlobal());
#endif
        
#ifdef PROFILE
        profile.mpi_comm.barrier();
        PS::Comm::barrier();
        profile.mpi_comm.end();
#endif
    }

    //! initial FDPS (print LOGO) and MPI
    static void initialFDPS(int argc, char *argv[]) {
        if (!initial_fdps_flag) {
            PS::Initialize(argc, argv);
            initial_fdps_flag = true;
        }
    }

    //! finalize FDPS (close MPI) 
    static void finalizeFDPS() {
        if (initial_fdps_flag) {
            PS::Finalize();
            initial_fdps_flag = false;
        }
    }

#ifdef FDPS_COMM
    // create a MPI communicator
    /*! create a MPI communicator with selected rank list
      Notice this cannot be done during the integration, only once at the initialization
      @param[in] n: number of ranks
      @param[in] rank: rank list
     */
    void createCommunicator(const int n, const int rank[]) {
        assert(initial_fdps_flag);
        assert(!initial_parameters_flag);
        comm_info.create(n,rank);
        system_soft.setCommInfo(comm_info);
        dinfo.setCommInfo(comm_info);
        tree_nb.setCommInfo(comm_info);
        tree_soft.setCommInfo(comm_info);
        my_rank = comm_info.getRank();
        n_proc = comm_info.getNumberOfProc();
    }

    // set a MPI communicator
    /*! set a MPI communicator from input
      Notice this cannot be done during the integration, only once at the initialization
      @param[in] _comm_info: FDPS CommInfo class
     */
    void setCommunicator(const PS::CommInfo &_comm_info) {
        assert(initial_fdps_flag);
        assert(!initial_parameters_flag);
        comm_info = _comm_info;
        system_soft.setCommInfo(comm_info);
        dinfo.setCommInfo(comm_info);
        tree_nb.setCommInfo(comm_info);
        tree_soft.setCommInfo(comm_info);
        my_rank = comm_info.getRank();
        n_proc = comm_info.getNumberOfProc();
    }
#endif

    //! print terminal Logo
    void printLogo(std::ostream & fout) const {
        fout<<"\n ******************************************\n"
            <<"  ██████╗ ███████╗████████╗ █████╗ ██████╗\n"
            <<"  ██╔══██╗██╔════╝╚══██╔══╝██╔══██╗██╔══██╗\n"
            <<"  ██████╔╝█████╗     ██║   ███████║██████╔╝\n"
            <<"  ██╔═══╝ ██╔══╝     ██║   ██╔══██║██╔══██╗\n"
            <<"  ██║     ███████╗   ██║   ██║  ██║██║  ██║\n"
            <<"  ╚═╝     ╚══════╝   ╚═╝   ╚═╝  ╚═╝╚═╝  ╚═╝\n"
            <<" ******************************************\n"
            <<"Version: "<<GetVersion()<<"\n"
            <<"Build: "<<GetBuildInfo()
            <<std::endl;
    }

    //! print reference to cite
    void printReference(std::ostream & fout) const{
        fout<<"============== PeTar ================\n"
            <<" Online document: (preparing)\n"
            <<" GitHub page: https://github.com/lwang-astro/PeTar\n"
            <<" License: MIT\n"
            <<" Please cite the following papers when you use PeTar for any publications\n"
            <<"    FDPS: see above FPDS Logo message\n";
        AR::printReference(fout);
        fout<<"    PeTar: Wang L., Iwasawa M., Nitadori K., Makino J., 2020, MNRAS, 497, 536\n";
#ifdef BSE_BASE
        BSEManager::printReference(fout);
#endif
#ifdef GALPY
        GalpyManager::printReference(fout);
#endif
#ifdef AGAMA
        AgamaManager::printReference(fout);
#endif
        fout<<" Copyright (C) 2017\n"
            <<"    Long Wang, Masaki Iwasawa, Keigo Nitadori, Junichiro Makino and many others\n";
        fout<<"====================================="
            <<std::endl;
    }

    //! print features
    void printFeatures(std::ostream & fout) const {
#ifdef USE_QUAD
        fout<<"Use quadrupole moment in tree force calculation\n";
#endif        

#ifdef SOFT_PERT
#ifdef TIDAL_TENSOR_3RD
        fout<<"Use 3rd order tidal tensor method\n";
#else
        fout<<"Use 2nd order tidal tensor method\n";
#endif
#endif

#ifdef ORBIT_SAMPLING
        fout<<"Use orbit-sampling method\n";
#else
        fout<<"Use Pseudoparticle multipole method\n";
#endif

#ifdef STELLAR_EVOLUTION
        fout<<"Use stellar evolution method: ";
#ifdef BSE_BASE
        fout<<BSEManager::getBSEName()<<std::endl;
#else
        fout<<"Base\n";
#endif
#endif

#ifdef EXTERNAL_HARD
        fout<<"Use external perturbation in hard: "<<external_hard_parameters.getFeatureName()<<"\n";
#endif

#ifdef GALPY
        fout<<"Use external potential: Galpy\n";
#endif 
#ifdef AGAMA
        fout<<"Use external potential: Agama\n";
#endif

#ifdef KDKDK_2ND
        fout<<"Use 2nd-order KDKDK mode for tree step\n";
#endif
#ifdef KDKDK_4TH
        fout<<"Use 4th-order KDKDK mode for tree step\n";
#endif

#ifdef ONLY_SOFT
        fout<<"Only soft force\n";
#endif

#ifdef CLUSTER_VELOCITY
        fout<<"Use orbit-dependent neighbor criterion\n";
#endif

#ifdef HARD_CHECK_ENERGY
        fout<<"Check energy of short-range (hard) integration\n";
#endif

#ifdef HARD_COUNT_NO_NEIGHBOR
        fout<<"Count isolated particles in hard clusters\n";
#endif

#ifdef USE_SIMD
        fout<<"Use SIMD\n";
#endif

#ifdef P3T_64BIT
        fout<<"Use 64 bit tree force\n";
#endif

#ifdef USE_FUGAKU
        fout<<"Use Fugaku\n";
#endif

#ifdef USE_TSV110
        fout<<"Use NEON (TSV110)\n";
#endif

#ifdef PETAR_USE_MPFRC
        fout<<"Use MPFRC for particle positions\n";
#endif

#ifdef USE_GPU
        fout<<"Use GPU\n";
#endif

#ifdef GPERF_PROFILE
        fout<<"Use gperftools\n";
#endif

#ifdef PROFILE
        fout<<"Calculate profile\n";
#endif

#ifdef GPU_PROFILE
        fout<<"Calculate GPU profile\n";
#endif

        AR::printFeatures(fout);
        H4::printFeatures(fout);
    }

    //! print features
    void printDebugFeatures(std::ostream & fout) const {
#ifdef PETAR_DEBUG
        fout<<"Debug mode: PETAR\n";
#endif
#ifdef STABLE_CHECK_DEBUG
        fout<<"Debug mode: STABLE_CHECK\n";
#endif
#ifdef CLUSTER_DEBUG
        fout<<"Debug mode: CLUSTER\n";
#endif
#ifdef ARTIFICIAL_PARTICLE_DEBUG
        fout<<"Debug mode: ARTIFICIAL_PARTICLE\n";
#endif
#ifdef HARD_DEBUG
        fout<<"Debug mode: HARD\n";
#endif
#ifdef NAN_CHECK_DEBUG
        fout<<"Debug mode: NAN_CHECK\n";
#endif
        AR::printDebugFeatures(fout);
        H4::printDebugFeatures(fout);
    }

    //! reading input parameters using getopt method
    /*! 
      @param[in] argc: number of options
      @param[in] argv: string of options
      \return -1 if help is used
     */
    int readParameters(int argc, char *argv[]) {
        // print reference
        if (my_rank==0) {
            printLogo(std::cerr);
            printReference(std::cerr);
            printFeatures(std::cerr);
            printDebugFeatures(std::cerr);
            std::cerr<<"====================================="<<std::endl;
        }

        //assert(initial_fdps_flag);
        assert(!read_parameters_flag);

        // Check whether all options are defined
        std::vector<IOParamsContainer*> all_pars;
        all_pars.push_back(&input_parameters.input_par_store);
        all_pars.push_back(&hard_parameters.input_par_store);
#ifdef BSE_BASE
        all_pars.push_back(&bse_parameters.input_par_store);
#endif
#ifdef DISK_STAR_MERGER
        all_pars.push_back(&disk_star_merger_parameters.input_par_store);
#endif
#if (defined BSE_BASE) || (defined DISK_STAR_MERGER)
        all_pars.push_back(&rand_parameters.input_par_store);
#endif
#ifdef GALPY
        all_pars.push_back(&galpy_parameters.input_par_store);
#endif
#ifdef EXTERNAL_HARD
        external_hard_parameters.appendInputParamStores(all_pars);
#endif
#ifdef AGAMA
        all_pars.push_back(&agama_parameters.input_par_store);
#endif
        // Check whether all options are defined
        std::vector<std::string> known_options;
        known_options.push_back("help");
        known_options.push_back("h");
        known_options.push_back("disable-print-info");
        FindUndefinedOptions(all_pars, argc, argv, &known_options);

        // reading parameters
        opterr = 0;
        read_parameters_flag = true;
        if (my_rank==0) input_parameters.print_flag=true;
        else input_parameters.print_flag=false;
        int read_flag = input_parameters.read(argc,argv);
        if (my_rank==0) hard_parameters.print_flag=true;
        else hard_parameters.print_flag=false;
        hard_parameters.read(argc,argv,false);
#ifdef BSE_BASE
        if (my_rank==0) bse_parameters.print_flag=true;
        else bse_parameters.print_flag=false;
        bse_parameters.read(argc,argv,false);
#endif
#ifdef DISK_STAR_MERGER
        if (my_rank==0) disk_star_merger_parameters.print_flag=true;
        else disk_star_merger_parameters.print_flag=false;
        disk_star_merger_parameters.read(argc,argv,false);
#endif
#if (defined BSE_BASE) || (defined DISK_STAR_MERGER)
        if (my_rank==0) rand_parameters.print_flag=true;
        else rand_parameters.print_flag=false;
        rand_parameters.read(argc,argv,false);
#endif
#ifdef GALPY
        if (my_rank==0) galpy_parameters.print_flag=true;
        else galpy_parameters.print_flag=false;
        galpy_parameters.read(argc,argv,false);
#endif
#ifdef EXTERNAL_HARD
        if (my_rank==0) external_hard_parameters.print_flag=true;
        else external_hard_parameters.print_flag=false;
        external_hard_parameters.read(argc,argv,false);
#endif
#ifdef AGAMA
        if (my_rank==0) agama_parameters.print_flag=true;
        else agama_parameters.print_flag=false;
        agama_parameters.read(argc,argv,false);
#endif

        // help case, return directly
        if (read_flag==-1) {
            // avoid segmentation fault due to FDPS clear function bug
            tree_nb.initialize(input_parameters.n_glb.value, input_parameters.theta.value, input_parameters.tree_nleaf_limit.value, input_parameters.tree_ngroup_limit.value);
            tree_soft.initialize(input_parameters.n_glb.value, input_parameters.theta.value, input_parameters.tree_nleaf_limit.value, input_parameters.tree_ngroup_limit.value);

            return read_flag;
        }

        bool print_flag = input_parameters.print_flag;
        int write_style = input_parameters.write_style.value;
        warnResidualTmpFilesOnStartup();
        if (input_parameters.keep_tmp_on_startup.value==0) {
            removeResidualTmpFilesOnStartup();
        }

    #ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        PS::Comm::barrier();
    #endif

#ifdef PROFILE
        if(print_flag) {
            std::cout<<"----- Parallelization information -----\n";
            std::cout<<"MPI processors: "<<n_proc<<std::endl;
            std::cout<<"OMP threads:    "<<PS::Comm::getNumberOfThread()<<std::endl;
        }
    
        // open profile file
        if(write_style>0) {
            std::string fproname_final=input_parameters.fname_snp.value+".prof.rank."+std::to_string(my_rank);
            std::string fproname_open = makeTmpPath(fproname_final);

            if (input_parameters.append_switcher.value!=1) {
                std::remove(fproname_final.c_str());
            }

            fprofile.open(fproname_open.c_str(),std::ofstream::out);
            // no column-name header: output streams are uniformly headerless
            // (status/lagr/core/esc); the layout is recovered by the reader
            fprofile<<std::setprecision(WRITE_PRECISION);
        }
#endif    

        // open output files
        // status information output
        std::string& fname_snp = input_parameters.fname_snp.value;
        const auto make_tmp_name = [](const std::string& path) {
            return path + ".tmp";
        };
        if(write_style>0&&my_rank==0) {
            const std::ofstream::openmode status_mode = isOutputBinary() ? std::ofstream::binary : std::ofstream::openmode(0);
            if (input_parameters.append_switcher.value!=1) {
                std::remove((fname_snp + ".snap.lst").c_str());
            }
            std::string status_path = make_tmp_name(fname_snp+".status");
            fstatus.open(status_path.c_str(),std::ofstream::out|status_mode);
            fstatus<<std::setprecision(WRITE_PRECISION);
            if (write_style==1) {
                fsnaplst.open(makeTmpPath(fname_snp + ".snap.lst").c_str(), std::ofstream::out);
            }
        }

        // packed snapshot container (-w 4): validate the write format, then
        // recover or reset the pack index state and open the index staging
        // stream (rank 0)
        if(write_style==4) {
            if (!isOutputBinary()) {
                if (my_rank==0) {
                    std::cerr<<"Error: the packed snapshot output style (-w 4) requires a BINARY snapshot write format (-i 0 or -i 2).\n";
                }
                abort();
            }
            if (my_rank==0) {
                const std::string pack_idx_final = fname_snp + ".pack.idx";
                if (input_parameters.append_switcher.value!=1) {
                    // fresh start: drop any previous container volumes + index
                    std::remove(pack_idx_final.c_str());
                    removePackedVolumes();
                    pack_volume_id = 0;
                    pack_volume_bytes = 0;
                    pack_state_recovered = false;
                }
                else {
                    pack_state_recovered = recoverPackStateFromIndex(pack_idx_final);
                }
                if (!pack_state_recovered) {
                    // no committed index line exists, so no byte in any volume
                    // is referenced; leftover volume data would be orphaned
                    // and silently misalign every appended record (offsets
                    // would restart at 0 while the file keeps its tail).
                    // Refuse loudly: rebuild the index or drop the container.
                    for (const auto& item: listPackedVolumes(input_parameters.fname_snp.value)) {
                        struct stat vst;
                        if (::stat(item.second.c_str(), &vst)==0 && vst.st_size>0) {
                            std::cerr<<"Error: the packed volume "<<item.second<<" contains data but "<<pack_idx_final<<" has no committed record (index missing or empty).\n"
                                     <<"       The container state is inconsistent: recover with `petar.pack rebuild "<<input_parameters.fname_snp.value<<"` or remove the container files, then restart.\n";
                            abort();
                        }
                    }
                }
                // Crash healing: the index is the commit record; drop any
                // volume tail beyond the last committed record (a partial
                // append from an interrupted run would otherwise corrupt
                // every later record offset).
                if (pack_state_recovered) {
                    const std::string vol_path = packVolumePath(pack_volume_id);
                    struct stat vst;
                    if (::stat(vol_path.c_str(), &vst)!=0) {
                        std::cerr<<"Error: the packed volume "<<vol_path<<" referenced by "<<pack_idx_final<<" does not exist; the container is inconsistent.\n"
                                 <<"       Recover with petar.pack rebuild/extract or remove the container files before restarting.\n";
                        abort();
                    }
                    if (vst.st_size > pack_volume_bytes) {
                        if (::truncate(vol_path.c_str(), (off_t)pack_volume_bytes)!=0) {
                            std::cerr<<"Error: cannot truncate the packed volume tail "<<vol_path<<" to "<<pack_volume_bytes<<" bytes.\n";
                            abort();
                        }
                        std::cerr<<"Info: truncated the uncommitted packed volume tail: "<<vol_path<<" -> "<<pack_volume_bytes<<" bytes.\n";
                    }
                }
                fpackidx.open(makeTmpPath(pack_idx_final).c_str(), std::ofstream::out);
                fpackidx<<std::setprecision(WRITE_PRECISION);
            }
        }

        if(write_style>0) {
            // open escaper file
            std::string my_rank_str = std::to_string(my_rank);
            std::string fname_esc = fname_snp + ".esc." + my_rank_str;
            std::string fname_esc_final = fname_snp + ".esc";
            const std::ofstream::openmode esc_mode = isOutputBinary() ? std::ofstream::binary : std::ofstream::openmode(0);
            std::string esc_path = make_tmp_name(fname_esc);
            fesc.open(esc_path.c_str(), std::ofstream::out|esc_mode);
            fesc<<std::setprecision(WRITE_PRECISION);

#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
            if (hard_parameters.stellar_evolution_option.value>0) {
                auto& interaction = hard_manager.ar_manager.interaction;
                interaction.closeStellarEventStreams();

                interaction.fout_sse_type_change.open(makeTmpPath(fname_snp + fsse_par_suffix + ".type_change." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_sse_sn_kick.open(makeTmpPath(fname_snp + fsse_par_suffix + ".sn_kick." + my_rank_str).c_str(), std::ofstream::out);

                interaction.fout_bse_type_change.open(makeTmpPath(fname_snp + fbse_par_suffix + ".type_change." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_sn_kick.open(makeTmpPath(fname_snp + fbse_par_suffix + ".sn_kick." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_gw_kick.open(makeTmpPath(fname_snp + fbse_par_suffix + ".gw_kick." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_dynamic_merge.open(makeTmpPath(fname_snp + fbse_par_suffix + ".dynamic_merge." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_binary_merge.open(makeTmpPath(fname_snp + fbse_par_suffix + ".binary_merge." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_hyperbolic_tde.open(makeTmpPath(fname_snp + fbse_par_suffix + ".hyperbolic_tde." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_binary_tde.open(makeTmpPath(fname_snp + fbse_par_suffix + ".binary_tde." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_tide.open(makeTmpPath(fname_snp + fbse_par_suffix + ".tide." + my_rank_str).c_str(), std::ofstream::out);
                interaction.fout_bse_gw_tide_merge.open(makeTmpPath(fname_snp + fbse_par_suffix + ".gw_tide_merge." + my_rank_str).c_str(), std::ofstream::out);

                interaction.fout_sse_type_change<<std::setprecision(WRITE_PRECISION);
                interaction.fout_sse_sn_kick<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_type_change<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_sn_kick<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_gw_kick<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_dynamic_merge<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_binary_merge<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_hyperbolic_tde<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_binary_tde<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_tide<<std::setprecision(WRITE_PRECISION);
                interaction.fout_bse_gw_tide_merge<<std::setprecision(WRITE_PRECISION);
            }
#else
            if (hard_parameters.interrupt_detection_option.value>0) {
                // open interrupt file
                std::string finterrupt_name = fname_snp + ".interrupt." + my_rank_str;
                std::string finterrupt_tmp = makeTmpPath(finterrupt_name);
                // Transactional tmp files are per-window staging buffers; always truncate.
                hard_manager.ar_manager.interaction.fout_interrupt.open(finterrupt_tmp.c_str(), std::ofstream::out);
                hard_manager.ar_manager.interaction.fout_interrupt<<std::setprecision(WRITE_PRECISION);
            }
#endif 
#endif

#ifdef ADJUST_GROUP_PRINT
            // open file for new/end group information
            if (hard_parameters.adjust_group_write_option.value>0) {
                std::string fgroup_name = fname_snp + ".group." + my_rank_str;
                fgroup_name += ".tmp";
                // Transactional tmp files are per-window staging buffers; always truncate.
                const bool append_flag = false;
                const bool binary_flag = (hard_parameters.adjust_group_write_option.value==2);
                hard_manager.h4_manager.group_info_output.setup(fgroup_name, append_flag, binary_flag, WRITE_PRECISION);
            }
#endif
        }

#ifdef HARD_DUMP
        // initial hard_dump 
        const PS::S32 num_thread = PS::Comm::getNumberOfThread();
        hard_dump.initial(num_thread, my_rank, input_parameters.fname_snp.value);
        // gate repeated event dumps (e.g. hard_large_energy) to once per system per output interval
        hard_dump.setEventDumpInterval(input_parameters.dt_snap.value);
#ifdef EXTERNAL_HARD
        hard_dump.center = &hard_manager.center;
#endif        
#endif

        // particle system
        system_soft.initialize();

        // domain decomposition
        system_soft.setAverageTargetNumberOfSampleParticlePerProcess(input_parameters.n_smp_ave.value);
        const PS::F32 coef_ema = 0.2;
        domain_decompose_weight=1.0;
        dinfo.initialize(coef_ema);

        if(pos_domain==NULL) {
            pos_domain = new PS::F64ort[n_proc];
            for(PS::S32 i=0; i<n_proc; i++) pos_domain[i] = dinfo.getPosDomain(i);
        }

        // tree for neighbor search
        tree_nb.initialize(input_parameters.n_glb.value, input_parameters.theta.value, input_parameters.tree_nleaf_limit.value, input_parameters.tree_ngroup_limit.value);

        // tree for force
        PS::S64 n_tree_init = input_parameters.n_glb.value + input_parameters.n_bin.value;
        tree_soft.initialize(n_tree_init, input_parameters.theta.value, input_parameters.tree_nleaf_limit.value, input_parameters.tree_ngroup_limit.value);

        // initial search cluster
        search_cluster.initialize();

        return read_flag;
    }
    
    //! reading data set from file, filename is given by readParameters
    void readDataFromFile() {
        assert(read_parameters_flag);
        if(input_parameters.fname_inp.value=="__NONE__") {
            std::cerr<<"Error: the input data filename is not provided, make sure your options have the correct format."<<std::endl;
            abort();
        }

        PS::S32 data_format = input_parameters.data_format.value;
        auto* data_filename = input_parameters.fname_inp.value.c_str();
                
        if(data_format==1||data_format==2||data_format==4)
            system_soft.readParticleAscii(data_filename, file_header);
        else
            system_soft.readParticleBinary(data_filename, file_header);
        PS::Comm::broadcast(&file_header, 1, 0);
        PS::S64 n_glb = system_soft.getNumberOfParticleGlobal();
        PS::S64 n_loc = system_soft.getNumberOfParticleLocal();

        if(input_parameters.print_flag) {
            std::cout<<std::setprecision(WRITE_PRECISION);
            std::cout<<"----- Reading file: "<<data_filename<<" -----"<<std::endl
                     <<"Number of particles = "<<n_glb<<std::endl
                     <<"Time = "<<file_header.time<<std::endl;
        }

        stat.time = file_header.time;
        stat.n_real_glb = stat.n_all_glb = n_glb;
        stat.n_real_loc = stat.n_all_loc = n_loc;
#ifdef RECORD_CM_IN_HEADER
        PS::F64 mass = 0.0;
        for (int i=0; i<n_loc; i++) mass += system_soft[i].mass;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        stat.pcm.mass = PS::Comm::getSum(mass);
#else        
        stat.pcm.mass = mass;
#endif
        stat.pcm.pos = file_header.pos_offset;
        stat.pcm.vel = file_header.vel_offset;
        stat.pcm.is_center_shift_flag = true;
#endif        

        input_parameters.n_glb.value = n_glb;

        read_data_flag = true;
    }

    //! reading data from particle array
    /*!
      @param[in] _n_partcle: number of particles
      @param[in] _particle_array
     */
    template <class Tptcl>
    void readDataFromArray(PS::S64 _n_partcle, Tptcl* _particle) {
        assert(read_parameters_flag);

        PS::S64 n_glb = _n_partcle;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        PS::S64 n_loc = n_glb / n_proc; 
        if( n_glb % n_proc > my_rank) n_loc++;
        PS::S64 i_h = n_glb/n_proc*my_rank;
        if( n_glb % n_proc  > my_rank) i_h += my_rank;
        else i_h += n_glb % n_proc;
#else
        PS::S64 n_loc = n_glb;
        PS::S64 i_h = 0;
#endif

        system_soft.setNumberOfParticleLocal(n_loc);
        for(PS::S32 i=0; i<n_loc; i++){
            int k = i_h+i;
            system_soft[i].mass  = _particle[k].getMass();
            system_soft[i].pos.x = _particle[k].getPos()[0];
            system_soft[i].pos.y = _particle[k].getPos()[1];
            system_soft[i].pos.z = _particle[k].getPos()[2];
            system_soft[i].vel.x = _particle[k].getVel()[0];
            system_soft[i].vel.y = _particle[k].getVel()[1];
            system_soft[i].vel.z = _particle[k].getVel()[2];
            system_soft[i].id = i_h+i+1;
            system_soft[i].group_data.artificial.setParticleTypeToSingle();
        }

        file_header.nfile = 0;
        file_header.n_body = n_glb;
        file_header.time = 0.0;

        stat.time = 0.0;
        stat.n_real_glb = stat.n_all_glb = n_glb;
        stat.n_real_loc = stat.n_all_loc = n_loc;
#ifdef RECORD_CM_IN_HEADER
        stat.calcAndShiftCenterOfMass(&system_soft[0], n_loc, 3, true);
        file_header.pos_offset = stat.pcm.pos;
        file_header.vel_offset = stat.pcm.vel;
#endif
        input_parameters.n_glb.value = n_glb;

        read_data_flag = true;
    }

    //! reading data from particle array
    /*!
      @param[in] _n_partcle: number of particles
      @param[in] _mass: mass array
      @param[in] _x: position x array
      @param[in] _y: position y array
      @param[in] _z: position z array
      @param[in] _vx: position vx array
      @param[in] _vy: position vy array
      @param[in] _vz: position vz array
      @param[in] _id: id of particles (if provided, must >0)
     */
    void readDataFromArray(PS::S64 _n_partcle, PS::F64* _mass, PS::F64* _x, PS::F64* _y, PS::F64* _z, PS::F64* _vx, PS::F64* _vy, PS::F64* _vz, PS::S64* _id=NULL) {
        assert(read_parameters_flag);

        PS::S64 n_glb = _n_partcle;
#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
        PS::S64 n_loc = n_glb / n_proc; 
        if( n_glb % n_proc > my_rank) n_loc++;
        PS::S64 i_h = n_glb/n_proc*my_rank;
        if( n_glb % n_proc  > my_rank) i_h += my_rank;
        else i_h += n_glb % n_proc;
#else
        PS::S64 n_loc = n_glb;
        PS::S64 i_h = 0;
#endif

        system_soft.setNumberOfParticleLocal(n_loc);
        if (_id!=NULL) {
            for(PS::S32 i=0; i<n_loc; i++){
                system_soft[i].mass = _mass[i_h+i];
                system_soft[i].pos.x = _x[i_h+i];
                system_soft[i].pos.y = _y[i_h+i];
                system_soft[i].pos.z = _z[i_h+i];
                system_soft[i].vel.x = _vx[i_h+i];
                system_soft[i].vel.y = _vy[i_h+i];
                system_soft[i].vel.z = _vz[i_h+i];
                system_soft[i].id = _id[i_h+i];
                system_soft[i].group_data.artificial.setParticleTypeToSingle();
                assert(_id[i_h+i]>0);
            }
        }
        else {
            for(PS::S32 i=0; i<n_loc; i++){
                system_soft[i].mass = _mass[i_h+i];
                system_soft[i].pos.x = _x[i_h+i];
                system_soft[i].pos.y = _y[i_h+i];
                system_soft[i].pos.z = _z[i_h+i];
                system_soft[i].vel.x = _vx[i_h+i];
                system_soft[i].vel.y = _vy[i_h+i];
                system_soft[i].vel.z = _vz[i_h+i];
                system_soft[i].id = i_h+i+1;
                system_soft[i].group_data.artificial.setParticleTypeToSingle();
            }
        }
        file_header.nfile = 0;
        file_header.n_body = n_glb;
        file_header.time = 0.0;

        stat.time = 0.0;
        stat.n_real_glb = stat.n_all_glb = n_glb;
        stat.n_real_loc = stat.n_all_loc = n_loc;
#ifdef RECORD_CM_IN_HEADER
        stat.calcAndShiftCenterOfMass(&system_soft[0], n_loc, 3, true);

        file_header.pos_offset = stat.pcm.pos;
        file_header.vel_offset = stat.pcm.vel;
#endif

        input_parameters.n_glb.value = n_glb;

        read_data_flag = true;
    }

    //! generate data from plummer model
    void generatePlummer() {
        // ensure parameters are used
        assert(read_parameters_flag);

        PS::S64 n_glb = input_parameters.n_glb.value;
        assert(n_glb>0);

        PS::S64 n_loc = n_glb / n_proc; 
        if( n_glb % n_proc > my_rank) n_loc++;
        system_soft.setNumberOfParticleLocal(n_loc);

        PS::F64 * mass;
        PS::F64vec * pos;
        PS::F64vec * vel;

        const PS::F64 m_tot = 1.0;
        const PS::F64 eng = -0.25;

        ParticleDistributionGenerator::makePlummerModel(m_tot, n_glb, n_loc, mass, pos, vel, eng);

        PS::S64 i_h = n_glb/n_proc*my_rank;
        if( n_glb % n_proc  > my_rank) i_h += my_rank;
        else i_h += n_glb % n_proc;
        for(PS::S32 i=0; i<n_loc; i++){
            system_soft[i].mass = mass[i];
            system_soft[i].pos = pos[i];
            system_soft[i].vel = vel[i];
            system_soft[i].id = i_h + i + 1;
#ifdef STELLAR_EVOLUTION
            system_soft[i].radius = 0.0;
            system_soft[i].dm = 0.0;
            system_soft[i].time_record = 0.0;
            system_soft[i].time_interrupt = 0.0;
            system_soft[i].binary_state = 0;
#ifdef BSE_BASE
            system_soft[i].star.initial(mass[i]*bse_parameters.mscale.value);
#endif
#endif
            system_soft[i].group_data.artificial.setParticleTypeToSingle();
        }

        file_header.nfile = 0;
        file_header.n_body = n_glb;
        file_header.time = 0.0;

        stat.time = 0.0;
        stat.n_real_glb = stat.n_all_glb = n_glb;
        stat.n_real_loc = stat.n_all_loc = n_loc;

#ifdef RECORD_CM_IN_HEADER
        stat.calcAndShiftCenterOfMass(&system_soft[0], n_loc, 1, true);
        file_header.pos_offset = stat.pcm.pos;
        file_header.vel_offset = stat.pcm.vel;
#endif

        read_data_flag = true;

        delete [] mass;
        delete [] pos;
        delete [] vel;
    }

    //! create kepler disk
    /*! No center sun is set, suppressed 
     */
    void generateKeplerDisk(const PS::F64 ax_in, // [AU]
                            const PS::F64 ax_out, // [AU]
                            const PS::F64 ecc_rms, // normalized
                            const PS::F64 inc_rms, // normalized
                            const PS::F64 dens = 10.0, // [g/cm^2]
                            const PS::F64 mass_sun = 1.0, //[m_sun]
                            const double a_ice = 0.0,
                            const double f_ice = 1.0,
                            const double power = -1.5,
                            const PS::S32 seed = 0) {
        
        // ensure parameters are used
        assert(read_parameters_flag);

        PS::S64 n_glb = input_parameters.n_glb.value;
        assert(n_glb>0);

        PS::S64 n_loc = n_glb / n_proc; 
        if( n_glb % n_proc > my_rank) n_loc++;
        system_soft.setNumberOfParticleLocal(n_loc);

        PS::F64 * mass;
        PS::F64vec * pos;
        PS::F64vec * vel;

        PS::F64 mass_planet_glb;
        ParticleDistributionGenerator::makeKeplerDisk(mass_planet_glb, mass, pos, vel, n_glb, n_loc,
                                                      ax_in, ax_out, ecc_rms, inc_rms, dens, mass_sun, a_ice, f_ice, power, seed);

        PS::S64 i_h = n_glb/n_proc*my_rank;
        if( n_glb % n_proc  > my_rank) i_h += my_rank;
        else i_h += n_glb % n_proc;
        for(PS::S32 i=0; i<n_loc; i++){
            system_soft[i].mass = mass[i];
            system_soft[i].pos = pos[i];
            system_soft[i].vel = vel[i];
            system_soft[i].id = i_h + i + 1;
            system_soft[i].group_data.artificial.setParticleTypeToSingle();
        }

        file_header.nfile = 0;
        stat.time = file_header.time = 0.0;
        file_header.n_body = n_glb;

        stat.n_real_glb = stat.n_all_glb = n_glb;
        stat.n_real_loc = stat.n_all_loc = n_loc;

#ifdef RECORD_CM_IN_HEADER
        stat.calcAndShiftCenterOfMass(&system_soft[0], n_loc, 1, true);
        file_header.pos_offset = stat.pcm.pos;
        file_header.vel_offset = stat.pcm.vel;
#endif

        read_data_flag = true;

        delete [] mass;
        delete [] pos;
        delete [] vel;
    }

    //! initial the system parameters
    void initialParameters() {
        // ensure data is read
        assert(read_data_flag);
        assert(stat.n_real_glb>0);

        // packed container (-w 4): the restart snapshot header is valid only
        // here (recovery ran in readParameters, before readDataFromFile)
        if (input_parameters.write_style.value==4 && my_rank==0
            && pack_state_recovered && pack_idx_last_nfile > file_header.nfile) {
            std::cerr<<"Warning! the packed snapshot index "<<input_parameters.fname_snp.value<<".pack.idx carries records beyond the restart snapshot (index nfile "<<pack_idx_last_nfile
                     <<" at time "<<pack_idx_last_time<<" > restart nfile "<<file_header.nfile<<"); the trailing packed records are stale.\n"
                     <<"         Trim the container before restarting: petar.pack trim "<<input_parameters.fname_snp.value<<" -t <restart time>\n";
        }

        bool print_flag = input_parameters.print_flag;
        int write_style = input_parameters.write_style.value;
        std::cout<<std::setprecision(WRITE_PRECISION);

        // units
        if (input_parameters.unit_set.value==1) {
            input_parameters.gravitational_constant.value = G_ASTRO;
            hard_parameters.gravitational_constant.value = G_ASTRO;
#ifdef EXTERNAL_HARD
            external_hard_parameters.setGravitationalConstant(G_ASTRO);
#endif
#ifdef BSE_BASE
            bse_parameters.tscale.value = 1.0; // Myr
            bse_parameters.rscale.value = PC_TO_RSUN;
            bse_parameters.mscale.value = 1.0; // Msun
            bse_parameters.vscale.value = PCMYR_TO_KMS;
#endif
#ifdef AGAMA
            agama_parameters.rscale.value = 0.001; // kpc
            agama_parameters.vscale.value = PCMYR_TO_KMS;
#endif
#ifdef HERMITE_PN
            hard_parameters.speed_of_light.value = SPEED_OF_LIGHT;
#endif
#ifdef SDAR_PN
            hard_parameters.speed_of_light.value = SPEED_OF_LIGHT;
#endif
            if(print_flag) {
                std::cout<<"----- Unit set 1: Msun, pc, Myr -----\n"
                         <<"gravitational_constant = "<<input_parameters.gravitational_constant.value<<" pc^3/(Msun*Myr^2)\n";
#ifdef BSE_BASE
                std::cout<<"----- Unit conversion for BSE ----- \n"
                         <<" tscale = "<<bse_parameters.tscale.value<<"  Myr / Myr\n"
                         <<" mscale = "<<bse_parameters.mscale.value<<"  Msun / Msun\n"
                         <<" rscale = "<<bse_parameters.rscale.value<<"  Rsun / pc\n"
                         <<" vscale = "<<bse_parameters.vscale.value<<"  [km/s] / [pc/Myr]\n";
#endif
#ifdef AGAMA
                std::cout<<"----- Unit conversion for Agama ----- \n"
                         <<" rscale = "<<agama_parameters.rscale.value<<"  kpc / pc\n"
                         <<" vscale = "<<agama_parameters.vscale.value<<"  [km/s] / [pc/Myr]\n";
#endif
#ifdef HERMITE_PN
                std::cout<<"----- Unit for Post Newtonian -----\n"
                         <<" speed of light = "<<hard_parameters.speed_of_light.value<<" pc/Myr\n";
#endif
#ifdef SDAR_PN
                std::cout<<"----- Unit for Post Newtonian -----\n"
                         <<" speed of light = "<<hard_parameters.speed_of_light.value<<" pc/Myr\n";
#endif

            }
//#ifdef GALPY
//            galpy_parameters.setStdUnit(print_flag);
//#endif

        }

        // calculate system parameters
        PS::F64 r_in, mass_average, vel_disp;// mass_max, vel_max;
        PS::F64& r_out = input_parameters.r_out.value;
        PS::F64& r_search_min = input_parameters.r_search_min.value;
        PS::F64& dt_soft = input_parameters.dt_soft.value;
        PS::F64& dt_snap = input_parameters.dt_snap.value;
        PS::F64& r_search_vel_factor =  input_parameters.r_search_vel_factor.value;
        PS::F64& r_in_over_out =  input_parameters.r_in_over_out.value;
        PS::S64& n_bin         =  input_parameters.n_bin.value;
        PS::F64& G             =  input_parameters.gravitational_constant.value;
        PS::F64& dt_soft_kepler_nstep = input_parameters.dt_soft_kepler_nstep.value;
        PS::F64& dt_soft_sigma_factor = input_parameters.dt_soft_sigma_factor.value;

        // local particle number
        const PS::S64 n_loc = system_soft.getNumberOfParticleLocal();

        // local c.m velocity
        PS::F64vec vel_cm_loc = 0.0;
        // local c.m. pos
        PS::F64vec pos_cm_loc = 0.0;
        // local c.m. mass
        PS::F64 mass_cm_loc = 0.0;
        // local maximum mass
        //PS::F64 mass_max_loc = 0.0;
        // box size
        //PS::F64 rmax=0.0;

        for(PS::S64 i=0; i<n_loc; i++){
#ifdef DISK_STAR_MERGER
            if (system_soft[i].star.getType()==StarType::smbh) {
                // SMBH particle, skip
                continue;
            }
#endif
            PS::F64 mi = system_soft[i].mass;
            PS::F64vec vi = system_soft[i].vel;
            PS::F64vec ri = system_soft[i].pos;

#ifdef PETAR_DEBUG
            assert(mi>0);
#endif
            mass_cm_loc += mi;
            vel_cm_loc += mi * vi;
            pos_cm_loc += mi * ri;
            //PS::F64 r2 = ri*ri;
            //rmax = std::max(r2,rmax);
            //mass_max_loc = std::max(mi, mass_max_loc);
        }
        //rmax = std::sqrt(rmax);
        //PS::F64 rmax_glb = PS::Comm::getMaxValue(rmax);

        // global c.m. parameters
        PS::F64    mass_cm_glb = PS::Comm::getSum(mass_cm_loc);
        //mass_max = PS::Comm::getMaxValue(mass_max_loc);
        PS::F64vec pos_cm_glb  = PS::Comm::getSum(pos_cm_loc);
        PS::F64vec vel_cm_glb  = PS::Comm::getSum(vel_cm_loc);
        pos_cm_glb /= mass_cm_glb;
        vel_cm_glb /= mass_cm_glb;

        //PS::F64 rmin_glb = std::sqrt(pos_cm_glb*pos_cm_glb);

        // local velocity square
        PS::F64 vel_sq_loc = 0.0;
        PS::S64 n_vel_loc_count = 0;

        // single particle starting index
        PS::S64 single_start_index = 0;
        const PS::S64 bin_last_id = 2*n_bin;
        if (system_soft[0].id<bin_last_id) {
            single_start_index = std::min(bin_last_id - system_soft[0].id + 1,n_loc);
            if(single_start_index%2!=0) single_start_index--;
        }
        // binary particle starting index
        const PS::S64 binary_start_index = (system_soft[0].id%2==0)?1:0;

        // calculate velocity dispersion
        for (PS::S64 i=binary_start_index; i<single_start_index; i+=2) {
            PS::F64 m1 = system_soft[i].mass;
            PS::F64 m2 = system_soft[i+1].mass;
            PS::F64vec dv = (m1*system_soft[i].vel + m2*system_soft[i+1].vel)/(m1+m2) - vel_cm_glb;
            vel_sq_loc += dv * dv;
            n_vel_loc_count++;
        }
    
        if (single_start_index <n_loc) 
            for (PS::S64 i=single_start_index; i<n_loc; i++){
                PS::F64vec dv = system_soft[i].vel - vel_cm_glb;
                vel_sq_loc += dv * dv;
                n_vel_loc_count++;
            }

        const PS::S64    n_vel_glb_count= PS::Comm::getSum(n_vel_loc_count);
        const PS::S64    n_glb          = PS::Comm::getSum(n_loc);
        const PS::F64    vel_sq_glb     = PS::Comm::getSum(vel_sq_loc);
        vel_disp   = sqrt(vel_sq_glb / 3.0 / (PS::F64)n_vel_glb_count);

        PS::F64 mass_average_glb = mass_cm_glb/(PS::F64)n_glb;
        mass_average = mass_average_glb;

        // -----------------------------------------------------------------
        // Mutual re-determination of dt_soft (-s) and r_out (-r) on restart
        //
        // At the initial startup, when only one of them is explicitly given,
        // the other is automatically determined from it (see the derivation
        // below). The parameter file (-p) stores the resolved pair from the
        // previous run, thus at restart giving only one of -s/-r leaves the
        // stored value of the other stale. Here the stale one is reset to
        // the auto-determination sentinel (0) unless it is also explicitly
        // given, so that the derivation below reproduces the initial-startup
        // behaviour. Sentinel inputs (-s 0 / -r 0) are derivation requests,
        // not sources, and never trigger the cross reset.
        // -----------------------------------------------------------------
        const bool dt_soft_reset_flag = input_parameters.r_out_opt_flag && r_out>0.0
                                        && !input_parameters.dt_soft_opt_flag && dt_soft>0.0;
        if (dt_soft_reset_flag) {
            // -r [>0] given without -s: dt_soft stored in the parameter file was derived from the old r_out and is stale
            if (print_flag)
                std::cout<<"Auto re-determination on restart/update: dt-soft old value "<<dt_soft
                         <<" is ignored and re-determined (outer changeover radius updated).\n";
            dt_soft = 0.0;
        }
        const bool r_out_reset_flag = input_parameters.dt_soft_opt_flag && dt_soft>0.0
                                      && !input_parameters.r_out_opt_flag && r_out>0.0;
        if (r_out_reset_flag) {
            // -s [>0] given without -r: r_out stored in the parameter file was derived from the old dt_soft and is stale
            if (print_flag)
                std::cout<<"Auto re-determination on restart/update: r-out old value "<<r_out
                         <<" is ignored and re-determined (tree step updated).\n";
            r_out = 0.0;
            // r_in/r_out change: particle changeover radii must be updated below
            input_parameters.update_changeover_flag = true;
        }

        // flag to check whether r_ous is already defined
        bool r_out_flag = (r_out>0);
        // flag to check whether dt_soft is already defined
        bool dt_soft_flag = (dt_soft>0);

        if (dt_soft_flag) {
            // if dt_soft is defined, regularize it
            dt_soft = regularTimeStep(dt_soft);
        }
        else {
            // if dt_soft is not defined, check whether r_out is defined    
            if (r_out_flag) {
                // if r_out is already defined, calculate r_in based on r_in_over_out
                r_in = r_out * r_in_over_out;
                // calculate dt_soft from r_in 
                if (dt_soft_sigma_factor>0)  
                    dt_soft = regularTimeStep(dt_soft_sigma_factor * r_in / (std::sqrt(3)*vel_disp));
                else 
                    dt_soft = regularTimeStep(COMM::Binary::semiToPeriod(r_in, 2.0*mass_average, G)/dt_soft_kepler_nstep);
            }
            else {
                // if tree time step is not defined, calculate tree time step by 2.6e-4 GM/sigma(3D)^3 = 5e-5 GM/sigma(1D)^3
                if (n_glb==1) {
                    if (print_flag) std::cout<<"In one particle case, tree time step is finishing - starting time\n";
                    dt_soft = input_parameters.time_end.value - stat.time;
                }
                else {
                    dt_soft = regularTimeStep(5e-5 * G * mass_cm_glb / (vel_disp*vel_disp*vel_disp));
                }
            }
        }

        // calculate r_out based on virial radius scaled with (N)^(1/3), calculate r_in by r_in_over_out
        /*  if (n_glb>1) {
                r_out = std::min(0.1*G*mass_cm_glb/(std::pow(n_glb,1.0/3.0)) / (3*vel_disp*vel_disp), 3.0*(rmax_glb-rmin_glb));
                r_in = r_out * r_in_over_out;
            }
        */    

        if (r_out_flag && dt_soft_flag) {
            // if both r_out and dt_soft are defined, do not adjust r_out and calculate r_in by r_in_over_out
            r_in = r_out * r_in_over_out;
        }
        else {
            // calculate r_in and r_out based on dt_soft
            if (n_glb==1) {
                // give two small values, no meaning at all
                r_out = 1e-16;
                r_in = r_out*r_in_over_out;
                if (print_flag) std::cout<<"In one particle case, changeover radius is set to a small value\n";
            }
            else {
                if (dt_soft_sigma_factor>0) {
                    r_in = dt_soft*std::sqrt(3)*vel_disp/dt_soft_sigma_factor;
                    r_out = r_in / r_in_over_out;		      
                }
                else {
                    r_in = COMM::Binary::periodToSemi(dt_soft*dt_soft_kepler_nstep, 2.0*mass_average, G);
                    r_out = r_in / r_in_over_out;
                    // r_out = 10.0*dt_soft*vel_disp;
                    //r_in = r_out * r_in_over_out;
                }
            }
        }

        // -----------------------------------------------------------------
        // Automatic re-determination of dependent parameters on restart/update
        //
        // The parameter file (-p) stores the resolved (auto-determined) values
        // of the dt/radius parameters from the previous run. When the primary
        // options (-s: tree step; -r/--r-ratio: changeover radii) are
        // explicitly given in the current command line, the stored dependent
        // values become stale (e.g. a stale hermite-dt-max larger than the new
        // half tree step can make the hard integrator miss time interrupts and
        // crash). Here they are reset to the auto-determination sentinels
        // (unless they are also explicitly given in the current command line),
        // so that they are re-determined with the new inputs below and in
        // HardManager::initial() exactly as in the initial startup.
        // When the stored values already equal the sentinels (fresh start or
        // explicit sentinel options such as '--r-search-min 0'), the reset is
        // a no-op; values 0 that switch off a feature (e.g. r-search-group 0)
        // are never reset.
        // -----------------------------------------------------------------
        if (input_parameters.update_rsearch_flag && !input_parameters.r_search_min_opt_flag && r_search_min>0.0) {
            // -s/-r/--r-search-vel-factor given: r-search-min stored in the parameter file is stale
            if (print_flag)
                std::cout<<"Auto re-determination on restart/update: r-search-min old value "<<r_search_min
                         <<" is ignored and re-determined (tree step or changeover radii updated).\n";
            r_search_min = 0.0;
        }
        {
            // group radii depend on the changeover radii (and the sigma-based safety factor)
            const bool group_radius_update_flag = input_parameters.update_changeover_flag || hard_parameters.r_search_group_safety_opt_flag;
            if (group_radius_update_flag && !hard_parameters.r_search_group_opt_flag && hard_parameters.r_search_group.value>0.0) {
                if (print_flag)
                    std::cout<<"Auto re-determination on restart/update: r-search-group old value "<<hard_parameters.r_search_group.value
                             <<" is ignored and re-determined (changeover radii or group search criterion updated).\n";
                hard_parameters.r_search_group.value = -1.0;
            }
            if (group_radius_update_flag && !hard_parameters.r_group_opt_flag && hard_parameters.r_group.value>0.0) {
                if (print_flag)
                    std::cout<<"Auto re-determination on restart/update: r-group old value "<<hard_parameters.r_group.value
                             <<" is ignored and re-determined (changeover radii or group search criterion updated).\n";
                hard_parameters.r_group.value = -1.0;
            }
            // hermite-acc-offset-sq depends on r_out only, thus it is reset when -r is given
            // or when r_out is re-determined due to -s given without -r
            if ((input_parameters.r_out_opt_flag || r_out_reset_flag) && !hard_parameters.acc_offset_sq_opt_flag && hard_parameters.acc_offset_sq.value>0.0) {
                if (print_flag)
                    std::cout<<"Auto re-determination on restart/update: hermite-acc-offset-sq old value "<<hard_parameters.acc_offset_sq.value
                             <<" is ignored and re-determined (changeover radii updated).\n";
                hard_parameters.acc_offset_sq.value = -1.0;
            }
        }
        if ((input_parameters.dt_soft_opt_flag || dt_soft_reset_flag) && !hard_parameters.dt_max_hermite_opt_flag && hard_parameters.dt_max_hermite.value>0.0) {
            // -s given (or dt_soft re-determined due to -r): hermite-dt-max stored in the parameter file was derived from the old tree step and is stale
            if (print_flag)
                std::cout<<"Auto re-determination on restart/update: hermite-dt-max old value "<<hard_parameters.dt_max_hermite.value
                         <<" is ignored and re-determined (tree step updated).\n";
            hard_parameters.dt_max_hermite.value = 0.0;
        }

        // if r_search_min is not defined, calculate by r_search_vel_factor*velocity_dispersion*tree_time_step + r_out
        if (r_search_min==0.0) r_search_min = std::max(r_search_vel_factor*vel_disp*dt_soft + r_out, 1.2*r_out);
        // if r_search_max is not defined, calcualte by 5*r_out
//        if (r_search_max==0.0) r_search_max = 5*r_out;
        // calculate v_max based on r_search_max, tree time step and r_search_vel_factor
        //vel_max = (r_search_max - r_out) / dt_soft / r_search_vel_factor;

        // regularize output time to be integer times of dt_soft.
        // Use floor in floating-point space to avoid 32-bit integer overflow
        // when dt_soft is very small (dt_snap/dt_soft can exceed INT_MAX).
        if (dt_snap<dt_soft) {
            dt_snap = dt_soft;
        }
        else {
            const PS::F64 snap_ratio = std::floor(dt_snap/dt_soft);
            dt_snap = std::max(snap_ratio, PS::F64(1.0))*dt_soft;
        }

        EPISoft::eps   = hard_parameters.eps.value;
        EPISoft::r_out = r_out;
        ForceSoft::grav_const = hard_parameters.gravitational_constant.value;
        Ptcl::search_factor = r_search_vel_factor;
        Ptcl::r_search_min = r_search_min;
        Ptcl::mean_mass_inv = 1.0/mass_average;
        //Ptcl::vel_cm = vel_cm_glb;
        escaper.r_escape_sq = input_parameters.r_escape.value*input_parameters.r_escape.value;
        escaper.check_energy_flag = (input_parameters.r_escape.value>=0);

        if(print_flag) {
        // set print format
            std::cout<<"----- Parameter list: -----\n";
            std::cout<<" Average mass                      = "<<mass_average   <<std::endl
                     <<" Mean inner changeover radius      = "<<r_in           <<std::endl
                     <<" Mean outer changeover radius      = "<<r_out          <<std::endl
                     <<" Minimum neighbor searching radius = "<<r_search_min   <<std::endl
                     <<" Velocity dispersion (1D)          = "<<vel_disp       <<std::endl
                     <<" Tree time step                    = "<<dt_soft        <<std::endl
                     <<" Output time step                  = "<<dt_snap        <<std::endl;
        }

        // check restart
        bool restart_flag = file_header.nfile; // nfile = 0 is assumed as initial data file

        // set id_offset
#ifdef PETAR_DEBUG
        assert(stat.n_real_glb == input_parameters.n_glb.value);
        assert(stat.n_real_glb == system_soft.getNumberOfParticleGlobal());
#endif
        PS::S64& id_offset = hard_parameters.id_offset.value;
        id_offset = id_offset==-1 ? stat.n_real_glb+1 : id_offset;

        // initial particles paramters
        if (!restart_flag) {
#pragma omp parallel for
            for (PS::S32 i=0; i<stat.n_real_loc; i++) {
                // ID safety check 
                PS::S64 id = system_soft[i].id;
                assert(id_offset>id);
                assert(id>0);

                // set changeover 
                PS::F64 m_fac = system_soft[i].mass*Ptcl::mean_mass_inv;
                system_soft[i].changeover.setR(m_fac, r_in, r_out);

                // calculate r_search for particles, for binary, r_search depend on vel_disp
                if(id<=2*n_bin) system_soft[i].r_search = std::max(r_search_min,vel_disp*dt_soft*r_search_vel_factor + system_soft[i].changeover.getRout());
                else system_soft[i].calcRSearch(dt_soft);

                auto& pi_cm = system_soft[i].group_data.cm;
                pi_cm.mass = pi_cm.vel.x = pi_cm.vel.y = pi_cm.vel.z = 0.0;
            }
        }
        else {
            // clear up group_data.cm to avoid issue in search neighbor; update changeover and r_search
#pragma omp parallel for
            for (PS::S32 i=0; i<stat.n_real_loc; i++) {
                auto& pi_cm = system_soft[i].group_data.cm;

                // update changeover
                if (input_parameters.update_changeover_flag) {
                    PS::F64 m_fac = system_soft[i].mass*Ptcl::mean_mass_inv;
                    system_soft[i].changeover.setR(m_fac, r_in, r_out);
                }

                // update research
                if (input_parameters.update_rsearch_flag) {
                    if (pi_cm.mass!=0.0) {
//#ifdef GROUP_DATA_WRITE_ARTIFICIAL
                        system_soft[i].r_search = std::max(r_search_min, vel_disp*dt_soft*r_search_vel_factor + system_soft[i].changeover.getRout());
// not correct, when data is dumped, it is not cm information but artificial particle data
//#else
//                        PS::F64 vcm = std::sqrt(pi_cm.vel*pi_cm.vel);
//                        system_soft[i].r_search = std::max(r_search_min,vcm*dt_soft*r_search_vel_factor + system_soft[i].changeover.getRout());
//#endif
                    }
                    else system_soft[i].calcRSearch(dt_soft);
                }

                // a restart snapshot may contain mass-0 (vanished, pending-removal)
                // particles: keep their 'unused' marker so that the first
                // removeParticles() of the new run removes them
                if (system_soft[i].mass>0.0)
                    pi_cm.mass = pi_cm.vel.x = pi_cm.vel.y = pi_cm.vel.z = 0.0;
            }
#ifdef RECORD_CM_IN_HEADER
            stat.calcAndShiftCenterOfMass(&system_soft[0], stat.n_real_loc);
#else
            stat.calcCenterOfMass(&system_soft[0], stat.n_real_loc);
#endif
            //Ptcl::vel_cm = stat.pcm.vel;

#if (defined BSE_BASE) || defined(DISK_STAR_MERGER)
            // set randseeds filename to read later
            std::string &data_filename = input_parameters.fname_inp.value;
            rand_parameters.seedfile.value = data_filename + ".randseeds";
#endif
        }

#ifdef GALPY
        std::string galpy_conf_filename = input_parameters.fname_inp.value+".galpy";
        galpy_manager.initial(galpy_parameters, stat.time, galpy_conf_filename, restart_flag, print_flag);
#endif
#ifdef AGAMA
        agama_manager.initial(agama_parameters, stat.time, print_flag);
#endif

        // initial tree step manager
        dt_manager.setStep(input_parameters.dt_soft.value);
        dt_manager.setKDKMode();

        // notice the maximum step depending on step mode, KDKDK2 and KDKDK4 should be half step
        PS::F64 dt_max_hermite = dt_manager.getDtDriftOneStep();

#if (defined(BSE_BASE) || defined(DISK_STAR_MERGER))      
        // initial random seeds
        rand_manager.initialAll(rand_parameters, my_rank);
        rand_manager.printRandSeeds(std::cout);
#endif

#ifdef BSE_BASE
        hard_manager.initial(hard_parameters, bse_parameters, stat, write_style, print_flag, mass_average, vel_disp, r_out, input_parameters.r_in_over_out.value, dt_max_hermite);

        // initial stellar evolution for each star
        if (!restart_flag) {
#pragma omp parallel for
            for (PS::S32 i=0; i<stat.n_real_loc; i++) {
                auto& pi = system_soft[i];
                hard_manager.ar_manager.interaction.modifyOneParticle(pi, stat.time, stat.time);
            }
        }
#elif DISK_STAR_MERGER
        hard_manager.initial(hard_parameters, disk_star_merger_parameters, stat, write_style, print_flag, mass_average, vel_disp, r_out, input_parameters.r_in_over_out.value, dt_max_hermite);
#else
        hard_manager.initial(hard_parameters, stat, write_style, print_flag, mass_average, vel_disp, r_out, input_parameters.r_in_over_out.value, dt_max_hermite);
#endif

#ifdef EXTERNAL_HARD
#ifdef GALPY
        hard_manager.h4_manager.interaction.ext_force.initial(external_hard_parameters, galpy_manager, stat, hard_manager.center, hard_manager.center_id, print_flag);
        hard_dump.galpy_manager = &galpy_manager;
#else
        hard_manager.h4_manager.interaction.ext_force.initial(external_hard_parameters, stat.time, hard_manager.center, hard_manager.center_id, print_flag);
#endif
        hard_manager.ar_manager.interaction.ext_force = &hard_manager.h4_manager.interaction.ext_force;
#endif

        // check consistence of paramters
        input_parameters.checkParams();
        hard_manager.checkParams();

        // initial hard class and parameters
        system_hard_one_cluster.manager = &hard_manager;
        system_hard_one_cluster.setTimeOrigin(stat.time);

        system_hard_isolated.manager = &hard_manager;
        system_hard_isolated.setTimeOrigin(stat.time);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        system_hard_connected.manager = &hard_manager;
        system_hard_connected.setTimeOrigin(stat.time);
#endif

        time_kick = stat.time;

        if(write_style > 0 && my_rank == 0) {

            if (print_flag) std::cout<<"-----  Save parameter files -----"<<std::endl;
            const std::string model_par_prefix = input_parameters.fname_snp.value + ".par";

            // save initial parameters
            input_parameters.writeModelParamsAscii(model_par_prefix);
            // save hard paramters 
            hard_parameters.writeModelParamsAscii(model_par_prefix);
#ifdef BSE_BASE
            // save bse parameters
            bse_parameters.writeModelParamsAscii(model_par_prefix);
#endif
#if (defined BSE_BASE) || defined(DISK_STAR_MERGER)
            // save random seeds parameters
            rand_parameters.writeModelParamsAscii(model_par_prefix);
#endif
#ifdef DISK_STAR_MERGER
            // save disk_star_merger parameters
            disk_star_merger_parameters.writeModelParamsAscii(model_par_prefix);
#endif
#ifdef GALPY
            // save galpy parameters
            galpy_parameters.writeModelParamsAscii(model_par_prefix);
#endif
#ifdef AGAMA
            // save agama parameters
            agama_parameters.writeModelParamsAscii(model_par_prefix);
#endif
#ifdef EXTERNAL_HARD
            // save exthard parameters
            external_hard_parameters.writeModelParamsAscii(model_par_prefix);
#endif
            // save the output-schema sidecar (output-meta/1) for the Python readers;
            // rewritten on restart so a resumed run refreshes it with the current binary
            writeOutputMeta(input_parameters.fname_snp.value,
                            input_parameters.data_format.value,
                            GetVersion(),
                            input_parameters.write_style.value);
        }

        if (print_flag) std::cout<<"-----  Finish parameter initialization -----"<<std::endl;

        initial_parameters_flag = true;
    }

    //! the first initial step to find groups and energy calculation
    void initialStep() {
        assert(initial_parameters_flag);
        if (initial_step_flag) return;

        const bool restart_flag = (file_header.nfile>0);

        assert(checkTimeConsistence());

        // one particle case
        if (stat.n_real_glb==1) {
            Ptcl::group_data_mode = GroupDataMode::artificial;

            if (stat.n_real_loc==1) system_soft[0].clearForce();

            /// force from external potential
            externalForce();

            // initial status and energy
            updateStatus(true);

            if (!restart_flag) {
                // output initial data
                file_header.nfile--; // avoid repeating files
                output();
            }
            else {
                output(false);
            }

#ifdef PROFILE
            clearProfile();
#endif
            initial_step_flag = true;

            return;
        }

        // domain decomposition
        domainDecompose();

        // exchange particles
        exchangeParticle();

        // >1. Tree for neighbor searching 
        /// get neighbor list to tree_nb
        treeNeighborSearch();

        // >2. search clusters
        /// gether clusters information to search_cluster, using tree_nb and velocity criterion (particles status/mass_bk)
        Ptcl::group_data_mode = GroupDataMode::cm;
        searchCluster();

        // >3. find group and create artificial particles
        /// find group and create artificial particles, using search_cluster, save to system_hard and system_soft (particle status/mass_bk updated)
        createGroup(dt_manager.getStep());

        // >4 tree soft force
        /// calculate tree force with linear cutoff, save to system_soft.acc
        treeSoftForce();

        /// force from external potential
        externalForce();

        // >5 correct change over
        /// correct system_soft.acc with changeover, using system_hard and system_soft particles
        treeForceCorrectChangeover();

        // correct force due to the change over update
        correctForceChangeOverUpdate();

        // recover mass
        kickClusterAndRecoverGroupMemberMass(system_soft, system_hard_isolated.getPtcl(), 0);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL
        // connected
        kickClusterAndRecoverGroupMemberMass(system_soft, system_hard_connected.getPtcl(), 0);
        // sending list for connected clusters
        kickSend(system_soft, search_cluster.getAdrSysConnectClusterSend(), 0);
        // send kicked particle from sending list, and receive remote single particle
        search_cluster.SendSinglePtcl(system_soft, system_hard_connected.getPtcl());
#endif

        // update global particle system due to kick
        writeBackHardParticles();

        // initial status and energy
        updateStatus(true);

        if (!restart_flag) {
            // output initial data
            file_header.nfile--; // avoid repeating files
            output();
        }
        else {
            output(false);
        }

        // remove artificial particles
        system_soft.setNumberOfParticleLocal(stat.n_real_loc);

#ifdef CLUSTER_VELOCITY
        calcRsearchAndGetMassBackupAndsetGroupDataToCM();
#endif

#ifdef PROFILE
        clearProfile();
#endif
        initial_step_flag = true;
    }

    //! integrate one particle with modification function
    PS::S32 integrateOneToTime(const PS::F64 _time_break=0.0) {
        // ensure it is initialized
        assert(initial_step_flag);
        assert(stat.n_real_glb==1);

        // check time break
        PS::F64 time_break = _time_break==0.0? input_parameters.time_end.value: std::min(_time_break,input_parameters.time_end.value);
        if (stat.time>=time_break) return 0;

        //PS::F64 dt = std::min(input_parameters.dt_soft.value, time_break-stat.time);
        PS::F64 dt_output = input_parameters.dt_snap.value;
        //bool start_flag=true;

        if (stat.n_real_loc==1) { 
            assert(system_soft.getNumberOfParticleLocal()==1);
            auto& p = system_soft[0];

            while (true) {
#ifdef PROFILE
                profile.total.start();
#endif

                bool interrupt_flag = false;  // for interrupt integration when time reach end
                bool output_flag = false;    // for output snapshot and information

                PS::F64 dt_kick, dt_drift;
                // for initial the system
                if (dt_manager.isNextStart()) {

                    // set step to the begining step
                    dt_kick = dt_manager.getDtStartContinue();
                }
                else {
                    // increase loop counter
                    n_loop++;

                    // for next kick-drift pair
                    dt_manager.nextContinue();
                    
                    if (dt_manager.isNextEndPossible()) {

                        // output step, get last kick step
                        output_flag = (fmod(stat.time, dt_output) == 0.0);

                        // check interruption
                        interrupt_flag = (stat.time>=time_break);

                        if (output_flag||interrupt_flag) dt_kick = dt_manager.getDtEndContinue();
                        else dt_kick = dt_manager.getDtKickContinue();
                    }
                    else dt_kick = dt_manager.getDtKickContinue();
                }

                // reset total potential
                p.clearForce();

                /// force from external potential and kick
                externalForce();
#ifdef KDKDK_4TH
                bool calc_gradient = (dt_manager.getCountContinue() == 1);
                if (calc_gradient) externalForceGradient();
#endif

#ifdef EXTERNAL_HARD
                /// force from external hard
                if (hard_manager.h4_manager.interaction.ext_force.isEnabled()) {
                    hard_manager.h4_manager.interaction.ext_force.calcAccJerkExternal(&(p.acc[0]), NULL, p, false);
                }
#endif

#ifdef RECORD_CM_IN_HEADER
                stat.calcAndShiftCenterOfMass(&p, stat.n_real_loc);
#endif

                
                //kick 
#ifdef KDKDK_4TH
                if (calc_gradient) 
                    p.vel += dt_kick*(p.acc + 9.0/192.0*dt_kick*dt_kick*p.acorr); 
                else 
                    p.vel += dt_kick*p.acc;
#else
                p.vel += p.acc * dt_kick;
#endif

#ifdef GALPY
                galpy_manager.kickMovePot(dt_kick);
#endif
                time_kick += dt_kick;

                // output information
                if(output_flag) {

                    output_commit_manager.beginWindow(std::string("time=") + std::to_string(stat.time) + ",loop=" + std::to_string(n_loop));
                    registerTransactionalOutputs();
                    updateStatus(false);
                    output();
#ifdef PROFILE
                    // profile
                    profile.total.barrier();
                    PS::Comm::barrier();
                    profile.total.end();

                    printProfile();
                    clearProfile();

                    PS::Comm::barrier();
                    profile.total.start();
#endif
                    closeTransactionalOutputsBeforeCommit();
                    for (PS::S32 rank = 0; rank < n_proc; ++rank) {
                        PS::Comm::barrier();
                        if (my_rank == rank) {
                            assert(output_commit_manager.commitWindow());
                        }
                    }
                    PS::Comm::barrier();
                    reopenTransactionalOutputsAfterCommit();
                }

                // interrupt
                if(interrupt_flag) {
                    assert(checkTimeConsistence());
#ifdef PROFILE
                    profile.total.barrier();
                    PS::Comm::barrier();
                    profile.total.end();
#endif
                    return 0;
                }

                // second kick if output exists 
                if(output_flag) {
                    dt_kick = dt_manager.getDtStartContinue();
                    p.vel += p.acc * dt_kick;
#ifdef GALPY
                    galpy_manager.kickMovePot(dt_kick);
#endif
#ifdef RECORD_CM_IN_HEADER
                    // correct Ptcl:vel_cm
                    correctPtclVelCM(dt_kick);
#endif
                    time_kick += dt_kick;
                }

                // get drift step
                dt_drift = dt_manager.getDtDriftContinue();

#ifdef PETAR_USE_MPFRC
                mprealVec pos_mp(p.pos, p.pos_high);
                pos_mp += p.vel * dt_drift;
                pos_mp.split(p.pos, p.pos_high);
#else
                p.pos += p.vel * dt_drift;
#endif
                // drift cm
                stat.pcm.pos += stat.pcm.vel*dt_drift;

#ifdef GALPY
                galpy_manager.driftMovePot(dt_drift);
#endif

#ifdef STELLAR_EVOLUTION
                PS::F64 mbk = p.mass;
                PS::F64vec vbk = p.vel; //back up velocity in case of change
                hard_manager.ar_manager.interaction.time_interrupt_max = stat.time + dt_drift;
                int modify_flag = hard_manager.ar_manager.interaction.modifyOneParticle(p, stat.time, stat.time + dt_drift);
                if (modify_flag) {
                    auto& v = p.vel;
                    PS::F64 de_kin = 0.5*(p.mass*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]) - mbk*(vbk[0]*vbk[0]+vbk[1]*vbk[1]+vbk[2]*vbk[2]));
#ifdef RECORD_CM_IN_HEADER
                    de_kin += stat.pcm.calcDEKinFrameShift(p.mass, v, mbk, vbk);
#endif
                    stat.energy.de_sd_change_cum += de_kin;
                    stat.energy.de_sd_change_modify_single += de_kin;
                    stat.energy.de_change_cum += de_kin;
                    stat.energy.de_change_modify_single += de_kin;
                    stat.energy.etot_ref += de_kin;
                    stat.energy.etot_sd_ref += de_kin;
                }
                // shift time interrupt in order to get consistent time for stellar evolution in the next drift
                //p.time_record    -= dt;
                //p.time_interrupt -= dt;
#endif
                stat.time += dt_drift;

#ifdef PROFILE
                profile.total.barrier();
                PS::Comm::barrier();
                profile.total.end();

                calcProfile();
#endif
            }
        }
        else {
            PS::F64 dt_tree = dt_manager.getStep();
            while (stat.time  < time_break) {
                stat.time += dt_tree;
                time_kick = stat.time;
            }
        }

        return 0;
    }

    
    //! integrate the system
    /*! @param[in] _time_break: additional breaking time to interrupt the integration, in default (0.0) the system integrate to time_end 
      \return interrupted cluster number
     */
    PS::S32 integrateToTime(const PS::F64 _time_break=0.0) {

        // ensure it is initialized
        assert(initial_step_flag);

        // for one particle case
        if (stat.n_real_glb==1) return integrateOneToTime(_time_break);

        // check time break
        PS::F64 time_break = _time_break==0.0? input_parameters.time_end.value: std::min(_time_break,input_parameters.time_end.value);
        if (stat.time>=time_break) return 0;

        PS::F64 dt_output = input_parameters.dt_snap.value;
        PS::F64 dt_tree = dt_manager.getStep();

        /// Main loop
        while(true) {
#ifdef PROFILE
            profile.total.start();
#endif

#ifdef STELLAR_EVOLUTION
            // correct soft potential energy due to mass change
            correctSoftPotMassChange();
#endif

            if (tree_mklist_flag) {

                // remove artificial and ununsed particles in system_soft.
                removeParticles();

    #ifdef RECORD_CM_IN_HEADER
                // update center
                stat.calcAndShiftCenterOfMass(&system_soft[0], stat.n_real_loc);
    #endif

                // update stat time
                stat.time = system_hard_one_cluster.getTimeOrigin();

                // >9. Domain decomposition
                domainDecompose();

                // >10. exchange particles
                exchangeParticle();

                // >1. Tree for neighbor searching 
                /// get neighbor list to tree_nb
                treeNeighborSearch();

                // >2. search clusters
                /// gether clusters information to search_cluster, using tree_nb and velocity criterion (particles status/mass_bk)
                searchCluster();

                // >3. find group and create artificial particles
                /// find group and create artificial particles, using search_cluster, save to system_hard and system_soft (particle status/mass_bk updated)
                createGroup(dt_tree);
            }

            // >4 tree soft force
            /// calculate tree force with linear cutoff, save to system_soft.acc
            treeSoftForce() ;

            /// force from external potential
            externalForce();

            // >5 correct change over and potential energy due to mass change
            /// correct system_soft.acc with changeover, using system_hard and system_soft particles
            /// substract tidal tensor measure point force
            treeForceCorrectChangeover();

            bool interrupt_flag = false;  // for interrupt integration when time reach end
            bool output_flag = false;    // for output snapshot and information
            //bool dt_mod_flag = false;    // for check whether tree time step need update
            bool changeover_flag = false; // for check whether changeover need update
            bool need_half_step_flag = false; // for  check whether another half step is needed for continuing steps
            PS::F64 dt_kick, dt_drift;

            // for initial the system
            if (dt_manager.isNextStart()) {
                // set step to the begining step
                dt_kick = dt_manager.getDtStartContinue();
                // correct force due to the change over update for starting step
                correctForceChangeOverUpdate();
            }
            else {
                // increase loop counter
                n_loop++;

                // for next kick-drift pair
                dt_manager.nextContinue();

                // check changeover change
                changeover_flag = (system_hard_isolated.getNClusterChangeOverUpdate()>0);

#ifdef PARTICLE_SIMULATOR_MPI_PARALLEL        
                PS::S32 n_changeover_modify_local  = system_hard_connected.getNClusterChangeOverUpdate() + system_hard_isolated.getNClusterChangeOverUpdate();
                PS::S32 n_changeover_modify_global = PS::Comm::getSum(n_changeover_modify_local);
                if (n_changeover_modify_global>0) changeover_flag = true;
#endif

                // check whether output or changeover change are needed (only at the ending step)
                if (dt_manager.isNextEndPossible()) {

                    // adjust tree step
                    //dt_mod_flag = adjustDtTreeReduce(dt_reduce_factor, dt_tree, dt_manager.getStep());
                    //if(dt_mod_flag) dt_kick = dt_manager.getDtEndContinue();

                    // output step, get last kick step
                    output_flag = (fmod(stat.time, dt_output) == 0.0);

                    // check interruption
                    interrupt_flag = (stat.time>=time_break);

                    // set next step to be last
                    if (output_flag||changeover_flag||interrupt_flag) dt_kick = dt_manager.getDtEndContinue();
                    else dt_kick = dt_manager.getDtKickContinue();
                }
                else if (changeover_flag) {
                    need_half_step_flag = true; // next should be half step in continuing steps
                    dt_kick = dt_manager.getHalfDtKickContinue();
                }
                else dt_kick = dt_manager.getDtKickContinue();
            }

#ifdef KDKDK_4TH
            bool calc_gradient = (dt_manager.getCountContinue() == 1);
            // only do correction at middle step
            if (calc_gradient) {
                treeSoftGradient();
                externalForceGradient();
            }
#endif

            // >6. kick 
            kick(dt_kick);

            // >7. write back data
            if(output_flag||interrupt_flag) {
                // update global particle system due to kick
                writeBackHardParticles();
            }

            // output information
            if(output_flag) {
                // update status
                output_commit_manager.beginWindow(std::string("time=") + std::to_string(stat.time) + ",loop=" + std::to_string(n_loop));
                registerTransactionalOutputs();
                updateStatus(false);
                output();

#ifdef PROFILE
                // profile
                profile.total.barrier();
                PS::Comm::barrier();
                profile.total.end();

                printProfile();
                clearProfile();

                PS::Comm::barrier();
                profile.total.start();
#endif
                closeTransactionalOutputsBeforeCommit();
                for (PS::S32 rank = 0; rank < n_proc; ++rank) {
                    PS::Comm::barrier();
                    if (my_rank == rank) {
                        assert(output_commit_manager.commitWindow());
                    }
                }
                PS::Comm::barrier();
                reopenTransactionalOutputsAfterCommit();
            }

            // modify the tree step
            //if(dt_mod_flag) {
            //    dt_manager.setStep(dt_tree/dt_reduce_factor);
            //    if (input_parameters.print_flag) {
            //        std::cout<<"Tree time step change, time = "<<stat.time
            //                 <<"  dt_soft = "<<dt_tree
            //                 <<"  reduce factor = "<<dt_reduce_factor
            //                 <<std::endl;
            //    }
            //}

            // interrupt
            if(interrupt_flag) {
#ifdef CLUSTER_VELOCITY
                calcRsearchAndGetMassBackupAndsetGroupDataToCM();
#endif
                // correct force due to the change over update
                correctForceChangeOverUpdate();

                // need remove artificial particles
                system_soft.setNumberOfParticleLocal(stat.n_real_loc);

                assert(checkTimeConsistence());

#ifdef PROFILE
                profile.total.barrier();
                PS::Comm::barrier();
                profile.total.end();
#endif
                return 0;
            }

            // second kick if output exists or changeover is modified
            //if(dt_mod_flag||output_flag||changeover_flag) {
            if(output_flag||changeover_flag) {

                assert(checkTimeConsistence());

                // determine the next tree time step
                //PS::F64 dt_reduce_factor_org = 1.0;
                //dt_reduce_factor_org = PS::Comm::getMaxValue(dt_reduce_factor_org);
                //dt_reduce_factor = 1.0;
                //while(dt_reduce_factor<dt_reduce_factor_org) dt_reduce_factor *=2.0;

                //update new tree step if reduce factor is changed
                if (need_half_step_flag) dt_kick = dt_manager.getHalfDtKickContinue();
                else dt_kick = dt_manager.getDtStartContinue();

                if (changeover_flag) {
                    correctForceChangeOverUpdate();

#ifdef KDKDK_4TH
                    // do correction at middle step for second half kick when changeover is changed, still need test to see if it is correct.
                    // also need to consider to avoid full gradient calculation by using correction function
                    if (calc_gradient) {
                        treeSoftGradient();
                        externalForceGradient();
                    }
#endif
                }

                // second half kick
                kick(dt_kick);
            }


            // >8. Hard integration 
            // get drift step
            dt_drift = dt_manager.getDtDriftContinue();
            
            drift(dt_drift);
            // update stat time 
            stat.time = system_hard_one_cluster.getTimeOrigin();

            checkTreeMakeListPossible();

            // if need make new list, set particle group data to cm data
            if (tree_mklist_flag) {
                calcRsearchAndGetMassBackupAndsetGroupDataToCM();
            }
            

#ifdef PROFILE
            // calculate profile
            profile.total.barrier();
            PS::Comm::barrier();
            profile.total.end();

            calcProfile();
#endif
            
        }

        return 0;
    }

    void clear() {

        output_commit_manager.abandonWindow();

        if (fstatus.is_open()) fstatus.close();
        if (fesc.is_open()) fesc.close();
        if (fsnaplst.is_open()) fsnaplst.close();
        if (fpackidx.is_open()) fpackidx.close();
#ifdef PROFILE
        if (fprofile.is_open()) fprofile.close();
#endif

#ifdef STELLAR_EVOLUTION
#ifdef BSE_BASE
        auto& interaction = hard_manager.ar_manager.interaction;
    interaction.closeStellarEventStreams();
#else
        auto& interaction = hard_manager.ar_manager.interaction;
        if (interaction.fout_interrupt.is_open()) interaction.fout_interrupt.close();
#endif
#endif
#ifdef ADJUST_GROUP_PRINT
        hard_manager.h4_manager.group_info_output.close();
#endif

        cleanupEmptyTmpFilesOnExit();

        if (pos_domain) {
            delete[] pos_domain;
            pos_domain=NULL;
        }

        //if (initial_fdps_flag) PS::Finalize();
        remove_list.resizeNoInitialize(0);
        n_interrupt_glb = 0;
        //initial_fdps_flag = false;
        read_parameters_flag = false;
        read_data_flag = false;
        initial_parameters_flag = false;
        initial_step_flag = false;
    }

    ~PeTar() { clear();}
};

bool PeTar::initial_fdps_flag = false;
