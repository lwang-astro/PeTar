#include <iostream>
#include <fstream>
#include <getopt.h>
#include <cmath>
#include <vector>
#include <string>
#include "bse_interface.h"
#include "../src/io.hpp"
#include "../parallel-random/rand_interface.hpp"
#define ASSERT assert
#include "../src/gw_kick.hpp"

const int WRITE_WIDTH=23;
const int WRITE_PRECISION=14;

struct BinaryBase{
    double m1,m2,semi,period,ecc,period0,ecc0;
    int kw1,kw2;
    double tphys;
    StarParameter star[2];
    StarParameterOut out[2];
    BinaryEvent bse_event;

    void readAscii(FILE* fp) {
        int rcount=fscanf(fp, "%lf %lf %d %d %lf %lf %lf",
                          &m1, &m2, &kw1, &kw2, &period, &ecc, &tphys);
        if(rcount<4) {
            std::cerr<<"Error: Data reading fails! requiring data number is 4, only obtain "<<rcount<<".\n";
            abort();
        }
    }
};

int main(int argc, char** argv){

    int arg_label;
#ifdef SEVN
    int width=23;
#else
    int width=13;
#endif
    int n=5000;
    double m_min=0.08, m_max=150.0;
    double time=100.0;
    double dtmin=1.0;
    std::vector<StarParameter> star;
    std::vector<double> mass0;
    std::vector<BinaryBase> bin;
    std::vector<BinaryBase> hyb;
    std::string fprint_name;
    std::string fbin_name;
    std::string fsin_name;
    std::string fhyb_name;
    bool read_mass_flag = false;
    bool always_output_flag = false;
    std::string bse_prefix = BSEManager::getBSEOutputFilenameSuffix();
    std::string sse_prefix = BSEManager::getSSEOutputFilenameSuffix();

    auto printHelp= [&]() {
        std::cout<<"The tool to evolve single stars or binaries using "<<BSEManager::getBSEName()<<std::endl;
#ifdef MOBSE
        BSEManager::printLogo(std::cout);
#endif
        BSEManager::printReference(std::cout);
        std::cout<<"Usage: petar"<<bse_prefix<<" [options] [initial mass of stars, can be multiple values]\n"
                 <<"       * If no initial mass or no single/binary/hyperbolic table (-s, -b or -m) is provided,\n"
                 <<"         N single stars (-n) with equal mass interal in Log scale will be evolved.\n"
                 <<"       * When a single/binary/hyperbolic table is provided (-s, -b or -m), times and types of stars can be set individually.\n"
                 <<"       * When only one star or binary is provided, the single and binary types change are printed;\n"
                 <<"         if -o is used, data of every step is printed.\n"
                 <<"       * The default unit set is: Msun, Myr. If the input data have different units (referred as [IN]),\n"
                 <<"         please modify the scaling fators.\n"
                 <<"Options:\n"
                 <<"    -n [I]: number of stars when evolve an IMF ("<<n<<")\n"
                 <<"    -t [D]: finish time ("<<time<<") [IN]\n"
                 <<"        --mmin [D]: mimimum mass ("<<m_min<<") [M*]\n"
                 <<"        --mmax [D]: maximum mass ("<<m_max<<") [M*]\n"
                 <<"    -d [D]: minimum time step to call SSE/BSE evolution functions ("<<dtmin<<")[IN]\n"
                 <<"    -s [S]: a file of single table: First line: number of single (unit:IN); After: mass, type, time per line\n"
                 <<"    -b [S]: a file of binary table: First line: number of binary (unit:IN); After: m1, m2, type1, type2, period, ecc, time per line\n"
                 <<"    -m [S]: a file of hyperbolic orbit table for checking merger: First line: number of orbit (unit:IN); After: m1, m2, type1, type2, semi, ecc, time\n"
                 <<"    -w [I]: print column width ("<<width<<")\n"
                 <<"    -o    : print evolution data every time when stellar evolution function is called (maximum time step by -d)\n"
                 <<"            * If this option is not used, only output data when single or binary types change.\n"
                 <<"    -f [S]: the prefix of data file that save the stellar evolution data, if not given, this file is not generated\n"
                 <<"            * The files [prefix].["<<sse_prefix<<"/"<<bse_prefix<<"].type_change store single or binary types change; if -o is used, save data every step\n"
                 <<"            * The files [prefix].["<<sse_prefix<<"/"<<bse_prefix<<"].sn_kick store supernovae kick events\n"
                 <<"            * The files [prefix].["<<bse_prefix<<"].gw_kick store gravitational wave kick events\n"
                 <<"            * The file [prefix].["<<bse_prefix<<"].binary_merge stores binary merger events\n"
                 <<"    -h    : help\n";
    };

    IOParamsBSE bse_io;
    IOParamsRand rand_io;
    opterr = 0;

    // reset optind
    static int long_flag=-1;
    static struct option long_options[] = {
        {"mmin", required_argument, &long_flag, 0},
        {"mmax", required_argument, &long_flag, 1},
        {0,0,0,0}
    };

    int opt_used = 0;
    optind=0;
    int option_index;
    bool help_flag=false;
    while ((arg_label = getopt_long(argc, argv, "-n:m:t:w:d:s:b:of:h", long_options, &option_index)) != -1)
        switch (arg_label) {
        case 0:
            switch (long_flag) {
            case 0:
                m_min = atof(optarg);
                std::cout<<"min mass: "<<m_min<<std::endl;
                opt_used+=2;
                break;
            case 1:
                m_max = atof(optarg);
                std::cout<<"max mass: "<<m_max<<std::endl;
                opt_used+=2;
                break;
            default:
                break;
            }
            break;
        case 'n':
            n = atof(optarg);
            std::cout<<"N: "<<n<<std::endl;
            opt_used+=2;
            break;
        case 't':
            time = atof(optarg);
            std::cout<<"finish time: "<<time<<std::endl;
            opt_used+=2;
            break;
        case 'w':
            width = atoi(optarg);
            std::cout<<"print width: "<<width<<std::endl;
            opt_used+=2;
            break;
        case 'd':
            dtmin = atof(optarg);
            std::cout<<"minimum time step "<<dtmin<<std::endl;
            opt_used+=2;
            break;
        case 's':
            fsin_name = optarg;
            read_mass_flag = true;
            std::cout<<"Single data file "<<fsin_name<<std::endl;
            opt_used+=2;
            break;
        case 'b':
            fbin_name = optarg;
            read_mass_flag = true;
            std::cout<<"Binary data file "<<fbin_name<<std::endl;
            opt_used+=2;
            break;
        case 'm':
            fhyb_name= optarg;
            read_mass_flag = true;
            std::cout<<"hyperbolic data file "<<fhyb_name<<std::endl;
            opt_used+=2;
            break;
        case 'o':
            always_output_flag = true;
            std::cout<<"Always output data every call of bse function"<<std::endl;
            opt_used++;
            break;
        case 'f':
            fprint_name = optarg;
            std::cout<<"Output data file "<<fprint_name<<std::endl;
            opt_used+=2;
            break;
        case 'h':
            printHelp();
            help_flag=true;
            break;
        case '?':
            opt_used +=2;
            break;
        default:
            break;
        }        

    bse_io.print_flag = true;
    bse_io.read(argc,argv);
    rand_io.print_flag = true;
    rand_io.read(argc,argv);

    if (help_flag) return 0;

    BSEManager bse_manager;
    RandomManager rand_manager;
    GWKick gw_kick;
    bse_manager.initial(bse_io, true);
    rand_manager.initialAll(rand_io, 0);
    rand_manager.printRandSeeds(std::cout);
    gw_kick.setUnitScales(bse_manager.tscale, bse_manager.rscale, bse_manager.mscale, bse_manager.vscale);
    assert(bse_manager.checkParams());
    assert(gw_kick.checkParams());

    // argc is 1 no input is given
    opt_used++;
    if (opt_used<argc) {
        // read initial mass list
        while (opt_used<argc) {
            mass0.push_back(atof(argv[opt_used++]));
        }
        n = mass0.size();
        star.resize(n);
        for (int i=0; i<n; i++) {
            star[i].initial(mass0[i]*bse_manager.mscale);
        }
        read_mass_flag = true;
    }

    // if no mass is read, use a mass range
    if (!read_mass_flag) {
        double dm_factor = exp((log(m_max) - log(m_min))/n);

        mass0.resize(n);
        star.resize(n);

        mass0[0] = m_min;
        star[0].initial(m_min);
        for (int i=1; i<n; i++) {
            mass0[i] = mass0[i-1]*dm_factor;
            star[i].initial(mass0[i]);
        }
    }

    if (fsin_name!="") {
        FILE* fsin;
        if( (fsin = fopen(fsin_name.c_str(),"r")) == NULL) {
            fprintf(stderr,"Error: Cannot open file %s.\n", fsin_name.c_str());
            abort();
        }
        int n0 = mass0.size();
        int nadd;
        int rcount=fscanf(fsin, "%d", &nadd);
        if(rcount<1) {
            std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
            abort();
        }
        n = n0+nadd;
        mass0.resize(n);
        star.resize(n);
        for (int k=n0; k<n; k++) {
            int type;
            double tphys;
            rcount=fscanf(fsin, "%lf %d %lf", &mass0[k], &type, &tphys);
            if(rcount<3) {
                std::cerr<<"Error: Data reading fails! requiring data number is 3, only obtain "<<rcount<<".\n";
                abort();
            }
            double ospin[3]={0.0,0.0,0.0};
            star[k].initial(mass0[k]*bse_manager.mscale, type ,ospin, tphys*bse_manager.tscale);
        }
    }

    if (fbin_name!="") {
        FILE* fbin;
        if( (fbin = fopen(fbin_name.c_str(),"r")) == NULL) {
            fprintf(stderr,"Error: Cannot open file %s.\n", fbin_name.c_str());
            abort();
        }
        int nb;
        int rcount=fscanf(fbin, "%d", &nb);
        if(rcount<1) {
            std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
            abort();
        }
        for (int k=0; k<nb; k++) {
            BinaryBase bink;
            bink.readAscii(fbin);
            bink.star[0].initial(bink.m1*bse_manager.mscale);
            bink.star[1].initial(bink.m2*bse_manager.mscale);
            bink.tphys *= bse_manager.tscale;
            bink.star[0].tphys = bink.tphys;
            bink.star[1].tphys = bink.tphys;
            bink.star[0].kw = bink.kw1;
            bink.star[1].kw = bink.kw2;
            bin.push_back(bink);
            // initial
        }
    }

    if (fhyb_name!="") {
        FILE* fhyb;
        if( (fhyb = fopen(fhyb_name.c_str(),"r")) == NULL) {
            fprintf(stderr,"Error: Cannot open file %s.\n", fhyb_name.c_str());
            abort();
        }
        int nb;
        int rcount=fscanf(fhyb, "%d", &nb);
        if(rcount<1) {
            std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
            abort();
        }
        for (int k=0; k<nb; k++) {
            BinaryBase hybk;
            hybk.readAscii(fhyb);
            hybk.star[0].initial(hybk.m1*bse_manager.mscale);
            hybk.star[1].initial(hybk.m2*bse_manager.mscale);
            hybk.tphys *= bse_manager.tscale;
            hybk.star[0].tphys = hybk.tphys;
            hybk.star[1].tphys = hybk.tphys;
            hybk.star[0].kw = hybk.kw1;
            hybk.star[1].kw = hybk.kw2;
            hybk.semi = hybk.period; // semi in the input unit, as the -h text of the table
            hybk.period = 0.0;
            hybk.period0 = 0.0;
            hybk.ecc0 = hybk.ecc;
            hyb.push_back(hybk);
            // initial
        }
    }

    auto printBinaryTitle=[&](std::ostream & _fout) {
        _fout<<std::setw(width)<<"mass0_1[M*]"
             <<std::setw(width)<<"mass0_2[M*]"
             <<std::setw(width)<<"P0[days]"
             <<std::setw(width)<<"ecc0"
             <<std::setw(width)<<"P[days]"
             <<std::setw(width)<<"ecc";
        StarParameter::printColumnTitleAscii(_fout, width);
        StarParameterOut::printColumnTitleAscii(_fout, width);
        StarParameter::printColumnTitleAscii(_fout, width);
        StarParameterOut::printColumnTitleAscii(_fout, width);
        _fout<<std::endl;
    };

    auto printBinary=[&](std::ostream & _fout, BinaryBase& _bin){
        _fout<<std::setw(width)<<_bin.m1*bse_manager.mscale;
        _fout<<std::setw(width)<<_bin.m2*bse_manager.mscale;
        _fout<<std::setw(width)<<_bin.period0*bse_manager.tscale*bse_manager.myr_to_day;
        _fout<<std::setw(width)<<_bin.ecc0;
        _fout<<std::setw(width)<<_bin.period*bse_manager.tscale*bse_manager.myr_to_day;
        _fout<<std::setw(width)<<_bin.ecc;
        for (int k=0; k<2; k++) {
            _bin.star[k].printColumnAscii(_fout, width);
            _bin.out[k].printColumnAscii(_fout, width);
        }
        _fout<<std::endl;
    };

    auto printSingleColumnTitle=[&](std::ostream & _fout) {
        _fout<<std::setw(width)<<"Mass_init[Msun]";
        StarParameter::printColumnTitleAscii(_fout, width);
        StarParameterOut::printColumnTitleAscii(_fout, width);
        _fout<<std::endl;
    };

    auto printSingleColumn=[&](std::ostream & _fout, double& _mass0, StarParameter& _star, StarParameterOut& _out) {
        _fout<<std::setw(width)<<_mass0*bse_manager.mscale;
        _star.printColumnAscii(_fout, width);
        _out.printColumnAscii(_fout, width);
        _fout<<std::endl;
    };

    auto printSingle=[&](std::ostream & _fout, StarParameter& _star, StarParameterOut& _out) {
        _star.print(_fout);
        _out.print(_fout);
        _fout<<std::endl;
    };

    bool output_flag=false;
    if (fprint_name!="") output_flag = true;

    // first check whether binary exist
    if (bin.size()>0) {

        // open output file
        std::ofstream fout_bse_type, fout_bse_sn, fout_gw_kick, fout_bse_binary_merge;
        if (output_flag) {
            std::string bse_suffix=BSEManager::getBSEOutputFilenameSuffix();
            fout_bse_type.open((fprint_name+bse_suffix+std::string(".type_change")).c_str(), std::ofstream::out);
            fout_bse_sn.open((fprint_name+bse_suffix+std::string(".sn_kick")).c_str(), std::ofstream::out);
            fout_gw_kick.open((fprint_name+bse_suffix+std::string(".gw_kick")).c_str(), std::ofstream::out);
            fout_bse_binary_merge.open((fprint_name+bse_suffix+std::string(".binary_merge")).c_str(), std::ofstream::out);
            fout_bse_type<<std::setprecision(WRITE_PRECISION);
            fout_bse_sn<<std::setprecision(WRITE_PRECISION);
            fout_gw_kick<<std::setprecision(WRITE_PRECISION);
            fout_bse_binary_merge<<std::setprecision(WRITE_PRECISION);
        }

        int nbin = bin.size();
#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<nbin; i++) {
            // output file

            bool kick_print_flag[2]={false,false};
            // evolve
            double tend = time; // input unit, same as getTime()
            bin[i].period0 = bin[i].period;
            bin[i].ecc0 = bin[i].ecc;
            int bin_type_last=0;
            bool initial_flag = true;
            while (bse_manager.getTime(bin[i].star[0])<tend) {
                // time step
                //double dt1 = bse_manager.getTimeStep(bin[i].star[0]);
                //double dt2 = bse_manager.getTimeStep(bin[i].star[1]);
                //double dt = std::min(dt1,dt2);
                double dt = bse_manager.getTimeStepBinary(bin[i].star[0],bin[i].star[1],bin[i].semi,bin[i].ecc,bin_type_last);
                dt = std::max(dt,dtmin);
                dt = std::min(tend-bse_manager.getTime(bin[i].star[0]), dt);
                if (initial_flag) {
                    dt = 0;
                    initial_flag = false;
                }
                double mtot = bin[i].star[0].mt + bin[i].star[1].mt;
                double period_myr = bin[i].period*bse_manager.tscale;
#ifdef SEVN
                const double G = G_ASTRO*PC_TO_RSUN*PC_TO_RSUN*PC_TO_RSUN; // Rsun^3/(Msun*Myr^2)
                const double PI = 4.0*atan(1.0);
                bin[i].semi = std::pow(period_myr*period_myr*G*mtot/(4*PI*PI),1.0/3.0)/bse_manager.rscale;
#else
                const double G = G_ASTRO;
                const double PI = 4.0*atan(1.0);
                bin[i].semi = std::pow(period_myr*period_myr*G*mtot/(4*PI*PI),1.0/3.0)*PC_TO_RSUN/bse_manager.rscale;
#endif
                StarParameter p1_star_bk = bin[i].star[0];
                StarParameter p2_star_bk = bin[i].star[1];
                double L[3] = {0,0,1};
                double dr[3] = {bin[i].semi>0.0 ? bin[i].semi : 1.0,0,0}; // separation for the GW remnant spin direction
                // evolve function
                int event_flag=bse_manager.evolveBinary(bin[i].star[0],bin[i].star[1],bin[i].out[0],bin[i].out[1],bin[i].semi,bin[i].period,bin[i].ecc,L,dr,bin[i].bse_event, bin_type_last, dt);
                    

                // error
                if (event_flag<0) {
                    std::cerr<<"Error! ";
                    std::cerr<<" BID="<<i+1<<" ";
                    std::cerr<<" semi[R*]: "
                             <<bin[i].semi*bse_manager.rscale
                             <<" ecc: "<<bin[i].ecc
                             <<" period[days]: "<<bin[i].period*bse_manager.tscale*bse_manager.myr_to_day;
                    std::cerr<<" Init: Star1: ";
                    p1_star_bk.print(std::cerr);
                    std::cerr<<" Star2: ";
                    p2_star_bk.print(std::cerr);
                    std::cerr<<" final: Star1: ";
                    bin[i].star[0].print(std::cerr);
                    bin[i].out[0].print(std::cerr);
                    std::cerr<<" Star2: ";
                    bin[i].star[1].print(std::cerr);
                    bin[i].out[1].print(std::cerr);
                    std::cerr<<std::endl;
                    abort();
                }

                int nmax = BinaryEvent::getEventNMax();
                int bin_type_init = bin[i].bse_event.getType(BinaryEvent::getEventIndexInit());
                bin_type_last = bin_type_init;
                for (int k=0; k<nmax; k++) {
                    int binary_type = bin[i].bse_event.getType(k);
                    if (binary_type>0) {
                        bool first_event = (k==0);
                        if ( (first_event&&bin_type_init!=binary_type) || !first_event || always_output_flag) {
                            //if (!(bin_type_last==11&&binary_type==3)) {// avoid repeating printing Start Roche and BSS
                            if (output_flag) {
#pragma omp critical
                                {
                                    bse_manager.printBinaryEventColumnOne(fout_bse_type, bin[i].bse_event, k, WRITE_WIDTH, false);
                                    fout_bse_type<<std::setw(WRITE_WIDTH)<<2*i+1
                                                 <<std::setw(WRITE_WIDTH)<<2*i+2
                                                 <<std::setw(WRITE_WIDTH)<<0
                                                 <<std::setw(WRITE_WIDTH)<<0
                                                 <<std::endl;

                                    if (bse_manager.isMerger(binary_type)) {
                                        bse_manager.printBinaryEventColumnOne(fout_bse_binary_merge, bin[i].bse_event, k, WRITE_WIDTH, false);
                                        fout_bse_binary_merge<<std::setw(WRITE_WIDTH)<<2*i+1
                                                             <<std::setw(WRITE_WIDTH)<<2*i+2
                                                             <<std::setw(WRITE_WIDTH)<<0
                                                             <<std::setw(WRITE_WIDTH)<<0
                                                             <<std::endl;
                                    }
                                }
                            }
                            // print data
                            if (nbin==1) {
                                //std::cout<<" BID="<<i+1<<" index="<<k<<" "<<" dt="<<dt;
                                bse_manager.printBinaryEventOne(std::cout, bin[i].bse_event, k);
                                std::cout<<" dt="<<dt<<std::endl;
                            }
                        }
                        bin_type_last = binary_type;
                    }
                    else if (binary_type<0) {
                        if (always_output_flag) {
                            if (k==0) bin[i].bse_event.print(std::cout,BinaryEvent::getEventIndexInit());
                            else bin[i].bse_event.print(std::cout,k-1);
                            std::cout<<std::endl;
                        }
                        break;
                    }
                    
                    if (binary_type>0) event_flag = std::max(event_flag, 1); // type change
                    if (bse_manager.isMassTransfer(binary_type)) event_flag = std::max(event_flag, 2); // orbit change
                    else if (bse_manager.isDisrupt(binary_type)) event_flag = std::max(event_flag, 3); // disrupt
                    else if (bse_manager.isMerger(binary_type)) {
                        event_flag = std::max(event_flag, 4); // Merger
                        if (bse_manager.isGWMerger(binary_type)) event_flag = std::max(event_flag, 6); // GW Merger
                    }
                    else if (bse_manager.isNoRemnant(binary_type)) event_flag = std::max(event_flag, 5); // no Remnant
                }

                // check SN and GW kick event
                for (int k=0; k<2; k++) {
                    double dv[4];
                    dv[3] = bse_manager.getVelocityChange(dv,bin[i].out[k]);
                    if (dv[3]>0&&!kick_print_flag[k]) {
#pragma omp critical 
                        {
                            std::ofstream& fout_kick = (event_flag==6) ? fout_gw_kick : fout_bse_sn;
                            fout_kick<<std::setw(WRITE_WIDTH)<<2*i+1
                                     <<std::setw(WRITE_WIDTH)<<2*i+2
                                     <<std::setw(WRITE_WIDTH)<<k+1
                                     <<std::setw(WRITE_WIDTH)<<dv[3]*bse_manager.vscale;
                            bin[i].star[k].printColumnAscii(fout_kick, WRITE_WIDTH);
                            fout_kick<<std::endl;
                        }
                        if (nbin==1) {
                            std::cout<<((event_flag==6) ? "GW kick" : "SN kick")
                                     <<", BID="<<i+1
                                     <<" Member="<<k+1
                                     <<" vkick[IN]="<<dv[3]<<" ";
                            bin[i].star[k].print(std::cout);
                            std::cout<<std::endl;
                        }
                        kick_print_flag[k]=true;
                    }
                }
                

                double dt_miss = bse_manager.getDTMiss(bin[i].out[0]);

                if (dt_miss!=0.0&&bin[i].star[0].kw>=15&&bin[i].star[1].kw>=15) break;
                
                if (bin[i].star[0].kw>=15) {
#pragma omp critical
                    {
                        mass0.push_back(bin[i].star[1].m0/bse_manager.mscale);
                        star.push_back(bin[i].star[1]);
                    }
                    break;
                }
                if (bin[i].star[1].kw>=15) {
#pragma omp critical
                    {
                        mass0.push_back(bin[i].star[0].m0/bse_manager.mscale);
                        star.push_back(bin[i].star[0]);
                    }
                    break;
                }
                 
                if (BSEManager::isDisrupt(bin_type_last)) {
#pragma omp critical
                    {
                        mass0.push_back(bin[i].star[0].m0/bse_manager.mscale);
                        star.push_back(bin[i].star[0]);
                        mass0.push_back(bin[i].star[1].m0/bse_manager.mscale);
                        star.push_back(bin[i].star[1]);
                    }
                    break;
                }
            }
        }

        printBinaryTitle(std::cout);
        for (int i=0; i<nbin; i++) printBinary(std::cout, bin[i]);

        if (output_flag) {
            fout_bse_type.close();
            fout_bse_sn.close();
            fout_gw_kick.close();
            fout_bse_binary_merge.close();
        }
    }

    if (star.size()>0) {

        // output file open
        std::ofstream fout_sse_type, fout_sse_sn;
        if (output_flag) {
            std::string sse_suffix=BSEManager::getSSEOutputFilenameSuffix();
            fout_sse_type.open((fprint_name+sse_suffix+std::string(".type_change")).c_str(), std::ofstream::out);
            fout_sse_sn.open((fprint_name+sse_suffix+std::string(".sn_kick")).c_str(), std::ofstream::out);
            fout_sse_type<<std::setprecision(WRITE_PRECISION);
            fout_sse_sn<<std::setprecision(WRITE_PRECISION);
        }

        StarParameterOut output[star.size()];

#pragma omp parallel for schedule(dynamic)
        for (size_t i=0; i<star.size(); i++) {
            //int error_flag = bse_manager.evolveStar(star[i],output[i],time);
            bool kick_print_flag=false;
            double tend = time; // input unit, same as getTime()
            bool initial_flag = true;
            while (bse_manager.getTime(star[i])<tend) {
                double dt = std::max(bse_manager.getTimeStepStar(star[i]),dtmin);
                dt = std::min(tend-bse_manager.getTime(star[i]), dt);
                StarParameter star_bk = star[i];
                if (initial_flag) {
                    dt = 0;
                    initial_flag = false;
                }
                int event_flag=bse_manager.evolveStar(star[i],output[i],dt);

                // error 
                if (event_flag<0) {
                    std::cerr<<"SSE Error: ID= "<<i+1<<" mass0[IN]="<<mass0[i]<<" ";
                    star[i].print(std::cerr);
                    output[i].print(std::cerr);
                    std::cerr<<std::endl;
                    abort();
                }

                double dv[4];
                dv[3] = bse_manager.getVelocityChange(dv, output[i]);

                if ((event_flag>0 && event_flag<2) || (event_flag==2 && !kick_print_flag) || always_output_flag) {
                    if (output_flag) {
#pragma omp critical 
                        {
                            fout_sse_type<<std::setw(WRITE_WIDTH)<<i+1;
                            star_bk.printColumnAscii(fout_sse_type, WRITE_WIDTH);
                            star[i].printColumnAscii(fout_sse_type, WRITE_WIDTH);
                            fout_sse_type<<std::endl;
                        }
                    }
                    if (star.size()==1) printSingle(std::cout,  star[i], output[i]);
                }
                if(event_flag==2 && !kick_print_flag) {
                    if (dv[3]>0&&!kick_print_flag) {
#pragma omp critical 
                        {
                            fout_sse_sn<<std::setw(WRITE_WIDTH)<<i+1
                                       <<std::setw(WRITE_WIDTH)<<dv[3]*bse_manager.vscale;
                            star[i].printColumnAscii(fout_sse_sn, WRITE_WIDTH);
                            fout_sse_sn<<std::endl;
                        }

                        if (star.size()==1) {
                            std::cout<<"SN kick, vkick[IN]="<<dv[3]<<" ";
                            star[i].print(std::cout);
                            std::cout<<std::endl;
                        }
                        kick_print_flag=true;
                    }
                }
                double dt_miss = bse_manager.getDTMiss(output[i]);
                if (dt_miss!=0.0&&star[i].kw>=15) break;
            }
        }
        
        printSingleColumnTitle(std::cout);
        for (size_t i=0; i<star.size(); i++) {
            printSingleColumn(std::cout, mass0[i], star[i], output[i]);
        }

        if (output_flag) {
            fout_sse_type.close();
            fout_sse_sn.close();
        }
    }

    if (hyb.size()>0) {
        int nhyb = hyb.size();
        printBinaryTitle(std::cout);
#pragma omp parallel for schedule(dynamic)
        for (int i=0; i<nhyb; i++) {
            bse_manager.evolveStar(hyb[i].star[0],hyb[i].out[0],0);
            bse_manager.evolveStar(hyb[i].star[1],hyb[i].out[1],0);

            bse_manager.merge(hyb[i].star[0],hyb[i].star[1],hyb[i].out[0],hyb[i].out[1],hyb[i].semi,hyb[i].ecc);

            printBinary(std::cout,hyb[i]);
        }
    }

    return 0;
}
