#include "troll.hpp"
#include <CLI/CLI.hpp>
#include <stdexcept>
#include "constants.hpp"
#include "context.hpp"
#include "internal/lookup_tables_cache.hpp"
#include "internal/param_registry.hpp"

// ###########################################
// ###########################################
// ###########     MAIN PROGRAM    ###########
// ###########################################
// ###########################################

//! Run one simulation: parse arguments, read inputs, initialise, loop over timesteps, write outputs.
//! Returns the process exit code.
//! @param argc number of command-line arguments
//! @param argv command-line arguments (see README: -i, -s, -m, -d, -p, -o)
int RunTROLL(int argc, char *argv[])
{
    Context ctx{};

    //!*********************
    //!** Initializations **
    //!*********************

    //! Command-line parsing with CLI11 (https://github.com/CLIUtils/CLI11).
    //! The historical single-letter forms (-iPATH, one letter + glued value) stay
    //! valid; equivalent long names are also accepted and appear in --help.
    std::string out_prefix; // output prefix, kept alive for ctx.buffers.buf below
    CLI::App app{"TROLL: individual-based forest dynamics simulator", "TROLL"};
    app.add_option("-i,--input", ctx.buffers.bufi, "Path of the global parameter file")
        ->required();
    app.add_option("-d,--daytime-variation", ctx.buffers.bufi_daytimevar, "Path of the half-hourly climate file")
        ->required();
    app.add_option("-m,--meteorology", ctx.buffers.bufi_climate, "Path of the daily climate file")
        ->required();
    app.add_option("-p,--pedology", ctx.buffers.bufi_soil, "Path of the soil file")
        ->required();
    app.add_option("-s,--species", ctx.buffers.bufi_species, "Path of the species parameter file")
        ->required();
    app.add_option("-o,--output", out_prefix, "Prefix of all output file names")
        ->required();
    app.add_option("-f,--inventory", ctx.buffers.bufi_data,
                   "Forest inventory used as initial state (activates the FromInventory module)");
    app.add_option("-w,--water-content", ctx.buffers.bufi_dataSWC,
                   "Initial soil water content file (used together with -f)");
    app.add_option("-l,--pointcloud", ctx.buffers.bufi_pointcloud,
                   "Point-cloud (lidar simulation) parameter file, activates point-cloud output");

    try
    {
        app.parse(argc, argv);
    }
    catch (const CLI::ParseError &e)
    {
        return app.exit(e); // prints the error message or the --help and returns the exit code
    }

    // CLI11 owns the strings it parses: keep the output prefix alive for the whole
    // run and expose a char* to it, as read by the output stream initialisation.
    ctx.buffers.buf = out_prefix.c_str();

    // Historical behaviour: providing the inventory / point-cloud parameter file
    // also activates the corresponding module.
    if (!ctx.buffers.bufi_data.empty())
        ctx.opt._FromInventory = 1;
    if (!ctx.buffers.bufi_pointcloud.empty())
        ctx.opt._OUTPUT_pointcloud = 1;

    // input files
    snprintf(ctx.fileio.inputfile, sizeof(ctx.fileio.inputfile), "%s", ctx.buffers.bufi.c_str());
    snprintf(ctx.fileio.inputfile_daytimevar, sizeof(ctx.fileio.inputfile_daytimevar), "%s", ctx.buffers.bufi_daytimevar.c_str());
    snprintf(ctx.fileio.inputfile_climate, sizeof(ctx.fileio.inputfile_climate), "%s", ctx.buffers.bufi_climate.c_str());
    snprintf(ctx.fileio.inputfile_soil, sizeof(ctx.fileio.inputfile_soil), "%s", ctx.buffers.bufi_soil.c_str());
    snprintf(ctx.fileio.inputfile_species, sizeof(ctx.fileio.inputfile_species), "%s", ctx.buffers.bufi_species.c_str());

    if (ctx.opt._OUTPUT_pointcloud)
    {
        snprintf(ctx.fileio.inputfile_pointcloud, sizeof(ctx.fileio.inputfile_pointcloud), "%s", ctx.buffers.bufi_pointcloud.c_str()); // v.3.1.6
    }

    if (ctx.opt._FromInventory)
    {
        snprintf(ctx.fileio.inputfile_inventory, sizeof(ctx.fileio.inputfile_inventory), "%s", ctx.buffers.bufi_data.c_str());
#ifdef WATER
        snprintf(ctx.fileio.inputfile_SWC, sizeof(ctx.fileio.inputfile_SWC), "%s", ctx.buffers.bufi_dataSWC.c_str());
#endif
    }
    // Registers parameters (used by AssignParamFromRegistry, the AssignValueGlobal replacement)
    // see src/params/param_registry.hpp and src/params/param_registry.cpp
    RegisterParameters(ctx);
    // v.3.1: removed par output, because no single parameter sheet provided anymore (in future all separate parameter sheets could be provided as outputs as well
    ReadInputGeneral(ctx); // v.3.1 has to be done before initialisation of random number generators (ctx.opt._NONRANDOM)

    // Stuff for constant number generator
    const gsl_rng_type *Trandgsl;
    gsl_rng_env_setup();
    Trandgsl = gsl_rng_default;
    ctx.rng.gslrand = gsl_rng_alloc(Trandgsl);

    unsigned long int seed = (unsigned long int)time(NULL);

    if (ctx.opt._NONRANDOM == 1)
        seed = 1;

    gsl_rng_set(ctx.rng.gslrand, seed);

    cout << "RNG seed: " << seed << endl;
    snprintf(ctx.fileio.outputinfo, sizeof(ctx.fileio.outputinfo), "%s_info.txt", ctx.buffers.buf);
    ctx.out.output_info.open(ctx.fileio.outputinfo, ios::out);
    if (!ctx.out.output_info)
        cerr << "ERROR with info file" << endl;

    Initialise(ctx); // Read global parameters

    InitialiseOutputStreams(ctx); // Initialise Output streams, taken outside of Initialise() function in v.3.1 to mirror AllocMem()
    AllocMem(ctx);                // Memory allocation

#ifdef Output_ABC
    InitialiseABC(ctx);
#endif

    if (ctx.opt._OUTPUT_pointcloud)
    {
        ReadInputPointcloud(ctx); // parameters for point cloud generation, v.3.1.6
    }

    if (ctx.opt._FromInventory)
    {
        ReadInputInventory(ctx); // Initial configuration of the forest, read from data
    }

    cout << "klight is: " << ctx.params.klight << endl;
    cout << "CO2 concentration is: " << ctx.params.Cair << endl;
    cout << "Number of species: " << ctx.grid.nbspp << endl
         << endl;
#ifdef WATER
    cout << "Atmospheric pressure is: " << ctx.params.PRESS << endl;
#endif

    if (ctx.opt._GPPcrown == 1)
        cout << "Activated Module: FastGPP" << endl;
    if (ctx.opt._BASICTREEFALL == 1)
        cout << "Activated Module: BASICTREEFALL" << endl;
    if (ctx.opt._NDD == 1)
        cout << "Activated Module: NDD" << endl;
    if (ctx.opt._SEEDTRADEOFF == 1)
        cout << "Activated Module: SEEDTRADEOFF" << endl;
    if (ctx.opt._FromInventory == 1)
        cout << "Activated Module: FromInventory" << endl;
    if (ctx.opt._OUTPUT_extended == 1)
        cout << "Activated Module: OUTPUT_extended" << endl;
    if (ctx.opt._OUTPUT_inventory == 1)
        cout << "Activated Module: OUTPUT_inventory" << endl;
    if (ctx.opt._OUTPUT_extended == 1 && ctx.crown.extent_visual > 0)
        cout << "Activated visualization output." << endl;
    if (ctx.opt._OUTPUT_pointcloud == 1)
        cout << "Activated Module: Point cloud output (simplified ALS simulation)" << endl; // v.3.1.6

    //!*********************
    //!** Evolution loop  **
    //!*********************

    cout << "Simulation starts with " << ctx.diag.nblivetrees << " trees." << endl;

    //** Information in file info **
    //******************************
    ctx.out.output_info << "\nTROLL simulator\n\n";
    ctx.out.output_info << "\n   2D discrete network: horizontal step = " << ctx.grid.LH
                        << " m, one tree per " << ctx.grid.LH * ctx.grid.LH << " m^2 \n\n";
    ctx.out.output_info << "\n   Tree : (t_dbh,t_height,t_CR,t_CD) \n\n";
    ctx.out.output_info << "\n            + one species label \n\n";
    ctx.out.output_info << " Number of sites      : " << ctx.grid.rows << "x" << ctx.grid.cols << "\n";
    ctx.out.output_info << " Number of iterations : " << ctx.time.nbiter << "\n";
    ctx.out.output_info << " Duration of timestep : " << ctx.time.timestep << " years\n";
    ctx.out.output_info << " Number of Species    : " << ctx.grid.nbspp << "\n\n";
    ctx.out.output_info.flush();

    // initial pattern, should be empty, unless an inventory has been provided
    if (ctx.opt._OUTPUT_extended & !ctx.opt._OUTPUT_inventory)
        OutputSnapshot(ctx, ctx.out.output_basic[1], 1, 0.01); // Initial Pattern, for trees > 0.01m DBH
    else if (ctx.opt._OUTPUT_inventory)
        OutputSnapshot(ctx, ctx.out.output_basic[1], 1, 0.001);
    else
        OutputSnapshot(ctx, ctx.out.output_basic[1], 1, 0.1); // Initial Pattern, for trees > 0.1m DBH

    double start_time, stop_time, duration = 0.0; // for simulation duration
    stop_time = clock();
    for (ctx.time.iter = 0; ctx.time.iter < ctx.time.nbiter; ctx.time.iter++)
    {
        start_time = stop_time;

        Evolution(ctx);
        stop_time = clock();
        duration += fmaxf(stop_time - start_time, 0.0);

        if (ctx.opt._OUTPUT_extended == 1 && ctx.crown.extent_visual > 0)
        {
            int timeofyear = GetTimeofyear(ctx);
            if (timeofyear == 0)
                OutputVisual(ctx);
        }

        /*if(ctx.opt._OUTPUT_pointcloud > 0 && ctx.time.iter == ctx.pc.iter_pointcloud_generation){
            ExportPointcloud(ctx.pc.mean_beam_pc, ctx.pc.sd_beam_pc, ctx.pc.klaser_pc, ctx.pc.transmittance_laser, ctx.out.output_pointcloud); // v.3.1.6
        }*/

#ifdef Output_ABC
        int timespan_abc = 10 * ctx.time.iterperyear; // every 10 years, modified in v.3.0
        int last_abc = ((ctx.time.nbiter + 5) / timespan_abc);
        last_abc *= timespan_abc;
        last_abc += -5;
        if ((ctx.time.iter + 5) % timespan_abc == 0 || ctx.time.iter == last_abc - 43)
        {
            // simulated lidar, based on data from Nouragues ALS, assuming NIR laser
            float transmittance_nir = 0.4; // transmittance of leaves in near infrared, used to calculate chances of laser hit
            float mean_beam = 12.0;        // avg number of beams that reach top of canopy
            float sd_beam = 5.0;           // standard deviation of those

            UpdateTransmittanceCHM_ABC(mean_beam, sd_beam, ctx.params.klight, transmittance_nir);
            OutputABC(ctx);
            UpdateDBHtrackingABC(ctx);
        }
#endif
    }

    cout << "Simulation ends with " << ctx.diag.nblivetrees << " trees." << endl;

    // final pattern
    if (ctx.opt._OUTPUT_extended & !ctx.opt._OUTPUT_inventory)
    {
        OutputSnapshot(ctx, ctx.out.output_basic[2], 1, 0.01); // Final Pattern, for trees > 0.01m DBH
    }
    else if (ctx.opt._OUTPUT_inventory)
    {
        OutputSnapshot(ctx, ctx.out.output_basic[2], 1, 0.001);
    }
    else
    {
        OutputSnapshot(ctx, ctx.out.output_basic[2], 1, 0.1); // Final Pattern, for trees > 0.1m DBH
    }
    if (ctx.opt._OUTPUT_extended)
    {
        OutputLAI(ctx, ctx.out.output_extended[7]);
        OutputCHM(ctx, ctx.out.output_extended[8]);
    }
    if (ctx.opt._OUTPUT_inventory)
    {
        for (int d = 0; d < ctx.grid.nbdcells; d = d + 1)
        {
            ctx.out.output_basic[3] << d;
            for (int l = 0; l < ctx.soil.nblayers_soil; l = l + 1)
            {
                ctx.out.output_basic[3] << "\t" << ctx.soil.SWC3D[l][d];
            }
            ctx.out.output_basic[3] << endl;
        }
    }

    //***********************
    //** End of simulation **
    //***********************
    float durf = duration / double(CLOCKS_PER_SEC); // output of the effective CPU time
    cout << "\n";
    ctx.out.output_info << "Average computation time: " << durf << " seconds.\n";
    ctx.out.output_info << "End of simulation.\n";
    ctx.out.output_info.flush();
    cout << "Average computation time : " << durf << " seconds.\n";
    cout << "End of simulation.\n";

    CloseOutputs(ctx); // new in v.3.1: Close and clear outputs, maybe not necessary as main function terminates shortly after, but maybe it ensures a cleaner communication with file system/within Rcpp
    FreeMem(ctx);      // Free dynamic memory  //! added in oct2013
    return 0;
}

int main(int argc, char *argv[])
{
    try
    {
        return RunTROLL(argc, argv);
    }
    catch (const std::exception &e)
    {
        cerr << "TROLL stopped: " << e.what() << endl;
        return 1;
    }
}
