#include <cstring>
#include <cstdlib>
#include "lookup_tables.hpp"
#include "internal/lookup_tables_cache.hpp"

#include <fstream>
#include <iostream>
#include <filesystem> // C++17 feature

#ifndef TROLL_VERSION
#define TROLL_VERSION "unknown"
#endif

//! Base directory for the LUT cache, following the OS conventions (Linux/macOS/Windows)
//! and the XDG Base Directory specification. The resolution order is:
//!   1. $TROLL_CACHE_DIR           (explicit override, handy for testing / HPC disks)
//!   2. $XDG_CACHE_HOME            (XDG spec; honoured on all platforms)
//!   3. platform default:          Linux/BSD  $HOME/.cache
//!                                 macOS      $HOME/Library/Caches
//!                                 Windows    %LOCALAPPDATA%
//!   4. ./.troll_cache             (last resort when HOME is unset or unwritable)
//! The raw path is `<base>/troll/<TROLL_VERSION>`; caller appends the file name.
static std::filesystem::path LutCacheDirectory()
{
    // 1) explicit override
    if (const char *dir = std::getenv("TROLL_CACHE_DIR"))
    {
        if (*dir)
            return std::filesystem::path(dir);
    }

    // 2) XDG standard
    if (const char *dir = std::getenv("XDG_CACHE_HOME"))
    {
        if (*dir)
            return std::filesystem::path(dir) / "troll" / TROLL_VERSION;
    }

    // 3) platform defaults
    std::filesystem::path base;
#ifdef _WIN32
    if (const char *dir = std::getenv("LOCALAPPDATA"))
        if (*dir)
            base = std::filesystem::path(dir);
#else
    if (const char *home = std::getenv("HOME"))
    {
        if (*home)
        {
#ifdef __APPLE__
            base = std::filesystem::path(home) / "Library" / "Caches";
#else
            base = std::filesystem::path(home) / ".cache";
#endif
        }
    }
#endif
    if (!base.empty())
        return base / "troll" / TROLL_VERSION;

    // 4) last resort: relative to the working directory
    return ".troll_cache";
}

//! The tables depend on the input parameters and on the model version, so the cache
//! file name encodes a hash of the input files and of the compile-time options that
//! change the layout. (A single fixed file name silently reused tables computed for
//! other inputs or another TROLL version.)
//! @param ctx simulation context (input file names)
static std::string LutCacheFile(const Context &ctx)
{
    std::uint64_t hash = 1469598103934665603ULL; // FNV-1a
    auto mix = [&hash](const char *data, std::size_t n)
    {
        for (std::size_t i = 0; i < n; i++)
        {
            hash ^= (unsigned char)data[i];
            hash *= 1099511628211ULL;
        }
    };
    const char *files[] = {ctx.fileio.inputfile, ctx.fileio.inputfile_species, ctx.fileio.inputfile_climate,
                           ctx.fileio.inputfile_daytimevar, ctx.fileio.inputfile_soil};
    for (const char *file : files)
    {
        std::ifstream in(file, std::ios::binary);
        std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        mix(content.data(), content.size());
        mix("|", 1);
    }
    mix(TROLL_VERSION, sizeof(TROLL_VERSION) - 1); // sizeof-1: string literal, skip the NUL
#ifdef WATER    
    mix("WATER", 5);
#endif
#ifdef LCP_alternative
    mix("LCP", 3); // when LCP_alternative is on, the LAImax lookup table is part of the file layout
#endif
    char name[64];
    std::snprintf(name, sizeof(name), "lut_%016llx.bin", (unsigned long long)hash);
    return (LutCacheDirectory() / name).string();
}
//! Format tag at the start of the cache file; caches without it are rejected
static const char LUT_CACHE_MAGIC[8] = {'T', 'R', 'O', 'L', 'L', 'L', 'T', '1'}; // bump when the format changes

// --- Save LUTs to file -------------------------------------------------------

//! Write the lookup tables to the cache file (CACHE_LUT option); false on failure
//! @param ctx simulation context (all model state)
bool SaveLookUpTablesToCache(Context &ctx)
{

    // Create the directory if it doesn't exist
    std::filesystem::path cacheDir = std::filesystem::path(LutCacheFile(ctx)).parent_path();
    if (!std::filesystem::exists(cacheDir))
    {
        std::error_code ec; // do not throw on permission errors; recompute LUTs instead
        if (!std::filesystem::create_directories(cacheDir, ec) && ec)
        {
            std::cerr << "Cannot create LUT cache directory " << cacheDir << " (" << ec.message()
                      << "); LUTs will be recomputed at every run.\n";
            return false;
        }
    }

    const std::string cache_file = LutCacheFile(ctx);
    std::cout << "Writing LUT cache file: " << cache_file << "\n";
    std::ofstream out(cache_file, std::ios::binary);
    if (!out)
    {
        std::cerr << "Cannot open LUT cache for writing: " << cache_file << "\n";
        return false;
    }

    // 0) Format header: caches written by older versions lack the accuracy
    //    scalars below and are rejected (and recomputed) on load.
    out.write(LUT_CACHE_MAGIC, sizeof(LUT_CACHE_MAGIC));

    // 1) Scalar sizes and bin accuracies (inverse of the bin step). The accuracies
    //    map physical temperatures/VPDs/height-ratios to bin indices at runtime
    //    (ctx.lookup.iTaccuracy & co. are set in InitialiseLookUpTables), so they
    //    have to be restored on load: on a cache hit InitialiseLookUpTables is
    //    not called and the scalars would otherwise remain zero.
    out.write((char *)&ctx.lookup.nbTbins, sizeof(ctx.lookup.nbTbins));
    out.write((char *)&ctx.lookup.nbVPDbins, sizeof(ctx.lookup.nbVPDbins));
    out.write((char *)&ctx.lookup.nbHbins, sizeof(ctx.lookup.nbHbins));
    out.write((char *)&ctx.lookup.iTaccuracy, sizeof(ctx.lookup.iTaccuracy));
    out.write((char *)&ctx.lookup.iVPDaccuracy, sizeof(ctx.lookup.iVPDaccuracy));
    out.write((char *)&ctx.lookup.iHaccuracy, sizeof(ctx.lookup.iHaccuracy));

    // 2) Arrays of size ctx.lookup.nbTbins
    out.write((char *)ctx.lookup.LookUp_KmT, ctx.lookup.nbTbins * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_GammaT, ctx.lookup.nbTbins * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_VcmaxT, ctx.lookup.nbTbins * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_JmaxT, ctx.lookup.nbTbins * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_Rleaf, ctx.lookup.nbTbins * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_Rstem, ctx.lookup.nbTbins * sizeof(float));

#ifdef WATER
    // 3) WATER-dependent LUTs
    out.write((char *)ctx.lookup.LookUp_SLOPE, ctx.lookup.nbTbins * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_GRADN, ctx.lookup.nbTbins * sizeof(float));

    // INLR: ctx.lookup.nbTbins × ctx.lookup.nbVPDbins
    for (int i = 1; i < ctx.lookup.nbTbins; ++i)
        out.write((char *)ctx.lookup.LookUp_INLR[i], ctx.lookup.nbVPDbins * sizeof(float));

    // Wind LUT
    out.write((char *)ctx.lookup.LookUp_Wind, ctx.lookup.nbHbins * sizeof(float));
#endif

    // 4) Flux LUTs: all size 80000
    out.write((char *)ctx.lookup.LookUp_flux_absorption, 80000 * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_flux, 80000 * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_ExtinctLW, 80000 * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_VPD, 80000 * sizeof(float));
    out.write((char *)ctx.lookup.LookUp_T, 80000 * sizeof(float));

    // 5) Crown site: 2601 ints
    out.write((char *)ctx.lookup.LookUp_Crown_site, 2601 * sizeof(int));

#ifdef LCP_alternative
    // 6) LAImax LUT (LCP_alternative): one float per (species, intraspecific variant)
    //    Built in InitialiseLookUpLAImax: 10000 * ctx.grid.nbspp values.
    const int LAImax_size = int(ctx.lookup.LookUpLAImax.size());
    out.write((char *)&LAImax_size, sizeof(LAImax_size));
    out.write((char *)ctx.lookup.LookUpLAImax.data(), LAImax_size * sizeof(float));
#endif

    return out.good();
}

// --- Load LUTs from file -----------------------------------------------------

//! Read the lookup tables from the cache file (CACHE_LUT option); false if missing, outdated or unreadable
//! @param ctx simulation context (all model state)
bool LoadLookUpTablesFromCache(Context &ctx)
{
    const std::string cache_file = LutCacheFile(ctx);
    std::ifstream in(cache_file, std::ios::binary);
    if (!in)
    {
        return false;
    }
    std::cout << "Loaded LUTs from cache: " << cache_file << "\n";

    // 0) Format header
    char magic[sizeof(LUT_CACHE_MAGIC)];
    in.read(magic, sizeof(magic));
    if (!in.good() || std::memcmp(magic, LUT_CACHE_MAGIC, sizeof(magic)) != 0) {
        std::cout << "ERROR: Magic header mismatch. Expected: ";
        for (char c : LUT_CACHE_MAGIC) std::cout << std::hex << (int)c << " ";
        std::cout << "\nGot: ";
        for (char c : magic) std::cout << std::hex << (int)c << " ";
        std::cout << "\n";
        return false;
    }

    // 1) Scalar sizes and bin accuracies
    in.read((char *)&ctx.lookup.nbTbins, sizeof(ctx.lookup.nbTbins));
    in.read((char *)&ctx.lookup.nbVPDbins, sizeof(ctx.lookup.nbVPDbins));
    in.read((char *)&ctx.lookup.nbHbins, sizeof(ctx.lookup.nbHbins));
    in.read((char *)&ctx.lookup.iTaccuracy, sizeof(ctx.lookup.iTaccuracy));
    in.read((char *)&ctx.lookup.iVPDaccuracy, sizeof(ctx.lookup.iVPDaccuracy));
    in.read((char *)&ctx.lookup.iHaccuracy, sizeof(ctx.lookup.iHaccuracy));
    if (!in.good()) {
        std::cout << "ERROR: Failed to read scalar sizes. in.eof() = " << in.eof() << ", in.fail() = " << in.fail() << "\n";
        return false;
    }
    if (ctx.lookup.nbTbins <= 0 || ctx.lookup.nbVPDbins <= 0 || ctx.lookup.nbHbins <= 0)
    {
        std::cout << "ERROR: Invalid bin counts in cache (nbTbins=" << ctx.lookup.nbTbins
                  << ", nbVPDbins=" << ctx.lookup.nbVPDbins << ", nbHbins=" << ctx.lookup.nbHbins << ")\n";
        return false;
    }
    if (ctx.lookup.iTaccuracy <= 0.0f || ctx.lookup.iVPDaccuracy <= 0.0f || ctx.lookup.iHaccuracy <= 0.0f)
    {
        std::cout << "ERROR: Invalid bin accuracies in cache (iTaccuracy=" << ctx.lookup.iTaccuracy
                  << ", iVPDaccuracy=" << ctx.lookup.iVPDaccuracy << ", iHaccuracy=" << ctx.lookup.iHaccuracy << ")\n";
        return false;
    }

    // 2) Allocate raw arrays
    ctx.lookup.LookUp_KmT = new float[ctx.lookup.nbTbins];
    ctx.lookup.LookUp_GammaT = new float[ctx.lookup.nbTbins];
    ctx.lookup.LookUp_VcmaxT = new float[ctx.lookup.nbTbins];
    ctx.lookup.LookUp_JmaxT = new float[ctx.lookup.nbTbins];
    ctx.lookup.LookUp_Rleaf = new float[ctx.lookup.nbTbins];
    ctx.lookup.LookUp_Rstem = new float[ctx.lookup.nbTbins];

#ifdef WATER
    ctx.lookup.LookUp_SLOPE = new float[ctx.lookup.nbTbins];
    ctx.lookup.LookUp_GRADN = new float[ctx.lookup.nbTbins];

    ctx.lookup.LookUp_INLR = new float *[ctx.lookup.nbTbins](); // () : row pointers start as nullptr (row 0 is never allocated), matches InitialiseLookUpTables
    for (int i = 1; i < ctx.lookup.nbTbins; i++)
        ctx.lookup.LookUp_INLR[i] = new float[ctx.lookup.nbVPDbins];

    ctx.lookup.LookUp_Wind = new float[ctx.lookup.nbHbins];
#endif

    ctx.lookup.LookUp_flux_absorption = new float[80000];
    ctx.lookup.LookUp_flux = new float[80000];
    ctx.lookup.LookUp_ExtinctLW = new float[80000];
    ctx.lookup.LookUp_VPD = new float[80000];
    ctx.lookup.LookUp_T = new float[80000];
    // ctx.lookup.LookUp_Crown_site is a static array; no allocation needed.

    // 3) Read back LUT data
    in.read((char *)ctx.lookup.LookUp_KmT, ctx.lookup.nbTbins * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_GammaT, ctx.lookup.nbTbins * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_VcmaxT, ctx.lookup.nbTbins * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_JmaxT, ctx.lookup.nbTbins * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_Rleaf, ctx.lookup.nbTbins * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_Rstem, ctx.lookup.nbTbins * sizeof(float));

#ifdef WATER
    in.read((char *)ctx.lookup.LookUp_SLOPE, ctx.lookup.nbTbins * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_GRADN, ctx.lookup.nbTbins * sizeof(float));

    for (int i = 1; i < ctx.lookup.nbTbins; ++i) {
        in.read((char *)ctx.lookup.LookUp_INLR[i], ctx.lookup.nbVPDbins * sizeof(float));
    }

    in.read((char *)ctx.lookup.LookUp_Wind, ctx.lookup.nbHbins * sizeof(float));
#endif

    in.read((char *)ctx.lookup.LookUp_flux_absorption, 80000 * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_flux, 80000 * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_ExtinctLW, 80000 * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_VPD, 80000 * sizeof(float));
    in.read((char *)ctx.lookup.LookUp_T, 80000 * sizeof(float));

    in.read((char *)ctx.lookup.LookUp_Crown_site, 2601 * sizeof(int));

#ifdef LCP_alternative
    // 6) LAImax LUT (LCP_alternative): one float per (species, intraspecific variant)
    int LAImax_size = 0;
    in.read((char *)&LAImax_size, sizeof(LAImax_size));
    if (LAImax_size > 0)
    {
        ctx.lookup.LookUpLAImax.resize(LAImax_size);
        in.read((char *)ctx.lookup.LookUpLAImax.data(), LAImax_size * sizeof(float));
    }
    if (LAImax_size != 10000 * ctx.grid.nbspp)
    {
        std::cout << "ERROR: LAImax cache size mismatch (cache=" << LAImax_size
                  << ", expected=" << 10000 * ctx.grid.nbspp << ")\n";
        return false;
    }
#endif

    return in.good();
}
