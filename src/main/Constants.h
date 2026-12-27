#ifndef KELM_CONSTANTS_H
#define KELM_CONSTANTS_H

/// Physical constants and grid dimensions for kELM.
/// Translated from elmpy/core/constants.py (which matches ELM Fortran values).

namespace KELM {

// ---------- Physical constants ----------

constexpr double TFRZ    = 273.15;            // Freezing point of water [K]
constexpr double HFUS    = 3.337e5;           // Latent heat of fusion [J/kg]
constexpr double HVAP    = 2.501e6;           // Latent heat of vaporization [J/kg]
constexpr double HSUB    = HFUS + HVAP;       // Latent heat of sublimation [J/kg]
constexpr double DENICE  = 917.0;             // Density of ice [kg/m³]
constexpr double DENH2O  = 1000.0;            // Density of liquid water [kg/m³]
constexpr double CPLIQ   = 4.188e3;           // Specific heat of water [J/(kg·K)]
constexpr double CPICE   = 2.11727e3;         // Specific heat of ice [J/(kg·K)]
constexpr double TKWAT   = 0.57;              // Thermal conductivity of water [W/(m·K)]
constexpr double TKICE   = 2.290;             // Thermal conductivity of ice [W/(m·K)]
constexpr double TKAIR   = 0.023;             // Thermal conductivity of air [W/(m·K)]
constexpr double ZLND    = 0.01;              // Roughness length for soil [m]
constexpr double ZSNO    = 0.0024;            // Roughness length for snow [m]
constexpr double GRAV    = 9.80616;           // Gravitational acceleration [m/s²]
constexpr double CPAIR   = 1004.64;           // Specific heat of dry air [J/(kg·K)]
constexpr double VKC     = 0.4;               // von Kármán constant [-]
constexpr double SB      = 5.670374419e-8;    // Stefan–Boltzmann constant [W/(m²·K⁴)]
constexpr double CNFAC   = 0.5;              // Crank-Nicolson factor [-]
constexpr double CAPR    = 0.34;              // Tuning factor for soil surface temperature [-]
constexpr double SPVAL   = 1.0e36;            // Special/missing value flag
constexpr double H2OSNO_MAX = 1000.0;         // ELM: elm_varcon h2osno_max -- snow cap [mm]
constexpr double RPI     = 3.14159265358979323846; // Pi (used in frac_sno, FracH2OSfc)

// Gas constants
constexpr double AVOGAD  = 6.02214e26;        // Avogadro's number [1/kmol]
constexpr double BOLTZ   = 1.38065e-23;       // Boltzmann constant [J/K]
constexpr double RGAS    = AVOGAD * BOLTZ;    // Universal gas constant [J/(kmol·K)]
constexpr double MWWV    = 18.016;            // Molecular weight of water vapor [kg/kmol]
constexpr double RWV     = RGAS / MWWV;       // Gas constant for water vapor [J/(kg·K)]
constexpr double ROVERG  = RWV / GRAV * 1000.0; // Roverge for Clausius-Clapeyron [K/m]
constexpr double MWDAIR  = 28.966;            // Molecular weight of dry air [kg/kmol]
constexpr double RAIR    = RGAS / MWDAIR;     // Gas constant for dry air [J/(kg·K)]

constexpr double SECSPDAY = 86400.0;          // Seconds per day

constexpr double SNW_RDS_MIN = 54.526;        // Minimum snow effective radius [μm]

// ---------- Column type codes ----------

constexpr int ICOL_ROOF        = 71;
constexpr int ICOL_SUNWALL     = 72;
constexpr int ICOL_SHADEWALL   = 73;
constexpr int ICOL_ROAD_IMPERV = 74;
constexpr int ICOL_ROAD_PERV   = 75;

// ---------- Landunit type codes ----------

/// Length of ELM's forc_aer_grc second dimension: 3 BC + 3 OC + 8 dust.
constexpr int NFORCAER    = 14;

constexpr int ISTSOIL     = 1;
constexpr int ISTCROP     = 2;
constexpr int ISTICE      = 3;
constexpr int ISTICE_MEC  = 4;
constexpr int ISTDLAK     = 5;
constexpr int ISTWET      = 6;
constexpr int ISTURB_TBD  = 7;
constexpr int ISTURB_HD   = 8;
constexpr int ISTURB_MD   = 9;

// ---------- Grid dimensions ----------

constexpr int NUMRAD   = 2;    // Number of radiation bands (VIS, NIR)
constexpr int NDIR_HORIZON_ANGLE = 8; // ELM: elm_varpar ndir_horizon_angle (fineTOP horizon directions)
constexpr int NLEVSNO  = 5;    // Maximum snow layers
constexpr int NLEVSOI  = 10;   // Number of hydrologically active soil layers
constexpr int NLEVGRND = 15;   // Total soil + bedrock layers
constexpr int NVEGWCS  = 4;    // ELM: elm_varpar nvegwcs — plant water segments (sunlit leaf, shaded leaf, xylem, root)
constexpr int NLEVTOT  = NLEVSNO + NLEVGRND; // Combined snow + soil layers (20)
constexpr int NLEVTOT_P1 = NLEVSNO + 1 + NLEVGRND; // SoilTemperature expanded (21)
constexpr int NLEVLAK  = 10;   // Number of lake layers
constexpr int NLEVURB  = 5;    // Urban building/road layers
constexpr int NUMPFT   = 16;   // Number of PFT types (0..16 = 17 values)

// CanopyFluxes iteration parameters
constexpr int CANOPY_FLUX_ITMAX = 41;  // Maximum Newton-Raphson iterations
constexpr int CANOPY_FLUX_ITMIN = 3;   // Minimum iterations before convergence check

// Radiation band and type enums
enum RadiationBand { VIS = 0, NIR = 1 };
enum RadiationType { DIRECT = 0, DIFFUSE = 1 };

} // namespace KELM

#endif // KELM_CONSTANTS_H
