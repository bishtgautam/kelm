! Fortran module interface for kELM library
module kelm_mod
  use iso_c_binding
  implicit none

  ! Opaque handle type — represents the whole ELM model
  type, bind(C) :: kELMType
    type(c_ptr) :: ptr = c_null_ptr
  end type kELMType

  ! Error codes (must match kELMErrorCode enum in kELM.h)
  integer(c_int), parameter :: KELM_SUCCESS              = 0
  integer(c_int), parameter :: KELM_ERR_INVALID_ARGUMENT = 1
  integer(c_int), parameter :: KELM_ERR_NOT_INITIALIZED  = 2
  integer(c_int), parameter :: KELM_ERR_INTERNAL         = 3

  ! Restart classes (must match kELMRestartClass in kELM.h)
  integer(c_int), parameter :: KELM_RESTART_CLASS_STATE   = 1
  integer(c_int), parameter :: KELM_RESTART_CLASS_INIT    = 2
  integer(c_int), parameter :: KELM_RESTART_CLASS_SCRATCH = 3
  integer(c_int), parameter :: KELM_ERR_SIZE_MISMATCH    = 4
  integer(c_int), parameter :: KELM_ERR_BALANCE          = 5  ! kELMRunStep: over ELM's stop limit
  integer, parameter :: KELM_NBALANCE = 6                     ! kELMGetBalanceError's checks

  ! One model step (kELM.h, "One model step"; must match it).
  integer(c_int), parameter :: KELM_NKERNEL = 26, KELM_NTIMER = 17
  integer(c_int), parameter :: KELM_STAGE_STATE_IN = 1, KELM_STAGE_URBAN_IN = 2, &
       KELM_STAGE_SNOW_PRE = 3, KELM_STAGE_POST_CANHYDRO = 4, KELM_STAGE_SNOW_POST = 5, &
       KELM_STAGE_POST_CANFLUX = 6, KELM_STAGE_URBAN_FLUX = 7, KELM_STAGE_PRE_SOILTEMP = 8, &
       KELM_STAGE_PRE_SOILFLUX = 9, KELM_STAGE_PRE_INFIL = 10, KELM_STAGE_SOILWATER = 11, &
       KELM_STAGE_URBAN_OUT = 12, KELM_STAGE_FLUXES_OUT = 13, KELM_STAGE_WBAL_BEGIN = 14, &
       KELM_STAGE_WBAL_MARK = 100, KELM_STAGE_TIMER_START = 200, KELM_STAGE_TIMER_STOP = 300

  !> kELMStepInputs (kELM.h): doubles first, then flags as 0/1.
  type, bind(C) :: kELMStepInputs
    real(c_double) :: dtime = 0.0_c_double
    real(c_double) :: declinp1 = 0.0_c_double
    real(c_double) :: declin = 0.0_c_double
    real(c_double) :: co2_ppmv = 0.0_c_double
    real(c_double) :: dayspyr = 365.0_c_double
    real(c_double) :: declin_init = 0.0_c_double, declinm1_init = 0.0_c_double
    integer(c_int) :: nstep = 0
    integer(c_int) :: month = 1, day = 1
    integer(c_int) :: t10_period = 0
    integer(c_int) :: doalb = 0
    integer(c_int) :: do_albedo = 0
    integer(c_int) :: do_photosynthesis = 0
    integer(c_int) :: root_stress = 0
    integer(c_int) :: soil_built = 0
    integer(c_int) :: subgrid_built = 0
    integer(c_int) :: lake_built = 0
    integer(c_int) :: urban_built = 0
    integer(c_int) :: cal_year = 1, cal_month = 1, cal_day = 1, cal_tod = 0
    integer(c_int) :: bgc_first_step = 0
  end type kELMStepInputs

  ! ----------------------------------------------------------------
  ! Low-level C interface declarations (private)
  ! ----------------------------------------------------------------
  interface

    ! --- Lifecycle ---

    subroutine kELMCreate_C(numNaturalColumns, numNaturalPatches, &
                              numUrbanLandunits, state, status) &
        bind(C, name="kELMCreate")
      import :: c_ptr, c_int
      integer(c_int), value :: numNaturalColumns
      integer(c_int), value :: numNaturalPatches
      integer(c_int), value :: numUrbanLandunits
      type(c_ptr)           :: state
      integer(c_int)        :: status
    end subroutine kELMCreate_C

    subroutine kELMDestroy_C(state, status) &
        bind(C, name="kELMDestroy")
      import :: c_ptr, c_int
      type(c_ptr)    :: state
      integer(c_int) :: status
    end subroutine kELMDestroy_C

    ! --- Column-level setters (1-D integer) ---

    subroutine kELMSetSnl_C(elm, values, length, status) &
        bind(C, name="kELMSetSnl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSnl_C

    ! --- Column-level setters (1-D real) ---

    subroutine kELMSetSnowDepth_C(elm, values, length, status) &
        bind(C, name="kELMSetSnowDepth")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSnowDepth_C

    subroutine kELMSetFracSno_C(elm, values, length, status) &
        bind(C, name="kELMSetFracSno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFracSno_C

    ! --- Column-level setters (2-D real) ---

    subroutine kELMSetModalAer_C(elm, on, status) bind(C, name="kELMSetModalAer")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: on
      integer(c_int)        :: status
    end subroutine kELMSetModalAer_C

    subroutine kELMSetSnicarBcEnhancement_C(elm, bcint_enh, status) &
        bind(C, name="kELMSetSnicarBcEnhancement")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: bcint_enh
      integer(c_int)     :: status
    end subroutine kELMSetSnicarBcEnhancement_C

    subroutine kELMSetSnicarAerosolOptics_C(elm, ss_alb, asm_prm, ext_cff, status) &
        bind(C, name="kELMSetSnicarAerosolOptics")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: ss_alb, asm_prm, ext_cff
      integer(c_int)     :: status
    end subroutine kELMSetSnicarAerosolOptics_C

    subroutine kELMSetForcAer_C(elm, values, sz, status) &
        bind(C, name="kELMSetForcAer")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetForcAer_C

    subroutine kELMSetAlbgrd_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbgrd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbgrd_C

    subroutine kELMSetAlbgri_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbgri")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbgri_C

    subroutine kELMSetAlbsod_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbsod")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbsod_C

    subroutine kELMSetAlbsoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbsoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbsoi_C

    subroutine kELMSetAlbsndHst_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbsndHst")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbsndHst_C

    subroutine kELMSetAlbsniHst_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbsniHst")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbsniHst_C

    subroutine kELMSetTSoisnoSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetTSoisnoSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTSoisnoSoi_C

    subroutine kELMSetMssBcphi_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssBcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssBcphi_C

    subroutine kELMSetMssBcpho_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssBcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssBcpho_C

    subroutine kELMSetMssOcphi_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssOcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssOcphi_C

    subroutine kELMSetMssOcpho_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssOcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssOcpho_C

    subroutine kELMSetMssDst1_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssDst1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssDst1_C

    subroutine kELMSetMssDst2_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssDst2")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssDst2_C

    subroutine kELMSetMssDst3_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssDst3")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssDst3_C

    subroutine kELMSetMssDst4_C(elm, values, sz, status) &
        bind(C, name="kELMSetMssDst4")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMssDst4_C

    subroutine kELMSetSnwRds_C(elm, values, sz, status) &
        bind(C, name="kELMSetSnwRds")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetSnwRds_C

    subroutine kELMGetTSoisnoSno_C(elm, values, sz, status) &
        bind(C, name="kELMGetTSoisnoSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetTSoisnoSno_C

    subroutine kELMGetH2osoiLiqSno_C(elm, values, sz, status) &
        bind(C, name="kELMGetH2osoiLiqSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetH2osoiLiqSno_C

    subroutine kELMGetH2osoiIceSno_C(elm, values, sz, status) &
        bind(C, name="kELMGetH2osoiIceSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetH2osoiIceSno_C

    subroutine kELMGetDzSno_C(elm, values, sz, status) &
        bind(C, name="kELMGetDzSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetDzSno_C

    subroutine kELMGetSnwRds_C(elm, values, sz, status) &
        bind(C, name="kELMGetSnwRds")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetSnwRds_C

    subroutine kELMGetMssBcphi_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssBcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssBcphi_C

    subroutine kELMGetMssBcpho_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssBcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssBcpho_C

    subroutine kELMGetMssOcphi_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssOcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssOcphi_C

    subroutine kELMGetMssOcpho_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssOcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssOcpho_C

    subroutine kELMGetMssDst1_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssDst1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssDst1_C

    subroutine kELMGetMssDst2_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssDst2")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssDst2_C

    subroutine kELMGetMssDst3_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssDst3")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssDst3_C

    subroutine kELMGetMssDst4_C(elm, values, sz, status) &
        bind(C, name="kELMGetMssDst4")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetMssDst4_C

    subroutine kELMSetTSoisnoSno_C(elm, values, sz, status) &
        bind(C, name="kELMSetTSoisnoSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTSoisnoSno_C

    subroutine kELMSetH2osoiLiqSno_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiLiqSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiLiqSno_C

    subroutine kELMSetH2osoiIceSno_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiIceSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiIceSno_C

    subroutine kELMSetDzSno_C(elm, values, sz, status) &
        bind(C, name="kELMSetDzSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetDzSno_C

    subroutine kELMSetQflxSnofrzLyr_C(elm, values, sz, status) &
        bind(C, name="kELMSetQflxSnofrzLyr")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetQflxSnofrzLyr_C

    subroutine kELMSetSnicarOptics_C(elm, a1, a2, a3, a4, a5, a6, status) &
        bind(C, name="kELMSetSnicarOptics")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: a1, a2, a3, a4, a5, a6
      integer(c_int)     :: status
    end subroutine kELMSetSnicarOptics_C

    subroutine kELMSetSnowAgeTables_C(elm, tau, kappa, drdt0, status) &
        bind(C, name="kELMSetSnowAgeTables")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: tau, kappa, drdt0
      integer(c_int)     :: status
    end subroutine kELMSetSnowAgeTables_C

    subroutine kELMSnowAgeGrainNatural_C(elm, status) &
        bind(C, name="kELMSnowAgeGrainNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMSnowAgeGrainNatural_C

    subroutine kELMSetFlxAbsdv_C(elm, values, sz, status) &
        bind(C, name="kELMSetFlxAbsdv")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFlxAbsdv_C

    subroutine kELMSetFlxAbsdn_C(elm, values, sz, status) &
        bind(C, name="kELMSetFlxAbsdn")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFlxAbsdn_C

    subroutine kELMSetFlxAbsiv_C(elm, values, sz, status) &
        bind(C, name="kELMSetFlxAbsiv")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFlxAbsiv_C

    subroutine kELMSetFlxAbsin_C(elm, values, sz, status) &
        bind(C, name="kELMSetFlxAbsin")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFlxAbsin_C

    ! --- Patch-level setters (1-D integer) ---

    subroutine kELMSetPatchColumn_C(elm, values, length, status) &
        bind(C, name="kELMSetPatchColumn")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetPatchColumn_C

    ! --- Patch-level setters (2-D real) ---

    subroutine kELMSetForcSolad_C(elm, values, sz, status) &
        bind(C, name="kELMSetForcSolad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetForcSolad_C

    subroutine kELMSetForcSolai_C(elm, values, sz, status) &
        bind(C, name="kELMSetForcSolai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetForcSolai_C

    subroutine kELMSetAlbd_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbd_C

    subroutine kELMSetAlbi_C(elm, values, sz, status) &
        bind(C, name="kELMSetAlbi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetAlbi_C

    subroutine kELMSetFabd_C(elm, values, sz, status) &
        bind(C, name="kELMSetFabd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFabd_C

    subroutine kELMSetFabi_C(elm, values, sz, status) &
        bind(C, name="kELMSetFabi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFabi_C

    subroutine kELMSetFtdd_C(elm, values, sz, status) &
        bind(C, name="kELMSetFtdd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFtdd_C

    subroutine kELMSetFtid_C(elm, values, sz, status) &
        bind(C, name="kELMSetFtid")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFtid_C

    subroutine kELMSetFtii_C(elm, values, sz, status) &
        bind(C, name="kELMSetFtii")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetFtii_C

    ! --- Patch-level setters (1-D real) ---

    subroutine kELMSetElai_C(elm, values, length, status) &
        bind(C, name="kELMSetElai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetElai_C

    subroutine kELMSetFsun_C(elm, values, length, status) &
        bind(C, name="kELMSetFsun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFsun_C

    ! --- Physics ---

    subroutine kELMComputeSurfaceRadiation_C(elm, status) &
        bind(C, name="kELMComputeSurfaceRadiation")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeSurfaceRadiation_C

    ! --- Getters (1-D real) ---

    subroutine kELMGetFsa_C(elm, values, length, status) &
        bind(C, name="kELMGetFsa")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsa_C

    subroutine kELMGetFsr_C(elm, values, length, status) &
        bind(C, name="kELMGetFsr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsr_C

    subroutine kELMGetSabv_C(elm, values, length, status) &
        bind(C, name="kELMGetSabv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSabv_C

    subroutine kELMGetSabg_C(elm, values, length, status) &
        bind(C, name="kELMGetSabg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSabg_C

    subroutine kELMGetParveg_C(elm, values, length, status) &
        bind(C, name="kELMGetParveg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetParveg_C

    ! --- Urban landunit setters (1-D real) ---

    subroutine kELMSetUrbanCanyonHWR_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanCanyonHWR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanCanyonHWR_C

    subroutine kELMSetUrbanWtRoadPerv_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanWtRoadPerv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanWtRoadPerv_C

    subroutine kELMSetUrbanViewFactorSR_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanViewFactorSR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanViewFactorSR_C

    subroutine kELMSetUrbanViewFactorSW_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanViewFactorSW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanViewFactorSW_C

    subroutine kELMSetUrbanViewFactorWR_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanViewFactorWR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanViewFactorWR_C

    subroutine kELMSetUrbanViewFactorRW_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanViewFactorRW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanViewFactorRW_C

    subroutine kELMSetUrbanViewFactorWW_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanViewFactorWW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanViewFactorWW_C

    subroutine kELMSetUrbanEmissivityRoof_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanEmissivityRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanEmissivityRoof_C

    subroutine kELMSetUrbanEmissivityWall_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanEmissivityWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanEmissivityWall_C

    subroutine kELMSetUrbanEmissivityImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanEmissivityImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanEmissivityImpRoad_C

    subroutine kELMSetUrbanEmissivityPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanEmissivityPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanEmissivityPerRoad_C

    subroutine kELMSetUrbanTempRoof_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanTempRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanTempRoof_C

    subroutine kELMSetUrbanTempSunWall_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanTempSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanTempSunWall_C

    subroutine kELMSetUrbanTempShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanTempShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanTempShadeWall_C

    subroutine kELMSetUrbanTempImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanTempImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanTempImpRoad_C

    subroutine kELMSetUrbanTempPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanTempPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanTempPerRoad_C

    subroutine kELMSetUrbanForcLwDown_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcLwDown")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcLwDown_C

    subroutine kELMSetUrbanFracSnoRoof_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanFracSnoRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanFracSnoRoof_C

    subroutine kELMSetUrbanFracSnoImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanFracSnoImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanFracSnoImpRoad_C

    subroutine kELMSetUrbanFracSnoPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanFracSnoPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanFracSnoPerRoad_C

    ! --- Urban landunit setters (2-D real) ---

    subroutine kELMSetUrbanForcSolad_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanForcSolad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanForcSolad_C

    subroutine kELMSetUrbanForcSolai_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanForcSolai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanForcSolai_C

    subroutine kELMSetUrbanSabsDirRoof_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDirRoof")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDirRoof_C

    subroutine kELMSetUrbanSabsDifRoof_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDifRoof")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDifRoof_C

    subroutine kELMSetUrbanSabsDirSunWall_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDirSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDirSunWall_C

    subroutine kELMSetUrbanSabsDifSunWall_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDifSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDifSunWall_C

    subroutine kELMSetUrbanSabsDirShadeWall_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDirShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDirShadeWall_C

    subroutine kELMSetUrbanSabsDifShadeWall_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDifShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDifShadeWall_C

    subroutine kELMSetUrbanSabsDirImpRoad_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDirImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDirImpRoad_C

    subroutine kELMSetUrbanSabsDifImpRoad_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDifImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDifImpRoad_C

    subroutine kELMSetUrbanSabsDirPerRoad_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDirPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDirPerRoad_C

    subroutine kELMSetUrbanSabsDifPerRoad_C(elm, values, sz, status) &
        bind(C, name="kELMSetUrbanSabsDifPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetUrbanSabsDifPerRoad_C

    ! --- Urban landunit getters (1-D real) ---

    subroutine kELMGetUrbanNetLwRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanNetLwRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanNetLwRoof_C

    subroutine kELMGetUrbanNetLwSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanNetLwSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanNetLwSunWall_C

    subroutine kELMGetUrbanNetLwShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanNetLwShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanNetLwShadeWall_C

    subroutine kELMGetUrbanNetLwImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanNetLwImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanNetLwImpRoad_C

    subroutine kELMGetUrbanNetLwPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanNetLwPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanNetLwPerRoad_C

    subroutine kELMGetUrbanUpLwRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanUpLwRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanUpLwRoof_C

    subroutine kELMGetUrbanUpLwSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanUpLwSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanUpLwSunWall_C

    subroutine kELMGetUrbanUpLwShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanUpLwShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanUpLwShadeWall_C

    subroutine kELMGetUrbanUpLwImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanUpLwImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanUpLwImpRoad_C

    subroutine kELMGetUrbanUpLwPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanUpLwPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanUpLwPerRoad_C

    subroutine kELMGetUrbanSabgRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanSabgRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanSabgRoof_C

    subroutine kELMGetUrbanSabgSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanSabgSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanSabgSunWall_C

    subroutine kELMGetUrbanSabgShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanSabgShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanSabgShadeWall_C

    subroutine kELMGetUrbanSabgImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanSabgImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanSabgImpRoad_C

    subroutine kELMGetUrbanSabgPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanSabgPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanSabgPerRoad_C

    subroutine kELMGetUrbanFsaRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaRoof_C

    subroutine kELMGetUrbanFsaSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaSunWall_C

    subroutine kELMGetUrbanFsaShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaShadeWall_C

    subroutine kELMGetUrbanFsaImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaImpRoad_C

    subroutine kELMGetUrbanFsaPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaPerRoad_C

    subroutine kELMGetUrbanFsaURoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaURoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaURoof_C

    subroutine kELMGetUrbanFsaUSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaUSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaUSunWall_C

    subroutine kELMGetUrbanFsaUShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaUShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaUShadeWall_C

    subroutine kELMGetUrbanFsaUImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaUImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaUImpRoad_C

    subroutine kELMGetUrbanFsaUPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanFsaUPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanFsaUPerRoad_C

    ! --- Urban Physics ---

    subroutine kELMComputeUrbanRadiation_C(elm, status) &
        bind(C, name="kELMComputeUrbanRadiation")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeUrbanRadiation_C

    ! ==================================================================
    !  CanopyHydrology — column-level setters (1-D real)
    ! ==================================================================

    subroutine kELMSetH2osno_C(elm, values, length, status) &
        bind(C, name="kELMSetH2osno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetH2osno_C

    subroutine kELMSetIntSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetIntSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetIntSnow_C

    subroutine kELMSetFracSnoEff_C(elm, values, length, status) &
        bind(C, name="kELMSetFracSnoEff")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFracSnoEff_C

    subroutine kELMSetH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetH2osfc_C

    subroutine kELMSetMicroSigma_C(elm, values, length, status) &
        bind(C, name="kELMSetMicroSigma")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetMicroSigma_C

    subroutine kELMSetNMelt_C(elm, values, length, status) &
        bind(C, name="kELMSetNMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetNMelt_C

    subroutine kELMSetTGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetTGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetTGrnd_C

    subroutine kELMSetQflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxSnowMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxSnowMelt_C

    subroutine kELMSetForcTCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcTCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcTCol_C

    ! CanopyHydrology — column-level setters (1-D integer)

    subroutine kELMSetDoCapsnow_C(elm, values, length, status) &
        bind(C, name="kELMSetDoCapsnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDoCapsnow_C

    ! CanopyHydrology — patch-level setters (1-D real)

    subroutine kELMSetEsai_C(elm, values, length, status) &
        bind(C, name="kELMSetEsai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetEsai_C

    subroutine kELMSetDewmx_C(elm, values, length, status) &
        bind(C, name="kELMSetDewmx")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDewmx_C

    subroutine kELMSetH2ocan_C(elm, values, length, status) &
        bind(C, name="kELMSetH2ocan")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetH2ocan_C

    subroutine kELMSetForcRain_C(elm, values, length, status) &
        bind(C, name="kELMSetForcRain")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcRain_C

    subroutine kELMSetForcSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetForcSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcSnow_C

    subroutine kELMSetForcT_C(elm, values, length, status) &
        bind(C, name="kELMSetForcT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcT_C

    subroutine kELMSetWtcol_C(elm, values, length, status) &
        bind(C, name="kELMSetWtcol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetWtcol_C

    ! CanopyHydrology — patch-level setters (1-D integer)

    subroutine kELMSetFracVegNosno_C(elm, values, length, status) &
        bind(C, name="kELMSetFracVegNosno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFracVegNosno_C

    subroutine kELMSetPatchItype_C(elm, values, length, status) &
        bind(C, name="kELMSetPatchItype")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetPatchItype_C

    ! ==================================================================
    !  CanopyHydrology — column-level getters (1-D real)
    ! ==================================================================

    subroutine kELMGetH2osno_C(elm, values, length, status) &
        bind(C, name="kELMGetH2osno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetH2osno_C

    subroutine kELMGetSnowDepth_C(elm, values, length, status) &
        bind(C, name="kELMGetSnowDepth")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSnowDepth_C

    subroutine kELMGetIntSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetIntSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetIntSnow_C

    subroutine kELMGetQflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxSnowMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxSnowMelt_C

    subroutine kELMGetFracSno_C(elm, values, length, status) &
        bind(C, name="kELMGetFracSno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFracSno_C

    subroutine kELMGetFracSnoEff_C(elm, values, length, status) &
        bind(C, name="kELMGetFracSnoEff")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFracSnoEff_C

    subroutine kELMGetFracH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetFracH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFracH2osfc_C

    subroutine kELMGetH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetH2osfc_C

    subroutine kELMGetQflxRainGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxRainGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxRainGrnd_C

    subroutine kELMGetQflxSnowGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxSnowGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxSnowGrnd_C

    ! CanopyHydrology — column-level getters (1-D integer)

    subroutine kELMGetSnl_C(elm, values, length, status) &
        bind(C, name="kELMGetSnl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSnl_C

    ! ==================================================================
    !  CanopyHydrology — patch-level getters (1-D real)
    ! ==================================================================

    subroutine kELMGetH2ocan_C(elm, values, length, status) &
        bind(C, name="kELMGetH2ocan")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetH2ocan_C

    subroutine kELMGetQflxPrecIntr_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxPrecIntr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxPrecIntr_C

    subroutine kELMGetQflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxPrecGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxPrecGrnd_C

    subroutine kELMGetQflxRainGrndPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxRainGrndPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxRainGrndPatch_C

    subroutine kELMGetQflxSnowGrndPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxSnowGrndPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxSnowGrndPatch_C

    subroutine kELMGetFwet_C(elm, values, length, status) &
        bind(C, name="kELMGetFwet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFwet_C

    subroutine kELMGetFdry_C(elm, values, length, status) &
        bind(C, name="kELMGetFdry")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFdry_C

    ! ==================================================================
    !  CanopyHydrology — Physics
    ! ==================================================================

    subroutine kELMComputeCanopyHydrology_C(elm, dtime, status) &
        bind(C, name="kELMComputeCanopyHydrology")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeCanopyHydrology_C

    ! ==================================================================
    !  CanopySunShadeFractions — Setters (patch-level inputs)
    ! ==================================================================

    subroutine kELMSetTlaiZ_C(elm, values, length, status) &
        bind(C, name="kELMSetTlaiZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetTlaiZ_C

    subroutine kELMSetFsunZ_C(elm, values, length, status) &
        bind(C, name="kELMSetFsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFsunZ_C

    subroutine kELMSetFabdSunZ_C(elm, values, length, status) &
        bind(C, name="kELMSetFabdSunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFabdSunZ_C

    subroutine kELMSetFabdShaZ_C(elm, values, length, status) &
        bind(C, name="kELMSetFabdShaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFabdShaZ_C

    subroutine kELMSetFabiSunZ_C(elm, values, length, status) &
        bind(C, name="kELMSetFabiSunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFabiSunZ_C

    subroutine kELMSetFabiShaZ_C(elm, values, length, status) &
        bind(C, name="kELMSetFabiShaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFabiShaZ_C

    subroutine kELMSetNrad_C(elm, values, length, status) &
        bind(C, name="kELMSetNrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetNrad_C

    ! ==================================================================
    !  CanopySunShadeFractions — Getters (patch-level outputs)
    ! ==================================================================

    subroutine kELMGetParsunZ_C(elm, values, length, status) &
        bind(C, name="kELMGetParsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetParsunZ_C

    subroutine kELMGetParshaZ_C(elm, values, length, status) &
        bind(C, name="kELMGetParshaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetParshaZ_C

    subroutine kELMGetLaisunZ_C(elm, values, length, status) &
        bind(C, name="kELMGetLaisunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLaisunZ_C

    subroutine kELMGetLaishaZ_C(elm, values, length, status) &
        bind(C, name="kELMGetLaishaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLaishaZ_C

    subroutine kELMGetLaisun_C(elm, values, length, status) &
        bind(C, name="kELMGetLaisun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLaisun_C

    subroutine kELMGetLaisha_C(elm, values, length, status) &
        bind(C, name="kELMGetLaisha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLaisha_C

    ! ==================================================================
    !  CanopySunShadeFractions — Physics
    ! ==================================================================

    subroutine kELMComputeCanopySunShadeFractions_C(elm, status) &
        bind(C, name="kELMComputeCanopySunShadeFractions")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeCanopySunShadeFractions_C

    ! ==================================================================
    !  CanopyTemperature — Column-level setters
    ! ==================================================================

    subroutine kELMSetTH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetTH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetTH2osfc_C

    subroutine kELMSetTSoisno_C(elm, values, sz, status) &
        bind(C, name="kELMSetTSoisno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTSoisno_C

    subroutine kELMSetH2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiLiq")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiLiq_C

    subroutine kELMSetH2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiIce")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiIce_C

    subroutine kELMSetDz_C(elm, values, sz, status) &
        bind(C, name="kELMSetDz")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetDz_C

    subroutine kELMSetWatsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetWatsat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetWatsat_C

    subroutine kELMSetWatfc_C(elm, values, sz, status) &
        bind(C, name="kELMSetWatfc")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetWatfc_C

    subroutine kELMSetSucsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetSucsat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetSucsat_C

    subroutine kELMSetBsw_C(elm, values, sz, status) &
        bind(C, name="kELMSetBsw")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetBsw_C

    subroutine kELMSetSmpmin_C(elm, values, length, status) &
        bind(C, name="kELMSetSmpmin")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSmpmin_C

    subroutine kELMSetForcPbotCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcPbotCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcPbotCol_C

    subroutine kELMSetForcQCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcQCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcQCol_C

    subroutine kELMSetForcThCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcThCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcThCol_C

    ! ==================================================================
    !  CanopyTemperature — Patch-level setters
    ! ==================================================================

    subroutine kELMSetHtop_C(elm, values, length, status) &
        bind(C, name="kELMSetHtop")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHtop_C

    subroutine kELMSetForcHgtPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetForcHgtPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcHgtPatch_C

    ! ==================================================================
    !  CanopyTemperature — PFT parameter setters
    ! ==================================================================

    subroutine kELMSetZ0mrPft_C(elm, values, length, status) &
        bind(C, name="kELMSetZ0mrPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZ0mrPft_C

    subroutine kELMSetDisplarPft_C(elm, values, length, status) &
        bind(C, name="kELMSetDisplarPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDisplarPft_C

    ! ==================================================================
    !  CanopyTemperature — Column-level getters
    ! ==================================================================

    subroutine kELMGetTGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetTGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTGrnd_C

    subroutine kELMGetEmg_C(elm, values, length, status) &
        bind(C, name="kELMGetEmg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEmg_C

    subroutine kELMGetHtvp_C(elm, values, length, status) &
        bind(C, name="kELMGetHtvp")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHtvp_C

    subroutine kELMGetZii_C(elm, values, length, status) &
        bind(C, name="kELMGetZii")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZii_C

    subroutine kELMGetZ0mg_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0mg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0mg_C

    subroutine kELMGetZ0hg_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0hg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0hg_C

    subroutine kELMGetZ0qg_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0qg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0qg_C

    subroutine kELMGetQg_C(elm, values, length, status) &
        bind(C, name="kELMGetQg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQg_C

    subroutine kELMGetQgSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetQgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQgSnow_C

    subroutine kELMGetQgSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetQgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQgSoil_C

    subroutine kELMGetQgH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetQgH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQgH2osfc_C

    subroutine kELMGetDqgdT_C(elm, values, length, status) &
        bind(C, name="kELMGetDqgdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetDqgdT_C

    subroutine kELMGetSoilalpha_C(elm, values, length, status) &
        bind(C, name="kELMGetSoilalpha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSoilalpha_C

    subroutine kELMGetSoilbeta_C(elm, values, length, status) &
        bind(C, name="kELMGetSoilbeta")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSoilbeta_C

    subroutine kELMGetTSsbef_C(elm, values, sz, status) &
        bind(C, name="kELMGetTSsbef")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetTSsbef_C

    subroutine kELMGetTH2osfcBef_C(elm, values, length, status) &
        bind(C, name="kELMGetTH2osfcBef")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTH2osfcBef_C

    subroutine kELMGetThv_C(elm, values, length, status) &
        bind(C, name="kELMGetThv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetThv_C

    ! ==================================================================
    !  CanopyTemperature — Patch-level getters
    ! ==================================================================

    subroutine kELMGetEmv_C(elm, values, length, status) &
        bind(C, name="kELMGetEmv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEmv_C

    subroutine kELMGetThm_C(elm, values, length, status) &
        bind(C, name="kELMGetThm")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetThm_C

    subroutine kELMGetZ0m_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0m_C

    subroutine kELMGetZ0mv_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0mv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0mv_C

    subroutine kELMGetZ0hv_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0hv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0hv_C

    subroutine kELMGetZ0qv_C(elm, values, length, status) &
        bind(C, name="kELMGetZ0qv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZ0qv_C

    subroutine kELMGetDispla_C(elm, values, length, status) &
        bind(C, name="kELMGetDispla")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetDispla_C

    subroutine kELMGetForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetForcHgtUPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetForcHgtUPatch_C

    subroutine kELMGetForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetForcHgtTPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetForcHgtTPatch_C

    subroutine kELMGetForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetForcHgtQPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetForcHgtQPatch_C

    subroutine kELMGetEflxShTot_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxShTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxShTot_C

    subroutine kELMGetEflxLhTot_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxLhTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxLhTot_C

    subroutine kELMGetCgrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetCgrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetCgrnd_C

    subroutine kELMGetCgrnds_C(elm, values, length, status) &
        bind(C, name="kELMGetCgrnds")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetCgrnds_C

    subroutine kELMGetCgrndl_C(elm, values, length, status) &
        bind(C, name="kELMGetCgrndl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetCgrndl_C

    subroutine kELMGetQflxEvapTot_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvapTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvapTot_C

    subroutine kELMGetQflxEvapVeg_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvapVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvapVeg_C

    subroutine kELMSetQflxTranVegCol_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxTranVegCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxTranVegCol_C

    subroutine kELMGetQflxTranVeg_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxTranVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxTranVeg_C

    subroutine kELMGetEflxShVeg_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxShVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxShVeg_C

    ! ==================================================================
    !  CanopyTemperature — Physics
    ! ==================================================================

    subroutine kELMComputeCanopyTemperature_C(elm, status) &
        bind(C, name="kELMComputeCanopyTemperature")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeCanopyTemperature_C

    ! ==================================================================
    !  CanopyTemperature → BareGroundFluxes bridge setters
    ! ==================================================================

    subroutine kELMSetThv_C(elm, values, length, status) &
        bind(C, name="kELMSetThv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetThv_C

    subroutine kELMSetZii_C(elm, values, length, status) &
        bind(C, name="kELMSetZii")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZii_C

    subroutine kELMSetEmg_C(elm, values, length, status) &
        bind(C, name="kELMSetEmg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetEmg_C

    subroutine kELMSetHtvp_C(elm, values, length, status) &
        bind(C, name="kELMSetHtvp")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHtvp_C

    subroutine kELMSetZ0mg_C(elm, values, length, status) &
        bind(C, name="kELMSetZ0mg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZ0mg_C

    subroutine kELMSetZ0hg_C(elm, values, length, status) &
        bind(C, name="kELMSetZ0hg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZ0hg_C

    subroutine kELMSetZ0qg_C(elm, values, length, status) &
        bind(C, name="kELMSetZ0qg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZ0qg_C

    subroutine kELMSetQg_C(elm, values, length, status) &
        bind(C, name="kELMSetQg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQg_C

    subroutine kELMSetQgSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetQgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQgSnow_C

    subroutine kELMSetQgSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetQgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQgSoil_C

    subroutine kELMSetQgH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetQgH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQgH2osfc_C

    subroutine kELMSetDqgdT_C(elm, values, length, status) &
        bind(C, name="kELMSetDqgdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDqgdT_C

    subroutine kELMSetSoilbeta_C(elm, values, length, status) &
        bind(C, name="kELMSetSoilbeta")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSoilbeta_C

    subroutine kELMSetThm_C(elm, values, length, status) &
        bind(C, name="kELMSetThm")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetThm_C

    subroutine kELMSetForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetForcHgtUPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcHgtUPatch_C

    subroutine kELMSetForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetForcHgtTPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcHgtTPatch_C

    subroutine kELMSetForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetForcHgtQPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcHgtQPatch_C

    subroutine kELMSetFracH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetFracH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFracH2osfc_C

    ! ==================================================================
    !  BareGroundFluxes — Setters
    ! ==================================================================

    subroutine kELMSetForcUCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcUCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcUCol_C

    subroutine kELMSetForcVCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcVCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcVCol_C

    subroutine kELMSetForcRhoCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcRhoCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcRhoCol_C

    subroutine kELMSetUgustCol_C(elm, values, length, status) &
        bind(C, name="kELMSetUgustCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUgustCol_C

    ! ==================================================================
    !  BareGroundFluxes — Getters
    ! ==================================================================

    subroutine kELMGetRam1_C(elm, values, length, status) &
        bind(C, name="kELMGetRam1")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetRam1_C

    subroutine kELMGetTaux_C(elm, values, length, status) &
        bind(C, name="kELMGetTaux")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTaux_C

    subroutine kELMGetTauy_C(elm, values, length, status) &
        bind(C, name="kELMGetTauy")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTauy_C

    subroutine kELMGetEflxShGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxShGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxShGrnd_C

    subroutine kELMGetEflxShSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxShSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxShSnow_C

    subroutine kELMGetEflxShSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxShSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxShSoil_C

    subroutine kELMGetEflxShH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetEflxShH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetEflxShH2osfc_C

    subroutine kELMGetQflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvapSoi")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvapSoi_C

    subroutine kELMGetQflxEvSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvSnow_C

    subroutine kELMGetQflxSubSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxSubSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxSubSnow_C

    subroutine kELMGetQflxDewSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxDewSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxDewSnow_C

    subroutine kELMGetQflxDewSnowCol_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxDewSnowCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxDewSnowCol_C

    subroutine kELMGetQflxEvSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvSoil_C

    subroutine kELMGetQflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvH2osfc_C

    subroutine kELMGetDlrad_C(elm, values, length, status) &
        bind(C, name="kELMGetDlrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetDlrad_C

    subroutine kELMGetUlrad_C(elm, values, length, status) &
        bind(C, name="kELMGetUlrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUlrad_C

    subroutine kELMGetTRef2m_C(elm, values, length, status) &
        bind(C, name="kELMGetTRef2m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTRef2m_C

    subroutine kELMGetTRef2mR_C(elm, values, length, status) &
        bind(C, name="kELMGetTRef2mR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTRef2mR_C

    subroutine kELMGetQRef2m_C(elm, values, length, status) &
        bind(C, name="kELMGetQRef2m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQRef2m_C

    subroutine kELMGetRhRef2m_C(elm, values, length, status) &
        bind(C, name="kELMGetRhRef2m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetRhRef2m_C

    subroutine kELMGetRhRef2mR_C(elm, values, length, status) &
        bind(C, name="kELMGetRhRef2mR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetRhRef2mR_C

    ! ==================================================================
    !  BareGroundFluxes — Physics
    ! ==================================================================

    subroutine kELMComputeBareGroundFluxes_C(elm, status) &
        bind(C, name="kELMComputeBareGroundFluxes")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeBareGroundFluxes_C

    ! ==================================================================
    !  CanopyFluxes — Setters
    ! ==================================================================

    subroutine kELMSetLaisun_C(elm, values, length, status) &
        bind(C, name="kELMSetLaisun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLaisun_C

    subroutine kELMSetLaisha_C(elm, values, length, status) &
        bind(C, name="kELMSetLaisha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLaisha_C

    subroutine kELMSetFwet_C(elm, values, length, status) &
        bind(C, name="kELMSetFwet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFwet_C

    subroutine kELMSetFdry_C(elm, values, length, status) &
        bind(C, name="kELMSetFdry")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFdry_C

    subroutine kELMSetSabv_C(elm, values, length, status) &
        bind(C, name="kELMSetSabv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSabv_C

    subroutine kELMSetEmv_C(elm, values, length, status) &
        bind(C, name="kELMSetEmv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetEmv_C

    subroutine kELMSetTVeg_C(elm, values, length, status) &
        bind(C, name="kELMSetTVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetTVeg_C

    subroutine kELMSetBtran_C(elm, values, length, status) &
        bind(C, name="kELMSetBtran")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetBtran_C

    subroutine kELMSetDleaf_C(elm, values, length, status) &
        bind(C, name="kELMSetDleaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDleaf_C

    subroutine kELMSetWoody_C(elm, values, length, status) &
        bind(C, name="kELMSetWoody")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetWoody_C


    subroutine kELMSetParsunZ_C(elm, values, length, status) &
        bind(C, name="kELMSetParsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetParsunZ_C

    subroutine kELMSetParshaZ_C(elm, values, length, status) &
        bind(C, name="kELMSetParshaZ")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetParshaZ_C

    subroutine kELMSetDaylFactor_C(elm, values, length, status) &
        bind(C, name="kELMSetDaylFactor")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetDaylFactor_C

    subroutine kELMSetT10_C(elm, values, length, status) &
        bind(C, name="kELMSetT10")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetT10_C

    subroutine kELMSetOair_C(elm, values, length, status) &
        bind(C, name="kELMSetOair")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetOair_C

    subroutine kELMSetCair_C(elm, values, length, status) &
        bind(C, name="kELMSetCair")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetCair_C

    subroutine kELMSetVcmaxcintSun_C(elm, values, length, status) &
        bind(C, name="kELMSetVcmaxcintSun")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetVcmaxcintSun_C

    subroutine kELMSetVcmaxcintSha_C(elm, values, length, status) &
        bind(C, name="kELMSetVcmaxcintSha")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetVcmaxcintSha_C

    subroutine kELMSetPhotoUniform_C(elm, values, length, status) &
        bind(C, name="kELMSetPhotoUniform")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine kELMSetPhotoUniform_C

    subroutine kELMSetPhotoPftParams_C(elm, values, sz, status) &
        bind(C, name="kELMSetPhotoPftParams")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetPhotoPftParams_C

    subroutine kELMSetUsePhotosynthesis_C(elm, enable, status) &
        bind(C, name="kELMSetUsePhotosynthesis")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int), value :: enable
      integer(c_int)     :: status
    end subroutine kELMSetUsePhotosynthesis_C

    subroutine kELMSetUseHydrStress_C(elm, status) &
        bind(C, name="kELMSetUseHydrStress")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMSetUseHydrStress_C

    subroutine kELMSetHydrStressPftParams_C(elm, values, sz, status) &
        bind(C, name="kELMSetHydrStressPftParams")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetHydrStressPftParams_C

    subroutine kELMSetRsubTopGlobalmax_C(elm, value, status) &
        bind(C, name="kELMSetRsubTopGlobalmax")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: elm
      real(c_double), value :: value
      integer(c_int)     :: status
    end subroutine kELMSetRsubTopGlobalmax_C

    subroutine kELMSetPhotoUseCN_C(elm, use_cn, q10_mr, status) &
        bind(C, name="kELMSetPhotoUseCN")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: elm
      integer(c_int), value :: use_cn
      real(c_double), value :: q10_mr
      integer(c_int)     :: status
    end subroutine kELMSetPhotoUseCN_C

    subroutine kELMSetRssunIter_C(elm, values, sz, status) &
        bind(C, name="kELMSetRssunIter")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetRssunIter_C

    subroutine kELMSetRsshaIter_C(elm, values, sz, status) &
        bind(C, name="kELMSetRsshaIter")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetRsshaIter_C

    subroutine kELMSetForcLwradCol_C(elm, values, length, status) &
        bind(C, name="kELMSetForcLwradCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetForcLwradCol_C

    ! ==================================================================
    !  CanopyFluxes — Getters
    ! ==================================================================

    subroutine kELMGetTVeg_C(elm, values, length, status) &
        bind(C, name="kELMGetTVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTVeg_C

    subroutine kELMGetBtran_C(elm, values, length, status) &
        bind(C, name="kELMGetBtran")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetBtran_C

    subroutine kELMGetAlbgrd_C(elm, values, sz, status) &
        bind(C, name="kELMGetAlbgrd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetAlbgrd_C

    subroutine kELMGetAlbgri_C(elm, values, sz, status) &
        bind(C, name="kELMGetAlbgri")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetAlbgri_C

    subroutine kELMGetAlbsod_C(elm, values, sz, status) &
        bind(C, name="kELMGetAlbsod")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetAlbsod_C

    subroutine kELMGetAlbsoi_C(elm, values, sz, status) &
        bind(C, name="kELMGetAlbsoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetAlbsoi_C

    subroutine kELMGetAlbd_C(elm, values, sz, status) &
        bind(C, name="kELMGetAlbd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetAlbd_C

    subroutine kELMGetAlbi_C(elm, values, sz, status) &
        bind(C, name="kELMGetAlbi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetAlbi_C

    subroutine kELMGetElai_C(elm, values, length, status) &
        bind(C, name="kELMGetElai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetElai_C

    subroutine kELMComputeSatellitePhenologyNatural_C(elm, m1, m2, w1, w2, status) &
        bind(C, name="kELMComputeSatellitePhenologyNatural")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int), value :: m1, m2
      real(c_double), value :: w1, w2
      integer(c_int)        :: status
    end subroutine kELMComputeSatellitePhenologyNatural_C

    subroutine kELMSetPhenActive_C(elm, values, length, status) &
        bind(C, name="kELMSetPhenActive")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetPhenActive_C

    subroutine kELMSetMonthlyLai_C(elm, values, sz, status) &
        bind(C, name="kELMSetMonthlyLai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMonthlyLai_C

    subroutine kELMSetMonthlySai_C(elm, values, sz, status) &
        bind(C, name="kELMSetMonthlySai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMonthlySai_C

    subroutine kELMSetMonthlyHtop_C(elm, values, sz, status) &
        bind(C, name="kELMSetMonthlyHtop")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMonthlyHtop_C

    subroutine kELMSetMonthlyHbot_C(elm, values, sz, status) &
        bind(C, name="kELMSetMonthlyHbot")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetMonthlyHbot_C

    subroutine kELMComputePhotosynForcingNatural_C(elm, nstep, t10_period, &
                                                   declin, co2_ppmv, status) &
        bind(C, name="kELMComputePhotosynForcingNatural")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int), value :: nstep, t10_period
      real(c_double), value :: declin, co2_ppmv
      integer(c_int)        :: status
    end subroutine kELMComputePhotosynForcingNatural_C

    subroutine kELMSetLatRad_C(elm, values, length, status) &
        bind(C, name="kELMSetLatRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLatRad_C

    subroutine kELMSetMaxDayl_C(elm, values, length, status) &
        bind(C, name="kELMSetMaxDayl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetMaxDayl_C

    subroutine kELMComputeSurfaceAlbedoNatural_C(elm, status) &
        bind(C, name="kELMComputeSurfaceAlbedoNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeSurfaceAlbedoNatural_C

    subroutine kELMSetCoszen_C(elm, values, length, status) &
        bind(C, name="kELMSetCoszen")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetCoszen_C

    subroutine kELMComputeSnowWater_C(elm, dtime, status) &
        bind(C, name="kELMComputeSnowWater")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeSnowWater_C

    subroutine kELMComputeSnowCompaction_C(elm, dtime, status) &
        bind(C, name="kELMComputeSnowCompaction")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeSnowCompaction_C

    subroutine kELMComputeSnowLayers_C(elm, dtime, status) &
        bind(C, name="kELMComputeSnowLayers")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeSnowLayers_C

    subroutine kELMUpdateGroundTemperatureNatural_C(elm, status) &
        bind(C, name="kELMUpdateGroundTemperatureNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMUpdateGroundTemperatureNatural_C

    subroutine kELMGetSweOld_C(elm, values, sz, status) &
        bind(C, name="kELMGetSweOld")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetSweOld_C

    subroutine kELMGetImeltReal_C(elm, values, sz, status) &
        bind(C, name="kELMGetImeltReal")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetImeltReal_C

    subroutine kELMGetForcRhoCol_C(elm, values, length, status) &
        bind(C, name="kELMGetForcRhoCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetForcRhoCol_C

    subroutine kELMGetQflxEvapGrndCol_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvapGrndCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvapGrndCol_C

    subroutine kELMGetQflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxEvapGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxEvapGrnd_C

    subroutine kELMGetHsSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetHsSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHsSoil_C

    subroutine kELMGetHsTopSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetHsTopSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHsTopSnow_C

    subroutine kELMGetHsH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetHsH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHsH2osfc_C

    subroutine kELMGetDhsdT_C(elm, values, length, status) &
        bind(C, name="kELMGetDhsdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetDhsdT_C

    subroutine kELMSetCellLatRad_C(elm, values, length, status) &
        bind(C, name="kELMSetCellLatRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetCellLatRad_C

    subroutine kELMSetCellLonRad_C(elm, values, length, status) &
        bind(C, name="kELMSetCellLonRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetCellLonRad_C

    subroutine kELMComputeForcingDerived_C(elm, jday, declin, &
                                                  compute_rho, status) &
        bind(C, name="kELMComputeForcingDerived")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: jday, declin
      integer(c_int), value :: compute_rho
      integer(c_int)        :: status
    end subroutine kELMComputeForcingDerived_C

    subroutine kELMSetUseFinetopRad_C(elm, on, status) &
        bind(C, name="kELMSetUseFinetopRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: on
      integer(c_int)        :: status
    end subroutine kELMSetUseFinetopRad_C

    subroutine kELMSetUseModifiedInfil_C(elm, on, status) &
        bind(C, name="kELMSetUseModifiedInfil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: on
      integer(c_int)        :: status
    end subroutine kELMSetUseModifiedInfil_C

    subroutine kELMSeedEflxLwradOutColdStart_C(elm, sb, status) &
        bind(C, name="kELMSeedEflxLwradOutColdStart")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: sb
      integer(c_int)        :: status
    end subroutine kELMSeedEflxLwradOutColdStart_C

    subroutine kELMTopographicEffectsOnRadiation_C(elm, jday, declin, status) &
        bind(C, name="kELMTopographicEffectsOnRadiation")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: jday, declin
      integer(c_int)        :: status
    end subroutine kELMTopographicEffectsOnRadiation_C

    subroutine kELMAllocateCells_C(elm, numCells, status) &
        bind(C, name="kELMAllocateCells")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCells
      integer(c_int)        :: status
    end subroutine kELMAllocateCells_C

    subroutine kELMGatherNaturalForcing_C(elm, status) &
        bind(C, name="kELMGatherNaturalForcing")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMGatherNaturalForcing_C

    subroutine kELMGatherNaturalStatics_C(elm, status) &
        bind(C, name="kELMGatherNaturalStatics")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMGatherNaturalStatics_C

    subroutine kELMSetSoilColor_C(elm, values, length, status) &
        bind(C, name="kELMSetSoilColor")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSoilColor_C

    subroutine kELMSetXl_C(elm, values, length, status) &
        bind(C, name="kELMSetXl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetXl_C

    subroutine kELMSetSoilAlbedo_C(elm, albsat, albdry, sz, status) &
        bind(C, name="kELMSetSoilAlbedo")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: albsat
      type(c_ptr), value    :: albdry
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSoilAlbedo_C

    subroutine kELMSetRhol_C(elm, values, sz, status) &
        bind(C, name="kELMSetRhol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetRhol_C

    subroutine kELMSetRhos_C(elm, values, sz, status) &
        bind(C, name="kELMSetRhos")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetRhos_C

    subroutine kELMSetTaul_C(elm, values, sz, status) &
        bind(C, name="kELMSetTaul")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetTaul_C

    subroutine kELMSetTaus_C(elm, values, sz, status) &
        bind(C, name="kELMSetTaus")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetTaus_C

    subroutine kELMComputeGroundHeatFluxAndDerivNatural_C(elm, status) &
        bind(C, name="kELMComputeGroundHeatFluxAndDerivNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeGroundHeatFluxAndDerivNatural_C

    subroutine kELMSetGroundHeatFluxSb_C(elm, value, status) &
        bind(C, name="kELMSetGroundHeatFluxSb")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: value
      integer(c_int)        :: status
    end subroutine kELMSetGroundHeatFluxSb_C

    subroutine kELMSetUseTopSolarRad_C(elm, on, status) &
        bind(C, name="kELMSetUseTopSolarRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: on
      integer(c_int)        :: status
    end subroutine kELMSetUseTopSolarRad_C

    subroutine kELMComputeSoilMoistStressNatural_C(elm, status) &
        bind(C, name="kELMComputeSoilMoistStressNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeSoilMoistStressNatural_C

    subroutine kELMSetRootfr_C(elm, values, sz, status) &
        bind(C, name="kELMSetRootfr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetRootfr_C

    subroutine kELMSetSmpsc_C(elm, values, length, status) &
        bind(C, name="kELMSetSmpsc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSmpsc_C

    subroutine kELMSetSmpso_C(elm, values, length, status) &
        bind(C, name="kELMSetSmpso")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSmpso_C

    subroutine kELMSetRootStressTcStress_C(elm, value, status) &
        bind(C, name="kELMSetRootStressTcStress")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: value
      integer(c_int)         :: status
    end subroutine kELMSetRootStressTcStress_C

    subroutine kELMSetRootrPatch_C(elm, values, sz, status) &
        bind(C, name="kELMSetRootrPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetRootrPatch_C

    subroutine kELMGetQflxInflCol_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxInflCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxInflCol_C

    subroutine kELMGetQflxTopSoilCol_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxTopSoilCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxTopSoilCol_C

    subroutine kELMGetFsat_C(elm, values, length, status) &
        bind(C, name="kELMGetFsat")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsat_C

    subroutine kELMGetFcov_C(elm, values, length, status) &
        bind(C, name="kELMGetFcov")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFcov_C

    subroutine kELMGetZwt_C(elm, values, length, status) &
        bind(C, name="kELMGetZwt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetZwt_C

    subroutine kELMGetWtfact_C(elm, values, length, status) &
        bind(C, name="kELMGetWtfact")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetWtfact_C

    subroutine kELMGetEffPorosity_C(elm, values, sz, status) &
        bind(C, name="kELMGetEffPorosity")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetEffPorosity_C

    subroutine kELMGetFracice_C(elm, values, sz, status) &
        bind(C, name="kELMGetFracice")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetFracice_C

    subroutine kELMGetQflxSurfCol_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxSurfCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxSurfCol_C

    subroutine kELMGetQflxDrainCol_C(elm, values, length, status) &
        bind(C, name="kELMGetQflxDrainCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetQflxDrainCol_C

    subroutine kELMGetRb1_C(elm, values, length, status) &
        bind(C, name="kELMGetRb1")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetRb1_C

    subroutine kELMGetUstar_C(elm, values, length, status) &
        bind(C, name="kELMGetUstar")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUstar_C

    subroutine kELMGetObu_C(elm, values, length, status) &
        bind(C, name="kELMGetObu")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetObu_C

    subroutine kELMGetUmPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetUmPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUmPatch_C

    subroutine kELMGetRssun_C(elm, values, length, status) &
        bind(C, name="kELMGetRssun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetRssun_C

    subroutine kELMGetRssha_C(elm, values, length, status) &
        bind(C, name="kELMGetRssha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetRssha_C

    ! ==================================================================
    !  CanopyFluxes — Physics
    ! ==================================================================

    subroutine kELMComputeCanopyFluxes_C(elm, dtime, status) &
        bind(C, name="kELMComputeCanopyFluxes")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value       :: elm
      real(c_double), value    :: dtime
      integer(c_int)           :: status
    end subroutine kELMComputeCanopyFluxes_C

    ! ==================================================================
    !  UrbanFluxes — Setters
    ! ==================================================================

    subroutine kELMSetUrbanForcT_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcT_C

    subroutine kELMSetUrbanForcTh_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcTh")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcTh_C

    subroutine kELMSetUrbanForcQ_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcQ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcQ_C

    subroutine kELMSetUrbanForcPbot_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcPbot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcPbot_C

    subroutine kELMSetUrbanForcRho_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcRho")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcRho_C

    subroutine kELMSetUrbanForcU_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcU")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcU_C

    subroutine kELMSetUrbanForcV_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcV")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcV_C

    subroutine kELMSetUrbanForcHgtU_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcHgtU")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcHgtU_C

    subroutine kELMSetUrbanForcHgtT_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanForcHgtT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanForcHgtT_C

    subroutine kELMSetUrbanZ0Town_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanZ0Town")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanZ0Town_C

    subroutine kELMSetUrbanZDTown_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanZDTown")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanZDTown_C

    subroutine kELMSetUrbanHtRoof_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanHtRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanHtRoof_C

    subroutine kELMSetUrbanWtRoof_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanWtRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanWtRoof_C

    subroutine kELMSetUrbanWindHgtCanyon_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanWindHgtCanyon")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanWindHgtCanyon_C

    subroutine kELMSetUrbanFwetRoof_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanFwetRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanFwetRoof_C

    subroutine kELMSetUrbanFwetImproad_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanFwetImproad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanFwetImproad_C

    subroutine kELMSetUrbanTaf_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanTaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanTaf_C

    subroutine kELMSetUrbanQaf_C(elm, values, length, status) &
        bind(C, name="kELMSetUrbanQaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetUrbanQaf_C

    ! ==================================================================
    !  UrbanFluxes — Getters
    ! ==================================================================

    subroutine kELMGetUrbanTaf_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanTaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanTaf_C

    subroutine kELMGetUrbanQaf_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanQaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanQaf_C

    subroutine kELMGetUrbanUstar_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanUstar")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanUstar_C

    subroutine kELMGetUrbanCgrndsRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanCgrndsRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanCgrndsRoof_C

    subroutine kELMGetUrbanCgrndlRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanCgrndlRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanCgrndlRoof_C

    subroutine kELMGetUrbanCgrndsSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanCgrndsSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanCgrndsSunWall_C

    subroutine kELMGetUrbanCgrndsShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanCgrndsShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanCgrndsShadeWall_C

    subroutine kELMGetUrbanCgrndsImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanCgrndsImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanCgrndsImpRoad_C

    subroutine kELMGetUrbanCgrndsPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanCgrndsPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanCgrndsPerRoad_C

    subroutine kELMGetUrbanEflxShGrndRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanEflxShGrndRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanEflxShGrndRoof_C

    subroutine kELMGetUrbanEflxShGrndSunWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanEflxShGrndSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanEflxShGrndSunWall_C

    subroutine kELMGetUrbanEflxShGrndShadeWall_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanEflxShGrndShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanEflxShGrndShadeWall_C

    subroutine kELMGetUrbanEflxShGrndImpRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanEflxShGrndImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanEflxShGrndImpRoad_C

    subroutine kELMGetUrbanEflxShGrndPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanEflxShGrndPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanEflxShGrndPerRoad_C

    subroutine kELMGetUrbanQflxEvapSoilRoof_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanQflxEvapSoilRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanQflxEvapSoilRoof_C

    subroutine kELMGetUrbanQflxEvapSoilPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanQflxEvapSoilPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanQflxEvapSoilPerRoad_C

    subroutine kELMGetUrbanQflxTranEvapPerRoad_C(elm, values, length, status) &
        bind(C, name="kELMGetUrbanQflxTranEvapPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetUrbanQflxTranEvapPerRoad_C

    ! ==================================================================
    !  UrbanFluxes — Physics
    ! ==================================================================

    subroutine kELMComputeUrbanFluxes_C(elm, status) &
        bind(C, name="kELMComputeUrbanFluxes")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeUrbanFluxes_C

    ! ==================================================================
    !  SurfaceRadiation — Additional Getters
    ! ==================================================================

    subroutine kELMGetFsaR_C(elm, values, length, status) &
        bind(C, name="kELMGetFsaR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsaR_C

    subroutine kELMGetFsun_C(elm, values, length, status) &
        bind(C, name="kELMGetFsun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsun_C

    subroutine kELMGetSabgSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetSabgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSabgSoil_C

    subroutine kELMGetSabgSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetSabgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSabgSnow_C

    subroutine kELMGetSabgPen_C(elm, values, length, status) &
        bind(C, name="kELMGetSabgPen")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSabgPen_C

    subroutine kELMGetSabgLyr_C(elm, values, sz, status) &
        bind(C, name="kELMGetSabgLyr")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetSabgLyr_C

    subroutine kELMGetFsrVisD_C(elm, values, length, status) &
        bind(C, name="kELMGetFsrVisD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsrVisD_C

    subroutine kELMGetFsrVisI_C(elm, values, length, status) &
        bind(C, name="kELMGetFsrVisI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsrVisI_C

    subroutine kELMGetFsrNirD_C(elm, values, length, status) &
        bind(C, name="kELMGetFsrNirD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsrNirD_C

    subroutine kELMGetFsrNirI_C(elm, values, length, status) &
        bind(C, name="kELMGetFsrNirI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsrNirI_C

    subroutine kELMGetFsdsVisD_C(elm, values, length, status) &
        bind(C, name="kELMGetFsdsVisD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsdsVisD_C

    subroutine kELMGetFsdsVisI_C(elm, values, length, status) &
        bind(C, name="kELMGetFsdsVisI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsdsVisI_C

    subroutine kELMGetFsdsNirD_C(elm, values, length, status) &
        bind(C, name="kELMGetFsdsNirD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsdsNirD_C

    subroutine kELMGetFsdsNirI_C(elm, values, length, status) &
        bind(C, name="kELMGetFsdsNirI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetFsdsNirI_C

    subroutine kELMGetSubSurfAbsSW_C(elm, values, length, status) &
        bind(C, name="kELMGetSubSurfAbsSW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSubSurfAbsSW_C


    subroutine kELMInitST_C(elm, numCols, dtime, status) &
        bind(C, name="kELMInitST")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitST_C

    subroutine kELMSetST_Snl_C(elm, values, length, status) &
        bind(C, name="kELMSetST_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_Snl_C

    subroutine kELMSetST_T_h2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetST_T_h2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_T_h2osfc_C

    subroutine kELMSetST_H2osno_C(elm, values, length, status) &
        bind(C, name="kELMSetST_H2osno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_H2osno_C

    subroutine kELMSetST_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="kELMSetST_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_FracSnoEff_C

    subroutine kELMSetST_FracH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetST_FracH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_FracH2osfc_C

    subroutine kELMSetST_H2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetST_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_H2osfc_C

    subroutine kELMSetST_DzH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetST_DzH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_DzH2osfc_C

    subroutine kELMSetST_Nlevbed_C(elm, values, length, status) &
        bind(C, name="kELMSetST_Nlevbed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_Nlevbed_C

    subroutine kELMSetST_HsSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetST_HsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_HsSoil_C

    subroutine kELMSetST_HsTopSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetST_HsTopSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_HsTopSnow_C

    subroutine kELMSetST_HsH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetST_HsH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_HsH2osfc_C

    subroutine kELMSetST_DhsdT_C(elm, values, length, status) &
        bind(C, name="kELMSetST_DhsdT")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_DhsdT_C

    subroutine kELMSetST_EflxBot_C(elm, values, length, status) &
        bind(C, name="kELMSetST_EflxBot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_EflxBot_C

    subroutine kELMSetST_ColItype_C(elm, values, length, status) &
        bind(C, name="kELMSetST_ColItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_ColItype_C

    subroutine kELMSetST_ColIsSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetST_ColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_ColIsSoil_C

    subroutine kELMSetST_ColIsCrop_C(elm, values, length, status) &
        bind(C, name="kELMSetST_ColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_ColIsCrop_C

    subroutine kELMSetST_LunItype_C(elm, values, length, status) &
        bind(C, name="kELMSetST_LunItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetST_LunItype_C

    subroutine kELMSetST_Dz_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Dz_C

    subroutine kELMSetST_Z_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Z")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Z_C

    subroutine kELMSetST_Zi_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Zi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Zi_C

    subroutine kELMSetST_TSoisno_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_TSoisno_C

    subroutine kELMSetST_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_H2osoiLiq_C

    subroutine kELMSetST_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_H2osoiIce_C

    subroutine kELMSetST_Watsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Watsat_C

    subroutine kELMSetST_Tkmg_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Tkmg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Tkmg_C

    subroutine kELMSetST_Tkdry_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Tkdry")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Tkdry_C

    subroutine kELMSetST_Tksatu_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Tksatu")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Tksatu_C

    subroutine kELMSetST_Csol_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Csol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Csol_C

    subroutine kELMSetST_Sucsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Sucsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Sucsat_C

    subroutine kELMSetST_Bsw_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_Bsw")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_Bsw_C

    subroutine kELMSetST_SabgLyr_C(elm, values, sz, status) &
        bind(C, name="kELMSetST_SabgLyr")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetST_SabgLyr_C

    subroutine kELMGetST_TSoisnoOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetST_TSoisnoOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetST_TSoisnoOut_C

    subroutine kELMGetST_TH2osfcOut_C(elm, values, length, status) &
        bind(C, name="kELMGetST_TH2osfcOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetST_TH2osfcOut_C

    subroutine kELMGetST_H2osoiLiqOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetST_H2osoiLiqOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetST_H2osoiLiqOut_C

    subroutine kELMGetST_H2osoiIceOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetST_H2osoiIceOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetST_H2osoiIceOut_C

    subroutine kELMGetST_Xmf_C(elm, values, length, status) &
        bind(C, name="kELMGetST_Xmf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetST_Xmf_C

    subroutine kELMGetST_TGrndOut_C(elm, values, length, status) &
        bind(C, name="kELMGetST_TGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetST_TGrndOut_C

    subroutine kELMGetST_EflxBuildingHeat_C(elm, values, length, status) &
        bind(C, name="kELMGetST_EflxBuildingHeat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetST_EflxBuildingHeat_C

    subroutine kELMGetST_FactOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetST_FactOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetST_FactOut_C

    subroutine kELMGetST_FnOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetST_FnOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetST_FnOut_C

    subroutine kELMComputeSoilTemperature_C(elm, status) &
        bind(C, name="kELMComputeSoilTemperature")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeSoilTemperature_C

    subroutine kELMInitSF_C(elm, numCols, numPatches, numLandunits, numFilterC, numFilterP, dtime, status) &
        bind(C, name="kELMInitSF")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numLandunits
      integer(c_int), value :: numFilterC
      integer(c_int), value :: numFilterP
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitSF_C

    subroutine kELMSetSF_Snl_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Snl_C

    subroutine kELMSetSF_ColItype_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_ColItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_ColItype_C

    subroutine kELMSetSF_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_FracSnoEff_C

    subroutine kELMSetSF_FracSno_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_FracSno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_FracSno_C

    subroutine kELMSetSF_FracH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_FracH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_FracH2osfc_C

    subroutine kELMSetSF_H2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_H2osfc_C

    subroutine kELMSetSF_TGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_TGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_TGrnd_C

    subroutine kELMSetSF_TH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_TH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_TH2osfc_C

    subroutine kELMSetSF_TH2osfcBef_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_TH2osfcBef")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_TH2osfcBef_C

    subroutine kELMSetSF_Emg_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Emg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Emg_C

    subroutine kELMSetSF_Htvp_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Htvp")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Htvp_C

    subroutine kELMSetSF_Xmf_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Xmf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Xmf_C

    subroutine kELMSetSF_XmfH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_XmfH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_XmfH2osfc_C

    subroutine kELMSetSF_CH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_CH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_CH2osfc_C

    subroutine kELMSetSF_EflxBuildingHeat_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxBuildingHeat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxBuildingHeat_C

    subroutine kELMSetSF_EflxH2osfcToSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxH2osfcToSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxH2osfcToSnow_C

    subroutine kELMSetSF_ForcLwrad_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_ForcLwrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_ForcLwrad_C

    subroutine kELMSetSF_DoCapsnow_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_DoCapsnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_DoCapsnow_C

    subroutine kELMSetSF_ColNpfts_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_ColNpfts")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_ColNpfts_C

    subroutine kELMSetSF_ColPfti_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_ColPfti")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_ColPfti_C

    subroutine kELMSetSF_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetSF_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSF_H2osoiIce_C

    subroutine kELMSetSF_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetSF_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSF_H2osoiLiq_C

    subroutine kELMSetSF_Tssbef_C(elm, values, sz, status) &
        bind(C, name="kELMSetSF_Tssbef")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSF_Tssbef_C

    subroutine kELMSetSF_TSoisno_C(elm, values, sz, status) &
        bind(C, name="kELMSetSF_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSF_TSoisno_C

    subroutine kELMSetSF_Fact_C(elm, values, sz, status) &
        bind(C, name="kELMSetSF_Fact")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSF_Fact_C

    subroutine kELMSetSF_PatchColumn_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_PatchColumn_C

    subroutine kELMSetSF_PatchLandunit_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_PatchLandunit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_PatchLandunit_C

    subroutine kELMSetSF_FracVegNosno_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_FracVegNosno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_FracVegNosno_C

    subroutine kELMSetSF_PatchActive_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_PatchActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_PatchActive_C

    subroutine kELMSetSF_IsOnSoilCol_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_IsOnSoilCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_IsOnSoilCol_C

    subroutine kELMSetSF_IsOnCropCol_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_IsOnCropCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_IsOnCropCol_C

    subroutine kELMSetSF_Wtcol_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Wtcol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Wtcol_C

    subroutine kELMSetSF_SabgSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_SabgSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_SabgSoil_C

    subroutine kELMSetSF_SabgSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_SabgSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_SabgSnow_C

    subroutine kELMSetSF_Sabg_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Sabg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Sabg_C

    subroutine kELMSetSF_Dlrad_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Dlrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Dlrad_C

    subroutine kELMSetSF_Ulrad_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Ulrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Ulrad_C

    subroutine kELMSetSF_Cgrnds_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Cgrnds")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Cgrnds_C

    subroutine kELMSetSF_Cgrndl_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Cgrndl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Cgrndl_C

    subroutine kELMSetSF_EflxShVeg_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxShVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxShVeg_C

    subroutine kELMSetSF_QflxEvapVeg_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxEvapVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxEvapVeg_C

    subroutine kELMSetSF_QflxTranVeg_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxTranVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxTranVeg_C

    subroutine kELMSetSF_EflxWasteheat_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxWasteheat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxWasteheat_C

    subroutine kELMSetSF_EflxHeatFromAc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxHeatFromAc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxHeatFromAc_C

    subroutine kELMSetSF_EflxTraffic_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxTraffic")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxTraffic_C

    subroutine kELMSetSF_Urbpoi_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_Urbpoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_Urbpoi_C

    subroutine kELMSetSF_FilterNolakec_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_FilterNolakec")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_FilterNolakec_C

    subroutine kELMSetSF_FilterNolakep_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_FilterNolakep")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_FilterNolakep_C

    subroutine kELMSetSF_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxShGrnd_C

    subroutine kELMSetSF_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxEvapSoi_C

    subroutine kELMSetSF_QflxEvSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxEvSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxEvSnow_C

    subroutine kELMSetSF_QflxEvSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxEvSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxEvSoil_C

    subroutine kELMSetSF_QflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxEvH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxEvH2osfc_C

    subroutine kELMSetSF_EflxLwradOut_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxLwradOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxLwradOut_C

    subroutine kELMSetSF_EflxLwradNet_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxLwradNet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxLwradNet_C

    subroutine kELMSetSF_EflxLwradNetU_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_EflxLwradNetU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_EflxLwradNetU_C

    subroutine kELMSetSF_QflxSnwcpLiq_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxSnwcpLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxSnwcpLiq_C

    subroutine kELMSetSF_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="kELMSetSF_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSF_QflxSnwcpIce_C

    subroutine kELMGetSF_EflxShTot_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxShTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxShTot_C

    subroutine kELMGetSF_EflxShTotR_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxShTotR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxShTotR_C

    subroutine kELMGetSF_EflxShTotU_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxShTotU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxShTotU_C

    subroutine kELMGetSF_EflxLhTot_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLhTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLhTot_C

    subroutine kELMGetSF_EflxLhTotR_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLhTotR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLhTotR_C

    subroutine kELMGetSF_EflxLhTotU_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLhTotU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLhTotU_C

    subroutine kELMGetSF_EflxLhVege_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLhVege")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLhVege_C

    subroutine kELMGetSF_EflxLhVegt_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLhVegt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLhVegt_C

    subroutine kELMGetSF_EflxLhGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLhGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLhGrnd_C

    subroutine kELMGetSF_EflxSoilGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxSoilGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxSoilGrnd_C

    subroutine kELMGetSF_EflxSoilGrndR_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxSoilGrndR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxSoilGrndR_C

    subroutine kELMGetSF_EflxSoilGrndU_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxSoilGrndU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxSoilGrndU_C

    subroutine kELMGetSF_EflxLwradNetR_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLwradNetR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLwradNetR_C

    subroutine kELMGetSF_EflxLwradOutR_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLwradOutR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLwradOutR_C

    subroutine kELMGetSF_EflxLwradOutU_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLwradOutU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLwradOutU_C

    subroutine kELMGetSF_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvapTot_C

    subroutine kELMGetSF_QflxEvapCan_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvapCan")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvapCan_C

    subroutine kELMGetSF_QflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvapGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvapGrnd_C

    subroutine kELMGetSF_QflxSubSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxSubSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxSubSnow_C

    subroutine kELMGetSF_QflxDewSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxDewSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxDewSnow_C

    subroutine kELMGetSF_QflxDewGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxDewGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxDewGrnd_C

    subroutine kELMGetSF_ErrseiPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_ErrseiPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_ErrseiPatch_C

    subroutine kELMGetSF_ErrseiCol_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_ErrseiCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_ErrseiCol_C

    subroutine kELMGetSF_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxShGrnd_C

    subroutine kELMGetSF_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvapSoi_C

    subroutine kELMGetSF_QflxEvSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvSnow_C

    subroutine kELMGetSF_QflxEvSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvSoil_C

    subroutine kELMGetSF_QflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxEvH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxEvH2osfc_C

    subroutine kELMGetSF_EflxLwradOut_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLwradOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLwradOut_C

    subroutine kELMGetSF_EflxLwradNet_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLwradNet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLwradNet_C

    subroutine kELMGetSF_EflxLwradNetU_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_EflxLwradNetU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_EflxLwradNetU_C

    subroutine kELMGetSF_QflxSnwcpLiq_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxSnwcpLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxSnwcpLiq_C

    subroutine kELMGetSF_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="kELMGetSF_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSF_QflxSnwcpIce_C

    subroutine kELMComputeSoilFluxes_C(elm, status) &
        bind(C, name="kELMComputeSoilFluxes")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeSoilFluxes_C

    subroutine kELMInitSRI_C(elm, numCols, numGridcells, numFilterHydro, numFilterUrban, dtime, status) &
        bind(C, name="kELMInitSRI")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numGridcells
      integer(c_int), value :: numFilterHydro
      integer(c_int), value :: numFilterUrban
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitSRI_C

    subroutine kELMSetSRI_Ctype_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_Ctype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Ctype_C

    subroutine kELMSetSRI_ColGridcell_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_ColGridcell_C

    subroutine kELMSetSRI_Snl_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Snl_C

    subroutine kELMSetSRI_Nlevbed_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_Nlevbed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Nlevbed_C

    subroutine kELMSetSRI_ColIsSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_ColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_ColIsSoil_C

    subroutine kELMSetSRI_ColIsCrop_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_ColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_ColIsCrop_C

    subroutine kELMSetSRI_Dz_C(elm, values, sz, status) &
        bind(C, name="kELMSetSRI_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Dz_C

    subroutine kELMSetSRI_Watsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetSRI_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Watsat_C

    subroutine kELMSetSRI_Hksat_C(elm, values, sz, status) &
        bind(C, name="kELMSetSRI_Hksat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Hksat_C

    subroutine kELMSetSRI_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetSRI_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSRI_H2osoiLiq_C

    subroutine kELMSetSRI_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetSRI_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetSRI_H2osoiIce_C

    subroutine kELMSetSRI_Wtfact_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_Wtfact")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Wtfact_C

    subroutine kELMSetSRI_Zwt_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_Zwt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Zwt_C

    subroutine kELMSetSRI_ZwtPerched_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_ZwtPerched")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_ZwtPerched_C

    subroutine kELMSetSRI_FrostTable_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_FrostTable")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_FrostTable_C

    subroutine kELMSetSRI_H2osfcThresh_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_H2osfcThresh")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_H2osfcThresh_C

    subroutine kELMSetSRI_TopoSlope_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_TopoSlope")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_TopoSlope_C

    subroutine kELMSetSRI_H2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_H2osfc_C

    subroutine kELMSetSRI_FracH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_FracH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_FracH2osfc_C

    subroutine kELMSetSRI_FracH2osfcAct_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_FracH2osfcAct")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_FracH2osfcAct_C

    subroutine kELMSetSRI_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_FracSnoEff_C

    subroutine kELMSetSRI_QflxTopSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_QflxTopSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_QflxTopSoil_C

    subroutine kELMSetSRI_QflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_QflxEvapGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_QflxEvapGrnd_C

    subroutine kELMSetSRI_QflxFloodc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_QflxFloodc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_QflxFloodc_C

    subroutine kELMSetSRI_QflxSnowH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_QflxSnowH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_QflxSnowH2osfc_C

    subroutine kELMSetSRI_QflxEvSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_QflxEvSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_QflxEvSoil_C

    subroutine kELMSetSRI_QflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_QflxEvH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_QflxEvH2osfc_C

    subroutine kELMSetSRI_Fover_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_Fover")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_Fover_C

    subroutine kELMSetSRI_FilterHydrologyc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_FilterHydrologyc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_FilterHydrologyc_C

    subroutine kELMSetSRI_FilterUrbanc_C(elm, values, length, status) &
        bind(C, name="kELMSetSRI_FilterUrbanc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSRI_FilterUrbanc_C

    subroutine kELMGetSRI_QflxSurf_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_QflxSurf_C

    subroutine kELMGetSRI_Fsat_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_Fsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_Fsat_C

    subroutine kELMGetSRI_Fcov_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_Fcov")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_Fcov_C

    subroutine kELMGetSRI_Fracice_C(elm, values, sz, status) &
        bind(C, name="kELMGetSRI_Fracice")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetSRI_Fracice_C

    subroutine kELMGetSRI_Icefrac_C(elm, values, sz, status) &
        bind(C, name="kELMGetSRI_Icefrac")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetSRI_Icefrac_C

    subroutine kELMGetSRI_EffPorosity_C(elm, values, sz, status) &
        bind(C, name="kELMGetSRI_EffPorosity")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetSRI_EffPorosity_C

    subroutine kELMGetSRI_QflxInfl_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_QflxInfl_C

    subroutine kELMGetSRI_QflxH2osfcSurf_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_QflxH2osfcSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_QflxH2osfcSurf_C

    subroutine kELMGetSRI_QflxGrossInflSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_QflxGrossInflSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_QflxGrossInflSoil_C

    subroutine kELMGetSRI_QflxGrossEvapSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetSRI_QflxGrossEvapSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetSRI_QflxGrossEvapSoil_C

    subroutine kELMComputeSurfaceRunoffInfiltrationMixed_C(elm, status) &
        bind(C, name="kELMComputeSurfaceRunoffInfiltrationMixed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeSurfaceRunoffInfiltrationMixed_C

    subroutine kELMInitRWU_C(elm, numCols, numPatches, numFilterC, status) &
        bind(C, name="kELMInitRWU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numFilterC
      integer(c_int)        :: status
    end subroutine kELMInitRWU_C

    subroutine kELMSetRWU_Nlevbed_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_Nlevbed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_Nlevbed_C

    subroutine kELMSetRWU_Npfts_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_Npfts")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_Npfts_C

    subroutine kELMSetRWU_Pfti_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_Pfti")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_Pfti_C

    subroutine kELMSetRWU_RootrPatch_C(elm, values, sz, status) &
        bind(C, name="kELMSetRWU_RootrPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetRWU_RootrPatch_C

    subroutine kELMSetRWU_QflxTranVegPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_QflxTranVegPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_QflxTranVegPatch_C

    subroutine kELMSetRWU_PatchWtcol_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_PatchWtcol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_PatchWtcol_C

    subroutine kELMSetRWU_PatchActive_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_PatchActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_PatchActive_C

    subroutine kELMSetRWU_QflxTranVegCol_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_QflxTranVegCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_QflxTranVegCol_C

    subroutine kELMSetRWU_FilterHydrologyc_C(elm, values, length, status) &
        bind(C, name="kELMSetRWU_FilterHydrologyc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetRWU_FilterHydrologyc_C

    subroutine kELMGetRWU_RootrCol_C(elm, values, sz, status) &
        bind(C, name="kELMGetRWU_RootrCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetRWU_RootrCol_C

    subroutine kELMGetRWU_QflxRootsoi_C(elm, values, sz, status) &
        bind(C, name="kELMGetRWU_QflxRootsoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetRWU_QflxRootsoi_C

    subroutine kELMComputeRootWaterUpdate_C(elm, status) &
        bind(C, name="kELMComputeRootWaterUpdate")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeRootWaterUpdate_C

    subroutine kELMInitHD_C(elm, numCols, numTopounits, numGridcells, numFilterC, dtime, status) &
        bind(C, name="kELMInitHD")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numTopounits
      integer(c_int), value :: numGridcells
      integer(c_int), value :: numFilterC
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitHD_C

    subroutine kELMSetHD_Ctype_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_Ctype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_Ctype_C

    subroutine kELMSetHD_LunItype_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_LunItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_LunItype_C

    subroutine kELMSetHD_LunUrbpoi_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_LunUrbpoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_LunUrbpoi_C

    subroutine kELMSetHD_ColIsSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ColIsSoil_C

    subroutine kELMSetHD_ColIsCrop_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ColIsCrop_C

    subroutine kELMSetHD_ColActive_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ColActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ColActive_C

    subroutine kELMSetHD_ColTopounit_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ColTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ColTopounit_C

    subroutine kELMSetHD_ColGridcell_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ColGridcell_C

    subroutine kELMSetHD_H2ocan_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_H2ocan")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2ocan_C

    subroutine kELMSetHD_H2osno_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_H2osno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2osno_C

    subroutine kELMSetHD_H2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2osfc_C

    subroutine kELMSetHD_Wa_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_Wa")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_Wa_C

    subroutine kELMSetHD_Begwb_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_Begwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_Begwb_C

    subroutine kELMSetHD_TotalPlantStoredH2o_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_TotalPlantStoredH2o")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_TotalPlantStoredH2o_C

    subroutine kELMSetHD_H2osoiLiqDepthIntg_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_H2osoiLiqDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2osoiLiqDepthIntg_C

    subroutine kELMSetHD_H2osoiIceDepthIntg_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_H2osoiIceDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2osoiIceDepthIntg_C

    subroutine kELMSetHD_Dz_C(elm, values, sz, status) &
        bind(C, name="kELMSetHD_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetHD_Dz_C

    subroutine kELMSetHD_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetHD_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2osoiLiq_C

    subroutine kELMSetHD_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetHD_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetHD_H2osoiIce_C

    subroutine kELMSetHD_QflxDrain_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxDrain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxDrain_C

    subroutine kELMSetHD_QflxDrainPerched_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxDrainPerched")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxDrainPerched_C

    subroutine kELMSetHD_QflxSurf_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxSurf_C

    subroutine kELMSetHD_QflxH2osfcSurf_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxH2osfcSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxH2osfcSurf_C

    subroutine kELMSetHD_QflxInfl_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxInfl_C

    subroutine kELMSetHD_QflxRsubSat_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxRsubSat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxRsubSat_C

    subroutine kELMSetHD_QflxLnd2ocn_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxLnd2ocn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxLnd2ocn_C

    subroutine kELMSetHD_QflxQrgwl_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxQrgwl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxQrgwl_C

    subroutine kELMSetHD_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxEvapTot_C

    subroutine kELMSetHD_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxSnwcpIce_C

    subroutine kELMSetHD_QflxIrrig_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxIrrig")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxIrrig_C

    subroutine kELMSetHD_FSurfCol_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_FSurfCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_FSurfCol_C

    subroutine kELMSetHD_ForcRain_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ForcRain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ForcRain_C

    subroutine kELMSetHD_ForcSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_ForcSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_ForcSnow_C

    subroutine kELMSetHD_QflxFloodg_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_QflxFloodg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_QflxFloodg_C

    subroutine kELMSetHD_FilterNolakec_C(elm, values, length, status) &
        bind(C, name="kELMSetHD_FilterNolakec")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHD_FilterNolakec_C

    subroutine kELMGetHD_H2osoiVol_C(elm, values, sz, status) &
        bind(C, name="kELMGetHD_H2osoiVol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetHD_H2osoiVol_C

    subroutine kELMGetHD_Endwb_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_Endwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_Endwb_C

    subroutine kELMGetHD_H2osoiLiqDepthIntg_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_H2osoiLiqDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_H2osoiLiqDepthIntg_C

    subroutine kELMGetHD_H2osoiIceDepthIntg_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_H2osoiIceDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_H2osoiIceDepthIntg_C

    subroutine kELMGetHD_QflxDrain_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxDrain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxDrain_C

    subroutine kELMGetHD_QflxDrainPerched_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxDrainPerched")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxDrainPerched_C

    subroutine kELMGetHD_QflxSurf_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxSurf_C

    subroutine kELMGetHD_QflxH2osfcSurf_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxH2osfcSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxH2osfcSurf_C

    subroutine kELMGetHD_QflxInfl_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxInfl_C

    subroutine kELMGetHD_QflxRsubSat_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxRsubSat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxRsubSat_C

    subroutine kELMGetHD_QflxLnd2ocn_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxLnd2ocn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxLnd2ocn_C

    subroutine kELMGetHD_QflxQrgwl_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxQrgwl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxQrgwl_C

    subroutine kELMGetHD_QflxRunoff_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxRunoff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxRunoff_C

    subroutine kELMGetHD_QflxRunoffU_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxRunoffU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxRunoffU_C

    subroutine kELMGetHD_QflxRunoffR_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxRunoffR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxRunoffR_C

    subroutine kELMGetHD_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxSnwcpIce_C

    subroutine kELMGetHD_QflxGlciceFrz_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxGlciceFrz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxGlciceFrz_C

    subroutine kELMGetHD_QflxIrrDemand_C(elm, values, length, status) &
        bind(C, name="kELMGetHD_QflxIrrDemand")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetHD_QflxIrrDemand_C

    subroutine kELMComputeHydrologyDrainage_C(elm, status) &
        bind(C, name="kELMComputeHydrologyDrainage")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeHydrologyDrainage_C

    subroutine kELMInitLF_C(elm, numCols, numPatches, numTopounits, numGridcells, status) &
        bind(C, name="kELMInitLF")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numTopounits
      integer(c_int), value :: numGridcells
      integer(c_int)        :: status
    end subroutine kELMInitLF_C

    subroutine kELMSetLF_PatchColumn_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_PatchColumn_C

    subroutine kELMSetLF_PatchTopounit_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_PatchTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_PatchTopounit_C

    subroutine kELMSetLF_ColGridcell_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ColGridcell_C

    subroutine kELMSetLF_Snl_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Snl_C

    subroutine kELMSetLF_TGrndIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_TGrndIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_TGrndIn_C

    subroutine kELMSetLF_Lakedepth_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Lakedepth")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Lakedepth_C

    subroutine kELMSetLF_Lakefetch_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Lakefetch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Lakefetch_C

    subroutine kELMSetLF_Savedtke1_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Savedtke1")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Savedtke1_C

    subroutine kELMSetLF_UstLakeIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_UstLakeIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_UstLakeIn_C

    subroutine kELMSetLF_Z0mgColIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Z0mgColIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Z0mgColIn_C

    subroutine kELMSetLF_Dz_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_Dz_C

    subroutine kELMSetLF_DzLake_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_DzLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_DzLake_C

    subroutine kELMSetLF_TLake_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_TLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_TLake_C

    subroutine kELMSetLF_TSoisno_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_TSoisno_C

    subroutine kELMSetLF_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_H2osoiLiq_C

    subroutine kELMSetLF_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_H2osoiIce_C

    subroutine kELMSetLF_Sabg_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Sabg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Sabg_C

    subroutine kELMSetLF_ForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcHgtUPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcHgtUPatch_C

    subroutine kELMSetLF_ForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcHgtTPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcHgtTPatch_C

    subroutine kELMSetLF_ForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcHgtQPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcHgtQPatch_C

    subroutine kELMSetLF_FsdsNirD_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_FsdsNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_FsdsNirD_C

    subroutine kELMSetLF_FsdsNirI_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_FsdsNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_FsdsNirI_C

    subroutine kELMSetLF_FsrNirD_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_FsrNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_FsrNirD_C

    subroutine kELMSetLF_FsrNirI_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_FsrNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_FsrNirI_C

    subroutine kELMSetLF_SabgLyr_C(elm, values, sz, status) &
        bind(C, name="kELMSetLF_SabgLyr")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLF_SabgLyr_C

    subroutine kELMSetLF_ForcT_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcT")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcT_C

    subroutine kELMSetLF_ForcTh_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcTh")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcTh_C

    subroutine kELMSetLF_ForcQ_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcQ")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcQ_C

    subroutine kELMSetLF_ForcPbot_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcPbot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcPbot_C

    subroutine kELMSetLF_ForcRho_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcRho")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcRho_C

    subroutine kELMSetLF_ForcU_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcU_C

    subroutine kELMSetLF_ForcV_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcV")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcV_C

    subroutine kELMSetLF_ForcLwrad_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcLwrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcLwrad_C

    subroutine kELMSetLF_ForcRain_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcRain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcRain_C

    subroutine kELMSetLF_ForcSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_ForcSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_ForcSnow_C

    subroutine kELMSetLF_Lat_C(elm, values, length, status) &
        bind(C, name="kELMSetLF_Lat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLF_Lat_C

    subroutine kELMGetLF_TGrndOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_TGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_TGrndOut_C

    subroutine kELMGetLF_Z0mgColOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Z0mgColOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Z0mgColOut_C

    subroutine kELMGetLF_Z0hgCol_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Z0hgCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Z0hgCol_C

    subroutine kELMGetLF_Z0qgCol_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Z0qgCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Z0qgCol_C

    subroutine kELMGetLF_UstLakeOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_UstLakeOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_UstLakeOut_C

    subroutine kELMGetLF_Betaprime_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Betaprime")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Betaprime_C

    subroutine kELMGetLF_Ks_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Ks")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Ks_C

    subroutine kELMGetLF_Ws_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Ws")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Ws_C

    subroutine kELMGetLF_LakeRaw_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_LakeRaw")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_LakeRaw_C

    subroutine kELMGetLF_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxShGrnd_C

    subroutine kELMGetLF_EflxShTot_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxShTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxShTot_C

    subroutine kELMGetLF_EflxLhGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxLhGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxLhGrnd_C

    subroutine kELMGetLF_EflxLhTot_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxLhTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxLhTot_C

    subroutine kELMGetLF_EflxLwradOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxLwradOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxLwradOut_C

    subroutine kELMGetLF_EflxLwradNet_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxLwradNet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxLwradNet_C

    subroutine kELMGetLF_EflxGnet_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxGnet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxGnet_C

    subroutine kELMGetLF_EflxSoilGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_EflxSoilGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_EflxSoilGrnd_C

    subroutine kELMGetLF_Taux_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Taux")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Taux_C

    subroutine kELMGetLF_Tauy_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Tauy")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Tauy_C

    subroutine kELMGetLF_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_QflxEvapSoi_C

    subroutine kELMGetLF_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_QflxEvapTot_C

    subroutine kELMGetLF_QflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_QflxPrecGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_QflxPrecGrnd_C

    subroutine kELMGetLF_Ram1_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Ram1")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Ram1_C

    subroutine kELMGetLF_Ram1Lake_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_Ram1Lake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_Ram1Lake_C

    subroutine kELMGetLF_TRef2m_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_TRef2m")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_TRef2m_C

    subroutine kELMGetLF_QRef2m_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_QRef2m")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_QRef2m_C

    subroutine kELMGetLF_RhRef2m_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_RhRef2m")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_RhRef2m_C

    subroutine kELMGetLF_TVeg_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_TVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_TVeg_C

    subroutine kELMGetLF_SabgChk_C(elm, values, length, status) &
        bind(C, name="kELMGetLF_SabgChk")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLF_SabgChk_C

    subroutine kELMComputeLakeFluxes_C(elm, status) &
        bind(C, name="kELMComputeLakeFluxes")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeLakeFluxes_C

    subroutine kELMInitLT_C(elm, numCols, numPatches, dtime, status) &
        bind(C, name="kELMInitLT")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitLT_C

    subroutine kELMSetLT_PatchColumn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_PatchColumn_C

    subroutine kELMSetLT_Snl_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_Snl_C

    subroutine kELMSetLT_Lakedepth_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_Lakedepth")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_Lakedepth_C

    subroutine kELMSetLT_Etal_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_Etal")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_Etal_C

    subroutine kELMSetLT_Ks_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_Ks")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_Ks_C

    subroutine kELMSetLT_Ws_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_Ws")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_Ws_C

    subroutine kELMSetLT_LakeRaw_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_LakeRaw")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_LakeRaw_C

    subroutine kELMSetLT_TGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_TGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_TGrnd_C

    subroutine kELMSetLT_H2osnoIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_H2osnoIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_H2osnoIn_C

    subroutine kELMSetLT_SnowDepthIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_SnowDepthIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_SnowDepthIn_C

    subroutine kELMSetLT_DzLake_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_DzLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_DzLake_C

    subroutine kELMSetLT_ZLake_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_ZLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_ZLake_C

    subroutine kELMSetLT_Dz_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Dz_C

    subroutine kELMSetLT_Z_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Z")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Z_C

    subroutine kELMSetLT_Zi_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Zi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Zi_C

    subroutine kELMSetLT_TLakeIn_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_TLakeIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_TLakeIn_C

    subroutine kELMSetLT_TSoisnoIn_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_TSoisnoIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_TSoisnoIn_C

    subroutine kELMSetLT_LakeIcefracIn_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_LakeIcefracIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_LakeIcefracIn_C

    subroutine kELMSetLT_H2osoiLiqIn_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_H2osoiLiqIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_H2osoiLiqIn_C

    subroutine kELMSetLT_H2osoiIceIn_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_H2osoiIceIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_H2osoiIceIn_C

    subroutine kELMSetLT_Watsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Watsat_C

    subroutine kELMSetLT_Tksatu_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Tksatu")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Tksatu_C

    subroutine kELMSetLT_Tkmg_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Tkmg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Tkmg_C

    subroutine kELMSetLT_Tkdry_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Tkdry")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Tkdry_C

    subroutine kELMSetLT_Csol_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_Csol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_Csol_C

    subroutine kELMSetLT_Sabg_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_Sabg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_Sabg_C

    subroutine kELMSetLT_FsdsNirD_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_FsdsNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_FsdsNirD_C

    subroutine kELMSetLT_FsdsNirI_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_FsdsNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_FsdsNirI_C

    subroutine kELMSetLT_FsrNirD_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_FsrNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_FsrNirD_C

    subroutine kELMSetLT_FsrNirI_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_FsrNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_FsrNirI_C

    subroutine kELMSetLT_EflxGnetIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_EflxGnetIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_EflxGnetIn_C

    subroutine kELMSetLT_EflxShTotIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_EflxShTotIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_EflxShTotIn_C

    subroutine kELMSetLT_EflxShGrndIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_EflxShGrndIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_EflxShGrndIn_C

    subroutine kELMSetLT_EflxSoilGrndIn_C(elm, values, length, status) &
        bind(C, name="kELMSetLT_EflxSoilGrndIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLT_EflxSoilGrndIn_C

    subroutine kELMSetLT_SabgLyr_C(elm, values, sz, status) &
        bind(C, name="kELMSetLT_SabgLyr")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLT_SabgLyr_C

    subroutine kELMGetLT_LakeIcethick_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_LakeIcethick")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_LakeIcethick_C

    subroutine kELMGetLT_Savedtke1_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_Savedtke1")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_Savedtke1_C

    subroutine kELMGetLT_Betaprime_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_Betaprime")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_Betaprime_C

    subroutine kELMGetLT_Lakeresist_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_Lakeresist")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_Lakeresist_C

    subroutine kELMGetLT_HcSoi_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_HcSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_HcSoi_C

    subroutine kELMGetLT_HcSoisno_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_HcSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_HcSoisno_C

    subroutine kELMGetLT_Errsoi_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_Errsoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_Errsoi_C

    subroutine kELMGetLT_H2osnoOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_H2osnoOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_H2osnoOut_C

    subroutine kELMGetLT_SnowDepthOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_SnowDepthOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_SnowDepthOut_C

    subroutine kELMGetLT_QflxSnofrzCol_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_QflxSnofrzCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_QflxSnofrzCol_C

    subroutine kELMGetLT_QflxSnomelt_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_QflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_QflxSnomelt_C

    subroutine kELMGetLT_QflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_QflxSnowMelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_QflxSnowMelt_C

    subroutine kELMGetLT_EflxSnomelt_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_EflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_EflxSnomelt_C

    subroutine kELMGetLT_TLakeOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetLT_TLakeOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLT_TLakeOut_C

    subroutine kELMGetLT_TSoisnoOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetLT_TSoisnoOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLT_TSoisnoOut_C

    subroutine kELMGetLT_LakeIcefracOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetLT_LakeIcefracOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLT_LakeIcefracOut_C

    subroutine kELMGetLT_H2osoiLiqOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetLT_H2osoiLiqOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLT_H2osoiLiqOut_C

    subroutine kELMGetLT_H2osoiIceOut_C(elm, values, sz, status) &
        bind(C, name="kELMGetLT_H2osoiIceOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLT_H2osoiIceOut_C

    subroutine kELMGetLT_FracIceold_C(elm, values, sz, status) &
        bind(C, name="kELMGetLT_FracIceold")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLT_FracIceold_C

    subroutine kELMGetLT_EflxShTotOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_EflxShTotOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_EflxShTotOut_C

    subroutine kELMGetLT_EflxShGrndOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_EflxShGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_EflxShGrndOut_C

    subroutine kELMGetLT_EflxSoilGrndOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_EflxSoilGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_EflxSoilGrndOut_C

    subroutine kELMGetLT_EflxGnetOut_C(elm, values, length, status) &
        bind(C, name="kELMGetLT_EflxGnetOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLT_EflxGnetOut_C

    subroutine kELMComputeLakeTemperature_C(elm, status) &
        bind(C, name="kELMComputeLakeTemperature")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeLakeTemperature_C

    subroutine kELMInitLH_C(elm, numCols, numPatches, numTopounits, numGridcells, dtime, status) &
        bind(C, name="kELMInitLH")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numTopounits
      integer(c_int), value :: numGridcells
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitLH_C

    subroutine kELMAllocateLakeState_C(elm, numCols, numPatches, status) &
        bind(C, name="kELMAllocateLakeState")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int)        :: status
    end subroutine kELMAllocateLakeState_C

    subroutine kELMSetLH_PatchColumn_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_PatchColumn_C

    subroutine kELMSetLH_PatchTopounit_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_PatchTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_PatchTopounit_C

    subroutine kELMSetLH_ColTopounit_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_ColTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_ColTopounit_C

    subroutine kELMSetLH_ColGridcell_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_ColGridcell_C

    subroutine kELMSetLH_ForcRain_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_ForcRain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_ForcRain_C

    subroutine kELMSetLH_ForcSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_ForcSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_ForcSnow_C

    subroutine kELMSetLH_ForcT_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_ForcT")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_ForcT_C

    subroutine kELMSetLH_QflxFloodg_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_QflxFloodg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_QflxFloodg_C

    subroutine kELMSetLH_Snl_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_Snl_C

    subroutine kELMSetLH_DoCapsnow_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_DoCapsnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_DoCapsnow_C

    subroutine kELMSetLH_H2osno_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_H2osno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_H2osno_C

    subroutine kELMSetLH_SnowDepth_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_SnowDepth")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_SnowDepth_C

    subroutine kELMSetLH_TGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_TGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_TGrnd_C

    subroutine kELMSetLH_Begwb_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_Begwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_Begwb_C

    subroutine kELMSetLH_H2osoiLiqDepthIntg_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_H2osoiLiqDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_H2osoiLiqDepthIntg_C

    subroutine kELMSetLH_H2osoiIceDepthIntg_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_H2osoiIceDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_H2osoiIceDepthIntg_C

    subroutine kELMSetLH_QflxSnomelt_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_QflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_QflxSnomelt_C

    subroutine kELMSetLH_QflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_QflxSnowMelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_QflxSnowMelt_C

    subroutine kELMSetLH_EflxSnomelt_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_EflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_EflxSnomelt_C

    subroutine kELMSetLH_Dz_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_Dz_C

    subroutine kELMSetLH_Z_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_Z")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_Z_C

    subroutine kELMSetLH_Zi_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_Zi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_Zi_C

    subroutine kELMSetLH_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_H2osoiLiq_C

    subroutine kELMSetLH_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_H2osoiIce_C

    subroutine kELMSetLH_TSoisno_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_TSoisno_C

    subroutine kELMSetLH_FracIceold_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_FracIceold")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_FracIceold_C

    subroutine kELMSetLH_SnwRds_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_SnwRds")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_SnwRds_C

    subroutine kELMSetLH_Watsat_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_Watsat_C

    subroutine kELMSetLH_DzLake_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_DzLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_DzLake_C

    subroutine kELMSetLH_TLake_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_TLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_TLake_C

    subroutine kELMSetLH_LakeIcefrac_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_LakeIcefrac")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_LakeIcefrac_C

    subroutine kELMSetLH_Imelt_C(elm, values, sz, status) &
        bind(C, name="kELMSetLH_Imelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetLH_Imelt_C

    subroutine kELMSetLH_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_QflxEvapSoi_C

    subroutine kELMSetLH_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_QflxEvapTot_C

    subroutine kELMSetLH_EflxShTot_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_EflxShTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_EflxShTot_C

    subroutine kELMSetLH_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_EflxShGrnd_C

    subroutine kELMSetLH_EflxSoilGrnd_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_EflxSoilGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_EflxSoilGrnd_C

    subroutine kELMSetLH_EflxGnet_C(elm, values, length, status) &
        bind(C, name="kELMSetLH_EflxGnet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLH_EflxGnet_C

    subroutine kELMGetLH_Endwb_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_Endwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_Endwb_C

    subroutine kELMGetLH_QflxQrgwl_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxQrgwl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxQrgwl_C

    subroutine kELMGetLH_QflxRunoff_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxRunoff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxRunoff_C

    subroutine kELMGetLH_QflxSurf_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxSurf_C

    subroutine kELMGetLH_QflxDrain_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxDrain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxDrain_C

    subroutine kELMGetLH_QflxTopSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxTopSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxTopSoil_C

    subroutine kELMGetLH_QflxSlTopSoil_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxSlTopSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxSlTopSoil_C

    subroutine kELMGetLH_QflxFloodc_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxFloodc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxFloodc_C

    subroutine kELMGetLH_QflxInfl_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxInfl_C

    subroutine kELMGetLH_Snowice_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_Snowice")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_Snowice_C

    subroutine kELMGetLH_Snowliq_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_Snowliq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_Snowliq_C

    subroutine kELMGetLH_H2osnoTop_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_H2osnoTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_H2osnoTop_C

    subroutine kELMGetLH_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_FracSnoEff_C

    subroutine kELMGetLH_SnotTop_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_SnotTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_SnotTop_C

    subroutine kELMGetLH_DTdzTop_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_DTdzTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_DTdzTop_C

    subroutine kELMGetLH_SnwRdsTop_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_SnwRdsTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_SnwRdsTop_C

    subroutine kELMGetLH_SnoLiqTop_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_SnoLiqTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_SnoLiqTop_C

    subroutine kELMGetLH_H2osoiVol_C(elm, values, sz, status) &
        bind(C, name="kELMGetLH_H2osoiVol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMGetLH_H2osoiVol_C

    subroutine kELMGetLH_QflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxPrecGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxPrecGrnd_C

    subroutine kELMGetLH_QflxSnowGrndPatch_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxSnowGrndPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxSnowGrndPatch_C

    subroutine kELMGetLH_QflxRainGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxRainGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxRainGrnd_C

    subroutine kELMGetLH_QflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxEvapGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxEvapGrnd_C

    subroutine kELMGetLH_QflxSubSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxSubSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxSubSnow_C

    subroutine kELMGetLH_QflxDewSnow_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxDewSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxDewSnow_C

    subroutine kELMGetLH_QflxDewGrnd_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxDewGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxDewGrnd_C

    subroutine kELMGetLH_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxSnwcpIce_C

    subroutine kELMGetLH_QflxSnwcpLiq_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_QflxSnwcpLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_QflxSnwcpLiq_C

    subroutine kELMGetLH_EflxGrndLake_C(elm, values, length, status) &
        bind(C, name="kELMGetLH_EflxGrndLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetLH_EflxGrndLake_C

    subroutine kELMComputeLakeHydrology_C(elm, status) &
        bind(C, name="kELMComputeLakeHydrology")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeLakeHydrology_C

    ! ── Shared-metadata + global col/lun setters ─────────────────────────────

    subroutine kELMInitSharedMetadata_C(elm, numTopounits, numGridcells, &
        numNolakec, numNolakep, numHydrologyCols, dtime, status) &
        bind(C, name="kELMInitSharedMetadata")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numTopounits, numGridcells
      integer(c_int), value :: numNolakec, numNolakep
      integer(c_int), value :: numHydrologyCols
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMInitSharedMetadata_C

    subroutine kELMSetColItype_C(elm, values, length, status) &
        bind(C, name="kELMSetColItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColItype_C

    subroutine kELMSetColIsSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColIsSoil_C

    subroutine kELMSetColIsCrop_C(elm, values, length, status) &
        bind(C, name="kELMSetColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColIsCrop_C

    subroutine kELMSetColActive_C(elm, values, length, status) &
        bind(C, name="kELMSetColActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColActive_C

    subroutine kELMSetLunItype_C(elm, values, length, status) &
        bind(C, name="kELMSetLunItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetLunItype_C


    subroutine kELMSetColTopounit_C(elm, values, length, status) &
        bind(C, name="kELMSetColTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColTopounit_C

    subroutine kELMSetColGridcell_C(elm, values, length, status) &
        bind(C, name="kELMSetColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColGridcell_C

    subroutine kELMSetDzSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetDzSoi")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), intent(in) :: sz(2)
      integer(c_int)        :: status
    end subroutine kELMSetDzSoi_C

    subroutine kELMSetSharedFilterNolakec_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedFilterNolakec")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedFilterNolakec_C

    subroutine kELMSetSharedFilterNolakep_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedFilterNolakep")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedFilterNolakep_C

    subroutine kELMSetSharedFilterHydrologyc_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedFilterHydrologyc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedFilterHydrologyc_C


    ! ── Natural-domain compute wrappers ────────────────────────────────────────

    subroutine kELMComputeSoilTemperatureNatural_C(elm, status) &
        bind(C, name="kELMComputeSoilTemperatureNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeSoilTemperatureNatural_C

    subroutine kELMComputeSoilFluxesNatural_C(elm, status) &
        bind(C, name="kELMComputeSoilFluxesNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeSoilFluxesNatural_C

    subroutine kELMComputeSurfaceRunoffInfiltration_C(elm, status) &
        bind(C, name="kELMComputeSurfaceRunoffInfiltration")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeSurfaceRunoffInfiltration_C

    subroutine kELMComputeRootWaterUpdateNatural_C(elm, status) &
        bind(C, name="kELMComputeRootWaterUpdateNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeRootWaterUpdateNatural_C

    subroutine kELMGetWaterInventoryNatural_C(elm, values, length, status) &
        bind(C, name="kELMGetWaterInventoryNatural")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetWaterInventoryNatural_C

    subroutine kELMComputeWaterBalanceCheckNatural_C(elm, status) &
        bind(C, name="kELMComputeWaterBalanceCheckNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeWaterBalanceCheckNatural_C

    subroutine kELMComputeBeginWaterBalanceNatural_C(elm, status) &
        bind(C, name="kELMComputeBeginWaterBalanceNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeBeginWaterBalanceNatural_C

    subroutine kELMComputeWaterTableNatural_C(elm, status) &
        bind(C, name="kELMComputeWaterTableNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeWaterTableNatural_C

    subroutine kELMComputeHydrologyDrainageNatural_C(elm, status) &
        bind(C, name="kELMComputeHydrologyDrainageNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeHydrologyDrainageNatural_C


    ! ---- Shared-kernel / naturalCol bindings added for the E3SM driver ----
    ! These C entry points already existed; only the Fortran bindings were
    ! missing, so an integrated Fortran caller could not reach the _p1 and
    ! _soi layer views, the thermal properties, or the ground heat flux.
    subroutine kELMGetTH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMGetTH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMGetTH2osfc_C
    subroutine kELMGetTSoisno_C(elm, values, sz, status) &
        bind(C, name="kELMGetTSoisno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetTSoisno_C
    subroutine kELMSetBegwb_C(elm, values, length, status) &
        bind(C, name="kELMSetBegwb")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetBegwb_C
    subroutine kELMSetColNpfts_C(elm, values, length, status) &
        bind(C, name="kELMSetColNpfts")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColNpfts_C
    subroutine kELMSetColPfti_C(elm, values, length, status) &
        bind(C, name="kELMSetColPfti")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetColPfti_C
    subroutine kELMSetCsol_C(elm, values, sz, status) &
        bind(C, name="kELMSetCsol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetCsol_C
    subroutine kELMSetDhsdT_C(elm, values, length, status) &
        bind(C, name="kELMSetDhsdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDhsdT_C
    subroutine kELMSetDzH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetDzH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetDzH2osfc_C
    subroutine kELMSetDzP1_C(elm, values, sz, status) &
        bind(C, name="kELMSetDzP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetDzP1_C
    subroutine kELMSetEflxBot_C(elm, values, length, status) &
        bind(C, name="kELMSetEflxBot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetEflxBot_C
    subroutine kELMSetFSurfCol_C(elm, values, length, status) &
        bind(C, name="kELMSetFSurfCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFSurfCol_C
    subroutine kELMSetFracH2osfcAct_C(elm, values, length, status) &
        bind(C, name="kELMSetFracH2osfcAct")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFracH2osfcAct_C
    subroutine kELMSetFrostTable_C(elm, values, length, status) &
        bind(C, name="kELMSetFrostTable")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetFrostTable_C
    subroutine kELMSetH2ocanCol_C(elm, values, length, status) &
        bind(C, name="kELMSetH2ocanCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetH2ocanCol_C
    subroutine kELMSetH2osfcThresh_C(elm, values, length, status) &
        bind(C, name="kELMSetH2osfcThresh")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetH2osfcThresh_C
    subroutine kELMSetH2osoiIceP1_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiIceP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiIceP1_C
    subroutine kELMSetH2osoiIceSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiIceSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiIceSoi_C
    subroutine kELMSetH2osoiLiqP1_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiLiqP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiLiqP1_C
    subroutine kELMSetH2osoiLiqSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiLiqSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiLiqSoi_C
    subroutine kELMSetH2osoiVol_C(elm, values, sz, status) &
        bind(C, name="kELMSetH2osoiVol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetH2osoiVol_C
    subroutine kELMSetHksat_C(elm, values, sz, status) &
        bind(C, name="kELMSetHksat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetHksat_C
    subroutine kELMSetHsH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetHsH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHsH2osfc_C
    subroutine kELMSetHsSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetHsSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHsSoil_C
    subroutine kELMSetHsTopSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetHsTopSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetHsTopSnow_C
    subroutine kELMSetIsOnCropCol_C(elm, values, length, status) &
        bind(C, name="kELMSetIsOnCropCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetIsOnCropCol_C
    subroutine kELMSetIsOnSoilCol_C(elm, values, length, status) &
        bind(C, name="kELMSetIsOnSoilCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetIsOnSoilCol_C
    subroutine kELMSetNlevbed_C(elm, values, length, status) &
        bind(C, name="kELMSetNlevbed")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetNlevbed_C
    subroutine kELMSetPatchActive_C(elm, values, length, status) &
        bind(C, name="kELMSetPatchActive")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetPatchActive_C
    subroutine kELMSetPatchLandunit_C(elm, values, length, status) &
        bind(C, name="kELMSetPatchLandunit")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetPatchLandunit_C
    subroutine kELMSetQflxFloodc_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxFloodc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxFloodc_C
    subroutine kELMSetQflxGlciceFrz_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxGlciceFrz")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxGlciceFrz_C
    subroutine kELMSetQflxIrrig_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxIrrig")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxIrrig_C
    subroutine kELMSetQflxSnowH2osfc_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxSnowH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxSnowH2osfc_C
    subroutine kELMSetQflxTopSoil_C(elm, values, length, status) &
        bind(C, name="kELMSetQflxTopSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetQflxTopSoil_C
    subroutine kELMSetSabgLyrCol_C(elm, values, sz, status) &
        bind(C, name="kELMSetSabgLyrCol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetSabgLyrCol_C
    subroutine kELMSetSharedForcRain_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedForcRain")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedForcRain_C
    subroutine kELMSetSharedForcSnow_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedForcSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedForcSnow_C
    subroutine kELMSetSharedFover_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedFover")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedFover_C
    subroutine kELMSetSharedQflxFloodg_C(elm, values, length, status) &
        bind(C, name="kELMSetSharedQflxFloodg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetSharedQflxFloodg_C
    subroutine kELMSetTSoisnoP1_C(elm, values, sz, status) &
        bind(C, name="kELMSetTSoisnoP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTSoisnoP1_C
    subroutine kELMSetTkdry_C(elm, values, sz, status) &
        bind(C, name="kELMSetTkdry")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTkdry_C
    subroutine kELMSetTkmg_C(elm, values, sz, status) &
        bind(C, name="kELMSetTkmg")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTkmg_C
    subroutine kELMSetTksatu_C(elm, values, sz, status) &
        bind(C, name="kELMSetTksatu")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTksatu_C
    subroutine kELMSetTopoSlope_C(elm, values, length, status) &
        bind(C, name="kELMSetTopoSlope")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetTopoSlope_C
    subroutine kELMSetTotalPlantStoredH2o_C(elm, values, length, status) &
        bind(C, name="kELMSetTotalPlantStoredH2o")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetTotalPlantStoredH2o_C
    subroutine kELMSetTssbef_C(elm, values, sz, status) &
        bind(C, name="kELMSetTssbef")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetTssbef_C
    subroutine kELMSetWa_C(elm, values, length, status) &
        bind(C, name="kELMSetWa")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetWa_C
    subroutine kELMSetWatsatSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetWatsatSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetWatsatSoi_C
    subroutine kELMSetWtfact_C(elm, values, length, status) &
        bind(C, name="kELMSetWtfact")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetWtfact_C
    subroutine kELMSetZP1_C(elm, values, sz, status) &
        bind(C, name="kELMSetZP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetZP1_C
    subroutine kELMSetZiP1_C(elm, values, sz, status) &
        bind(C, name="kELMSetZiP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetZiP1_C
    subroutine kELMSetZwt_C(elm, values, length, status) &
        bind(C, name="kELMSetZwt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZwt_C
    subroutine kELMSetZwtPerched_C(elm, values, length, status) &
        bind(C, name="kELMSetZwtPerched")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetZwtPerched_C
    subroutine kELMGetH2osoiLiqSoi_C(elm, values, sz, status) &
        bind(C, name="kELMGetH2osoiLiqSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetH2osoiLiqSoi_C
    subroutine kELMGetDz_C(elm, values, sz, status) &
        bind(C, name="kELMGetDz")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetDz_C
    subroutine kELMGetH2osoiIce_C(elm, values, sz, status) &
        bind(C, name="kELMGetH2osoiIce")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetH2osoiIce_C
    subroutine kELMGetH2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="kELMGetH2osoiLiq")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetH2osoiLiq_C
    subroutine kELMGetH2osoiIceSoi_C(elm, values, sz, status) &
        bind(C, name="kELMGetH2osoiIceSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMGetH2osoiIceSoi_C
    subroutine kELMComputeSoilWaterNatural_C(elm, dtime, status) &
        bind(C, name="kELMComputeSoilWaterNatural")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine kELMComputeSoilWaterNatural_C

    subroutine kELMSetZcSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetZcSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetZcSoi_C

    subroutine kELMSetZiSoi_C(elm, values, sz, status) &
        bind(C, name="kELMSetZiSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine kELMSetZiSoi_C

    ! --- History output (minimal monthly h0-equivalent registry) ---

    subroutine kELMHistoryActivateDefaults_C(elm, status) &
        bind(C, name="kELMHistoryActivateDefaults")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMHistoryActivateDefaults_C

    subroutine kELMHistoryActivate_C(elm, name, status) &
        bind(C, name="kELMHistoryActivate")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: name
      integer(c_int)     :: status
    end subroutine kELMHistoryActivate_C

    function kELMHistoryActiveCount_C(elm, status) result(n) &
        bind(C, name="kELMHistoryActiveCount")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
      integer(c_int)     :: n
    end function kELMHistoryActiveCount_C

    subroutine kELMHistoryActiveName_C(elm, i, buf, buflen, status) &
        bind(C, name="kELMHistoryActiveName")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine kELMHistoryActiveName_C

    subroutine kELMHistoryActiveUnits_C(elm, i, buf, buflen, status) &
        bind(C, name="kELMHistoryActiveUnits")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine kELMHistoryActiveUnits_C

    subroutine kELMHistoryActiveLongName_C(elm, i, buf, buflen, status) &
        bind(C, name="kELMHistoryActiveLongName")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine kELMHistoryActiveLongName_C

    function kELMHistoryActiveIsAvg_C(elm, i, status) result(is_avg) &
        bind(C, name="kELMHistoryActiveIsAvg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      integer(c_int)        :: status
      integer(c_int)        :: is_avg
    end function kELMHistoryActiveIsAvg_C

    function kELMHistoryActiveNlev_C(elm, i, status) result(nlev) &
        bind(C, name="kELMHistoryActiveNlev")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      integer(c_int)        :: status
      integer(c_int)        :: nlev
    end function kELMHistoryActiveNlev_C

    subroutine kELMHistoryActiveLevDim_C(elm, i, buf, buflen, status) &
        bind(C, name="kELMHistoryActiveLevDim")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine kELMHistoryActiveLevDim_C

    subroutine kELMHistorySubgridSetLayout_C(elm, ncol, col_surf, col_idx, col_cell, &
        col_active, npatch, pch_surf, pch_idx, pch_col, pch_active, status) &
        bind(C, name="kELMHistorySubgridSetLayout")
      import :: c_ptr, c_int
      type(c_ptr), value         :: elm
      integer(c_int), value      :: ncol, npatch
      integer(c_int), intent(in) :: col_surf(*), col_idx(*), col_cell(*), col_active(*)
      integer(c_int), intent(in) :: pch_surf(*), pch_idx(*), pch_col(*), pch_active(*)
      integer(c_int)             :: status
    end subroutine kELMHistorySubgridSetLayout_C

    subroutine kELMHistorySubgridActivate_C(elm, name, status) &
        bind(C, name="kELMHistorySubgridActivate")
      import :: c_ptr, c_int, c_char
      type(c_ptr), value                 :: elm
      character(kind=c_char), intent(in) :: name(*)
      integer(c_int)                     :: status
    end subroutine kELMHistorySubgridActivate_C

    function kELMHistorySubgridCount_C(elm, status) result(n) &
        bind(C, name="kELMHistorySubgridCount")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
      integer(c_int)     :: n
    end function kELMHistorySubgridCount_C

    subroutine kELMHistorySubgridInfo_C(elm, i, name, name_len, units, units_len, &
        long_name, long_name_len, levdim, levdim_len, is_patch, nlev, avgflag, status) &
        bind(C, name="kELMHistorySubgridInfo")
      import :: c_ptr, c_int, c_char
      type(c_ptr), value                  :: elm
      integer(c_int), value               :: i, name_len, units_len, long_name_len, levdim_len
      character(kind=c_char), intent(out) :: name(*), units(*), long_name(*), levdim(*)
      integer(c_int)                      :: is_patch, nlev, avgflag, status
    end subroutine kELMHistorySubgridInfo_C

    subroutine kELMHistorySubgridGet_C(elm, i, values, length, status) &
        bind(C, name="kELMHistorySubgridGet")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value          :: elm
      integer(c_int), value       :: i, length
      real(c_double), intent(out) :: values(*)
      integer(c_int)              :: status
    end subroutine kELMHistorySubgridGet_C

    subroutine kELMHistoryAccumulate_C(elm, status) &
        bind(C, name="kELMHistoryAccumulate")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMHistoryAccumulate_C

    subroutine kELMHistoryNormalize_C(elm, status) &
        bind(C, name="kELMHistoryNormalize")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMHistoryNormalize_C

    subroutine kELMHistoryGetField_C(elm, name, values, length, status) &
        bind(C, name="kELMHistoryGetField")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: name
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMHistoryGetField_C

    function kELMLnd2AtmFieldCount_C() result(n) &
        bind(C, name="kELMLnd2AtmFieldCount")
      import :: c_int
      integer(c_int) :: n
    end function kELMLnd2AtmFieldCount_C

    subroutine kELMLnd2AtmSetPatchMap_C(elm, col_npfts, col_pfti, ncol, wtcol, npatch, status) &
        bind(C, name="kELMLnd2AtmSetPatchMap")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: col_npfts, col_pfti
      integer(c_int), value :: ncol
      type(c_ptr), value    :: wtcol
      integer(c_int), value :: npatch
      integer(c_int)        :: status
    end subroutine kELMLnd2AtmSetPatchMap_C

    subroutine kELMComputeLnd2Atm_C(elm, status) &
        bind(C, name="kELMComputeLnd2Atm")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMComputeLnd2Atm_C

    subroutine kELMGetLnd2Atm_C(elm, values, ncell, nfield, status) &
        bind(C, name="kELMGetLnd2Atm")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: ncell, nfield
      integer(c_int)        :: status
    end subroutine kELMGetLnd2Atm_C

    subroutine kELMRestartFieldCount_C(elm, count, status) &
        bind(C, name="kELMRestartFieldCount")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: count
      integer(c_int)     :: status
    end subroutine kELMRestartFieldCount_C

    subroutine kELMRestartFieldInfo_C(elm, i, name, namelen, n1, n2, kind, status) &
        bind(C, name="kELMRestartFieldInfo")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: name
      integer(c_int), value :: namelen
      integer(c_int)        :: n1, n2, kind
      integer(c_int)        :: status
    end subroutine kELMRestartFieldInfo_C

    subroutine kELMRestartFieldGet_C(elm, i, buf, length, status) &
        bind(C, name="kELMRestartFieldGet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMRestartFieldGet_C

    subroutine kELMRestartFieldSet_C(elm, i, buf, length, status) &
        bind(C, name="kELMRestartFieldSet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMRestartFieldSet_C

    subroutine kELMRestartFieldClass_C(elm, i, cls, status) &
        bind(C, name="kELMRestartFieldClass")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      integer(c_int)        :: cls
      integer(c_int)        :: status
    end subroutine kELMRestartFieldClass_C

    subroutine kELMRestartPoisonScratch_C(elm, trap, count, status) &
        bind(C, name="kELMRestartPoisonScratch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: trap
      integer(c_int)        :: count
      integer(c_int)        :: status
    end subroutine kELMRestartPoisonScratch_C

    subroutine kELMRestartRebuildH2osoiVol_C(elm, status) &
        bind(C, name="kELMRestartRebuildH2osoiVol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMRestartRebuildH2osoiVol_C

    ! ---- Lake surface (Stage 6.5) ----
    subroutine kELMHistorySetLandunitWeights_C(elm, lake_of_natcol, wt_nat, &
        wt_lake, length, status) bind(C, name="kELMHistorySetLandunitWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int)        :: lake_of_natcol(*)
      real(c_double)        :: wt_nat(*), wt_lake(*)
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMHistorySetLandunitWeights_C

    subroutine kELMHistorySetUrbanWeights_C(elm, lun_ptr, lun_idx, nidx, &
        wt_urb_lun, col_wt, col_sf, col_ss, nurb, length, status) &
        bind(C, name="kELMHistorySetUrbanWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int)        :: lun_ptr(*), lun_idx(*)
      integer(c_int), value :: nidx
      real(c_double)        :: wt_urb_lun(*), col_wt(*), col_sf(*), col_ss(*)
      integer(c_int), value :: nurb, length
      integer(c_int)        :: status
    end subroutine kELMHistorySetUrbanWeights_C

    subroutine kELMHistorySetCropWeights_C(elm, col_ptr, col_idx, col_wt, ncidx, &
        pch_ptr, pch_idx, pch_wt, npidx, length, status) &
        bind(C, name="kELMHistorySetCropWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int)        :: col_ptr(*), col_idx(*), pch_ptr(*), pch_idx(*)
      real(c_double)        :: col_wt(*), pch_wt(*)
      integer(c_int), value :: ncidx, npidx, length
      integer(c_int)        :: status
    end subroutine kELMHistorySetCropWeights_C

    subroutine kELMSetCropLandunits_C(elm, col_landunit, wtlunit, length, status) &
        bind(C, name="kELMSetCropLandunits")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      integer(c_int), intent(in) :: col_landunit(*)
      real(c_double), intent(in) :: wtlunit(*)
      integer(c_int), value  :: length
      integer(c_int)         :: status
    end subroutine kELMSetCropLandunits_C

    subroutine kELMHistoryRegisterCropFields_C(elm, status) &
        bind(C, name="kELMHistoryRegisterCropFields")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMHistoryRegisterCropFields_C

    ! ---- Urban surface, coupled path (Stage 6.7) ----
    subroutine kELMUrbanBuildFilters_C(elm, status) bind(C, name="kELMUrbanBuildFilters")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMUrbanBuildFilters_C

    subroutine kELMUrbanGatherForcing_C(elm, status) bind(C, name="kELMUrbanGatherForcing")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMUrbanGatherForcing_C

    subroutine kELMComputeBeginWaterBalanceUrban_C(elm, status) bind(C, name="kELMComputeBeginWaterBalanceUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeBeginWaterBalanceUrban_C

    subroutine kELMComputeUrbanRadiationUrban_C(elm, status) bind(C, name="kELMComputeUrbanRadiationUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeUrbanRadiationUrban_C

    subroutine kELMComputeCanopyTemperatureUrban_C(elm, status) bind(C, name="kELMComputeCanopyTemperatureUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeCanopyTemperatureUrban_C

    subroutine kELMComputeUrbanFluxesUrban_C(elm, status) bind(C, name="kELMComputeUrbanFluxesUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeUrbanFluxesUrban_C

    subroutine kELMComputeSoilTemperatureUrban_C(elm, status) bind(C, name="kELMComputeSoilTemperatureUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeSoilTemperatureUrban_C

    subroutine kELMComputeWaterTableUrban_C(elm, status) bind(C, name="kELMComputeWaterTableUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeWaterTableUrban_C

    subroutine kELMComputeWaterBalanceCheckUrban_C(elm, status) bind(C, name="kELMComputeWaterBalanceCheckUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeWaterBalanceCheckUrban_C

    subroutine kELMComputeSurfaceAlbedoUrban_C(elm, status) bind(C, name="kELMComputeSurfaceAlbedoUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeSurfaceAlbedoUrban_C

    subroutine kELMComputeCanopyHydrologyUrban_C(elm, dtime, status) bind(C, name="kELMComputeCanopyHydrologyUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine kELMComputeCanopyHydrologyUrban_C

    subroutine kELMComputeSnowWaterUrban_C(elm, dtime, status) bind(C, name="kELMComputeSnowWaterUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine kELMComputeSnowWaterUrban_C

    subroutine kELMComputeSoilWaterUrban_C(elm, dtime, status) bind(C, name="kELMComputeSoilWaterUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine kELMComputeSoilWaterUrban_C

    subroutine kELMComputeSnowLayersUrban_C(elm, dtime, status) bind(C, name="kELMComputeSnowLayersUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine kELMComputeSnowLayersUrban_C

    subroutine kELMComputeSoilFluxesUrban_C(elm, status) bind(C, name="kELMComputeSoilFluxesUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeSoilFluxesUrban_C

    subroutine kELMComputeSurfaceRunoffInfiltrationUrban_C(elm, status) bind(C, name="kELMComputeSurfaceRunoffInfiltrationUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeSurfaceRunoffInfiltrationUrban_C

    subroutine kELMComputeHydrologyDrainageUrban_C(elm, status) bind(C, name="kELMComputeHydrologyDrainageUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine kELMComputeHydrologyDrainageUrban_C

    subroutine kELMAllocateUrbanSurface_C(elm, numCols, numPatches, status) &
        bind(C, name="kELMAllocateUrbanSurface")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols, numPatches
      integer(c_int)        :: status
    end subroutine kELMAllocateUrbanSurface_C

    subroutine kELMAllocateLakeSurface_C(elm, numCols, status) &
        bind(C, name="kELMAllocateLakeSurface")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int)        :: status
    end subroutine kELMAllocateLakeSurface_C

    ! ---- Glacier surface (glacier plan) ----
    subroutine kELMAllocateGlacierSurface_C(elm, numCols, status) &
        bind(C, name="kELMAllocateGlacierSurface")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int)        :: status
    end subroutine kELMAllocateGlacierSurface_C

    subroutine kELMSetAlbice_C(elm, vis, nir, status) bind(C, name="kELMSetAlbice")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: vis, nir
      integer(c_int)        :: status
    end subroutine kELMSetAlbice_C

    subroutine kELMHistorySetGlacierWeights_C(elm, glc_of_natcol, wt_glc, length, status) &
        bind(C, name="kELMHistorySetGlacierWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int)        :: glc_of_natcol(*)
      real(c_double)        :: wt_glc(*)
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMHistorySetGlacierWeights_C

    subroutine kELMRestartFieldFind_C(elm, name, index, status) &
        bind(C, name="kELMRestartFieldFind")
      import :: c_ptr, c_int, c_char
      type(c_ptr), value     :: elm
      character(kind=c_char) :: name(*)
      integer(c_int)         :: index
      integer(c_int)         :: status
    end subroutine kELMRestartFieldFind_C

    subroutine kELMLakeGatherForcing_C(elm, status) &
        bind(C, name="kELMLakeGatherForcing")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMLakeGatherForcing_C

    subroutine kELMComputeSurfaceAlbedoLake_C(elm, status) &
        bind(C, name="kELMComputeSurfaceAlbedoLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeSurfaceAlbedoLake_C

    subroutine kELMSnowAgeGrainLake_C(elm, status) &
        bind(C, name="kELMSnowAgeGrainLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMSnowAgeGrainLake_C

    subroutine kELMComputeSurfaceRadiationLake_C(elm, status) &
        bind(C, name="kELMComputeSurfaceRadiationLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeSurfaceRadiationLake_C

    subroutine kELMComputeLakeFluxesLake_C(elm, status) &
        bind(C, name="kELMComputeLakeFluxesLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeLakeFluxesLake_C

    subroutine kELMComputeLakeTemperatureLake_C(elm, dtime, status) &
        bind(C, name="kELMComputeLakeTemperatureLake")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeLakeTemperatureLake_C

    subroutine kELMComputeLakeHydrologyLake_C(elm, dtime, status) &
        bind(C, name="kELMComputeLakeHydrologyLake")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeLakeHydrologyLake_C

    subroutine kELMComputeBeginWaterBalanceLake_C(elm, status) &
        bind(C, name="kELMComputeBeginWaterBalanceLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine kELMComputeBeginWaterBalanceLake_C

    subroutine kELMComputeWaterBalanceCheckLake_C(elm, dtime, status) &
        bind(C, name="kELMComputeWaterBalanceCheckLake")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine kELMComputeWaterBalanceCheckLake_C

    function kELMHistoryGetNacs_C(elm, status) result(nacs) &
        bind(C, name="kELMHistoryGetNacs")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
      integer(c_int)     :: nacs
    end function kELMHistoryGetNacs_C

    subroutine kELMHistorySetNacs_C(elm, nacs, status) &
        bind(C, name="kELMHistorySetNacs")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: nacs
      integer(c_int)        :: status
    end subroutine kELMHistorySetNacs_C

    subroutine kELMHistoryReset_C(elm, status) &
        bind(C, name="kELMHistoryReset")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMHistoryReset_C

    ! --- One model step ---

    subroutine kELMSetActiveKernels_C(elm, active, n, status) &
        bind(C, name="kELMSetActiveKernels")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: active
      integer(c_int), value :: n
      integer(c_int)        :: status
    end subroutine kELMSetActiveKernels_C

    function kELMActiveKernelsError_C(elm) result(r) bind(C, name="kELMActiveKernelsError")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int) :: r
    end function kELMActiveKernelsError_C

    subroutine kELMSetStepHook_C(elm, hook, ctx) bind(C, name="kELMSetStepHook")
      import :: c_ptr, c_funptr
      type(c_ptr), value    :: elm
      type(c_funptr), value :: hook
      type(c_ptr), value    :: ctx
    end subroutine kELMSetStepHook_C

    subroutine kELMRunStep_C(elm, inputs, status) bind(C, name="kELMRunStep")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: inputs
      integer(c_int)     :: status
    end subroutine kELMRunStep_C

    function kELMRunStepFailedKernel_C(elm) result(r) bind(C, name="kELMRunStepFailedKernel")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int) :: r
    end function kELMRunStepFailedKernel_C

    subroutine kELMGetBalanceError_C(elm, check, largest, count, stop, cell, text, length, &
        status) &
        bind(C, name="kELMGetBalanceError")
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value     :: elm
      integer(c_int), value  :: check, length
      real(c_double)         :: largest
      integer(c_int)         :: count, stop, cell, status
      character(kind=c_char) :: text(*)
    end subroutine kELMGetBalanceError_C

    subroutine kELMGetBgcStepErrors_C(elm, errors, status) bind(C, name="kELMGetBgcStepErrors")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: errors(5)
      integer(c_int)     :: status
    end subroutine kELMGetBgcStepErrors_C

    subroutine kELMBgcSpinupTransition_C(elm, restart_spinup_state, mode, status) &
        bind(C, name="kELMBgcSpinupTransition")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: restart_spinup_state
      integer(c_int)        :: mode, status
    end subroutine kELMBgcSpinupTransition_C

    subroutine kELMSetBgcParam_C(elm, name, values, n, status) bind(C, name="kELMSetBgcParam")
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value     :: elm
      character(kind=c_char) :: name(*)
      real(c_double)         :: values(*)
      integer(c_int), value  :: n
      integer(c_int)         :: status
    end subroutine kELMSetBgcParam_C

    subroutine kELMSetNumPft_C(elm, npft, status) bind(C, name="kELMSetNumPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: npft
      integer(c_int)        :: status
    end subroutine kELMSetNumPft_C

    subroutine kELMAllocateBgc_C(elm, nlevdecomp, nlevdecomp_full, ndecomp_pools, ntrans, status) &
        bind(C, name="kELMAllocateBgc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: nlevdecomp, nlevdecomp_full, ndecomp_pools, ntrans
      integer(c_int)        :: status
    end subroutine kELMAllocateBgc_C

    subroutine kELMAllocateCrop_C(elm, ncol, npatch, status) bind(C, name="kELMAllocateCrop")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: ncol, npatch
      integer(c_int)        :: status
    end subroutine kELMAllocateCrop_C

    subroutine kELMSelectSoilSurface_C(elm, surface, status) bind(C, name="kELMSelectSoilSurface")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: surface
      integer(c_int)        :: status
    end subroutine kELMSelectSoilSurface_C

    subroutine kELMSetCropStepActive_C(elm, on, status) bind(C, name="kELMSetCropStepActive")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: on
      integer(c_int)        :: status
    end subroutine kELMSetCropStepActive_C

    subroutine kELMSetCropIrrigation_C(elm, irrigated, tz_offset, length, irrigate, status) &
        bind(C, name="kELMSetCropIrrigation")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: irrigated
      type(c_ptr), value    :: tz_offset
      integer(c_int), value :: length
      integer(c_int), value :: irrigate
      integer(c_int)        :: status
    end subroutine kELMSetCropIrrigation_C

    subroutine kELMSetCropPhenologyInputs_C(elm, pcrop, ppercrop, fertnitro, fertphosp, length, status) &
        bind(C, name="kELMSetCropPhenologyInputs")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: pcrop
      type(c_ptr), value    :: ppercrop
      type(c_ptr), value    :: fertnitro
      type(c_ptr), value    :: fertphosp
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine kELMSetCropPhenologyInputs_C

    subroutine kELMFinishBgcParams_C(elm, status) bind(C, name="kELMFinishBgcParams")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine kELMFinishBgcParams_C

    subroutine kELMSetBgcCellForcing_C(elm, ndep, pdep, hdm, lnfm, ncell, status) &
        bind(C, name="kELMSetBgcCellForcing")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: ndep(*), pdep(*), hdm(*), lnfm(*)
      integer(c_int), value :: ncell
      integer(c_int)        :: status
    end subroutine kELMSetBgcCellForcing_C

    subroutine kELMSetCellCO2_C(elm, co2_ppmv, ncell, status) bind(C, name="kELMSetCellCO2")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: co2_ppmv(*)
      integer(c_int), value :: ncell
      integer(c_int)        :: status
    end subroutine kELMSetCellCO2_C

    ! Transient land use (ELM dyn_subgrid; src/dyn_subgrid/dynSubgridDriver.cpp)
    subroutine kELMSetDynPftSlices_C(elm, lower, upper, np, status) bind(C, name="kELMSetDynPftSlices")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: lower(*), upper(*)
      integer(c_int), value :: np
      integer(c_int)        :: status
    end subroutine kELMSetDynPftSlices_C

    subroutine kELMSetDynPftBgcForcing_C(elm, wtgcell, harvest_rate, nc, status) &
        bind(C, name="kELMSetDynPftBgcForcing")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: wtgcell(*), harvest_rate(*)
      integer(c_int), value :: nc
      integer(c_int)        :: status
    end subroutine kELMSetDynPftBgcForcing_C

    subroutine kELMInterpDynPftWeights_C(lower, upper, n, month, day, tod, wt, status) &
        bind(C, name="kELMInterpDynPftWeights")
      import :: c_int, c_double
      real(c_double)        :: lower(*), upper(*), wt(*)
      integer(c_int), value :: n, month, day, tod
      integer(c_int)        :: status
    end subroutine kELMInterpDynPftWeights_C

    subroutine kELMGetDynPftWeights_C(elm, mean, wt, np, status) bind(C, name="kELMGetDynPftWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int), value :: mean, np
      real(c_double)        :: wt(*)
      integer(c_int)        :: status
    end subroutine kELMGetDynPftWeights_C

    subroutine kELMSetDynCropWeights_C(elm, wt_nat, nnat, wt_crop, ncrop, status) &
        bind(C, name="kELMSetDynCropWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: wt_nat(*), wt_crop(*)
      integer(c_int), value :: nnat, ncrop
      integer(c_int)        :: status
    end subroutine kELMSetDynCropWeights_C

    subroutine kELMGetDynCropNaturalWeight_C(elm, wt_nat, nnat, status) &
        bind(C, name="kELMGetDynCropNaturalWeight")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: wt_nat(*)
      integer(c_int), value :: nnat
      integer(c_int)        :: status
    end subroutine kELMGetDynCropNaturalWeight_C

    subroutine kELMGetDynCropHistWeights_C(elm, wt_nat, nnat, wt_crop, wtlunit, ncrop, status) &
        bind(C, name="kELMGetDynCropHistWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double)        :: wt_nat(*), wt_crop(*), wtlunit(*)
      integer(c_int), value :: nnat, ncrop
      integer(c_int)        :: status
    end subroutine kELMGetDynCropHistWeights_C

    ! Dust (ELM DUSTMod; src/biogeochem/DUST.cpp)
    subroutine kELMSetDustEmisScheme_C(elm, scheme, status) &
        bind(C, name="kELMSetDustEmisScheme")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: scheme
      integer(c_int)        :: status
    end subroutine kELMSetDustEmisScheme_C

    subroutine kELMSetDustSoilStatics_C(elm, gwc_thr, mss_frc_cly_vld, n, status) &
        bind(C, name="kELMSetDustSoilStatics")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: gwc_thr
      type(c_ptr), value    :: mss_frc_cly_vld
      integer(c_int), value :: n
      integer(c_int)        :: status
    end subroutine kELMSetDustSoilStatics_C

  end interface

  ! ----------------------------------------------------------------
  ! Public high-level wrappers
  ! ----------------------------------------------------------------
contains

  !> Create an kELM model object.
  subroutine kELMCreate(numNaturalColumns, numNaturalPatches, &
                         numUrbanLandunits, elm, status)
    integer(c_int), intent(in)  :: numNaturalColumns
    integer(c_int), intent(in)  :: numNaturalPatches
    integer(c_int), intent(in)  :: numUrbanLandunits
    type(kELMType), intent(out) :: elm
    integer(c_int), intent(out) :: status

    call kELMCreate_C(numNaturalColumns, numNaturalPatches, &
                       numUrbanLandunits, elm%ptr, status)
  end subroutine kELMCreate

  !> Destroy an kELM model object.
  subroutine kELMDestroy(elm, status)
    type(kELMType), intent(inout) :: elm
    integer(c_int), intent(out) :: status

    call kELMDestroy_C(elm%ptr, status)
  end subroutine kELMDestroy

  ! --- Column-level setters ---

  subroutine kELMSetSnl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSnl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSnl

  subroutine kELMSetSnowDepth(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSnowDepth

  subroutine kELMSetFracSno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFracSno

  subroutine kELMSetModalAer(elm, on, status)
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: on
    integer(c_int), intent(out) :: status
    call kELMSetModalAer_C(elm%ptr, merge(1_c_int, 0_c_int, on), status)
  end subroutine kELMSetModalAer

  subroutine kELMSetSnicarBcEnhancement(elm, bcint_enh, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: bcint_enh(*)
    integer(c_int), intent(out) :: status
    call kELMSetSnicarBcEnhancement_C(elm%ptr, c_loc(bcint_enh), status)
  end subroutine kELMSetSnicarBcEnhancement

  subroutine kELMSetSnicarAerosolOptics(elm, ss_alb, asm_prm, ext_cff, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: ss_alb(*), asm_prm(*), ext_cff(*)
    integer(c_int), intent(out) :: status
    call kELMSetSnicarAerosolOptics_C(elm%ptr, c_loc(ss_alb), c_loc(asm_prm), &
                                       c_loc(ext_cff), status)
  end subroutine kELMSetSnicarAerosolOptics

  subroutine kELMSetForcAer(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetForcAer_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetForcAer

  subroutine kELMSetAlbgrd(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbgrd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbgrd

  subroutine kELMSetAlbgri(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbgri_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbgri

  subroutine kELMSetAlbsod(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbsod_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbsod

  subroutine kELMSetAlbsoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbsoi

  subroutine kELMSetAlbsndHst(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbsndHst_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbsndHst

  subroutine kELMSetAlbsniHst(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbsniHst_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbsniHst

  subroutine kELMSetTSoisnoSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTSoisnoSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTSoisnoSoi

  subroutine kELMSetMssBcphi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssBcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssBcphi

  subroutine kELMSetMssBcpho(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssBcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssBcpho

  subroutine kELMSetMssOcphi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssOcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssOcphi

  subroutine kELMSetMssOcpho(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssOcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssOcpho

  subroutine kELMSetMssDst1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssDst1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssDst1

  subroutine kELMSetMssDst2(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssDst2_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssDst2

  subroutine kELMSetMssDst3(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssDst3_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssDst3

  subroutine kELMSetMssDst4(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMssDst4_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMssDst4

  subroutine kELMSetSnwRds(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSnwRds_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSnwRds

  subroutine kELMGetTSoisnoSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetTSoisnoSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetTSoisnoSno

  subroutine kELMGetH2osoiLiqSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetH2osoiLiqSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetH2osoiLiqSno

  subroutine kELMGetH2osoiIceSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetH2osoiIceSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetH2osoiIceSno

  subroutine kELMGetDzSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetDzSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetDzSno

  subroutine kELMGetSnwRds(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetSnwRds_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetSnwRds

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssBcphi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssBcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssBcphi

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssBcpho(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssBcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssBcpho

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssOcphi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssOcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssOcphi

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssOcpho(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssOcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssOcpho

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssDst1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssDst1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssDst1

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssDst2(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssDst2_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssDst2

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssDst3(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssDst3_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssDst3

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine kELMGetMssDst4(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetMssDst4_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetMssDst4

  subroutine kELMSetTSoisnoSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTSoisnoSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTSoisnoSno

  subroutine kELMSetH2osoiLiqSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiLiqSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiLiqSno

  subroutine kELMSetH2osoiIceSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiIceSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiIceSno

  subroutine kELMSetDzSno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetDzSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetDzSno

  subroutine kELMSetQflxSnofrzLyr(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetQflxSnofrzLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetQflxSnofrzLyr

  subroutine kELMSetSnicarOptics(elm, ss_drc, asm_drc, ext_drc, &
                                  ss_dfs, asm_dfs, ext_dfs, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: ss_drc(*), asm_drc(*), ext_drc(*)
    real(c_double), target, intent(in) :: ss_dfs(*), asm_dfs(*), ext_dfs(*)
    integer(c_int), intent(out) :: status
    call kELMSetSnicarOptics_C(elm%ptr, c_loc(ss_drc), c_loc(asm_drc), &
         c_loc(ext_drc), c_loc(ss_dfs), c_loc(asm_dfs), c_loc(ext_dfs), status)
  end subroutine kELMSetSnicarOptics

  subroutine kELMSetSnowAgeTables(elm, tau, kappa, drdt0, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: tau(*), kappa(*), drdt0(*)
    integer(c_int), intent(out) :: status
    call kELMSetSnowAgeTables_C(elm%ptr, c_loc(tau), c_loc(kappa), &
                                 c_loc(drdt0), status)
  end subroutine kELMSetSnowAgeTables

  subroutine kELMSnowAgeGrainNatural(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMSnowAgeGrainNatural_C(elm%ptr, status)
  end subroutine kELMSnowAgeGrainNatural

  subroutine kELMSetFlxAbsdv(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFlxAbsdv_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFlxAbsdv

  subroutine kELMSetFlxAbsdn(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFlxAbsdn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFlxAbsdn

  subroutine kELMSetFlxAbsiv(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFlxAbsiv_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFlxAbsiv

  subroutine kELMSetFlxAbsin(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFlxAbsin_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFlxAbsin

  ! --- Patch-level setters ---

  subroutine kELMSetPatchColumn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetPatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetPatchColumn

  subroutine kELMSetForcSolad(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetForcSolad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetForcSolad

  subroutine kELMSetForcSolai(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetForcSolai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetForcSolai

  subroutine kELMSetAlbd(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbd

  subroutine kELMSetAlbi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetAlbi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetAlbi

  subroutine kELMSetFabd(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFabd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFabd

  subroutine kELMSetFabi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFabi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFabi

  subroutine kELMSetFtdd(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFtdd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFtdd

  subroutine kELMSetFtid(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFtid_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFtid

  subroutine kELMSetFtii(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetFtii_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetFtii

  subroutine kELMSetElai(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetElai_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetElai

  subroutine kELMSetFsun(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFsun_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFsun

  ! --- Physics ---

  subroutine kELMComputeSurfaceRadiation(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceRadiation_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceRadiation

  ! --- Getters ---

  subroutine kELMGetFsa(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsa_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsa

  subroutine kELMGetFsr(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsr_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsr

  subroutine kELMGetSabv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSabv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSabv

  subroutine kELMGetSabg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSabg

  subroutine kELMGetParveg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetParveg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetParveg

  ! --- Urban landunit setters (1-D real) ---

  subroutine kELMSetUrbanCanyonHWR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanCanyonHWR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanCanyonHWR

  subroutine kELMSetUrbanWtRoadPerv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanWtRoadPerv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanWtRoadPerv

  subroutine kELMSetUrbanViewFactorSR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanViewFactorSR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanViewFactorSR

  subroutine kELMSetUrbanViewFactorSW(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanViewFactorSW_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanViewFactorSW

  subroutine kELMSetUrbanViewFactorWR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanViewFactorWR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanViewFactorWR

  subroutine kELMSetUrbanViewFactorRW(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanViewFactorRW_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanViewFactorRW

  subroutine kELMSetUrbanViewFactorWW(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanViewFactorWW_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanViewFactorWW

  subroutine kELMSetUrbanEmissivityRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanEmissivityRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanEmissivityRoof

  subroutine kELMSetUrbanEmissivityWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanEmissivityWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanEmissivityWall

  subroutine kELMSetUrbanEmissivityImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanEmissivityImpRoad_C(elm%ptr, c_loc(values), length, &
                                          status)
  end subroutine kELMSetUrbanEmissivityImpRoad

  subroutine kELMSetUrbanEmissivityPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanEmissivityPerRoad_C(elm%ptr, c_loc(values), length, &
                                          status)
  end subroutine kELMSetUrbanEmissivityPerRoad

  subroutine kELMSetUrbanTempRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanTempRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanTempRoof

  subroutine kELMSetUrbanTempSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanTempSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanTempSunWall

  subroutine kELMSetUrbanTempShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanTempShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanTempShadeWall

  subroutine kELMSetUrbanTempImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanTempImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanTempImpRoad

  subroutine kELMSetUrbanTempPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanTempPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanTempPerRoad

  subroutine kELMSetUrbanForcLwDown(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcLwDown_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcLwDown

  subroutine kELMSetUrbanFracSnoRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanFracSnoRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanFracSnoRoof

  subroutine kELMSetUrbanFracSnoImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanFracSnoImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanFracSnoImpRoad

  subroutine kELMSetUrbanFracSnoPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanFracSnoPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanFracSnoPerRoad

  ! --- Urban landunit setters (2-D real) ---

  subroutine kELMSetUrbanForcSolad(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcSolad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanForcSolad

  subroutine kELMSetUrbanForcSolai(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcSolai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanForcSolai

  subroutine kELMSetUrbanSabsDirRoof(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDirRoof_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDirRoof

  subroutine kELMSetUrbanSabsDifRoof(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDifRoof_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDifRoof

  subroutine kELMSetUrbanSabsDirSunWall(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDirSunWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDirSunWall

  subroutine kELMSetUrbanSabsDifSunWall(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDifSunWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDifSunWall

  subroutine kELMSetUrbanSabsDirShadeWall(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDirShadeWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDirShadeWall

  subroutine kELMSetUrbanSabsDifShadeWall(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDifShadeWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDifShadeWall

  subroutine kELMSetUrbanSabsDirImpRoad(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDirImpRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDirImpRoad

  subroutine kELMSetUrbanSabsDifImpRoad(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDifImpRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDifImpRoad

  subroutine kELMSetUrbanSabsDirPerRoad(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDirPerRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDirPerRoad

  subroutine kELMSetUrbanSabsDifPerRoad(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetUrbanSabsDifPerRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetUrbanSabsDifPerRoad

  ! --- Urban landunit getters (1-D real) ---

  subroutine kELMGetUrbanNetLwRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanNetLwRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanNetLwRoof

  subroutine kELMGetUrbanNetLwSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanNetLwSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanNetLwSunWall

  subroutine kELMGetUrbanNetLwShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanNetLwShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanNetLwShadeWall

  subroutine kELMGetUrbanNetLwImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanNetLwImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanNetLwImpRoad

  subroutine kELMGetUrbanNetLwPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanNetLwPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanNetLwPerRoad

  subroutine kELMGetUrbanUpLwRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanUpLwRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanUpLwRoof

  subroutine kELMGetUrbanUpLwSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanUpLwSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanUpLwSunWall

  subroutine kELMGetUrbanUpLwShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanUpLwShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanUpLwShadeWall

  subroutine kELMGetUrbanUpLwImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanUpLwImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanUpLwImpRoad

  subroutine kELMGetUrbanUpLwPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanUpLwPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanUpLwPerRoad

  subroutine kELMGetUrbanSabgRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanSabgRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanSabgRoof

  subroutine kELMGetUrbanSabgSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanSabgSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanSabgSunWall

  subroutine kELMGetUrbanSabgShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanSabgShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanSabgShadeWall

  subroutine kELMGetUrbanSabgImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanSabgImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanSabgImpRoad

  subroutine kELMGetUrbanSabgPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanSabgPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanSabgPerRoad

  subroutine kELMGetUrbanFsaRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaRoof

  subroutine kELMGetUrbanFsaSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaSunWall

  subroutine kELMGetUrbanFsaShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaShadeWall

  subroutine kELMGetUrbanFsaImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaImpRoad

  subroutine kELMGetUrbanFsaPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaPerRoad

  subroutine kELMGetUrbanFsaURoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaURoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaURoof

  subroutine kELMGetUrbanFsaUSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaUSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaUSunWall

  subroutine kELMGetUrbanFsaUShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaUShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaUShadeWall

  subroutine kELMGetUrbanFsaUImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaUImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaUImpRoad

  subroutine kELMGetUrbanFsaUPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanFsaUPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanFsaUPerRoad

  ! --- Urban Physics ---

  subroutine kELMComputeUrbanRadiation(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeUrbanRadiation_C(elm%ptr, status)
  end subroutine kELMComputeUrbanRadiation

  ! ==================================================================
  !  CanopyHydrology — column-level setters
  ! ==================================================================

  subroutine kELMSetH2osno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetH2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetH2osno

  subroutine kELMSetIntSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetIntSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetIntSnow

  subroutine kELMSetFracSnoEff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFracSnoEff

  subroutine kELMSetH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetH2osfc

  subroutine kELMSetMicroSigma(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetMicroSigma_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetMicroSigma

  subroutine kELMSetNMelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetNMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetNMelt

  subroutine kELMSetTGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetTGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetTGrnd

  subroutine kELMSetDoCapsnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDoCapsnow

  subroutine kELMSetQflxSnowMelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxSnowMelt

  subroutine kELMSetForcTCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcTCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcTCol

  ! CanopyHydrology — patch-level setters

  subroutine kELMSetEsai(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetEsai_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetEsai

  subroutine kELMSetDewmx(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDewmx_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDewmx

  subroutine kELMSetFracVegNosno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFracVegNosno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFracVegNosno

  subroutine kELMSetH2ocan(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetH2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetH2ocan

  subroutine kELMSetForcRain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcRain

  subroutine kELMSetForcSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcSnow

  subroutine kELMSetForcT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcT

  subroutine kELMSetWtcol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetWtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetWtcol

  subroutine kELMSetPatchItype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetPatchItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetPatchItype

  ! ==================================================================
  !  CanopyHydrology — column-level getters
  ! ==================================================================

  subroutine kELMGetH2osno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetH2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetH2osno

  subroutine kELMGetSnowDepth(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSnowDepth

  subroutine kELMGetIntSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetIntSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetIntSnow

  subroutine kELMGetQflxSnowMelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxSnowMelt

  subroutine kELMGetFracSno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFracSno

  subroutine kELMGetFracSnoEff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFracSnoEff

  subroutine kELMGetFracH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFracH2osfc

  subroutine kELMGetH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetH2osfc

  subroutine kELMGetQflxRainGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxRainGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxRainGrnd

  subroutine kELMGetQflxSnowGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxSnowGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxSnowGrnd

  subroutine kELMGetSnl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSnl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSnl

  ! CanopyHydrology — patch-level getters

  subroutine kELMGetH2ocan(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetH2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetH2ocan

  subroutine kELMGetQflxPrecIntr(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxPrecIntr_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxPrecIntr

  subroutine kELMGetQflxPrecGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxPrecGrnd

  subroutine kELMGetQflxRainGrndPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxRainGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxRainGrndPatch

  subroutine kELMGetQflxSnowGrndPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxSnowGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxSnowGrndPatch

  subroutine kELMGetFwet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFwet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFwet

  subroutine kELMGetFdry(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFdry_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFdry

  ! ==================================================================
  !  CanopyHydrology — Physics
  ! ==================================================================

  subroutine kELMComputeCanopyHydrology(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeCanopyHydrology_C(elm%ptr, dtime, status)
  end subroutine kELMComputeCanopyHydrology

  ! ==================================================================
  !  CanopySunShadeFractions — Setters
  ! ==================================================================

  subroutine kELMSetTlaiZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetTlaiZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetTlaiZ

  subroutine kELMSetFsunZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFsunZ

  subroutine kELMSetFabdSunZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFabdSunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFabdSunZ

  subroutine kELMSetFabdShaZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFabdShaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFabdShaZ

  subroutine kELMSetFabiSunZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFabiSunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFabiSunZ

  subroutine kELMSetFabiShaZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFabiShaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFabiShaZ

  subroutine kELMSetNrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetNrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetNrad

  ! ==================================================================
  !  CanopySunShadeFractions — Getters
  ! ==================================================================

  subroutine kELMGetParsunZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetParsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetParsunZ

  subroutine kELMGetParshaZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetParshaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetParshaZ

  subroutine kELMGetLaisunZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLaisunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLaisunZ

  subroutine kELMGetLaishaZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLaishaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLaishaZ

  subroutine kELMGetLaisun(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLaisun_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLaisun

  subroutine kELMGetLaisha(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLaisha_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLaisha

  ! ==================================================================
  !  CanopySunShadeFractions — Physics
  ! ==================================================================

  subroutine kELMComputeCanopySunShadeFractions(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeCanopySunShadeFractions_C(elm%ptr, status)
  end subroutine kELMComputeCanopySunShadeFractions

  ! ==================================================================
  !  CanopyTemperature — Column-level setters
  ! ==================================================================

  subroutine kELMSetTH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetTH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetTH2osfc

  subroutine kELMSetTSoisno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTSoisno

  subroutine kELMSetH2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiLiq

  subroutine kELMSetH2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiIce

  subroutine kELMSetDz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetDz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetDz

  subroutine kELMSetWatsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetWatsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetWatsat

  subroutine kELMSetWatfc(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetWatfc_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetWatfc

  subroutine kELMSetSucsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSucsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSucsat

  subroutine kELMSetBsw(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetBsw_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetBsw

  subroutine kELMSetSmpmin(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSmpmin_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSmpmin

  subroutine kELMSetForcPbotCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcPbotCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcPbotCol

  subroutine kELMSetForcQCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcQCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcQCol

  subroutine kELMSetForcThCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcThCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcThCol

  ! ==================================================================
  !  CanopyTemperature — Patch-level setters
  ! ==================================================================

  subroutine kELMSetHtop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHtop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHtop

  subroutine kELMSetForcHgtPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcHgtPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcHgtPatch

  ! ==================================================================
  !  CanopyTemperature — PFT parameter setters
  ! ==================================================================

  subroutine kELMSetZ0mrPft(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZ0mrPft_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZ0mrPft

  subroutine kELMSetDisplarPft(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDisplarPft_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDisplarPft

  ! ==================================================================
  !  CanopyTemperature — Column-level getters
  ! ==================================================================

  subroutine kELMGetTGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTGrnd

  subroutine kELMGetEmg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEmg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEmg

  subroutine kELMGetHtvp(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHtvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHtvp

  subroutine kELMGetZii(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZii_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZii

  subroutine kELMGetZ0mg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0mg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0mg

  subroutine kELMGetZ0hg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0hg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0hg

  subroutine kELMGetZ0qg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0qg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0qg

  subroutine kELMGetQg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQg

  subroutine kELMGetQgSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQgSnow

  subroutine kELMGetQgSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQgSoil

  subroutine kELMGetQgH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQgH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQgH2osfc

  subroutine kELMGetDqgdT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetDqgdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetDqgdT

  subroutine kELMGetSoilalpha(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSoilalpha_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSoilalpha

  subroutine kELMGetSoilbeta(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSoilbeta_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSoilbeta

  subroutine kELMGetTSsbef(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetTSsbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetTSsbef

  subroutine kELMGetTH2osfcBef(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTH2osfcBef_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTH2osfcBef

  subroutine kELMGetThv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetThv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetThv

  ! ==================================================================
  !  CanopyTemperature — Patch-level getters
  ! ==================================================================

  subroutine kELMGetEmv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEmv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEmv

  subroutine kELMGetThm(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetThm_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetThm

  subroutine kELMGetZ0m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0m

  subroutine kELMGetZ0mv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0mv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0mv

  subroutine kELMGetZ0hv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0hv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0hv

  subroutine kELMGetZ0qv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZ0qv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZ0qv

  subroutine kELMGetDispla(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetDispla_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetDispla

  subroutine kELMGetForcHgtUPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetForcHgtUPatch

  subroutine kELMGetForcHgtTPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetForcHgtTPatch

  subroutine kELMGetForcHgtQPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetForcHgtQPatch

  subroutine kELMGetEflxShTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxShTot

  subroutine kELMGetEflxLhTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxLhTot

  subroutine kELMGetCgrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetCgrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetCgrnd

  subroutine kELMGetCgrnds(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetCgrnds_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetCgrnds

  subroutine kELMGetCgrndl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetCgrndl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetCgrndl

  subroutine kELMGetQflxEvapTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvapTot

  subroutine kELMGetQflxEvapVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvapVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvapVeg

  subroutine kELMSetQflxTranVegCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxTranVegCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxTranVegCol

  subroutine kELMGetQflxTranVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxTranVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxTranVeg

  subroutine kELMGetEflxShVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxShVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxShVeg

  ! ==================================================================
  !  CanopyTemperature — Physics
  ! ==================================================================

  subroutine kELMComputeCanopyTemperature(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeCanopyTemperature_C(elm%ptr, status)
  end subroutine kELMComputeCanopyTemperature

  ! ==================================================================
  !  CanopyTemperature → BareGroundFluxes bridge setters
  ! ==================================================================

  subroutine kELMSetThv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetThv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetThv

  subroutine kELMSetZii(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZii_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZii

  subroutine kELMSetEmg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetEmg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetEmg

  subroutine kELMSetHtvp(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHtvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHtvp

  subroutine kELMSetZ0mg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZ0mg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZ0mg

  subroutine kELMSetZ0hg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZ0hg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZ0hg

  subroutine kELMSetZ0qg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZ0qg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZ0qg

  subroutine kELMSetQg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQg

  subroutine kELMSetQgSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQgSnow

  subroutine kELMSetQgSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQgSoil

  subroutine kELMSetQgH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQgH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQgH2osfc

  subroutine kELMSetDqgdT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDqgdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDqgdT

  subroutine kELMSetSoilbeta(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSoilbeta_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSoilbeta

  subroutine kELMSetThm(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetThm_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetThm

  subroutine kELMSetForcHgtUPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcHgtUPatch

  subroutine kELMSetForcHgtTPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcHgtTPatch

  subroutine kELMSetForcHgtQPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcHgtQPatch

  subroutine kELMSetFracH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFracH2osfc

  ! ==================================================================
  !  BareGroundFluxes — Setters
  ! ==================================================================

  subroutine kELMSetForcUCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcUCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcUCol

  subroutine kELMSetForcVCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcVCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcVCol

  subroutine kELMSetForcRhoCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcRhoCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcRhoCol

  subroutine kELMSetUgustCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUgustCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUgustCol

  ! ==================================================================
  !  BareGroundFluxes — Getters
  ! ==================================================================

  subroutine kELMGetRam1(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetRam1_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetRam1

  subroutine kELMGetTaux(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTaux_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTaux

  subroutine kELMGetTauy(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTauy_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTauy

  subroutine kELMGetEflxShGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxShGrnd

  subroutine kELMGetEflxShSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxShSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxShSnow

  subroutine kELMGetEflxShSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxShSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxShSoil

  subroutine kELMGetEflxShH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetEflxShH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetEflxShH2osfc

  subroutine kELMGetQflxEvapSoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvapSoi

  subroutine kELMGetQflxEvSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvSnow

  subroutine kELMGetQflxSubSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxSubSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxSubSnow

  subroutine kELMGetQflxDewSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxDewSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxDewSnow

  subroutine kELMGetQflxDewSnowCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxDewSnowCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxDewSnowCol

  subroutine kELMGetQflxEvSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvSoil

  subroutine kELMGetQflxEvH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvH2osfc

  subroutine kELMGetDlrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetDlrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetDlrad

  subroutine kELMGetUlrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUlrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUlrad

  subroutine kELMGetTRef2m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTRef2m

  subroutine kELMGetTRef2mR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTRef2mR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTRef2mR

  subroutine kELMGetQRef2m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQRef2m

  subroutine kELMGetRhRef2m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetRhRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetRhRef2m

  subroutine kELMGetRhRef2mR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetRhRef2mR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetRhRef2mR

  ! ==================================================================
  !  BareGroundFluxes — Physics
  ! ==================================================================

  subroutine kELMComputeBareGroundFluxes(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeBareGroundFluxes_C(elm%ptr, status)
  end subroutine kELMComputeBareGroundFluxes

  ! ==================================================================
  !  CanopyFluxes — Setters
  ! ==================================================================

  subroutine kELMSetLaisun(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLaisun_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLaisun

  subroutine kELMSetLaisha(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLaisha_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLaisha

  subroutine kELMSetFwet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFwet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFwet

  subroutine kELMSetFdry(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFdry_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFdry

  subroutine kELMSetSabv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSabv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSabv

  subroutine kELMSetEmv(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetEmv_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetEmv

  subroutine kELMSetTVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetTVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetTVeg

  subroutine kELMSetBtran(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetBtran_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetBtran

  subroutine kELMSetDleaf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDleaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDleaf

  subroutine kELMSetWoody(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetWoody_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetWoody


  subroutine kELMSetParsunZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetParsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetParsunZ

  subroutine kELMSetParshaZ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetParshaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetParshaZ

  subroutine kELMSetDaylFactor(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDaylFactor_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDaylFactor

  subroutine kELMSetT10(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetT10_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetT10

  subroutine kELMSetOair(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetOair_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetOair

  subroutine kELMSetCair(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetCair_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetCair

  subroutine kELMSetVcmaxcintSun(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetVcmaxcintSun_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetVcmaxcintSun

  subroutine kELMSetVcmaxcintSha(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetVcmaxcintSha_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetVcmaxcintSha

  subroutine kELMSetPhotoUniform(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetPhotoUniform_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetPhotoUniform

  subroutine kELMSetPhotoPftParams(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetPhotoPftParams_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetPhotoPftParams

  subroutine kELMSetUsePhotosynthesis(elm, enable, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: enable
    integer(c_int), intent(out) :: status
    call kELMSetUsePhotosynthesis_C(elm%ptr, enable, status)
  end subroutine kELMSetUsePhotosynthesis

  ! Plant hydraulics (ELM use_hydrstress), on for the rest of the run.
  subroutine kELMSetUseHydrStress(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMSetUseHydrStress_C(elm%ptr, status)
  end subroutine kELMSetUseHydrStress

  subroutine kELMSetHydrStressPftParams(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetHydrStressPftParams_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetHydrStressPftParams

  ! Photosynthesis' CN branch (BGC mode, nu_com 'RD'); use_cn 0 is SP.
  subroutine kELMSetRsubTopGlobalmax(elm, value, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: value
    integer(c_int), intent(out) :: status
    call kELMSetRsubTopGlobalmax_C(elm%ptr, value, status)
  end subroutine kELMSetRsubTopGlobalmax

  subroutine kELMSetPhotoUseCN(elm, use_cn, q10_mr, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: use_cn
    real(c_double), intent(in) :: q10_mr
    integer(c_int), intent(out) :: status
    call kELMSetPhotoUseCN_C(elm%ptr, use_cn, q10_mr, status)
  end subroutine kELMSetPhotoUseCN

  subroutine kELMSetRssunIter(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRssunIter_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRssunIter

  subroutine kELMSetRsshaIter(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRsshaIter_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRsshaIter

  subroutine kELMSetForcLwradCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetForcLwradCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetForcLwradCol

  ! ==================================================================
  !  CanopyFluxes — Getters
  ! ==================================================================

  subroutine kELMGetTVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTVeg

  subroutine kELMGetBtran(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetBtran_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetBtran

  subroutine kELMGetAlbgrd(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetAlbgrd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetAlbgrd

  subroutine kELMGetAlbgri(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetAlbgri_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetAlbgri

  subroutine kELMGetAlbsod(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetAlbsod_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetAlbsod

  subroutine kELMGetAlbsoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetAlbsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetAlbsoi

  subroutine kELMGetAlbd(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetAlbd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetAlbd

  subroutine kELMGetAlbi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetAlbi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetAlbi

  subroutine kELMGetElai(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetElai_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetElai

  subroutine kELMComputeSatellitePhenologyNatural(elm, m1, m2, w1, w2, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in)  :: m1, m2
    real(c_double), intent(in)  :: w1, w2
    integer(c_int), intent(out) :: status
    call kELMComputeSatellitePhenologyNatural_C(elm%ptr, m1, m2, w1, w2, status)
  end subroutine kELMComputeSatellitePhenologyNatural

  subroutine kELMSetPhenActive(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetPhenActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetPhenActive

  subroutine kELMSetMonthlyLai(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMonthlyLai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMonthlyLai

  subroutine kELMSetMonthlySai(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMonthlySai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMonthlySai

  subroutine kELMSetMonthlyHtop(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMonthlyHtop_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMonthlyHtop

  subroutine kELMSetMonthlyHbot(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetMonthlyHbot_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetMonthlyHbot

  subroutine kELMComputePhotosynForcingNatural(elm, nstep, t10_period, &
                                               declin, co2_ppmv, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in)  :: nstep, t10_period
    real(c_double), intent(in)  :: declin, co2_ppmv
    integer(c_int), intent(out) :: status
    call kELMComputePhotosynForcingNatural_C(elm%ptr, nstep, t10_period, &
                                              declin, co2_ppmv, status)
  end subroutine kELMComputePhotosynForcingNatural

  subroutine kELMSetLatRad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLatRad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLatRad

  subroutine kELMSetMaxDayl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetMaxDayl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetMaxDayl

  subroutine kELMComputeSurfaceAlbedoNatural(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceAlbedoNatural_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceAlbedoNatural

  subroutine kELMSetCoszen(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetCoszen_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetCoszen

  subroutine kELMComputeSnowWater(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSnowWater_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSnowWater

  subroutine kELMComputeSnowCompaction(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSnowCompaction_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSnowCompaction

  subroutine kELMComputeSnowLayers(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSnowLayers_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSnowLayers

  subroutine kELMUpdateGroundTemperatureNatural(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMUpdateGroundTemperatureNatural_C(elm%ptr, status)
  end subroutine kELMUpdateGroundTemperatureNatural

  subroutine kELMGetSweOld(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetSweOld_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetSweOld

  subroutine kELMGetImeltReal(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetImeltReal_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetImeltReal

  subroutine kELMGetForcRhoCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetForcRhoCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetForcRhoCol

  subroutine kELMGetQflxEvapGrndCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvapGrndCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvapGrndCol

  subroutine kELMGetQflxEvapGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxEvapGrnd

  subroutine kELMGetHsSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHsSoil

  subroutine kELMGetHsTopSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHsTopSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHsTopSnow

  subroutine kELMGetHsH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHsH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHsH2osfc

  subroutine kELMGetDhsdT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetDhsdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetDhsdT

  subroutine kELMSetCellLatRad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetCellLatRad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetCellLatRad

  subroutine kELMSetCellLonRad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetCellLonRad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetCellLonRad

  subroutine kELMComputeForcingDerived(elm, jday, declin, compute_rho, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: jday, declin
    integer(c_int), intent(in) :: compute_rho
    integer(c_int), intent(out) :: status
    call kELMComputeForcingDerived_C(elm%ptr, jday, declin, compute_rho, status)
  end subroutine kELMComputeForcingDerived

  ! fineTOP grid-scale topographic radiation (ELM: use_finetop_rad).
  subroutine kELMSetUseFinetopRad(elm, on, status)
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: on
    integer(c_int), intent(out) :: status
    integer(c_int) :: ion
    ion = 0
    if (on) ion = 1
    call kELMSetUseFinetopRad_C(elm%ptr, ion, status)
  end subroutine kELMSetUseFinetopRad

  ! Modified infiltration (ELM: use_modified_infil).
  subroutine kELMSetUseModifiedInfil(elm, on, status)
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: on
    integer(c_int), intent(out) :: status
    integer(c_int) :: ion
    ion = 0
    if (on) ion = 1
    call kELMSetUseModifiedInfil_C(elm%ptr, ion, status)
  end subroutine kELMSetUseModifiedInfil

  subroutine kELMSeedEflxLwradOutColdStart(elm, sb, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: sb
    integer(c_int), intent(out) :: status
    call kELMSeedEflxLwradOutColdStart_C(elm%ptr, sb, status)
  end subroutine kELMSeedEflxLwradOutColdStart

  subroutine kELMTopographicEffectsOnRadiation(elm, jday, declin, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: jday, declin
    integer(c_int), intent(out) :: status
    call kELMTopographicEffectsOnRadiation_C(elm%ptr, jday, declin, status)
  end subroutine kELMTopographicEffectsOnRadiation

  subroutine kELMAllocateCells(elm, numCells, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCells
    integer(c_int), intent(out) :: status
    call kELMAllocateCells_C(elm%ptr, numCells, status)
  end subroutine kELMAllocateCells

  subroutine kELMGatherNaturalForcing(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMGatherNaturalForcing_C(elm%ptr, status)
  end subroutine kELMGatherNaturalForcing

  subroutine kELMGatherNaturalStatics(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMGatherNaturalStatics_C(elm%ptr, status)
  end subroutine kELMGatherNaturalStatics

  subroutine kELMSetSoilColor(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSoilColor_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSoilColor

  subroutine kELMSetXl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetXl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetXl

  ! Soil albedos from the surface dataset (ELM: use_surfdata_soil_albedo).
  subroutine kELMSetSoilAlbedo(elm, albsat, albdry, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: albsat(*), albdry(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSoilAlbedo_C(elm%ptr, c_loc(albsat), c_loc(albdry), sz, status)
  end subroutine kELMSetSoilAlbedo

  subroutine kELMSetRhol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRhol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRhol

  subroutine kELMSetRhos(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRhos_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRhos

  subroutine kELMSetTaul(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTaul_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTaul

  subroutine kELMSetTaus(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTaus_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTaus

  subroutine kELMComputeGroundHeatFluxAndDerivNatural(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeGroundHeatFluxAndDerivNatural_C(elm%ptr, status)
  end subroutine kELMComputeGroundHeatFluxAndDerivNatural

  subroutine kELMSetGroundHeatFluxSb(elm, value, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: value
    integer(c_int), intent(out) :: status
    call kELMSetGroundHeatFluxSb_C(elm%ptr, value, status)
  end subroutine kELMSetGroundHeatFluxSb

  ! TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad).
  subroutine kELMSetUseTopSolarRad(elm, on, status)
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: on
    integer(c_int), intent(out) :: status
    integer(c_int) :: ion
    ion = 0
    if (on) ion = 1
    call kELMSetUseTopSolarRad_C(elm%ptr, ion, status)
  end subroutine kELMSetUseTopSolarRad

  subroutine kELMComputeSoilMoistStressNatural(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSoilMoistStressNatural_C(elm%ptr, status)
  end subroutine kELMComputeSoilMoistStressNatural

  subroutine kELMSetRootfr(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRootfr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRootfr

  subroutine kELMSetSmpsc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSmpsc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSmpsc

  subroutine kELMSetSmpso(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSmpso_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSmpso

  subroutine kELMSetRootStressTcStress(elm, value, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: value
    integer(c_int), intent(out) :: status
    call kELMSetRootStressTcStress_C(elm%ptr, value, status)
  end subroutine kELMSetRootStressTcStress

  subroutine kELMSetRootrPatch(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRootrPatch_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRootrPatch

  subroutine kELMGetQflxInflCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxInflCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxInflCol

  subroutine kELMGetQflxTopSoilCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxTopSoilCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxTopSoilCol

  subroutine kELMGetFsat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsat

  subroutine kELMGetFcov(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFcov_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFcov

  subroutine kELMGetZwt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetZwt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetZwt

  subroutine kELMGetWtfact(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetWtfact_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetWtfact

  subroutine kELMGetEffPorosity(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetEffPorosity_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetEffPorosity

  subroutine kELMGetFracice(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetFracice_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetFracice

  subroutine kELMGetQflxSurfCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxSurfCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxSurfCol

  subroutine kELMGetQflxDrainCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetQflxDrainCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetQflxDrainCol

  subroutine kELMGetRb1(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetRb1_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetRb1

  subroutine kELMGetUstar(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUstar_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUstar

  subroutine kELMGetObu(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetObu_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetObu

  subroutine kELMGetUmPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUmPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUmPatch

  subroutine kELMGetRssun(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetRssun_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetRssun

  subroutine kELMGetRssha(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetRssha_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetRssha

  ! ==================================================================
  !  CanopyFluxes — Physics
  ! ==================================================================

  subroutine kELMComputeCanopyFluxes(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeCanopyFluxes_C(elm%ptr, dtime, status)
  end subroutine kELMComputeCanopyFluxes

  ! ==================================================================
  !  UrbanFluxes — Setters
  ! ==================================================================

  subroutine kELMSetUrbanForcT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcT

  subroutine kELMSetUrbanForcTh(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcTh_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcTh

  subroutine kELMSetUrbanForcQ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcQ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcQ

  subroutine kELMSetUrbanForcPbot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcPbot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcPbot

  subroutine kELMSetUrbanForcRho(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcRho_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcRho

  subroutine kELMSetUrbanForcU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcU

  subroutine kELMSetUrbanForcV(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcV_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcV

  subroutine kELMSetUrbanForcHgtU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcHgtU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcHgtU

  subroutine kELMSetUrbanForcHgtT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanForcHgtT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanForcHgtT

  subroutine kELMSetUrbanZ0Town(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanZ0Town_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanZ0Town

  subroutine kELMSetUrbanZDTown(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanZDTown_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanZDTown

  subroutine kELMSetUrbanHtRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanHtRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanHtRoof

  subroutine kELMSetUrbanWtRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanWtRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanWtRoof

  subroutine kELMSetUrbanWindHgtCanyon(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanWindHgtCanyon_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanWindHgtCanyon

  subroutine kELMSetUrbanFwetRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanFwetRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanFwetRoof

  subroutine kELMSetUrbanFwetImproad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanFwetImproad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanFwetImproad

  subroutine kELMSetUrbanTaf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanTaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanTaf

  subroutine kELMSetUrbanQaf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetUrbanQaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetUrbanQaf

  ! ==================================================================
  !  UrbanFluxes — Getters
  ! ==================================================================

  subroutine kELMGetUrbanTaf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanTaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanTaf

  subroutine kELMGetUrbanQaf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanQaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanQaf

  subroutine kELMGetUrbanUstar(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanUstar_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanUstar

  subroutine kELMGetUrbanCgrndsRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanCgrndsRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanCgrndsRoof

  subroutine kELMGetUrbanCgrndlRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanCgrndlRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanCgrndlRoof

  subroutine kELMGetUrbanCgrndsSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanCgrndsSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanCgrndsSunWall

  subroutine kELMGetUrbanCgrndsShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanCgrndsShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanCgrndsShadeWall

  subroutine kELMGetUrbanCgrndsImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanCgrndsImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanCgrndsImpRoad

  subroutine kELMGetUrbanCgrndsPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanCgrndsPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanCgrndsPerRoad

  subroutine kELMGetUrbanEflxShGrndRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanEflxShGrndRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanEflxShGrndRoof

  subroutine kELMGetUrbanEflxShGrndSunWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanEflxShGrndSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanEflxShGrndSunWall

  subroutine kELMGetUrbanEflxShGrndShadeWall(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanEflxShGrndShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanEflxShGrndShadeWall

  subroutine kELMGetUrbanEflxShGrndImpRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanEflxShGrndImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanEflxShGrndImpRoad

  subroutine kELMGetUrbanEflxShGrndPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanEflxShGrndPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanEflxShGrndPerRoad

  subroutine kELMGetUrbanQflxEvapSoilRoof(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanQflxEvapSoilRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanQflxEvapSoilRoof

  subroutine kELMGetUrbanQflxEvapSoilPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanQflxEvapSoilPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanQflxEvapSoilPerRoad

  subroutine kELMGetUrbanQflxTranEvapPerRoad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetUrbanQflxTranEvapPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetUrbanQflxTranEvapPerRoad

  ! ==================================================================
  !  UrbanFluxes — Physics
  ! ==================================================================

  subroutine kELMComputeUrbanFluxes(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeUrbanFluxes_C(elm%ptr, status)
  end subroutine kELMComputeUrbanFluxes

  ! ==================================================================
  !  SurfaceRadiation — Additional Getters
  ! ==================================================================

  subroutine kELMGetFsaR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsaR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsaR

  subroutine kELMGetFsun(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsun_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsun

  subroutine kELMGetSabgSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSabgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSabgSoil

  subroutine kELMGetSabgSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSabgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSabgSnow

  subroutine kELMGetSabgPen(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSabgPen_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSabgPen

  subroutine kELMGetSabgLyr(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetSabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetSabgLyr

  subroutine kELMGetFsrVisD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsrVisD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsrVisD

  subroutine kELMGetFsrVisI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsrVisI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsrVisI

  subroutine kELMGetFsrNirD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsrNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsrNirD

  subroutine kELMGetFsrNirI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsrNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsrNirI

  subroutine kELMGetFsdsVisD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsdsVisD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsdsVisD

  subroutine kELMGetFsdsVisI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsdsVisI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsdsVisI

  subroutine kELMGetFsdsNirD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsdsNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsdsNirD

  subroutine kELMGetFsdsNirI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetFsdsNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetFsdsNirI

  subroutine kELMGetSubSurfAbsSW(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSubSurfAbsSW_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSubSurfAbsSW

  ! --- Shared-kernel wrappers ---

  subroutine kELMInitST(elm, numCols, dtime, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMInitST_C(elm%ptr, numCols, dtime, status)
  end subroutine kELMInitST

  subroutine kELMSetST_Snl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_Snl

  subroutine kELMSetST_T_h2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_T_h2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_T_h2osfc

  subroutine kELMSetST_H2osno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_H2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_H2osno

  subroutine kELMSetST_FracSnoEff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_FracSnoEff

  subroutine kELMSetST_FracH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_FracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_FracH2osfc

  subroutine kELMSetST_H2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_H2osfc

  subroutine kELMSetST_DzH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_DzH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_DzH2osfc

  subroutine kELMSetST_Nlevbed(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_Nlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_Nlevbed

  subroutine kELMSetST_HsSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_HsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_HsSoil

  subroutine kELMSetST_HsTopSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_HsTopSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_HsTopSnow

  subroutine kELMSetST_HsH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_HsH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_HsH2osfc

  subroutine kELMSetST_DhsdT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_DhsdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_DhsdT

  subroutine kELMSetST_EflxBot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_EflxBot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_EflxBot

  subroutine kELMSetST_ColItype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_ColItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_ColItype

  subroutine kELMSetST_ColIsSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_ColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_ColIsSoil

  subroutine kELMSetST_ColIsCrop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_ColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_ColIsCrop

  subroutine kELMSetST_LunItype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetST_LunItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetST_LunItype

  subroutine kELMSetST_Dz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Dz

  subroutine kELMSetST_Z(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Z_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Z

  subroutine kELMSetST_Zi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Zi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Zi

  subroutine kELMSetST_TSoisno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_TSoisno

  subroutine kELMSetST_H2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_H2osoiLiq

  subroutine kELMSetST_H2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_H2osoiIce

  subroutine kELMSetST_Watsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Watsat

  subroutine kELMSetST_Tkmg(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Tkmg_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Tkmg

  subroutine kELMSetST_Tkdry(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Tkdry_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Tkdry

  subroutine kELMSetST_Tksatu(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Tksatu_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Tksatu

  subroutine kELMSetST_Csol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Csol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Csol

  subroutine kELMSetST_Sucsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Sucsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Sucsat

  subroutine kELMSetST_Bsw(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_Bsw_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_Bsw

  subroutine kELMSetST_SabgLyr(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetST_SabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetST_SabgLyr

  subroutine kELMGetST_TSoisnoOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetST_TSoisnoOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetST_TSoisnoOut

  subroutine kELMGetST_TH2osfcOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetST_TH2osfcOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetST_TH2osfcOut

  subroutine kELMGetST_H2osoiLiqOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetST_H2osoiLiqOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetST_H2osoiLiqOut

  subroutine kELMGetST_H2osoiIceOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetST_H2osoiIceOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetST_H2osoiIceOut

  subroutine kELMGetST_Xmf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetST_Xmf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetST_Xmf

  subroutine kELMGetST_TGrndOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetST_TGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetST_TGrndOut

  subroutine kELMGetST_EflxBuildingHeat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetST_EflxBuildingHeat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetST_EflxBuildingHeat

  subroutine kELMGetST_FactOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetST_FactOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetST_FactOut

  subroutine kELMGetST_FnOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetST_FnOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetST_FnOut

  subroutine kELMComputeSoilTemperature(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSoilTemperature_C(elm%ptr, status)
  end subroutine kELMComputeSoilTemperature

  subroutine kELMInitSF( &
      elm, numCols, numPatches, numLandunits, numFilterC, numFilterP, dtime, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numLandunits
    integer(c_int), intent(in) :: numFilterC
    integer(c_int), intent(in) :: numFilterP
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMInitSF_C( &
        elm%ptr, numCols, numPatches, numLandunits, numFilterC, numFilterP, dtime, status)
  end subroutine kELMInitSF

  subroutine kELMSetSF_Snl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Snl

  subroutine kELMSetSF_ColItype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_ColItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_ColItype

  subroutine kELMSetSF_FracSnoEff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_FracSnoEff

  subroutine kELMSetSF_FracSno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_FracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_FracSno

  subroutine kELMSetSF_FracH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_FracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_FracH2osfc

  subroutine kELMSetSF_H2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_H2osfc

  subroutine kELMSetSF_TGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_TGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_TGrnd

  subroutine kELMSetSF_TH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_TH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_TH2osfc

  subroutine kELMSetSF_TH2osfcBef(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_TH2osfcBef_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_TH2osfcBef

  subroutine kELMSetSF_Emg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Emg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Emg

  subroutine kELMSetSF_Htvp(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Htvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Htvp

  subroutine kELMSetSF_Xmf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Xmf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Xmf

  subroutine kELMSetSF_XmfH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_XmfH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_XmfH2osfc

  subroutine kELMSetSF_CH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_CH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_CH2osfc

  subroutine kELMSetSF_EflxBuildingHeat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxBuildingHeat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxBuildingHeat

  subroutine kELMSetSF_EflxH2osfcToSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxH2osfcToSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxH2osfcToSnow

  subroutine kELMSetSF_ForcLwrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_ForcLwrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_ForcLwrad

  subroutine kELMSetSF_DoCapsnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_DoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_DoCapsnow

  subroutine kELMSetSF_ColNpfts(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_ColNpfts_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_ColNpfts

  subroutine kELMSetSF_ColPfti(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_ColPfti_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_ColPfti

  subroutine kELMSetSF_H2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSF_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSF_H2osoiIce

  subroutine kELMSetSF_H2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSF_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSF_H2osoiLiq

  subroutine kELMSetSF_Tssbef(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSF_Tssbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSF_Tssbef

  subroutine kELMSetSF_TSoisno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSF_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSF_TSoisno

  subroutine kELMSetSF_Fact(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSF_Fact_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSF_Fact

  subroutine kELMSetSF_PatchColumn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_PatchColumn

  subroutine kELMSetSF_PatchLandunit(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_PatchLandunit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_PatchLandunit

  subroutine kELMSetSF_FracVegNosno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_FracVegNosno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_FracVegNosno

  subroutine kELMSetSF_PatchActive(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_PatchActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_PatchActive

  subroutine kELMSetSF_IsOnSoilCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_IsOnSoilCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_IsOnSoilCol

  subroutine kELMSetSF_IsOnCropCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_IsOnCropCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_IsOnCropCol

  subroutine kELMSetSF_Wtcol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Wtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Wtcol

  subroutine kELMSetSF_SabgSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_SabgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_SabgSoil

  subroutine kELMSetSF_SabgSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_SabgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_SabgSnow

  subroutine kELMSetSF_Sabg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Sabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Sabg

  subroutine kELMSetSF_Dlrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Dlrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Dlrad

  subroutine kELMSetSF_Ulrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Ulrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Ulrad

  subroutine kELMSetSF_Cgrnds(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Cgrnds_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Cgrnds

  subroutine kELMSetSF_Cgrndl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Cgrndl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Cgrndl

  subroutine kELMSetSF_EflxShVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxShVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxShVeg

  subroutine kELMSetSF_QflxEvapVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxEvapVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxEvapVeg

  subroutine kELMSetSF_QflxTranVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxTranVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxTranVeg

  subroutine kELMSetSF_EflxWasteheat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxWasteheat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxWasteheat

  subroutine kELMSetSF_EflxHeatFromAc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxHeatFromAc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxHeatFromAc

  subroutine kELMSetSF_EflxTraffic(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxTraffic_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxTraffic

  subroutine kELMSetSF_Urbpoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_Urbpoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_Urbpoi

  subroutine kELMSetSF_FilterNolakec(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_FilterNolakec_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_FilterNolakec

  subroutine kELMSetSF_FilterNolakep(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_FilterNolakep_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_FilterNolakep

  subroutine kELMSetSF_EflxShGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxShGrnd

  subroutine kELMSetSF_QflxEvapSoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxEvapSoi

  subroutine kELMSetSF_QflxEvSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxEvSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxEvSnow

  subroutine kELMSetSF_QflxEvSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxEvSoil

  subroutine kELMSetSF_QflxEvH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxEvH2osfc

  subroutine kELMSetSF_EflxLwradOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxLwradOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxLwradOut

  subroutine kELMSetSF_EflxLwradNet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxLwradNet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxLwradNet

  subroutine kELMSetSF_EflxLwradNetU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_EflxLwradNetU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_EflxLwradNetU

  subroutine kELMSetSF_QflxSnwcpLiq(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxSnwcpLiq_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxSnwcpLiq

  subroutine kELMSetSF_QflxSnwcpIce(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSF_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSF_QflxSnwcpIce

  subroutine kELMGetSF_EflxShTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxShTot

  subroutine kELMGetSF_EflxShTotR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxShTotR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxShTotR

  subroutine kELMGetSF_EflxShTotU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxShTotU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxShTotU

  subroutine kELMGetSF_EflxLhTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLhTot

  subroutine kELMGetSF_EflxLhTotR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLhTotR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLhTotR

  subroutine kELMGetSF_EflxLhTotU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLhTotU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLhTotU

  subroutine kELMGetSF_EflxLhVege(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLhVege_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLhVege

  subroutine kELMGetSF_EflxLhVegt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLhVegt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLhVegt

  subroutine kELMGetSF_EflxLhGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLhGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLhGrnd

  subroutine kELMGetSF_EflxSoilGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxSoilGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxSoilGrnd

  subroutine kELMGetSF_EflxSoilGrndR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxSoilGrndR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxSoilGrndR

  subroutine kELMGetSF_EflxSoilGrndU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxSoilGrndU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxSoilGrndU

  subroutine kELMGetSF_EflxLwradNetR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLwradNetR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLwradNetR

  subroutine kELMGetSF_EflxLwradOutR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLwradOutR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLwradOutR

  subroutine kELMGetSF_EflxLwradOutU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLwradOutU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLwradOutU

  subroutine kELMGetSF_QflxEvapTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvapTot

  subroutine kELMGetSF_QflxEvapCan(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvapCan_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvapCan

  subroutine kELMGetSF_QflxEvapGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvapGrnd

  subroutine kELMGetSF_QflxSubSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxSubSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxSubSnow

  subroutine kELMGetSF_QflxDewSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxDewSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxDewSnow

  subroutine kELMGetSF_QflxDewGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxDewGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxDewGrnd

  subroutine kELMGetSF_ErrseiPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_ErrseiPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_ErrseiPatch

  subroutine kELMGetSF_ErrseiCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_ErrseiCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_ErrseiCol

  subroutine kELMGetSF_EflxShGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxShGrnd

  subroutine kELMGetSF_QflxEvapSoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvapSoi

  subroutine kELMGetSF_QflxEvSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvSnow

  subroutine kELMGetSF_QflxEvSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvSoil

  subroutine kELMGetSF_QflxEvH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxEvH2osfc

  subroutine kELMGetSF_EflxLwradOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLwradOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLwradOut

  subroutine kELMGetSF_EflxLwradNet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLwradNet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLwradNet

  subroutine kELMGetSF_EflxLwradNetU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_EflxLwradNetU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_EflxLwradNetU

  subroutine kELMGetSF_QflxSnwcpLiq(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxSnwcpLiq_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxSnwcpLiq

  subroutine kELMGetSF_QflxSnwcpIce(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSF_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSF_QflxSnwcpIce

  subroutine kELMComputeSoilFluxes(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSoilFluxes_C(elm%ptr, status)
  end subroutine kELMComputeSoilFluxes

  subroutine kELMInitSRI(elm, numCols, numGridcells, numFilterHydro, numFilterUrban, dtime, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numGridcells
    integer(c_int), intent(in) :: numFilterHydro
    integer(c_int), intent(in) :: numFilterUrban
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMInitSRI_C( &
        elm%ptr, numCols, numGridcells, numFilterHydro, numFilterUrban, dtime, status)
  end subroutine kELMInitSRI

  subroutine kELMSetSRI_Ctype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Ctype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_Ctype

  subroutine kELMSetSRI_ColGridcell(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_ColGridcell

  subroutine kELMSetSRI_Snl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_Snl

  subroutine kELMSetSRI_Nlevbed(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Nlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_Nlevbed

  subroutine kELMSetSRI_ColIsSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_ColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_ColIsSoil

  subroutine kELMSetSRI_ColIsCrop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_ColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_ColIsCrop

  subroutine kELMSetSRI_Dz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSRI_Dz

  subroutine kELMSetSRI_Watsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSRI_Watsat

  subroutine kELMSetSRI_Hksat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Hksat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSRI_Hksat

  subroutine kELMSetSRI_H2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSRI_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSRI_H2osoiLiq

  subroutine kELMSetSRI_H2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSRI_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSRI_H2osoiIce

  subroutine kELMSetSRI_Wtfact(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Wtfact_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_Wtfact

  subroutine kELMSetSRI_Zwt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Zwt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_Zwt

  subroutine kELMSetSRI_ZwtPerched(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_ZwtPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_ZwtPerched

  subroutine kELMSetSRI_FrostTable(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_FrostTable_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_FrostTable

  subroutine kELMSetSRI_H2osfcThresh(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_H2osfcThresh_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_H2osfcThresh

  subroutine kELMSetSRI_TopoSlope(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_TopoSlope_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_TopoSlope

  subroutine kELMSetSRI_H2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_H2osfc

  subroutine kELMSetSRI_FracH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_FracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_FracH2osfc

  subroutine kELMSetSRI_FracH2osfcAct(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_FracH2osfcAct_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_FracH2osfcAct

  subroutine kELMSetSRI_FracSnoEff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_FracSnoEff

  subroutine kELMSetSRI_QflxTopSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_QflxTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_QflxTopSoil

  subroutine kELMSetSRI_QflxEvapGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_QflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_QflxEvapGrnd

  subroutine kELMSetSRI_QflxFloodc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_QflxFloodc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_QflxFloodc

  subroutine kELMSetSRI_QflxSnowH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_QflxSnowH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_QflxSnowH2osfc

  subroutine kELMSetSRI_QflxEvSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_QflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_QflxEvSoil

  subroutine kELMSetSRI_QflxEvH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_QflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_QflxEvH2osfc

  subroutine kELMSetSRI_Fover(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_Fover_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_Fover

  subroutine kELMSetSRI_FilterHydrologyc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_FilterHydrologyc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_FilterHydrologyc

  subroutine kELMSetSRI_FilterUrbanc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSRI_FilterUrbanc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSRI_FilterUrbanc

  subroutine kELMGetSRI_QflxSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_QflxSurf

  subroutine kELMGetSRI_Fsat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_Fsat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_Fsat

  subroutine kELMGetSRI_Fcov(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_Fcov_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_Fcov

  subroutine kELMGetSRI_Fracice(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetSRI_Fracice_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetSRI_Fracice

  subroutine kELMGetSRI_Icefrac(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetSRI_Icefrac_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetSRI_Icefrac

  subroutine kELMGetSRI_EffPorosity(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetSRI_EffPorosity_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetSRI_EffPorosity

  subroutine kELMGetSRI_QflxInfl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_QflxInfl

  subroutine kELMGetSRI_QflxH2osfcSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_QflxH2osfcSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_QflxH2osfcSurf

  subroutine kELMGetSRI_QflxGrossInflSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_QflxGrossInflSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_QflxGrossInflSoil

  subroutine kELMGetSRI_QflxGrossEvapSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetSRI_QflxGrossEvapSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetSRI_QflxGrossEvapSoil

  subroutine kELMComputeSurfaceRunoffInfiltrationMixed(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceRunoffInfiltrationMixed_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceRunoffInfiltrationMixed

  subroutine kELMInitRWU(elm, numCols, numPatches, numFilterC, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numFilterC
    integer(c_int), intent(out) :: status
    call kELMInitRWU_C(elm%ptr, numCols, numPatches, numFilterC, status)
  end subroutine kELMInitRWU

  subroutine kELMSetRWU_Nlevbed(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_Nlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_Nlevbed

  subroutine kELMSetRWU_Npfts(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_Npfts_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_Npfts

  subroutine kELMSetRWU_Pfti(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_Pfti_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_Pfti

  subroutine kELMSetRWU_RootrPatch(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetRWU_RootrPatch_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetRWU_RootrPatch

  subroutine kELMSetRWU_QflxTranVegPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_QflxTranVegPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_QflxTranVegPatch

  subroutine kELMSetRWU_PatchWtcol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_PatchWtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_PatchWtcol

  subroutine kELMSetRWU_PatchActive(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_PatchActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_PatchActive

  subroutine kELMSetRWU_QflxTranVegCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_QflxTranVegCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_QflxTranVegCol

  subroutine kELMSetRWU_FilterHydrologyc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetRWU_FilterHydrologyc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetRWU_FilterHydrologyc

  subroutine kELMGetRWU_RootrCol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetRWU_RootrCol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetRWU_RootrCol

  subroutine kELMGetRWU_QflxRootsoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetRWU_QflxRootsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetRWU_QflxRootsoi

  subroutine kELMComputeRootWaterUpdate(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeRootWaterUpdate_C(elm%ptr, status)
  end subroutine kELMComputeRootWaterUpdate

  subroutine kELMInitHD(elm, numCols, numTopounits, numGridcells, numFilterC, dtime, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numTopounits
    integer(c_int), intent(in) :: numGridcells
    integer(c_int), intent(in) :: numFilterC
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMInitHD_C(elm%ptr, numCols, numTopounits, numGridcells, numFilterC, dtime, status)
  end subroutine kELMInitHD

  subroutine kELMSetHD_Ctype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_Ctype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_Ctype

  subroutine kELMSetHD_LunItype(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_LunItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_LunItype

  subroutine kELMSetHD_LunUrbpoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_LunUrbpoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_LunUrbpoi

  subroutine kELMSetHD_ColIsSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ColIsSoil

  subroutine kELMSetHD_ColIsCrop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ColIsCrop

  subroutine kELMSetHD_ColActive(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ColActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ColActive

  subroutine kELMSetHD_ColTopounit(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ColTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ColTopounit

  subroutine kELMSetHD_ColGridcell(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ColGridcell

  subroutine kELMSetHD_H2ocan(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_H2ocan

  subroutine kELMSetHD_H2osno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_H2osno

  subroutine kELMSetHD_H2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_H2osfc

  subroutine kELMSetHD_Wa(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_Wa_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_Wa

  subroutine kELMSetHD_Begwb(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_Begwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_Begwb

  subroutine kELMSetHD_TotalPlantStoredH2o(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_TotalPlantStoredH2o_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_TotalPlantStoredH2o

  subroutine kELMSetHD_H2osoiLiqDepthIntg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2osoiLiqDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_H2osoiLiqDepthIntg

  subroutine kELMSetHD_H2osoiIceDepthIntg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2osoiIceDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_H2osoiIceDepthIntg

  subroutine kELMSetHD_Dz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetHD_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetHD_Dz

  subroutine kELMSetHD_H2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetHD_H2osoiLiq

  subroutine kELMSetHD_H2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetHD_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetHD_H2osoiIce

  subroutine kELMSetHD_QflxDrain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxDrain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxDrain

  subroutine kELMSetHD_QflxDrainPerched(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxDrainPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxDrainPerched

  subroutine kELMSetHD_QflxSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxSurf

  subroutine kELMSetHD_QflxH2osfcSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxH2osfcSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxH2osfcSurf

  subroutine kELMSetHD_QflxInfl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxInfl

  subroutine kELMSetHD_QflxRsubSat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxRsubSat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxRsubSat

  subroutine kELMSetHD_QflxLnd2ocn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxLnd2ocn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxLnd2ocn

  subroutine kELMSetHD_QflxQrgwl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxQrgwl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxQrgwl

  subroutine kELMSetHD_QflxEvapTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxEvapTot

  subroutine kELMSetHD_QflxSnwcpIce(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxSnwcpIce

  subroutine kELMSetHD_QflxIrrig(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxIrrig_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxIrrig

  subroutine kELMSetHD_FSurfCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_FSurfCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_FSurfCol

  subroutine kELMSetHD_ForcRain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ForcRain

  subroutine kELMSetHD_ForcSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_ForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_ForcSnow

  subroutine kELMSetHD_QflxFloodg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_QflxFloodg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_QflxFloodg

  subroutine kELMSetHD_FilterNolakec(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHD_FilterNolakec_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHD_FilterNolakec

  subroutine kELMGetHD_H2osoiVol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetHD_H2osoiVol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetHD_H2osoiVol

  subroutine kELMGetHD_Endwb(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_Endwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_Endwb

  subroutine kELMGetHD_H2osoiLiqDepthIntg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_H2osoiLiqDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_H2osoiLiqDepthIntg

  subroutine kELMGetHD_H2osoiIceDepthIntg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_H2osoiIceDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_H2osoiIceDepthIntg

  subroutine kELMGetHD_QflxDrain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxDrain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxDrain

  subroutine kELMGetHD_QflxDrainPerched(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxDrainPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxDrainPerched

  subroutine kELMGetHD_QflxSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxSurf

  subroutine kELMGetHD_QflxH2osfcSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxH2osfcSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxH2osfcSurf

  subroutine kELMGetHD_QflxInfl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxInfl

  subroutine kELMGetHD_QflxRsubSat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxRsubSat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxRsubSat

  subroutine kELMGetHD_QflxLnd2ocn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxLnd2ocn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxLnd2ocn

  subroutine kELMGetHD_QflxQrgwl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxQrgwl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxQrgwl

  subroutine kELMGetHD_QflxRunoff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxRunoff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxRunoff

  subroutine kELMGetHD_QflxRunoffU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxRunoffU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxRunoffU

  subroutine kELMGetHD_QflxRunoffR(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxRunoffR_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxRunoffR

  subroutine kELMGetHD_QflxSnwcpIce(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxSnwcpIce

  subroutine kELMGetHD_QflxGlciceFrz(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxGlciceFrz_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxGlciceFrz

  subroutine kELMGetHD_QflxIrrDemand(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetHD_QflxIrrDemand_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetHD_QflxIrrDemand

  subroutine kELMComputeHydrologyDrainage(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeHydrologyDrainage_C(elm%ptr, status)
  end subroutine kELMComputeHydrologyDrainage

  subroutine kELMInitLF(elm, numCols, numPatches, numTopounits, numGridcells, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numTopounits
    integer(c_int), intent(in) :: numGridcells
    integer(c_int), intent(out) :: status
    call kELMInitLF_C(elm%ptr, numCols, numPatches, numTopounits, numGridcells, status)
  end subroutine kELMInitLF

  subroutine kELMSetLF_PatchColumn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_PatchColumn

  subroutine kELMSetLF_PatchTopounit(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_PatchTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_PatchTopounit

  subroutine kELMSetLF_ColGridcell(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ColGridcell

  subroutine kELMSetLF_Snl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Snl

  subroutine kELMSetLF_TGrndIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_TGrndIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_TGrndIn

  subroutine kELMSetLF_Lakedepth(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Lakedepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Lakedepth

  subroutine kELMSetLF_Lakefetch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Lakefetch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Lakefetch

  subroutine kELMSetLF_Savedtke1(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Savedtke1_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Savedtke1

  subroutine kELMSetLF_UstLakeIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_UstLakeIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_UstLakeIn

  subroutine kELMSetLF_Z0mgColIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Z0mgColIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Z0mgColIn

  subroutine kELMSetLF_Dz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_Dz

  subroutine kELMSetLF_DzLake(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_DzLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_DzLake

  subroutine kELMSetLF_TLake(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_TLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_TLake

  subroutine kELMSetLF_TSoisno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_TSoisno

  subroutine kELMSetLF_H2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_H2osoiLiq

  subroutine kELMSetLF_H2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_H2osoiIce

  subroutine kELMSetLF_Sabg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Sabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Sabg

  subroutine kELMSetLF_ForcHgtUPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcHgtUPatch

  subroutine kELMSetLF_ForcHgtTPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcHgtTPatch

  subroutine kELMSetLF_ForcHgtQPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcHgtQPatch

  subroutine kELMSetLF_FsdsNirD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_FsdsNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_FsdsNirD

  subroutine kELMSetLF_FsdsNirI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_FsdsNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_FsdsNirI

  subroutine kELMSetLF_FsrNirD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_FsrNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_FsrNirD

  subroutine kELMSetLF_FsrNirI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_FsrNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_FsrNirI

  subroutine kELMSetLF_SabgLyr(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLF_SabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLF_SabgLyr

  subroutine kELMSetLF_ForcT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcT

  subroutine kELMSetLF_ForcTh(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcTh_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcTh

  subroutine kELMSetLF_ForcQ(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcQ_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcQ

  subroutine kELMSetLF_ForcPbot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcPbot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcPbot

  subroutine kELMSetLF_ForcRho(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcRho_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcRho

  subroutine kELMSetLF_ForcU(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcU_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcU

  subroutine kELMSetLF_ForcV(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcV_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcV

  subroutine kELMSetLF_ForcLwrad(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcLwrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcLwrad

  subroutine kELMSetLF_ForcRain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcRain

  subroutine kELMSetLF_ForcSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_ForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_ForcSnow

  subroutine kELMSetLF_Lat(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLF_Lat_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLF_Lat

  subroutine kELMGetLF_TGrndOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_TGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_TGrndOut

  subroutine kELMGetLF_Z0mgColOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Z0mgColOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Z0mgColOut

  subroutine kELMGetLF_Z0hgCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Z0hgCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Z0hgCol

  subroutine kELMGetLF_Z0qgCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Z0qgCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Z0qgCol

  subroutine kELMGetLF_UstLakeOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_UstLakeOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_UstLakeOut

  subroutine kELMGetLF_Betaprime(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Betaprime_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Betaprime

  subroutine kELMGetLF_Ks(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Ks_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Ks

  subroutine kELMGetLF_Ws(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Ws_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Ws

  subroutine kELMGetLF_LakeRaw(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_LakeRaw_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_LakeRaw

  subroutine kELMGetLF_EflxShGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxShGrnd

  subroutine kELMGetLF_EflxShTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxShTot

  subroutine kELMGetLF_EflxLhGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxLhGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxLhGrnd

  subroutine kELMGetLF_EflxLhTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxLhTot

  subroutine kELMGetLF_EflxLwradOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxLwradOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxLwradOut

  subroutine kELMGetLF_EflxLwradNet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxLwradNet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxLwradNet

  subroutine kELMGetLF_EflxGnet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxGnet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxGnet

  subroutine kELMGetLF_EflxSoilGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_EflxSoilGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_EflxSoilGrnd

  subroutine kELMGetLF_Taux(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Taux_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Taux

  subroutine kELMGetLF_Tauy(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Tauy_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Tauy

  subroutine kELMGetLF_QflxEvapSoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_QflxEvapSoi

  subroutine kELMGetLF_QflxEvapTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_QflxEvapTot

  subroutine kELMGetLF_QflxPrecGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_QflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_QflxPrecGrnd

  subroutine kELMGetLF_Ram1(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Ram1_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Ram1

  subroutine kELMGetLF_Ram1Lake(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_Ram1Lake_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_Ram1Lake

  subroutine kELMGetLF_TRef2m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_TRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_TRef2m

  subroutine kELMGetLF_QRef2m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_QRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_QRef2m

  subroutine kELMGetLF_RhRef2m(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_RhRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_RhRef2m

  subroutine kELMGetLF_TVeg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_TVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_TVeg

  subroutine kELMGetLF_SabgChk(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLF_SabgChk_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLF_SabgChk

  subroutine kELMComputeLakeFluxes(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeLakeFluxes_C(elm%ptr, status)
  end subroutine kELMComputeLakeFluxes

  subroutine kELMInitLT(elm, numCols, numPatches, dtime, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMInitLT_C(elm%ptr, numCols, numPatches, dtime, status)
  end subroutine kELMInitLT

  subroutine kELMSetLT_PatchColumn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_PatchColumn

  subroutine kELMSetLT_Snl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_Snl

  subroutine kELMSetLT_Lakedepth(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_Lakedepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_Lakedepth

  subroutine kELMSetLT_Etal(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_Etal_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_Etal

  subroutine kELMSetLT_Ks(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_Ks_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_Ks

  subroutine kELMSetLT_Ws(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_Ws_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_Ws

  subroutine kELMSetLT_LakeRaw(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_LakeRaw_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_LakeRaw

  subroutine kELMSetLT_TGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_TGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_TGrnd

  subroutine kELMSetLT_H2osnoIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_H2osnoIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_H2osnoIn

  subroutine kELMSetLT_SnowDepthIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_SnowDepthIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_SnowDepthIn

  subroutine kELMSetLT_DzLake(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_DzLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_DzLake

  subroutine kELMSetLT_ZLake(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_ZLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_ZLake

  subroutine kELMSetLT_Dz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Dz

  subroutine kELMSetLT_Z(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Z_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Z

  subroutine kELMSetLT_Zi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Zi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Zi

  subroutine kELMSetLT_TLakeIn(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_TLakeIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_TLakeIn

  subroutine kELMSetLT_TSoisnoIn(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_TSoisnoIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_TSoisnoIn

  subroutine kELMSetLT_LakeIcefracIn(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_LakeIcefracIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_LakeIcefracIn

  subroutine kELMSetLT_H2osoiLiqIn(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_H2osoiLiqIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_H2osoiLiqIn

  subroutine kELMSetLT_H2osoiIceIn(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_H2osoiIceIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_H2osoiIceIn

  subroutine kELMSetLT_Watsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Watsat

  subroutine kELMSetLT_Tksatu(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Tksatu_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Tksatu

  subroutine kELMSetLT_Tkmg(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Tkmg_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Tkmg

  subroutine kELMSetLT_Tkdry(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Tkdry_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Tkdry

  subroutine kELMSetLT_Csol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_Csol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_Csol

  subroutine kELMSetLT_Sabg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_Sabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_Sabg

  subroutine kELMSetLT_FsdsNirD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_FsdsNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_FsdsNirD

  subroutine kELMSetLT_FsdsNirI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_FsdsNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_FsdsNirI

  subroutine kELMSetLT_FsrNirD(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_FsrNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_FsrNirD

  subroutine kELMSetLT_FsrNirI(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_FsrNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_FsrNirI

  subroutine kELMSetLT_EflxGnetIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_EflxGnetIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_EflxGnetIn

  subroutine kELMSetLT_EflxShTotIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_EflxShTotIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_EflxShTotIn

  subroutine kELMSetLT_EflxShGrndIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_EflxShGrndIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_EflxShGrndIn

  subroutine kELMSetLT_EflxSoilGrndIn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLT_EflxSoilGrndIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLT_EflxSoilGrndIn

  subroutine kELMSetLT_SabgLyr(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLT_SabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLT_SabgLyr

  subroutine kELMGetLT_LakeIcethick(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_LakeIcethick_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_LakeIcethick

  subroutine kELMGetLT_Savedtke1(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_Savedtke1_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_Savedtke1

  subroutine kELMGetLT_Betaprime(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_Betaprime_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_Betaprime

  subroutine kELMGetLT_Lakeresist(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_Lakeresist_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_Lakeresist

  subroutine kELMGetLT_HcSoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_HcSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_HcSoi

  subroutine kELMGetLT_HcSoisno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_HcSoisno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_HcSoisno

  subroutine kELMGetLT_Errsoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_Errsoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_Errsoi

  subroutine kELMGetLT_H2osnoOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_H2osnoOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_H2osnoOut

  subroutine kELMGetLT_SnowDepthOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_SnowDepthOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_SnowDepthOut

  subroutine kELMGetLT_QflxSnofrzCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_QflxSnofrzCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_QflxSnofrzCol

  subroutine kELMGetLT_QflxSnomelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_QflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_QflxSnomelt

  subroutine kELMGetLT_QflxSnowMelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_QflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_QflxSnowMelt

  subroutine kELMGetLT_EflxSnomelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_EflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_EflxSnomelt

  subroutine kELMGetLT_TLakeOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLT_TLakeOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLT_TLakeOut

  subroutine kELMGetLT_TSoisnoOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLT_TSoisnoOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLT_TSoisnoOut

  subroutine kELMGetLT_LakeIcefracOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLT_LakeIcefracOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLT_LakeIcefracOut

  subroutine kELMGetLT_H2osoiLiqOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLT_H2osoiLiqOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLT_H2osoiLiqOut

  subroutine kELMGetLT_H2osoiIceOut(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLT_H2osoiIceOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLT_H2osoiIceOut

  subroutine kELMGetLT_FracIceold(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLT_FracIceold_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLT_FracIceold

  subroutine kELMGetLT_EflxShTotOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_EflxShTotOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_EflxShTotOut

  subroutine kELMGetLT_EflxShGrndOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_EflxShGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_EflxShGrndOut

  subroutine kELMGetLT_EflxSoilGrndOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_EflxSoilGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_EflxSoilGrndOut

  subroutine kELMGetLT_EflxGnetOut(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLT_EflxGnetOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLT_EflxGnetOut

  subroutine kELMComputeLakeTemperature(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeLakeTemperature_C(elm%ptr, status)
  end subroutine kELMComputeLakeTemperature

  subroutine kELMInitLH(elm, numCols, numPatches, numTopounits, numGridcells, dtime, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numTopounits
    integer(c_int), intent(in) :: numGridcells
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMInitLH_C(elm%ptr, numCols, numPatches, numTopounits, numGridcells, dtime, status)
  end subroutine kELMInitLH

  subroutine kELMAllocateLakeState(elm, numCols, numPatches, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(out) :: status
    call kELMAllocateLakeState_C(elm%ptr, numCols, numPatches, status)
  end subroutine kELMAllocateLakeState

  subroutine kELMSetLH_PatchColumn(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_PatchColumn

  subroutine kELMSetLH_PatchTopounit(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_PatchTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_PatchTopounit

  subroutine kELMSetLH_ColTopounit(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_ColTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_ColTopounit

  subroutine kELMSetLH_ColGridcell(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_ColGridcell

  subroutine kELMSetLH_ForcRain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_ForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_ForcRain

  subroutine kELMSetLH_ForcSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_ForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_ForcSnow

  subroutine kELMSetLH_ForcT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_ForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_ForcT

  subroutine kELMSetLH_QflxFloodg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_QflxFloodg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_QflxFloodg

  subroutine kELMSetLH_Snl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_Snl

  subroutine kELMSetLH_DoCapsnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_DoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_DoCapsnow

  subroutine kELMSetLH_H2osno(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_H2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_H2osno

  subroutine kELMSetLH_SnowDepth(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_SnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_SnowDepth

  subroutine kELMSetLH_TGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_TGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_TGrnd

  subroutine kELMSetLH_Begwb(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_Begwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_Begwb

  subroutine kELMSetLH_H2osoiLiqDepthIntg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_H2osoiLiqDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_H2osoiLiqDepthIntg

  subroutine kELMSetLH_H2osoiIceDepthIntg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_H2osoiIceDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_H2osoiIceDepthIntg

  subroutine kELMSetLH_QflxSnomelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_QflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_QflxSnomelt

  subroutine kELMSetLH_QflxSnowMelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_QflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_QflxSnowMelt

  subroutine kELMSetLH_EflxSnomelt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_EflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_EflxSnomelt

  subroutine kELMSetLH_Dz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_Dz

  subroutine kELMSetLH_Z(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_Z_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_Z

  subroutine kELMSetLH_Zi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_Zi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_Zi

  subroutine kELMSetLH_H2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_H2osoiLiq

  subroutine kELMSetLH_H2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_H2osoiIce

  subroutine kELMSetLH_TSoisno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_TSoisno

  subroutine kELMSetLH_FracIceold(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_FracIceold_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_FracIceold

  subroutine kELMSetLH_SnwRds(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_SnwRds_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_SnwRds

  subroutine kELMSetLH_Watsat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_Watsat

  subroutine kELMSetLH_DzLake(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_DzLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_DzLake

  subroutine kELMSetLH_TLake(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_TLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_TLake

  subroutine kELMSetLH_LakeIcefrac(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_LakeIcefrac_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_LakeIcefrac

  subroutine kELMSetLH_Imelt(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetLH_Imelt_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetLH_Imelt

  subroutine kELMSetLH_QflxEvapSoi(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_QflxEvapSoi

  subroutine kELMSetLH_QflxEvapTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_QflxEvapTot

  subroutine kELMSetLH_EflxShTot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_EflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_EflxShTot

  subroutine kELMSetLH_EflxShGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_EflxShGrnd

  subroutine kELMSetLH_EflxSoilGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_EflxSoilGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_EflxSoilGrnd

  subroutine kELMSetLH_EflxGnet(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetLH_EflxGnet_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLH_EflxGnet

  subroutine kELMGetLH_Endwb(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_Endwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_Endwb

  subroutine kELMGetLH_QflxQrgwl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxQrgwl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxQrgwl

  subroutine kELMGetLH_QflxRunoff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxRunoff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxRunoff

  subroutine kELMGetLH_QflxSurf(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxSurf

  subroutine kELMGetLH_QflxDrain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxDrain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxDrain

  subroutine kELMGetLH_QflxTopSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxTopSoil

  subroutine kELMGetLH_QflxSlTopSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxSlTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxSlTopSoil

  subroutine kELMGetLH_QflxFloodc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxFloodc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxFloodc

  subroutine kELMGetLH_QflxInfl(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxInfl

  subroutine kELMGetLH_Snowice(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_Snowice_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_Snowice

  subroutine kELMGetLH_Snowliq(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_Snowliq_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_Snowliq

  subroutine kELMGetLH_H2osnoTop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_H2osnoTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_H2osnoTop

  subroutine kELMGetLH_FracSnoEff(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_FracSnoEff

  subroutine kELMGetLH_SnotTop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_SnotTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_SnotTop

  subroutine kELMGetLH_DTdzTop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_DTdzTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_DTdzTop

  subroutine kELMGetLH_SnwRdsTop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_SnwRdsTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_SnwRdsTop

  subroutine kELMGetLH_SnoLiqTop(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_SnoLiqTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_SnoLiqTop

  subroutine kELMGetLH_H2osoiVol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetLH_H2osoiVol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetLH_H2osoiVol

  subroutine kELMGetLH_QflxPrecGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxPrecGrnd

  subroutine kELMGetLH_QflxSnowGrndPatch(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxSnowGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxSnowGrndPatch

  subroutine kELMGetLH_QflxRainGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxRainGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxRainGrnd

  subroutine kELMGetLH_QflxEvapGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxEvapGrnd

  subroutine kELMGetLH_QflxSubSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxSubSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxSubSnow

  subroutine kELMGetLH_QflxDewSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxDewSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxDewSnow

  subroutine kELMGetLH_QflxDewGrnd(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxDewGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxDewGrnd

  subroutine kELMGetLH_QflxSnwcpIce(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxSnwcpIce

  subroutine kELMGetLH_QflxSnwcpLiq(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_QflxSnwcpLiq_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_QflxSnwcpLiq

  subroutine kELMGetLH_EflxGrndLake(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetLH_EflxGrndLake_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetLH_EflxGrndLake

  subroutine kELMComputeLakeHydrology(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeLakeHydrology_C(elm%ptr, status)
  end subroutine kELMComputeLakeHydrology

  ! ── Shared-metadata + global col/lun setters ───────────────────────────────

  subroutine kELMInitSharedMetadata(elm, numTopounits, numGridcells, &
      numNolakec, numNolakep, numHydrologyCols, dtime, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(in)  :: numTopounits, numGridcells
    integer(c_int),  intent(in)  :: numNolakec, numNolakep
    integer(c_int),  intent(in)  :: numHydrologyCols
    real(c_double),  intent(in)  :: dtime
    integer(c_int),  intent(out) :: status
    call kELMInitSharedMetadata_C(elm%ptr, numTopounits, numGridcells, &
        numNolakec, numNolakep, numHydrologyCols, dtime, status)
  end subroutine kELMInitSharedMetadata

  subroutine kELMSetColItype(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetColItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColItype

  subroutine kELMSetColIsSoil(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColIsSoil

  subroutine kELMSetColIsCrop(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColIsCrop

  subroutine kELMSetColActive(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetColActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColActive

  subroutine kELMSetLunItype(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetLunItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetLunItype


  subroutine kELMSetColTopounit(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetColTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColTopounit

  subroutine kELMSetColGridcell(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColGridcell

  subroutine kELMSetDzSoi(elm, values, sz, status)
    type(kELMType),        intent(in)  :: elm
    real(c_double), target, intent(in)  :: values(*)
    integer(c_int),         intent(in)  :: sz(2)
    integer(c_int),         intent(out) :: status
    call kELMSetDzSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetDzSoi

  subroutine kELMSetSharedFilterNolakec(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetSharedFilterNolakec_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedFilterNolakec

  subroutine kELMSetSharedFilterNolakep(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetSharedFilterNolakep_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedFilterNolakep

  subroutine kELMSetSharedFilterHydrologyc(elm, values, length, status)
    type(kELMType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call kELMSetSharedFilterHydrologyc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedFilterHydrologyc


  ! ── Natural-domain compute wrappers ──────────────────────────────────────────

  subroutine kELMComputeSoilTemperatureNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeSoilTemperatureNatural_C(elm%ptr, status)
  end subroutine kELMComputeSoilTemperatureNatural

  subroutine kELMComputeSoilFluxesNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeSoilFluxesNatural_C(elm%ptr, status)
  end subroutine kELMComputeSoilFluxesNatural

  subroutine kELMComputeSurfaceRunoffInfiltration(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeSurfaceRunoffInfiltration_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceRunoffInfiltration

  subroutine kELMComputeRootWaterUpdateNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeRootWaterUpdateNatural_C(elm%ptr, status)
  end subroutine kELMComputeRootWaterUpdateNatural

  subroutine kELMGetWaterInventoryNatural(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetWaterInventoryNatural_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetWaterInventoryNatural

  subroutine kELMComputeWaterBalanceCheckNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeWaterBalanceCheckNatural_C(elm%ptr, status)
  end subroutine kELMComputeWaterBalanceCheckNatural

  subroutine kELMComputeBeginWaterBalanceNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeBeginWaterBalanceNatural_C(elm%ptr, status)
  end subroutine kELMComputeBeginWaterBalanceNatural

  subroutine kELMComputeWaterTableNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeWaterTableNatural_C(elm%ptr, status)
  end subroutine kELMComputeWaterTableNatural

  subroutine kELMComputeHydrologyDrainageNatural(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call kELMComputeHydrologyDrainageNatural_C(elm%ptr, status)
  end subroutine kELMComputeHydrologyDrainageNatural


  ! ---- Shared-kernel / naturalCol wrappers (see the interface block) ----
  subroutine kELMGetTH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMGetTH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMGetTH2osfc
  subroutine kELMGetTSoisno(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetTSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetTSoisno
  subroutine kELMSetBegwb(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetBegwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetBegwb
  subroutine kELMSetColNpfts(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetColNpfts_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColNpfts
  subroutine kELMSetColPfti(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetColPfti_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetColPfti
  subroutine kELMSetCsol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetCsol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetCsol
  subroutine kELMSetDhsdT(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDhsdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDhsdT
  subroutine kELMSetDzH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetDzH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetDzH2osfc
  subroutine kELMSetDzP1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetDzP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetDzP1
  subroutine kELMSetEflxBot(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetEflxBot_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetEflxBot
  subroutine kELMSetFSurfCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFSurfCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFSurfCol
  subroutine kELMSetFracH2osfcAct(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFracH2osfcAct_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFracH2osfcAct
  subroutine kELMSetFrostTable(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetFrostTable_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetFrostTable
  subroutine kELMSetH2ocanCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetH2ocanCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetH2ocanCol
  subroutine kELMSetH2osfcThresh(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetH2osfcThresh_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetH2osfcThresh
  subroutine kELMSetH2osoiIceP1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiIceP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiIceP1
  subroutine kELMSetH2osoiIceSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiIceSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiIceSoi
  subroutine kELMSetH2osoiLiqP1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiLiqP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiLiqP1
  subroutine kELMSetH2osoiLiqSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiLiqSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiLiqSoi
  subroutine kELMSetH2osoiVol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetH2osoiVol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetH2osoiVol
  subroutine kELMSetHksat(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetHksat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetHksat
  subroutine kELMSetHsH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHsH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHsH2osfc
  subroutine kELMSetHsSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHsSoil
  subroutine kELMSetHsTopSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetHsTopSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetHsTopSnow
  subroutine kELMSetIsOnCropCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetIsOnCropCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetIsOnCropCol
  subroutine kELMSetIsOnSoilCol(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetIsOnSoilCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetIsOnSoilCol
  subroutine kELMSetNlevbed(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetNlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetNlevbed
  subroutine kELMSetPatchActive(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetPatchActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetPatchActive
  subroutine kELMSetPatchLandunit(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetPatchLandunit_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetPatchLandunit
  subroutine kELMSetQflxFloodc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxFloodc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxFloodc
  subroutine kELMSetQflxGlciceFrz(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxGlciceFrz_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxGlciceFrz
  subroutine kELMSetQflxIrrig(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxIrrig_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxIrrig
  subroutine kELMSetQflxSnowH2osfc(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxSnowH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxSnowH2osfc
  subroutine kELMSetQflxTopSoil(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetQflxTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetQflxTopSoil
  subroutine kELMSetSabgLyrCol(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetSabgLyrCol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetSabgLyrCol
  subroutine kELMSetSharedForcRain(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSharedForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedForcRain
  subroutine kELMSetSharedForcSnow(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSharedForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedForcSnow
  subroutine kELMSetSharedFover(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSharedFover_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedFover
  subroutine kELMSetSharedQflxFloodg(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetSharedQflxFloodg_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetSharedQflxFloodg
  subroutine kELMSetTSoisnoP1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTSoisnoP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTSoisnoP1
  subroutine kELMSetTkdry(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTkdry_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTkdry
  subroutine kELMSetTkmg(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTkmg_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTkmg
  subroutine kELMSetTksatu(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTksatu_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTksatu
  subroutine kELMSetTopoSlope(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetTopoSlope_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetTopoSlope
  subroutine kELMSetTotalPlantStoredH2o(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetTotalPlantStoredH2o_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetTotalPlantStoredH2o
  subroutine kELMSetTssbef(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetTssbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetTssbef
  subroutine kELMSetWa(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetWa_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetWa
  subroutine kELMSetWatsatSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetWatsatSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetWatsatSoi
  subroutine kELMSetWtfact(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetWtfact_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetWtfact
  subroutine kELMSetZP1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetZP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetZP1
  subroutine kELMSetZiP1(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetZiP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetZiP1
  subroutine kELMSetZwt(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZwt_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZwt
  subroutine kELMSetZwtPerched(elm, values, length, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetZwtPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine kELMSetZwtPerched

  subroutine kELMGetH2osoiLiqSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetH2osoiLiqSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetH2osoiLiqSoi
  subroutine kELMGetDz(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetDz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetDz
  subroutine kELMGetH2osoiIce(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetH2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetH2osoiIce
  subroutine kELMGetH2osoiLiq(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetH2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetH2osoiLiq
  subroutine kELMGetH2osoiIceSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMGetH2osoiIceSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMGetH2osoiIceSoi

  subroutine kELMComputeSoilWaterNatural(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSoilWaterNatural_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSoilWaterNatural

  subroutine kELMSetZcSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetZcSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetZcSoi

  subroutine kELMSetZiSoi(elm, values, sz, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call kELMSetZiSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine kELMSetZiSoi

  ! ----------------------------------------------------------------
  ! History output (minimal monthly h0-equivalent registry)
  ! ----------------------------------------------------------------

  subroutine kELMHistoryActivateDefaults(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMHistoryActivateDefaults_C(elm%ptr, status)
  end subroutine kELMHistoryActivateDefaults

  subroutine kELMHistoryActivate(elm, name, status)
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len_trim(name)+1), target :: cname
    cname = trim(name)//c_null_char
    call kELMHistoryActivate_C(elm%ptr, c_loc(cname), status)
  end subroutine kELMHistoryActivate

  function kELMHistoryActiveCount(elm, status) result(n)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    integer(c_int) :: n
    n = kELMHistoryActiveCount_C(elm%ptr, status)
  end function kELMHistoryActiveCount

  subroutine kELMHistoryActiveName(elm, i, name, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(name)+1), target :: cbuf
    integer :: n
    call kELMHistoryActiveName_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    name = ' '
    if (status == KELM_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      name = cbuf(1:n)
    end if
  end subroutine kELMHistoryActiveName

  subroutine kELMHistoryActiveUnits(elm, i, units, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: units
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(units)+1), target :: cbuf
    integer :: n
    call kELMHistoryActiveUnits_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    units = ' '
    if (status == KELM_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      units = cbuf(1:n)
    end if
  end subroutine kELMHistoryActiveUnits

  subroutine kELMHistoryActiveLongName(elm, i, long_name, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: long_name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(long_name)+1), target :: cbuf
    integer :: n
    call kELMHistoryActiveLongName_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    long_name = ' '
    if (status == KELM_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      long_name = cbuf(1:n)
    end if
  end subroutine kELMHistoryActiveLongName

  function kELMHistoryActiveIsAvg(elm, i, status) result(is_avg)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    integer(c_int), intent(out) :: status
    integer(c_int) :: is_avg
    is_avg = kELMHistoryActiveIsAvg_C(elm%ptr, i, status)
  end function kELMHistoryActiveIsAvg

  function kELMHistoryActiveNlev(elm, i, status) result(nlev)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    integer(c_int), intent(out) :: status
    integer(c_int) :: nlev
    nlev = kELMHistoryActiveNlev_C(elm%ptr, i, status)
  end function kELMHistoryActiveNlev

  subroutine kELMHistoryActiveLevDim(elm, i, name, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(name)+1), target :: cbuf
    integer :: n
    call kELMHistoryActiveLevDim_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    name = ' '
    if (status == KELM_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      name = cbuf(1:n)
    end if
  end subroutine kELMHistoryActiveLevDim

  ! The subgrid history tape (kELM.h, kELMHistorySubgrid*).
  subroutine kELMHistorySubgridSetLayout(elm, ncol, col_surf, col_idx, col_cell, &
      col_active, npatch, pch_surf, pch_idx, pch_col, pch_active, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int), intent(in)  :: ncol, npatch
    integer(c_int), intent(in)  :: col_surf(:), col_idx(:), col_cell(:), col_active(:)
    integer(c_int), intent(in)  :: pch_surf(:), pch_idx(:), pch_col(:), pch_active(:)
    integer(c_int), intent(out) :: status
    call kELMHistorySubgridSetLayout_C(elm%ptr, ncol, col_surf, col_idx, col_cell, &
        col_active, npatch, pch_surf, pch_idx, pch_col, pch_active, status)
  end subroutine kELMHistorySubgridSetLayout

  subroutine kELMHistorySubgridActivate(elm, name, status)
    type(kELMType), intent(in)   :: elm
    character(len=*), intent(in) :: name
    integer(c_int), intent(out)  :: status
    call kELMHistorySubgridActivate_C(elm%ptr, trim(name)//c_null_char, status)
  end subroutine kELMHistorySubgridActivate

  function kELMHistorySubgridCount(elm, status) result(n)
    type(kELMType), intent(in)  :: elm
    integer(c_int), intent(out) :: status
    integer(c_int) :: n
    n = kELMHistorySubgridCount_C(elm%ptr, status)
  end function kELMHistorySubgridCount

  subroutine kELMHistorySubgridInfo(elm, i, name, units, long_name, levdim, is_patch, &
      nlev, avgflag, status)
    type(kELMType), intent(in)    :: elm
    integer(c_int), intent(in)    :: i
    character(len=*), intent(out) :: name, units, long_name, levdim
    integer(c_int), intent(out)   :: is_patch, nlev, avgflag, status
    character(kind=c_char, len=len(name)+1)      :: cname
    character(kind=c_char, len=len(units)+1)     :: cunits
    character(kind=c_char, len=len(long_name)+1) :: clong
    character(kind=c_char, len=len(levdim)+1)    :: clev
    name = ' '; units = ' '; long_name = ' '; levdim = ' '
    call kELMHistorySubgridInfo_C(elm%ptr, i, cname, len(cname), cunits, len(cunits), &
        clong, len(clong), clev, len(clev), is_patch, nlev, avgflag, status)
    if (status /= KELM_SUCCESS) return
    name      = cname(1:index(cname, c_null_char)-1)
    units     = cunits(1:index(cunits, c_null_char)-1)
    long_name = clong(1:index(clong, c_null_char)-1)
    levdim    = clev(1:index(clev, c_null_char)-1)
  end subroutine kELMHistorySubgridInfo

  subroutine kELMHistorySubgridGet(elm, i, values, length, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int), intent(in)  :: i, length
    real(c_double), intent(out) :: values(*)
    integer(c_int), intent(out) :: status
    call kELMHistorySubgridGet_C(elm%ptr, i, values, length, status)
  end subroutine kELMHistorySubgridGet

  subroutine kELMHistoryAccumulate(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMHistoryAccumulate_C(elm%ptr, status)
  end subroutine kELMHistoryAccumulate

  subroutine kELMHistoryNormalize(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMHistoryNormalize_C(elm%ptr, status)
  end subroutine kELMHistoryNormalize

  subroutine kELMHistoryGetField(elm, name, values, length, status)
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len_trim(name)+1), target :: cname
    cname = trim(name)//c_null_char
    call kELMHistoryGetField_C(elm%ptr, c_loc(cname), c_loc(values), length, status)
  end subroutine kELMHistoryGetField

  subroutine kELMHistoryReset(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMHistoryReset_C(elm%ptr, status)
  end subroutine kELMHistoryReset

  function kELMLnd2AtmFieldCount() result(n)
    integer :: n
    n = int(kELMLnd2AtmFieldCount_C())
  end function kELMLnd2AtmFieldCount

  subroutine kELMLnd2AtmSetPatchMap(elm, col_npfts, col_pfti, ncol, wtcol, npatch, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: col_npfts(*), col_pfti(*)
    integer(c_int), intent(in) :: ncol, npatch
    real(c_double), target, intent(in) :: wtcol(*)
    integer(c_int), intent(out) :: status
    call kELMLnd2AtmSetPatchMap_C(elm%ptr, c_loc(col_npfts), c_loc(col_pfti), ncol, &
         c_loc(wtcol), npatch, status)
  end subroutine kELMLnd2AtmSetPatchMap

  subroutine kELMComputeLnd2Atm(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeLnd2Atm_C(elm%ptr, status)
  end subroutine kELMComputeLnd2Atm

  subroutine kELMGetLnd2Atm(elm, values, ncell, nfield, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: ncell, nfield
    integer(c_int), intent(out) :: status
    call kELMGetLnd2Atm_C(elm%ptr, c_loc(values), ncell, nfield, status)
  end subroutine kELMGetLnd2Atm

  !> Switch kernels on: active(k) /= 0 for kernel k (KELM_NKERNEL of them).
  subroutine kELMSetActiveKernels(elm, active, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: active(:)
    integer(c_int), intent(out) :: status
    call kELMSetActiveKernels_C(elm%ptr, c_loc(active), int(size(active), c_int), status)
  end subroutine kELMSetActiveKernels

  integer function kELMActiveKernelsError(elm)
    type(kELMType), intent(in) :: elm
    kELMActiveKernelsError = int(kELMActiveKernelsError_C(elm%ptr))
  end function kELMActiveKernelsError

  !> Register a bind(C) step hook (c_funloc of it), or c_null_funptr to remove.
  subroutine kELMSetStepHook(elm, hook)
    type(kELMType), intent(in) :: elm
    type(c_funptr), intent(in) :: hook
    call kELMSetStepHook_C(elm%ptr, hook, c_null_ptr)
  end subroutine kELMSetStepHook

  subroutine kELMRunStep(elm, inputs, status)
    type(kELMType), intent(in) :: elm
    type(kELMStepInputs), target, intent(in) :: inputs
    integer(c_int), intent(out) :: status
    call kELMRunStep_C(elm%ptr, c_loc(inputs), status)
  end subroutine kELMRunStep

  integer function kELMRunStepFailedKernel(elm)
    type(kELMType), intent(in) :: elm
    kELMRunStepFailedKernel = int(kELMRunStepFailedKernel_C(elm%ptr))
  end function kELMRunStepFailedKernel

  !> ELM's balance check `check` (1 errh2o, 2 errh2osno, 3 errsol, 4 errlon,
  !> 5 errseb, 6 errsoi_col) in the last step: the largest |error|, how many
  !> columns or patches are over the warning limit, whether it stops the run,
  !> and, with a warning, its cell (1-based) and the message.
  subroutine kELMGetBalanceError(elm, check, largest, count, stop, cell, text, status)
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: check
    real(c_double), intent(out) :: largest
    integer(c_int), intent(out) :: count, cell, status
    logical, intent(out) :: stop
    character(len=*), intent(out) :: text
    character(kind=c_char, len=len(text)+1) :: cbuf
    integer(c_int) :: istop
    integer :: n
    text = ' '
    istop = 0
    call kELMGetBalanceError_C(elm%ptr, int(check-1, c_int), largest, count, istop, cell, cbuf, &
                               int(len(cbuf), c_int), status)
    stop = istop /= 0
    cell = cell + 1
    if (status /= KELM_SUCCESS) return
    n = index(cbuf, c_null_char) - 1
    if (n > 0) text = cbuf(1:n)
  end subroutine kELMGetBalanceError

  !> ELM's endrun conditions met in the last step's BGC stages: errors(1:3)
  !> columns failing the C, N, P balance; errors(4:5) CH4 transport and
  !> conservation counts. All 0 in SP mode.
  subroutine kELMGetBgcStepErrors(elm, errors, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: errors(5), status
    call kELMGetBgcStepErrors_C(elm%ptr, errors, status)
  end subroutine kELMGetBgcStepErrors

  !> ELM's AD spinup enter/exit change of the pools after a restart or finidat
  !> read (kELM.h): mode 0 nothing to do, 1 left AD, 2 entered AD.
  subroutine kELMBgcSpinupTransition(elm, restart_spinup_state, mode, status)
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: restart_spinup_state
    integer, intent(out) :: mode
    integer(c_int), intent(out) :: status
    integer(c_int) :: m
    call kELMBgcSpinupTransition_C(elm%ptr, int(restart_spinup_state, c_int), m, status)
    mode = m
  end subroutine kELMBgcSpinupTransition

  !> One BGC parameter by ELM's in-memory name (src/biogeochem/BgcParamsByName.cpp):
  !> a scalar (n = 1), a per-PFT array (0:mxpft) or a per-soil-order array.
  subroutine kELMSetBgcParam(elm, name, values, status)
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(c_double), intent(in) :: values(:)
    integer(c_int), intent(out) :: status
    real(c_double) :: buf(size(values))
    buf = values
    call kELMSetBgcParam_C(elm%ptr, trim(name)//c_null_char, buf, int(size(values), c_int), status)
  end subroutine kELMSetBgcParam

  !> The paramfile's PFT count (ELM: pftvarcon npft); before kELMAllocateBgc.
  subroutine kELMSetNumPft(elm, npft, status)
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: npft
    integer(c_int), intent(out) :: status
    call kELMSetNumPft_C(elm%ptr, int(npft, c_int), status)
  end subroutine kELMSetNumPft

  !> BGC mode: allocate the BGC containers (ELM's elm_varpar extents).
  subroutine kELMAllocateBgc(elm, nlevdecomp, nlevdecomp_full, ndecomp_pools, ntrans, status)
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: nlevdecomp, nlevdecomp_full, ndecomp_pools, ntrans
    integer(c_int), intent(out) :: status
    call kELMAllocateBgc_C(elm%ptr, int(nlevdecomp, c_int), int(nlevdecomp_full, c_int), &
                           int(ndecomp_pools, c_int), int(ntrans, c_int), status)
  end subroutine kELMAllocateBgc

  !> Crop mode: allocate the crop surface's containers (after kELMAllocateBgc).
  subroutine kELMAllocateCrop(elm, ncol, npatch, status)
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: ncol, npatch
    integer(c_int), intent(out) :: status
    call kELMAllocateCrop_C(elm%ptr, int(ncol, c_int), int(npatch, c_int), status)
  end subroutine kELMAllocateCrop

  !> Crop mode: the soil surface natural setters act on (0 natural, 1 crop).
  subroutine kELMSelectSoilSurface(elm, surface, status)
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: surface
    integer(c_int), intent(out) :: status
    call kELMSelectSoilSurface_C(elm%ptr, int(surface, c_int), status)
  end subroutine kELMSelectSoilSurface

  !> Crop mode: run the step's soil stages on crop too.
  subroutine kELMSetCropStepActive(elm, on, status)
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: on
    integer(c_int), intent(out) :: status
    integer(c_int) :: ion
    ion = 0
    if (on) ion = 1
    call kELMSetCropStepActive_C(elm%ptr, ion, status)
  end subroutine kELMSetCropStepActive

  !> Crop irrigation inputs per crop patch (crop plan C6).
  subroutine kELMSetCropIrrigation(elm, irrigated, tz_offset, length, irrigate, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: irrigated(*), tz_offset(*)
    integer(c_int), intent(in) :: length
    logical, intent(in) :: irrigate
    integer(c_int), intent(out) :: status
    integer(c_int) :: iirr
    iirr = 0
    if (irrigate) iirr = 1
    call kELMSetCropIrrigation_C(elm%ptr, c_loc(irrigated), c_loc(tz_offset), length, iirr, status)
  end subroutine kELMSetCropIrrigation

  !> Crop phenology inputs per crop patch (crop plan C7).
  subroutine kELMSetCropPhenologyInputs(elm, pcrop, ppercrop, fertnitro, fertphosp, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), target, intent(in) :: pcrop(*), ppercrop(*)
    real(c_double), target, intent(in) :: fertnitro(*), fertphosp(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call kELMSetCropPhenologyInputs_C(elm%ptr, c_loc(pcrop), c_loc(ppercrop), c_loc(fertnitro), c_loc(fertphosp), &
        length, status)
  end subroutine kELMSetCropPhenologyInputs

  subroutine kELMFinishBgcParams(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMFinishBgcParams_C(elm%ptr, status)
  end subroutine kELMFinishBgcParams

  subroutine kELMSetBgcCellForcing(elm, ndep, pdep, hdm, lnfm, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: ndep(:), pdep(:), hdm(:), lnfm(:)
    integer(c_int), intent(out) :: status
    real(c_double) :: a(size(ndep)), b(size(ndep)), c(size(ndep)), d(size(ndep))
    a = ndep; b = pdep; c = hdm; d = lnfm
    call kELMSetBgcCellForcing_C(elm%ptr, a, b, c, d, int(size(ndep), c_int), status)
  end subroutine kELMSetBgcCellForcing

  subroutine kELMSetCellCO2(elm, co2_ppmv, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: co2_ppmv(:)
    integer(c_int), intent(out) :: status
    real(c_double) :: a(size(co2_ppmv))
    a = co2_ppmv
    call kELMSetCellCO2_C(elm%ptr, a, int(size(co2_ppmv), c_int), status)
  end subroutine kELMSetCellCO2

  subroutine kELMSetDynPftSlices(elm, lower, upper, status)
    type(kELMType), intent(in) :: elm
    real(c_double), contiguous, intent(in) :: lower(:), upper(:)
    integer(c_int), intent(out) :: status
    call kELMSetDynPftSlices_C(elm%ptr, lower, upper, int(size(lower), c_int), status)
  end subroutine kELMSetDynPftSlices

  subroutine kELMSetDynPftBgcForcing(elm, wtgcell, harvest_rate, status)
    type(kELMType), intent(in) :: elm
    real(c_double), contiguous, intent(in) :: wtgcell(:), harvest_rate(:)
    integer(c_int), intent(out) :: status
    call kELMSetDynPftBgcForcing_C(elm%ptr, wtgcell, harvest_rate, int(size(wtgcell), c_int), status)
  end subroutine kELMSetDynPftBgcForcing

  subroutine kELMInterpDynPftWeights(lower, upper, month, day, tod, wt, status)
    real(c_double), contiguous, intent(in) :: lower(:), upper(:)
    integer(c_int), intent(in) :: month, day, tod
    real(c_double), contiguous, intent(out) :: wt(:)
    integer(c_int), intent(out) :: status
    call kELMInterpDynPftWeights_C(lower, upper, int(size(lower), c_int), month, day, tod, wt, status)
  end subroutine kELMInterpDynPftWeights

  !> The natural patches' weights now, or (mean) their history-interval mean.
  subroutine kELMGetDynPftWeights(elm, mean, wt, status)
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: mean
    real(c_double), contiguous, intent(out) :: wt(:)
    integer(c_int), intent(out) :: status
    call kELMGetDynPftWeights_C(elm%ptr, merge(1_c_int, 0_c_int, mean), wt, int(size(wt), c_int), status)
  end subroutine kELMGetDynPftWeights

  !> Transient crop areas: the natural and crop columns' weights on the gridcell.
  subroutine kELMSetDynCropWeights(elm, wt_nat, wt_crop, status)
    type(kELMType), intent(in) :: elm
    real(c_double), contiguous, intent(in) :: wt_nat(:), wt_crop(:)
    integer(c_int), intent(out) :: status
    call kELMSetDynCropWeights_C(elm%ptr, wt_nat, int(size(wt_nat), c_int), wt_crop, &
                                 int(size(wt_crop), c_int), status)
  end subroutine kELMSetDynCropWeights

  !> The natural columns' weights in force.
  subroutine kELMGetDynCropNaturalWeight(elm, wt_nat, status)
    type(kELMType), intent(in) :: elm
    real(c_double), contiguous, intent(out) :: wt_nat(:)
    integer(c_int), intent(out) :: status
    call kELMGetDynCropNaturalWeight_C(elm%ptr, wt_nat, int(size(wt_nat), c_int), status)
  end subroutine kELMGetDynCropNaturalWeight

  !> The mean weights over the open history record.
  subroutine kELMGetDynCropHistWeights(elm, wt_nat, wt_crop, wtlunit, status)
    type(kELMType), intent(in) :: elm
    real(c_double), contiguous, intent(out) :: wt_nat(:), wt_crop(:), wtlunit(:)
    integer(c_int), intent(out) :: status
    call kELMGetDynCropHistWeights_C(elm%ptr, wt_nat, int(size(wt_nat), c_int), wt_crop, wtlunit, &
                                     int(size(wt_crop), c_int), status)
  end subroutine kELMGetDynCropHistWeights

  subroutine kELMRestartFieldCount(elm, count, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: count, status
    call kELMRestartFieldCount_C(elm%ptr, count, status)
  end subroutine kELMRestartFieldCount

  !> Restart class of field i (0-based): KELM_RESTART_CLASS_*.
  subroutine kELMRestartFieldClass(elm, i, cls, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    integer(c_int), intent(out) :: cls, status
    call kELMRestartFieldClass_C(elm%ptr, i, cls, status)
  end subroutine kELMRestartFieldClass

  !> Testing aid: SNaN-fill every SCRATCH field; trap /= 0 also traps FPEs.
  subroutine kELMRestartPoisonScratch(elm, trap, count, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: trap
    integer(c_int), intent(out) :: count, status
    call kELMRestartPoisonScratch_C(elm%ptr, trap, count, status)
  end subroutine kELMRestartPoisonScratch

  !> Rebuild natural columns' h2osoi_vol from liquid and ice after a restart read.
  subroutine kELMRestartRebuildH2osoiVol(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMRestartRebuildH2osoiVol_C(elm%ptr, status)
  end subroutine kELMRestartRebuildH2osoiVol

  !> i is 0-based, as in the C API.
  subroutine kELMRestartFieldInfo(elm, i, name, n1, n2, kind, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: name
    integer(c_int), intent(out) :: n1, n2, kind, status
    character(kind=c_char, len=len(name)+1), target :: cbuf
    integer :: n
    call kELMRestartFieldInfo_C(elm%ptr, i, c_loc(cbuf), len(cbuf), n1, n2, kind, status)
    name = ' '
    if (status == KELM_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      name = cbuf(1:n)
    end if
  end subroutine kELMRestartFieldInfo

  subroutine kELMRestartFieldGet(elm, i, buf, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i, length
    real(c_double), target, intent(inout) :: buf(*)
    integer(c_int), intent(out) :: status
    call kELMRestartFieldGet_C(elm%ptr, i, c_loc(buf), length, status)
  end subroutine kELMRestartFieldGet

  subroutine kELMRestartFieldSet(elm, i, buf, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: i, length
    real(c_double), target, intent(in) :: buf(*)
    integer(c_int), intent(out) :: status
    call kELMRestartFieldSet_C(elm%ptr, i, c_loc(buf), length, status)
  end subroutine kELMRestartFieldSet

  function kELMHistoryGetNacs(elm, status) result(nacs)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    integer(c_int) :: nacs
    nacs = kELMHistoryGetNacs_C(elm%ptr, status)
  end function kELMHistoryGetNacs

  subroutine kELMHistorySetNacs(elm, nacs, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: nacs
    integer(c_int), intent(out) :: status
    call kELMHistorySetNacs_C(elm%ptr, nacs, status)
  end subroutine kELMHistorySetNacs

  ! ---- Lake surface (Stage 6.5) ----
  subroutine kELMHistorySetLandunitWeights(elm, lake_of_natcol, wt_nat, &
                                            wt_lake, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: lake_of_natcol(*), length
    real(c_double), intent(in) :: wt_nat(*), wt_lake(*)
    integer(c_int), intent(out) :: status
    call kELMHistorySetLandunitWeights_C(elm%ptr, lake_of_natcol, wt_nat, &
                                          wt_lake, length, status)
  end subroutine kELMHistorySetLandunitWeights

  ! ---- Urban surface (Stage 6.7) ----
  subroutine kELMHistorySetUrbanWeights(elm, lun_ptr, lun_idx, nidx, &
                                         wt_urb_lun, col_wt, col_sf, col_ss, &
                                         nurb, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: lun_ptr(*), lun_idx(*), nidx, nurb, length
    real(c_double), intent(in) :: wt_urb_lun(*), col_wt(*), col_sf(*), col_ss(*)
    integer(c_int), intent(out) :: status
    call kELMHistorySetUrbanWeights_C(elm%ptr, lun_ptr, lun_idx, nidx, &
         wt_urb_lun, col_wt, col_sf, col_ss, nurb, length, status)
  end subroutine kELMHistorySetUrbanWeights

  ! ---- Crop landunit in the cell means (crop plan C5) ----
  subroutine kELMHistorySetCropWeights(elm, col_ptr, col_idx, col_wt, ncidx, &
                                        pch_ptr, pch_idx, pch_wt, npidx, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: col_ptr(*), col_idx(*), pch_ptr(*), pch_idx(*)
    integer(c_int), intent(in) :: ncidx, npidx, length
    real(c_double), intent(in) :: col_wt(*), pch_wt(*)
    integer(c_int), intent(out) :: status
    call kELMHistorySetCropWeights_C(elm%ptr, col_ptr, col_idx, col_wt, ncidx, &
         pch_ptr, pch_idx, pch_wt, npidx, length, status)
  end subroutine kELMHistorySetCropWeights

  subroutine kELMSetCropLandunits(elm, col_landunit, wtlunit, length, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int), intent(in)  :: col_landunit(*), length
    real(c_double), intent(in)  :: wtlunit(*)
    integer(c_int), intent(out) :: status
    call kELMSetCropLandunits_C(elm%ptr, col_landunit, wtlunit, length, status)
  end subroutine kELMSetCropLandunits

  subroutine kELMHistoryRegisterCropFields(elm, status)
    type(kELMType), intent(in)  :: elm
    integer(c_int), intent(out) :: status
    call kELMHistoryRegisterCropFields_C(elm%ptr, status)
  end subroutine kELMHistoryRegisterCropFields

  subroutine kELMUrbanBuildFilters(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMUrbanBuildFilters_C(elm%ptr, status)
  end subroutine kELMUrbanBuildFilters

  subroutine kELMUrbanGatherForcing(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMUrbanGatherForcing_C(elm%ptr, status)
  end subroutine kELMUrbanGatherForcing

  subroutine kELMComputeBeginWaterBalanceUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeBeginWaterBalanceUrban_C(elm%ptr, status)
  end subroutine kELMComputeBeginWaterBalanceUrban

  subroutine kELMComputeUrbanRadiationUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeUrbanRadiationUrban_C(elm%ptr, status)
  end subroutine kELMComputeUrbanRadiationUrban

  subroutine kELMComputeCanopyTemperatureUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeCanopyTemperatureUrban_C(elm%ptr, status)
  end subroutine kELMComputeCanopyTemperatureUrban

  subroutine kELMComputeUrbanFluxesUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeUrbanFluxesUrban_C(elm%ptr, status)
  end subroutine kELMComputeUrbanFluxesUrban

  subroutine kELMComputeSoilTemperatureUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSoilTemperatureUrban_C(elm%ptr, status)
  end subroutine kELMComputeSoilTemperatureUrban

  subroutine kELMComputeWaterTableUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeWaterTableUrban_C(elm%ptr, status)
  end subroutine kELMComputeWaterTableUrban

  subroutine kELMComputeWaterBalanceCheckUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeWaterBalanceCheckUrban_C(elm%ptr, status)
  end subroutine kELMComputeWaterBalanceCheckUrban

  subroutine kELMComputeSurfaceAlbedoUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceAlbedoUrban_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceAlbedoUrban

  subroutine kELMComputeCanopyHydrologyUrban(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeCanopyHydrologyUrban_C(elm%ptr, dtime, status)
  end subroutine kELMComputeCanopyHydrologyUrban

  subroutine kELMComputeSnowWaterUrban(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSnowWaterUrban_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSnowWaterUrban

  subroutine kELMComputeSoilWaterUrban(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSoilWaterUrban_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSoilWaterUrban

  subroutine kELMComputeSnowLayersUrban(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeSnowLayersUrban_C(elm%ptr, dtime, status)
  end subroutine kELMComputeSnowLayersUrban

  subroutine kELMComputeSoilFluxesUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSoilFluxesUrban_C(elm%ptr, status)
  end subroutine kELMComputeSoilFluxesUrban

  subroutine kELMComputeSurfaceRunoffInfiltrationUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceRunoffInfiltrationUrban_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceRunoffInfiltrationUrban

  subroutine kELMComputeHydrologyDrainageUrban(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeHydrologyDrainageUrban_C(elm%ptr, status)
  end subroutine kELMComputeHydrologyDrainageUrban

  subroutine kELMAllocateUrbanSurface(elm, numCols, numPatches, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols, numPatches
    integer(c_int), intent(out) :: status
    call kELMAllocateUrbanSurface_C(elm%ptr, numCols, numPatches, status)
  end subroutine kELMAllocateUrbanSurface

  subroutine kELMAllocateLakeSurface(elm, numCols, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(out) :: status
    call kELMAllocateLakeSurface_C(elm%ptr, numCols, status)
  end subroutine kELMAllocateLakeSurface

  ! ---- Glacier surface (glacier plan) ----
  subroutine kELMAllocateGlacierSurface(elm, numCols, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(out) :: status
    call kELMAllocateGlacierSurface_C(elm%ptr, numCols, status)
  end subroutine kELMAllocateGlacierSurface

  !> ELM: SurfaceAlbedoType albice, the bare land-ice albedo (VIS, NIR).
  subroutine kELMSetAlbice(elm, vis, nir, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: vis, nir
    integer(c_int), intent(out) :: status
    call kELMSetAlbice_C(elm%ptr, vis, nir, status)
  end subroutine kELMSetAlbice

  subroutine kELMHistorySetGlacierWeights(elm, glc_of_natcol, wt_glc, length, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: glc_of_natcol(*), length
    real(c_double), intent(in) :: wt_glc(*)
    integer(c_int), intent(out) :: status
    call kELMHistorySetGlacierWeights_C(elm%ptr, glc_of_natcol, wt_glc, length, status)
  end subroutine kELMHistorySetGlacierWeights

  !> 0-based index of the registry field `name`, or -1.
  subroutine kELMRestartFieldFind(elm, name, index, status)
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer(c_int), intent(out) :: index, status
    call kELMRestartFieldFind_C(elm%ptr, trim(name)//c_null_char, index, status)
  end subroutine kELMRestartFieldFind

  subroutine kELMLakeGatherForcing(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMLakeGatherForcing_C(elm%ptr, status)
  end subroutine kELMLakeGatherForcing

  subroutine kELMComputeSurfaceAlbedoLake(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceAlbedoLake_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceAlbedoLake

  subroutine kELMSnowAgeGrainLake(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMSnowAgeGrainLake_C(elm%ptr, status)
  end subroutine kELMSnowAgeGrainLake

  subroutine kELMComputeSurfaceRadiationLake(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeSurfaceRadiationLake_C(elm%ptr, status)
  end subroutine kELMComputeSurfaceRadiationLake

  subroutine kELMComputeLakeFluxesLake(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeLakeFluxesLake_C(elm%ptr, status)
  end subroutine kELMComputeLakeFluxesLake

  subroutine kELMComputeLakeTemperatureLake(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeLakeTemperatureLake_C(elm%ptr, dtime, status)
  end subroutine kELMComputeLakeTemperatureLake

  subroutine kELMComputeLakeHydrologyLake(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeLakeHydrologyLake_C(elm%ptr, dtime, status)
  end subroutine kELMComputeLakeHydrologyLake

  subroutine kELMComputeBeginWaterBalanceLake(elm, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call kELMComputeBeginWaterBalanceLake_C(elm%ptr, status)
  end subroutine kELMComputeBeginWaterBalanceLake

  subroutine kELMComputeWaterBalanceCheckLake(elm, dtime, status)
    type(kELMType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call kELMComputeWaterBalanceCheckLake_C(elm%ptr, dtime, status)
  end subroutine kELMComputeWaterBalanceCheckLake

  subroutine kELMSetDustEmisScheme(elm, scheme, status)
    type(kELMType), intent(in) :: elm
    integer(c_int), intent(in) :: scheme
    integer(c_int), intent(out) :: status
    call kELMSetDustEmisScheme_C(elm%ptr, scheme, status)
  end subroutine kELMSetDustEmisScheme
  subroutine kELMSetDustSoilStatics(elm, gwc_thr, mss_frc_cly_vld, n, status)
    type(kELMType), intent(in) :: elm
    real(c_double), target, intent(in) :: gwc_thr(*), mss_frc_cly_vld(*)
    integer(c_int), intent(in) :: n
    integer(c_int), intent(out) :: status
    call kELMSetDustSoilStatics_C(elm%ptr, c_loc(gwc_thr), c_loc(mss_frc_cly_vld), n, status)
  end subroutine kELMSetDustSoilStatics

end module kelm_mod
