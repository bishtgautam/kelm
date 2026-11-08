! Fortran module interface for ELMxx library
module elmxx_mod
  use iso_c_binding
  implicit none

  ! Opaque handle type — represents the whole ELM model
  type, bind(C) :: ELMxxType
    type(c_ptr) :: ptr = c_null_ptr
  end type ELMxxType

  ! Error codes (must match ELMxxErrorCode enum in ELMxx.h)
  integer(c_int), parameter :: ELMXX_SUCCESS              = 0
  integer(c_int), parameter :: ELMXX_ERR_INVALID_ARGUMENT = 1
  integer(c_int), parameter :: ELMXX_ERR_NOT_INITIALIZED  = 2
  integer(c_int), parameter :: ELMXX_ERR_INTERNAL         = 3
  integer(c_int), parameter :: ELMXX_ERR_SIZE_MISMATCH    = 4

  ! ----------------------------------------------------------------
  ! Low-level C interface declarations (private)
  ! ----------------------------------------------------------------
  interface

    ! --- Lifecycle ---

    subroutine ELMxxCreate_C(numNaturalColumns, numNaturalPatches, &
                              numUrbanLandunits, state, status) &
        bind(C, name="ELMxxCreate")
      import :: c_ptr, c_int
      integer(c_int), value :: numNaturalColumns
      integer(c_int), value :: numNaturalPatches
      integer(c_int), value :: numUrbanLandunits
      type(c_ptr)           :: state
      integer(c_int)        :: status
    end subroutine ELMxxCreate_C

    subroutine ELMxxDestroy_C(state, status) &
        bind(C, name="ELMxxDestroy")
      import :: c_ptr, c_int
      type(c_ptr)    :: state
      integer(c_int) :: status
    end subroutine ELMxxDestroy_C

    ! --- Column-level setters (1-D integer) ---

    subroutine ELMxxSetSnl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSnl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSnl_C

    ! --- Column-level setters (1-D real) ---

    subroutine ELMxxSetSnowDepth_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSnowDepth")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSnowDepth_C

    subroutine ELMxxSetFracSno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracSno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracSno_C

    ! --- Column-level setters (2-D real) ---

    subroutine ELMxxSetSnicarAerosolOptics_C(elm, ss_alb, asm_prm, ext_cff, status) &
        bind(C, name="ELMxxSetSnicarAerosolOptics")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: ss_alb, asm_prm, ext_cff
      integer(c_int)     :: status
    end subroutine ELMxxSetSnicarAerosolOptics_C

    subroutine ELMxxSetForcAer_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetForcAer")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetForcAer_C

    subroutine ELMxxSetAlbgrd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbgrd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbgrd_C

    subroutine ELMxxSetAlbgri_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbgri")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbgri_C

    subroutine ELMxxSetAlbsod_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsod")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsod_C

    subroutine ELMxxSetAlbsoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsoi_C

    subroutine ELMxxSetAlbsndHst_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsndHst")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsndHst_C

    subroutine ELMxxSetAlbsniHst_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsniHst")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsniHst_C

    subroutine ELMxxSetTSoisnoSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTSoisnoSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTSoisnoSoi_C

    subroutine ELMxxSetMssBcphi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssBcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssBcphi_C

    subroutine ELMxxSetMssBcpho_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssBcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssBcpho_C

    subroutine ELMxxSetMssOcphi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssOcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssOcphi_C

    subroutine ELMxxSetMssOcpho_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssOcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssOcpho_C

    subroutine ELMxxSetMssDst1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssDst1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssDst1_C

    subroutine ELMxxSetMssDst2_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssDst2")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssDst2_C

    subroutine ELMxxSetMssDst3_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssDst3")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssDst3_C

    subroutine ELMxxSetMssDst4_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMssDst4")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMssDst4_C

    subroutine ELMxxSetSnwRds_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSnwRds")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetSnwRds_C

    subroutine ELMxxGetTSoisnoSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetTSoisnoSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetTSoisnoSno_C

    subroutine ELMxxGetH2osoiLiqSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetH2osoiLiqSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetH2osoiLiqSno_C

    subroutine ELMxxGetH2osoiIceSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetH2osoiIceSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetH2osoiIceSno_C

    subroutine ELMxxGetDzSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetDzSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetDzSno_C

    subroutine ELMxxGetSnwRds_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetSnwRds")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetSnwRds_C

    subroutine ELMxxGetMssBcphi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssBcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssBcphi_C

    subroutine ELMxxGetMssBcpho_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssBcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssBcpho_C

    subroutine ELMxxGetMssOcphi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssOcphi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssOcphi_C

    subroutine ELMxxGetMssOcpho_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssOcpho")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssOcpho_C

    subroutine ELMxxGetMssDst1_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssDst1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssDst1_C

    subroutine ELMxxGetMssDst2_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssDst2")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssDst2_C

    subroutine ELMxxGetMssDst3_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssDst3")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssDst3_C

    subroutine ELMxxGetMssDst4_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetMssDst4")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetMssDst4_C

    subroutine ELMxxSetTSoisnoSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTSoisnoSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTSoisnoSno_C

    subroutine ELMxxSetH2osoiLiqSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiLiqSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiLiqSno_C

    subroutine ELMxxSetH2osoiIceSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiIceSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiIceSno_C

    subroutine ELMxxSetDzSno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetDzSno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetDzSno_C

    subroutine ELMxxSetQflxSnofrzLyr_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetQflxSnofrzLyr")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetQflxSnofrzLyr_C

    subroutine ELMxxSetSnicarOptics_C(elm, a1, a2, a3, a4, a5, a6, status) &
        bind(C, name="ELMxxSetSnicarOptics")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: a1, a2, a3, a4, a5, a6
      integer(c_int)     :: status
    end subroutine ELMxxSetSnicarOptics_C

    subroutine ELMxxSetSnowAgeTables_C(elm, tau, kappa, drdt0, status) &
        bind(C, name="ELMxxSetSnowAgeTables")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: tau, kappa, drdt0
      integer(c_int)     :: status
    end subroutine ELMxxSetSnowAgeTables_C

    subroutine ELMxxSnowAgeGrainNatural_C(elm, status) &
        bind(C, name="ELMxxSnowAgeGrainNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxSnowAgeGrainNatural_C

    subroutine ELMxxSetFlxAbsdv_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsdv")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsdv_C

    subroutine ELMxxSetFlxAbsdn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsdn")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsdn_C

    subroutine ELMxxSetFlxAbsiv_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsiv")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsiv_C

    subroutine ELMxxSetFlxAbsin_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsin")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsin_C

    ! --- Patch-level setters (1-D integer) ---

    subroutine ELMxxSetPatchColumn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPatchColumn")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPatchColumn_C

    ! --- Patch-level setters (2-D real) ---

    subroutine ELMxxSetForcSolad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetForcSolad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetForcSolad_C

    subroutine ELMxxSetForcSolai_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetForcSolai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetForcSolai_C

    subroutine ELMxxSetAlbd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbd_C

    subroutine ELMxxSetAlbi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbi_C

    subroutine ELMxxSetFabd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFabd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFabd_C

    subroutine ELMxxSetFabi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFabi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFabi_C

    subroutine ELMxxSetFtdd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFtdd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFtdd_C

    subroutine ELMxxSetFtid_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFtid")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFtid_C

    subroutine ELMxxSetFtii_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFtii")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFtii_C

    ! --- Patch-level setters (1-D real) ---

    subroutine ELMxxSetElai_C(elm, values, length, status) &
        bind(C, name="ELMxxSetElai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetElai_C

    subroutine ELMxxSetFsun_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFsun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFsun_C

    ! --- Physics ---

    subroutine ELMxxComputeSurfaceRadiation_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceRadiation")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSurfaceRadiation_C

    ! --- Getters (1-D real) ---

    subroutine ELMxxGetFsa_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsa")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsa_C

    subroutine ELMxxGetFsr_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsr_C

    subroutine ELMxxGetSabv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabv_C

    subroutine ELMxxGetSabg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabg_C

    subroutine ELMxxGetParveg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetParveg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetParveg_C

    ! --- Urban landunit setters (1-D real) ---

    subroutine ELMxxSetUrbanCanyonHWR_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanCanyonHWR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanCanyonHWR_C

    subroutine ELMxxSetUrbanWtRoadPerv_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanWtRoadPerv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanWtRoadPerv_C

    subroutine ELMxxSetUrbanViewFactorSR_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorSR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorSR_C

    subroutine ELMxxSetUrbanViewFactorSW_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorSW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorSW_C

    subroutine ELMxxSetUrbanViewFactorWR_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorWR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorWR_C

    subroutine ELMxxSetUrbanViewFactorRW_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorRW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorRW_C

    subroutine ELMxxSetUrbanViewFactorWW_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorWW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorWW_C

    subroutine ELMxxSetUrbanEmissivityRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityRoof_C

    subroutine ELMxxSetUrbanEmissivityWall_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityWall_C

    subroutine ELMxxSetUrbanEmissivityImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityImpRoad_C

    subroutine ELMxxSetUrbanEmissivityPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityPerRoad_C

    subroutine ELMxxSetUrbanTempRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempRoof_C

    subroutine ELMxxSetUrbanTempSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempSunWall_C

    subroutine ELMxxSetUrbanTempShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempShadeWall_C

    subroutine ELMxxSetUrbanTempImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempImpRoad_C

    subroutine ELMxxSetUrbanTempPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempPerRoad_C

    subroutine ELMxxSetUrbanForcLwDown_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcLwDown")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcLwDown_C

    subroutine ELMxxSetUrbanFracSnoRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFracSnoRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFracSnoRoof_C

    subroutine ELMxxSetUrbanFracSnoImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFracSnoImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFracSnoImpRoad_C

    subroutine ELMxxSetUrbanFracSnoPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFracSnoPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFracSnoPerRoad_C

    ! --- Urban landunit setters (2-D real) ---

    subroutine ELMxxSetUrbanForcSolad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanForcSolad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanForcSolad_C

    subroutine ELMxxSetUrbanForcSolai_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanForcSolai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanForcSolai_C

    subroutine ELMxxSetUrbanSabsDirRoof_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirRoof")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirRoof_C

    subroutine ELMxxSetUrbanSabsDifRoof_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifRoof")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifRoof_C

    subroutine ELMxxSetUrbanSabsDirSunWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirSunWall_C

    subroutine ELMxxSetUrbanSabsDifSunWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifSunWall_C

    subroutine ELMxxSetUrbanSabsDirShadeWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirShadeWall_C

    subroutine ELMxxSetUrbanSabsDifShadeWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifShadeWall_C

    subroutine ELMxxSetUrbanSabsDirImpRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirImpRoad_C

    subroutine ELMxxSetUrbanSabsDifImpRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifImpRoad_C

    subroutine ELMxxSetUrbanSabsDirPerRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirPerRoad_C

    subroutine ELMxxSetUrbanSabsDifPerRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifPerRoad_C

    ! --- Urban landunit getters (1-D real) ---

    subroutine ELMxxGetUrbanNetLwRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwRoof_C

    subroutine ELMxxGetUrbanNetLwSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwSunWall_C

    subroutine ELMxxGetUrbanNetLwShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwShadeWall_C

    subroutine ELMxxGetUrbanNetLwImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwImpRoad_C

    subroutine ELMxxGetUrbanNetLwPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwPerRoad_C

    subroutine ELMxxGetUrbanUpLwRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwRoof_C

    subroutine ELMxxGetUrbanUpLwSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwSunWall_C

    subroutine ELMxxGetUrbanUpLwShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwShadeWall_C

    subroutine ELMxxGetUrbanUpLwImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwImpRoad_C

    subroutine ELMxxGetUrbanUpLwPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwPerRoad_C

    subroutine ELMxxGetUrbanSabgRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgRoof_C

    subroutine ELMxxGetUrbanSabgSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgSunWall_C

    subroutine ELMxxGetUrbanSabgShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgShadeWall_C

    subroutine ELMxxGetUrbanSabgImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgImpRoad_C

    subroutine ELMxxGetUrbanSabgPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgPerRoad_C

    subroutine ELMxxGetUrbanFsaRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaRoof_C

    subroutine ELMxxGetUrbanFsaSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaSunWall_C

    subroutine ELMxxGetUrbanFsaShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaShadeWall_C

    subroutine ELMxxGetUrbanFsaImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaImpRoad_C

    subroutine ELMxxGetUrbanFsaPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaPerRoad_C

    subroutine ELMxxGetUrbanFsaURoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaURoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaURoof_C

    subroutine ELMxxGetUrbanFsaUSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUSunWall_C

    subroutine ELMxxGetUrbanFsaUShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUShadeWall_C

    subroutine ELMxxGetUrbanFsaUImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUImpRoad_C

    subroutine ELMxxGetUrbanFsaUPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUPerRoad_C

    ! --- Urban Physics ---

    subroutine ELMxxComputeUrbanRadiation_C(elm, status) &
        bind(C, name="ELMxxComputeUrbanRadiation")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeUrbanRadiation_C

    ! ==================================================================
    !  CanopyHydrology — column-level setters (1-D real)
    ! ==================================================================

    subroutine ELMxxSetH2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2osno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2osno_C

    subroutine ELMxxSetIntSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetIntSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetIntSnow_C

    subroutine ELMxxSetFracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracSnoEff")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracSnoEff_C

    subroutine ELMxxSetH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2osfc_C

    subroutine ELMxxSetMicroSigma_C(elm, values, length, status) &
        bind(C, name="ELMxxSetMicroSigma")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetMicroSigma_C

    subroutine ELMxxSetNMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetNMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetNMelt_C

    subroutine ELMxxSetTGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTGrnd_C

    subroutine ELMxxSetQflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxSnowMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxSnowMelt_C

    subroutine ELMxxSetForcTCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcTCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcTCol_C

    ! CanopyHydrology — column-level setters (1-D integer)

    subroutine ELMxxSetDoCapsnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDoCapsnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDoCapsnow_C

    ! CanopyHydrology — patch-level setters (1-D real)

    subroutine ELMxxSetEsai_C(elm, values, length, status) &
        bind(C, name="ELMxxSetEsai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetEsai_C

    subroutine ELMxxSetDewmx_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDewmx")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDewmx_C

    subroutine ELMxxSetH2ocan_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2ocan")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2ocan_C

    subroutine ELMxxSetForcRain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcRain")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcRain_C

    subroutine ELMxxSetForcSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcSnow_C

    subroutine ELMxxSetForcT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcT_C

    subroutine ELMxxSetWtcol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetWtcol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetWtcol_C

    ! CanopyHydrology — patch-level setters (1-D integer)

    subroutine ELMxxSetFracVegNosno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracVegNosno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracVegNosno_C

    subroutine ELMxxSetPatchItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPatchItype")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPatchItype_C

    ! ==================================================================
    !  CanopyHydrology — column-level getters (1-D real)
    ! ==================================================================

    subroutine ELMxxGetH2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxGetH2osno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetH2osno_C

    subroutine ELMxxGetSnowDepth_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSnowDepth")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSnowDepth_C

    subroutine ELMxxGetIntSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetIntSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetIntSnow_C

    subroutine ELMxxGetQflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSnowMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSnowMelt_C

    subroutine ELMxxGetFracSno_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFracSno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFracSno_C

    subroutine ELMxxGetFracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFracSnoEff")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFracSnoEff_C

    subroutine ELMxxGetFracH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFracH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFracH2osfc_C

    subroutine ELMxxGetH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetH2osfc_C

    subroutine ELMxxGetQflxRainGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxRainGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxRainGrnd_C

    subroutine ELMxxGetQflxSnowGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSnowGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSnowGrnd_C

    ! CanopyHydrology — column-level getters (1-D integer)

    subroutine ELMxxGetSnl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSnl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSnl_C

    ! ==================================================================
    !  CanopyHydrology — patch-level getters (1-D real)
    ! ==================================================================

    subroutine ELMxxGetH2ocan_C(elm, values, length, status) &
        bind(C, name="ELMxxGetH2ocan")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetH2ocan_C

    subroutine ELMxxGetQflxPrecIntr_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxPrecIntr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxPrecIntr_C

    subroutine ELMxxGetQflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxPrecGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxPrecGrnd_C

    subroutine ELMxxGetQflxRainGrndPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxRainGrndPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxRainGrndPatch_C

    subroutine ELMxxGetQflxSnowGrndPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSnowGrndPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSnowGrndPatch_C

    subroutine ELMxxGetFwet_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFwet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFwet_C

    subroutine ELMxxGetFdry_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFdry")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFdry_C

    ! ==================================================================
    !  CanopyHydrology — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopyHydrology_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeCanopyHydrology")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeCanopyHydrology_C

    ! ==================================================================
    !  CanopySunShadeFractions — Setters (patch-level inputs)
    ! ==================================================================

    subroutine ELMxxSetTlaiZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTlaiZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTlaiZ_C

    subroutine ELMxxSetFsunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFsunZ_C

    subroutine ELMxxSetFabdSunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabdSunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabdSunZ_C

    subroutine ELMxxSetFabdShaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabdShaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabdShaZ_C

    subroutine ELMxxSetFabiSunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabiSunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabiSunZ_C

    subroutine ELMxxSetFabiShaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabiShaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabiShaZ_C

    subroutine ELMxxSetNrad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetNrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetNrad_C

    ! ==================================================================
    !  CanopySunShadeFractions — Getters (patch-level outputs)
    ! ==================================================================

    subroutine ELMxxGetParsunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetParsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetParsunZ_C

    subroutine ELMxxGetParshaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetParshaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetParshaZ_C

    subroutine ELMxxGetLaisunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaisunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaisunZ_C

    subroutine ELMxxGetLaishaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaishaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaishaZ_C

    subroutine ELMxxGetLaisun_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaisun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaisun_C

    subroutine ELMxxGetLaisha_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaisha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaisha_C

    ! ==================================================================
    !  CanopySunShadeFractions — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopySunShadeFractions_C(elm, status) &
        bind(C, name="ELMxxComputeCanopySunShadeFractions")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeCanopySunShadeFractions_C

    ! ==================================================================
    !  CanopyTemperature — Column-level setters
    ! ==================================================================

    subroutine ELMxxSetTH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTH2osfc_C

    subroutine ELMxxSetTSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTSoisno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTSoisno_C

    subroutine ELMxxSetH2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiLiq")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiLiq_C

    subroutine ELMxxSetH2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiIce")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiIce_C

    subroutine ELMxxSetDz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetDz")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetDz_C

    subroutine ELMxxSetWatsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetWatsat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetWatsat_C

    subroutine ELMxxSetWatfc_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetWatfc")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetWatfc_C

    subroutine ELMxxSetSucsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSucsat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetSucsat_C

    subroutine ELMxxSetBsw_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetBsw")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetBsw_C

    subroutine ELMxxSetSmpmin_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSmpmin")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSmpmin_C

    subroutine ELMxxSetForcPbotCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcPbotCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcPbotCol_C

    subroutine ELMxxSetForcQCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcQCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcQCol_C

    subroutine ELMxxSetForcThCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcThCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcThCol_C

    ! ==================================================================
    !  CanopyTemperature — Patch-level setters
    ! ==================================================================

    subroutine ELMxxSetHtop_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHtop")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHtop_C

    subroutine ELMxxSetForcHgtPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcHgtPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcHgtPatch_C

    ! ==================================================================
    !  CanopyTemperature — PFT parameter setters
    ! ==================================================================

    subroutine ELMxxSetZ0mrPft_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZ0mrPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZ0mrPft_C

    subroutine ELMxxSetDisplarPft_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDisplarPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDisplarPft_C

    ! ==================================================================
    !  CanopyTemperature — Column-level getters
    ! ==================================================================

    subroutine ELMxxGetTGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTGrnd_C

    subroutine ELMxxGetEmg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEmg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEmg_C

    subroutine ELMxxGetHtvp_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHtvp")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHtvp_C

    subroutine ELMxxGetZii_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZii")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZii_C

    subroutine ELMxxGetZ0mg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0mg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0mg_C

    subroutine ELMxxGetZ0hg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0hg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0hg_C

    subroutine ELMxxGetZ0qg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0qg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0qg_C

    subroutine ELMxxGetQg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQg_C

    subroutine ELMxxGetQgSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQgSnow_C

    subroutine ELMxxGetQgSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQgSoil_C

    subroutine ELMxxGetQgH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQgH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQgH2osfc_C

    subroutine ELMxxGetDqgdT_C(elm, values, length, status) &
        bind(C, name="ELMxxGetDqgdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetDqgdT_C

    subroutine ELMxxGetSoilalpha_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSoilalpha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSoilalpha_C

    subroutine ELMxxGetSoilbeta_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSoilbeta")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSoilbeta_C

    subroutine ELMxxGetTSsbef_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetTSsbef")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetTSsbef_C

    subroutine ELMxxGetTH2osfcBef_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTH2osfcBef")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTH2osfcBef_C

    subroutine ELMxxGetThv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetThv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetThv_C

    ! ==================================================================
    !  CanopyTemperature — Patch-level getters
    ! ==================================================================

    subroutine ELMxxGetEmv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEmv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEmv_C

    subroutine ELMxxGetThm_C(elm, values, length, status) &
        bind(C, name="ELMxxGetThm")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetThm_C

    subroutine ELMxxGetZ0m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0m_C

    subroutine ELMxxGetZ0mv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0mv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0mv_C

    subroutine ELMxxGetZ0hv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0hv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0hv_C

    subroutine ELMxxGetZ0qv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0qv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0qv_C

    subroutine ELMxxGetDispla_C(elm, values, length, status) &
        bind(C, name="ELMxxGetDispla")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetDispla_C

    subroutine ELMxxGetForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcHgtUPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcHgtUPatch_C

    subroutine ELMxxGetForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcHgtTPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcHgtTPatch_C

    subroutine ELMxxGetForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcHgtQPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcHgtQPatch_C

    subroutine ELMxxGetEflxShTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShTot_C

    subroutine ELMxxGetEflxLhTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxLhTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxLhTot_C

    subroutine ELMxxGetCgrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetCgrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetCgrnd_C

    subroutine ELMxxGetCgrnds_C(elm, values, length, status) &
        bind(C, name="ELMxxGetCgrnds")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetCgrnds_C

    subroutine ELMxxGetCgrndl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetCgrndl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetCgrndl_C

    subroutine ELMxxGetQflxEvapTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapTot_C

    subroutine ELMxxGetQflxEvapVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapVeg_C

    subroutine ELMxxSetQflxTranVegCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxTranVegCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxTranVegCol_C

    subroutine ELMxxGetQflxTranVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxTranVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxTranVeg_C

    subroutine ELMxxGetEflxShVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShVeg_C

    ! ==================================================================
    !  CanopyTemperature — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopyTemperature_C(elm, status) &
        bind(C, name="ELMxxComputeCanopyTemperature")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeCanopyTemperature_C

    ! ==================================================================
    !  CanopyTemperature → BareGroundFluxes bridge setters
    ! ==================================================================

    subroutine ELMxxSetThv_C(elm, values, length, status) &
        bind(C, name="ELMxxSetThv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetThv_C

    subroutine ELMxxSetZii_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZii")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZii_C

    subroutine ELMxxSetEmg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetEmg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetEmg_C

    subroutine ELMxxSetHtvp_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHtvp")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHtvp_C

    subroutine ELMxxSetZ0mg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZ0mg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZ0mg_C

    subroutine ELMxxSetZ0hg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZ0hg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZ0hg_C

    subroutine ELMxxSetZ0qg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZ0qg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZ0qg_C

    subroutine ELMxxSetQg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQg_C

    subroutine ELMxxSetQgSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQgSnow_C

    subroutine ELMxxSetQgSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQgSoil_C

    subroutine ELMxxSetQgH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQgH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQgH2osfc_C

    subroutine ELMxxSetDqgdT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDqgdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDqgdT_C

    subroutine ELMxxSetSoilbeta_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSoilbeta")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSoilbeta_C

    subroutine ELMxxSetThm_C(elm, values, length, status) &
        bind(C, name="ELMxxSetThm")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetThm_C

    subroutine ELMxxSetForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcHgtUPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcHgtUPatch_C

    subroutine ELMxxSetForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcHgtTPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcHgtTPatch_C

    subroutine ELMxxSetForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcHgtQPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcHgtQPatch_C

    subroutine ELMxxSetFracH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracH2osfc_C

    ! ==================================================================
    !  BareGroundFluxes — Setters
    ! ==================================================================

    subroutine ELMxxSetForcUCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcUCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcUCol_C

    subroutine ELMxxSetForcVCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcVCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcVCol_C

    subroutine ELMxxSetForcRhoCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcRhoCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcRhoCol_C

    subroutine ELMxxSetUgustCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUgustCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUgustCol_C

    ! ==================================================================
    !  BareGroundFluxes — Getters
    ! ==================================================================

    subroutine ELMxxGetRam1_C(elm, values, length, status) &
        bind(C, name="ELMxxGetRam1")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetRam1_C

    subroutine ELMxxGetTaux_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTaux")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTaux_C

    subroutine ELMxxGetTauy_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTauy")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTauy_C

    subroutine ELMxxGetEflxShGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShGrnd_C

    subroutine ELMxxGetEflxShSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShSnow_C

    subroutine ELMxxGetEflxShSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShSoil_C

    subroutine ELMxxGetEflxShH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShH2osfc_C

    subroutine ELMxxGetQflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapSoi")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapSoi_C

    subroutine ELMxxGetQflxEvSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvSnow_C

    subroutine ELMxxGetQflxSubSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSubSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSubSnow_C

    subroutine ELMxxGetQflxDewSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxDewSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxDewSnow_C

    subroutine ELMxxGetQflxDewSnowCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxDewSnowCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxDewSnowCol_C

    subroutine ELMxxGetQflxEvSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvSoil_C

    subroutine ELMxxGetQflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvH2osfc_C

    subroutine ELMxxGetDlrad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetDlrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetDlrad_C

    subroutine ELMxxGetUlrad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUlrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUlrad_C

    subroutine ELMxxGetTRef2m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTRef2m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTRef2m_C

    subroutine ELMxxGetTRef2mR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTRef2mR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTRef2mR_C

    subroutine ELMxxGetQRef2m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQRef2m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQRef2m_C

    subroutine ELMxxGetRhRef2m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetRhRef2m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetRhRef2m_C

    subroutine ELMxxGetRhRef2mR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetRhRef2mR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetRhRef2mR_C

    ! ==================================================================
    !  BareGroundFluxes — Physics
    ! ==================================================================

    subroutine ELMxxComputeBareGroundFluxes_C(elm, status) &
        bind(C, name="ELMxxComputeBareGroundFluxes")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeBareGroundFluxes_C

    ! ==================================================================
    !  CanopyFluxes — Setters
    ! ==================================================================

    subroutine ELMxxSetLaisun_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLaisun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLaisun_C

    subroutine ELMxxSetLaisha_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLaisha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLaisha_C

    subroutine ELMxxSetFwet_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFwet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFwet_C

    subroutine ELMxxSetFdry_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFdry")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFdry_C

    subroutine ELMxxSetSabv_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSabv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSabv_C

    subroutine ELMxxSetEmv_C(elm, values, length, status) &
        bind(C, name="ELMxxSetEmv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetEmv_C

    subroutine ELMxxSetTVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTVeg_C

    subroutine ELMxxSetBtran_C(elm, values, length, status) &
        bind(C, name="ELMxxSetBtran")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetBtran_C

    subroutine ELMxxSetDleaf_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDleaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDleaf_C

    subroutine ELMxxSetWoody_C(elm, values, length, status) &
        bind(C, name="ELMxxSetWoody")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetWoody_C


    subroutine ELMxxSetParsunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetParsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetParsunZ_C

    subroutine ELMxxSetParshaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetParshaZ")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetParshaZ_C

    subroutine ELMxxSetDaylFactor_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDaylFactor")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetDaylFactor_C

    subroutine ELMxxSetT10_C(elm, values, length, status) &
        bind(C, name="ELMxxSetT10")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetT10_C

    subroutine ELMxxSetOair_C(elm, values, length, status) &
        bind(C, name="ELMxxSetOair")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetOair_C

    subroutine ELMxxSetCair_C(elm, values, length, status) &
        bind(C, name="ELMxxSetCair")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetCair_C

    subroutine ELMxxSetVcmaxcintSun_C(elm, values, length, status) &
        bind(C, name="ELMxxSetVcmaxcintSun")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetVcmaxcintSun_C

    subroutine ELMxxSetVcmaxcintSha_C(elm, values, length, status) &
        bind(C, name="ELMxxSetVcmaxcintSha")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetVcmaxcintSha_C

    subroutine ELMxxSetPhotoUniform_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPhotoUniform")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int), value :: length
      integer(c_int)     :: status
    end subroutine ELMxxSetPhotoUniform_C

    subroutine ELMxxSetPhotoPftParams_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetPhotoPftParams")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetPhotoPftParams_C

    subroutine ELMxxSetUsePhotosynthesis_C(elm, enable, status) &
        bind(C, name="ELMxxSetUsePhotosynthesis")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int), value :: enable
      integer(c_int)     :: status
    end subroutine ELMxxSetUsePhotosynthesis_C

    subroutine ELMxxSetRssunIter_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRssunIter")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetRssunIter_C

    subroutine ELMxxSetRsshaIter_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRsshaIter")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetRsshaIter_C

    subroutine ELMxxSetForcLwradCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcLwradCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcLwradCol_C

    ! ==================================================================
    !  CanopyFluxes — Getters
    ! ==================================================================

    subroutine ELMxxGetTVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTVeg_C

    subroutine ELMxxGetBtran_C(elm, values, length, status) &
        bind(C, name="ELMxxGetBtran")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetBtran_C

    subroutine ELMxxGetAlbgrd_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetAlbgrd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetAlbgrd_C

    subroutine ELMxxGetAlbgri_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetAlbgri")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetAlbgri_C

    subroutine ELMxxGetAlbsod_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetAlbsod")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetAlbsod_C

    subroutine ELMxxGetAlbsoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetAlbsoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetAlbsoi_C

    subroutine ELMxxGetAlbd_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetAlbd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetAlbd_C

    subroutine ELMxxGetAlbi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetAlbi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetAlbi_C

    subroutine ELMxxGetElai_C(elm, values, length, status) &
        bind(C, name="ELMxxGetElai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetElai_C

    subroutine ELMxxComputeSatellitePhenologyNatural_C(elm, m1, m2, w1, w2, status) &
        bind(C, name="ELMxxComputeSatellitePhenologyNatural")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int), value :: m1, m2
      real(c_double), value :: w1, w2
      integer(c_int)        :: status
    end subroutine ELMxxComputeSatellitePhenologyNatural_C

    subroutine ELMxxSetPhenActive_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPhenActive")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPhenActive_C

    subroutine ELMxxSetMonthlyLai_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMonthlyLai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMonthlyLai_C

    subroutine ELMxxSetMonthlySai_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMonthlySai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMonthlySai_C

    subroutine ELMxxSetMonthlyHtop_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMonthlyHtop")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMonthlyHtop_C

    subroutine ELMxxSetMonthlyHbot_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetMonthlyHbot")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetMonthlyHbot_C

    subroutine ELMxxComputePhotosynForcingNatural_C(elm, nstep, t10_period, &
                                                   declin, co2_ppmv, status) &
        bind(C, name="ELMxxComputePhotosynForcingNatural")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int), value :: nstep, t10_period
      real(c_double), value :: declin, co2_ppmv
      integer(c_int)        :: status
    end subroutine ELMxxComputePhotosynForcingNatural_C

    subroutine ELMxxSetLatRad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLatRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLatRad_C

    subroutine ELMxxSetMaxDayl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetMaxDayl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetMaxDayl_C

    subroutine ELMxxComputeSurfaceAlbedoNatural_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceAlbedoNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSurfaceAlbedoNatural_C

    subroutine ELMxxSetCoszen_C(elm, values, length, status) &
        bind(C, name="ELMxxSetCoszen")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetCoszen_C

    subroutine ELMxxComputeSnowWater_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeSnowWater")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeSnowWater_C

    subroutine ELMxxComputeSnowCompaction_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeSnowCompaction")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeSnowCompaction_C

    subroutine ELMxxComputeSnowLayers_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeSnowLayers")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeSnowLayers_C

    subroutine ELMxxUpdateGroundTemperatureNatural_C(elm, status) &
        bind(C, name="ELMxxUpdateGroundTemperatureNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxUpdateGroundTemperatureNatural_C

    subroutine ELMxxGetSweOld_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetSweOld")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetSweOld_C

    subroutine ELMxxGetImeltReal_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetImeltReal")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetImeltReal_C

    subroutine ELMxxGetForcRhoCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcRhoCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcRhoCol_C

    subroutine ELMxxGetQflxEvapGrndCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapGrndCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapGrndCol_C

    subroutine ELMxxGetQflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapGrnd_C

    subroutine ELMxxGetHsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHsSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHsSoil_C

    subroutine ELMxxGetHsTopSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHsTopSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHsTopSnow_C

    subroutine ELMxxGetHsH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHsH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHsH2osfc_C

    subroutine ELMxxGetDhsdT_C(elm, values, length, status) &
        bind(C, name="ELMxxGetDhsdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetDhsdT_C

    subroutine ELMxxSetCellLatRad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetCellLatRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetCellLatRad_C

    subroutine ELMxxSetCellLonRad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetCellLonRad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetCellLonRad_C

    subroutine ELMxxComputeForcingDerived_C(elm, jday, declin, &
                                                  compute_rho, status) &
        bind(C, name="ELMxxComputeForcingDerived")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: jday, declin
      integer(c_int), value :: compute_rho
      integer(c_int)        :: status
    end subroutine ELMxxComputeForcingDerived_C

    subroutine ELMxxAllocateCells_C(elm, numCells, status) &
        bind(C, name="ELMxxAllocateCells")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCells
      integer(c_int)        :: status
    end subroutine ELMxxAllocateCells_C

    subroutine ELMxxGatherNaturalForcing_C(elm, status) &
        bind(C, name="ELMxxGatherNaturalForcing")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxGatherNaturalForcing_C

    subroutine ELMxxGatherNaturalStatics_C(elm, status) &
        bind(C, name="ELMxxGatherNaturalStatics")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxGatherNaturalStatics_C

    subroutine ELMxxSetSoilColor_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSoilColor")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSoilColor_C

    subroutine ELMxxSetXl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetXl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetXl_C

    subroutine ELMxxSetRhol_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRhol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetRhol_C

    subroutine ELMxxSetRhos_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRhos")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetRhos_C

    subroutine ELMxxSetTaul_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTaul")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetTaul_C

    subroutine ELMxxSetTaus_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTaus")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetTaus_C

    subroutine ELMxxComputeGroundHeatFluxAndDerivNatural_C(elm, status) &
        bind(C, name="ELMxxComputeGroundHeatFluxAndDerivNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeGroundHeatFluxAndDerivNatural_C

    subroutine ELMxxSetGroundHeatFluxSb_C(elm, value, status) &
        bind(C, name="ELMxxSetGroundHeatFluxSb")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: value
      integer(c_int)        :: status
    end subroutine ELMxxSetGroundHeatFluxSb_C

    subroutine ELMxxComputeSoilMoistStressNatural_C(elm, status) &
        bind(C, name="ELMxxComputeSoilMoistStressNatural")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSoilMoistStressNatural_C

    subroutine ELMxxSetRootfr_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRootfr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetRootfr_C

    subroutine ELMxxSetSmpsc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSmpsc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSmpsc_C

    subroutine ELMxxSetSmpso_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSmpso")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSmpso_C

    subroutine ELMxxSetRootStressTcStress_C(elm, value, status) &
        bind(C, name="ELMxxSetRootStressTcStress")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: value
      integer(c_int)         :: status
    end subroutine ELMxxSetRootStressTcStress_C

    subroutine ELMxxSetRootrPatch_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRootrPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetRootrPatch_C

    subroutine ELMxxGetQflxInflCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxInflCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxInflCol_C

    subroutine ELMxxGetQflxTopSoilCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxTopSoilCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxTopSoilCol_C

    subroutine ELMxxGetFsat_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsat")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsat_C

    subroutine ELMxxGetFcov_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFcov")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFcov_C

    subroutine ELMxxGetZwt_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZwt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZwt_C

    subroutine ELMxxGetWtfact_C(elm, values, length, status) &
        bind(C, name="ELMxxGetWtfact")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetWtfact_C

    subroutine ELMxxGetEffPorosity_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetEffPorosity")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetEffPorosity_C

    subroutine ELMxxGetFracice_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetFracice")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetFracice_C

    subroutine ELMxxGetQflxSurfCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSurfCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSurfCol_C

    subroutine ELMxxGetQflxDrainCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxDrainCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxDrainCol_C

    subroutine ELMxxGetRb1_C(elm, values, length, status) &
        bind(C, name="ELMxxGetRb1")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetRb1_C

    subroutine ELMxxGetUstar_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUstar")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUstar_C

    subroutine ELMxxGetObu_C(elm, values, length, status) &
        bind(C, name="ELMxxGetObu")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetObu_C

    subroutine ELMxxGetUmPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUmPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUmPatch_C

    subroutine ELMxxGetRssun_C(elm, values, length, status) &
        bind(C, name="ELMxxGetRssun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetRssun_C

    subroutine ELMxxGetRssha_C(elm, values, length, status) &
        bind(C, name="ELMxxGetRssha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetRssha_C

    ! ==================================================================
    !  CanopyFluxes — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopyFluxes_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeCanopyFluxes")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value       :: elm
      real(c_double), value    :: dtime
      integer(c_int)           :: status
    end subroutine ELMxxComputeCanopyFluxes_C

    ! ==================================================================
    !  UrbanFluxes — Setters
    ! ==================================================================

    subroutine ELMxxSetUrbanForcT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcT_C

    subroutine ELMxxSetUrbanForcTh_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcTh")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcTh_C

    subroutine ELMxxSetUrbanForcQ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcQ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcQ_C

    subroutine ELMxxSetUrbanForcPbot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcPbot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcPbot_C

    subroutine ELMxxSetUrbanForcRho_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcRho")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcRho_C

    subroutine ELMxxSetUrbanForcU_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcU")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcU_C

    subroutine ELMxxSetUrbanForcV_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcV")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcV_C

    subroutine ELMxxSetUrbanForcHgtU_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcHgtU")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcHgtU_C

    subroutine ELMxxSetUrbanForcHgtT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcHgtT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcHgtT_C

    subroutine ELMxxSetUrbanZ0Town_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanZ0Town")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanZ0Town_C

    subroutine ELMxxSetUrbanZDTown_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanZDTown")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanZDTown_C

    subroutine ELMxxSetUrbanHtRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanHtRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanHtRoof_C

    subroutine ELMxxSetUrbanWtRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanWtRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanWtRoof_C

    subroutine ELMxxSetUrbanWindHgtCanyon_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanWindHgtCanyon")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanWindHgtCanyon_C

    subroutine ELMxxSetUrbanFwetRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFwetRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFwetRoof_C

    subroutine ELMxxSetUrbanFwetImproad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFwetImproad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFwetImproad_C

    subroutine ELMxxSetUrbanTaf_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTaf_C

    subroutine ELMxxSetUrbanQaf_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanQaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanQaf_C

    ! ==================================================================
    !  UrbanFluxes — Getters
    ! ==================================================================

    subroutine ELMxxGetUrbanTaf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanTaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanTaf_C

    subroutine ELMxxGetUrbanQaf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanQaf")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanQaf_C

    subroutine ELMxxGetUrbanUstar_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUstar")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUstar_C

    subroutine ELMxxGetUrbanCgrndsRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanCgrndsRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanCgrndsRoof_C

    subroutine ELMxxGetUrbanCgrndlRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanCgrndlRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanCgrndlRoof_C

    subroutine ELMxxGetUrbanCgrndsSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanCgrndsSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanCgrndsSunWall_C

    subroutine ELMxxGetUrbanCgrndsShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanCgrndsShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanCgrndsShadeWall_C

    subroutine ELMxxGetUrbanCgrndsImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanCgrndsImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanCgrndsImpRoad_C

    subroutine ELMxxGetUrbanCgrndsPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanCgrndsPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanCgrndsPerRoad_C

    subroutine ELMxxGetUrbanEflxShGrndRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanEflxShGrndRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanEflxShGrndRoof_C

    subroutine ELMxxGetUrbanEflxShGrndSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanEflxShGrndSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanEflxShGrndSunWall_C

    subroutine ELMxxGetUrbanEflxShGrndShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanEflxShGrndShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanEflxShGrndShadeWall_C

    subroutine ELMxxGetUrbanEflxShGrndImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanEflxShGrndImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanEflxShGrndImpRoad_C

    subroutine ELMxxGetUrbanEflxShGrndPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanEflxShGrndPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanEflxShGrndPerRoad_C

    subroutine ELMxxGetUrbanQflxEvapSoilRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanQflxEvapSoilRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanQflxEvapSoilRoof_C

    subroutine ELMxxGetUrbanQflxEvapSoilPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanQflxEvapSoilPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanQflxEvapSoilPerRoad_C

    subroutine ELMxxGetUrbanQflxTranEvapPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanQflxTranEvapPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanQflxTranEvapPerRoad_C

    ! ==================================================================
    !  UrbanFluxes — Physics
    ! ==================================================================

    subroutine ELMxxComputeUrbanFluxes_C(elm, status) &
        bind(C, name="ELMxxComputeUrbanFluxes")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeUrbanFluxes_C

    ! ==================================================================
    !  SurfaceRadiation — Additional Getters
    ! ==================================================================

    subroutine ELMxxGetFsaR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsaR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsaR_C

    subroutine ELMxxGetFsun_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsun_C

    subroutine ELMxxGetSabgSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabgSoil_C

    subroutine ELMxxGetSabgSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabgSnow_C

    subroutine ELMxxGetSabgPen_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabgPen")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabgPen_C

    subroutine ELMxxGetSabgLyr_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetSabgLyr")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetSabgLyr_C

    subroutine ELMxxGetFsrVisD_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsrVisD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsrVisD_C

    subroutine ELMxxGetFsrVisI_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsrVisI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsrVisI_C

    subroutine ELMxxGetFsrNirD_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsrNirD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsrNirD_C

    subroutine ELMxxGetFsrNirI_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsrNirI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsrNirI_C

    subroutine ELMxxGetFsdsVisD_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsdsVisD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsdsVisD_C

    subroutine ELMxxGetFsdsVisI_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsdsVisI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsdsVisI_C

    subroutine ELMxxGetFsdsNirD_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsdsNirD")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsdsNirD_C

    subroutine ELMxxGetFsdsNirI_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsdsNirI")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsdsNirI_C

    subroutine ELMxxGetSubSurfAbsSW_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSubSurfAbsSW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSubSurfAbsSW_C


    subroutine ELMxxInitST_C(elm, numCols, dtime, status) &
        bind(C, name="ELMxxInitST")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitST_C

    subroutine ELMxxSetST_Snl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Snl_C

    subroutine ELMxxSetST_T_h2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_T_h2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_T_h2osfc_C

    subroutine ELMxxSetST_H2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_H2osno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_H2osno_C

    subroutine ELMxxSetST_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_FracSnoEff_C

    subroutine ELMxxSetST_FracH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_FracH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_FracH2osfc_C

    subroutine ELMxxSetST_H2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_H2osfc_C

    subroutine ELMxxSetST_DzH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_DzH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_DzH2osfc_C

    subroutine ELMxxSetST_Nlevbed_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_Nlevbed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Nlevbed_C

    subroutine ELMxxSetST_HsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_HsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_HsSoil_C

    subroutine ELMxxSetST_HsTopSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_HsTopSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_HsTopSnow_C

    subroutine ELMxxSetST_HsH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_HsH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_HsH2osfc_C

    subroutine ELMxxSetST_DhsdT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_DhsdT")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_DhsdT_C

    subroutine ELMxxSetST_EflxBot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_EflxBot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_EflxBot_C

    subroutine ELMxxSetST_ColItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_ColItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_ColItype_C

    subroutine ELMxxSetST_ColIsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_ColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_ColIsSoil_C

    subroutine ELMxxSetST_ColIsCrop_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_ColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_ColIsCrop_C

    subroutine ELMxxSetST_LunItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetST_LunItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetST_LunItype_C

    subroutine ELMxxSetST_Dz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Dz_C

    subroutine ELMxxSetST_Z_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Z")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Z_C

    subroutine ELMxxSetST_Zi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Zi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Zi_C

    subroutine ELMxxSetST_TSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_TSoisno_C

    subroutine ELMxxSetST_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_H2osoiLiq_C

    subroutine ELMxxSetST_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_H2osoiIce_C

    subroutine ELMxxSetST_Watsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Watsat_C

    subroutine ELMxxSetST_Tkmg_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Tkmg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Tkmg_C

    subroutine ELMxxSetST_Tkdry_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Tkdry")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Tkdry_C

    subroutine ELMxxSetST_Tksatu_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Tksatu")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Tksatu_C

    subroutine ELMxxSetST_Csol_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Csol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Csol_C

    subroutine ELMxxSetST_Sucsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Sucsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Sucsat_C

    subroutine ELMxxSetST_Bsw_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_Bsw")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_Bsw_C

    subroutine ELMxxSetST_SabgLyr_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetST_SabgLyr")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetST_SabgLyr_C

    subroutine ELMxxGetST_TSoisnoOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetST_TSoisnoOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetST_TSoisnoOut_C

    subroutine ELMxxGetST_TH2osfcOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetST_TH2osfcOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetST_TH2osfcOut_C

    subroutine ELMxxGetST_H2osoiLiqOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetST_H2osoiLiqOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetST_H2osoiLiqOut_C

    subroutine ELMxxGetST_H2osoiIceOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetST_H2osoiIceOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetST_H2osoiIceOut_C

    subroutine ELMxxGetST_Xmf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetST_Xmf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetST_Xmf_C

    subroutine ELMxxGetST_TGrndOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetST_TGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetST_TGrndOut_C

    subroutine ELMxxGetST_EflxBuildingHeat_C(elm, values, length, status) &
        bind(C, name="ELMxxGetST_EflxBuildingHeat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetST_EflxBuildingHeat_C

    subroutine ELMxxGetST_FactOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetST_FactOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetST_FactOut_C

    subroutine ELMxxGetST_FnOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetST_FnOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetST_FnOut_C

    subroutine ELMxxComputeSoilTemperature_C(elm, status) &
        bind(C, name="ELMxxComputeSoilTemperature")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeSoilTemperature_C

    subroutine ELMxxInitSF_C(elm, numCols, numPatches, numLandunits, numFilterC, numFilterP, dtime, status) &
        bind(C, name="ELMxxInitSF")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numLandunits
      integer(c_int), value :: numFilterC
      integer(c_int), value :: numFilterP
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitSF_C

    subroutine ELMxxSetSF_Snl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Snl_C

    subroutine ELMxxSetSF_ColItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_ColItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_ColItype_C

    subroutine ELMxxSetSF_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_FracSnoEff_C

    subroutine ELMxxSetSF_FracSno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_FracSno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_FracSno_C

    subroutine ELMxxSetSF_FracH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_FracH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_FracH2osfc_C

    subroutine ELMxxSetSF_H2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_H2osfc_C

    subroutine ELMxxSetSF_TGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_TGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_TGrnd_C

    subroutine ELMxxSetSF_TH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_TH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_TH2osfc_C

    subroutine ELMxxSetSF_TH2osfcBef_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_TH2osfcBef")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_TH2osfcBef_C

    subroutine ELMxxSetSF_Emg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Emg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Emg_C

    subroutine ELMxxSetSF_Htvp_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Htvp")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Htvp_C

    subroutine ELMxxSetSF_Xmf_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Xmf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Xmf_C

    subroutine ELMxxSetSF_XmfH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_XmfH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_XmfH2osfc_C

    subroutine ELMxxSetSF_CH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_CH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_CH2osfc_C

    subroutine ELMxxSetSF_EflxBuildingHeat_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxBuildingHeat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxBuildingHeat_C

    subroutine ELMxxSetSF_EflxH2osfcToSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxH2osfcToSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxH2osfcToSnow_C

    subroutine ELMxxSetSF_ForcLwrad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_ForcLwrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_ForcLwrad_C

    subroutine ELMxxSetSF_DoCapsnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_DoCapsnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_DoCapsnow_C

    subroutine ELMxxSetSF_ColNpfts_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_ColNpfts")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_ColNpfts_C

    subroutine ELMxxSetSF_ColPfti_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_ColPfti")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_ColPfti_C

    subroutine ELMxxSetSF_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSF_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_H2osoiIce_C

    subroutine ELMxxSetSF_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSF_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_H2osoiLiq_C

    subroutine ELMxxSetSF_Tssbef_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSF_Tssbef")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Tssbef_C

    subroutine ELMxxSetSF_TSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSF_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_TSoisno_C

    subroutine ELMxxSetSF_Fact_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSF_Fact")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Fact_C

    subroutine ELMxxSetSF_PatchColumn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_PatchColumn_C

    subroutine ELMxxSetSF_PatchLandunit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_PatchLandunit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_PatchLandunit_C

    subroutine ELMxxSetSF_FracVegNosno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_FracVegNosno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_FracVegNosno_C

    subroutine ELMxxSetSF_PatchActive_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_PatchActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_PatchActive_C

    subroutine ELMxxSetSF_IsOnSoilCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_IsOnSoilCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_IsOnSoilCol_C

    subroutine ELMxxSetSF_IsOnCropCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_IsOnCropCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_IsOnCropCol_C

    subroutine ELMxxSetSF_Wtcol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Wtcol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Wtcol_C

    subroutine ELMxxSetSF_SabgSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_SabgSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_SabgSoil_C

    subroutine ELMxxSetSF_SabgSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_SabgSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_SabgSnow_C

    subroutine ELMxxSetSF_Sabg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Sabg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Sabg_C

    subroutine ELMxxSetSF_Dlrad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Dlrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Dlrad_C

    subroutine ELMxxSetSF_Ulrad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Ulrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Ulrad_C

    subroutine ELMxxSetSF_Cgrnds_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Cgrnds")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Cgrnds_C

    subroutine ELMxxSetSF_Cgrndl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Cgrndl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Cgrndl_C

    subroutine ELMxxSetSF_EflxShVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxShVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxShVeg_C

    subroutine ELMxxSetSF_QflxEvapVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxEvapVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxEvapVeg_C

    subroutine ELMxxSetSF_QflxTranVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxTranVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxTranVeg_C

    subroutine ELMxxSetSF_EflxWasteheat_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxWasteheat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxWasteheat_C

    subroutine ELMxxSetSF_EflxHeatFromAc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxHeatFromAc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxHeatFromAc_C

    subroutine ELMxxSetSF_EflxTraffic_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxTraffic")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxTraffic_C

    subroutine ELMxxSetSF_Urbpoi_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_Urbpoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_Urbpoi_C

    subroutine ELMxxSetSF_FilterNolakec_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_FilterNolakec")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_FilterNolakec_C

    subroutine ELMxxSetSF_FilterNolakep_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_FilterNolakep")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_FilterNolakep_C

    subroutine ELMxxSetSF_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxShGrnd_C

    subroutine ELMxxSetSF_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxEvapSoi_C

    subroutine ELMxxSetSF_QflxEvSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxEvSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxEvSnow_C

    subroutine ELMxxSetSF_QflxEvSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxEvSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxEvSoil_C

    subroutine ELMxxSetSF_QflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxEvH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxEvH2osfc_C

    subroutine ELMxxSetSF_EflxLwradOut_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxLwradOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxLwradOut_C

    subroutine ELMxxSetSF_EflxLwradNet_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxLwradNet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxLwradNet_C

    subroutine ELMxxSetSF_EflxLwradNetU_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_EflxLwradNetU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_EflxLwradNetU_C

    subroutine ELMxxSetSF_QflxSnwcpLiq_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxSnwcpLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxSnwcpLiq_C

    subroutine ELMxxSetSF_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSF_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSF_QflxSnwcpIce_C

    subroutine ELMxxGetSF_EflxShTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxShTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxShTot_C

    subroutine ELMxxGetSF_EflxShTotR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxShTotR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxShTotR_C

    subroutine ELMxxGetSF_EflxShTotU_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxShTotU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxShTotU_C

    subroutine ELMxxGetSF_EflxLhTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLhTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLhTot_C

    subroutine ELMxxGetSF_EflxLhTotR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLhTotR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLhTotR_C

    subroutine ELMxxGetSF_EflxLhTotU_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLhTotU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLhTotU_C

    subroutine ELMxxGetSF_EflxLhVege_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLhVege")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLhVege_C

    subroutine ELMxxGetSF_EflxLhVegt_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLhVegt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLhVegt_C

    subroutine ELMxxGetSF_EflxLhGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLhGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLhGrnd_C

    subroutine ELMxxGetSF_EflxSoilGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxSoilGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxSoilGrnd_C

    subroutine ELMxxGetSF_EflxSoilGrndR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxSoilGrndR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxSoilGrndR_C

    subroutine ELMxxGetSF_EflxSoilGrndU_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxSoilGrndU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxSoilGrndU_C

    subroutine ELMxxGetSF_EflxLwradNetR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLwradNetR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLwradNetR_C

    subroutine ELMxxGetSF_EflxLwradOutR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLwradOutR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLwradOutR_C

    subroutine ELMxxGetSF_EflxLwradOutU_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLwradOutU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLwradOutU_C

    subroutine ELMxxGetSF_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvapTot_C

    subroutine ELMxxGetSF_QflxEvapCan_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvapCan")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvapCan_C

    subroutine ELMxxGetSF_QflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvapGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvapGrnd_C

    subroutine ELMxxGetSF_QflxSubSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxSubSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxSubSnow_C

    subroutine ELMxxGetSF_QflxDewSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxDewSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxDewSnow_C

    subroutine ELMxxGetSF_QflxDewGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxDewGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxDewGrnd_C

    subroutine ELMxxGetSF_ErrseiPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_ErrseiPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_ErrseiPatch_C

    subroutine ELMxxGetSF_ErrseiCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_ErrseiCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_ErrseiCol_C

    subroutine ELMxxGetSF_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxShGrnd_C

    subroutine ELMxxGetSF_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvapSoi_C

    subroutine ELMxxGetSF_QflxEvSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvSnow_C

    subroutine ELMxxGetSF_QflxEvSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvSoil_C

    subroutine ELMxxGetSF_QflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxEvH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxEvH2osfc_C

    subroutine ELMxxGetSF_EflxLwradOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLwradOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLwradOut_C

    subroutine ELMxxGetSF_EflxLwradNet_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLwradNet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLwradNet_C

    subroutine ELMxxGetSF_EflxLwradNetU_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_EflxLwradNetU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_EflxLwradNetU_C

    subroutine ELMxxGetSF_QflxSnwcpLiq_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxSnwcpLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxSnwcpLiq_C

    subroutine ELMxxGetSF_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSF_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSF_QflxSnwcpIce_C

    subroutine ELMxxComputeSoilFluxes_C(elm, status) &
        bind(C, name="ELMxxComputeSoilFluxes")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeSoilFluxes_C

    subroutine ELMxxInitSRI_C(elm, numCols, numGridcells, numFilterHydro, numFilterUrban, dtime, status) &
        bind(C, name="ELMxxInitSRI")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numGridcells
      integer(c_int), value :: numFilterHydro
      integer(c_int), value :: numFilterUrban
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitSRI_C

    subroutine ELMxxSetSRI_Ctype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_Ctype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Ctype_C

    subroutine ELMxxSetSRI_ColGridcell_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_ColGridcell_C

    subroutine ELMxxSetSRI_Snl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Snl_C

    subroutine ELMxxSetSRI_Nlevbed_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_Nlevbed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Nlevbed_C

    subroutine ELMxxSetSRI_ColIsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_ColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_ColIsSoil_C

    subroutine ELMxxSetSRI_ColIsCrop_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_ColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_ColIsCrop_C

    subroutine ELMxxSetSRI_Dz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSRI_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Dz_C

    subroutine ELMxxSetSRI_Watsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSRI_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Watsat_C

    subroutine ELMxxSetSRI_Hksat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSRI_Hksat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Hksat_C

    subroutine ELMxxSetSRI_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSRI_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_H2osoiLiq_C

    subroutine ELMxxSetSRI_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSRI_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_H2osoiIce_C

    subroutine ELMxxSetSRI_Wtfact_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_Wtfact")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Wtfact_C

    subroutine ELMxxSetSRI_Zwt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_Zwt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Zwt_C

    subroutine ELMxxSetSRI_ZwtPerched_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_ZwtPerched")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_ZwtPerched_C

    subroutine ELMxxSetSRI_FrostTable_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_FrostTable")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_FrostTable_C

    subroutine ELMxxSetSRI_H2osfcThresh_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_H2osfcThresh")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_H2osfcThresh_C

    subroutine ELMxxSetSRI_TopoSlope_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_TopoSlope")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_TopoSlope_C

    subroutine ELMxxSetSRI_H2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_H2osfc_C

    subroutine ELMxxSetSRI_FracH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_FracH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_FracH2osfc_C

    subroutine ELMxxSetSRI_FracH2osfcAct_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_FracH2osfcAct")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_FracH2osfcAct_C

    subroutine ELMxxSetSRI_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_FracSnoEff_C

    subroutine ELMxxSetSRI_QflxTopSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_QflxTopSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_QflxTopSoil_C

    subroutine ELMxxSetSRI_QflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_QflxEvapGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_QflxEvapGrnd_C

    subroutine ELMxxSetSRI_QflxFloodc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_QflxFloodc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_QflxFloodc_C

    subroutine ELMxxSetSRI_QflxSnowH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_QflxSnowH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_QflxSnowH2osfc_C

    subroutine ELMxxSetSRI_QflxEvSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_QflxEvSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_QflxEvSoil_C

    subroutine ELMxxSetSRI_QflxEvH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_QflxEvH2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_QflxEvH2osfc_C

    subroutine ELMxxSetSRI_Fover_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_Fover")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_Fover_C

    subroutine ELMxxSetSRI_FilterHydrologyc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_FilterHydrologyc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_FilterHydrologyc_C

    subroutine ELMxxSetSRI_FilterUrbanc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSRI_FilterUrbanc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSRI_FilterUrbanc_C

    subroutine ELMxxGetSRI_QflxSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_QflxSurf_C

    subroutine ELMxxGetSRI_Fsat_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_Fsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_Fsat_C

    subroutine ELMxxGetSRI_Fcov_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_Fcov")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_Fcov_C

    subroutine ELMxxGetSRI_Fracice_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetSRI_Fracice")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_Fracice_C

    subroutine ELMxxGetSRI_Icefrac_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetSRI_Icefrac")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_Icefrac_C

    subroutine ELMxxGetSRI_EffPorosity_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetSRI_EffPorosity")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_EffPorosity_C

    subroutine ELMxxGetSRI_QflxInfl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_QflxInfl_C

    subroutine ELMxxGetSRI_QflxH2osfcSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_QflxH2osfcSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_QflxH2osfcSurf_C

    subroutine ELMxxGetSRI_QflxGrossInflSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_QflxGrossInflSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_QflxGrossInflSoil_C

    subroutine ELMxxGetSRI_QflxGrossEvapSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSRI_QflxGrossEvapSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSRI_QflxGrossEvapSoil_C

    subroutine ELMxxComputeSurfaceRunoffInfiltrationMixed_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceRunoffInfiltrationMixed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeSurfaceRunoffInfiltrationMixed_C

    subroutine ELMxxInitRWU_C(elm, numCols, numPatches, numFilterC, status) &
        bind(C, name="ELMxxInitRWU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numFilterC
      integer(c_int)        :: status
    end subroutine ELMxxInitRWU_C

    subroutine ELMxxSetRWU_Nlevbed_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_Nlevbed")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_Nlevbed_C

    subroutine ELMxxSetRWU_Npfts_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_Npfts")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_Npfts_C

    subroutine ELMxxSetRWU_Pfti_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_Pfti")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_Pfti_C

    subroutine ELMxxSetRWU_RootrPatch_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetRWU_RootrPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_RootrPatch_C

    subroutine ELMxxSetRWU_QflxTranVegPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_QflxTranVegPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_QflxTranVegPatch_C

    subroutine ELMxxSetRWU_PatchWtcol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_PatchWtcol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_PatchWtcol_C

    subroutine ELMxxSetRWU_PatchActive_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_PatchActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_PatchActive_C

    subroutine ELMxxSetRWU_QflxTranVegCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_QflxTranVegCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_QflxTranVegCol_C

    subroutine ELMxxSetRWU_FilterHydrologyc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetRWU_FilterHydrologyc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetRWU_FilterHydrologyc_C

    subroutine ELMxxGetRWU_RootrCol_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetRWU_RootrCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetRWU_RootrCol_C

    subroutine ELMxxGetRWU_QflxRootsoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetRWU_QflxRootsoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetRWU_QflxRootsoi_C

    subroutine ELMxxComputeRootWaterUpdate_C(elm, status) &
        bind(C, name="ELMxxComputeRootWaterUpdate")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeRootWaterUpdate_C

    subroutine ELMxxInitHD_C(elm, numCols, numTopounits, numGridcells, numFilterC, dtime, status) &
        bind(C, name="ELMxxInitHD")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numTopounits
      integer(c_int), value :: numGridcells
      integer(c_int), value :: numFilterC
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitHD_C

    subroutine ELMxxSetHD_Ctype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_Ctype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_Ctype_C

    subroutine ELMxxSetHD_LunItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_LunItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_LunItype_C

    subroutine ELMxxSetHD_LunUrbpoi_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_LunUrbpoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_LunUrbpoi_C

    subroutine ELMxxSetHD_ColIsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ColIsSoil_C

    subroutine ELMxxSetHD_ColIsCrop_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ColIsCrop_C

    subroutine ELMxxSetHD_ColActive_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ColActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ColActive_C

    subroutine ELMxxSetHD_ColTopounit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ColTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ColTopounit_C

    subroutine ELMxxSetHD_ColGridcell_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ColGridcell_C

    subroutine ELMxxSetHD_H2ocan_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_H2ocan")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2ocan_C

    subroutine ELMxxSetHD_H2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_H2osno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2osno_C

    subroutine ELMxxSetHD_H2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_H2osfc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2osfc_C

    subroutine ELMxxSetHD_Wa_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_Wa")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_Wa_C

    subroutine ELMxxSetHD_Begwb_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_Begwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_Begwb_C

    subroutine ELMxxSetHD_TotalPlantStoredH2o_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_TotalPlantStoredH2o")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_TotalPlantStoredH2o_C

    subroutine ELMxxSetHD_H2osoiLiqDepthIntg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_H2osoiLiqDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2osoiLiqDepthIntg_C

    subroutine ELMxxSetHD_H2osoiIceDepthIntg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_H2osoiIceDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2osoiIceDepthIntg_C

    subroutine ELMxxSetHD_Dz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetHD_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_Dz_C

    subroutine ELMxxSetHD_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetHD_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2osoiLiq_C

    subroutine ELMxxSetHD_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetHD_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_H2osoiIce_C

    subroutine ELMxxSetHD_QflxDrain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxDrain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxDrain_C

    subroutine ELMxxSetHD_QflxDrainPerched_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxDrainPerched")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxDrainPerched_C

    subroutine ELMxxSetHD_QflxSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxSurf_C

    subroutine ELMxxSetHD_QflxH2osfcSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxH2osfcSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxH2osfcSurf_C

    subroutine ELMxxSetHD_QflxInfl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxInfl_C

    subroutine ELMxxSetHD_QflxRsubSat_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxRsubSat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxRsubSat_C

    subroutine ELMxxSetHD_QflxLnd2ocn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxLnd2ocn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxLnd2ocn_C

    subroutine ELMxxSetHD_QflxQrgwl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxQrgwl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxQrgwl_C

    subroutine ELMxxSetHD_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxEvapTot_C

    subroutine ELMxxSetHD_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxSnwcpIce_C

    subroutine ELMxxSetHD_QflxIrrig_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxIrrig")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxIrrig_C

    subroutine ELMxxSetHD_FSurfCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_FSurfCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_FSurfCol_C

    subroutine ELMxxSetHD_ForcRain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ForcRain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ForcRain_C

    subroutine ELMxxSetHD_ForcSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_ForcSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_ForcSnow_C

    subroutine ELMxxSetHD_QflxFloodg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_QflxFloodg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_QflxFloodg_C

    subroutine ELMxxSetHD_FilterNolakec_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHD_FilterNolakec")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHD_FilterNolakec_C

    subroutine ELMxxGetHD_H2osoiVol_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetHD_H2osoiVol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_H2osoiVol_C

    subroutine ELMxxGetHD_Endwb_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_Endwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_Endwb_C

    subroutine ELMxxGetHD_H2osoiLiqDepthIntg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_H2osoiLiqDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_H2osoiLiqDepthIntg_C

    subroutine ELMxxGetHD_H2osoiIceDepthIntg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_H2osoiIceDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_H2osoiIceDepthIntg_C

    subroutine ELMxxGetHD_QflxDrain_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxDrain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxDrain_C

    subroutine ELMxxGetHD_QflxDrainPerched_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxDrainPerched")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxDrainPerched_C

    subroutine ELMxxGetHD_QflxSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxSurf_C

    subroutine ELMxxGetHD_QflxH2osfcSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxH2osfcSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxH2osfcSurf_C

    subroutine ELMxxGetHD_QflxInfl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxInfl_C

    subroutine ELMxxGetHD_QflxRsubSat_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxRsubSat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxRsubSat_C

    subroutine ELMxxGetHD_QflxLnd2ocn_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxLnd2ocn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxLnd2ocn_C

    subroutine ELMxxGetHD_QflxQrgwl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxQrgwl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxQrgwl_C

    subroutine ELMxxGetHD_QflxRunoff_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxRunoff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxRunoff_C

    subroutine ELMxxGetHD_QflxRunoffU_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxRunoffU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxRunoffU_C

    subroutine ELMxxGetHD_QflxRunoffR_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxRunoffR")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxRunoffR_C

    subroutine ELMxxGetHD_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxSnwcpIce_C

    subroutine ELMxxGetHD_QflxGlciceFrz_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxGlciceFrz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxGlciceFrz_C

    subroutine ELMxxGetHD_QflxIrrDemand_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHD_QflxIrrDemand")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHD_QflxIrrDemand_C

    subroutine ELMxxComputeHydrologyDrainage_C(elm, status) &
        bind(C, name="ELMxxComputeHydrologyDrainage")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeHydrologyDrainage_C

    subroutine ELMxxInitLF_C(elm, numCols, numPatches, numTopounits, numGridcells, status) &
        bind(C, name="ELMxxInitLF")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numTopounits
      integer(c_int), value :: numGridcells
      integer(c_int)        :: status
    end subroutine ELMxxInitLF_C

    subroutine ELMxxSetLF_PatchColumn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_PatchColumn_C

    subroutine ELMxxSetLF_PatchTopounit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_PatchTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_PatchTopounit_C

    subroutine ELMxxSetLF_ColGridcell_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ColGridcell_C

    subroutine ELMxxSetLF_Snl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Snl_C

    subroutine ELMxxSetLF_TGrndIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_TGrndIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_TGrndIn_C

    subroutine ELMxxSetLF_Lakedepth_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Lakedepth")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Lakedepth_C

    subroutine ELMxxSetLF_Lakefetch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Lakefetch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Lakefetch_C

    subroutine ELMxxSetLF_Savedtke1_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Savedtke1")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Savedtke1_C

    subroutine ELMxxSetLF_UstLakeIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_UstLakeIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_UstLakeIn_C

    subroutine ELMxxSetLF_Z0mgColIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Z0mgColIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Z0mgColIn_C

    subroutine ELMxxSetLF_Dz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Dz_C

    subroutine ELMxxSetLF_DzLake_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_DzLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_DzLake_C

    subroutine ELMxxSetLF_TLake_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_TLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_TLake_C

    subroutine ELMxxSetLF_TSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_TSoisno_C

    subroutine ELMxxSetLF_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_H2osoiLiq_C

    subroutine ELMxxSetLF_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_H2osoiIce_C

    subroutine ELMxxSetLF_Sabg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Sabg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Sabg_C

    subroutine ELMxxSetLF_ForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcHgtUPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcHgtUPatch_C

    subroutine ELMxxSetLF_ForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcHgtTPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcHgtTPatch_C

    subroutine ELMxxSetLF_ForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcHgtQPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcHgtQPatch_C

    subroutine ELMxxSetLF_FsdsNirD_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_FsdsNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_FsdsNirD_C

    subroutine ELMxxSetLF_FsdsNirI_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_FsdsNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_FsdsNirI_C

    subroutine ELMxxSetLF_FsrNirD_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_FsrNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_FsrNirD_C

    subroutine ELMxxSetLF_FsrNirI_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_FsrNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_FsrNirI_C

    subroutine ELMxxSetLF_SabgLyr_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLF_SabgLyr")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_SabgLyr_C

    subroutine ELMxxSetLF_ForcT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcT")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcT_C

    subroutine ELMxxSetLF_ForcTh_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcTh")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcTh_C

    subroutine ELMxxSetLF_ForcQ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcQ")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcQ_C

    subroutine ELMxxSetLF_ForcPbot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcPbot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcPbot_C

    subroutine ELMxxSetLF_ForcRho_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcRho")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcRho_C

    subroutine ELMxxSetLF_ForcU_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcU")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcU_C

    subroutine ELMxxSetLF_ForcV_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcV")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcV_C

    subroutine ELMxxSetLF_ForcLwrad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcLwrad")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcLwrad_C

    subroutine ELMxxSetLF_ForcRain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcRain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcRain_C

    subroutine ELMxxSetLF_ForcSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_ForcSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_ForcSnow_C

    subroutine ELMxxSetLF_Lat_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLF_Lat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLF_Lat_C

    subroutine ELMxxGetLF_TGrndOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_TGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_TGrndOut_C

    subroutine ELMxxGetLF_Z0mgColOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Z0mgColOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Z0mgColOut_C

    subroutine ELMxxGetLF_Z0hgCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Z0hgCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Z0hgCol_C

    subroutine ELMxxGetLF_Z0qgCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Z0qgCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Z0qgCol_C

    subroutine ELMxxGetLF_UstLakeOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_UstLakeOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_UstLakeOut_C

    subroutine ELMxxGetLF_Betaprime_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Betaprime")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Betaprime_C

    subroutine ELMxxGetLF_Ks_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Ks")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Ks_C

    subroutine ELMxxGetLF_Ws_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Ws")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Ws_C

    subroutine ELMxxGetLF_LakeRaw_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_LakeRaw")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_LakeRaw_C

    subroutine ELMxxGetLF_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxShGrnd_C

    subroutine ELMxxGetLF_EflxShTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxShTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxShTot_C

    subroutine ELMxxGetLF_EflxLhGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxLhGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxLhGrnd_C

    subroutine ELMxxGetLF_EflxLhTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxLhTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxLhTot_C

    subroutine ELMxxGetLF_EflxLwradOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxLwradOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxLwradOut_C

    subroutine ELMxxGetLF_EflxLwradNet_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxLwradNet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxLwradNet_C

    subroutine ELMxxGetLF_EflxGnet_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxGnet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxGnet_C

    subroutine ELMxxGetLF_EflxSoilGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_EflxSoilGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_EflxSoilGrnd_C

    subroutine ELMxxGetLF_Taux_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Taux")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Taux_C

    subroutine ELMxxGetLF_Tauy_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Tauy")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Tauy_C

    subroutine ELMxxGetLF_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_QflxEvapSoi_C

    subroutine ELMxxGetLF_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_QflxEvapTot_C

    subroutine ELMxxGetLF_QflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_QflxPrecGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_QflxPrecGrnd_C

    subroutine ELMxxGetLF_Ram1_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Ram1")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Ram1_C

    subroutine ELMxxGetLF_Ram1Lake_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_Ram1Lake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_Ram1Lake_C

    subroutine ELMxxGetLF_TRef2m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_TRef2m")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_TRef2m_C

    subroutine ELMxxGetLF_QRef2m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_QRef2m")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_QRef2m_C

    subroutine ELMxxGetLF_RhRef2m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_RhRef2m")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_RhRef2m_C

    subroutine ELMxxGetLF_TVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_TVeg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_TVeg_C

    subroutine ELMxxGetLF_SabgChk_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLF_SabgChk")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLF_SabgChk_C

    subroutine ELMxxComputeLakeFluxes_C(elm, status) &
        bind(C, name="ELMxxComputeLakeFluxes")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeLakeFluxes_C

    subroutine ELMxxInitLT_C(elm, numCols, numPatches, dtime, status) &
        bind(C, name="ELMxxInitLT")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitLT_C

    subroutine ELMxxSetLT_PatchColumn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_PatchColumn_C

    subroutine ELMxxSetLT_Snl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Snl_C

    subroutine ELMxxSetLT_Lakedepth_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_Lakedepth")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Lakedepth_C

    subroutine ELMxxSetLT_Etal_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_Etal")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Etal_C

    subroutine ELMxxSetLT_Ks_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_Ks")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Ks_C

    subroutine ELMxxSetLT_Ws_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_Ws")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Ws_C

    subroutine ELMxxSetLT_LakeRaw_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_LakeRaw")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_LakeRaw_C

    subroutine ELMxxSetLT_TGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_TGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_TGrnd_C

    subroutine ELMxxSetLT_H2osnoIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_H2osnoIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_H2osnoIn_C

    subroutine ELMxxSetLT_SnowDepthIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_SnowDepthIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_SnowDepthIn_C

    subroutine ELMxxSetLT_DzLake_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_DzLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_DzLake_C

    subroutine ELMxxSetLT_ZLake_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_ZLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_ZLake_C

    subroutine ELMxxSetLT_Dz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Dz_C

    subroutine ELMxxSetLT_Z_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Z")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Z_C

    subroutine ELMxxSetLT_Zi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Zi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Zi_C

    subroutine ELMxxSetLT_TLakeIn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_TLakeIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_TLakeIn_C

    subroutine ELMxxSetLT_TSoisnoIn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_TSoisnoIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_TSoisnoIn_C

    subroutine ELMxxSetLT_LakeIcefracIn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_LakeIcefracIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_LakeIcefracIn_C

    subroutine ELMxxSetLT_H2osoiLiqIn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_H2osoiLiqIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_H2osoiLiqIn_C

    subroutine ELMxxSetLT_H2osoiIceIn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_H2osoiIceIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_H2osoiIceIn_C

    subroutine ELMxxSetLT_Watsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Watsat_C

    subroutine ELMxxSetLT_Tksatu_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Tksatu")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Tksatu_C

    subroutine ELMxxSetLT_Tkmg_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Tkmg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Tkmg_C

    subroutine ELMxxSetLT_Tkdry_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Tkdry")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Tkdry_C

    subroutine ELMxxSetLT_Csol_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_Csol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Csol_C

    subroutine ELMxxSetLT_Sabg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_Sabg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_Sabg_C

    subroutine ELMxxSetLT_FsdsNirD_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_FsdsNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_FsdsNirD_C

    subroutine ELMxxSetLT_FsdsNirI_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_FsdsNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_FsdsNirI_C

    subroutine ELMxxSetLT_FsrNirD_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_FsrNirD")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_FsrNirD_C

    subroutine ELMxxSetLT_FsrNirI_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_FsrNirI")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_FsrNirI_C

    subroutine ELMxxSetLT_EflxGnetIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_EflxGnetIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_EflxGnetIn_C

    subroutine ELMxxSetLT_EflxShTotIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_EflxShTotIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_EflxShTotIn_C

    subroutine ELMxxSetLT_EflxShGrndIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_EflxShGrndIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_EflxShGrndIn_C

    subroutine ELMxxSetLT_EflxSoilGrndIn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLT_EflxSoilGrndIn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_EflxSoilGrndIn_C

    subroutine ELMxxSetLT_SabgLyr_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLT_SabgLyr")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLT_SabgLyr_C

    subroutine ELMxxGetLT_LakeIcethick_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_LakeIcethick")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_LakeIcethick_C

    subroutine ELMxxGetLT_Savedtke1_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_Savedtke1")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_Savedtke1_C

    subroutine ELMxxGetLT_Betaprime_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_Betaprime")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_Betaprime_C

    subroutine ELMxxGetLT_Lakeresist_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_Lakeresist")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_Lakeresist_C

    subroutine ELMxxGetLT_HcSoi_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_HcSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_HcSoi_C

    subroutine ELMxxGetLT_HcSoisno_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_HcSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_HcSoisno_C

    subroutine ELMxxGetLT_Errsoi_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_Errsoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_Errsoi_C

    subroutine ELMxxGetLT_H2osnoOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_H2osnoOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_H2osnoOut_C

    subroutine ELMxxGetLT_SnowDepthOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_SnowDepthOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_SnowDepthOut_C

    subroutine ELMxxGetLT_QflxSnofrzCol_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_QflxSnofrzCol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_QflxSnofrzCol_C

    subroutine ELMxxGetLT_QflxSnomelt_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_QflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_QflxSnomelt_C

    subroutine ELMxxGetLT_QflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_QflxSnowMelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_QflxSnowMelt_C

    subroutine ELMxxGetLT_EflxSnomelt_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_EflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_EflxSnomelt_C

    subroutine ELMxxGetLT_TLakeOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLT_TLakeOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_TLakeOut_C

    subroutine ELMxxGetLT_TSoisnoOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLT_TSoisnoOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_TSoisnoOut_C

    subroutine ELMxxGetLT_LakeIcefracOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLT_LakeIcefracOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_LakeIcefracOut_C

    subroutine ELMxxGetLT_H2osoiLiqOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLT_H2osoiLiqOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_H2osoiLiqOut_C

    subroutine ELMxxGetLT_H2osoiIceOut_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLT_H2osoiIceOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_H2osoiIceOut_C

    subroutine ELMxxGetLT_FracIceold_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLT_FracIceold")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_FracIceold_C

    subroutine ELMxxGetLT_EflxShTotOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_EflxShTotOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_EflxShTotOut_C

    subroutine ELMxxGetLT_EflxShGrndOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_EflxShGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_EflxShGrndOut_C

    subroutine ELMxxGetLT_EflxSoilGrndOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_EflxSoilGrndOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_EflxSoilGrndOut_C

    subroutine ELMxxGetLT_EflxGnetOut_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLT_EflxGnetOut")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLT_EflxGnetOut_C

    subroutine ELMxxComputeLakeTemperature_C(elm, status) &
        bind(C, name="ELMxxComputeLakeTemperature")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeLakeTemperature_C

    subroutine ELMxxInitLH_C(elm, numCols, numPatches, numTopounits, numGridcells, dtime, status) &
        bind(C, name="ELMxxInitLH")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int), value :: numTopounits
      integer(c_int), value :: numGridcells
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitLH_C

    subroutine ELMxxAllocateLakeState_C(elm, numCols, numPatches, status) &
        bind(C, name="ELMxxAllocateLakeState")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols
      integer(c_int), value :: numPatches
      integer(c_int)        :: status
    end subroutine ELMxxAllocateLakeState_C

    subroutine ELMxxSetLH_PatchColumn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_PatchColumn")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_PatchColumn_C

    subroutine ELMxxSetLH_PatchTopounit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_PatchTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_PatchTopounit_C

    subroutine ELMxxSetLH_ColTopounit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_ColTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_ColTopounit_C

    subroutine ELMxxSetLH_ColGridcell_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_ColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_ColGridcell_C

    subroutine ELMxxSetLH_ForcRain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_ForcRain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_ForcRain_C

    subroutine ELMxxSetLH_ForcSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_ForcSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_ForcSnow_C

    subroutine ELMxxSetLH_ForcT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_ForcT")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_ForcT_C

    subroutine ELMxxSetLH_QflxFloodg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_QflxFloodg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_QflxFloodg_C

    subroutine ELMxxSetLH_Snl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_Snl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Snl_C

    subroutine ELMxxSetLH_DoCapsnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_DoCapsnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_DoCapsnow_C

    subroutine ELMxxSetLH_H2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_H2osno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_H2osno_C

    subroutine ELMxxSetLH_SnowDepth_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_SnowDepth")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_SnowDepth_C

    subroutine ELMxxSetLH_TGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_TGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_TGrnd_C

    subroutine ELMxxSetLH_Begwb_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_Begwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Begwb_C

    subroutine ELMxxSetLH_H2osoiLiqDepthIntg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_H2osoiLiqDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_H2osoiLiqDepthIntg_C

    subroutine ELMxxSetLH_H2osoiIceDepthIntg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_H2osoiIceDepthIntg")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_H2osoiIceDepthIntg_C

    subroutine ELMxxSetLH_QflxSnomelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_QflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_QflxSnomelt_C

    subroutine ELMxxSetLH_QflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_QflxSnowMelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_QflxSnowMelt_C

    subroutine ELMxxSetLH_EflxSnomelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_EflxSnomelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_EflxSnomelt_C

    subroutine ELMxxSetLH_Dz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_Dz")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Dz_C

    subroutine ELMxxSetLH_Z_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_Z")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Z_C

    subroutine ELMxxSetLH_Zi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_Zi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Zi_C

    subroutine ELMxxSetLH_H2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_H2osoiLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_H2osoiLiq_C

    subroutine ELMxxSetLH_H2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_H2osoiIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_H2osoiIce_C

    subroutine ELMxxSetLH_TSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_TSoisno")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_TSoisno_C

    subroutine ELMxxSetLH_FracIceold_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_FracIceold")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_FracIceold_C

    subroutine ELMxxSetLH_SnwRds_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_SnwRds")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_SnwRds_C

    subroutine ELMxxSetLH_Watsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_Watsat")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Watsat_C

    subroutine ELMxxSetLH_DzLake_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_DzLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_DzLake_C

    subroutine ELMxxSetLH_TLake_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_TLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_TLake_C

    subroutine ELMxxSetLH_LakeIcefrac_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_LakeIcefrac")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_LakeIcefrac_C

    subroutine ELMxxSetLH_Imelt_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetLH_Imelt")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_Imelt_C

    subroutine ELMxxSetLH_QflxEvapSoi_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_QflxEvapSoi")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_QflxEvapSoi_C

    subroutine ELMxxSetLH_QflxEvapTot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_QflxEvapTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_QflxEvapTot_C

    subroutine ELMxxSetLH_EflxShTot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_EflxShTot")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_EflxShTot_C

    subroutine ELMxxSetLH_EflxShGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_EflxShGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_EflxShGrnd_C

    subroutine ELMxxSetLH_EflxSoilGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_EflxSoilGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_EflxSoilGrnd_C

    subroutine ELMxxSetLH_EflxGnet_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLH_EflxGnet")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLH_EflxGnet_C

    subroutine ELMxxGetLH_Endwb_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_Endwb")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_Endwb_C

    subroutine ELMxxGetLH_QflxQrgwl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxQrgwl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxQrgwl_C

    subroutine ELMxxGetLH_QflxRunoff_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxRunoff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxRunoff_C

    subroutine ELMxxGetLH_QflxSurf_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxSurf")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxSurf_C

    subroutine ELMxxGetLH_QflxDrain_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxDrain")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxDrain_C

    subroutine ELMxxGetLH_QflxTopSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxTopSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxTopSoil_C

    subroutine ELMxxGetLH_QflxSlTopSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxSlTopSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxSlTopSoil_C

    subroutine ELMxxGetLH_QflxFloodc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxFloodc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxFloodc_C

    subroutine ELMxxGetLH_QflxInfl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxInfl")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxInfl_C

    subroutine ELMxxGetLH_Snowice_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_Snowice")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_Snowice_C

    subroutine ELMxxGetLH_Snowliq_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_Snowliq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_Snowliq_C

    subroutine ELMxxGetLH_H2osnoTop_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_H2osnoTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_H2osnoTop_C

    subroutine ELMxxGetLH_FracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_FracSnoEff")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_FracSnoEff_C

    subroutine ELMxxGetLH_SnotTop_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_SnotTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_SnotTop_C

    subroutine ELMxxGetLH_DTdzTop_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_DTdzTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_DTdzTop_C

    subroutine ELMxxGetLH_SnwRdsTop_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_SnwRdsTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_SnwRdsTop_C

    subroutine ELMxxGetLH_SnoLiqTop_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_SnoLiqTop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_SnoLiqTop_C

    subroutine ELMxxGetLH_H2osoiVol_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetLH_H2osoiVol")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int)        :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_H2osoiVol_C

    subroutine ELMxxGetLH_QflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxPrecGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxPrecGrnd_C

    subroutine ELMxxGetLH_QflxSnowGrndPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxSnowGrndPatch")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxSnowGrndPatch_C

    subroutine ELMxxGetLH_QflxRainGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxRainGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxRainGrnd_C

    subroutine ELMxxGetLH_QflxEvapGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxEvapGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxEvapGrnd_C

    subroutine ELMxxGetLH_QflxSubSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxSubSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxSubSnow_C

    subroutine ELMxxGetLH_QflxDewSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxDewSnow")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxDewSnow_C

    subroutine ELMxxGetLH_QflxDewGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxDewGrnd")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxDewGrnd_C

    subroutine ELMxxGetLH_QflxSnwcpIce_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxSnwcpIce")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxSnwcpIce_C

    subroutine ELMxxGetLH_QflxSnwcpLiq_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_QflxSnwcpLiq")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_QflxSnwcpLiq_C

    subroutine ELMxxGetLH_EflxGrndLake_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLH_EflxGrndLake")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLH_EflxGrndLake_C

    subroutine ELMxxComputeLakeHydrology_C(elm, status) &
        bind(C, name="ELMxxComputeLakeHydrology")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeLakeHydrology_C

    ! ── Shared-metadata + global col/lun setters ─────────────────────────────

    subroutine ELMxxInitSharedMetadata_C(elm, numTopounits, numGridcells, &
        numNolakec, numNolakep, numHydrologyCols, dtime, status) &
        bind(C, name="ELMxxInitSharedMetadata")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      integer(c_int), value :: numTopounits, numGridcells
      integer(c_int), value :: numNolakec, numNolakep
      integer(c_int), value :: numHydrologyCols
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxInitSharedMetadata_C

    subroutine ELMxxSetColItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColItype_C

    subroutine ELMxxSetColIsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColIsSoil")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColIsSoil_C

    subroutine ELMxxSetColIsCrop_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColIsCrop")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColIsCrop_C

    subroutine ELMxxSetColActive_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColActive")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColActive_C

    subroutine ELMxxSetLunItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetLunItype")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetLunItype_C


    subroutine ELMxxSetColTopounit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColTopounit")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColTopounit_C

    subroutine ELMxxSetColGridcell_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColGridcell")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColGridcell_C

    subroutine ELMxxSetDzSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetDzSoi")
      import :: c_double, c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), intent(in) :: sz(2)
      integer(c_int)        :: status
    end subroutine ELMxxSetDzSoi_C

    subroutine ELMxxSetSharedFilterNolakec_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedFilterNolakec")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedFilterNolakec_C

    subroutine ELMxxSetSharedFilterNolakep_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedFilterNolakep")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedFilterNolakep_C

    subroutine ELMxxSetSharedFilterHydrologyc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedFilterHydrologyc")
      import :: c_int, c_ptr
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedFilterHydrologyc_C


    ! ── Natural-domain compute wrappers ────────────────────────────────────────

    subroutine ELMxxComputeSoilTemperatureNatural_C(elm, status) &
        bind(C, name="ELMxxComputeSoilTemperatureNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSoilTemperatureNatural_C

    subroutine ELMxxComputeSoilFluxesNatural_C(elm, status) &
        bind(C, name="ELMxxComputeSoilFluxesNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSoilFluxesNatural_C

    subroutine ELMxxComputeSurfaceRunoffInfiltration_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceRunoffInfiltration")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSurfaceRunoffInfiltration_C

    subroutine ELMxxComputeRootWaterUpdateNatural_C(elm, status) &
        bind(C, name="ELMxxComputeRootWaterUpdateNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeRootWaterUpdateNatural_C

    subroutine ELMxxGetWaterInventoryNatural_C(elm, values, length, status) &
        bind(C, name="ELMxxGetWaterInventoryNatural")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetWaterInventoryNatural_C

    subroutine ELMxxComputeWaterBalanceCheckNatural_C(elm, status) &
        bind(C, name="ELMxxComputeWaterBalanceCheckNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeWaterBalanceCheckNatural_C

    subroutine ELMxxComputeBeginWaterBalanceNatural_C(elm, status) &
        bind(C, name="ELMxxComputeBeginWaterBalanceNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeBeginWaterBalanceNatural_C

    subroutine ELMxxComputeWaterTableNatural_C(elm, status) &
        bind(C, name="ELMxxComputeWaterTableNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeWaterTableNatural_C

    subroutine ELMxxComputeHydrologyDrainageNatural_C(elm, status) &
        bind(C, name="ELMxxComputeHydrologyDrainageNatural")
      import :: c_int, c_ptr
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeHydrologyDrainageNatural_C


    ! ---- Shared-kernel / naturalCol bindings added for the E3SM driver ----
    ! These C entry points already existed; only the Fortran bindings were
    ! missing, so an integrated Fortran caller could not reach the _p1 and
    ! _soi layer views, the thermal properties, or the ground heat flux.
    subroutine ELMxxGetTH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTH2osfc_C
    subroutine ELMxxGetTSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetTSoisno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetTSoisno_C
    subroutine ELMxxSetBegwb_C(elm, values, length, status) &
        bind(C, name="ELMxxSetBegwb")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetBegwb_C
    subroutine ELMxxSetColNpfts_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColNpfts")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColNpfts_C
    subroutine ELMxxSetColPfti_C(elm, values, length, status) &
        bind(C, name="ELMxxSetColPfti")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetColPfti_C
    subroutine ELMxxSetCsol_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetCsol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetCsol_C
    subroutine ELMxxSetDhsdT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDhsdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDhsdT_C
    subroutine ELMxxSetDzH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDzH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDzH2osfc_C
    subroutine ELMxxSetDzP1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetDzP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetDzP1_C
    subroutine ELMxxSetEflxBot_C(elm, values, length, status) &
        bind(C, name="ELMxxSetEflxBot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetEflxBot_C
    subroutine ELMxxSetFSurfCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFSurfCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFSurfCol_C
    subroutine ELMxxSetFracH2osfcAct_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracH2osfcAct")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracH2osfcAct_C
    subroutine ELMxxSetFrostTable_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFrostTable")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFrostTable_C
    subroutine ELMxxSetH2ocanCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2ocanCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2ocanCol_C
    subroutine ELMxxSetH2osfcThresh_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2osfcThresh")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2osfcThresh_C
    subroutine ELMxxSetH2osoiIceP1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiIceP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiIceP1_C
    subroutine ELMxxSetH2osoiIceSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiIceSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiIceSoi_C
    subroutine ELMxxSetH2osoiLiqP1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiLiqP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiLiqP1_C
    subroutine ELMxxSetH2osoiLiqSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiLiqSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiLiqSoi_C
    subroutine ELMxxSetH2osoiVol_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiVol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiVol_C
    subroutine ELMxxSetHksat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetHksat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetHksat_C
    subroutine ELMxxSetHsH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHsH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHsH2osfc_C
    subroutine ELMxxSetHsSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHsSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHsSoil_C
    subroutine ELMxxSetHsTopSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHsTopSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHsTopSnow_C
    subroutine ELMxxSetIsOnCropCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetIsOnCropCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetIsOnCropCol_C
    subroutine ELMxxSetIsOnSoilCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetIsOnSoilCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetIsOnSoilCol_C
    subroutine ELMxxSetNlevbed_C(elm, values, length, status) &
        bind(C, name="ELMxxSetNlevbed")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetNlevbed_C
    subroutine ELMxxSetPatchActive_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPatchActive")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPatchActive_C
    subroutine ELMxxSetPatchLandunit_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPatchLandunit")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPatchLandunit_C
    subroutine ELMxxSetQflxFloodc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxFloodc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxFloodc_C
    subroutine ELMxxSetQflxGlciceFrz_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxGlciceFrz")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxGlciceFrz_C
    subroutine ELMxxSetQflxIrrig_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxIrrig")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxIrrig_C
    subroutine ELMxxSetQflxSnowH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxSnowH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxSnowH2osfc_C
    subroutine ELMxxSetQflxTopSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxTopSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxTopSoil_C
    subroutine ELMxxSetSabgLyrCol_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSabgLyrCol")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetSabgLyrCol_C
    subroutine ELMxxSetSharedForcRain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedForcRain")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedForcRain_C
    subroutine ELMxxSetSharedForcSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedForcSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedForcSnow_C
    subroutine ELMxxSetSharedFover_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedFover")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedFover_C
    subroutine ELMxxSetSharedQflxFloodg_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSharedQflxFloodg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSharedQflxFloodg_C
    subroutine ELMxxSetTSoisnoP1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTSoisnoP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTSoisnoP1_C
    subroutine ELMxxSetTkdry_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTkdry")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTkdry_C
    subroutine ELMxxSetTkmg_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTkmg")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTkmg_C
    subroutine ELMxxSetTksatu_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTksatu")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTksatu_C
    subroutine ELMxxSetTopoSlope_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTopoSlope")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTopoSlope_C
    subroutine ELMxxSetTotalPlantStoredH2o_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTotalPlantStoredH2o")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTotalPlantStoredH2o_C
    subroutine ELMxxSetTssbef_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTssbef")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTssbef_C
    subroutine ELMxxSetWa_C(elm, values, length, status) &
        bind(C, name="ELMxxSetWa")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetWa_C
    subroutine ELMxxSetWatsatSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetWatsatSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetWatsatSoi_C
    subroutine ELMxxSetWtfact_C(elm, values, length, status) &
        bind(C, name="ELMxxSetWtfact")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetWtfact_C
    subroutine ELMxxSetZP1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetZP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetZP1_C
    subroutine ELMxxSetZiP1_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetZiP1")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetZiP1_C
    subroutine ELMxxSetZwt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZwt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZwt_C
    subroutine ELMxxSetZwtPerched_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZwtPerched")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZwtPerched_C
    subroutine ELMxxGetH2osoiLiqSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetH2osoiLiqSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetH2osoiLiqSoi_C
    subroutine ELMxxGetDz_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetDz")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetDz_C
    subroutine ELMxxGetH2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetH2osoiIce")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetH2osoiIce_C
    subroutine ELMxxGetH2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetH2osoiLiq")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetH2osoiLiq_C
    subroutine ELMxxGetH2osoiIceSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetH2osoiIceSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetH2osoiIceSoi_C
    subroutine ELMxxComputeSoilWaterNatural_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeSoilWaterNatural")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine ELMxxComputeSoilWaterNatural_C

    subroutine ELMxxSetZcSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetZcSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetZcSoi_C

    subroutine ELMxxSetZiSoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetZiSoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetZiSoi_C

    ! --- History output (minimal monthly h0-equivalent registry) ---

    subroutine ELMxxHistoryActivateDefaults_C(elm, status) &
        bind(C, name="ELMxxHistoryActivateDefaults")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxHistoryActivateDefaults_C

    subroutine ELMxxHistoryActivate_C(elm, name, status) &
        bind(C, name="ELMxxHistoryActivate")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: name
      integer(c_int)     :: status
    end subroutine ELMxxHistoryActivate_C

    function ELMxxHistoryActiveCount_C(elm, status) result(n) &
        bind(C, name="ELMxxHistoryActiveCount")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
      integer(c_int)     :: n
    end function ELMxxHistoryActiveCount_C

    subroutine ELMxxHistoryActiveName_C(elm, i, buf, buflen, status) &
        bind(C, name="ELMxxHistoryActiveName")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine ELMxxHistoryActiveName_C

    subroutine ELMxxHistoryActiveUnits_C(elm, i, buf, buflen, status) &
        bind(C, name="ELMxxHistoryActiveUnits")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine ELMxxHistoryActiveUnits_C

    subroutine ELMxxHistoryActiveLongName_C(elm, i, buf, buflen, status) &
        bind(C, name="ELMxxHistoryActiveLongName")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine ELMxxHistoryActiveLongName_C

    function ELMxxHistoryActiveIsAvg_C(elm, i, status) result(is_avg) &
        bind(C, name="ELMxxHistoryActiveIsAvg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      integer(c_int)        :: status
      integer(c_int)        :: is_avg
    end function ELMxxHistoryActiveIsAvg_C

    function ELMxxHistoryActiveNlev_C(elm, i, status) result(nlev) &
        bind(C, name="ELMxxHistoryActiveNlev")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      integer(c_int)        :: status
      integer(c_int)        :: nlev
    end function ELMxxHistoryActiveNlev_C

    subroutine ELMxxHistoryActiveLevDim_C(elm, i, buf, buflen, status) &
        bind(C, name="ELMxxHistoryActiveLevDim")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: buflen
      integer(c_int)        :: status
    end subroutine ELMxxHistoryActiveLevDim_C

    subroutine ELMxxHistoryAccumulate_C(elm, status) &
        bind(C, name="ELMxxHistoryAccumulate")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxHistoryAccumulate_C

    subroutine ELMxxHistoryNormalize_C(elm, status) &
        bind(C, name="ELMxxHistoryNormalize")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxHistoryNormalize_C

    subroutine ELMxxHistoryGetField_C(elm, name, values, length, status) &
        bind(C, name="ELMxxHistoryGetField")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: name
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxHistoryGetField_C

    subroutine ELMxxRestartFieldCount_C(elm, count, status) &
        bind(C, name="ELMxxRestartFieldCount")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: count
      integer(c_int)     :: status
    end subroutine ELMxxRestartFieldCount_C

    subroutine ELMxxRestartFieldInfo_C(elm, i, name, namelen, n1, n2, kind, status) &
        bind(C, name="ELMxxRestartFieldInfo")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: name
      integer(c_int), value :: namelen
      integer(c_int)        :: n1, n2, kind
      integer(c_int)        :: status
    end subroutine ELMxxRestartFieldInfo_C

    subroutine ELMxxRestartFieldGet_C(elm, i, buf, length, status) &
        bind(C, name="ELMxxRestartFieldGet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxRestartFieldGet_C

    subroutine ELMxxRestartFieldSet_C(elm, i, buf, length, status) &
        bind(C, name="ELMxxRestartFieldSet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: i
      type(c_ptr), value    :: buf
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxRestartFieldSet_C

    ! ---- Lake surface (Stage 6.5) ----
    subroutine ELMxxHistorySetLandunitWeights_C(elm, lake_of_natcol, wt_nat, &
        wt_lake, length, status) bind(C, name="ELMxxHistorySetLandunitWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int)        :: lake_of_natcol(*)
      real(c_double)        :: wt_nat(*), wt_lake(*)
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxHistorySetLandunitWeights_C

    subroutine ELMxxHistorySetUrbanWeights_C(elm, lun_ptr, lun_idx, nidx, &
        wt_urb_lun, col_wt, col_sf, col_ss, nurb, length, status) &
        bind(C, name="ELMxxHistorySetUrbanWeights")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      integer(c_int)        :: lun_ptr(*), lun_idx(*)
      integer(c_int), value :: nidx
      real(c_double)        :: wt_urb_lun(*), col_wt(*), col_sf(*), col_ss(*)
      integer(c_int), value :: nurb, length
      integer(c_int)        :: status
    end subroutine ELMxxHistorySetUrbanWeights_C

    ! ---- Urban surface, coupled path (Stage 6.7) ----
    subroutine ELMxxUrbanBuildFilters_C(elm, status) bind(C, name="ELMxxUrbanBuildFilters")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxUrbanBuildFilters_C

    subroutine ELMxxUrbanGatherForcing_C(elm, status) bind(C, name="ELMxxUrbanGatherForcing")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxUrbanGatherForcing_C

    subroutine ELMxxComputeBeginWaterBalanceUrban_C(elm, status) bind(C, name="ELMxxComputeBeginWaterBalanceUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeBeginWaterBalanceUrban_C

    subroutine ELMxxComputeUrbanRadiationUrban_C(elm, status) bind(C, name="ELMxxComputeUrbanRadiationUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeUrbanRadiationUrban_C

    subroutine ELMxxComputeCanopyTemperatureUrban_C(elm, status) bind(C, name="ELMxxComputeCanopyTemperatureUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeCanopyTemperatureUrban_C

    subroutine ELMxxComputeUrbanFluxesUrban_C(elm, status) bind(C, name="ELMxxComputeUrbanFluxesUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeUrbanFluxesUrban_C

    subroutine ELMxxComputeSoilTemperatureUrban_C(elm, status) bind(C, name="ELMxxComputeSoilTemperatureUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeSoilTemperatureUrban_C

    subroutine ELMxxComputeWaterTableUrban_C(elm, status) bind(C, name="ELMxxComputeWaterTableUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeWaterTableUrban_C

    subroutine ELMxxComputeWaterBalanceCheckUrban_C(elm, status) bind(C, name="ELMxxComputeWaterBalanceCheckUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeWaterBalanceCheckUrban_C

    subroutine ELMxxComputeSurfaceAlbedoUrban_C(elm, status) bind(C, name="ELMxxComputeSurfaceAlbedoUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeSurfaceAlbedoUrban_C

    subroutine ELMxxComputeCanopyHydrologyUrban_C(elm, dtime, status) bind(C, name="ELMxxComputeCanopyHydrologyUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine ELMxxComputeCanopyHydrologyUrban_C

    subroutine ELMxxComputeSnowWaterUrban_C(elm, dtime, status) bind(C, name="ELMxxComputeSnowWaterUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine ELMxxComputeSnowWaterUrban_C

    subroutine ELMxxComputeSoilWaterUrban_C(elm, dtime, status) bind(C, name="ELMxxComputeSoilWaterUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine ELMxxComputeSoilWaterUrban_C

    subroutine ELMxxComputeSnowLayersUrban_C(elm, dtime, status) bind(C, name="ELMxxComputeSnowLayersUrban")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value     :: elm
      real(c_double), value  :: dtime
      integer(c_int)         :: status
    end subroutine ELMxxComputeSnowLayersUrban_C

    subroutine ELMxxComputeSoilFluxesUrban_C(elm, status) bind(C, name="ELMxxComputeSoilFluxesUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeSoilFluxesUrban_C

    subroutine ELMxxComputeSurfaceRunoffInfiltrationUrban_C(elm, status) bind(C, name="ELMxxComputeSurfaceRunoffInfiltrationUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeSurfaceRunoffInfiltrationUrban_C

    subroutine ELMxxComputeHydrologyDrainageUrban_C(elm, status) bind(C, name="ELMxxComputeHydrologyDrainageUrban")
      import :: c_ptr, c_int
      type(c_ptr), value     :: elm
      integer(c_int)         :: status
    end subroutine ELMxxComputeHydrologyDrainageUrban_C

    subroutine ELMxxAllocateUrbanSurface_C(elm, numCols, numPatches, status) &
        bind(C, name="ELMxxAllocateUrbanSurface")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols, numPatches
      integer(c_int)        :: status
    end subroutine ELMxxAllocateUrbanSurface_C

    subroutine ELMxxAllocateLakeSurface_C(elm, numCols, numPatches, status) &
        bind(C, name="ELMxxAllocateLakeSurface")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: numCols, numPatches
      integer(c_int)        :: status
    end subroutine ELMxxAllocateLakeSurface_C

    subroutine ELMxxRestartFieldFind_C(elm, name, index, status) &
        bind(C, name="ELMxxRestartFieldFind")
      import :: c_ptr, c_int, c_char
      type(c_ptr), value     :: elm
      character(kind=c_char) :: name(*)
      integer(c_int)         :: index
      integer(c_int)         :: status
    end subroutine ELMxxRestartFieldFind_C

    subroutine ELMxxLakeGatherForcing_C(elm, status) &
        bind(C, name="ELMxxLakeGatherForcing")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxLakeGatherForcing_C

    subroutine ELMxxComputeSurfaceAlbedoLake_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceAlbedoLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeSurfaceAlbedoLake_C

    subroutine ELMxxSnowAgeGrainLake_C(elm, status) &
        bind(C, name="ELMxxSnowAgeGrainLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxSnowAgeGrainLake_C

    subroutine ELMxxComputeSurfaceRadiationLake_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceRadiationLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeSurfaceRadiationLake_C

    subroutine ELMxxComputeLakeFluxesLake_C(elm, status) &
        bind(C, name="ELMxxComputeLakeFluxesLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeLakeFluxesLake_C

    subroutine ELMxxComputeLakeTemperatureLake_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeLakeTemperatureLake")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeLakeTemperatureLake_C

    subroutine ELMxxComputeLakeHydrologyLake_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeLakeHydrologyLake")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeLakeHydrologyLake_C

    subroutine ELMxxComputeBeginWaterBalanceLake_C(elm, status) &
        bind(C, name="ELMxxComputeBeginWaterBalanceLake")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeBeginWaterBalanceLake_C

    subroutine ELMxxComputeWaterBalanceCheckLake_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeWaterBalanceCheckLake")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeWaterBalanceCheckLake_C

    function ELMxxHistoryGetNacs_C(elm, status) result(nacs) &
        bind(C, name="ELMxxHistoryGetNacs")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
      integer(c_int)     :: nacs
    end function ELMxxHistoryGetNacs_C

    subroutine ELMxxHistorySetNacs_C(elm, nacs, status) &
        bind(C, name="ELMxxHistorySetNacs")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int), value :: nacs
      integer(c_int)        :: status
    end subroutine ELMxxHistorySetNacs_C

    subroutine ELMxxHistoryReset_C(elm, status) &
        bind(C, name="ELMxxHistoryReset")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxHistoryReset_C

  end interface

  ! ----------------------------------------------------------------
  ! Public high-level wrappers
  ! ----------------------------------------------------------------
contains

  !> Create an ELMxx model object.
  subroutine ELMxxCreate(numNaturalColumns, numNaturalPatches, &
                         numUrbanLandunits, elm, status)
    integer(c_int), intent(in)  :: numNaturalColumns
    integer(c_int), intent(in)  :: numNaturalPatches
    integer(c_int), intent(in)  :: numUrbanLandunits
    type(ELMxxType), intent(out) :: elm
    integer(c_int), intent(out) :: status

    call ELMxxCreate_C(numNaturalColumns, numNaturalPatches, &
                       numUrbanLandunits, elm%ptr, status)
  end subroutine ELMxxCreate

  !> Destroy an ELMxx model object.
  subroutine ELMxxDestroy(elm, status)
    type(ELMxxType), intent(inout) :: elm
    integer(c_int), intent(out) :: status

    call ELMxxDestroy_C(elm%ptr, status)
  end subroutine ELMxxDestroy

  ! --- Column-level setters ---

  subroutine ELMxxSetSnl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSnl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSnl

  subroutine ELMxxSetSnowDepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSnowDepth

  subroutine ELMxxSetFracSno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracSno

  subroutine ELMxxSetSnicarAerosolOptics(elm, ss_alb, asm_prm, ext_cff, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: ss_alb(*), asm_prm(*), ext_cff(*)
    integer(c_int), intent(out) :: status
    call ELMxxSetSnicarAerosolOptics_C(elm%ptr, c_loc(ss_alb), c_loc(asm_prm), &
                                       c_loc(ext_cff), status)
  end subroutine ELMxxSetSnicarAerosolOptics

  subroutine ELMxxSetForcAer(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetForcAer_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetForcAer

  subroutine ELMxxSetAlbgrd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbgrd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbgrd

  subroutine ELMxxSetAlbgri(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbgri_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbgri

  subroutine ELMxxSetAlbsod(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsod_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsod

  subroutine ELMxxSetAlbsoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsoi

  subroutine ELMxxSetAlbsndHst(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsndHst_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsndHst

  subroutine ELMxxSetAlbsniHst(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsniHst_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsniHst

  subroutine ELMxxSetTSoisnoSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTSoisnoSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTSoisnoSoi

  subroutine ELMxxSetMssBcphi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssBcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssBcphi

  subroutine ELMxxSetMssBcpho(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssBcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssBcpho

  subroutine ELMxxSetMssOcphi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssOcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssOcphi

  subroutine ELMxxSetMssOcpho(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssOcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssOcpho

  subroutine ELMxxSetMssDst1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssDst1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssDst1

  subroutine ELMxxSetMssDst2(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssDst2_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssDst2

  subroutine ELMxxSetMssDst3(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssDst3_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssDst3

  subroutine ELMxxSetMssDst4(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMssDst4_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMssDst4

  subroutine ELMxxSetSnwRds(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSnwRds_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSnwRds

  subroutine ELMxxGetTSoisnoSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetTSoisnoSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetTSoisnoSno

  subroutine ELMxxGetH2osoiLiqSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osoiLiqSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetH2osoiLiqSno

  subroutine ELMxxGetH2osoiIceSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osoiIceSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetH2osoiIceSno

  subroutine ELMxxGetDzSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetDzSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetDzSno

  subroutine ELMxxGetSnwRds(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetSnwRds_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetSnwRds

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssBcphi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssBcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssBcphi

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssBcpho(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssBcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssBcpho

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssOcphi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssOcphi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssOcphi

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssOcpho(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssOcpho_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssOcpho

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssDst1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssDst1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssDst1

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssDst2(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssDst2_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssDst2

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssDst3(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssDst3_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssDst3

  ! ELM order, like the setter: the C getter reflects the H7 storage.
  subroutine ELMxxGetMssDst4(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(out) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetMssDst4_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetMssDst4

  subroutine ELMxxSetTSoisnoSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTSoisnoSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTSoisnoSno

  subroutine ELMxxSetH2osoiLiqSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiLiqSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiLiqSno

  subroutine ELMxxSetH2osoiIceSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiIceSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiIceSno

  subroutine ELMxxSetDzSno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetDzSno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetDzSno

  subroutine ELMxxSetQflxSnofrzLyr(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxSnofrzLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetQflxSnofrzLyr

  subroutine ELMxxSetSnicarOptics(elm, ss_drc, asm_drc, ext_drc, &
                                  ss_dfs, asm_dfs, ext_dfs, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: ss_drc(*), asm_drc(*), ext_drc(*)
    real(c_double), target, intent(in) :: ss_dfs(*), asm_dfs(*), ext_dfs(*)
    integer(c_int), intent(out) :: status
    call ELMxxSetSnicarOptics_C(elm%ptr, c_loc(ss_drc), c_loc(asm_drc), &
         c_loc(ext_drc), c_loc(ss_dfs), c_loc(asm_dfs), c_loc(ext_dfs), status)
  end subroutine ELMxxSetSnicarOptics

  subroutine ELMxxSetSnowAgeTables(elm, tau, kappa, drdt0, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: tau(*), kappa(*), drdt0(*)
    integer(c_int), intent(out) :: status
    call ELMxxSetSnowAgeTables_C(elm%ptr, c_loc(tau), c_loc(kappa), &
                                 c_loc(drdt0), status)
  end subroutine ELMxxSetSnowAgeTables

  subroutine ELMxxSnowAgeGrainNatural(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxSnowAgeGrainNatural_C(elm%ptr, status)
  end subroutine ELMxxSnowAgeGrainNatural

  subroutine ELMxxSetFlxAbsdv(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsdv_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsdv

  subroutine ELMxxSetFlxAbsdn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsdn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsdn

  subroutine ELMxxSetFlxAbsiv(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsiv_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsiv

  subroutine ELMxxSetFlxAbsin(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsin_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsin

  ! --- Patch-level setters ---

  subroutine ELMxxSetPatchColumn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPatchColumn

  subroutine ELMxxSetForcSolad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetForcSolad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetForcSolad

  subroutine ELMxxSetForcSolai(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetForcSolai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetForcSolai

  subroutine ELMxxSetAlbd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbd

  subroutine ELMxxSetAlbi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbi

  subroutine ELMxxSetFabd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFabd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFabd

  subroutine ELMxxSetFabi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFabi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFabi

  subroutine ELMxxSetFtdd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFtdd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFtdd

  subroutine ELMxxSetFtid(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFtid_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFtid

  subroutine ELMxxSetFtii(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFtii_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFtii

  subroutine ELMxxSetElai(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetElai_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetElai

  subroutine ELMxxSetFsun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFsun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFsun

  ! --- Physics ---

  subroutine ELMxxComputeSurfaceRadiation(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceRadiation_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceRadiation

  ! --- Getters ---

  subroutine ELMxxGetFsa(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsa_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsa

  subroutine ELMxxGetFsr(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsr_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsr

  subroutine ELMxxGetSabv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabv

  subroutine ELMxxGetSabg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabg

  subroutine ELMxxGetParveg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetParveg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetParveg

  ! --- Urban landunit setters (1-D real) ---

  subroutine ELMxxSetUrbanCanyonHWR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanCanyonHWR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanCanyonHWR

  subroutine ELMxxSetUrbanWtRoadPerv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanWtRoadPerv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanWtRoadPerv

  subroutine ELMxxSetUrbanViewFactorSR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorSR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorSR

  subroutine ELMxxSetUrbanViewFactorSW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorSW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorSW

  subroutine ELMxxSetUrbanViewFactorWR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorWR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorWR

  subroutine ELMxxSetUrbanViewFactorRW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorRW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorRW

  subroutine ELMxxSetUrbanViewFactorWW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorWW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorWW

  subroutine ELMxxSetUrbanEmissivityRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanEmissivityRoof

  subroutine ELMxxSetUrbanEmissivityWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanEmissivityWall

  subroutine ELMxxSetUrbanEmissivityImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityImpRoad_C(elm%ptr, c_loc(values), length, &
                                          status)
  end subroutine ELMxxSetUrbanEmissivityImpRoad

  subroutine ELMxxSetUrbanEmissivityPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityPerRoad_C(elm%ptr, c_loc(values), length, &
                                          status)
  end subroutine ELMxxSetUrbanEmissivityPerRoad

  subroutine ELMxxSetUrbanTempRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempRoof

  subroutine ELMxxSetUrbanTempSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempSunWall

  subroutine ELMxxSetUrbanTempShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempShadeWall

  subroutine ELMxxSetUrbanTempImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempImpRoad

  subroutine ELMxxSetUrbanTempPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempPerRoad

  subroutine ELMxxSetUrbanForcLwDown(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcLwDown_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcLwDown

  subroutine ELMxxSetUrbanFracSnoRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFracSnoRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFracSnoRoof

  subroutine ELMxxSetUrbanFracSnoImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFracSnoImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFracSnoImpRoad

  subroutine ELMxxSetUrbanFracSnoPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFracSnoPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFracSnoPerRoad

  ! --- Urban landunit setters (2-D real) ---

  subroutine ELMxxSetUrbanForcSolad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcSolad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanForcSolad

  subroutine ELMxxSetUrbanForcSolai(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcSolai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanForcSolai

  subroutine ELMxxSetUrbanSabsDirRoof(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirRoof_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirRoof

  subroutine ELMxxSetUrbanSabsDifRoof(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifRoof_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifRoof

  subroutine ELMxxSetUrbanSabsDirSunWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirSunWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirSunWall

  subroutine ELMxxSetUrbanSabsDifSunWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifSunWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifSunWall

  subroutine ELMxxSetUrbanSabsDirShadeWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirShadeWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirShadeWall

  subroutine ELMxxSetUrbanSabsDifShadeWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifShadeWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifShadeWall

  subroutine ELMxxSetUrbanSabsDirImpRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirImpRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirImpRoad

  subroutine ELMxxSetUrbanSabsDifImpRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifImpRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifImpRoad

  subroutine ELMxxSetUrbanSabsDirPerRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirPerRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirPerRoad

  subroutine ELMxxSetUrbanSabsDifPerRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifPerRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifPerRoad

  ! --- Urban landunit getters (1-D real) ---

  subroutine ELMxxGetUrbanNetLwRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwRoof

  subroutine ELMxxGetUrbanNetLwSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwSunWall

  subroutine ELMxxGetUrbanNetLwShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwShadeWall

  subroutine ELMxxGetUrbanNetLwImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwImpRoad

  subroutine ELMxxGetUrbanNetLwPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwPerRoad

  subroutine ELMxxGetUrbanUpLwRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwRoof

  subroutine ELMxxGetUrbanUpLwSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwSunWall

  subroutine ELMxxGetUrbanUpLwShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwShadeWall

  subroutine ELMxxGetUrbanUpLwImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwImpRoad

  subroutine ELMxxGetUrbanUpLwPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwPerRoad

  subroutine ELMxxGetUrbanSabgRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgRoof

  subroutine ELMxxGetUrbanSabgSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgSunWall

  subroutine ELMxxGetUrbanSabgShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgShadeWall

  subroutine ELMxxGetUrbanSabgImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgImpRoad

  subroutine ELMxxGetUrbanSabgPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgPerRoad

  subroutine ELMxxGetUrbanFsaRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaRoof

  subroutine ELMxxGetUrbanFsaSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaSunWall

  subroutine ELMxxGetUrbanFsaShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaShadeWall

  subroutine ELMxxGetUrbanFsaImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaImpRoad

  subroutine ELMxxGetUrbanFsaPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaPerRoad

  subroutine ELMxxGetUrbanFsaURoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaURoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaURoof

  subroutine ELMxxGetUrbanFsaUSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUSunWall

  subroutine ELMxxGetUrbanFsaUShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUShadeWall

  subroutine ELMxxGetUrbanFsaUImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUImpRoad

  subroutine ELMxxGetUrbanFsaUPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUPerRoad

  ! --- Urban Physics ---

  subroutine ELMxxComputeUrbanRadiation(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeUrbanRadiation_C(elm%ptr, status)
  end subroutine ELMxxComputeUrbanRadiation

  ! ==================================================================
  !  CanopyHydrology — column-level setters
  ! ==================================================================

  subroutine ELMxxSetH2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2osno

  subroutine ELMxxSetIntSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetIntSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetIntSnow

  subroutine ELMxxSetFracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracSnoEff

  subroutine ELMxxSetH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2osfc

  subroutine ELMxxSetMicroSigma(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetMicroSigma_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetMicroSigma

  subroutine ELMxxSetNMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetNMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetNMelt

  subroutine ELMxxSetTGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTGrnd

  subroutine ELMxxSetDoCapsnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDoCapsnow

  subroutine ELMxxSetQflxSnowMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxSnowMelt

  subroutine ELMxxSetForcTCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcTCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcTCol

  ! CanopyHydrology — patch-level setters

  subroutine ELMxxSetEsai(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetEsai_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetEsai

  subroutine ELMxxSetDewmx(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDewmx_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDewmx

  subroutine ELMxxSetFracVegNosno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracVegNosno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracVegNosno

  subroutine ELMxxSetH2ocan(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2ocan

  subroutine ELMxxSetForcRain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcRain

  subroutine ELMxxSetForcSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcSnow

  subroutine ELMxxSetForcT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcT

  subroutine ELMxxSetWtcol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetWtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetWtcol

  subroutine ELMxxSetPatchItype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPatchItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPatchItype

  ! ==================================================================
  !  CanopyHydrology — column-level getters
  ! ==================================================================

  subroutine ELMxxGetH2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetH2osno

  subroutine ELMxxGetSnowDepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSnowDepth

  subroutine ELMxxGetIntSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetIntSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetIntSnow

  subroutine ELMxxGetQflxSnowMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSnowMelt

  subroutine ELMxxGetFracSno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFracSno

  subroutine ELMxxGetFracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFracSnoEff

  subroutine ELMxxGetFracH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFracH2osfc

  subroutine ELMxxGetH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetH2osfc

  subroutine ELMxxGetQflxRainGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxRainGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxRainGrnd

  subroutine ELMxxGetQflxSnowGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSnowGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSnowGrnd

  subroutine ELMxxGetSnl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSnl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSnl

  ! CanopyHydrology — patch-level getters

  subroutine ELMxxGetH2ocan(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetH2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetH2ocan

  subroutine ELMxxGetQflxPrecIntr(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxPrecIntr_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxPrecIntr

  subroutine ELMxxGetQflxPrecGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxPrecGrnd

  subroutine ELMxxGetQflxRainGrndPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxRainGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxRainGrndPatch

  subroutine ELMxxGetQflxSnowGrndPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSnowGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSnowGrndPatch

  subroutine ELMxxGetFwet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFwet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFwet

  subroutine ELMxxGetFdry(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFdry_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFdry

  ! ==================================================================
  !  CanopyHydrology — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopyHydrology(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyHydrology_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeCanopyHydrology

  ! ==================================================================
  !  CanopySunShadeFractions — Setters
  ! ==================================================================

  subroutine ELMxxSetTlaiZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTlaiZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTlaiZ

  subroutine ELMxxSetFsunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFsunZ

  subroutine ELMxxSetFabdSunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabdSunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabdSunZ

  subroutine ELMxxSetFabdShaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabdShaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabdShaZ

  subroutine ELMxxSetFabiSunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabiSunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabiSunZ

  subroutine ELMxxSetFabiShaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabiShaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabiShaZ

  subroutine ELMxxSetNrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetNrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetNrad

  ! ==================================================================
  !  CanopySunShadeFractions — Getters
  ! ==================================================================

  subroutine ELMxxGetParsunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetParsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetParsunZ

  subroutine ELMxxGetParshaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetParshaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetParshaZ

  subroutine ELMxxGetLaisunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaisunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaisunZ

  subroutine ELMxxGetLaishaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaishaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaishaZ

  subroutine ELMxxGetLaisun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaisun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaisun

  subroutine ELMxxGetLaisha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaisha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaisha

  ! ==================================================================
  !  CanopySunShadeFractions — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopySunShadeFractions(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopySunShadeFractions_C(elm%ptr, status)
  end subroutine ELMxxComputeCanopySunShadeFractions

  ! ==================================================================
  !  CanopyTemperature — Column-level setters
  ! ==================================================================

  subroutine ELMxxSetTH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTH2osfc

  subroutine ELMxxSetTSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTSoisno

  subroutine ELMxxSetH2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiLiq

  subroutine ELMxxSetH2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiIce

  subroutine ELMxxSetDz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetDz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetDz

  subroutine ELMxxSetWatsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetWatsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetWatsat

  subroutine ELMxxSetWatfc(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetWatfc_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetWatfc

  subroutine ELMxxSetSucsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSucsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSucsat

  subroutine ELMxxSetBsw(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetBsw_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetBsw

  subroutine ELMxxSetSmpmin(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSmpmin_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSmpmin

  subroutine ELMxxSetForcPbotCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcPbotCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcPbotCol

  subroutine ELMxxSetForcQCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcQCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcQCol

  subroutine ELMxxSetForcThCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcThCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcThCol

  ! ==================================================================
  !  CanopyTemperature — Patch-level setters
  ! ==================================================================

  subroutine ELMxxSetHtop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHtop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHtop

  subroutine ELMxxSetForcHgtPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcHgtPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcHgtPatch

  ! ==================================================================
  !  CanopyTemperature — PFT parameter setters
  ! ==================================================================

  subroutine ELMxxSetZ0mrPft(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZ0mrPft_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZ0mrPft

  subroutine ELMxxSetDisplarPft(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDisplarPft_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDisplarPft

  ! ==================================================================
  !  CanopyTemperature — Column-level getters
  ! ==================================================================

  subroutine ELMxxGetTGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTGrnd

  subroutine ELMxxGetEmg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEmg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEmg

  subroutine ELMxxGetHtvp(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHtvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHtvp

  subroutine ELMxxGetZii(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZii_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZii

  subroutine ELMxxGetZ0mg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0mg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0mg

  subroutine ELMxxGetZ0hg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0hg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0hg

  subroutine ELMxxGetZ0qg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0qg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0qg

  subroutine ELMxxGetQg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQg

  subroutine ELMxxGetQgSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQgSnow

  subroutine ELMxxGetQgSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQgSoil

  subroutine ELMxxGetQgH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQgH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQgH2osfc

  subroutine ELMxxGetDqgdT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetDqgdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetDqgdT

  subroutine ELMxxGetSoilalpha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSoilalpha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSoilalpha

  subroutine ELMxxGetSoilbeta(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSoilbeta_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSoilbeta

  subroutine ELMxxGetTSsbef(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetTSsbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetTSsbef

  subroutine ELMxxGetTH2osfcBef(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTH2osfcBef_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTH2osfcBef

  subroutine ELMxxGetThv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetThv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetThv

  ! ==================================================================
  !  CanopyTemperature — Patch-level getters
  ! ==================================================================

  subroutine ELMxxGetEmv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEmv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEmv

  subroutine ELMxxGetThm(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetThm_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetThm

  subroutine ELMxxGetZ0m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0m

  subroutine ELMxxGetZ0mv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0mv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0mv

  subroutine ELMxxGetZ0hv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0hv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0hv

  subroutine ELMxxGetZ0qv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0qv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0qv

  subroutine ELMxxGetDispla(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetDispla_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetDispla

  subroutine ELMxxGetForcHgtUPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcHgtUPatch

  subroutine ELMxxGetForcHgtTPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcHgtTPatch

  subroutine ELMxxGetForcHgtQPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcHgtQPatch

  subroutine ELMxxGetEflxShTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShTot

  subroutine ELMxxGetEflxLhTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxLhTot

  subroutine ELMxxGetCgrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetCgrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetCgrnd

  subroutine ELMxxGetCgrnds(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetCgrnds_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetCgrnds

  subroutine ELMxxGetCgrndl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetCgrndl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetCgrndl

  subroutine ELMxxGetQflxEvapTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapTot

  subroutine ELMxxGetQflxEvapVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapVeg

  subroutine ELMxxSetQflxTranVegCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxTranVegCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxTranVegCol

  subroutine ELMxxGetQflxTranVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxTranVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxTranVeg

  subroutine ELMxxGetEflxShVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShVeg

  ! ==================================================================
  !  CanopyTemperature — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopyTemperature(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyTemperature_C(elm%ptr, status)
  end subroutine ELMxxComputeCanopyTemperature

  ! ==================================================================
  !  CanopyTemperature → BareGroundFluxes bridge setters
  ! ==================================================================

  subroutine ELMxxSetThv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetThv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetThv

  subroutine ELMxxSetZii(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZii_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZii

  subroutine ELMxxSetEmg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetEmg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetEmg

  subroutine ELMxxSetHtvp(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHtvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHtvp

  subroutine ELMxxSetZ0mg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZ0mg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZ0mg

  subroutine ELMxxSetZ0hg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZ0hg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZ0hg

  subroutine ELMxxSetZ0qg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZ0qg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZ0qg

  subroutine ELMxxSetQg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQg

  subroutine ELMxxSetQgSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQgSnow

  subroutine ELMxxSetQgSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQgSoil

  subroutine ELMxxSetQgH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQgH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQgH2osfc

  subroutine ELMxxSetDqgdT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDqgdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDqgdT

  subroutine ELMxxSetSoilbeta(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSoilbeta_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSoilbeta

  subroutine ELMxxSetThm(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetThm_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetThm

  subroutine ELMxxSetForcHgtUPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcHgtUPatch

  subroutine ELMxxSetForcHgtTPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcHgtTPatch

  subroutine ELMxxSetForcHgtQPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcHgtQPatch

  subroutine ELMxxSetFracH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracH2osfc

  ! ==================================================================
  !  BareGroundFluxes — Setters
  ! ==================================================================

  subroutine ELMxxSetForcUCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcUCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcUCol

  subroutine ELMxxSetForcVCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcVCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcVCol

  subroutine ELMxxSetForcRhoCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcRhoCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcRhoCol

  subroutine ELMxxSetUgustCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUgustCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUgustCol

  ! ==================================================================
  !  BareGroundFluxes — Getters
  ! ==================================================================

  subroutine ELMxxGetRam1(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetRam1_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetRam1

  subroutine ELMxxGetTaux(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTaux_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTaux

  subroutine ELMxxGetTauy(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTauy_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTauy

  subroutine ELMxxGetEflxShGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShGrnd

  subroutine ELMxxGetEflxShSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShSnow

  subroutine ELMxxGetEflxShSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShSoil

  subroutine ELMxxGetEflxShH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShH2osfc

  subroutine ELMxxGetQflxEvapSoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapSoi

  subroutine ELMxxGetQflxEvSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvSnow

  subroutine ELMxxGetQflxSubSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSubSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSubSnow

  subroutine ELMxxGetQflxDewSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxDewSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxDewSnow

  subroutine ELMxxGetQflxDewSnowCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxDewSnowCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxDewSnowCol

  subroutine ELMxxGetQflxEvSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvSoil

  subroutine ELMxxGetQflxEvH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvH2osfc

  subroutine ELMxxGetDlrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetDlrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetDlrad

  subroutine ELMxxGetUlrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUlrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUlrad

  subroutine ELMxxGetTRef2m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTRef2m

  subroutine ELMxxGetTRef2mR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTRef2mR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTRef2mR

  subroutine ELMxxGetQRef2m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQRef2m

  subroutine ELMxxGetRhRef2m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetRhRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetRhRef2m

  subroutine ELMxxGetRhRef2mR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetRhRef2mR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetRhRef2mR

  ! ==================================================================
  !  BareGroundFluxes — Physics
  ! ==================================================================

  subroutine ELMxxComputeBareGroundFluxes(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeBareGroundFluxes_C(elm%ptr, status)
  end subroutine ELMxxComputeBareGroundFluxes

  ! ==================================================================
  !  CanopyFluxes — Setters
  ! ==================================================================

  subroutine ELMxxSetLaisun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLaisun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLaisun

  subroutine ELMxxSetLaisha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLaisha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLaisha

  subroutine ELMxxSetFwet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFwet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFwet

  subroutine ELMxxSetFdry(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFdry_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFdry

  subroutine ELMxxSetSabv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSabv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSabv

  subroutine ELMxxSetEmv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetEmv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetEmv

  subroutine ELMxxSetTVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTVeg

  subroutine ELMxxSetBtran(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetBtran_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetBtran

  subroutine ELMxxSetDleaf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDleaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDleaf

  subroutine ELMxxSetWoody(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetWoody_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetWoody


  subroutine ELMxxSetParsunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetParsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetParsunZ

  subroutine ELMxxSetParshaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetParshaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetParshaZ

  subroutine ELMxxSetDaylFactor(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDaylFactor_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDaylFactor

  subroutine ELMxxSetT10(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetT10_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetT10

  subroutine ELMxxSetOair(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetOair_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetOair

  subroutine ELMxxSetCair(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetCair_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetCair

  subroutine ELMxxSetVcmaxcintSun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetVcmaxcintSun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetVcmaxcintSun

  subroutine ELMxxSetVcmaxcintSha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetVcmaxcintSha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetVcmaxcintSha

  subroutine ELMxxSetPhotoUniform(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPhotoUniform_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPhotoUniform

  subroutine ELMxxSetPhotoPftParams(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetPhotoPftParams_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetPhotoPftParams

  subroutine ELMxxSetUsePhotosynthesis(elm, enable, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: enable
    integer(c_int), intent(out) :: status
    call ELMxxSetUsePhotosynthesis_C(elm%ptr, enable, status)
  end subroutine ELMxxSetUsePhotosynthesis

  subroutine ELMxxSetRssunIter(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRssunIter_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRssunIter

  subroutine ELMxxSetRsshaIter(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRsshaIter_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRsshaIter

  subroutine ELMxxSetForcLwradCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcLwradCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcLwradCol

  ! ==================================================================
  !  CanopyFluxes — Getters
  ! ==================================================================

  subroutine ELMxxGetTVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTVeg

  subroutine ELMxxGetBtran(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetBtran_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetBtran

  subroutine ELMxxGetAlbgrd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetAlbgrd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetAlbgrd

  subroutine ELMxxGetAlbgri(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetAlbgri_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetAlbgri

  subroutine ELMxxGetAlbsod(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetAlbsod_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetAlbsod

  subroutine ELMxxGetAlbsoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetAlbsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetAlbsoi

  subroutine ELMxxGetAlbd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetAlbd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetAlbd

  subroutine ELMxxGetAlbi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetAlbi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetAlbi

  subroutine ELMxxGetElai(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetElai_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetElai

  subroutine ELMxxComputeSatellitePhenologyNatural(elm, m1, m2, w1, w2, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in)  :: m1, m2
    real(c_double), intent(in)  :: w1, w2
    integer(c_int), intent(out) :: status
    call ELMxxComputeSatellitePhenologyNatural_C(elm%ptr, m1, m2, w1, w2, status)
  end subroutine ELMxxComputeSatellitePhenologyNatural

  subroutine ELMxxSetPhenActive(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPhenActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPhenActive

  subroutine ELMxxSetMonthlyLai(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMonthlyLai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMonthlyLai

  subroutine ELMxxSetMonthlySai(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMonthlySai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMonthlySai

  subroutine ELMxxSetMonthlyHtop(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMonthlyHtop_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMonthlyHtop

  subroutine ELMxxSetMonthlyHbot(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetMonthlyHbot_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetMonthlyHbot

  subroutine ELMxxComputePhotosynForcingNatural(elm, nstep, t10_period, &
                                               declin, co2_ppmv, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in)  :: nstep, t10_period
    real(c_double), intent(in)  :: declin, co2_ppmv
    integer(c_int), intent(out) :: status
    call ELMxxComputePhotosynForcingNatural_C(elm%ptr, nstep, t10_period, &
                                              declin, co2_ppmv, status)
  end subroutine ELMxxComputePhotosynForcingNatural

  subroutine ELMxxSetLatRad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLatRad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLatRad

  subroutine ELMxxSetMaxDayl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetMaxDayl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetMaxDayl

  subroutine ELMxxComputeSurfaceAlbedoNatural(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceAlbedoNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceAlbedoNatural

  subroutine ELMxxSetCoszen(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetCoszen_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetCoszen

  subroutine ELMxxComputeSnowWater(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSnowWater_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSnowWater

  subroutine ELMxxComputeSnowCompaction(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSnowCompaction_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSnowCompaction

  subroutine ELMxxComputeSnowLayers(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSnowLayers_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSnowLayers

  subroutine ELMxxUpdateGroundTemperatureNatural(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxUpdateGroundTemperatureNatural_C(elm%ptr, status)
  end subroutine ELMxxUpdateGroundTemperatureNatural

  subroutine ELMxxGetSweOld(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetSweOld_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetSweOld

  subroutine ELMxxGetImeltReal(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetImeltReal_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetImeltReal

  subroutine ELMxxGetForcRhoCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcRhoCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcRhoCol

  subroutine ELMxxGetQflxEvapGrndCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapGrndCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapGrndCol

  subroutine ELMxxGetQflxEvapGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapGrnd

  subroutine ELMxxGetHsSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHsSoil

  subroutine ELMxxGetHsTopSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHsTopSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHsTopSnow

  subroutine ELMxxGetHsH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHsH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHsH2osfc

  subroutine ELMxxGetDhsdT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetDhsdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetDhsdT

  subroutine ELMxxSetCellLatRad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetCellLatRad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetCellLatRad

  subroutine ELMxxSetCellLonRad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetCellLonRad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetCellLonRad

  subroutine ELMxxComputeForcingDerived(elm, jday, declin, compute_rho, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: jday, declin
    integer(c_int), intent(in) :: compute_rho
    integer(c_int), intent(out) :: status
    call ELMxxComputeForcingDerived_C(elm%ptr, jday, declin, compute_rho, status)
  end subroutine ELMxxComputeForcingDerived

  subroutine ELMxxAllocateCells(elm, numCells, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCells
    integer(c_int), intent(out) :: status
    call ELMxxAllocateCells_C(elm%ptr, numCells, status)
  end subroutine ELMxxAllocateCells

  subroutine ELMxxGatherNaturalForcing(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxGatherNaturalForcing_C(elm%ptr, status)
  end subroutine ELMxxGatherNaturalForcing

  subroutine ELMxxGatherNaturalStatics(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxGatherNaturalStatics_C(elm%ptr, status)
  end subroutine ELMxxGatherNaturalStatics

  subroutine ELMxxSetSoilColor(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSoilColor_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSoilColor

  subroutine ELMxxSetXl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetXl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetXl

  subroutine ELMxxSetRhol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRhol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRhol

  subroutine ELMxxSetRhos(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRhos_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRhos

  subroutine ELMxxSetTaul(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTaul_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTaul

  subroutine ELMxxSetTaus(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTaus_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTaus

  subroutine ELMxxComputeGroundHeatFluxAndDerivNatural(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeGroundHeatFluxAndDerivNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeGroundHeatFluxAndDerivNatural

  subroutine ELMxxSetGroundHeatFluxSb(elm, value, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: value
    integer(c_int), intent(out) :: status
    call ELMxxSetGroundHeatFluxSb_C(elm%ptr, value, status)
  end subroutine ELMxxSetGroundHeatFluxSb

  subroutine ELMxxComputeSoilMoistStressNatural(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilMoistStressNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilMoistStressNatural

  subroutine ELMxxSetRootfr(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRootfr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRootfr

  subroutine ELMxxSetSmpsc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSmpsc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSmpsc

  subroutine ELMxxSetSmpso(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSmpso_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSmpso

  subroutine ELMxxSetRootStressTcStress(elm, value, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: value
    integer(c_int), intent(out) :: status
    call ELMxxSetRootStressTcStress_C(elm%ptr, value, status)
  end subroutine ELMxxSetRootStressTcStress

  subroutine ELMxxSetRootrPatch(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRootrPatch_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRootrPatch

  subroutine ELMxxGetQflxInflCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxInflCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxInflCol

  subroutine ELMxxGetQflxTopSoilCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxTopSoilCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxTopSoilCol

  subroutine ELMxxGetFsat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsat

  subroutine ELMxxGetFcov(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFcov_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFcov

  subroutine ELMxxGetZwt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZwt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZwt

  subroutine ELMxxGetWtfact(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetWtfact_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetWtfact

  subroutine ELMxxGetEffPorosity(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetEffPorosity_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetEffPorosity

  subroutine ELMxxGetFracice(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetFracice_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetFracice

  subroutine ELMxxGetQflxSurfCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSurfCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSurfCol

  subroutine ELMxxGetQflxDrainCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxDrainCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxDrainCol

  subroutine ELMxxGetRb1(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetRb1_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetRb1

  subroutine ELMxxGetUstar(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUstar_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUstar

  subroutine ELMxxGetObu(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetObu_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetObu

  subroutine ELMxxGetUmPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUmPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUmPatch

  subroutine ELMxxGetRssun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetRssun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetRssun

  subroutine ELMxxGetRssha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetRssha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetRssha

  ! ==================================================================
  !  CanopyFluxes — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopyFluxes(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyFluxes_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeCanopyFluxes

  ! ==================================================================
  !  UrbanFluxes — Setters
  ! ==================================================================

  subroutine ELMxxSetUrbanForcT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcT

  subroutine ELMxxSetUrbanForcTh(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcTh_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcTh

  subroutine ELMxxSetUrbanForcQ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcQ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcQ

  subroutine ELMxxSetUrbanForcPbot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcPbot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcPbot

  subroutine ELMxxSetUrbanForcRho(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcRho_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcRho

  subroutine ELMxxSetUrbanForcU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcU

  subroutine ELMxxSetUrbanForcV(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcV_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcV

  subroutine ELMxxSetUrbanForcHgtU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcHgtU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcHgtU

  subroutine ELMxxSetUrbanForcHgtT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcHgtT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcHgtT

  subroutine ELMxxSetUrbanZ0Town(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanZ0Town_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanZ0Town

  subroutine ELMxxSetUrbanZDTown(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanZDTown_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanZDTown

  subroutine ELMxxSetUrbanHtRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanHtRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanHtRoof

  subroutine ELMxxSetUrbanWtRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanWtRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanWtRoof

  subroutine ELMxxSetUrbanWindHgtCanyon(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanWindHgtCanyon_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanWindHgtCanyon

  subroutine ELMxxSetUrbanFwetRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFwetRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFwetRoof

  subroutine ELMxxSetUrbanFwetImproad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFwetImproad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFwetImproad

  subroutine ELMxxSetUrbanTaf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTaf

  subroutine ELMxxSetUrbanQaf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanQaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanQaf

  ! ==================================================================
  !  UrbanFluxes — Getters
  ! ==================================================================

  subroutine ELMxxGetUrbanTaf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanTaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanTaf

  subroutine ELMxxGetUrbanQaf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanQaf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanQaf

  subroutine ELMxxGetUrbanUstar(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUstar_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUstar

  subroutine ELMxxGetUrbanCgrndsRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanCgrndsRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanCgrndsRoof

  subroutine ELMxxGetUrbanCgrndlRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanCgrndlRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanCgrndlRoof

  subroutine ELMxxGetUrbanCgrndsSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanCgrndsSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanCgrndsSunWall

  subroutine ELMxxGetUrbanCgrndsShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanCgrndsShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanCgrndsShadeWall

  subroutine ELMxxGetUrbanCgrndsImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanCgrndsImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanCgrndsImpRoad

  subroutine ELMxxGetUrbanCgrndsPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanCgrndsPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanCgrndsPerRoad

  subroutine ELMxxGetUrbanEflxShGrndRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanEflxShGrndRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanEflxShGrndRoof

  subroutine ELMxxGetUrbanEflxShGrndSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanEflxShGrndSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanEflxShGrndSunWall

  subroutine ELMxxGetUrbanEflxShGrndShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanEflxShGrndShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanEflxShGrndShadeWall

  subroutine ELMxxGetUrbanEflxShGrndImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanEflxShGrndImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanEflxShGrndImpRoad

  subroutine ELMxxGetUrbanEflxShGrndPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanEflxShGrndPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanEflxShGrndPerRoad

  subroutine ELMxxGetUrbanQflxEvapSoilRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanQflxEvapSoilRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanQflxEvapSoilRoof

  subroutine ELMxxGetUrbanQflxEvapSoilPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanQflxEvapSoilPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanQflxEvapSoilPerRoad

  subroutine ELMxxGetUrbanQflxTranEvapPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanQflxTranEvapPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanQflxTranEvapPerRoad

  ! ==================================================================
  !  UrbanFluxes — Physics
  ! ==================================================================

  subroutine ELMxxComputeUrbanFluxes(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeUrbanFluxes_C(elm%ptr, status)
  end subroutine ELMxxComputeUrbanFluxes

  ! ==================================================================
  !  SurfaceRadiation — Additional Getters
  ! ==================================================================

  subroutine ELMxxGetFsaR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsaR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsaR

  subroutine ELMxxGetFsun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsun

  subroutine ELMxxGetSabgSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabgSoil

  subroutine ELMxxGetSabgSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabgSnow

  subroutine ELMxxGetSabgPen(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabgPen_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabgPen

  subroutine ELMxxGetSabgLyr(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetSabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetSabgLyr

  subroutine ELMxxGetFsrVisD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsrVisD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsrVisD

  subroutine ELMxxGetFsrVisI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsrVisI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsrVisI

  subroutine ELMxxGetFsrNirD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsrNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsrNirD

  subroutine ELMxxGetFsrNirI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsrNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsrNirI

  subroutine ELMxxGetFsdsVisD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsdsVisD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsdsVisD

  subroutine ELMxxGetFsdsVisI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsdsVisI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsdsVisI

  subroutine ELMxxGetFsdsNirD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsdsNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsdsNirD

  subroutine ELMxxGetFsdsNirI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsdsNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsdsNirI

  subroutine ELMxxGetSubSurfAbsSW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSubSurfAbsSW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSubSurfAbsSW

  ! --- Shared-kernel wrappers ---

  subroutine ELMxxInitST(elm, numCols, dtime, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxInitST_C(elm%ptr, numCols, dtime, status)
  end subroutine ELMxxInitST

  subroutine ELMxxSetST_Snl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_Snl

  subroutine ELMxxSetST_T_h2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_T_h2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_T_h2osfc

  subroutine ELMxxSetST_H2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_H2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_H2osno

  subroutine ELMxxSetST_FracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_FracSnoEff

  subroutine ELMxxSetST_FracH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_FracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_FracH2osfc

  subroutine ELMxxSetST_H2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_H2osfc

  subroutine ELMxxSetST_DzH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_DzH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_DzH2osfc

  subroutine ELMxxSetST_Nlevbed(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Nlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_Nlevbed

  subroutine ELMxxSetST_HsSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_HsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_HsSoil

  subroutine ELMxxSetST_HsTopSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_HsTopSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_HsTopSnow

  subroutine ELMxxSetST_HsH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_HsH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_HsH2osfc

  subroutine ELMxxSetST_DhsdT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_DhsdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_DhsdT

  subroutine ELMxxSetST_EflxBot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_EflxBot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_EflxBot

  subroutine ELMxxSetST_ColItype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_ColItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_ColItype

  subroutine ELMxxSetST_ColIsSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_ColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_ColIsSoil

  subroutine ELMxxSetST_ColIsCrop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_ColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_ColIsCrop

  subroutine ELMxxSetST_LunItype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetST_LunItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetST_LunItype

  subroutine ELMxxSetST_Dz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Dz

  subroutine ELMxxSetST_Z(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Z_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Z

  subroutine ELMxxSetST_Zi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Zi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Zi

  subroutine ELMxxSetST_TSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_TSoisno

  subroutine ELMxxSetST_H2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_H2osoiLiq

  subroutine ELMxxSetST_H2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_H2osoiIce

  subroutine ELMxxSetST_Watsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Watsat

  subroutine ELMxxSetST_Tkmg(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Tkmg_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Tkmg

  subroutine ELMxxSetST_Tkdry(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Tkdry_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Tkdry

  subroutine ELMxxSetST_Tksatu(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Tksatu_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Tksatu

  subroutine ELMxxSetST_Csol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Csol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Csol

  subroutine ELMxxSetST_Sucsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Sucsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Sucsat

  subroutine ELMxxSetST_Bsw(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_Bsw_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_Bsw

  subroutine ELMxxSetST_SabgLyr(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetST_SabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetST_SabgLyr

  subroutine ELMxxGetST_TSoisnoOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetST_TSoisnoOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetST_TSoisnoOut

  subroutine ELMxxGetST_TH2osfcOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetST_TH2osfcOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetST_TH2osfcOut

  subroutine ELMxxGetST_H2osoiLiqOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetST_H2osoiLiqOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetST_H2osoiLiqOut

  subroutine ELMxxGetST_H2osoiIceOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetST_H2osoiIceOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetST_H2osoiIceOut

  subroutine ELMxxGetST_Xmf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetST_Xmf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetST_Xmf

  subroutine ELMxxGetST_TGrndOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetST_TGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetST_TGrndOut

  subroutine ELMxxGetST_EflxBuildingHeat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetST_EflxBuildingHeat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetST_EflxBuildingHeat

  subroutine ELMxxGetST_FactOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetST_FactOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetST_FactOut

  subroutine ELMxxGetST_FnOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetST_FnOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetST_FnOut

  subroutine ELMxxComputeSoilTemperature(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilTemperature_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilTemperature

  subroutine ELMxxInitSF( &
      elm, numCols, numPatches, numLandunits, numFilterC, numFilterP, dtime, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numLandunits
    integer(c_int), intent(in) :: numFilterC
    integer(c_int), intent(in) :: numFilterP
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxInitSF_C( &
        elm%ptr, numCols, numPatches, numLandunits, numFilterC, numFilterP, dtime, status)
  end subroutine ELMxxInitSF

  subroutine ELMxxSetSF_Snl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Snl

  subroutine ELMxxSetSF_ColItype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_ColItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_ColItype

  subroutine ELMxxSetSF_FracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_FracSnoEff

  subroutine ELMxxSetSF_FracSno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_FracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_FracSno

  subroutine ELMxxSetSF_FracH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_FracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_FracH2osfc

  subroutine ELMxxSetSF_H2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_H2osfc

  subroutine ELMxxSetSF_TGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_TGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_TGrnd

  subroutine ELMxxSetSF_TH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_TH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_TH2osfc

  subroutine ELMxxSetSF_TH2osfcBef(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_TH2osfcBef_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_TH2osfcBef

  subroutine ELMxxSetSF_Emg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Emg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Emg

  subroutine ELMxxSetSF_Htvp(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Htvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Htvp

  subroutine ELMxxSetSF_Xmf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Xmf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Xmf

  subroutine ELMxxSetSF_XmfH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_XmfH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_XmfH2osfc

  subroutine ELMxxSetSF_CH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_CH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_CH2osfc

  subroutine ELMxxSetSF_EflxBuildingHeat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxBuildingHeat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxBuildingHeat

  subroutine ELMxxSetSF_EflxH2osfcToSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxH2osfcToSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxH2osfcToSnow

  subroutine ELMxxSetSF_ForcLwrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_ForcLwrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_ForcLwrad

  subroutine ELMxxSetSF_DoCapsnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_DoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_DoCapsnow

  subroutine ELMxxSetSF_ColNpfts(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_ColNpfts_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_ColNpfts

  subroutine ELMxxSetSF_ColPfti(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_ColPfti_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_ColPfti

  subroutine ELMxxSetSF_H2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSF_H2osoiIce

  subroutine ELMxxSetSF_H2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSF_H2osoiLiq

  subroutine ELMxxSetSF_Tssbef(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Tssbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSF_Tssbef

  subroutine ELMxxSetSF_TSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSF_TSoisno

  subroutine ELMxxSetSF_Fact(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Fact_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSF_Fact

  subroutine ELMxxSetSF_PatchColumn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_PatchColumn

  subroutine ELMxxSetSF_PatchLandunit(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_PatchLandunit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_PatchLandunit

  subroutine ELMxxSetSF_FracVegNosno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_FracVegNosno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_FracVegNosno

  subroutine ELMxxSetSF_PatchActive(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_PatchActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_PatchActive

  subroutine ELMxxSetSF_IsOnSoilCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_IsOnSoilCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_IsOnSoilCol

  subroutine ELMxxSetSF_IsOnCropCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_IsOnCropCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_IsOnCropCol

  subroutine ELMxxSetSF_Wtcol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Wtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Wtcol

  subroutine ELMxxSetSF_SabgSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_SabgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_SabgSoil

  subroutine ELMxxSetSF_SabgSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_SabgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_SabgSnow

  subroutine ELMxxSetSF_Sabg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Sabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Sabg

  subroutine ELMxxSetSF_Dlrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Dlrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Dlrad

  subroutine ELMxxSetSF_Ulrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Ulrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Ulrad

  subroutine ELMxxSetSF_Cgrnds(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Cgrnds_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Cgrnds

  subroutine ELMxxSetSF_Cgrndl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Cgrndl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Cgrndl

  subroutine ELMxxSetSF_EflxShVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxShVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxShVeg

  subroutine ELMxxSetSF_QflxEvapVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxEvapVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxEvapVeg

  subroutine ELMxxSetSF_QflxTranVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxTranVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxTranVeg

  subroutine ELMxxSetSF_EflxWasteheat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxWasteheat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxWasteheat

  subroutine ELMxxSetSF_EflxHeatFromAc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxHeatFromAc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxHeatFromAc

  subroutine ELMxxSetSF_EflxTraffic(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxTraffic_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxTraffic

  subroutine ELMxxSetSF_Urbpoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_Urbpoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_Urbpoi

  subroutine ELMxxSetSF_FilterNolakec(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_FilterNolakec_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_FilterNolakec

  subroutine ELMxxSetSF_FilterNolakep(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_FilterNolakep_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_FilterNolakep

  subroutine ELMxxSetSF_EflxShGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxShGrnd

  subroutine ELMxxSetSF_QflxEvapSoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxEvapSoi

  subroutine ELMxxSetSF_QflxEvSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxEvSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxEvSnow

  subroutine ELMxxSetSF_QflxEvSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxEvSoil

  subroutine ELMxxSetSF_QflxEvH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxEvH2osfc

  subroutine ELMxxSetSF_EflxLwradOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxLwradOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxLwradOut

  subroutine ELMxxSetSF_EflxLwradNet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxLwradNet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxLwradNet

  subroutine ELMxxSetSF_EflxLwradNetU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_EflxLwradNetU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_EflxLwradNetU

  subroutine ELMxxSetSF_QflxSnwcpLiq(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxSnwcpLiq_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxSnwcpLiq

  subroutine ELMxxSetSF_QflxSnwcpIce(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSF_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSF_QflxSnwcpIce

  subroutine ELMxxGetSF_EflxShTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxShTot

  subroutine ELMxxGetSF_EflxShTotR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxShTotR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxShTotR

  subroutine ELMxxGetSF_EflxShTotU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxShTotU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxShTotU

  subroutine ELMxxGetSF_EflxLhTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLhTot

  subroutine ELMxxGetSF_EflxLhTotR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLhTotR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLhTotR

  subroutine ELMxxGetSF_EflxLhTotU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLhTotU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLhTotU

  subroutine ELMxxGetSF_EflxLhVege(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLhVege_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLhVege

  subroutine ELMxxGetSF_EflxLhVegt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLhVegt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLhVegt

  subroutine ELMxxGetSF_EflxLhGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLhGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLhGrnd

  subroutine ELMxxGetSF_EflxSoilGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxSoilGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxSoilGrnd

  subroutine ELMxxGetSF_EflxSoilGrndR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxSoilGrndR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxSoilGrndR

  subroutine ELMxxGetSF_EflxSoilGrndU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxSoilGrndU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxSoilGrndU

  subroutine ELMxxGetSF_EflxLwradNetR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLwradNetR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLwradNetR

  subroutine ELMxxGetSF_EflxLwradOutR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLwradOutR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLwradOutR

  subroutine ELMxxGetSF_EflxLwradOutU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLwradOutU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLwradOutU

  subroutine ELMxxGetSF_QflxEvapTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvapTot

  subroutine ELMxxGetSF_QflxEvapCan(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvapCan_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvapCan

  subroutine ELMxxGetSF_QflxEvapGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvapGrnd

  subroutine ELMxxGetSF_QflxSubSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxSubSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxSubSnow

  subroutine ELMxxGetSF_QflxDewSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxDewSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxDewSnow

  subroutine ELMxxGetSF_QflxDewGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxDewGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxDewGrnd

  subroutine ELMxxGetSF_ErrseiPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_ErrseiPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_ErrseiPatch

  subroutine ELMxxGetSF_ErrseiCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_ErrseiCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_ErrseiCol

  subroutine ELMxxGetSF_EflxShGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxShGrnd

  subroutine ELMxxGetSF_QflxEvapSoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvapSoi

  subroutine ELMxxGetSF_QflxEvSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvSnow

  subroutine ELMxxGetSF_QflxEvSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvSoil

  subroutine ELMxxGetSF_QflxEvH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxEvH2osfc

  subroutine ELMxxGetSF_EflxLwradOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLwradOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLwradOut

  subroutine ELMxxGetSF_EflxLwradNet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLwradNet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLwradNet

  subroutine ELMxxGetSF_EflxLwradNetU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_EflxLwradNetU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_EflxLwradNetU

  subroutine ELMxxGetSF_QflxSnwcpLiq(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxSnwcpLiq_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxSnwcpLiq

  subroutine ELMxxGetSF_QflxSnwcpIce(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSF_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSF_QflxSnwcpIce

  subroutine ELMxxComputeSoilFluxes(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilFluxes_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilFluxes

  subroutine ELMxxInitSRI(elm, numCols, numGridcells, numFilterHydro, numFilterUrban, dtime, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numGridcells
    integer(c_int), intent(in) :: numFilterHydro
    integer(c_int), intent(in) :: numFilterUrban
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxInitSRI_C( &
        elm%ptr, numCols, numGridcells, numFilterHydro, numFilterUrban, dtime, status)
  end subroutine ELMxxInitSRI

  subroutine ELMxxSetSRI_Ctype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Ctype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_Ctype

  subroutine ELMxxSetSRI_ColGridcell(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_ColGridcell

  subroutine ELMxxSetSRI_Snl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_Snl

  subroutine ELMxxSetSRI_Nlevbed(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Nlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_Nlevbed

  subroutine ELMxxSetSRI_ColIsSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_ColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_ColIsSoil

  subroutine ELMxxSetSRI_ColIsCrop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_ColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_ColIsCrop

  subroutine ELMxxSetSRI_Dz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSRI_Dz

  subroutine ELMxxSetSRI_Watsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSRI_Watsat

  subroutine ELMxxSetSRI_Hksat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Hksat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSRI_Hksat

  subroutine ELMxxSetSRI_H2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSRI_H2osoiLiq

  subroutine ELMxxSetSRI_H2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSRI_H2osoiIce

  subroutine ELMxxSetSRI_Wtfact(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Wtfact_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_Wtfact

  subroutine ELMxxSetSRI_Zwt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Zwt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_Zwt

  subroutine ELMxxSetSRI_ZwtPerched(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_ZwtPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_ZwtPerched

  subroutine ELMxxSetSRI_FrostTable(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_FrostTable_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_FrostTable

  subroutine ELMxxSetSRI_H2osfcThresh(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_H2osfcThresh_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_H2osfcThresh

  subroutine ELMxxSetSRI_TopoSlope(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_TopoSlope_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_TopoSlope

  subroutine ELMxxSetSRI_H2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_H2osfc

  subroutine ELMxxSetSRI_FracH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_FracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_FracH2osfc

  subroutine ELMxxSetSRI_FracH2osfcAct(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_FracH2osfcAct_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_FracH2osfcAct

  subroutine ELMxxSetSRI_FracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_FracSnoEff

  subroutine ELMxxSetSRI_QflxTopSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_QflxTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_QflxTopSoil

  subroutine ELMxxSetSRI_QflxEvapGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_QflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_QflxEvapGrnd

  subroutine ELMxxSetSRI_QflxFloodc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_QflxFloodc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_QflxFloodc

  subroutine ELMxxSetSRI_QflxSnowH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_QflxSnowH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_QflxSnowH2osfc

  subroutine ELMxxSetSRI_QflxEvSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_QflxEvSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_QflxEvSoil

  subroutine ELMxxSetSRI_QflxEvH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_QflxEvH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_QflxEvH2osfc

  subroutine ELMxxSetSRI_Fover(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_Fover_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_Fover

  subroutine ELMxxSetSRI_FilterHydrologyc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_FilterHydrologyc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_FilterHydrologyc

  subroutine ELMxxSetSRI_FilterUrbanc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSRI_FilterUrbanc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSRI_FilterUrbanc

  subroutine ELMxxGetSRI_QflxSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_QflxSurf

  subroutine ELMxxGetSRI_Fsat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_Fsat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_Fsat

  subroutine ELMxxGetSRI_Fcov(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_Fcov_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_Fcov

  subroutine ELMxxGetSRI_Fracice(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_Fracice_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetSRI_Fracice

  subroutine ELMxxGetSRI_Icefrac(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_Icefrac_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetSRI_Icefrac

  subroutine ELMxxGetSRI_EffPorosity(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_EffPorosity_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetSRI_EffPorosity

  subroutine ELMxxGetSRI_QflxInfl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_QflxInfl

  subroutine ELMxxGetSRI_QflxH2osfcSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_QflxH2osfcSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_QflxH2osfcSurf

  subroutine ELMxxGetSRI_QflxGrossInflSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_QflxGrossInflSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_QflxGrossInflSoil

  subroutine ELMxxGetSRI_QflxGrossEvapSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSRI_QflxGrossEvapSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSRI_QflxGrossEvapSoil

  subroutine ELMxxComputeSurfaceRunoffInfiltrationMixed(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceRunoffInfiltrationMixed_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceRunoffInfiltrationMixed

  subroutine ELMxxInitRWU(elm, numCols, numPatches, numFilterC, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numFilterC
    integer(c_int), intent(out) :: status
    call ELMxxInitRWU_C(elm%ptr, numCols, numPatches, numFilterC, status)
  end subroutine ELMxxInitRWU

  subroutine ELMxxSetRWU_Nlevbed(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_Nlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_Nlevbed

  subroutine ELMxxSetRWU_Npfts(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_Npfts_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_Npfts

  subroutine ELMxxSetRWU_Pfti(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_Pfti_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_Pfti

  subroutine ELMxxSetRWU_RootrPatch(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_RootrPatch_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetRWU_RootrPatch

  subroutine ELMxxSetRWU_QflxTranVegPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_QflxTranVegPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_QflxTranVegPatch

  subroutine ELMxxSetRWU_PatchWtcol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_PatchWtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_PatchWtcol

  subroutine ELMxxSetRWU_PatchActive(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_PatchActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_PatchActive

  subroutine ELMxxSetRWU_QflxTranVegCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_QflxTranVegCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_QflxTranVegCol

  subroutine ELMxxSetRWU_FilterHydrologyc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetRWU_FilterHydrologyc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetRWU_FilterHydrologyc

  subroutine ELMxxGetRWU_RootrCol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetRWU_RootrCol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetRWU_RootrCol

  subroutine ELMxxGetRWU_QflxRootsoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetRWU_QflxRootsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetRWU_QflxRootsoi

  subroutine ELMxxComputeRootWaterUpdate(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeRootWaterUpdate_C(elm%ptr, status)
  end subroutine ELMxxComputeRootWaterUpdate

  subroutine ELMxxInitHD(elm, numCols, numTopounits, numGridcells, numFilterC, dtime, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numTopounits
    integer(c_int), intent(in) :: numGridcells
    integer(c_int), intent(in) :: numFilterC
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxInitHD_C(elm%ptr, numCols, numTopounits, numGridcells, numFilterC, dtime, status)
  end subroutine ELMxxInitHD

  subroutine ELMxxSetHD_Ctype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_Ctype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_Ctype

  subroutine ELMxxSetHD_LunItype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_LunItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_LunItype

  subroutine ELMxxSetHD_LunUrbpoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_LunUrbpoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_LunUrbpoi

  subroutine ELMxxSetHD_ColIsSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ColIsSoil

  subroutine ELMxxSetHD_ColIsCrop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ColIsCrop

  subroutine ELMxxSetHD_ColActive(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ColActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ColActive

  subroutine ELMxxSetHD_ColTopounit(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ColTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ColTopounit

  subroutine ELMxxSetHD_ColGridcell(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ColGridcell

  subroutine ELMxxSetHD_H2ocan(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_H2ocan

  subroutine ELMxxSetHD_H2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_H2osno

  subroutine ELMxxSetHD_H2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_H2osfc

  subroutine ELMxxSetHD_Wa(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_Wa_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_Wa

  subroutine ELMxxSetHD_Begwb(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_Begwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_Begwb

  subroutine ELMxxSetHD_TotalPlantStoredH2o(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_TotalPlantStoredH2o_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_TotalPlantStoredH2o

  subroutine ELMxxSetHD_H2osoiLiqDepthIntg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2osoiLiqDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_H2osoiLiqDepthIntg

  subroutine ELMxxSetHD_H2osoiIceDepthIntg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2osoiIceDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_H2osoiIceDepthIntg

  subroutine ELMxxSetHD_Dz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetHD_Dz

  subroutine ELMxxSetHD_H2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetHD_H2osoiLiq

  subroutine ELMxxSetHD_H2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetHD_H2osoiIce

  subroutine ELMxxSetHD_QflxDrain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxDrain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxDrain

  subroutine ELMxxSetHD_QflxDrainPerched(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxDrainPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxDrainPerched

  subroutine ELMxxSetHD_QflxSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxSurf

  subroutine ELMxxSetHD_QflxH2osfcSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxH2osfcSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxH2osfcSurf

  subroutine ELMxxSetHD_QflxInfl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxInfl

  subroutine ELMxxSetHD_QflxRsubSat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxRsubSat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxRsubSat

  subroutine ELMxxSetHD_QflxLnd2ocn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxLnd2ocn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxLnd2ocn

  subroutine ELMxxSetHD_QflxQrgwl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxQrgwl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxQrgwl

  subroutine ELMxxSetHD_QflxEvapTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxEvapTot

  subroutine ELMxxSetHD_QflxSnwcpIce(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxSnwcpIce

  subroutine ELMxxSetHD_QflxIrrig(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxIrrig_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxIrrig

  subroutine ELMxxSetHD_FSurfCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_FSurfCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_FSurfCol

  subroutine ELMxxSetHD_ForcRain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ForcRain

  subroutine ELMxxSetHD_ForcSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_ForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_ForcSnow

  subroutine ELMxxSetHD_QflxFloodg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_QflxFloodg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_QflxFloodg

  subroutine ELMxxSetHD_FilterNolakec(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHD_FilterNolakec_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHD_FilterNolakec

  subroutine ELMxxGetHD_H2osoiVol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_H2osoiVol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetHD_H2osoiVol

  subroutine ELMxxGetHD_Endwb(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_Endwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_Endwb

  subroutine ELMxxGetHD_H2osoiLiqDepthIntg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_H2osoiLiqDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_H2osoiLiqDepthIntg

  subroutine ELMxxGetHD_H2osoiIceDepthIntg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_H2osoiIceDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_H2osoiIceDepthIntg

  subroutine ELMxxGetHD_QflxDrain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxDrain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxDrain

  subroutine ELMxxGetHD_QflxDrainPerched(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxDrainPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxDrainPerched

  subroutine ELMxxGetHD_QflxSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxSurf

  subroutine ELMxxGetHD_QflxH2osfcSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxH2osfcSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxH2osfcSurf

  subroutine ELMxxGetHD_QflxInfl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxInfl

  subroutine ELMxxGetHD_QflxRsubSat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxRsubSat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxRsubSat

  subroutine ELMxxGetHD_QflxLnd2ocn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxLnd2ocn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxLnd2ocn

  subroutine ELMxxGetHD_QflxQrgwl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxQrgwl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxQrgwl

  subroutine ELMxxGetHD_QflxRunoff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxRunoff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxRunoff

  subroutine ELMxxGetHD_QflxRunoffU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxRunoffU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxRunoffU

  subroutine ELMxxGetHD_QflxRunoffR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxRunoffR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxRunoffR

  subroutine ELMxxGetHD_QflxSnwcpIce(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxSnwcpIce

  subroutine ELMxxGetHD_QflxGlciceFrz(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxGlciceFrz_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxGlciceFrz

  subroutine ELMxxGetHD_QflxIrrDemand(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHD_QflxIrrDemand_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHD_QflxIrrDemand

  subroutine ELMxxComputeHydrologyDrainage(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeHydrologyDrainage_C(elm%ptr, status)
  end subroutine ELMxxComputeHydrologyDrainage

  subroutine ELMxxInitLF(elm, numCols, numPatches, numTopounits, numGridcells, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numTopounits
    integer(c_int), intent(in) :: numGridcells
    integer(c_int), intent(out) :: status
    call ELMxxInitLF_C(elm%ptr, numCols, numPatches, numTopounits, numGridcells, status)
  end subroutine ELMxxInitLF

  subroutine ELMxxSetLF_PatchColumn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_PatchColumn

  subroutine ELMxxSetLF_PatchTopounit(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_PatchTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_PatchTopounit

  subroutine ELMxxSetLF_ColGridcell(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ColGridcell

  subroutine ELMxxSetLF_Snl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Snl

  subroutine ELMxxSetLF_TGrndIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_TGrndIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_TGrndIn

  subroutine ELMxxSetLF_Lakedepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Lakedepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Lakedepth

  subroutine ELMxxSetLF_Lakefetch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Lakefetch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Lakefetch

  subroutine ELMxxSetLF_Savedtke1(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Savedtke1_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Savedtke1

  subroutine ELMxxSetLF_UstLakeIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_UstLakeIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_UstLakeIn

  subroutine ELMxxSetLF_Z0mgColIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Z0mgColIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Z0mgColIn

  subroutine ELMxxSetLF_Dz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_Dz

  subroutine ELMxxSetLF_DzLake(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_DzLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_DzLake

  subroutine ELMxxSetLF_TLake(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_TLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_TLake

  subroutine ELMxxSetLF_TSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_TSoisno

  subroutine ELMxxSetLF_H2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_H2osoiLiq

  subroutine ELMxxSetLF_H2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_H2osoiIce

  subroutine ELMxxSetLF_Sabg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Sabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Sabg

  subroutine ELMxxSetLF_ForcHgtUPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcHgtUPatch

  subroutine ELMxxSetLF_ForcHgtTPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcHgtTPatch

  subroutine ELMxxSetLF_ForcHgtQPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcHgtQPatch

  subroutine ELMxxSetLF_FsdsNirD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_FsdsNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_FsdsNirD

  subroutine ELMxxSetLF_FsdsNirI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_FsdsNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_FsdsNirI

  subroutine ELMxxSetLF_FsrNirD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_FsrNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_FsrNirD

  subroutine ELMxxSetLF_FsrNirI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_FsrNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_FsrNirI

  subroutine ELMxxSetLF_SabgLyr(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_SabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLF_SabgLyr

  subroutine ELMxxSetLF_ForcT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcT

  subroutine ELMxxSetLF_ForcTh(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcTh_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcTh

  subroutine ELMxxSetLF_ForcQ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcQ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcQ

  subroutine ELMxxSetLF_ForcPbot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcPbot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcPbot

  subroutine ELMxxSetLF_ForcRho(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcRho_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcRho

  subroutine ELMxxSetLF_ForcU(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcU_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcU

  subroutine ELMxxSetLF_ForcV(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcV_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcV

  subroutine ELMxxSetLF_ForcLwrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcLwrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcLwrad

  subroutine ELMxxSetLF_ForcRain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcRain

  subroutine ELMxxSetLF_ForcSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_ForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_ForcSnow

  subroutine ELMxxSetLF_Lat(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLF_Lat_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLF_Lat

  subroutine ELMxxGetLF_TGrndOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_TGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_TGrndOut

  subroutine ELMxxGetLF_Z0mgColOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Z0mgColOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Z0mgColOut

  subroutine ELMxxGetLF_Z0hgCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Z0hgCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Z0hgCol

  subroutine ELMxxGetLF_Z0qgCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Z0qgCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Z0qgCol

  subroutine ELMxxGetLF_UstLakeOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_UstLakeOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_UstLakeOut

  subroutine ELMxxGetLF_Betaprime(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Betaprime_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Betaprime

  subroutine ELMxxGetLF_Ks(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Ks_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Ks

  subroutine ELMxxGetLF_Ws(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Ws_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Ws

  subroutine ELMxxGetLF_LakeRaw(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_LakeRaw_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_LakeRaw

  subroutine ELMxxGetLF_EflxShGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxShGrnd

  subroutine ELMxxGetLF_EflxShTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxShTot

  subroutine ELMxxGetLF_EflxLhGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxLhGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxLhGrnd

  subroutine ELMxxGetLF_EflxLhTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxLhTot

  subroutine ELMxxGetLF_EflxLwradOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxLwradOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxLwradOut

  subroutine ELMxxGetLF_EflxLwradNet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxLwradNet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxLwradNet

  subroutine ELMxxGetLF_EflxGnet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxGnet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxGnet

  subroutine ELMxxGetLF_EflxSoilGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_EflxSoilGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_EflxSoilGrnd

  subroutine ELMxxGetLF_Taux(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Taux_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Taux

  subroutine ELMxxGetLF_Tauy(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Tauy_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Tauy

  subroutine ELMxxGetLF_QflxEvapSoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_QflxEvapSoi

  subroutine ELMxxGetLF_QflxEvapTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_QflxEvapTot

  subroutine ELMxxGetLF_QflxPrecGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_QflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_QflxPrecGrnd

  subroutine ELMxxGetLF_Ram1(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Ram1_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Ram1

  subroutine ELMxxGetLF_Ram1Lake(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_Ram1Lake_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_Ram1Lake

  subroutine ELMxxGetLF_TRef2m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_TRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_TRef2m

  subroutine ELMxxGetLF_QRef2m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_QRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_QRef2m

  subroutine ELMxxGetLF_RhRef2m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_RhRef2m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_RhRef2m

  subroutine ELMxxGetLF_TVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_TVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_TVeg

  subroutine ELMxxGetLF_SabgChk(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLF_SabgChk_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLF_SabgChk

  subroutine ELMxxComputeLakeFluxes(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeLakeFluxes_C(elm%ptr, status)
  end subroutine ELMxxComputeLakeFluxes

  subroutine ELMxxInitLT(elm, numCols, numPatches, dtime, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxInitLT_C(elm%ptr, numCols, numPatches, dtime, status)
  end subroutine ELMxxInitLT

  subroutine ELMxxSetLT_PatchColumn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_PatchColumn

  subroutine ELMxxSetLT_Snl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_Snl

  subroutine ELMxxSetLT_Lakedepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Lakedepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_Lakedepth

  subroutine ELMxxSetLT_Etal(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Etal_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_Etal

  subroutine ELMxxSetLT_Ks(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Ks_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_Ks

  subroutine ELMxxSetLT_Ws(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Ws_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_Ws

  subroutine ELMxxSetLT_LakeRaw(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_LakeRaw_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_LakeRaw

  subroutine ELMxxSetLT_TGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_TGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_TGrnd

  subroutine ELMxxSetLT_H2osnoIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_H2osnoIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_H2osnoIn

  subroutine ELMxxSetLT_SnowDepthIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_SnowDepthIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_SnowDepthIn

  subroutine ELMxxSetLT_DzLake(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_DzLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_DzLake

  subroutine ELMxxSetLT_ZLake(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_ZLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_ZLake

  subroutine ELMxxSetLT_Dz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Dz

  subroutine ELMxxSetLT_Z(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Z_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Z

  subroutine ELMxxSetLT_Zi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Zi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Zi

  subroutine ELMxxSetLT_TLakeIn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_TLakeIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_TLakeIn

  subroutine ELMxxSetLT_TSoisnoIn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_TSoisnoIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_TSoisnoIn

  subroutine ELMxxSetLT_LakeIcefracIn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_LakeIcefracIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_LakeIcefracIn

  subroutine ELMxxSetLT_H2osoiLiqIn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_H2osoiLiqIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_H2osoiLiqIn

  subroutine ELMxxSetLT_H2osoiIceIn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_H2osoiIceIn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_H2osoiIceIn

  subroutine ELMxxSetLT_Watsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Watsat

  subroutine ELMxxSetLT_Tksatu(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Tksatu_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Tksatu

  subroutine ELMxxSetLT_Tkmg(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Tkmg_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Tkmg

  subroutine ELMxxSetLT_Tkdry(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Tkdry_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Tkdry

  subroutine ELMxxSetLT_Csol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Csol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_Csol

  subroutine ELMxxSetLT_Sabg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_Sabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_Sabg

  subroutine ELMxxSetLT_FsdsNirD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_FsdsNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_FsdsNirD

  subroutine ELMxxSetLT_FsdsNirI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_FsdsNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_FsdsNirI

  subroutine ELMxxSetLT_FsrNirD(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_FsrNirD_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_FsrNirD

  subroutine ELMxxSetLT_FsrNirI(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_FsrNirI_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_FsrNirI

  subroutine ELMxxSetLT_EflxGnetIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_EflxGnetIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_EflxGnetIn

  subroutine ELMxxSetLT_EflxShTotIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_EflxShTotIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_EflxShTotIn

  subroutine ELMxxSetLT_EflxShGrndIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_EflxShGrndIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_EflxShGrndIn

  subroutine ELMxxSetLT_EflxSoilGrndIn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_EflxSoilGrndIn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLT_EflxSoilGrndIn

  subroutine ELMxxSetLT_SabgLyr(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLT_SabgLyr_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLT_SabgLyr

  subroutine ELMxxGetLT_LakeIcethick(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_LakeIcethick_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_LakeIcethick

  subroutine ELMxxGetLT_Savedtke1(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_Savedtke1_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_Savedtke1

  subroutine ELMxxGetLT_Betaprime(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_Betaprime_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_Betaprime

  subroutine ELMxxGetLT_Lakeresist(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_Lakeresist_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_Lakeresist

  subroutine ELMxxGetLT_HcSoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_HcSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_HcSoi

  subroutine ELMxxGetLT_HcSoisno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_HcSoisno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_HcSoisno

  subroutine ELMxxGetLT_Errsoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_Errsoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_Errsoi

  subroutine ELMxxGetLT_H2osnoOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_H2osnoOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_H2osnoOut

  subroutine ELMxxGetLT_SnowDepthOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_SnowDepthOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_SnowDepthOut

  subroutine ELMxxGetLT_QflxSnofrzCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_QflxSnofrzCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_QflxSnofrzCol

  subroutine ELMxxGetLT_QflxSnomelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_QflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_QflxSnomelt

  subroutine ELMxxGetLT_QflxSnowMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_QflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_QflxSnowMelt

  subroutine ELMxxGetLT_EflxSnomelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_EflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_EflxSnomelt

  subroutine ELMxxGetLT_TLakeOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_TLakeOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLT_TLakeOut

  subroutine ELMxxGetLT_TSoisnoOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_TSoisnoOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLT_TSoisnoOut

  subroutine ELMxxGetLT_LakeIcefracOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_LakeIcefracOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLT_LakeIcefracOut

  subroutine ELMxxGetLT_H2osoiLiqOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_H2osoiLiqOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLT_H2osoiLiqOut

  subroutine ELMxxGetLT_H2osoiIceOut(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_H2osoiIceOut_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLT_H2osoiIceOut

  subroutine ELMxxGetLT_FracIceold(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_FracIceold_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLT_FracIceold

  subroutine ELMxxGetLT_EflxShTotOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_EflxShTotOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_EflxShTotOut

  subroutine ELMxxGetLT_EflxShGrndOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_EflxShGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_EflxShGrndOut

  subroutine ELMxxGetLT_EflxSoilGrndOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_EflxSoilGrndOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_EflxSoilGrndOut

  subroutine ELMxxGetLT_EflxGnetOut(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLT_EflxGnetOut_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLT_EflxGnetOut

  subroutine ELMxxComputeLakeTemperature(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeLakeTemperature_C(elm%ptr, status)
  end subroutine ELMxxComputeLakeTemperature

  subroutine ELMxxInitLH(elm, numCols, numPatches, numTopounits, numGridcells, dtime, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(in) :: numTopounits
    integer(c_int), intent(in) :: numGridcells
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxInitLH_C(elm%ptr, numCols, numPatches, numTopounits, numGridcells, dtime, status)
  end subroutine ELMxxInitLH

  subroutine ELMxxAllocateLakeState(elm, numCols, numPatches, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols
    integer(c_int), intent(in) :: numPatches
    integer(c_int), intent(out) :: status
    call ELMxxAllocateLakeState_C(elm%ptr, numCols, numPatches, status)
  end subroutine ELMxxAllocateLakeState

  subroutine ELMxxSetLH_PatchColumn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_PatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_PatchColumn

  subroutine ELMxxSetLH_PatchTopounit(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_PatchTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_PatchTopounit

  subroutine ELMxxSetLH_ColTopounit(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_ColTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_ColTopounit

  subroutine ELMxxSetLH_ColGridcell(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_ColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_ColGridcell

  subroutine ELMxxSetLH_ForcRain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_ForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_ForcRain

  subroutine ELMxxSetLH_ForcSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_ForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_ForcSnow

  subroutine ELMxxSetLH_ForcT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_ForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_ForcT

  subroutine ELMxxSetLH_QflxFloodg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_QflxFloodg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_QflxFloodg

  subroutine ELMxxSetLH_Snl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Snl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_Snl

  subroutine ELMxxSetLH_DoCapsnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_DoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_DoCapsnow

  subroutine ELMxxSetLH_H2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_H2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_H2osno

  subroutine ELMxxSetLH_SnowDepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_SnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_SnowDepth

  subroutine ELMxxSetLH_TGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_TGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_TGrnd

  subroutine ELMxxSetLH_Begwb(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Begwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_Begwb

  subroutine ELMxxSetLH_H2osoiLiqDepthIntg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_H2osoiLiqDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_H2osoiLiqDepthIntg

  subroutine ELMxxSetLH_H2osoiIceDepthIntg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_H2osoiIceDepthIntg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_H2osoiIceDepthIntg

  subroutine ELMxxSetLH_QflxSnomelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_QflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_QflxSnomelt

  subroutine ELMxxSetLH_QflxSnowMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_QflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_QflxSnowMelt

  subroutine ELMxxSetLH_EflxSnomelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_EflxSnomelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_EflxSnomelt

  subroutine ELMxxSetLH_Dz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Dz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_Dz

  subroutine ELMxxSetLH_Z(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Z_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_Z

  subroutine ELMxxSetLH_Zi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Zi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_Zi

  subroutine ELMxxSetLH_H2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_H2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_H2osoiLiq

  subroutine ELMxxSetLH_H2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_H2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_H2osoiIce

  subroutine ELMxxSetLH_TSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_TSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_TSoisno

  subroutine ELMxxSetLH_FracIceold(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_FracIceold_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_FracIceold

  subroutine ELMxxSetLH_SnwRds(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_SnwRds_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_SnwRds

  subroutine ELMxxSetLH_Watsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Watsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_Watsat

  subroutine ELMxxSetLH_DzLake(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_DzLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_DzLake

  subroutine ELMxxSetLH_TLake(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_TLake_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_TLake

  subroutine ELMxxSetLH_LakeIcefrac(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_LakeIcefrac_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_LakeIcefrac

  subroutine ELMxxSetLH_Imelt(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_Imelt_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetLH_Imelt

  subroutine ELMxxSetLH_QflxEvapSoi(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_QflxEvapSoi_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_QflxEvapSoi

  subroutine ELMxxSetLH_QflxEvapTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_QflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_QflxEvapTot

  subroutine ELMxxSetLH_EflxShTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_EflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_EflxShTot

  subroutine ELMxxSetLH_EflxShGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_EflxShGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_EflxShGrnd

  subroutine ELMxxSetLH_EflxSoilGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_EflxSoilGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_EflxSoilGrnd

  subroutine ELMxxSetLH_EflxGnet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetLH_EflxGnet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLH_EflxGnet

  subroutine ELMxxGetLH_Endwb(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_Endwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_Endwb

  subroutine ELMxxGetLH_QflxQrgwl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxQrgwl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxQrgwl

  subroutine ELMxxGetLH_QflxRunoff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxRunoff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxRunoff

  subroutine ELMxxGetLH_QflxSurf(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxSurf_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxSurf

  subroutine ELMxxGetLH_QflxDrain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxDrain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxDrain

  subroutine ELMxxGetLH_QflxTopSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxTopSoil

  subroutine ELMxxGetLH_QflxSlTopSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxSlTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxSlTopSoil

  subroutine ELMxxGetLH_QflxFloodc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxFloodc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxFloodc

  subroutine ELMxxGetLH_QflxInfl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxInfl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxInfl

  subroutine ELMxxGetLH_Snowice(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_Snowice_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_Snowice

  subroutine ELMxxGetLH_Snowliq(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_Snowliq_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_Snowliq

  subroutine ELMxxGetLH_H2osnoTop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_H2osnoTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_H2osnoTop

  subroutine ELMxxGetLH_FracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_FracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_FracSnoEff

  subroutine ELMxxGetLH_SnotTop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_SnotTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_SnotTop

  subroutine ELMxxGetLH_DTdzTop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_DTdzTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_DTdzTop

  subroutine ELMxxGetLH_SnwRdsTop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_SnwRdsTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_SnwRdsTop

  subroutine ELMxxGetLH_SnoLiqTop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_SnoLiqTop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_SnoLiqTop

  subroutine ELMxxGetLH_H2osoiVol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_H2osoiVol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetLH_H2osoiVol

  subroutine ELMxxGetLH_QflxPrecGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxPrecGrnd

  subroutine ELMxxGetLH_QflxSnowGrndPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxSnowGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxSnowGrndPatch

  subroutine ELMxxGetLH_QflxRainGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxRainGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxRainGrnd

  subroutine ELMxxGetLH_QflxEvapGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxEvapGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxEvapGrnd

  subroutine ELMxxGetLH_QflxSubSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxSubSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxSubSnow

  subroutine ELMxxGetLH_QflxDewSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxDewSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxDewSnow

  subroutine ELMxxGetLH_QflxDewGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxDewGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxDewGrnd

  subroutine ELMxxGetLH_QflxSnwcpIce(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxSnwcpIce_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxSnwcpIce

  subroutine ELMxxGetLH_QflxSnwcpLiq(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_QflxSnwcpLiq_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_QflxSnwcpLiq

  subroutine ELMxxGetLH_EflxGrndLake(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLH_EflxGrndLake_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLH_EflxGrndLake

  subroutine ELMxxComputeLakeHydrology(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeLakeHydrology_C(elm%ptr, status)
  end subroutine ELMxxComputeLakeHydrology

  ! ── Shared-metadata + global col/lun setters ───────────────────────────────

  subroutine ELMxxInitSharedMetadata(elm, numTopounits, numGridcells, &
      numNolakec, numNolakep, numHydrologyCols, dtime, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(in)  :: numTopounits, numGridcells
    integer(c_int),  intent(in)  :: numNolakec, numNolakep
    integer(c_int),  intent(in)  :: numHydrologyCols
    real(c_double),  intent(in)  :: dtime
    integer(c_int),  intent(out) :: status
    call ELMxxInitSharedMetadata_C(elm%ptr, numTopounits, numGridcells, &
        numNolakec, numNolakep, numHydrologyCols, dtime, status)
  end subroutine ELMxxInitSharedMetadata

  subroutine ELMxxSetColItype(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetColItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColItype

  subroutine ELMxxSetColIsSoil(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetColIsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColIsSoil

  subroutine ELMxxSetColIsCrop(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetColIsCrop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColIsCrop

  subroutine ELMxxSetColActive(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetColActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColActive

  subroutine ELMxxSetLunItype(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetLunItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetLunItype


  subroutine ELMxxSetColTopounit(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetColTopounit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColTopounit

  subroutine ELMxxSetColGridcell(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetColGridcell_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColGridcell

  subroutine ELMxxSetDzSoi(elm, values, sz, status)
    type(ELMxxType),        intent(in)  :: elm
    real(c_double), target, intent(in)  :: values(*)
    integer(c_int),         intent(in)  :: sz(2)
    integer(c_int),         intent(out) :: status
    call ELMxxSetDzSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetDzSoi

  subroutine ELMxxSetSharedFilterNolakec(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetSharedFilterNolakec_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedFilterNolakec

  subroutine ELMxxSetSharedFilterNolakep(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetSharedFilterNolakep_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedFilterNolakep

  subroutine ELMxxSetSharedFilterHydrologyc(elm, values, length, status)
    type(ELMxxType),       intent(in)  :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int),        intent(in)  :: length
    integer(c_int),        intent(out) :: status
    call ELMxxSetSharedFilterHydrologyc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedFilterHydrologyc


  ! ── Natural-domain compute wrappers ──────────────────────────────────────────

  subroutine ELMxxComputeSoilTemperatureNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeSoilTemperatureNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilTemperatureNatural

  subroutine ELMxxComputeSoilFluxesNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeSoilFluxesNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilFluxesNatural

  subroutine ELMxxComputeSurfaceRunoffInfiltration(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeSurfaceRunoffInfiltration_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceRunoffInfiltration

  subroutine ELMxxComputeRootWaterUpdateNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeRootWaterUpdateNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeRootWaterUpdateNatural

  subroutine ELMxxGetWaterInventoryNatural(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetWaterInventoryNatural_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetWaterInventoryNatural

  subroutine ELMxxComputeWaterBalanceCheckNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeWaterBalanceCheckNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeWaterBalanceCheckNatural

  subroutine ELMxxComputeBeginWaterBalanceNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeBeginWaterBalanceNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeBeginWaterBalanceNatural

  subroutine ELMxxComputeWaterTableNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeWaterTableNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeWaterTableNatural

  subroutine ELMxxComputeHydrologyDrainageNatural(elm, status)
    type(ELMxxType), intent(in)  :: elm
    integer(c_int),  intent(out) :: status
    call ELMxxComputeHydrologyDrainageNatural_C(elm%ptr, status)
  end subroutine ELMxxComputeHydrologyDrainageNatural


  ! ---- Shared-kernel / naturalCol wrappers (see the interface block) ----
  subroutine ELMxxGetTH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTH2osfc
  subroutine ELMxxGetTSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetTSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetTSoisno
  subroutine ELMxxSetBegwb(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetBegwb_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetBegwb
  subroutine ELMxxSetColNpfts(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetColNpfts_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColNpfts
  subroutine ELMxxSetColPfti(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetColPfti_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetColPfti
  subroutine ELMxxSetCsol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetCsol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetCsol
  subroutine ELMxxSetDhsdT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDhsdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDhsdT
  subroutine ELMxxSetDzH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDzH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDzH2osfc
  subroutine ELMxxSetDzP1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetDzP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetDzP1
  subroutine ELMxxSetEflxBot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetEflxBot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetEflxBot
  subroutine ELMxxSetFSurfCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFSurfCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFSurfCol
  subroutine ELMxxSetFracH2osfcAct(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracH2osfcAct_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracH2osfcAct
  subroutine ELMxxSetFrostTable(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFrostTable_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFrostTable
  subroutine ELMxxSetH2ocanCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2ocanCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2ocanCol
  subroutine ELMxxSetH2osfcThresh(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osfcThresh_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2osfcThresh
  subroutine ELMxxSetH2osoiIceP1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiIceP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiIceP1
  subroutine ELMxxSetH2osoiIceSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiIceSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiIceSoi
  subroutine ELMxxSetH2osoiLiqP1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiLiqP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiLiqP1
  subroutine ELMxxSetH2osoiLiqSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiLiqSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiLiqSoi
  subroutine ELMxxSetH2osoiVol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiVol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiVol
  subroutine ELMxxSetHksat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetHksat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetHksat
  subroutine ELMxxSetHsH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHsH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHsH2osfc
  subroutine ELMxxSetHsSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHsSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHsSoil
  subroutine ELMxxSetHsTopSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHsTopSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHsTopSnow
  subroutine ELMxxSetIsOnCropCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetIsOnCropCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetIsOnCropCol
  subroutine ELMxxSetIsOnSoilCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetIsOnSoilCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetIsOnSoilCol
  subroutine ELMxxSetNlevbed(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetNlevbed_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetNlevbed
  subroutine ELMxxSetPatchActive(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPatchActive_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPatchActive
  subroutine ELMxxSetPatchLandunit(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPatchLandunit_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPatchLandunit
  subroutine ELMxxSetQflxFloodc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxFloodc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxFloodc
  subroutine ELMxxSetQflxGlciceFrz(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxGlciceFrz_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxGlciceFrz
  subroutine ELMxxSetQflxIrrig(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxIrrig_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxIrrig
  subroutine ELMxxSetQflxSnowH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxSnowH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxSnowH2osfc
  subroutine ELMxxSetQflxTopSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxTopSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxTopSoil
  subroutine ELMxxSetSabgLyrCol(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSabgLyrCol_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSabgLyrCol
  subroutine ELMxxSetSharedForcRain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSharedForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedForcRain
  subroutine ELMxxSetSharedForcSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSharedForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedForcSnow
  subroutine ELMxxSetSharedFover(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSharedFover_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedFover
  subroutine ELMxxSetSharedQflxFloodg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSharedQflxFloodg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSharedQflxFloodg
  subroutine ELMxxSetTSoisnoP1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTSoisnoP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTSoisnoP1
  subroutine ELMxxSetTkdry(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTkdry_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTkdry
  subroutine ELMxxSetTkmg(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTkmg_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTkmg
  subroutine ELMxxSetTksatu(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTksatu_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTksatu
  subroutine ELMxxSetTopoSlope(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTopoSlope_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTopoSlope
  subroutine ELMxxSetTotalPlantStoredH2o(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTotalPlantStoredH2o_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTotalPlantStoredH2o
  subroutine ELMxxSetTssbef(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTssbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTssbef
  subroutine ELMxxSetWa(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetWa_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetWa
  subroutine ELMxxSetWatsatSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetWatsatSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetWatsatSoi
  subroutine ELMxxSetWtfact(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetWtfact_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetWtfact
  subroutine ELMxxSetZP1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetZP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetZP1
  subroutine ELMxxSetZiP1(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetZiP1_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetZiP1
  subroutine ELMxxSetZwt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZwt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZwt
  subroutine ELMxxSetZwtPerched(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZwtPerched_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZwtPerched

  subroutine ELMxxGetH2osoiLiqSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osoiLiqSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetH2osoiLiqSoi
  subroutine ELMxxGetDz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetDz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetDz
  subroutine ELMxxGetH2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetH2osoiIce
  subroutine ELMxxGetH2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetH2osoiLiq
  subroutine ELMxxGetH2osoiIceSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osoiIceSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetH2osoiIceSoi

  subroutine ELMxxComputeSoilWaterNatural(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilWaterNatural_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSoilWaterNatural

  subroutine ELMxxSetZcSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetZcSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetZcSoi

  subroutine ELMxxSetZiSoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetZiSoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetZiSoi

  ! ----------------------------------------------------------------
  ! History output (minimal monthly h0-equivalent registry)
  ! ----------------------------------------------------------------

  subroutine ELMxxHistoryActivateDefaults(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxHistoryActivateDefaults_C(elm%ptr, status)
  end subroutine ELMxxHistoryActivateDefaults

  subroutine ELMxxHistoryActivate(elm, name, status)
    type(ELMxxType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len_trim(name)+1), target :: cname
    cname = trim(name)//c_null_char
    call ELMxxHistoryActivate_C(elm%ptr, c_loc(cname), status)
  end subroutine ELMxxHistoryActivate

  function ELMxxHistoryActiveCount(elm, status) result(n)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    integer(c_int) :: n
    n = ELMxxHistoryActiveCount_C(elm%ptr, status)
  end function ELMxxHistoryActiveCount

  subroutine ELMxxHistoryActiveName(elm, i, name, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(name)+1), target :: cbuf
    integer :: n
    call ELMxxHistoryActiveName_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    name = ' '
    if (status == ELMXX_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      name = cbuf(1:n)
    end if
  end subroutine ELMxxHistoryActiveName

  subroutine ELMxxHistoryActiveUnits(elm, i, units, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: units
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(units)+1), target :: cbuf
    integer :: n
    call ELMxxHistoryActiveUnits_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    units = ' '
    if (status == ELMXX_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      units = cbuf(1:n)
    end if
  end subroutine ELMxxHistoryActiveUnits

  subroutine ELMxxHistoryActiveLongName(elm, i, long_name, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: long_name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(long_name)+1), target :: cbuf
    integer :: n
    call ELMxxHistoryActiveLongName_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    long_name = ' '
    if (status == ELMXX_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      long_name = cbuf(1:n)
    end if
  end subroutine ELMxxHistoryActiveLongName

  function ELMxxHistoryActiveIsAvg(elm, i, status) result(is_avg)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    integer(c_int), intent(out) :: status
    integer(c_int) :: is_avg
    is_avg = ELMxxHistoryActiveIsAvg_C(elm%ptr, i, status)
  end function ELMxxHistoryActiveIsAvg

  function ELMxxHistoryActiveNlev(elm, i, status) result(nlev)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    integer(c_int), intent(out) :: status
    integer(c_int) :: nlev
    nlev = ELMxxHistoryActiveNlev_C(elm%ptr, i, status)
  end function ELMxxHistoryActiveNlev

  subroutine ELMxxHistoryActiveLevDim(elm, i, name, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: name
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len(name)+1), target :: cbuf
    integer :: n
    call ELMxxHistoryActiveLevDim_C(elm%ptr, i, c_loc(cbuf), len(cbuf), status)
    name = ' '
    if (status == ELMXX_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      name = cbuf(1:n)
    end if
  end subroutine ELMxxHistoryActiveLevDim

  subroutine ELMxxHistoryAccumulate(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxHistoryAccumulate_C(elm%ptr, status)
  end subroutine ELMxxHistoryAccumulate

  subroutine ELMxxHistoryNormalize(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxHistoryNormalize_C(elm%ptr, status)
  end subroutine ELMxxHistoryNormalize

  subroutine ELMxxHistoryGetField(elm, name, values, length, status)
    type(ELMxxType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    character(kind=c_char, len=len_trim(name)+1), target :: cname
    cname = trim(name)//c_null_char
    call ELMxxHistoryGetField_C(elm%ptr, c_loc(cname), c_loc(values), length, status)
  end subroutine ELMxxHistoryGetField

  subroutine ELMxxHistoryReset(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxHistoryReset_C(elm%ptr, status)
  end subroutine ELMxxHistoryReset

  subroutine ELMxxRestartFieldCount(elm, count, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: count, status
    call ELMxxRestartFieldCount_C(elm%ptr, count, status)
  end subroutine ELMxxRestartFieldCount

  !> i is 0-based, as in the C API.
  subroutine ELMxxRestartFieldInfo(elm, i, name, n1, n2, kind, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i
    character(len=*), intent(out) :: name
    integer(c_int), intent(out) :: n1, n2, kind, status
    character(kind=c_char, len=len(name)+1), target :: cbuf
    integer :: n
    call ELMxxRestartFieldInfo_C(elm%ptr, i, c_loc(cbuf), len(cbuf), n1, n2, kind, status)
    name = ' '
    if (status == ELMXX_SUCCESS) then
      n = index(cbuf, c_null_char) - 1
      if (n < 0) n = len(cbuf)
      name = cbuf(1:n)
    end if
  end subroutine ELMxxRestartFieldInfo

  subroutine ELMxxRestartFieldGet(elm, i, buf, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i, length
    real(c_double), target, intent(inout) :: buf(*)
    integer(c_int), intent(out) :: status
    call ELMxxRestartFieldGet_C(elm%ptr, i, c_loc(buf), length, status)
  end subroutine ELMxxRestartFieldGet

  subroutine ELMxxRestartFieldSet(elm, i, buf, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: i, length
    real(c_double), target, intent(in) :: buf(*)
    integer(c_int), intent(out) :: status
    call ELMxxRestartFieldSet_C(elm%ptr, i, c_loc(buf), length, status)
  end subroutine ELMxxRestartFieldSet

  function ELMxxHistoryGetNacs(elm, status) result(nacs)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    integer(c_int) :: nacs
    nacs = ELMxxHistoryGetNacs_C(elm%ptr, status)
  end function ELMxxHistoryGetNacs

  subroutine ELMxxHistorySetNacs(elm, nacs, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: nacs
    integer(c_int), intent(out) :: status
    call ELMxxHistorySetNacs_C(elm%ptr, nacs, status)
  end subroutine ELMxxHistorySetNacs

  ! ---- Lake surface (Stage 6.5) ----
  subroutine ELMxxHistorySetLandunitWeights(elm, lake_of_natcol, wt_nat, &
                                            wt_lake, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: lake_of_natcol(*), length
    real(c_double), intent(in) :: wt_nat(*), wt_lake(*)
    integer(c_int), intent(out) :: status
    call ELMxxHistorySetLandunitWeights_C(elm%ptr, lake_of_natcol, wt_nat, &
                                          wt_lake, length, status)
  end subroutine ELMxxHistorySetLandunitWeights

  ! ---- Urban surface (Stage 6.7) ----
  subroutine ELMxxHistorySetUrbanWeights(elm, lun_ptr, lun_idx, nidx, &
                                         wt_urb_lun, col_wt, col_sf, col_ss, &
                                         nurb, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: lun_ptr(*), lun_idx(*), nidx, nurb, length
    real(c_double), intent(in) :: wt_urb_lun(*), col_wt(*), col_sf(*), col_ss(*)
    integer(c_int), intent(out) :: status
    call ELMxxHistorySetUrbanWeights_C(elm%ptr, lun_ptr, lun_idx, nidx, &
         wt_urb_lun, col_wt, col_sf, col_ss, nurb, length, status)
  end subroutine ELMxxHistorySetUrbanWeights

  subroutine ELMxxUrbanBuildFilters(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxUrbanBuildFilters_C(elm%ptr, status)
  end subroutine ELMxxUrbanBuildFilters

  subroutine ELMxxUrbanGatherForcing(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxUrbanGatherForcing_C(elm%ptr, status)
  end subroutine ELMxxUrbanGatherForcing

  subroutine ELMxxComputeBeginWaterBalanceUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeBeginWaterBalanceUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeBeginWaterBalanceUrban

  subroutine ELMxxComputeUrbanRadiationUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeUrbanRadiationUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeUrbanRadiationUrban

  subroutine ELMxxComputeCanopyTemperatureUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyTemperatureUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeCanopyTemperatureUrban

  subroutine ELMxxComputeUrbanFluxesUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeUrbanFluxesUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeUrbanFluxesUrban

  subroutine ELMxxComputeSoilTemperatureUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilTemperatureUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilTemperatureUrban

  subroutine ELMxxComputeWaterTableUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeWaterTableUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeWaterTableUrban

  subroutine ELMxxComputeWaterBalanceCheckUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeWaterBalanceCheckUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeWaterBalanceCheckUrban

  subroutine ELMxxComputeSurfaceAlbedoUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceAlbedoUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceAlbedoUrban

  subroutine ELMxxComputeCanopyHydrologyUrban(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyHydrologyUrban_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeCanopyHydrologyUrban

  subroutine ELMxxComputeSnowWaterUrban(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSnowWaterUrban_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSnowWaterUrban

  subroutine ELMxxComputeSoilWaterUrban(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilWaterUrban_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSoilWaterUrban

  subroutine ELMxxComputeSnowLayersUrban(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeSnowLayersUrban_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeSnowLayersUrban

  subroutine ELMxxComputeSoilFluxesUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSoilFluxesUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeSoilFluxesUrban

  subroutine ELMxxComputeSurfaceRunoffInfiltrationUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceRunoffInfiltrationUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceRunoffInfiltrationUrban

  subroutine ELMxxComputeHydrologyDrainageUrban(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeHydrologyDrainageUrban_C(elm%ptr, status)
  end subroutine ELMxxComputeHydrologyDrainageUrban

  subroutine ELMxxAllocateUrbanSurface(elm, numCols, numPatches, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols, numPatches
    integer(c_int), intent(out) :: status
    call ELMxxAllocateUrbanSurface_C(elm%ptr, numCols, numPatches, status)
  end subroutine ELMxxAllocateUrbanSurface

  subroutine ELMxxAllocateLakeSurface(elm, numCols, numPatches, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(in) :: numCols, numPatches
    integer(c_int), intent(out) :: status
    call ELMxxAllocateLakeSurface_C(elm%ptr, numCols, numPatches, status)
  end subroutine ELMxxAllocateLakeSurface

  !> 0-based index of the registry field `name`, or -1.
  subroutine ELMxxRestartFieldFind(elm, name, index, status)
    type(ELMxxType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer(c_int), intent(out) :: index, status
    call ELMxxRestartFieldFind_C(elm%ptr, trim(name)//c_null_char, index, status)
  end subroutine ELMxxRestartFieldFind

  subroutine ELMxxLakeGatherForcing(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxLakeGatherForcing_C(elm%ptr, status)
  end subroutine ELMxxLakeGatherForcing

  subroutine ELMxxComputeSurfaceAlbedoLake(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceAlbedoLake_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceAlbedoLake

  subroutine ELMxxSnowAgeGrainLake(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxSnowAgeGrainLake_C(elm%ptr, status)
  end subroutine ELMxxSnowAgeGrainLake

  subroutine ELMxxComputeSurfaceRadiationLake(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceRadiationLake_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceRadiationLake

  subroutine ELMxxComputeLakeFluxesLake(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeLakeFluxesLake_C(elm%ptr, status)
  end subroutine ELMxxComputeLakeFluxesLake

  subroutine ELMxxComputeLakeTemperatureLake(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeLakeTemperatureLake_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeLakeTemperatureLake

  subroutine ELMxxComputeLakeHydrologyLake(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeLakeHydrologyLake_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeLakeHydrologyLake

  subroutine ELMxxComputeBeginWaterBalanceLake(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeBeginWaterBalanceLake_C(elm%ptr, status)
  end subroutine ELMxxComputeBeginWaterBalanceLake

  subroutine ELMxxComputeWaterBalanceCheckLake(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeWaterBalanceCheckLake_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeWaterBalanceCheckLake

end module elmxx_mod
