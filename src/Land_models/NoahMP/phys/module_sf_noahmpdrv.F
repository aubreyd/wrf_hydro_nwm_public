MODULE module_sf_noahmpdrv

!-------------------------------
#if ( WRF_CHEM == 1 )
  USE module_data_gocart_dust
#endif
!-------------------------------

  USE NoahmpIOVarType
  USE NoahmpIOVarInitMod, ONLY: NoahmpIOVarInitDefault
  USE NoahmpReadTableMod, ONLY: NoahmpReadTable
  USE GroundWaterMmfMod,  ONLY: WTABLE_mmf_noahmp_v5 => WTABLE_mmf_noahmp, &
                                LATERALFLOW_v5 => LATERALFLOW
  ! Namelist-derived physics options now come straight from the NoahMP
  ! submodule's own namelist reader (see namelist_migration_plan.md) instead
  ! of being unpacked into individual dummy arguments by the WRF-Hydro driver
  ! -- so a new upstream NoahMP namelist option reaches NoahmpIO_sub with no
  ! change needed here or in module_NoahMP_hrldas_driver.F.
  USE config_base, ONLY: noahmp_io_singleton

  USE SnowInputSnicarMod, ONLY: SnowInputSnicar

  type(NoahmpIO_type), save :: NoahmpIO_sub
  logical, save :: submodule_initialized = .false.
  integer, parameter :: NOAHMP_NSNOW = 3   ! number of snow layers fixed to 3
  character(len=256), save :: saved_landuse = 'USGS'

  ! SNICAR snow albedo (SNOW_ALBEDO_OPTION = 3) per-snow-layer state on the
  ! driver grid: SNICAR_STATE(XSTART:XEND, -NSNOW+1:0, YSTART:YEND, var).
  ! HRLDAS keeps these in its full-domain NoahmpIO (SNRDSXY, SNFRXY, BCPHIXY,
  ! ...); the WRF-Hydro bridge NoahmpIO is 1x1, so they live here instead.
  ! Allocated and zeroed by SNICAR_STATE_INIT (cold start, as in
  ! NoahmpSnowInitMod), restart I/O in module_NoahMP_hrldas_driver.F under
  ! the HRLDAS restart names, and copied in/out per column in noahmplsm.
  ! Variables 1..NUM_SNICAR_RST_VARS are in the restart (same set as HRLDAS);
  ! the aerosol mass concentrations (12..20) are not: they are rebuilt from
  ! the masses at startup by SNICAR_MASSCONC_INIT, as NoahmpInitMain does.
  ! They are carried between steps because SnowRadiationSnicar reads the
  ! previous step's values before SnowAerosolSnicar updates them.
  integer, parameter :: NUM_SNICAR_VARS = 20, NUM_SNICAR_RST_VARS = 11
  integer, parameter :: SNICAR_SNRDS = 1, SNICAR_SNFR  = 2,                  &
                        SNICAR_BCPHI = 3, SNICAR_BCPHO = 4,                  &
                        SNICAR_OCPHI = 5, SNICAR_OCPHO = 6,                  &
                        SNICAR_DUST1 = 7, SNICAR_DUST2 = 8, SNICAR_DUST3 = 9, &
                        SNICAR_DUST4 = 10, SNICAR_DUST5 = 11,                 &
                        SNICAR_MCBCPHI = 12, SNICAR_MCBCPHO = 13,             &
                        SNICAR_MCOCPHI = 14, SNICAR_MCOCPHO = 15,             &
                        SNICAR_MCDUST1 = 16, SNICAR_MCDUST2 = 17,             &
                        SNICAR_MCDUST3 = 18, SNICAR_MCDUST4 = 19,             &
                        SNICAR_MCDUST5 = 20
  character(len=5), parameter :: SNICAR_RST_NAMES(NUM_SNICAR_RST_VARS) =    &
       [ 'SNRDS', 'SNFR ', 'BCPHI', 'BCPHO', 'OCPHI', 'OCPHO',              &
         'DUST1', 'DUST2', 'DUST3', 'DUST4', 'DUST5' ]
  real, allocatable, save :: SNICAR_STATE(:,:,:,:)

!
CONTAINS

  LOGICAL FUNCTION NOAHMP_URBAN_VEGTYPE(VEGTYP)
    ! Urban cell, as in the legacy URBAN_FLAG: the table urban type plus the
    ! low/high density residential and high intensity industrial types 31-33.
    ! Needs the Noah-MP tables (read in NOAHMP_INIT).
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: VEGTYP
    NOAHMP_URBAN_VEGTYPE = (VEGTYP == NoahmpIO_sub%ISURBAN_TABLE .or. &
                            VEGTYP == 31 .or. VEGTYP == 32 .or. VEGTYP == 33)
  END FUNCTION NOAHMP_URBAN_VEGTYPE

!
  SUBROUTINE noahmplsm(ITIMESTEP,        YR,   JULIAN,   COSZIN,   XLATIN,  & ! IN : Time/Space-related
                  DZ8W,       DT,       DZS,    NSOIL,       DX,            & ! IN : Model configuration
	        IVGTYP,   ISLTYP,    VEGFRA,   VEGMAX,      TMN,            & ! IN : Vegetation/Soil characteristics
		 XLAND,     XICE,XICE_THRES,                                & ! IN : Vegetation/Soil characteristics
                 IDVEG, IOPT_CRS,  IOPT_BTR, IOPT_RUN, IOPT_SFC, IOPT_FRZ,  & ! IN : User options
              IOPT_INF, IOPT_RAD,  IOPT_ALB, IOPT_SNF,IOPT_TBOT, IOPT_STC,  & ! IN : User options
              IOPT_GLA, IOPT_RSF, IOPT_SOIL,IOPT_PEDO,IOPT_CROP,            & ! IN : User options
              IOPT_IMPERV, IZ0TLND,                                         & ! IN : User options
                   T3D,     QV3D,     U_PHY,    V_PHY,   SWDOWN,      GLW,  & ! IN : Forcing
		 P8W3D,PRECIP_IN,        SR,                                & ! IN : Forcing
                   TSK,      HFX,      QFX,        LH,   GRDFLX,    SMSTAV, & ! IN/OUT LSM eqv
                SMSTOT,SFCRUNOFF, UDRUNOFF,    ALBEDO,    SNOWC,     SMOIS, & ! IN/OUT LSM eqv
		  SH2O,     TSLB,     SNOW,     SNOWH,   CANWAT,    ACSNOM, & ! IN/OUT LSM eqv
		ACSNOW,    EMISS,     QSFC,                                 & ! IN/OUT LSM eqv
 		    Z0,      ZNT,                                           & ! IN/OUT LSM eqv
               ISNOWXY,     TVXY,     TGXY,  CANICEXY, CANLIQXY,     EAHXY, & ! IN/OUT Noah MP only
	         TAHXY,     CMXY,     CHXY,    FWETXY, SNEQVOXY,  ALBOLDXY, & ! IN/OUT Noah MP only
               QSNOWXY, QRAINXY, WSLAKEXY, ZWTXY,  WAXY,   WTXY,    TSNOXY, & ! IN/OUT Noah MP only
	       ZSNSOXY,  SNICEXY,  SNLIQXY,  LFMASSXY, RTMASSXY,  STMASSXY, & ! IN/OUT Noah MP only
	        WOODXY, STBLCPXY, FASTCPXY,    XLAIXY,   XSAIXY,   TAUSSXY, & ! IN/OUT Noah MP only
	       SMOISEQ, SMCWTDXY,DEEPRECHXY,   RECHXY,                      & ! IN/OUT Noah MP only
	        T2MVXY,   T2MBXY,    Q2MVXY,   Q2MBXY,                      & ! OUT Noah MP only
	        TRADXY,    NEEXY,    GPPXY,     NPPXY,   FVEGXY,   RUNSFXY, & ! OUT Noah MP only
	       RUNSBXY,   ECANXY,   EDIRXY,   ETRANXY,    FSAXY,    FIRAXY, & ! OUT Noah MP only
	        APARXY,    PSNXY,    SAVXY,     SAGXY,  RSSUNXY,   RSSHAXY, & ! OUT Noah MP only
              ALBSNDXY, ALBSNIXY,                                           & ! OUT Noah MP only
		BGAPXY,   WGAPXY,    TGVXY,     TGBXY,    CHVXY,     CHBXY, & ! OUT Noah MP only
		 SHGXY,    SHCXY,    SHBXY,     EVGXY,    EVBXY,     GHVXY, & ! OUT Noah MP only
		 GHBXY,    IRGXY,    IRCXY,     IRBXY,     TRXY,     EVCXY, & ! OUT Noah MP only
              CHLEAFXY,   CHUCXY,   CHV2XY,    CHB2XY,                      & ! OUT Noah MP only
              PSNOWLIQXY, PSNOWTEMPXY, PSNOWDZXY,                           & ! OUT    for crocus
              PSNOWHEATXY, PSNOWRHOXY, PSNOWSWEXY,                          & ! IN/OUT for crocus
              PSNOWGRAN1XY, PSNOWGRAN2XY, PSNOWHISTXY,                      & ! IN/OUT for crocus
              PSNOWALBXY, PSNOWAGEXY, act_level,                            & ! IN/OUT for crocus
              PSNOWHEIGHTXY, PSNOWTOTSWEXY,  PSNOWTHRUFALXY,                & ! OUT    for crocus
              GLACINFO ,GLACT,                                              & ! IN/OUT for crocus
              FLOW_ICE, FLOW_SNOW,                                          & ! OUT    for crocus
              crocus_opt,                                                   & ! IN     for crocus
#ifdef SPATIAL_SOIL
                 BEXP_3D,SMCDRY_3D,SMCWLT_3D,SMCREF_3D,SMCMAX_3D,             &
		 DKSAT_3D,DWSAT_3D,PSISAT_3D,QUARTZ_3D,                       &
		 REFDK_2D,REFKDT_2D,SLOPE_2D,                                 &
		 CWPVT_2D,VCMX25_2D,MP_2D,HVT_2D,MFSNO_2D,RSURFEXP_2D,        &
                 AXAJ_2D,BXAJ_2D,XXAJ_2D,                                     &
                 IMPERV_2D,                                                   &
                 SSI_2D,SNOWRETFAC_2D,TAU0_2D,RSURFSNOW_2D,SCAMAX_2D,         &
                 KLAT_FAC_2D,TDSMC_FAC_2D,TD_DC_2D,TD_DCOEF_2D,               &
                 TD_DDRAIN_2D,TD_RADI_2D,TD_SPAC_2D,                          &
#endif
#ifdef WRF_HYDRO
               sfcheadrt,INFXSRT,soldrain,moddrain,ACMODDRAIN,MODDRAINout,    &
               qtiledrain,QTDRAIN,TD_FRACTION,ZWATBLE2D,                    &
#endif
               ids,ide,  jds,jde,  kds,kde,                    &
               ims,ime,  jms,jme,  kms,kme,                    &
               its,ite,  jts,jte,  kts,kte,                    &
               MP_RAINC, MP_RAINNC, MP_SHCV, MP_SNOW, MP_GRAUP, MP_HAIL, &
               VIS_ICEALB  &
#ifdef WRF_HYDRO
               , ACCPRCP,  ACCECAN, ACCETRAN,   ACCEDIR        &         ! NEW output accumulator variables
               , SOILSAT_TOP, SOILSAT, SOILICE, SNOWT_AVG      &         ! NEW soil saturation and snow temp
#endif
               )
!----------------------------------------------------------------
    USE module_snowcro
    USE MODD_SNOW_PAR, ONLY: XZ0SN, XZ0HSN
    USE NoahmpVarType
    USE ConfigVarInitMod,        ONLY: ConfigVarInitDefault
    USE EnergyVarInitMod,        ONLY: EnergyVarInitDefault
    USE ForcingVarInitMod,       ONLY: ForcingVarInitDefault
    USE WaterVarInitMod,         ONLY: WaterVarInitDefault
    USE BiochemVarInitMod,       ONLY: BiochemVarInitDefault
    USE ConfigVarInTransferMod,  ONLY: ConfigVarInTransfer
    USE EnergyVarInTransferMod,  ONLY: EnergyVarInTransfer
    USE ForcingVarInTransferMod, ONLY: ForcingVarInTransfer
    USE WaterVarInTransferMod,   ONLY: WaterVarInTransfer
    USE BiochemVarInTransferMod, ONLY: BiochemVarInTransfer
    USE NoahmpMainMod,           ONLY: NoahmpMain
    USE NoahmpMainGlacierMod,    ONLY: NoahmpMainGlacier

!----------------------------------------------------------------
    IMPLICIT NONE
!----------------------------------------------------------------

! IN only

    INTEGER,                                         INTENT(IN   ) ::  ITIMESTEP ! timestep number
    INTEGER,                                         INTENT(IN   ) ::  YR        ! 4-digit year
    REAL,                                            INTENT(IN   ) ::  JULIAN    ! Julian day
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  COSZIN    ! cosine zenith angle
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  XLATIN    ! latitude [rad]
    REAL,    DIMENSION( ims:ime, kms:kme, jms:jme ), INTENT(IN   ) ::  DZ8W      ! thickness of atmo layers [m]
    REAL,                                            INTENT(IN   ) ::  DT        ! timestep [s]
    REAL,    DIMENSION(1:nsoil),                     INTENT(IN   ) ::  DZS       ! thickness of soil layers [m]
    INTEGER,                                         INTENT(IN   ) ::  NSOIL     ! number of soil layers
    REAL,                                            INTENT(IN   ) ::  DX        ! horizontal grid spacing [m]
    INTEGER, DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  IVGTYP    ! vegetation type
    INTEGER, DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  ISLTYP    ! soil type
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  VEGFRA    ! vegetation fraction []
    REAL,    DIMENSION( ims:ime ,         jms:jme ), INTENT(IN   ) ::  VEGMAX    ! annual max vegetation fraction []
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  TMN       ! deep soil temperature [K]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  XLAND     ! =2 ocean; =1 land/seaice
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  XICE      ! fraction of grid that is seaice
    REAL,                                            INTENT(IN   ) ::  XICE_THRES! fraction of grid determining seaice
    INTEGER,                                         INTENT(IN   ) ::  IDVEG     ! dynamic vegetation (1 -> off ; 2 -> on) with opt_crs = 1
    INTEGER,                                         INTENT(IN   ) ::  IOPT_CRS  ! canopy stomatal resistance (1-> Ball-Berry; 2->Jarvis)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_BTR  ! soil moisture factor for stomatal resistance (1-> Noah; 2-> CLM; 3-> SSiB)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_RUN  ! runoff and groundwater (1->SIMGM; 2->SIMTOP; 3->Schaake96; 4->BATS)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_SFC  ! surface layer drag coeff (CH & CM) (1->M-O; 2->Chen97)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_FRZ  ! supercooled liquid water (1-> NY06; 2->Koren99)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_INF  ! frozen soil permeability (1-> NY06; 2->Koren99)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_RAD  ! radiation transfer (1->gap=F(3D,cosz); 2->gap=0; 3->gap=1-Fveg)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_ALB  ! snow surface albedo (1->BATS; 2->CLASS)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_SNF  ! rainfall & snowfall (1-Jordan91; 2->BATS; 3->Noah)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_TBOT ! lower boundary of soil temperature (1->zero-flux; 2->Noah)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_STC  ! snow/soil temperature time scheme
    INTEGER,                                         INTENT(IN   ) ::  IOPT_GLA  ! glacier option (1->phase change; 2->simple)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_RSF  ! surface resistance (1->Sakaguchi/Zeng; 2->Seller; 3->mod Sellers; 4->1+snow)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_SOIL ! soil configuration option
    INTEGER,                                         INTENT(IN   ) ::  IOPT_PEDO ! soil pedotransfer function option
    INTEGER,                                         INTENT(IN   ) ::  IOPT_CROP ! crop model option (0->none; 1->Liu et al.)
    INTEGER,                                         INTENT(IN   ) ::  IOPT_IMPERV !imperviousness infiltration adjustment (0->none; 1->total;
                                                                                        !9->old)
    INTEGER,                                         INTENT(IN   ) ::  IZ0TLND   ! option of Chen adjustment of Czil (not used)
    REAL,    DIMENSION( ims:ime, kms:kme, jms:jme ), INTENT(IN   ) ::  T3D       ! 3D atmospheric temperature valid at mid-levels [K]
    REAL,    DIMENSION( ims:ime, kms:kme, jms:jme ), INTENT(IN   ) ::  QV3D      ! 3D water vapor mixing ratio [kg/kg_dry]
    REAL,    DIMENSION( ims:ime, kms:kme, jms:jme ), INTENT(IN   ) ::  U_PHY     ! 3D U wind component [m/s]
    REAL,    DIMENSION( ims:ime, kms:kme, jms:jme ), INTENT(IN   ) ::  V_PHY     ! 3D V wind component [m/s]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  SWDOWN    ! solar down at surface [W m-2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  GLW       ! longwave down at surface [W m-2]
    REAL,    DIMENSION( ims:ime, kms:kme, jms:jme ), INTENT(IN   ) ::  P8W3D     ! 3D pressure, valid at interface [Pa]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  PRECIP_IN ! total input precipitation [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  SR        ! frozen precipitation ratio [-]

!Optional Detailed Precipitation Partitioning Inputs
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ), OPTIONAL ::  MP_RAINC  ! convective precipitation entering land model [mm] ! MB/AN : v3.7
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ), OPTIONAL ::  MP_RAINNC ! large-scale precipitation entering land model [mm]! MB/AN : v3.7
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ), OPTIONAL ::  MP_SHCV   ! shallow conv precip entering land model [mm]      ! MB/AN : v3.7
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ), OPTIONAL ::  MP_SNOW   ! snow precipitation entering land model [mm]       ! MB/AN : v3.7
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ), OPTIONAL ::  MP_GRAUP  ! graupel precipitation entering land model [mm]    ! MB/AN : v3.7
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ), OPTIONAL ::  MP_HAIL   ! hail precipitation entering land model [mm]       ! MB/AN : v3.7
#ifdef WRF_HYDRO
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  sfcheadrt,INFXSRT,soldrain,moddrain   ! for WRF-Hydro
    ! Tile drainage (TILE_DRAINAGE_OPTION > 0)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  qtiledrain  ! tile drainage this step [mm], to the routing
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  QTDRAIN     ! accumulated tile drainage [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  TD_FRACTION ! tile-drained fraction [-]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(IN   ) ::  ZWATBLE2D   ! routing water table depth [m] (Hooghoudt)
#endif
#ifdef SPATIAL_SOIL
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  BEXP_3D   ! C-H B exponent
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  SMCDRY_3D ! Soil Moisture Limit: Dry
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  SMCWLT_3D ! Soil Moisture Limit: Wilt
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  SMCREF_3D ! Soil Moisture Limit: Reference
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  SMCMAX_3D ! Soil Moisture Limit: Max
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  DKSAT_3D  ! Saturated Soil Conductivity
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  DWSAT_3D  ! Saturated Soil Diffusivity
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  PSISAT_3D ! Saturated Matric Potential
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(IN) ::  QUARTZ_3D ! Soil quartz content
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  REFDK_2D  ! Reference Soil Conductivity
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  REFKDT_2D ! Soil Infiltration Parameter
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  SLOPE_2D  ! Soil Drainage Parameter
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  CWPVT_2D  ! Canopy wind parameter
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  VCMX25_2D ! VCmax at 25C
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  MP_2D     ! Slope of Ball-Berry rs-P relationship
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  HVT_2D    ! Canopy Height
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  MFSNO_2D  ! Snow cover m parameter
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  RSURFEXP_2D ! exponent in the shape parameter for soil resistance option 1
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  AXAJ_2D   ! Xinanjiang: Tension water distribution inflection parameter [-]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  BXAJ_2D   ! Xinanjiang: Tension water distribution shape parameter [-]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  XXAJ_2D   ! Xinanjiang: Free water distribution shape parameter [-]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  IMPERV_2D ! impervious fraction
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  SSI_2D         ! liquid water holding capacity for snowpack (m3/m3)
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  SNOWRETFAC_2D  ! snowpack water release timescale factor (1/s)
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TAU0_2D        ! tau0 from Yang97 eqn. 10a
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  RSURFSNOW_2D   ! surface resistence for snow [s/m]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  SCAMAX_2D      ! max fractional snow covered area (0.0-1.0)
    ! tile drainage parameters (used only when TILE_DRAINAGE_OPTION > 0)
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  KLAT_FAC_2D    ! lateral hydraulic conductivity multiplier [-]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TDSMC_FAC_2D   ! field capacity multiplier for drainage [-]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TD_DC_2D       ! drainage coefficient, simple [mm/d]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TD_DCOEF_2D    ! drainage coefficient, Hooghoudt [mm/d]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TD_DDRAIN_2D   ! drain depth [m]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TD_RADI_2D     ! drain tube radius [m]
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN)          ::  TD_SPAC_2D     ! drain tube spacing [m]
#endif

! INOUT (with generic LSM equivalent)

    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  TSK       ! surface radiative temperature [K]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  HFX       ! sensible heat flux [W m-2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  QFX       ! latent heat flux [kg s-1 m-2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  LH        ! latent heat flux [W m-2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  GRDFLX    ! ground/snow heat flux [W m-2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SMSTAV    ! soil moisture avail. [not used]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SMSTOT    ! total soil water [mm][not used]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SFCRUNOFF ! accumulated surface runoff [m]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  UDRUNOFF  ! accumulated sub-surface runoff [m]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ACMODDRAIN ! accumulated modflow MODDRAIN [m]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  MODDRAINout ! modflow MODDRAIN [m]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ALBEDO    ! total grid albedo []
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SNOWC     ! snow cover fraction []
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(INOUT) ::  SMOIS     ! volumetric soil moisture [m3/m3]
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(INOUT) ::  SH2O      ! volumetric liquid soil moisture [m3/m3]
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(INOUT) ::  TSLB      ! soil temperature [K]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SNOW      ! snow water equivalent [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SNOWH     ! physical snow depth [m]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  CANWAT    ! total canopy water + ice [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ACSNOM    ! accumulated snow melt leaving pack
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ACSNOW    ! accumulated snow on grid
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  EMISS     ! surface bulk emissivity
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  QSFC      ! bulk surface specific humidity
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  Z0        ! combined z0 sent to coupled model
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ZNT       ! combined z0 sent to coupled model

! INOUT (with no Noah LSM equivalent)

    INTEGER, DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ISNOWXY   ! actual no. of snow layers
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  TVXY      ! vegetation leaf temperature
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  TGXY      ! bulk ground surface temperature
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  CANICEXY  ! canopy-intercepted ice (mm)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  CANLIQXY  ! canopy-intercepted liquid water (mm)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  EAHXY     ! canopy air vapor pressure (pa)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  TAHXY     ! canopy air temperature (k)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  CMXY      ! bulk momentum drag coefficient
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  CHXY      ! bulk sensible heat exchange coefficient
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  FWETXY    ! wetted or snowed fraction of the canopy (-)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SNEQVOXY  ! snow mass at last time step(mm h2o)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ALBOLDXY  ! snow albedo at last time step (-)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  QSNOWXY   ! snowfall on the ground [mm/s]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  QRAINXY   ! rainfall on the ground [mm/s]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  WSLAKEXY  ! lake water storage [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  ZWTXY     ! water table depth [m]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  WAXY      ! water in the "aquifer" [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  WTXY      ! groundwater storage [mm]
    REAL,    DIMENSION( ims:ime,-2:0,     jms:jme ), INTENT(INOUT) ::  TSNOXY    ! snow temperature [K]
    REAL,    DIMENSION( ims:ime,-2:NSOIL, jms:jme ), INTENT(INOUT) ::  ZSNSOXY   ! snow layer depth [m]
    REAL,    DIMENSION( ims:ime,-2:0,     jms:jme ), INTENT(INOUT) ::  SNICEXY   ! snow layer ice [mm]
    REAL,    DIMENSION( ims:ime,-2:0,     jms:jme ), INTENT(INOUT) ::  SNLIQXY   ! snow layer liquid water [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  LFMASSXY  ! leaf mass [g/m2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  RTMASSXY  ! mass of fine roots [g/m2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  STMASSXY  ! stem mass [g/m2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  WOODXY    ! mass of wood (incl. woody roots) [g/m2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  STBLCPXY  ! stable carbon in deep soil [g/m2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  FASTCPXY  ! short-lived carbon, shallow soil [g/m2]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  XLAIXY    ! leaf area index
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  XSAIXY    ! stem area index
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  TAUSSXY   ! snow age factor
    REAL,    DIMENSION( ims:ime, 1:nsoil, jms:jme ), INTENT(INOUT) ::  SMOISEQ   ! eq volumetric soil moisture [m3/m3]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  SMCWTDXY  ! soil moisture content in the layer to the water table when deep
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  DEEPRECHXY ! recharge to the water table when deep
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(INOUT) ::  RECHXY    ! recharge to the water table (diagnostic)

! OUT (with no Noah LSM equivalent)

    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  T2MVXY    ! 2m temperature of vegetation part
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  T2MBXY    ! 2m temperature of bare ground part
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  Q2MVXY    ! 2m mixing ratio of vegetation part
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  Q2MBXY    ! 2m mixing ratio of bare ground part
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  TRADXY    ! surface radiative temperature (k)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  NEEXY     ! net ecosys exchange (g/m2/s CO2)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  GPPXY     ! gross primary assimilation [g/m2/s C]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  NPPXY     ! net primary productivity [g/m2/s C]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  FVEGXY    ! Noah-MP vegetation fraction [-]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  RUNSFXY   ! surface runoff [mm/s]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  RUNSBXY   ! subsurface runoff [mm/s]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  ECANXY    ! evaporation of intercepted water (mm/s)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  EDIRXY    ! soil surface evaporation rate (mm/s]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  ETRANXY   ! transpiration rate (mm/s)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  FSAXY     ! total absorbed solar radiation (w/m2)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  FIRAXY    ! total net longwave rad (w/m2) [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  APARXY    ! photosyn active energy by canopy (w/m2)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  PSNXY     ! total photosynthesis (umol co2/m2/s) [+]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  SAVXY     ! solar rad absorbed by veg. (w/m2)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  SAGXY     ! solar rad absorbed by ground (w/m2)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  RSSUNXY   ! sunlit leaf stomatal resistance (s/m)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  RSSHAXY   ! shaded leaf stomatal resistance (s/m)
    REAL,    DIMENSION( ims:ime,1:2,      jms:jme ), INTENT(OUT  ) ::  ALBSNDXY  ! snow albedo (direct)
    REAL,    DIMENSION( ims:ime,1:2,      jms:jme ), INTENT(OUT  ) ::  ALBSNIXY  ! snow albedo (diffuse)
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  BGAPXY    ! between gap fraction
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  WGAPXY    ! within gap fraction
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  TGVXY     ! under canopy ground temperature[K]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  TGBXY     ! bare ground temperature [K]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  CHVXY     ! sensible heat exchange coefficient vegetated
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  CHBXY     ! sensible heat exchange coefficient bare-ground
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  SHGXY     ! veg ground sen. heat [w/m2]   [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  SHCXY     ! canopy sen. heat [w/m2]   [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  SHBXY     ! bare sensible heat [w/m2]     [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  EVGXY     ! veg ground evap. heat [w/m2]  [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  EVBXY     ! bare soil evaporation [w/m2]  [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  GHVXY     ! veg ground heat flux [w/m2]  [+ to soil]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  GHBXY     ! bare ground heat flux [w/m2] [+ to soil]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  IRGXY     ! veg ground net LW rad. [w/m2] [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  IRCXY     ! canopy net LW rad. [w/m2] [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  IRBXY     ! bare net longwave rad. [w/m2] [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  TRXY      ! transpiration [w/m2]  [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  EVCXY     ! canopy evaporation heat [w/m2]  [+ to atm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  CHLEAFXY  ! leaf exchange coefficient
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  CHUCXY    ! under canopy exchange coefficient
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  CHV2XY    ! veg 2m exchange coefficient
    REAL,    DIMENSION( ims:ime,          jms:jme ), INTENT(OUT  ) ::  CHB2XY    ! bare 2m exchange coefficient
    INTEGER,  INTENT(IN   )   ::     ids,ide, jds,jde, kds,kde,  &  ! d -> domain
         &                           ims,ime, jms,jme, kms,kme,  &  ! m -> memory
         &                           its,ite, jts,jte, kts,kte      ! t -> tile

#ifdef WRF_HYDRO
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  ACCPRCP     ! accumulated precip [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  ACCECAN     ! accumulated canopy evap [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  ACCETRAN    ! accumulated transpiration [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  ACCEDIR     ! accumulated direct soil evap [mm]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  SOILSAT_TOP ! soil saturation in the top layer [fraction]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  SOILSAT     ! soil saturation column integrated [fraction]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  SOILICE     ! fraction of soil moisture that is ice [fraction]
    REAL,    DIMENSION( ims:ime,          jms:jme ), OPTIONAL, INTENT(INOUT) ::  SNOWT_AVG   ! average snowpack temperature (by layer mass) [K]
#endif

! 1D equivalent of 2D/3D fields

! IN only

    REAL                                :: COSZ         ! cosine zenith angle
    REAL                                :: LAT          ! latitude [rad]
    REAL                                :: Z_ML         ! model height [m]
    INTEGER                             :: VEGTYP       ! vegetation type
    INTEGER                             :: SOILTYP      ! soil type
    INTEGER                             :: CROPTYPE     ! crop type
    REAL                                :: FVEG         ! vegetation fraction [-]
    REAL                                :: FVGMAX       ! annual max vegetation fraction []
    REAL                                :: TBOT         ! deep soil temperature [K]
    REAL                                :: T_ML         ! temperature valid at mid-levels [K]
    REAL                                :: Q_ML         ! water vapor mixing ratio [kg/kg_dry]
    REAL                                :: U_ML         ! U wind component [m/s]
    REAL                                :: V_ML         ! V wind component [m/s]
    REAL                                :: SWDN         ! solar down at surface [W m-2]
    REAL                                :: LWDN         ! longwave down at surface [W m-2]
    REAL                                :: P_ML         ! pressure, valid at interface [Pa]
    REAL                                :: PSFC         ! surface pressure [Pa]
    REAL                                :: PRCP         ! total precipitation entering  [mm]         ! MB/AN : v3.7
    REAL                                :: PRCPCONV     ! convective precipitation entering  [mm]    ! MB/AN : v3.7
    REAL                                :: PRCPNONC     ! non-convective precipitation entering [mm] ! MB/AN : v3.7
    REAL                                :: PRCPSHCV     ! shallow convective precip entering  [mm]   ! MB/AN : v3.7
    REAL                                :: PRCPSNOW     ! snow entering land model [mm]              ! MB/AN : v3.7
    REAL                                :: PRCPGRPL     ! graupel entering land model [mm]           ! MB/AN : v3.7
    REAL                                :: PRCPHAIL     ! hail entering land model [mm]              ! MB/AN : v3.7
    REAL                                :: PRCPOTHR     ! other precip, e.g. fog [mm]                ! MB/AN : v3.7

! INOUT (with generic LSM equivalent)

    REAL                                :: FSH          ! total sensible heat (w/m2) [+ to atm]
    REAL                                :: SSOIL        ! soil heat heat (w/m2)
    REAL                                :: SALB         ! surface albedo (-)
    REAL                                :: FSNO         ! snow cover fraction (-)
    REAL,   DIMENSION( 1:NSOIL)         :: SMCEQ        ! eq vol. soil moisture (m3/m3)
    REAL,   DIMENSION( 1:NSOIL)         :: SMC          ! vol. soil moisture (m3/m3)
    REAL,   DIMENSION( 1:NSOIL)         :: SMH2O        ! vol. soil liquid water (m3/m3)
    REAL,   DIMENSION(-2:NSOIL)         :: STC          ! snow/soil tmperatures
    REAL                                :: SWE          ! snow water equivalent (mm)
    REAL                                :: SNDPTH       ! snow depth (m)
    REAL                                :: EMISSI       ! net surface emissivity
    REAL                                :: QSFC1D       ! bulk surface specific humidity

! INOUT (with no Noah LSM equivalent)

    INTEGER                             :: ISNOW        ! actual no. of snow layers
    REAL                                :: TV           ! vegetation canopy temperature
    REAL                                :: TG           ! ground surface temperature
    REAL                                :: CANICE       ! canopy-intercepted ice (mm)
    REAL                                :: CANLIQ       ! canopy-intercepted liquid water (mm)
    REAL                                :: EAH          ! canopy air vapor pressure (pa)
    REAL                                :: TAH          ! canopy air temperature (k)
    REAL                                :: CM           ! momentum drag coefficient
    REAL                                :: CH           ! sensible heat exchange coefficient
    REAL                                :: FWET         ! wetted or snowed fraction of the canopy (-)
    REAL                                :: SNEQVO       ! snow mass at last time step(mm h2o)
    REAL                                :: ALBOLD       ! snow albedo at last time step (-)
    REAL                                :: QSNOW        ! snowfall on the ground [mm/s]
    REAL                                :: QRAIN        ! rainfall on the ground [mm/s]
    REAL                                :: WSLAKE       ! lake water storage [mm]
    REAL                                :: ZWT          ! water table depth [m]
    REAL                                :: WA           ! water in the "aquifer" [mm]
    REAL                                :: WT           ! groundwater storage [mm]
    REAL                                :: SMCWTD       ! soil moisture content in the layer to the water table when deep
    REAL                                :: DEEPRECH     ! recharge to the water table when deep
    REAL                                :: RECH         ! recharge to the water table (diagnostic)
    REAL                                :: MODEXCSS     ! MODFLOW Excess satauration [mm?]
    REAL, DIMENSION(-2:NSOIL)           :: ZSNSO        ! snow layer depth [m]
    REAL, DIMENSION(-2:              0) :: SNICE        ! snow layer ice [mm]
    REAL, DIMENSION(-2:              0) :: SNLIQ        ! snow layer liquid water [mm]
    REAL                                :: LFMASS       ! leaf mass [g/m2]
    REAL                                :: RTMASS       ! mass of fine roots [g/m2]
    REAL                                :: STMASS       ! stem mass [g/m2]
    REAL                                :: WOOD         ! mass of wood (incl. woody roots) [g/m2]
    REAL                                :: GRAIN        ! mass of grain XING [g/m2]
    REAL                                :: GDD          ! mass of grain XING[g/m2]
    INTEGER                             :: PGS          !stem respiration [g/m2/s]
    REAL                                :: STBLCP       ! stable carbon in deep soil [g/m2]
    REAL                                :: FASTCP       ! short-lived carbon, shallow soil [g/m2]
    REAL                                :: PLAI         ! leaf area index
    REAL                                :: PSAI         ! stem area index
    REAL                                :: TAUSS        ! non-dimensional snow age

! OUT (with no Noah LSM equivalent)

    REAL                                :: Z0WRF        ! combined z0 sent to coupled model
    REAL                                :: T2MV         ! 2m temperature of vegetation part
    REAL                                :: T2MB         ! 2m temperature of bare ground part
    REAL                                :: Q2MV         ! 2m mixing ratio of vegetation part
    REAL                                :: Q2MB         ! 2m mixing ratio of bare ground part
    REAL                                :: TRAD         ! surface radiative temperature (k)
    REAL                                :: NEE          ! net ecosys exchange (g/m2/s CO2)
    REAL                                :: GPP          ! gross primary assimilation [g/m2/s C]
    REAL                                :: NPP          ! net primary productivity [g/m2/s C]
    REAL                                :: FVEGMP       ! greenness vegetation fraction [-]
    REAL                                :: RUNSF        ! surface runoff [mm/s]
    REAL                                :: RUNSB        ! subsurface runoff [mm/s]
    REAL                                :: QTLDRN       ! tile drainage [mm per step]
    REAL                                :: ECAN         ! evaporation of intercepted water (mm/s)
    REAL                                :: ETRAN        ! transpiration rate (mm/s)
    REAL                                :: ESOIL        ! soil surface evaporation rate (mm/s]
    REAL                                :: FSA          ! total absorbed solar radiation (w/m2)
    REAL                                :: FIRA         ! total net longwave rad (w/m2) [+ to atm]
    REAL                                :: APAR         ! photosyn active energy by canopy (w/m2)
    REAL                                :: PSN          ! total photosynthesis (umol co2/m2/s) [+]
    REAL                                :: SAV          ! solar rad absorbed by veg. (w/m2)
    REAL                                :: SAG          ! solar rad absorbed by ground (w/m2)
    REAL                                :: RSSUN        ! sunlit leaf stomatal resistance (s/m)
    REAL                                :: RSSHA        ! shaded leaf stomatal resistance (s/m)
    REAL, DIMENSION(1:2)                :: ALBSND       ! snow albedo (direct)
    REAL, DIMENSION(1:2)                :: ALBSNI       ! snow albedo (diffuse)
    REAL                                :: RB           ! leaf boundary layer resistance (s/m)
    REAL                                :: LAISUN       ! sunlit leaf area index (m2/m2)
    REAL                                :: LAISHA       ! shaded leaf area index (m2/m2)
    REAL                                :: BGAP         ! between gap fraction
    REAL                                :: WGAP         ! within gap fraction
    REAL                                :: TGV          ! under canopy ground temperature[K]
    REAL                                :: TGB          ! bare ground temperature [K]
    REAL                                :: CHV          ! sensible heat exchange coefficient vegetated
    REAL                                :: CHB          ! sensible heat exchange coefficient bare-ground
    REAL                                :: IRC          ! canopy net LW rad. [w/m2] [+ to atm]
    REAL                                :: IRG          ! veg ground net LW rad. [w/m2] [+ to atm]
    REAL                                :: SHC          ! canopy sen. heat [w/m2]   [+ to atm]
    REAL                                :: SHG          ! veg ground sen. heat [w/m2]   [+ to atm]
    REAL                                :: EVG          ! veg ground evap. heat [w/m2]  [+ to atm]
    REAL                                :: GHV          ! veg ground heat flux [w/m2]  [+ to soil]
    REAL                                :: IRB          ! bare net longwave rad. [w/m2] [+ to atm]
    REAL                                :: SHB          ! bare sensible heat [w/m2]     [+ to atm]
    REAL                                :: EVB          ! bare evaporation heat [w/m2]  [+ to atm]
    REAL                                :: GHB          ! bare ground heat flux [w/m2] [+ to soil]
    REAL                                :: TR           ! transpiration [w/m2]  [+ to atm]
    REAL                                :: EVC          ! canopy evaporation heat [w/m2]  [+ to atm]
    REAL                                :: CHLEAF       ! leaf exchange coefficient
    REAL                                :: CHUC         ! under canopy exchange coefficient
    REAL                                :: CHV2         ! veg 2m exchange coefficient
    REAL                                :: CHB2         ! bare 2m exchange coefficient
    REAL                                :: PAHV         ! precipitation advected heat - vegetation net (W/m2)
    REAL                                :: PAHG         ! precipitation advected heat - under canopy net (W/m2)
    REAL                                :: PAHB         ! precipitation advected heat - bare ground net (W/m2)
    REAL                                :: PAH          ! precipitation advected heat - total (W/m2)

! Intermediate terms

    REAL                                :: FPICE        ! snow fraction of precip
    REAL                                :: FCEV         ! canopy evaporation heat (w/m2) [+ to atm]
    REAL                                :: FGEV         ! ground evaporation heat (w/m2) [+ to atm]
    REAL                                :: FCTR         ! transpiration heat flux (w/m2) [+ to atm]
    REAL                                :: QSNBOT       ! snowmelt out bottom of pack [mm/s]
    REAL                                :: PONDING      ! snowmelt with no pack [mm]
    REAL                                :: PONDING1     ! snowmelt with no pack [mm]
    REAL                                :: PONDING2     ! snowmelt with no pack [mm]

! Local terms

    REAL                                :: FSR          ! total reflected solar radiation (w/m2)
    REAL, DIMENSION(-2:0)               :: FICEOLD      ! snow layer ice fraction []
    REAL                                :: CO2PP        ! CO2 partial pressure [Pa]
    REAL                                :: O2PP         ! O2 partial pressure [Pa]
    REAL, DIMENSION(1:NSOIL)            :: ZSOIL        ! depth to soil interfaces [m]
    REAL                                :: FOLN         ! nitrogen saturation [%]

    REAL                                :: QC           ! cloud specific humidity for MYJ [not used]
    REAL                                :: PBLH         ! PBL height for MYJ [not used]
    REAL                                :: DZ8W1D       ! model level heights for MYJ [not used]

    INTEGER                             :: I
    INTEGER                             :: J
    INTEGER                             :: K
    INTEGER                             :: ICE
    INTEGER                             :: SLOPETYP
    LOGICAL                             :: IPRINT

    INTEGER                             :: SOILCOLOR    ! soil color index
    INTEGER                             :: IST          ! surface type 1-soil; 2-lake
    INTEGER                             :: YEARLEN

    INTEGER, PARAMETER                  :: NSNOW = NOAHMP_NSNOW ! number of snow layers fixed to 3
    REAL, PARAMETER                     :: undefined_value = -1.E36

    REAL, DIMENSION(1:NSOIL)            :: SMCMAX_COL   ! porosity for SOILSAT and the Crocus clamp
    LOGICAL                             :: URBAN_CELL   ! urban vegetation type (1, 31-33)
    type(noahmp_type) :: noahmp_col


    INTEGER,                INTENT(IN)                 :: act_level
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable :: PSNOWALBXY    ! Prognostic surface snow albedo
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWHEATXY
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWRHOXY
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWSWEXY
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWGRAN1XY   ! Snow layer(s) grain parameter 1
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWGRAN2XY   ! Snow layer(s) grain parameter 2
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWHISTXY       ! Snow layer(s) grain historical parameter
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable :: PSNOWAGEXY ! Snow grain age

    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable   :: PSNOWLIQXY
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable   :: PSNOWTEMPXY
    REAL, DIMENSION(:,:,:), INTENT(INOUT), allocatable   :: PSNOWDZXY

    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  :: PSNOWTHRUFALXY ! rate that liquid water leaves snow pack [kg/(m2 s)]   (should only be out)
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  :: PSNOWHEIGHTXY   ! integrated crocus snowheight PSNOWDZXY
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  :: PSNOWTOTSWEXY   ! crocus snowheight PSNOWSWE
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  ::   FLOW_ICE
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  ::   FLOW_SNOW
    INTEGER,DIMENSION(:,:), INTENT(INOUT), allocatable  :: GLACINFO
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  :: GLACT
    INTEGER,                INTENT(IN)                  :: crocus_opt
    REAL, DIMENSION(:,:),   INTENT(INOUT), allocatable  :: VIS_ICEALB

    INTEGER                                             :: GLACINFOH,GLACR ! glacier info
    LOGICAL                                             :: GLACIER_V5  ! land ice run with Noah-MP v5 NoahmpMainGlacier
    LOGICAL                                             :: GLACIER_CELL ! land ice point (v5 glacier or Crocus glacier)
    CHARACTER(LEN=11)                                   :: HSNOWRES
    CHARACTER(LEN=3)                                    :: HIMPLICIT_WIND
    LOGICAL                                             :: OGLACIER

    REAL, DIMENSION(1)                :: ZP_RRSNOW ,ZP_PSN3L, ZP_QA
    REAL, DIMENSION(1)                :: ZP_PEW_A_COEF, ZP_PEW_B_COEF
    REAL, DIMENSION(1)                :: ZP_PET_A_COEF, ZP_PEQ_A_COEF
    REAL, DIMENSION(1)                :: ZP_PET_B_COEF, ZP_PEQ_B_COEF
    REAL, PARAMETER                   :: ZTFRZ = 273.16 !freezing/melting point (k)
    REAL                              :: ZFPICE ! snow fraction of precip
    REAL, DIMENSION(1)                :: FOO1, FOO2
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWSWE
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWDZ
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWRHO
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWHEAT
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWTEMP
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWLIQ
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWGRAN1
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWGRAN2
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWHIST
    REAL, DIMENSION(:,:), allocatable :: ZP_SNOWAGE

    REAL, DIMENSION(1) :: ZP_VMOD,ZP_RHOA, ZP_UREF
    REAL, DIMENSION(1) :: ZP_EXNS, ZP_EXNA, ZP_DIRCOSZW
    REAL, DIMENSION(1) :: ZP_Z0NAT
    REAL, DIMENSION(1) :: ZP_Z0HNAT, ZP_ALB, ZP_SOILCOND
    REAL, DIMENSION(1) :: ZP_D_G,ZP_SNOWALB, ZP_VIS_ICEALB
    REAL, DIMENSION(1) :: ZFLOW_ICE, ZFLOW_SNOW
    REAL, DIMENSION(1) :: ZP_THRUFAL, ZP_GRNDFLUX, ZP_EVAPCOR
    REAL, DIMENSION(1) :: ZP_RNSNOW, ZP_GFLUXSNOW, ZP_HPSNOW
    REAL, DIMENSION(1) :: ZP_LEL3L, ZP_SNDRIFT, ZP_RI
    REAL, DIMENSION(1) :: ZP_SNOWHMASS
    REAL, DIMENSION(1) :: ZP_USTARSNOW
    REAL, DIMENSION(1) :: ZP_VEGTYPE, ZP_ZENITH
    REAL, DIMENSION(1) :: ZP_PS        ! PSFC
    REAL, DIMENSION(1) :: ZP_SRSNOW    ! QSNOW
    REAL, DIMENSION(1) :: ZP_TA        ! T_ML
    REAL, DIMENSION(1) :: ZP_TG        ! TG?
    REAL, DIMENSION(1) :: ZP_SW_RAD    ! SWDN
    REAL, DIMENSION(1) :: ZP_LW_RAD    ! LWDN
    REAL, DIMENSION(1) :: ZP_ZREF      ! Z_ML
    REAL, DIMENSION(1) :: ZP_HSNOW     ! FSH
    REAL, DIMENSION(1) :: ZP_LES3L     ! FGEV
    REAL, DIMENSION(1) :: ZP_EVAP      ! ESOIL
    REAL, DIMENSION(1) :: ZP_EMISNOW   ! EMISSI
    REAL, DIMENSION(1) :: ZP_CDSNOW    ! CM
    REAL, DIMENSION(1) :: ZP_CHSNOW    ! CH
    REAL, DIMENSION(1) :: ZP_QS        ! QSFC1D
    REAL, DIMENSION(1) :: ZP_Z0EFF     ! effective roughness

    !     Surface diagnostics at Crocus glacier points
    REAL, PARAMETER :: SB_CROC = 5.67E-08  ! Stefan-Boltzmann constant [W/m2/K4], as in Noah-MP
    REAL            :: F2M                 ! 2-m fraction of the log profile to the forcing level

    !     Added  fluxes:
    REAL,DIMENSION(1) :: ZP_FSA_CROCUS
    REAL,DIMENSION(1) :: ZP_FSR_CROCUS
    REAL,DIMENSION(1) :: ZP_FIRA_CROCUS

    LOGICAL      :: OSNOWDRIFT, OSNOWDRIFT_SUBLIM ! activate snowdrift, sublimation during drift
    LOGICAL      :: OSNOW_ABS_ZENITH ! activate parametrization of solar absorption for polar regions
    CHARACTER(3) :: HSNOWMETAMO, HSNOWRAD

    REAL,   DIMENSION( 1:NSOIL)    :: liq_frac

    ! crocus, assign mock local values, and initialize. These values should be in namelist.
    if (crocus_opt /= 0) then
       allocate(ZP_SNOWSWE  (1,1:act_level))
       allocate(ZP_SNOWDZ   (1,1:act_level))
       allocate(ZP_SNOWRHO  (1,1:act_level))
       allocate(ZP_SNOWHEAT (1,1:act_level))
       allocate(ZP_SNOWTEMP (1,1:act_level))
       allocate(ZP_SNOWLIQ  (1,1:act_level))
       allocate(ZP_SNOWGRAN1(1,1:act_level))
       allocate(ZP_SNOWGRAN2(1,1:act_level))
       allocate(ZP_SNOWHIST (1,1:act_level))
       allocate(ZP_SNOWAGE  (1,1:act_level))

       HSNOWRES = 'ISBA-SNOW3L'  !   'DEF'
       OGLACIER = .false.
       !      OGLACIER = .true.
       HIMPLICIT_WIND = 'NEW'
       !      HIMPLICIT_WIND = 'OLD'

       ZP_VEGTYPE = 1.0
       OSNOWDRIFT = .true.
       OSNOWDRIFT_SUBLIM = .true.
       OSNOW_ABS_ZENITH = .false.
       HSNOWMETAMO = 'B92'
       !      HSNOWMETAMO = 'C13'
       HSNOWRAD         = 'B92'
       !     HSNOWRAD         = 'TAR2'
    else
       allocate(ZP_SNOWDZ   (1,1)) ! This is allocated to avoid SEGFAULT when crocus_opt=0 and
       ZP_SNOWDZ = 0.0             ! optimization is off
    end if ! crocus_opt /= 0

! ----------------------------------------------------------------------

! ---------- Initialize submodule NoahmpIO bridge (once) ----------
    CALL INIT_NOAHMPIO_BRIDGE(NSOIL)

    IPRINT    =  .false.                     ! debug printout

    YEARLEN = 365                            ! find length of year for phenology (also S Hemisphere)
    if (mod(YR,4) == 0) then
       YEARLEN = 366
       if (mod(YR,100) == 0) then
          YEARLEN = 365
          if (mod(YR,400) == 0) then
             YEARLEN = 366
          endif
       endif
    endif

    ZSOIL(1) = -DZS(1)                    ! depth to soil interfaces (<0) [m]
    DO K = 2, NSOIL
       ZSOIL(K) = -DZS(K) + ZSOIL(K-1)
    END DO

! Set per-call scalar values on NoahmpIO bridge
    NoahmpIO_sub%DTBL    = DT
    NoahmpIO_sub%DX      = DX
    NoahmpIO_sub%DY      = DX
    NoahmpIO_sub%JULIAN  = JULIAN
    NoahmpIO_sub%YEARLEN = YEARLEN
    NoahmpIO_sub%calculate_soil    = .true.
    NoahmpIO_sub%soil_update_steps = 1
    NoahmpIO_sub%SF_URBAN_PHYSICS  = 0
    NoahmpIO_sub%ZSOIL(1:NSOIL) = ZSOIL(1:NSOIL)

! Set physics options on NoahmpIO bridge. Sourced from noahmp_io_singleton
! (populated by NoahmpReadNamelist), not from the IDVEG/IOPT_*/IOPT_RUN dummy
! arguments above -- those are still passed in (module_NoahMP_hrldas_driver.F
! unpacks the same noah_lsm% fields into them) but are no longer used here.
!
! IOPT_RUNSUB is SUBSURFACE_RUNOFF_OPTION; when that is not set in the
! namelist, NoahmpReadNamelist makes it follow SURFACE_RUNOFF_OPTION (or the
! deprecated RUNOFF_OPTION), preserving the old single-option behavior.
    NoahmpIO_sub%IOPT_DVEG    = noahmp_io_singleton%IOPT_DVEG
    NoahmpIO_sub%IOPT_CRS     = noahmp_io_singleton%IOPT_CRS
    NoahmpIO_sub%IOPT_BTR     = noahmp_io_singleton%IOPT_BTR
    NoahmpIO_sub%IOPT_RUNSRF  = noahmp_io_singleton%IOPT_RUNSRF
    NoahmpIO_sub%IOPT_RUNSUB  = noahmp_io_singleton%IOPT_RUNSUB
    NoahmpIO_sub%IOPT_SFC     = noahmp_io_singleton%IOPT_SFC
    NoahmpIO_sub%IOPT_FRZ     = noahmp_io_singleton%IOPT_FRZ
    NoahmpIO_sub%IOPT_INF     = noahmp_io_singleton%IOPT_INF
    NoahmpIO_sub%IOPT_RAD     = noahmp_io_singleton%IOPT_RAD
    NoahmpIO_sub%IOPT_ALB     = noahmp_io_singleton%IOPT_ALB
    NoahmpIO_sub%IOPT_SNF     = noahmp_io_singleton%IOPT_SNF
    NoahmpIO_sub%IOPT_TBOT    = noahmp_io_singleton%IOPT_TBOT
    NoahmpIO_sub%IOPT_STC     = noahmp_io_singleton%IOPT_STC
    NoahmpIO_sub%IOPT_GLA     = noahmp_io_singleton%IOPT_GLA
    NoahmpIO_sub%IOPT_RSF     = noahmp_io_singleton%IOPT_RSF
    NoahmpIO_sub%IOPT_SOIL    = noahmp_io_singleton%IOPT_SOIL
    NoahmpIO_sub%IOPT_PEDO    = noahmp_io_singleton%IOPT_PEDO
    NoahmpIO_sub%IOPT_CROP    = noahmp_io_singleton%IOPT_CROP
    ! IOPT_TKSNO must be in 1..5; the refactored SnowThermalProperty leaves
    ! ThermConductSnow at its undefined_real init value (~3.4e38) otherwise,
    ! which propagates as NaN through GrdHeatCoeff into the ground-temperature
    ! N-R solve. 1 = Stieglitz(Yen,1965), the documented default. This used to
    ! be hardcoded to sidestep the bug; now read from the namelist (like the
    ! other options above) with an explicit range check standing in for the
    ! old hardcode's implicit protection.
    NoahmpIO_sub%IOPT_TKSNO   = noahmp_io_singleton%IOPT_TKSNO
    if (NoahmpIO_sub%IOPT_TKSNO < 1 .or. NoahmpIO_sub%IOPT_TKSNO > 5) then
       write(*,'(" ***** ERROR: SNOW_THERMAL_CONDUCTIVITY (IOPT_TKSNO) = ", I0, &
                 " is out of range; must be 1..5 (see SnowThermalProperty).")') &
             NoahmpIO_sub%IOPT_TKSNO
       stop " ***** ERROR: SNOW_THERMAL_CONDUCTIVITY out of range"
    endif
    ! IOPT_TDRN/IRR/IRRM/INFDV (tile drainage, irrigation, DVIC infiltration)
    ! were previously hardcoded off/default here because WRF-Hydro's driver
    ! never wired them to a namelist option at all. Now read directly from
    ! the namelist like the rest, so these NoahMP-upstream ag options work
    ! here as soon as they're finalized upstream, with no further change
    ! needed on the WRF-Hydro side.
    NoahmpIO_sub%IOPT_TDRN    = noahmp_io_singleton%IOPT_TDRN
    NoahmpIO_sub%IOPT_IRR     = noahmp_io_singleton%IOPT_IRR
    NoahmpIO_sub%IOPT_IRRM    = noahmp_io_singleton%IOPT_IRRM
    NoahmpIO_sub%IOPT_INFDV   = noahmp_io_singleton%IOPT_INFDV
    ! Options added in Noah-MP v5.1/v5.2. Without these the bridge leaves them
    ! at 0, which matches no branch in the physics: snowpack compaction
    ! (SnowWaterMain) and ground snow cover fraction (EnergyMain) were then
    ! silently skipped.
    !   IOPT_COMPACT: SNOW_COMPACTION_OPTION (1 Anderson1976, 2 Abolafia-Rosenzweig2024)
    !   IOPT_SCF    : SNOW_COVER_OPTION      (1 Niu&Yang2007, 2 Abolafia-Rosenzweig2025)
    NoahmpIO_sub%IOPT_COMPACT = noahmp_io_singleton%IOPT_COMPACT
    NoahmpIO_sub%IOPT_SCF     = noahmp_io_singleton%IOPT_SCF
    NoahmpIO_sub%IOPT_WETLAND = noahmp_io_singleton%IOPT_WETLAND
    if (NoahmpIO_sub%IOPT_COMPACT < 1 .or. NoahmpIO_sub%IOPT_COMPACT > 2) &
       call wrf_error_fatal('SNOW_COMPACTION_OPTION (IOPT_COMPACT) must be 1 or 2')
    if (NoahmpIO_sub%IOPT_SCF < 1 .or. NoahmpIO_sub%IOPT_SCF > 2) &
       call wrf_error_fatal('SNOW_COVER_OPTION (IOPT_SCF) must be 1 or 2')
    ! The wetland model carries per-cell state (wetland storage) that the 1x1
    ! bridge does not copy in/out; it is not wired up for WRF-Hydro yet.
    if (NoahmpIO_sub%IOPT_WETLAND /= 0) &
       call wrf_error_fatal('WETLAND_OPTION > 0 is not yet supported with WRF-Hydro; set WETLAND_OPTION = 0')
    ! SNICAR (SNOW_ALBEDO_OPTION = 3): optics/aging tables are read in
    ! INIT_NOAHMPIO_BRIDGE and the per-layer state is in SNICAR_STATE.
    ! Aerosol deposition must come from NoahmpTable.TBL: the gridded
    ! deposition forcing fields (BCPHI ... DUST5) are not read by WRF-Hydro.
    if (NoahmpIO_sub%IOPT_ALB == 3) then
       if (.not. NoahmpIO_sub%SNICAR_AEROSOL_READTABLE) &
          call wrf_error_fatal('SNOW_ALBEDO_OPTION = 3 (SNICAR) with WRF-Hydro requires SNICAR_AEROSOL_READTABLE = .true. (gridded aerosol deposition forcing is not yet supported)')
       if (.not. allocated(SNICAR_STATE)) &
          call wrf_error_fatal('SNOW_ALBEDO_OPTION = 3 (SNICAR): SNICAR_STATE was not allocated by the driver')
    endif
    ! Surface/subsurface runoff consistency. Each of these combinations
    ! would run without error but give inconsistent physics:
    !  - MMF (5) must be used for both: WRF-Hydro's MMF groundwater setup,
    !    lateral flow and restart I/O key off SURFACE_RUNOFF_OPTION = 5, and
    !    the MMF water table is only updated by the MMF subsurface scheme.
    !  - The TOPMODEL surface runoff options (1, 2) compute saturated area from
    !    the water table depth, which only subsurface options 1 and 2 update.
    !    With any other subsurface option it stays at its initial value.
    !  - Dynamic VIC surface runoff (8) sets the water table depth itself, so it
    !    conflicts with subsurface options 1 and 2, which also set it.
    if (NoahmpIO_sub%IOPT_RUNSRF < 1 .or. NoahmpIO_sub%IOPT_RUNSRF > 8) &
       call wrf_error_fatal('SURFACE_RUNOFF_OPTION must be 1..8')
    if (NoahmpIO_sub%IOPT_RUNSUB < 1 .or. NoahmpIO_sub%IOPT_RUNSUB > 8) &
       call wrf_error_fatal('SUBSURFACE_RUNOFF_OPTION must be 1..8')
    if ((NoahmpIO_sub%IOPT_RUNSRF == 5) .neqv. (NoahmpIO_sub%IOPT_RUNSUB == 5)) &
       call wrf_error_fatal('SURFACE_RUNOFF_OPTION and SUBSURFACE_RUNOFF_OPTION must both be 5 (MMF) when either is 5')
    if ((NoahmpIO_sub%IOPT_RUNSRF == 1 .or. NoahmpIO_sub%IOPT_RUNSRF == 2) .and. &
        .not. (NoahmpIO_sub%IOPT_RUNSUB == 1 .or. NoahmpIO_sub%IOPT_RUNSUB == 2)) &
       call wrf_error_fatal('SURFACE_RUNOFF_OPTION = 1 or 2 (TOPMODEL) requires SUBSURFACE_RUNOFF_OPTION = 1 or 2')
    if (NoahmpIO_sub%IOPT_RUNSRF == 8 .and. &
        (NoahmpIO_sub%IOPT_RUNSUB == 1 .or. NoahmpIO_sub%IOPT_RUNSUB == 2)) &
       call wrf_error_fatal('SURFACE_RUNOFF_OPTION = 8 (dynamic VIC) cannot be used with SUBSURFACE_RUNOFF_OPTION = 1 or 2')
    ! Options whose inputs or per-cell state the 1x1 bridge does not pass yet.
    !  - Soil data: the bridge always overrides the soil hydraulic parameters
    !    with the per-cell values from the soil properties file. Options 2 and
    !    3 need soil texture/composition fields that are never passed, and
    !    option 4 makes Noah-MP read 2D/3D parameter arrays (soil, VIC,
    !    irrigation, tile drainage) that are never filled.
    !  - Crop: the bridge sets the crop type to 0, so the crop model never runs.
    !  - Irrigation: its input fields (irrigation fractions) and irrigation
    !    state are not passed.
    !  - Soil timestep: the bridge runs the soil solve every Noah-MP step.
    if (NoahmpIO_sub%IOPT_SOIL /= 1) &
       call wrf_error_fatal('SOIL_DATA_OPTION must be 1 with WRF-Hydro (soil properties come from the soil properties file)')
    if (NoahmpIO_sub%IOPT_CROP /= 0) &
       call wrf_error_fatal('CROP_OPTION > 0 is not yet supported with WRF-Hydro; set CROP_OPTION = 0')
    if (NoahmpIO_sub%IOPT_IRR /= 0) &
       call wrf_error_fatal('IRRIGATION_OPTION > 0 is not yet supported with WRF-Hydro; set IRRIGATION_OPTION = 0')
    ! Tile drainage: Noah-MP only runs either scheme with SURFACE_RUNOFF_OPTION
    ! = 3 (SoilWaterMain) and otherwise silently drains nothing. The drained
    ! water goes to the channels through the routing (TDRAINRT = 1, checked in
    ! land_driver_ini). Parameters are the soil-type values from
    ! noahmp_tiledrain_parameters in NoahmpTable.TBL, or with SPATIAL_SOIL
    ! the seven gridded fields from the soil properties file.
    if (NoahmpIO_sub%IOPT_TDRN < 0 .or. NoahmpIO_sub%IOPT_TDRN > 2) &
       call wrf_error_fatal('TILE_DRAINAGE_OPTION must be 0, 1 (simple) or 2 (Hooghoudt)')
    if (NoahmpIO_sub%IOPT_TDRN > 0 .and. NoahmpIO_sub%IOPT_RUNSRF /= 3) &
       call wrf_error_fatal('TILE_DRAINAGE_OPTION > 0 requires SURFACE_RUNOFF_OPTION = 3 (Noah-MP runs tile drainage only with that option)')
    if (noahmp_io_singleton%soiltstep > 0.0) then
       if (nint(noahmp_io_singleton%soiltstep / DT) > 1) &
          call wrf_error_fatal('SOIL_TIMESTEP longer than NOAH_TIMESTEP is not yet supported with WRF-Hydro; set SOIL_TIMESTEP = 0')
    endif
! -----------------------------------------------------------------

    JLOOP : DO J=jts,jte
       IF(ITIMESTEP == 1)THEN
          DO I=its,ite
             IF((XLAND(I,J)-1.5) >= 0.) THEN    ! Open water case
                IF(XICE(I,J) == 1. .AND. IPRINT) PRINT *,' sea-ice at water point, I=',I,'J=',J
                SMSTAV(I,J) = 1.0
                SMSTOT(I,J) = 1.0
                DO K = 1, NSOIL
                   SMOIS(I,K,J) = 1.0
                    TSLB(I,K,J) = 273.16
                ENDDO
             ELSE
                IF(XICE(I,J) == 1.) THEN        ! Sea-ice case
                   SMSTAV(I,J) = 1.0
                   SMSTOT(I,J) = 1.0
                   DO K = 1, NSOIL
                      SMOIS(I,K,J) = 1.0
                   ENDDO
                ENDIF
             ENDIF
          ENDDO
       ENDIF                                                               ! end of initialization over ocean


!-----------------------------------------------------------------------
   ILOOP : DO I = its, ite
      ! Reset GLACR and ICE at the start of every iteration
      GLACR = 0
      ICE   = 0
      GLACIER_V5 = .false.

    IF (XICE(I,J) >= XICE_THRES) THEN
       ICE = 1                            ! Sea-ice point

       SH2O  (i,1:NSOIL,j) = 1.0
       XLAIXY(i,j)         = 0.01

       CYCLE ILOOP ! Skip any processing at sea-ice points

    ELSE

       IF((XLAND(I,J)-1.5) >= 0.) CYCLE ILOOP   ! Open water case

!     2D to 1D

! IN only

       COSZ   = COSZIN  (I,J)                         ! cos zenith angle []
       QTLDRN = 0.0                                   ! tile drainage; stays 0 on glacier cells
       LAT    = XLATIN  (I,J)                         ! latitude [rad]
       Z_ML   = 0.5*DZ8W(I,1,J)                       ! DZ8W: thickness of full levels; ZLVL forcing height [m]
       VEGTYP = IVGTYP(I,J)                           ! vegetation type
       SOILTYP= ISLTYP(I,J)                           ! soil type
       FVEG   = VEGFRA(I,J)/100.                      ! vegetation fraction [0-1]
       FVGMAX = VEGMAX (I,J)/100.                     ! Vegetation fraction annual max [0-1]
       ! Guard against netCDF _FillValue (~9.97e36) or NaN in geogrid VEGFRA/VEGMAX:
       ! the refactored submodule propagates these straight into the canopy energy
       ! balance and produces NaN TG. Treat missing values as bare (FVEG=0).
       if ( (FVEG /= FVEG) .or. (FVEG > 1.0) .or. (FVEG < 0.0) ) FVEG = 0.0
       if ( (FVGMAX /= FVGMAX) .or. (FVGMAX > 1.0) .or. (FVGMAX < 0.0) ) FVGMAX = 0.0
       TBOT = TMN(I,J)                                ! Fixed deep soil temperature for land
       T_ML   = T3D(I,1,J)                            ! temperature defined at intermediate level [K]
       Q_ML   = QV3D(I,1,J)/(1.0+QV3D(I,1,J))         ! convert from mixing ratio to specific humidity [kg/kg]
       U_ML   = U_PHY(I,1,J)                          ! u-wind at interface [m/s]
       V_ML   = V_PHY(I,1,J)                          ! v-wind at interface [m/s]
       SWDN   = SWDOWN(I,J)                           ! shortwave down from SW scheme [W/m2]
       LWDN   = GLW(I,J)                              ! total longwave down from LW scheme [W/m2]
       P_ML   =(P8W3D(I,KTS+1,J)+P8W3D(I,KTS,J))*0.5  ! surface pressure defined at intermediate level [Pa]
	                                              !    consistent with temperature, mixing ratio
       PSFC   = P8W3D(I,1,J)                          ! surface pressure defined a full levels [Pa]
       PRCP   = PRECIP_IN (I,J) / DT                  ! timestep total precip rate (glacier) [mm/s]! MB: v3.7

       CROPTYPE = 0
       if (crocus_opt /= 0) then
          ZFLOW_ICE = 0
          ZFLOW_SNOW = 0
       end if

       IF (PRESENT(MP_RAINC) .AND. PRESENT(MP_RAINNC) .AND. PRESENT(MP_SHCV) .AND. &
           PRESENT(MP_SNOW)  .AND. PRESENT(MP_GRAUP)  .AND. PRESENT(MP_HAIL)   ) THEN

         PRCPCONV  = MP_RAINC (I,J)/DT                ! timestep convective precip rate [mm/s]     ! MB: v3.7
         PRCPNONC  = MP_RAINNC(I,J)/DT                ! timestep non-convective precip rate [mm/s] ! MB: v3.7
         PRCPSHCV  = MP_SHCV(I,J)  /DT                ! timestep shallow conv precip rate [mm/s]   ! MB: v3.7
         PRCPSNOW  = MP_SNOW(I,J)  /DT                ! timestep snow precip rate [mm/s]           ! MB: v3.7
         PRCPGRPL  = MP_GRAUP(I,J) /DT                ! timestep graupel precip rate [mm/s]        ! MB: v3.7
         PRCPHAIL  = MP_HAIL(I,J)  /DT                ! timestep hail precip rate [mm/s]           ! MB: v3.7

         PRCPOTHR  = PRCP - PRCPCONV - PRCPNONC - PRCPSHCV ! take care of other (fog) contained in rainbl
	 PRCPOTHR  = MAX(0.0,PRCPOTHR)
	 PRCPNONC  = PRCPNONC + PRCPOTHR
         PRCPSNOW  = PRCPSNOW + SR(I,J)  * PRCPOTHR
       ELSE
         PRCPCONV  = 0.
         PRCPNONC  = PRCP
         PRCPSHCV  = 0.
         PRCPSNOW  = SR(I,J) * PRCP
         PRCPGRPL  = 0.
         PRCPHAIL  = 0.
       ENDIF

! IN/OUT fields

       ISNOW                 = ISNOWXY (I,J)                ! snow layers []
       SMC  (      1:NSOIL)  = SMOIS   (I,      1:NSOIL,J)  ! soil total moisture [m3/m3]
       SMH2O(      1:NSOIL)  = SH2O    (I,      1:NSOIL,J)  ! soil liquid moisture [m3/m3]
       STC  (-NSNOW+1:    0) = TSNOXY  (I,-NSNOW+1:    0,J) ! snow temperatures [K]
       STC  (      1:NSOIL)  = TSLB    (I,      1:NSOIL,J)  ! soil temperatures [K]
       SWE                   = SNOW    (I,J)                ! snow water equivalent [mm]
       SNDPTH                = SNOWH   (I,J)                ! snow depth [m]
       QSFC1D                = QSFC    (I,J)

! INOUT (with no Noah LSM equivalent)

       TV                    = TVXY    (I,J)                ! leaf temperature [K]
       TG                    = TGXY    (I,J)                ! ground temperature [K]
       CANLIQ                = CANLIQXY(I,J)                ! canopy liquid water [mm]
       CANICE                = CANICEXY(I,J)                ! canopy frozen water [mm]
       EAH                   = EAHXY   (I,J)                ! canopy vapor pressure [Pa]
       TAH                   = TAHXY   (I,J)                ! canopy temperature [K]
       CM                    = CMXY    (I,J)                ! avg. momentum exchange (MP only) [m/s]
       CH                    = CHXY    (I,J)                ! avg. heat exchange (MP only) [m/s]
       FWET                  = FWETXY  (I,J)                ! canopy fraction wet or snow
       SNEQVO                = SNEQVOXY(I,J)                ! SWE previous timestep
       ALBOLD                = ALBOLDXY(I,J)                ! albedo previous timestep, for snow aging
       QSNOW                 = QSNOWXY (I,J)                ! snow falling on ground
       QRAIN                 = QRAINXY (I,J)                ! rain falling on ground
       WSLAKE                = WSLAKEXY(I,J)                ! lake water storage (can be neg.) (mm)
       ZWT                   = ZWTXY   (I,J)                ! depth to water table [m]
       WA                    = WAXY    (I,J)                ! water storage in aquifer [mm]
       WT                    = WTXY    (I,J)                ! water in aquifer&saturated soil [mm]
       ZSNSO(-NSNOW+1:NSOIL) = ZSNSOXY (I,-NSNOW+1:NSOIL,J) ! depth to layer interface
       SNICE(-NSNOW+1:    0) = SNICEXY (I,-NSNOW+1:    0,J) ! snow layer ice content
       SNLIQ(-NSNOW+1:    0) = SNLIQXY (I,-NSNOW+1:    0,J) ! snow layer water content
       LFMASS                = LFMASSXY(I,J)                ! leaf mass
       RTMASS                = RTMASSXY(I,J)                ! root mass
       STMASS                = STMASSXY(I,J)                ! stem mass
       WOOD                  = WOODXY  (I,J)                ! mass of wood (incl. woody roots) [g/m2]
       STBLCP                = STBLCPXY(I,J)                ! stable carbon pool
       FASTCP                = FASTCPXY(I,J)                ! fast carbon pool
       PLAI                  = XLAIXY  (I,J)                ! leaf area index [-] (no snow effects)
       PSAI                  = XSAIXY  (I,J)                ! stem area index [-] (no snow effects)
       TAUSS                 = TAUSSXY (I,J)                ! non-dimensional snow age
       SMCEQ(       1:NSOIL) = SMOISEQ (I,       1:NSOIL,J)
       SMCWTD                = SMCWTDXY(I,J)
       RECH                  = 0.
       DEEPRECH              = 0.

       SLOPETYP     = 1                               ! set underground runoff slope term
       IST          = 1                               ! MP surface type: 1 = land; 2 = lake
       SOILCOLOR    = 4                               ! soil color: assuming a middle color category ?????????

       IF(SOILTYP == 14 .AND. XICE(I,J) == 0.) THEN
          IF(IPRINT) PRINT *, ' SOIL TYPE FOUND TO BE WATER AT A LAND-POINT'
          IF(IPRINT) PRINT *, i,j,'RESET SOIL in surfce.F'
          SOILTYP = 7
       ENDIF

       URBAN_CELL = NOAHMP_URBAN_VEGTYPE(VEGTYP)

       ! Porosity used by the bridge itself (SOILSAT outputs and the Crocus
       ! melt-out clamp), as the legacy parameters%smcmax was: spatial or table
       ! value, the IMPERV_OPTION = 9 urban override, and a 1.0 cap
#ifdef SPATIAL_SOIL
       SMCMAX_COL(1:NSOIL) = SMCMAX_3D(I,1:NSOIL,J)
#else
       SMCMAX_COL(1:NSOIL) = NoahmpIO_sub%SMCMAX_TABLE(SOILTYP)
#endif
       if (URBAN_CELL .and. IOPT_IMPERV == 9) SMCMAX_COL(1:NSOIL) = 0.45
       SMCMAX_COL(1:NSOIL) = min(SMCMAX_COL(1:NSOIL), 1.0)

       GRAIN = 0.0                ! mass of grain [g/m2]
       GDD   = 0.0                ! growing degree days
       PGS   = 0                  ! crop growth stage

! Initialized local

       FICEOLD = 0.0
       FICEOLD(ISNOW+1:0) = SNICEXY(I,ISNOW+1:0,J) &  ! snow ice fraction
           /(SNICEXY(I,ISNOW+1:0,J)+SNLIQXY(I,ISNOW+1:0,J))
       CO2PP  = NoahmpIO_sub%CO2_TABLE * P_ML         ! partial pressure co2 [Pa]
       O2PP   = NoahmpIO_sub%O2_TABLE  * P_ML         ! partial pressure  o2 [Pa]
       FOLN   = 1.0                                   ! for now, set to nitrogen saturation
       QC     = undefined_value                       ! test dummy value
       PBLH   = undefined_value                       ! test dummy value ! PBL height
       DZ8W1D = DZ8W (I,1,J)                          ! thickness of atmospheric layers

! Initialize crocus, !  Do this before NOAHMP, so that outputs (such as TG) from Noah-mp glacier affect Crocus this step
       if (crocus_opt /= 0) then
          GLACINFOH = GLACINFO(I,J)   ! vegetation type

          ZP_SNOWSWE(1,1:act_level) = PSNOWSWEXY(I,1:act_level,J)
          ZP_SNOWRHO(1,1:act_level) = PSNOWRHOXY(I,1:act_level,J)
          ZP_SNOWHEAT(1,1:act_level) = PSNOWHEATXY(I,1:act_level,J)
          ZP_SNOWGRAN1(1,1:act_level) = PSNOWGRAN1XY(I,1:act_level,J)
          ZP_SNOWGRAN2(1,1:act_level) = PSNOWGRAN2XY(I,1:act_level,J)
          ZP_SNOWHIST(1,1:act_level) = PSNOWHISTXY(I,1:act_level,J)
          ZP_SNOWAGE(1,1:act_level)= PSNOWAGEXY(I,1:act_level,J)
          ZP_SNOWLIQ(1,1:act_level) = PSNOWLIQXY(I,1:act_level,J)
          ZP_SNOWTEMP(1,1:act_level) = PSNOWTEMPXY(I,1:act_level,J)
          ZP_SNOWDZ(1,1:act_level) = PSNOWDZXY(I,1:act_level,J)
          ZP_SNOWALB(1) =  PSNOWALBXY(I,J)
          ZP_EVAP(1)    =  0 !PSNOWEVAPXY(I,J)
          ZP_vis_icealb(1) = VIS_ICEALB(I,J)

          ZP_ZENITH    = ACOS(COSZIN(I,J))

          ! Currently the surfex naming convention is being used
          ZP_PS(1)  =   PSFC
          ZP_SRSNOW(1) = QSNOW
          ZP_TA(1) = T_ML
          ZP_TG(1)  =  TSLB(i,1,j)
          IF (ZP_SNOWTEMP(1,3) .ne. 0 ) then
             ZP_TG(1)  =  (TSLB(i,1,j)+ZP_SNOWTEMP(1,3))/2.
          end if
          ZP_RHOA(1) = P_ML/(T_ML*287.058)
          ZP_SW_RAD(1)  = SWDN
          ZP_LW_RAD(1)  = LWDN
          ZP_ZREF(1)       = Z_ML
          ZP_HSNOW(1)   = FSH
          ZP_LES3L(1)      = FGEV
          ZP_EVAP(1)       = ESOIL
          ZP_EMISNOW(1) = EMISSI
          ZP_CDSNOW(1)  = CM
          ZP_CHSNOW(1)  = CH
          ZP_QS(1)             = QSFC1D
          ZP_QA(1)             =Q_ML
          ZP_ALB(1)            = ALBEDO(I,J) !soil/vegetation albedo. Is SALB combined snow/soil albedo?
          ZP_EXNA(1)             = (P_ML/1.e5)** (287.04/1004.6) !(P/XP00)**(XRD/XCPD)
          ZP_EXNS(1)             = (PSFC/1.e5)** (287.04/1004.6) !(P/XP00)**(XRD/XCPD)
          ZP_DIRCOSZW(1)   = 1.0    !(for now we use a flat surface)
          ZP_UREF(1)            = Z_ML

          ZP_Z0EFF(1)          =  XZ0SN
          ZP_Z0NAT(1)         =  XZ0SN
          ZP_Z0HNAT(1)      = XZ0HSN

          !     in offline mode, A_COEF = 0, and B_COEF = variable of interest at atmospheric level  (Boone et al, 2017; The interaction between soil-biasphere-------)
          ZP_PSN3L(1)    = 1.0
          ZP_VMOD(1)     = 1.0      !(assume terrain is flat)
          ZP_D_G(1)         = 0.1   ! should read from namelits (soil_thick_input)

          !     Fluxes
          ZP_FSA_CROCUS(1)  = 0
          ZP_FSR_CROCUS(1) = 0
          ZP_FIRA_CROCUS(1) = 0

          ZP_SOILCOND(1) = 0.32333+(0.10073*(-ZSNSO(1)))

          ZP_PEW_A_COEF(1)  = 0.0
          ZP_PEW_B_COEF(1)  = sqrt(U_ML**2+V_ML**2)
          ZP_PET_A_COEF(1)    =0.0
          ZP_PEQ_A_COEF(1)   = 0.0
          ZP_PET_B_COEF(1)   = T_ML*(1.e5/P_ML)** (287.04/1004.6)
          ZP_PEQ_B_COEF(1)   = Q_ML

          ZP_VMOD(1)  =      ZP_PEW_B_COEF(1)


          ! Rain/snow partition of the forcing for Crocus (as in Noah-MP):
          ! partition precipitation into rain and snow (from CANWATER)
          ! Jordan (1991)
          IF(IOPT_SNF == 1 .OR. IOPT_SNF == 4) THEN
             IF(T_ML > ZTFRZ+2.5)THEN
                ZFPICE = 0.
             ELSE
                IF(T_ML <= ZTFRZ+0.5)THEN
                   ZFPICE = 1.0
                ELSE IF(T_ML <= ZTFRZ+2.)THEN
                   ZFPICE = 1.-(-54.632 + 0.2*T_ML)
                ELSE
                   ZFPICE = 0.6
                ENDIF
             ENDIF
          ENDIF

          IF(IOPT_SNF == 2) THEN
             IF(T_ML >= ZTFRZ+2.2) THEN
                ZFPICE = 0.
             ELSE
                ZFPICE = 1.0
             ENDIF
          ENDIF

          IF(IOPT_SNF == 3) THEN
             IF(T_ML >= ZTFRZ) THEN
                ZFPICE = 0.
             ELSE
                ZFPICE = 1.0
             ENDIF
          ENDIF

          !     Hedstrom NR and JW Pomeroy (1998), Hydrol. Processes, 12, 1611-1625
          !     fresh snow density

          ZP_RRSNOW(1)   = PRCP* (1.-ZFPICE)
          ZP_SRSNOW(1)   = PRCP*ZFPICE

          ZP_THRUFAL(:) = 0.0
      end if ! crocus_opt /= 0

       IF(VEGTYP == 25) FVEG = 0.0                  ! Set playa, lava, sand to bare
       IF(VEGTYP == 25) PLAI = 0.0
       IF(VEGTYP == 26) FVEG = 0.0                  ! hard coded for USGS
       IF(VEGTYP == 26) PLAI = 0.0
       IF(VEGTYP == 27) FVEG = 0.0
       IF(VEGTYP == 27) PLAI = 0.0

       ! If running crocus, test if glaicer has has comletely melted, then RUN NoahMP
       IF ( (crocus_opt == 0) .or. (GLACINFOH == 1 .and. ZP_SNOWDZ(1,1) .eq. 0.0)) THEN
          IF ( VEGTYP == NoahmpIO_sub%ISICE_TABLE ) THEN
             ICE = -1                           ! Land-ice point
             if (crocus_opt /= 0) &
                  GLACR = 1
             TBOT = MIN(TBOT,263.15)                      ! set deep temp to at most -10C
             GLACIER_V5 = .true.                ! Noah-MP v5 glacier (NoahmpMainGlacier) below
          ENDIF ! VEGTYP == NoahmpIO_sub%ISICE_TABLE
       ELSE IF (crocus_opt /= 0 .and. GLACINFOH == 1 .and. ZP_SNOWDZ(1,1) .gt. 0.0) THEN
          ICE = -1               ! Land-ice point
          GLACR= 1
          TBOT = MIN(TBOT,263.15) ! set deep temp to at most -10C
                                  ! for temperatre glacier, set top soil temp to 272
          ZP_TG(1) = 272.0
          ! Why is this if block here? Not sure top condition would ever trigger
          ! given we are already in an if block requiring ZP_SNOWDZ(1,1) .gt. 0.0. (AD)
          IF (ZP_SNOWDZ(1,1) .eq. 0.0 .and. ZP_SRSNOW(1) .eq. 0.0) THEN
          ELSE
            CALL SNOWCRO(HSNOWRES, OGLACIER, HIMPLICIT_WIND,                   & !(IN)
                  ZP_PEW_A_COEF, ZP_PEW_B_COEF,                                & !(IN)
                  ZP_PET_A_COEF, ZP_PEQ_A_COEF, ZP_PET_B_COEF, ZP_PEQ_B_COEF,  & !(IN)
                  ZP_SNOWSWE,ZP_SNOWRHO, ZP_SNOWHEAT, ZP_SNOWALB,              & ! (INOUT) !several layers
                  ZP_SNOWGRAN1, ZP_SNOWGRAN2, ZP_SNOWHIST, ZP_SNOWAGE, DT,     & !(INOUT) PTSTEP: (IN)
                  ZP_PS, ZP_SRSNOW, ZP_RRSNOW ,ZP_PSN3L, ZP_TA, ZP_TG,         & !(IN)
                  ZP_SW_RAD, ZP_QA, ZP_VMOD, ZP_LW_RAD, ZP_RHOA, ZP_UREF,      & !(IN)
                  ZP_EXNS, ZP_EXNA, ZP_DIRCOSZW, ZP_ZREF, ZP_Z0NAT, ZP_Z0EFF,  & !(IN)
                  ZP_Z0HNAT, ZP_ALB, ZP_SOILCOND, ZP_D_G,                      & !(IN)
                  ZP_SNOWLIQ,                                                  & !(OUT)
                  ZP_SNOWTEMP, ZP_SNOWDZ, ZP_THRUFAL, ZP_GRNDFLUX, ZP_EVAPCOR, & !(OUT)
                  ZP_RNSNOW, ZP_HSNOW, ZP_GFLUXSNOW, ZP_HPSNOW, ZP_LES3L,      & !(OUT)
                  ZP_LEL3L, ZP_EVAP, ZP_SNDRIFT, ZP_RI,                        & !(OUT)
                  ZP_EMISNOW, ZP_CDSNOW, ZP_USTARSNOW,                         & !(OUT)
                  ZP_CHSNOW, ZP_SNOWHMASS, ZP_QS,                              & !(OUT)
                  ZP_VEGTYPE, ZP_ZENITH,                                       & !(IN)
                  OSNOWDRIFT,OSNOWDRIFT_SUBLIM,                                & !(IN)
                  OSNOW_ABS_ZENITH, HSNOWMETAMO,HSNOWRAD,                      &
                  act_level, ZP_VIS_ICEALB,                                    &
                  ZP_FSA_CROCUS, ZP_FSR_CROCUS, ZP_FIRA_CROCUS,                &
                  ZFLOW_ICE, ZFLOW_SNOW,                                       &
                  I,J) !(OUT)

             ! Crocus carries the snow and ice of this column. The Noah-MP
             ! snow pack is kept empty, and the soil column is glacier ice
             ! (SMC = 1, frozen), so a column that melts out hands a clean,
             ! snow-free state to Noah-MP.
             ISNOW  = 0
             SWE    = 0.0
             SNDPTH = 0.0
             SNEQVO = 0.0
             SNICE (-NSNOW+1:0) = 0.0
             SNLIQ (-NSNOW+1:0) = 0.0
             STC   (-NSNOW+1:0) = 0.0
             ZSNSO (-NSNOW+1:0) = 0.0
             ZSNSO (1:NSOIL)    = ZSOIL(1:NSOIL)
             SMC   (1:NSOIL)    = 1.0
             SMH2O (1:NSOIL)    = 0.0
             ALBOLD = ZP_SNOWALB(1)
             QSNOW  = ZP_SRSNOW(1)
             QRAIN  = ZP_RRSNOW(1)
             FPICE  = ZFPICE

             ! Surface diagnostics from the Crocus surface state and fluxes
             EMISSI = ZP_EMISNOW(1)
             QSFC1D = ZP_QS(1)
             CH     = ZP_CHSNOW(1) * ZP_VMOD(1)   ! Crocus drag coefficients -> m/s
             CM     = ZP_CDSNOW(1) * ZP_VMOD(1)
             SALB   = ZP_SNOWALB(1)
             CHB2   = undefined_value
             QSNBOT = 0.0                         ! melt is in ZP_THRUFAL and FLOW_ICE/FLOW_SNOW
             PONDING = 0.0; PONDING1 = 0.0; PONDING2 = 0.0

             RUNSF=ZP_THRUFAL(1)
             RUNSB=0.            ! assume that there are no subsurface runoff under the glacier.
#ifdef WRF_HYDRO
             RUNSF=ZP_THRUFAL(1)+sfcheadrt(i,j)/DT
#endif

             FOO1 = MAX((ZP_LEL3L+ZP_LES3L)/2.8440E06,0.)
             FOO2 = ABS(MIN((ZP_LEL3L+ZP_LES3L)/2.8440E06,0.))

             FSA = ZP_FSA_CROCUS(1)
             FSR = ZP_FSR_CROCUS(1)
             FIRA = ZP_FIRA_CROCUS(1)
             FSH = ZP_HSNOW(1)
             FGEV = ZP_LEL3L(1)+ZP_LES3L(1)
             SSOIL=ZP_GRNDFLUX(1)
             ESOIL = FOO1(1)-FOO2(1)

             TG=ZP_SNOWTEMP(1,1)
             STC   (      1:NSOIL)=273.16
             SAG = FSA

             ! Radiative temperature from the emitted longwave, as in Noah-MP
             IF (FIRA + EMISSI*LWDN > 0.0 .and. EMISSI > 0.0) THEN
                TRAD = ((FIRA + EMISSI*LWDN) / (EMISSI*SB_CROC))**0.25
             ELSE
                TRAD = TG
             ENDIF

             ! 2-m temperature and humidity: neutral log profile between the
             ! Crocus surface (TG, QSFC) and the forcing level
             IF (Z_ML > 2.0) THEN
                F2M = LOG((2.0 + XZ0HSN)/XZ0HSN) / LOG((Z_ML + XZ0HSN)/XZ0HSN)
             ELSE
                F2M = 1.0
             ENDIF
             T2MB = TG     + (T_ML - TG)     * F2M
             Q2MB = QSFC1D + (Q_ML - QSFC1D) * F2M

             ! If a crocus glacier cell has melted out, need to reset so NoahMP can take over.
             ! Also note that Crocus can generate VERY small negative ZP_SNOWDZ, so we use a <= test.
             ! The negative outputs should probably be caught and fixed in Crocus.
             if (ZP_SNOWDZ(1,1) .le. 0.0) then
               print *, "Crocus glacier cell has melted out. Switching to NoahMP.", i, j
               GLACR = 0
               ! Resetting soil moisture to max possible for a soil (smc=1 while glacier).
               ! This will not conserve mass, but avoids unphysical condition when we transition to NoahMP.
               ! Scaling liquid content based on original ratio (likely small since frozen).
               if (all(smc .gt. 0.)) then
                 liq_frac = smh2o/smc
                 smc = min(smc, SMCMAX_COL)
                 smh2o = smc*liq_frac
               endif
             end if

             !----------------
          ENDIF ! If not (ZP_SNOWDZ(1,1) .eq. 0.0 .and. ZP_SRSNOW(1) .eq. 0.0)
                ! If crocus is not running, use the original NOAH-MP glacier
       ELSE IF (crocus_opt /= 0 .and. &
            GLACINFOH .ne. 1 .and. &
            VEGTYP == NoahmpIO_sub%ISICE_TABLE) THEN ! all other glacier grid points
          ICE = -1
          GLACR= 1
          TBOT = MIN(TBOT,263.15) ! set deep temp to at most -10C
          GLACIER_V5 = .true.     ! Noah-MP v5 glacier (NoahmpMainGlacier) below
       ENDIF

       GLACIER_CELL = (crocus_opt == 0 .and. VEGTYP == NoahmpIO_sub%ISICE_TABLE) .or. GLACR == 1

       ! Land ice points run Noah-MP v5's NoahmpMainGlacier through the column
       ! call below, except Crocus glacier points with Crocus snow, whose
       ! outputs come from SNOWCRO above.
       IF (GLACIER_CELL .and. .not. GLACIER_V5) THEN
         CONTINUE
      ELSE
         if (.not. GLACIER_V5) ICE=0 ! Neither sea ice or land ice.

         if (crocus_opt /= 0 .and. GLACINFOH == 1 .and. .not. GLACIER_V5) then
            IF (PLAI .lt. -1000) THEN
               PLAI = 0.5            ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (TAH .lt. -1000) THEN
               TAH = 273.2           ! trude test. Glacier points does not have a TAH value (-1e+36). Give TAH a value after glaicer has melted.
            endif
            IF (EAH .lt. -1000) THEN
               EAH = 750             ! trude test. Glacier points does not have a EAH value (-1e+36). Give EAH a value  after glaicer has melted.
            endif
            IF (FWET .lt. -1000) THEN
               FWET = 0.05           ! trude test. Glacier points does not have a FWET value (-1e+36). Give FWET a value  after glaicer has melted.
            endif
            IF (CANLIQ .lt. -1000) THEN
               CANLIQ = 0.05         ! trude test. Glacier points does not have a CANLIQ value (-1e+36). Give CANLIQ a value  after glaicer has melted.
            endif
            IF (CANICE .lt. -1000) THEN
               CANICE = 0.00         ! trude test. Glacier points does not have a CANICE value (-1e+36). Give CANICE a value  after glaicer has melted.
            endif
            IF (TV .lt. -1000) THEN
               TV = T_ML +0.5        ! trude test. Glacier points does not have a TV value (-1e+36). Give TV a value  after glaicer has melted.
            endif
            IF (TG .le. -1000) THEN
               TG = T_ML +1.         ! trude test. Glacier points does not have a TG value (-1e+36). Give TG a value  after glaicer has melted.
            endif
            ! IF (ZSNSO(1) .le. -1000) THEN
            !    ZSNSO(:) = 0.       ! trude test. Glacier points does not have a ZSNSO(1) value (-1e+36). Give ZSNSO(1) a value  after glaicer has melted.
            ! endif
            ! next varables could probably be defined from input somewhere
            IF (ZWT .lt. -1000) THEN
               ZWT = 2.5             ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WA .lt. -1000) THEN
               WA = 4900.            ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WT .lt. -1000) THEN
               WT = 4900.            ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WSLAKE .lt. -1000) THEN
               WSLAKE = 0.           ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (LFMASS .lt. -1000) THEN
               LFMASS = 6.68219      ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (RTMASS .lt. -1000) THEN
               RTMASS = 500.         ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (STMASS .lt. -1000) THEN
               STMASS = 17.82        ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WOOD .lt. -1000) THEN
               WOOD = 500.           ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (STBLCP .lt. -1000) THEN
               STBLCP = 1000.        ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (FASTCP .lt. -1000) THEN
               FASTCP = 1000.        ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (PSAI .lt. -1000) THEN
               PSAI = 0.49           ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
         end if ! crocus_opt /= 0

         ! MODFLOW excess saturation (WRF_HYDRO_MODFLOW coupling) is not applied
         ! to the Noah-MP v5 soil water; the driver stops if modflow_opt is on,
         ! so moddrain is zero here. Kept for the MODDRAIN outputs.
         MODEXCSS = max(moddrain(i,j), 0.)

! ==================== Submodule NoahmpMain call ====================
! Populate 1x1 NoahmpIO bridge for this grid point
         NoahmpIO_sub%I = 1
         NoahmpIO_sub%J = 1
         NoahmpIO_sub%ICE = ICE
         NoahmpIO_sub%SLOPETYP = SLOPETYP

         ! Config 2D fields
         NoahmpIO_sub%IVGTYP(1,1) = VEGTYP
         NoahmpIO_sub%ISLTYP(1,1) = SOILTYP
         NoahmpIO_sub%CROPCAT(1,1) = CROPTYPE
         NoahmpIO_sub%XLAT(1,1) = LAT
         NoahmpIO_sub%COSZEN(1,1) = COSZ
         NoahmpIO_sub%XICE(1,1) = XICE(I,J)
         NoahmpIO_sub%DZ8W(1,1,1) = DZ8W(I,1,J)
         NoahmpIO_sub%VEGFRA(1,1) = FVEG * 100.0
         NoahmpIO_sub%GVFMAX(1,1) = FVGMAX * 100.0

         ! Forcing 2D/3D fields
         NoahmpIO_sub%T_PHY(1,1,1) = T_ML
         NoahmpIO_sub%U_PHY(1,1,1) = U_ML
         NoahmpIO_sub%V_PHY(1,1,1) = V_ML
         NoahmpIO_sub%QV_CURR(1,1,1) = Q_ML / (1.0 - Q_ML)
         NoahmpIO_sub%P8W(1,1,1) = P8W3D(I,KTS,J)
         NoahmpIO_sub%P8W(1,2,1) = P8W3D(I,KTS+1,J)
         NoahmpIO_sub%SWDOWN(1,1) = SWDN
         NoahmpIO_sub%GLW(1,1) = LWDN
         NoahmpIO_sub%TMN(1,1) = TBOT
         NoahmpIO_sub%RAINBL(1,1) = PRECIP_IN(I,J)
         NoahmpIO_sub%SR(1,1) = SR(I,J)

         ! Precipitation partitioning
         IF (PRESENT(MP_RAINC) .AND. PRESENT(MP_RAINNC) .AND.    &
             PRESENT(MP_SHCV) .AND. PRESENT(MP_SNOW) .AND.       &
             PRESENT(MP_GRAUP) .AND. PRESENT(MP_HAIL)) THEN
           NoahmpIO_sub%MP_RAINC(1,1)  = MP_RAINC(I,J)
           NoahmpIO_sub%MP_RAINNC(1,1) = MP_RAINNC(I,J)
           NoahmpIO_sub%MP_SHCV(1,1)   = MP_SHCV(I,J)
           NoahmpIO_sub%MP_SNOW(1,1)   = MP_SNOW(I,J)
           NoahmpIO_sub%MP_GRAUP(1,1)  = MP_GRAUP(I,J)
           NoahmpIO_sub%MP_HAIL(1,1)   = MP_HAIL(I,J)
         ELSE
           NoahmpIO_sub%MP_RAINC(1,1)  = 0.0
           NoahmpIO_sub%MP_RAINNC(1,1) = PRECIP_IN(I,J)
           NoahmpIO_sub%MP_SHCV(1,1)   = 0.0
           NoahmpIO_sub%MP_SNOW(1,1)   = SR(I,J) * PRECIP_IN(I,J)
           NoahmpIO_sub%MP_GRAUP(1,1)  = 0.0
           NoahmpIO_sub%MP_HAIL(1,1)   = 0.0
         ENDIF

         ! State variables (INOUT)
         NoahmpIO_sub%ISNOWXY(1,1)  = ISNOW
         NoahmpIO_sub%TVXY(1,1)     = TV
         NoahmpIO_sub%TGXY(1,1)     = TG
         NoahmpIO_sub%CANLIQXY(1,1) = CANLIQ
         NoahmpIO_sub%CANICEXY(1,1) = CANICE
         NoahmpIO_sub%EAHXY(1,1)    = EAH
         NoahmpIO_sub%TAHXY(1,1)    = TAH
         NoahmpIO_sub%CMXY(1,1)     = CM
         NoahmpIO_sub%CHXY(1,1)     = CH
         NoahmpIO_sub%FWETXY(1,1)   = FWET
         NoahmpIO_sub%SNEQVOXY(1,1) = SNEQVO
         NoahmpIO_sub%ALBOLDXY(1,1) = ALBOLD
         NoahmpIO_sub%QSNOWXY(1,1)  = QSNOW
         NoahmpIO_sub%QRAINXY(1,1)  = QRAIN
         NoahmpIO_sub%WSLAKEXY(1,1) = WSLAKE
         NoahmpIO_sub%ZWTXY(1,1)    = ZWT
         NoahmpIO_sub%WAXY(1,1)     = WA
         NoahmpIO_sub%WTXY(1,1)     = WT
         NoahmpIO_sub%SMCWTDXY(1,1) = SMCWTD
         NoahmpIO_sub%SNOW(1,1)     = SWE
         NoahmpIO_sub%SNOWH(1,1)    = SNDPTH
         NoahmpIO_sub%QSFC(1,1)     = QSFC1D
         NoahmpIO_sub%LAI(1,1)      = PLAI
         NoahmpIO_sub%XSAIXY(1,1)   = PSAI
         NoahmpIO_sub%TAUSSXY(1,1)  = TAUSS

         ! Snow/soil arrays
         NoahmpIO_sub%TSNOXY(1,-NSNOW+1:0,1)      = STC(-NSNOW+1:0)
         NoahmpIO_sub%TSLB(1,1:NSOIL,1)            = STC(1:NSOIL)
         NoahmpIO_sub%ZSNSOXY(1,-NSNOW+1:NSOIL,1)  = ZSNSO(-NSNOW+1:NSOIL)
         NoahmpIO_sub%SNICEXY(1,-NSNOW+1:0,1)      = SNICE(-NSNOW+1:0)
         NoahmpIO_sub%SNLIQXY(1,-NSNOW+1:0,1)      = SNLIQ(-NSNOW+1:0)
         NoahmpIO_sub%SH2O(1,1:NSOIL,1)            = SMH2O(1:NSOIL)
         NoahmpIO_sub%SMOIS(1,1:NSOIL,1)           = SMC(1:NSOIL)
         NoahmpIO_sub%SMOISEQ(1,1:NSOIL,1)         = SMCEQ(1:NSOIL)

         ! Biochem state
         NoahmpIO_sub%LFMASSXY(1,1) = LFMASS
         NoahmpIO_sub%RTMASSXY(1,1) = RTMASS
         NoahmpIO_sub%STMASSXY(1,1) = STMASS
         NoahmpIO_sub%WOODXY(1,1)   = WOOD
         NoahmpIO_sub%STBLCPXY(1,1) = STBLCP
         NoahmpIO_sub%FASTCPXY(1,1) = FASTCP
         NoahmpIO_sub%GRAINXY(1,1)  = GRAIN
         NoahmpIO_sub%GDDXY(1,1)    = GDD
         NoahmpIO_sub%PGSXY(1,1)    = PGS

         ! Accumulators (zero per call with soil_update_steps=1)
         NoahmpIO_sub%ACC_SSOILXY(1,1)        = 0.0
         NoahmpIO_sub%ACC_QSEVAXY(1,1)        = 0.0
         NoahmpIO_sub%ACC_QINSURXY(1,1)       = 0.0
         NoahmpIO_sub%ACC_DWATERXY(1,1)       = 0.0
         NoahmpIO_sub%ACC_PRCPXY(1,1)         = 0.0
         NoahmpIO_sub%ACC_ECANXY(1,1)         = 0.0
         NoahmpIO_sub%ACC_ETRANXY(1,1)        = 0.0
         NoahmpIO_sub%ACC_EDIRXY(1,1)         = 0.0
         NoahmpIO_sub%ACC_ETRANIXY(1,1:NSOIL,1) = 0.0
         NoahmpIO_sub%SFCRUNOFF(1,1)           = 0.0
         NoahmpIO_sub%UDRUNOFF(1,1)            = 0.0

#ifdef WRF_HYDRO
         NoahmpIO_sub%sfcheadrt(1,1)  = sfcheadrt(I,J)
         ! Tile drainage inputs (WaterVarInTransfer): drained fraction, and the
         ! routing water table depth used by Hooghoudt under WRF_HYDRO
         NoahmpIO_sub%TD_FRACTION(1,1) = TD_FRACTION(I,J)
         NoahmpIO_sub%ZWATBLE2D(1,1)   = ZWATBLE2D(I,J)
#endif

         ! SNICAR per-layer state (WaterVarInTransfer reads it when IOPT_ALB = 3)
         if (NoahmpIO_sub%IOPT_ALB == 3) then
            NoahmpIO_sub%SNRDSXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_SNRDS)
            NoahmpIO_sub%SNFRXY (1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_SNFR )
            NoahmpIO_sub%BCPHIXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_BCPHI)
            NoahmpIO_sub%BCPHOXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_BCPHO)
            NoahmpIO_sub%OCPHIXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_OCPHI)
            NoahmpIO_sub%OCPHOXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_OCPHO)
            NoahmpIO_sub%DUST1XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST1)
            NoahmpIO_sub%DUST2XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST2)
            NoahmpIO_sub%DUST3XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST3)
            NoahmpIO_sub%DUST4XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST4)
            NoahmpIO_sub%DUST5XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST5)
            NoahmpIO_sub%MassConcBCPHIXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCBCPHI)
            NoahmpIO_sub%MassConcBCPHOXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCBCPHO)
            NoahmpIO_sub%MassConcOCPHIXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCOCPHI)
            NoahmpIO_sub%MassConcOCPHOXY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCOCPHO)
            NoahmpIO_sub%MassConcDUST1XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST1)
            NoahmpIO_sub%MassConcDUST2XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST2)
            NoahmpIO_sub%MassConcDUST3XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST3)
            NoahmpIO_sub%MassConcDUST4XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST4)
            NoahmpIO_sub%MassConcDUST5XY(1,-NSNOW+1:0,1) = SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST5)
         endif

         ! Call submodule Init+Transfer chain and NoahmpMain
         call ConfigVarInitDefault(noahmp_col)
         call ConfigVarInTransfer(noahmp_col, NoahmpIO_sub)

         call ForcingVarInitDefault(noahmp_col)
         call ForcingVarInTransfer(noahmp_col, NoahmpIO_sub)

         call EnergyVarInitDefault(noahmp_col)
         call EnergyVarInTransfer(noahmp_col, NoahmpIO_sub)

         call WaterVarInitDefault(noahmp_col)
         call WaterVarInTransfer(noahmp_col, NoahmpIO_sub)

         call BiochemVarInitDefault(noahmp_col)
         call BiochemVarInTransfer(noahmp_col, NoahmpIO_sub)

         noahmp_col%config%domain%GridIndexI = I
         noahmp_col%config%domain%GridIndexJ = J

         ! Impervious surface option and per-cell fraction, set directly, not
         ! via NoahmpIO_sub (the fraction is only used by IMPERV_OPTION 1 and 2).
         ! With SPATIAL_SOIL it is IMPERV_2D (zero unless IMPERV_OPTION is 1-8);
         ! otherwise IMPERV_URBAN (NoahmpTable.TBL) on urban cells and 0 elsewhere.
         noahmp_col%config%nmlist%OptImpervious = IOPT_IMPERV
#ifdef SPATIAL_SOIL
         noahmp_col%water%param%ImpervFracSfc   = IMPERV_2D(I,J)
#else
         noahmp_col%water%param%ImpervFracSfc   = merge(NoahmpIO_sub%IMPERV_URBAN_TABLE, 0.0, URBAN_CELL)
#endif

#ifdef SPATIAL_SOIL
         ! Forward spatial DOMAIN/soilproperties values into submodule param fields.
         ! Without SPATIAL_SOIL, the table values set by the *VarInTransfer
         ! routines stay.
         ! The submodule's *VarInTransfer routines populate these from NoahmpTable.TBL
         ! table lookups by default; we override here with the per-cell spatial values
         ! the bridge already loads, matching the legacy SPATIAL_SOIL behavior.
         noahmp_col%water%param%SoilDrainSlope       = SLOPE_2D(I,J)
         noahmp_col%water%param%SoilConductivityRef  = REFDK_2D(I,J)
         noahmp_col%water%param%SoilInfilFacRef      = REFKDT_2D(I,J)
         noahmp_col%water%param%SnowLiqHoldCap       = SSI_2D(I,J)
         noahmp_col%water%param%SnowLiqReleaseFac    = SNOWRETFAC_2D(I,J)
         noahmp_col%water%param%SnowMeltFac          = MFSNO_2D(I,J)
         noahmp_col%water%param%TensionWatDistrInfl  = AXAJ_2D(I,J)
         noahmp_col%water%param%TensionWatDistrShp   = BXAJ_2D(I,J)
         noahmp_col%water%param%FreeWatDistrShp      = XXAJ_2D(I,J)
         ! Energy params
         noahmp_col%energy%param%SnowAgeFacBats      = TAU0_2D(I,J)
         noahmp_col%energy%param%ResistanceSoilExp   = RSURFEXP_2D(I,J)
         noahmp_col%energy%param%ResistanceSnowSfc   = RSURFSNOW_2D(I,J)
         noahmp_col%energy%param%HeightCanopyTop     = HVT_2D(I,J)
         noahmp_col%energy%param%CanopyWindExtFac    = CWPVT_2D(I,J)
         ! Biochem params
         noahmp_col%biochem%param%CarboxylRateMax25C    = VCMX25_2D(I,J)
         noahmp_col%biochem%param%SlopeConductToPhotosyn = MP_2D(I,J)
         ! Per-layer spatial soil hydraulic params (from soilproperties NetCDF, equivalent to SPATIAL_SOIL)
         noahmp_col%water%param%SoilExpCoeffB           = BEXP_3D  (I,1:NSOIL,J)
         noahmp_col%water%param%SoilMoistureDry         = SMCDRY_3D(I,1:NSOIL,J)
         noahmp_col%water%param%SoilMoistureWilt        = SMCWLT_3D(I,1:NSOIL,J)
         noahmp_col%water%param%SoilMoistureFieldCap    = SMCREF_3D(I,1:NSOIL,J)
         noahmp_col%water%param%SoilMoistureSat         = SMCMAX_3D(I,1:NSOIL,J)
         noahmp_col%water%param%SoilWatConductivitySat  = DKSAT_3D (I,1:NSOIL,J)
         noahmp_col%water%param%SoilWatDiffusivitySat   = DWSAT_3D (I,1:NSOIL,J)
         noahmp_col%water%param%SoilMatPotentialSat     = PSISAT_3D(I,1:NSOIL,J)
         noahmp_col%energy%param%SoilQuartzFrac         = QUARTZ_3D(I,1:NSOIL,J)

         ! Tile drainage parameters from the soil properties file (the seven
         ! HRLDAS reads with SOIL_DATA_OPTION = 4). Without SPATIAL_SOIL,
         ! WaterVarInTransfer's noahmp_tiledrain_parameters soil-type values stay.
         if (NoahmpIO_sub%IOPT_TDRN > 0) then
            noahmp_col%water%param%LateralWatCondFac = KLAT_FAC_2D (I,J)
            noahmp_col%water%param%DrainFacSoilWat   = TDSMC_FAC_2D(I,J)
            noahmp_col%water%param%TileDrainCoeffSp  = TD_DC_2D    (I,J)
            noahmp_col%water%param%TileDrainCoeff    = TD_DCOEF_2D (I,J)
            noahmp_col%water%param%TileDrainDepth    = TD_DDRAIN_2D(I,J)
            noahmp_col%water%param%DrainTubeRadius   = TD_RADI_2D  (I,J)
            noahmp_col%water%param%DrainTubeDist     = TD_SPAC_2D  (I,J)
         endif
#endif

         ! Recompute SoilInfilMaxCoeff (=KDT in legacy) using the spatial DKSAT(1),
         ! REFKDT, REFDK we just set. WaterVarInTransfer computes this at line
         ! ~203 from TABLE values BEFORE our spatial overrides above, so without this
         ! recomputation KDT is built from table DKSAT(soil_type) instead of the
         ! per-cell spatial DKSAT_3D. Mirrors legacy noahmpdrv line 1757:
         !   parameters%KDT = parameters%REFKDT * parameters%DKSAT(1) / parameters%REFDK
         noahmp_col%water%param%SoilInfilMaxCoeff = &
              noahmp_col%water%param%SoilInfilFacRef * &
              noahmp_col%water%param%SoilWatConductivitySat(1) / &
              noahmp_col%water%param%SoilConductivityRef

         ! Legacy urban-soil override (matches reference noahmpdrv lines 1759-1767):
         ! when IOPT_IMPERV=9 + urban cell, SMCMAX/SMCREF/SMCWLT/SMCDRY are set
         ! to fixed values. The refactor's WaterVarInTransfer applies these BEFORE
         ! the per-cell spatial overrides above, so without this re-application the
         ! urban cells re-read their spatial SMCMAX (e.g. 0.374 for clay) and the
         ! initial SH2O (~0.444) becomes supersaturated -> step-0 SatExc dump.
         !
         ! Urban predicate also needs to match legacy here: legacy treats VEGTYPE in
         ! {ISURBAN_TABLE, LOW_DENSITY_RES, HIGH_DENSITY_RES, HIGH_INTENSITY_IND} as
         ! urban (USGS values 1,31,32,33). The refactor's FlagUrban only covers
         ! ISURBAN_TABLE plus VEGTYPE > URBTYPE_beg (=40), so 31/32/33 cells are
         ! missed. Replicate the legacy set explicitly using VEGTYP from the driver.
         if ( IOPT_IMPERV == 9 ) then
            if ( noahmp_col%config%domain%FlagUrban .or. &
                 VEGTYP == 31 .or. VEGTYP == 32 .or. VEGTYP == 33 ) then
               noahmp_col%water%param%SoilMoistureSat      = 0.45
               noahmp_col%water%param%SoilMoistureFieldCap = 0.42
               noahmp_col%water%param%SoilMoistureWilt     = 0.40
               noahmp_col%water%param%SoilMoistureDry      = 0.40
               ! Also extend FlagUrban so SoilWaterMain's SoilImpervFrac(1)=0.95
               ! override (line 144) fires for these cells, matching legacy's
               ! FCR(1)=0.95 set in SOILWATER line 7002 (which scales WDFCND1's
               ! top-layer WDF/WCND by (1-0.95)=0.05, sharply reducing infiltration
               ! and bumping surface runoff at urban cells under IOPT_INF=1).
               noahmp_col%config%domain%FlagUrban = .true.
            endif
         endif

         ! Recompute SoilImpervFracCoeff (=FRZX in legacy) using spatial-/urban-
         ! updated SMCMAX(1) and SMCREF(1). WaterVarInTransfer computes this at
         ! line ~214 from TABLE SMCMAX/SMCREF BEFORE the bridge's spatial overrides
         ! and BEFORE our urban re-override, so without this recomputation FRZX is
         ! stale at all spatial-overridden cells (the legacy reference computes it
         ! AFTER both spatial and urban overrides at noahmpdrv line 1772). FRZX
         ! drives the frozen-soil FCR adjustment inside INFIL (active when
         ! SICEMAX > 0.01) and feeds the Richards solver via WDFCND1's (1-FCR)
         ! scaling, so this matters at any cold-season / high-elevation cell.
         if ( SOILTYP /= 14 ) then
            noahmp_col%water%param%SoilImpervFracCoeff = &
                 noahmp_col%water%param%GroundFrzCoeff * &
                 ((noahmp_col%water%param%SoilMoistureSat(1) / &
                   noahmp_col%water%param%SoilMoistureFieldCap(1)) * (0.412/0.468))
         endif

#ifdef NOAHMP_LEGACY_PHYSICS
         ! LEGACY-REPRODUCTION OVERRIDES -- artificial adjustments to bit-reproduce
         ! the legacy NWM NoahMP results under the bridge. Drop these when adopting
         ! the refactored physics.
         !
         ! (1) Snow cover fraction: refactored SnowCoverGroundNiu07Mod replaced the
         ! legacy hard-coded "2.5*Z0" denominator in the Niu-Yang FSNO formula with
         ! the single MPTABLE scalar SCFFAC, retuned per He et al. 2021 (JGR)
         ! against SNOTEL/MODIS. In legacy module_sf_noahmplsm.F the Z0 used here
         ! is a hardcoded PARAMETER = 0.002 m (bare-soil under canopy), NOT the
         ! vegtype-dependent Z0MVT. Force SnowCoverFac = 2.5*0.002 = 0.005.
         noahmp_col%water%param%SnowCoverFac = 0.005
         !
         ! (2) Snow viscosity coefficient: refactored MPTABLE sets
         ! ETA0_SNOWCOMPACT = 1.33e+6 (He et al. 2021 SNOTEL retune); legacy
         ! COMPACT hardcodes ETA0 = 0.8e+6. Restore the legacy value so overburden
         ! compaction rate matches. The companion clamp on snow density (50/500
         ! kg/m3) added in SnowpackCompactionMod is also disabled under this flag.
         noahmp_col%water%param%SnowViscosityCoeff = 0.8e+6
         !
         ! (3) Maximum snow cover fraction (legacy SCAMAX): refactored
         ! SnowCoverGroundNiu07 dropped the SCAMAX multiplier from the FSNO
         ! formula; restore it here from the per-cell SPATIAL_SOIL field
         ! SCAMAX_2D so that legacy FSNO = SCAMAX * tanh(...) is reproduced.
         ! Consumed by SnowCoverGroundNiu07Mod under the same flag.
#ifdef SPATIAL_SOIL
         noahmp_col%water%param%SnowCoverFracMax = SCAMAX_2D(I,J)
#else
         noahmp_col%water%param%SnowCoverFracMax = NoahmpIO_sub%SCAMAX_TABLE   ! SCAMAX (NoahmpTable.TBL)
#endif
         !
         ! (4) Snow emissivity: legacy NoahMP hard-coded snow emissivity to 1.0
         ! inline in the EMG = EG*(1-FSNO) + 1.0*FSNO blending; the He-et-al
         ! refactor exposed this as MPTABLE param SNOW_EMIS = 0.95. Restore 1.0
         ! for bit-reproduction. Consumed by SurfaceEmissivityMod under both
         ! soil and ice paths, so this also covers the glacier emissivity path.
         noahmp_col%energy%param%EmissivitySnow = 1.0
#endif

         if (GLACIER_V5) then
            call NoahmpMainGlacier(noahmp_col)
         else
            call NoahmpMain(noahmp_col)
         endif

         ! ---- Extract outputs from noahmp_col ----
         ! Energy fluxes
         FSA    = noahmp_col%energy%flux%RadSwAbsSfc
         FSR    = noahmp_col%energy%flux%RadSwReflSfc
         FIRA   = noahmp_col%energy%flux%RadLwNetSfc
         FSH    = noahmp_col%energy%flux%HeatSensibleSfc
         SSOIL  = noahmp_col%energy%flux%HeatGroundTot
         FCEV   = noahmp_col%energy%flux%HeatLatentCanopy
         FGEV   = noahmp_col%energy%flux%HeatLatentGrd
         FCTR   = noahmp_col%energy%flux%HeatLatentTransp
         SAV    = noahmp_col%energy%flux%RadSwAbsVeg
         SAG    = noahmp_col%energy%flux%RadSwAbsGrd
         IRC    = noahmp_col%energy%flux%RadLwNetCanopy
         IRG    = noahmp_col%energy%flux%RadLwNetVegGrd
         IRB    = noahmp_col%energy%flux%RadLwNetBareGrd
         SHC    = noahmp_col%energy%flux%HeatSensibleCanopy
         SHG    = noahmp_col%energy%flux%HeatSensibleVegGrd
         SHB    = noahmp_col%energy%flux%HeatSensibleBareGrd
         EVG    = noahmp_col%energy%flux%HeatLatentVegGrd
         EVB    = noahmp_col%energy%flux%HeatLatentBareGrd
         GHV    = noahmp_col%energy%flux%HeatGroundVegGrd
         GHB    = noahmp_col%energy%flux%HeatGroundBareGrd
         TR     = noahmp_col%energy%flux%HeatLatentCanTransp
         EVC    = noahmp_col%energy%flux%HeatLatentCanEvap
         APAR   = noahmp_col%energy%flux%RadPhotoActAbsCan
         PAHV   = noahmp_col%energy%flux%HeatPrecipAdvCanopy
         PAHG   = noahmp_col%energy%flux%HeatPrecipAdvVegGrd
         PAHB   = noahmp_col%energy%flux%HeatPrecipAdvBareGrd
         PAH    = noahmp_col%energy%flux%HeatPrecipAdvSfc

         ! Energy states
         TRAD   = noahmp_col%energy%state%TemperatureRadSfc
         EMISSI = noahmp_col%energy%state%EmissivitySfc
         QSFC1D = noahmp_col%energy%state%SpecHumiditySfcMean
         TV     = noahmp_col%energy%state%TemperatureCanopy
         TG     = noahmp_col%energy%state%TemperatureGrd

         EAH    = noahmp_col%energy%state%PressureVaporCanAir
         TAH    = noahmp_col%energy%state%TemperatureCanopyAir
         CM     = noahmp_col%energy%state%ExchCoeffMomSfc
         CH     = noahmp_col%energy%state%ExchCoeffShSfc
         ALBOLD = noahmp_col%energy%state%AlbedoSnowPrev
         PLAI   = noahmp_col%energy%state%LeafAreaIndex
         PSAI   = noahmp_col%energy%state%StemAreaIndex
         TAUSS  = noahmp_col%energy%state%SnowAgeNondim
         Z0WRF  = noahmp_col%energy%state%RoughLenMomSfcToAtm
         T2MV   = noahmp_col%energy%state%TemperatureAir2mVeg
         T2MB   = noahmp_col%energy%state%TemperatureAir2mBare
         Q2MV   = noahmp_col%energy%state%SpecHumidity2mVeg
         Q2MB   = noahmp_col%energy%state%SpecHumidity2mBare
         TGV    = noahmp_col%energy%state%TemperatureGrdVeg
         TGB    = noahmp_col%energy%state%TemperatureGrdBare
         CHV    = noahmp_col%energy%state%ExchCoeffShAbvCan
         CHB    = noahmp_col%energy%state%ExchCoeffShBare
         CHLEAF = noahmp_col%energy%state%ExchCoeffShLeaf
         CHUC   = noahmp_col%energy%state%ExchCoeffShUndCan
         CHV2   = noahmp_col%energy%state%ExchCoeffSh2mVeg
         CHB2   = noahmp_col%energy%state%ExchCoeffSh2mBare
         RSSUN  = noahmp_col%energy%state%ResistanceStomataSunlit
         RSSHA  = noahmp_col%energy%state%ResistanceStomataShade
         BGAP   = noahmp_col%energy%state%GapBtwCanopy
         WGAP   = noahmp_col%energy%state%GapInCanopy
         FVEGMP = noahmp_col%energy%state%VegFrac
         SALB   = noahmp_col%energy%state%AlbedoSfc
         ALBSND(1:2) = noahmp_col%energy%state%AlbedoSnowDir(1:2)
         ALBSNI(1:2) = noahmp_col%energy%state%AlbedoSnowDif(1:2)

         ! Snow/soil temperatures
         STC(-NSNOW+1:0)  = noahmp_col%energy%state%TemperatureSoilSnow(-NSNOW+1:0)
         STC(1:NSOIL)     = noahmp_col%energy%state%TemperatureSoilSnow(1:NSOIL)

         ! Water fluxes (RunoffSurface is mm/dt_soil, convert to mm/s)
         RUNSF  = noahmp_col%water%flux%RunoffSurface / DT
         RUNSB  = noahmp_col%water%flux%RunoffSubsurface / DT
         ! TileDrain is mm per soil timestep, and the soil timestep is DT here
         QTLDRN = noahmp_col%water%flux%TileDrain
         ECAN   = noahmp_col%water%flux%EvapCanopyNet
         ETRAN  = noahmp_col%water%flux%Transpiration
         ESOIL  = noahmp_col%water%flux%EvapGroundNet
         QSNOW  = noahmp_col%water%flux%SnowfallGround
         QRAIN  = noahmp_col%water%flux%RainfallGround
         QSNBOT = noahmp_col%water%flux%SnowBotOutflow
         FPICE  = noahmp_col%water%state%FrozenPrecipFrac
         PONDING  = noahmp_col%water%state%PondSfcThinSnwTrans + &
                    noahmp_col%water%state%PondSfcThinSnwComb  + &
                    noahmp_col%water%state%PondSfcThinSnwMelt
         PONDING1 = 0.0
         PONDING2 = 0.0
         FSNO   = noahmp_col%water%state%SnowCoverFrac

         ! Water states
         SWE    = noahmp_col%water%state%SnowWaterEquiv
         SNDPTH = noahmp_col%water%state%SnowDepth
         CANLIQ = noahmp_col%water%state%CanopyLiqWater
         CANICE = noahmp_col%water%state%CanopyIce
         FWET   = noahmp_col%water%state%CanopyWetFrac
         SNEQVO = noahmp_col%water%state%SnowWaterEquivPrev
         WSLAKE = noahmp_col%water%state%WaterStorageLake
         ZWT    = noahmp_col%water%state%WaterTableDepth
         WA     = noahmp_col%water%state%WaterStorageAquifer
         WT     = noahmp_col%water%state%WaterStorageSoilAqf
         SMCWTD = noahmp_col%water%state%SoilMoistureToWT
         DEEPRECH = noahmp_col%water%state%RechargeGwDeepWT
         RECH   = noahmp_col%water%state%RechargeGwShallowWT
         ISNOW  = noahmp_col%config%domain%NumSnowLayerNeg
         SMC(1:NSOIL)       = noahmp_col%water%state%SoilMoisture(1:NSOIL)
         SMH2O(1:NSOIL)     = noahmp_col%water%state%SoilLiqWater(1:NSOIL)
         SNICE(-NSNOW+1:0)  = noahmp_col%water%state%SnowIce(-NSNOW+1:0)
         SNLIQ(-NSNOW+1:0)  = noahmp_col%water%state%SnowLiqWater(-NSNOW+1:0)
         ZSNSO(-NSNOW+1:NSOIL) = noahmp_col%config%domain%DepthSnowSoilLayer(-NSNOW+1:NSOIL)

         ! SNICAR per-layer state (as in WaterVarOutTransfer)
         if (NoahmpIO_sub%IOPT_ALB == 3) then
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_SNRDS) = noahmp_col%water%state%SnowRadius    (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_SNFR ) = noahmp_col%water%flux%SnowFreezeRate (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_BCPHI) = noahmp_col%water%state%MassBChydrophi(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_BCPHO) = noahmp_col%water%state%MassBChydropho(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_OCPHI) = noahmp_col%water%state%MassOChydrophi(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_OCPHO) = noahmp_col%water%state%MassOChydropho(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST1) = noahmp_col%water%state%MassDust1     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST2) = noahmp_col%water%state%MassDust2     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST3) = noahmp_col%water%state%MassDust3     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST4) = noahmp_col%water%state%MassDust4     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_DUST5) = noahmp_col%water%state%MassDust5     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCBCPHI) = noahmp_col%water%state%MassConcBChydrophi(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCBCPHO) = noahmp_col%water%state%MassConcBChydropho(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCOCPHI) = noahmp_col%water%state%MassConcOChydrophi(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCOCPHO) = noahmp_col%water%state%MassConcOChydropho(-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST1) = noahmp_col%water%state%MassConcDust1     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST2) = noahmp_col%water%state%MassConcDust2     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST3) = noahmp_col%water%state%MassConcDust3     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST4) = noahmp_col%water%state%MassConcDust4     (-NSNOW+1:0)
            SNICAR_STATE(I,-NSNOW+1:0,J,SNICAR_MCDUST5) = noahmp_col%water%state%MassConcDust5     (-NSNOW+1:0)
         endif

         ! Biochem states
         LFMASS = noahmp_col%biochem%state%LeafMass
         RTMASS = noahmp_col%biochem%state%RootMass
         STMASS = noahmp_col%biochem%state%StemMass
         WOOD   = noahmp_col%biochem%state%WoodMass
         STBLCP = noahmp_col%biochem%state%CarbonMassDeepSoil
         FASTCP = noahmp_col%biochem%state%CarbonMassShallowSoil
         GRAIN  = noahmp_col%biochem%state%GrainMass
         GDD    = noahmp_col%biochem%state%GrowDegreeDay
         PGS    = noahmp_col%biochem%state%PlantGrowStage
         NEE    = noahmp_col%biochem%flux%NetEcoExchange
         GPP    = noahmp_col%biochem%flux%GrossPriProduction
         NPP    = noahmp_col%biochem%flux%NetPriProductionTot
         PSN    = noahmp_col%biochem%flux%PhotosynTotal

         ! NoahmpMainGlacier leaves the runoff in mm/s (NoahmpMain converts it to
         ! mm per soil timestep), and there is no tile drainage on glaciers
         if (GLACIER_V5) then
            RUNSF  = noahmp_col%water%flux%RunoffSurface
            RUNSB  = noahmp_col%water%flux%RunoffSubsurface
            QTLDRN = 0.0
         endif
! ==================== End submodule call ====================

         if (.not. GLACIER_V5) then
            QFX(I,J) = ECAN + ESOIL + ETRAN
            LH       (I,J)                = FCEV + FGEV + FCTR
         endif

   ENDIF ! glacial split ends

       ! Glacier point outputs: no vegetation or groundwater, bare-ground
       ! fluxes are the surface fluxes
       IF (GLACIER_CELL) THEN
         FSNO   = 1.0
         TV     = undefined_value     ! Output from standard Noah-MP undefined for glacier points
         TGB    = TG
         CANICE = undefined_value
         CANLIQ = undefined_value
         EAH    = undefined_value
         TAH    = undefined_value
         FWET   = undefined_value
         WSLAKE = undefined_value
         ZWT    = undefined_value
         WA     = undefined_value
         WT     = undefined_value
         LFMASS = undefined_value
         RTMASS = undefined_value
         STMASS = undefined_value
         WOOD   = undefined_value
         STBLCP = undefined_value
         FASTCP = undefined_value
         PLAI   = undefined_value
         PSAI   = undefined_value
         T2MV   = undefined_value
         Q2MV   = undefined_value
         NEE    = undefined_value
         GPP    = undefined_value
         NPP    = undefined_value
         FVEGMP = 0.0
         ECAN   = undefined_value
         ETRAN  = undefined_value
         APAR   = undefined_value
         PSN    = undefined_value
         SAV    = undefined_value
         RSSUN  = undefined_value
         RSSHA  = undefined_value
         BGAP   = undefined_value
         WGAP   = undefined_value
         TGV    = undefined_value
         CHV    = undefined_value
         CHB    = CH
         IRC    = undefined_value
         IRG    = undefined_value
         SHC    = undefined_value
         SHG    = undefined_value
         EVG    = undefined_value
         GHV    = undefined_value
         IRB    = FIRA
         SHB    = FSH
         EVB    = FGEV
         GHB    = SSOIL
         TR     = undefined_value
         EVC    = undefined_value
         CHLEAF = undefined_value
         CHUC   = undefined_value
         CHV2   = undefined_value
         FCEV   = undefined_value
         FCTR   = undefined_value
         Z0WRF  = 0.002
         QFX(I,J) = ESOIL
         LH (I,J) = FGEV
         ALBSND = undefined_value
         ALBSNI = undefined_value

       ENDIF

#ifdef WRF_HYDRO

!---LPR Attention: lpr added this part 2013-09-04 below to avoid restart NaN values----
!----------------- which may cause the RAPID crash--------------------------
!yw    if(isnan(RUNSF)) then
     if((RUNSF+1.0) .eq. RUNSF) then
         RUNSF   = 0
         RUNSB   = 0
     endif

!----lpr add end------------------------------------------------------------------------

!AD_CHANGE: Glacier cells can produce small negative subsurface runoff for mass balance.
!           This will crash channel routing, so only pass along positive runoff.

     if((RUNSF+1.0) .eq. RUNSF) then
         RUNSF   = 0
         RUNSB   = 0
#ifdef HYDRO_D
        print*, "Warning: NAN found from RUNSF and set to 0."
#endif
     endif

            soldrain(i,j) = max(RUNSB*dt, 0.)        !mm , underground runoff
            INFXSRT(i,j) = RUNSF*dt        !mm , surface runoff
            qtiledrain(i,j) = max(QTLDRN, 0.)        !mm , tile drainage, to the channels
            QTDRAIN(i,j)    = QTDRAIN(i,j) + QTLDRN  !mm , accumulated tile drainage

#endif


! INPUT/OUTPUT

             TSK      (I,J)                = TRAD
             HFX      (I,J)                = FSH
             GRDFLX   (I,J)                = SSOIL
	     SMSTAV   (I,J)                = 0.0  ! [maintained as Noah consistency]
             SMSTOT   (I,J)                = 0.0  ! [maintained as Noah consistency]
             SFCRUNOFF(I,J)                = SFCRUNOFF(I,J) + RUNSF * DT
             UDRUNOFF (I,J)                = UDRUNOFF(I,J)  + RUNSB * DT
             ACMODDRAIN(I,J)               = ACMODDRAIN(I,J) + MODEXCSS
             MODDRAINout(I,J)              = MODEXCSS
#ifdef WRF_HYDRO
             if(present(ACCPRCP)) ACCPRCP  (I,J)                = ACCPRCP(I,J) + PRCP * DT
             if(present(ACCECAN)) ACCECAN  (I,J)                = ACCECAN(I,J) + ECAN * DT
             if(present(ACCETRAN)) ACCETRAN (I,J)                = ACCETRAN(I,J) + ETRAN * DT
             if(present(ACCEDIR)) ACCEDIR  (I,J)                = ACCEDIR(I,J) + ESOIL * DT

	     ! Top 2 layer soil saturation
             if(present(SOILSAT_TOP)) SOILSAT_TOP (I,J)           = SUM(SMC(1:2) * DZS(1:2)) / SUM(SMCMAX_COL(1:2) * DZS(1:2))
	     ! Soil column integrated soil saturation
             if(present(SOILSAT)) SOILSAT (I,J)  = SUM(SMC(1:NSOIL) * DZS(1:NSOIL)) / SUM(SMCMAX_COL(1:NSOIL) * DZS(1:NSOIL))
	     ! Soil column integrated soil ice fraction
	     if(present(SOILICE)) SOILICE (I,J)  = 1. - ( SUM(SMH2O(1:NSOIL) * DZS(1:NSOIL)) / SUM(SMC(1:NSOIL) * DZS(1:NSOIL)) )
             ! Snowpack average temperature (weighted by layer mass)
             if (present(SNOWT_AVG)) then
		if ( SUM(SNICE(-NSNOW+1:0) + SNLIQ(-NSNOW+1:0)) .gt. 0 ) then
		  SNOWT_AVG (I,J)  = SUM(STC(-NSNOW+1:0) * (SNICE(-NSNOW+1:0) + SNLIQ(-NSNOW+1:0))) / SUM(SNICE(-NSNOW+1:0) + SNLIQ(-NSNOW+1:0))
		else
		  SNOWT_AVG (I,J) = undefined_value
		endif
	     endif
#endif
             IF ( SALB > -999 ) THEN
                ALBEDO(I,J)                = SALB
             ENDIF
             SNOWC    (I,J)                = FSNO
             SMOIS    (I,      1:NSOIL,J)  = SMC   (      1:NSOIL)
             SH2O     (I,      1:NSOIL,J)  = SMH2O (      1:NSOIL)
             TSLB     (I,      1:NSOIL,J)  = STC   (      1:NSOIL)
             SNOW     (I,J)                = SWE
             SNOWH    (I,J)                = SNDPTH
             CANWAT   (I,J)                = CANLIQ + CANICE
             ACSNOW   (I,J)                = ACSNOW(I,J) + PRCP*DT * FPICE ! mm
             ACSNOM   (I,J)                = ACSNOM(I,J) + QSNBOT*DT + PONDING + PONDING1 + PONDING2
             EMISS    (I,J)                = EMISSI
             QSFC     (I,J)                = QSFC1D

             ISNOWXY  (I,J)                = ISNOW
             TVXY     (I,J)                = TV
             TGXY     (I,J)                = TG
             CANLIQXY (I,J)                = CANLIQ
             CANICEXY (I,J)                = CANICE
             EAHXY    (I,J)                = EAH
             TAHXY    (I,J)                = TAH
             CMXY     (I,J)                = CM
             CHXY     (I,J)                = CH
             FWETXY   (I,J)                = FWET
             SNEQVOXY (I,J)                = SNEQVO
             ALBOLDXY (I,J)                = ALBOLD
             QSNOWXY  (I,J)                = QSNOW
             QRAINXY  (I,J)                = QRAIN
             WSLAKEXY (I,J)                = WSLAKE
             ZWTXY    (I,J)                = ZWT
             WAXY     (I,J)                = WA
             WTXY     (I,J)                = WT
             TSNOXY   (I,-NSNOW+1:    0,J) = STC   (-NSNOW+1:    0)
             ZSNSOXY  (I,-NSNOW+1:NSOIL,J) = ZSNSO (-NSNOW+1:NSOIL)
             SNICEXY  (I,-NSNOW+1:    0,J) = SNICE (-NSNOW+1:    0)
             SNLIQXY  (I,-NSNOW+1:    0,J) = SNLIQ (-NSNOW+1:    0)
             LFMASSXY (I,J)                = LFMASS
             RTMASSXY (I,J)                = RTMASS
             STMASSXY (I,J)                = STMASS
             WOODXY   (I,J)                = WOOD
             STBLCPXY (I,J)                = STBLCP
             FASTCPXY (I,J)                = FASTCP
             XLAIXY   (I,J)                = PLAI
             XSAIXY   (I,J)                = PSAI
             TAUSSXY  (I,J)                = TAUSS

! OUTPUT

             Z0       (I,J)                = Z0WRF
             ZNT      (I,J)                = Z0WRF
             T2MVXY   (I,J)                = T2MV
             T2MBXY   (I,J)                = T2MB
             Q2MVXY   (I,J)                = Q2MV/(1.0 - Q2MV)  ! specific humidity to mixing ratio
             Q2MBXY   (I,J)                = Q2MB/(1.0 - Q2MB)  ! consistent with registry def of Q2
             TRADXY   (I,J)                = TRAD
             NEEXY    (I,J)                = NEE
             GPPXY    (I,J)                = GPP
             NPPXY    (I,J)                = NPP
             FVEGXY   (I,J)                = FVEGMP
             RUNSFXY  (I,J)                = RUNSF
             RUNSBXY  (I,J)                = RUNSB
             ECANXY   (I,J)                = ECAN
             EDIRXY   (I,J)                = ESOIL
             ETRANXY  (I,J)                = ETRAN
             FSAXY    (I,J)                = FSA
             FIRAXY   (I,J)                = FIRA
             APARXY   (I,J)                = APAR
             PSNXY    (I,J)                = PSN
             SAVXY    (I,J)                = SAV
             SAGXY    (I,J)                = SAG
             RSSUNXY  (I,J)                = RSSUN
             RSSHAXY  (I,J)                = RSSHA
             IF(SWE > 0.0) THEN
               ALBSNDXY (I,:,J)            = ALBSND   !snow albedo (direct)
               ALBSNIXY (I,:,J)            = ALBSNI   !snow albedo (diffuse)
             ELSE
               ALBSNDXY (I,:,J)            = 0.0   !snow albedo (direct)
               ALBSNIXY (I,:,J)            = 0.0   !snow albedo (diffuse)
             ENDIF
             BGAPXY   (I,J)                = BGAP
             WGAPXY   (I,J)                = WGAP
             TGVXY    (I,J)                = TGV
             TGBXY    (I,J)                = TGB
             CHVXY    (I,J)                = CHV
             CHBXY    (I,J)                = CHB
             IRCXY    (I,J)                = IRC
             IRGXY    (I,J)                = IRG
             SHCXY    (I,J)                = SHC
             SHGXY    (I,J)                = SHG
             EVGXY    (I,J)                = EVG
             GHVXY    (I,J)                = GHV
             IRBXY    (I,J)                = IRB
             SHBXY    (I,J)                = SHB
             EVBXY    (I,J)                = EVB
             GHBXY    (I,J)                = GHB
             TRXY     (I,J)                = TR
             EVCXY    (I,J)                = EVC
             CHLEAFXY (I,J)                = CHLEAF
             CHUCXY   (I,J)                = CHUC
             CHV2XY   (I,J)                = CHV2
             CHB2XY   (I,J)                = CHB2
             RECHXY   (I,J)                = RECHXY(I,J) + RECH*1.E3 !RECHARGE TO THE WATER TABLE
             DEEPRECHXY(I,J)               = DEEPRECHXY(I,J) + DEEPRECH
             SMCWTDXY(I,J)                 = SMCWTD

             if (crocus_opt /= 0) then
                PSNOWSWEXY(I,1:act_level,J)   = ZP_SNOWSWE(1,1:act_level)
                PSNOWRHOXY(I,1:act_level,J)   = ZP_SNOWRHO(1,1:act_level)
                PSNOWHEATXY(I,1:act_level,J)  = ZP_SNOWHEAT(1,1:act_level)
                PSNOWGRAN1XY(I,1:act_level,J) = ZP_SNOWGRAN1(1,1:act_level)
                PSNOWGRAN2XY(I,1:act_level,J) = ZP_SNOWGRAN2(1,1:act_level)
                PSNOWHISTXY(I,1:act_level,J)  = ZP_SNOWHIST(1,1:act_level)
                PSNOWAGEXY(I,1:act_level,J)   = ZP_SNOWAGE(1,1:act_level)
                PSNOWLIQXY(I,1:act_level,J)   = ZP_SNOWLIQ(1,1:act_level)
                PSNOWTEMPXY(I,1:act_level,J)  = ZP_SNOWTEMP(1,1:act_level)
                PSNOWDZXY(I,1:act_level,J)    = ZP_SNOWDZ(1,1:act_level)

                PSNOWALBXY(I,J)     = ZP_SNOWALB(1)
                PSNOWTHRUFALXY(I,J) = ZP_THRUFAL(1)*DT
                FLOW_ICE(I,J)       = FLOW_ICE(I,J)+ZFLOW_ICE(1)*DT
                FLOW_SNOW(I,J)      = FLOW_SNOW(I,J)+ZFLOW_SNOW(1)*DT
                PSNOWHEIGHTXY(I,J)  = sum(PSNOWDZXY(I,:,J))
                PSNOWTOTSWEXY(I,J)  = sum(PSNOWSWEXY(I,:,J))

                if (GLACINFO(I,J).eq.1 .and. PSNOWHEIGHTXY(I,J).gt.0) then
                   ALBEDO   (I,J) = ZP_SNOWALB(1)
                   SNOW     (I,J) = PSNOWTOTSWEXY(I,J)
                   SNOWH    (I,J) = PSNOWHEIGHTXY(I,J)
                   ACSNOM   (I,J) = FLOW_ICE(I,J)+FLOW_SNOW(I,J)
                   CANWAT   (I,J) = 0.
#ifdef WRF_HYDRO
                   if(present(ACCETRAN)) ACCETRAN(I,J) = 0.
                   if(present(ACCECAN))  ACCECAN(I,J)  = 0.
                   if(present(ACCEDIR))  ACCEDIR(I,J)  = ACCEDIR(I,J) + (zp_evap(1)*DT) - (ESOIL*DT)
                   if(present(SOILSAT_TOP)) SOILSAT_TOP (I,J) = undefined_value
                   if(present(SOILSAT))   SOILSAT(I,J) = undefined_value
#endif
                endif
             end if ! crocus_opt /= 0
          ENDIF                                                         ! endif of land-sea test
      ENDDO ILOOP                                                       ! of I loop
   ENDDO JLOOP                                                          ! of J loop

!------------------------------------------------------
  END SUBROUTINE noahmplsm
!------------------------------------------------------

  SUBROUTINE NOAHMP_INIT ( MMINLU, SNOW , SNOWH , CANWAT , ISLTYP ,   IVGTYP, &
       TSLB , SMOIS , SH2O , DZS , FNDSOILW , FNDSNOWH ,             &
       TSK, isnowxy , tvxy     ,tgxy     ,canicexy ,         TMN,     XICE,   &
       canliqxy ,eahxy    ,tahxy    ,cmxy     ,chxy     ,                     &
       fwetxy   ,sneqvoxy ,alboldxy ,qsnowxy  ,wslakexy ,zwtxy    ,waxy     , &
       wtxy     ,tsnoxy   ,zsnsoxy  ,snicexy  ,snliqxy  ,lfmassxy ,rtmassxy , &
       stmassxy ,woodxy   ,stblcpxy ,fastcpxy ,xsaixy   ,lai      ,           &
!jref:start
       t2mvxy   ,t2mbxy   ,chstarxy,            &
!jref:end
       NSOIL, restart,                 &
       allowed_to_read , iopt_run, iopt_crop, iopt_pedo,   &
       ids,ide, jds,jde, kds,kde,                &
       ims,ime, jms,jme, kms,kme,                &
       its,ite, jts,jte, kts,kte,                &
       smoiseq  ,smcwtdxy ,rechxy   ,deeprechxy, areaxy, dx, dy, msftx, msfty,&     ! Optional groundwater
       wtddt    ,stepwtd  ,dt       ,qrfsxy     ,qspringsxy  , qslatxy    ,  &      ! Optional groundwater
       fdepthxy ,ht     ,riverbedxy ,eqzwt     ,rivercondxy ,pexpxy  ,rechclim ,  &  ! Optional groundwater
       smcmax_3d, bexp_3d, psisat_3d, dksat_3d, dwsat_3d, iopt_imperv,                &  ! Optional per-layer soil
       mmf_klat )                                                                         ! Optional MMF calibration

  IMPLICIT NONE

! Initializing Canopy air temperature to 287 K seems dangerous to me [KWM].

    INTEGER, INTENT(IN   )    ::     ids,ide, jds,jde, kds,kde,  &
         &                           ims,ime, jms,jme, kms,kme,  &
         &                           its,ite, jts,jte, kts,kte

    INTEGER, INTENT(IN)       ::     NSOIL, iopt_run, iopt_crop, iopt_pedo

    LOGICAL, INTENT(IN)       ::     restart,                    &
         &                           allowed_to_read

    REAL,    DIMENSION( NSOIL), INTENT(IN)    ::     DZS  ! Thickness of the soil layers [m]
    REAL,    INTENT(IN) , OPTIONAL ::     DX, DY
    REAL,    DIMENSION( ims:ime, jms:jme ) ,  INTENT(IN) , OPTIONAL :: MSFTX,MSFTY

    REAL,    DIMENSION( ims:ime, NSOIL, jms:jme ) ,    &
         &   INTENT(INOUT)    ::     SMOIS,                      &
         &                           SH2O,                       &
         &                           TSLB

    REAL,    DIMENSION( ims:ime, jms:jme ) ,                     &
         &   INTENT(INOUT)    ::     SNOW,                       &
         &                           SNOWH,                      &
         &                           CANWAT

    INTEGER, DIMENSION( ims:ime, jms:jme ),                      &
         &   INTENT(IN)       ::     ISLTYP,  &
                                     IVGTYP

    LOGICAL, INTENT(IN)       ::     FNDSOILW,                   &
         &                           FNDSNOWH

    REAL, DIMENSION(ims:ime,jms:jme), INTENT(IN) :: TSK         !skin temperature (k)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: TMN         !deep soil temperature (k)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(IN) :: XICE         !sea ice fraction
    INTEGER, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: isnowxy     !actual no. of snow layers
    REAL, DIMENSION(ims:ime,-2:NSOIL,jms:jme), INTENT(INOUT) :: zsnsoxy  !snow layer depth [m]
    REAL, DIMENSION(ims:ime,-2:              0,jms:jme), INTENT(INOUT) :: tsnoxy   !snow temperature [K]
    REAL, DIMENSION(ims:ime,-2:              0,jms:jme), INTENT(INOUT) :: snicexy  !snow layer ice [mm]
    REAL, DIMENSION(ims:ime,-2:              0,jms:jme), INTENT(INOUT) :: snliqxy  !snow layer liquid water [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: tvxy        !vegetation canopy temperature
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: tgxy        !ground surface temperature
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: canicexy    !canopy-intercepted ice (mm)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: canliqxy    !canopy-intercepted liquid water (mm)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: eahxy       !canopy air vapor pressure (pa)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: tahxy       !canopy air temperature (k)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: cmxy        !momentum drag coefficient
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: chxy        !sensible heat exchange coefficient
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: fwetxy      !wetted or snowed fraction of the canopy (-)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: sneqvoxy    !snow mass at last time step(mm h2o)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: alboldxy    !snow albedo at last time step (-)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: qsnowxy     !snowfall on the ground [mm/s]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: wslakexy    !lake water storage [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: zwtxy       !water table depth [m]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: waxy        !water in the "aquifer" [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: wtxy        !groundwater storage [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: lfmassxy    !leaf mass [g/m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: rtmassxy    !mass of fine roots [g/m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: stmassxy    !stem mass [g/m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: woodxy      !mass of wood (incl. woody roots) [g/m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: stblcpxy    !stable carbon in deep soil [g/m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: fastcpxy    !short-lived carbon, shallow soil [g/m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: xsaixy      !stem area index
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: lai         !leaf area index

! IOPT_RUN = 5 option

    REAL, DIMENSION(ims:ime,1:nsoil,jms:jme), INTENT(INOUT) , OPTIONAL :: smoiseq !equilibrium soil moisture content [m3m-3]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: smcwtdxy    !deep soil moisture content [m3m-3]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: deeprechxy  !deep recharge [m]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: rechxy      !accumulated recharge [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: qrfsxy      !accumulated flux from groundwater to rivers [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: qspringsxy  !accumulated seeping water [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: qslatxy     !accumulated lateral flow [mm]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: areaxy      !grid cell area [m2]
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(IN) , OPTIONAL :: FDEPTHXY    !efolding depth for transmissivity (m)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(IN) , OPTIONAL :: HT          !terrain height (m)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: RIVERBEDXY  !riverbed elevation (m, in) / depth below surface (m, out)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: EQZWT       !equilibrium water table depth (m)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: RIVERCONDXY !river conductance (computed)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) , OPTIONAL :: PEXPXY      !factor for river conductance (computed)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(IN) , OPTIONAL :: RECHCLIM    !climatological recharge (mm/yr)

    INTEGER,  INTENT(INOUT) , OPTIONAL :: STEPWTD
    REAL, INTENT(IN) , OPTIONAL :: DT, WTDDT

    ! Per-layer soil parameters (SPATIAL_SOIL) and IMPERV_OPTION. When the
    ! first three are present they replace the soil-type table values in the
    ! cold-start SMOIS cap and SH2O split, with the column's porosity (see
    ! COLUMN_SMCMAX_3D); all five are passed on to the MMF initialization.
    REAL, DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(IN), OPTIONAL :: SMCMAX_3D, BEXP_3D, PSISAT_3D, &
                                                                          DKSAT_3D, DWSAT_3D
    INTEGER, INTENT(IN), OPTIONAL :: IOPT_IMPERV
    ! MMF lateral conductivity [m/s] (calibration; used where > 0), passed to GROUNDWATER_INIT
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(IN), OPTIONAL :: MMF_KLAT

!jref:start
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: t2mvxy        !2m temperature vegetation part (k)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: t2mbxy        !2m temperature bare ground part (k)
    REAL, DIMENSION(ims:ime,jms:jme), INTENT(INOUT) :: chstarxy        !dummy
!jref:end


    REAL, DIMENSION(1:NSOIL)  :: ZSOIL      ! Depth of the soil layer bottom (m) from
    !                                                   the surface (negative)

    REAL, DIMENSION(1:NSOIL)  :: BEXP, SMCMAX, PSISAT
    REAL                      :: FK, masslai,masssai
    LOGICAL                   :: SPATIAL
    REAL, DIMENSION( ims:ime, 1:NSOIL, jms:jme ) :: SMCMAX_COL3D   ! column porosity

    REAL, PARAMETER           :: BLIM  = 5.5
    REAL, PARAMETER           :: HLICE = 3.335E5
    REAL, PARAMETER           :: GRAV = 9.81
    REAL, PARAMETER           :: T0 = 273.15

    INTEGER                   :: errflag, i,j,itf,jtf,ns

    character(len=80) :: err_message
    character(len=4)  :: MMINSL
    character(len=*), intent(in) :: MMINLU
    MMINSL='STAS'

    saved_landuse = MMINLU

    ! Parameters come from NoahmpTable.TBL, read into the bridge's NoahmpIO
    CALL INIT_NOAHMPIO_BRIDGE(NSOIL)

    IF( .NOT. restart ) THEN

       itf=min0(ite,ide-1)
       jtf=min0(jte,jde-1)

       !
       ! initialize physical snow height SNOWH
       !
       IF(.NOT.FNDSNOWH)THEN
          ! If no SNOWH do the following
          CALL wrf_message( 'SNOW HEIGHT NOT FOUND - VALUE DEFINED IN LSMINIT' )
          DO J = jts,jtf
             DO I = its,itf
                SNOWH(I,J)=SNOW(I,J)*0.005               ! SNOW in mm and SNOWH in m
             ENDDO
          ENDDO
       ENDIF

       errflag = 0
       DO j = jts,jtf
          DO i = its,itf
             IF ( ISLTYP( i,j ) .LT. 1 ) THEN
                errflag = 1
                WRITE(err_message,*)"module_sf_noahlsm.F: lsminit: out of range ISLTYP ",i,j,ISLTYP( i,j )
                CALL wrf_message(err_message)
             ENDIF
          ENDDO
       ENDDO
       IF ( errflag .EQ. 1 ) THEN
          CALL wrf_error_fatal( "module_sf_noahlsm.F: lsminit: out of range value "// &
               "of ISLTYP. Is this field in the input?" )
       ENDIF
! GAC-->LATERALFLOW
! 20130219 - No longer need this - see module_data_gocart_dust
!#if ( WRF_CHEM == 1 )
!       !
!       ! need this parameter for dust parameterization in wrf/chem
!       !
!       do I=1,NSLTYPE
!          porosity(i)=maxsmc(i)
!       enddo
!#endif
! <--GAC

! initialize soil liquid water content SH2O

       SPATIAL = PRESENT(SMCMAX_3D) .AND. PRESENT(BEXP_3D) .AND. PRESENT(PSISAT_3D)
       IF (SPATIAL) CALL COLUMN_SMCMAX_3D(NSOIL, IVGTYP, IOPT_IMPERV, SMCMAX_3D, SMCMAX_COL3D, &
                                          ims, ime, jms, jme)

       DO J = jts , jtf
          DO I = its , itf
	    IF(IVGTYP(I,J)==NoahmpIO_sub%ISICE_TABLE .AND. XICE(I,J) <= 0.0) THEN
              DO NS=1, NSOIL
	        SMOIS(I,NS,J) = 1.0                     ! glacier starts all frozen
	        SH2O(I,NS,J) = 0.0
	        TSLB(I,NS,J) = MIN(TSLB(I,NS,J),263.15) ! set glacier temp to at most -10C
              END DO
	        !TMN(I,J) = MIN(TMN(I,J),263.15)         ! set deep temp to at most -10C
		SNOW(I,J) = MAX(SNOW(I,J), 10.0)        ! set SWE to at least 10mm
                SNOWH(I,J)=SNOW(I,J)*0.01               ! SNOW in mm and SNOWH in m
	    ELSE

              IF (SPATIAL) THEN
                 BEXP   = BEXP_3D     (I,1:NSOIL,J)
                 SMCMAX = SMCMAX_COL3D(I,1:NSOIL,J)
                 PSISAT = PSISAT_3D   (I,1:NSOIL,J)
              ELSE
                 BEXP   = NoahmpIO_sub%BEXP_TABLE  (ISLTYP(I,J))
                 SMCMAX = NoahmpIO_sub%SMCMAX_TABLE(ISLTYP(I,J))
                 PSISAT = NoahmpIO_sub%PSISAT_TABLE(ISLTYP(I,J))
              ENDIF

              DO NS=1, NSOIL
	        IF ( SMOIS(I,NS,J) > SMCMAX(NS) )  SMOIS(I,NS,J) = SMCMAX(NS)
              END DO
              DO NS=1, NSOIL
                 IF ( ( BEXP(NS) > 0.0 ) .AND. ( SMCMAX(NS) > 0.0 ) .AND. ( PSISAT(NS) > 0.0 ) &
                      .AND. ( TSLB(I,NS,J) < 273.149 ) ) THEN    ! Use explicit as initial soil ice
                    FK=(( (HLICE/(GRAV*(-PSISAT(NS)))) *                              &
                         ((TSLB(I,NS,J)-T0)/TSLB(I,NS,J)) )**(-1/BEXP(NS)) )*SMCMAX(NS)
                    FK = MAX(FK, 0.02)
                    SH2O(I,NS,J) = MIN( FK, SMOIS(I,NS,J) )
                 ELSE
                    SH2O(I,NS,J)=SMOIS(I,NS,J)
                 ENDIF
              END DO
            ENDIF
          ENDDO
       ENDDO
!  ENDIF


       DO J = jts,jtf
          DO I = its,itf
             tvxy       (I,J) = TSK(I,J)
	       if(snow(i,j) > 0.0 .and. tsk(i,j) > 273.15) tvxy(I,J) = 273.15
             tgxy       (I,J) = TSK(I,J)
	       if(snow(i,j) > 0.0 .and. tsk(i,j) > 273.15) tgxy(I,J) = 273.15
             CANWAT     (I,J) = 0.0
             canliqxy   (I,J) = CANWAT(I,J)
             canicexy   (I,J) = 0.
             eahxy      (I,J) = 2000.
             tahxy      (I,J) = TSK(I,J)
	       if(snow(i,j) > 0.0 .and. tsk(i,j) > 273.15) tahxy(I,J) = 273.15
!             tahxy      (I,J) = 287.
!jref:start
             t2mvxy     (I,J) = TSK(I,J)
	       if(snow(i,j) > 0.0 .and. tsk(i,j) > 273.15) t2mvxy(I,J) = 273.15
             t2mbxy     (I,J) = TSK(I,J)
	       if(snow(i,j) > 0.0 .and. tsk(i,j) > 273.15) t2mbxy(I,J) = 273.15
             chstarxy     (I,J) = 0.1
!jref:end

             cmxy       (I,J) = 0.0
             chxy       (I,J) = 0.0
             fwetxy     (I,J) = 0.0
             sneqvoxy   (I,J) = 0.0
             alboldxy   (I,J) = 0.65
             qsnowxy    (I,J) = 0.0
             wslakexy   (I,J) = 0.0

             if(iopt_run.ne.5) then
                   waxy       (I,J) = 4900.                                       !???
                   wtxy       (I,J) = waxy(i,j)                                   !???
                   zwtxy      (I,J) = (25. + 2.0) - waxy(i,j)/1000/0.2            !???
             else
                   waxy       (I,J) = 0.
                   wtxy       (I,J) = 0.
                   areaxy     (I,J) = (DX * DY) / ( MSFTX(I,J) * MSFTY(I,J) )
             endif

           IF(IVGTYP(I,J) == NoahmpIO_sub%ISBARREN_TABLE .OR. IVGTYP(I,J) == NoahmpIO_sub%ISICE_TABLE .OR. &
	      IVGTYP(I,J) == NoahmpIO_sub%ISURBAN_TABLE  .OR. IVGTYP(I,J) == NoahmpIO_sub%ISWATER_TABLE ) THEN

	     lai        (I,J) = 0.0
             xsaixy     (I,J) = 0.0
             lfmassxy   (I,J) = 0.0
             stmassxy   (I,J) = 0.0
             rtmassxy   (I,J) = 0.0
             woodxy     (I,J) = 0.0
             stblcpxy   (I,J) = 0.0
             fastcpxy   (I,J) = 0.0

	   ELSE

	     lai        (I,J) = max(lai(i,j),0.05)             ! at least start with 0.05 for arbitrary initialization (v3.7)
             xsaixy     (I,J) = max(0.1*lai(I,J),0.05)         ! MB: arbitrarily initialize SAI using input LAI (v3.7)
             masslai = 1000. / max(NoahmpIO_sub%SLA_TABLE(IVGTYP(I,J)),1.0) ! conversion from lai to mass  (v3.7)
             lfmassxy   (I,J) = lai(i,j)*masslai               ! use LAI to initialize (v3.7)
             masssai = 1000. / 3.0                             ! conversion from lai to mass (v3.7)
             stmassxy   (I,J) = xsaixy(i,j)*masssai            ! use SAI to initialize (v3.7)
             rtmassxy   (I,J) = 500.0                          ! these are all arbitrary and probably should be
             woodxy     (I,J) = 500.0                          ! in the table or read from initialization
             stblcpxy   (I,J) = 1000.0                         !
             fastcpxy   (I,J) = 1000.0                         !

	   END IF

          enddo
       enddo

       ! Given the soil layer thicknesses (in DZS), initialize the soil layer
       ! depths from the surface.
       ZSOIL(1)         = -DZS(1)          ! negative
       DO NS=2, NSOIL
          ZSOIL(NS)       = ZSOIL(NS-1) - DZS(NS)
       END DO

       ! Initialize snow/soil layer arrays ZSNSOXY, TSNOXY, SNICEXY, SNLIQXY,
       ! and ISNOWXY
       CALL snow_init ( ims , ime , jms , jme , its , itf , jts , jtf , 3 , &
            &           NSOIL , zsoil , snow , tgxy , snowh ,     &
            &           zsnsoxy , tsnoxy , snicexy , snliqxy , isnowxy )

       !initialize arrays for groundwater dynamics iopt_run=5

       if(iopt_run.eq.5) then
          IF ( PRESENT(smoiseq)     .AND. &
            PRESENT(smcwtdxy)    .AND. &
            PRESENT(rechxy)      .AND. &
            PRESENT(deeprechxy)  .AND. &
            PRESENT(areaxy)      .AND. &
            PRESENT(dx)          .AND. &
            PRESENT(dy)          .AND. &
            PRESENT(msftx)       .AND. &
            PRESENT(msfty)       .AND. &
            PRESENT(wtddt)       .AND. &
            PRESENT(stepwtd)     .AND. &
            PRESENT(dt)          .AND. &
            PRESENT(qrfsxy)      .AND. &
            PRESENT(qspringsxy)  .AND. &
            PRESENT(qslatxy)     .AND. &
            PRESENT(fdepthxy)    .AND. &
            PRESENT(ht)          .AND. &
            PRESENT(riverbedxy)  .AND. &
            PRESENT(eqzwt)       .AND. &
            PRESENT(rivercondxy) .AND. &
            PRESENT(pexpxy)      .AND. &
            PRESENT(rechclim)          ) THEN

             STEPWTD = nint(WTDDT*60./DT)
             STEPWTD = max(STEPWTD,1)

             ! Per-layer soil (SPATIAL_SOIL): MMF uses the column's porosity
             IF (.NOT. (SPATIAL .AND. PRESENT(DKSAT_3D) .AND. PRESENT(DWSAT_3D))) THEN
              CALL groundwater_init ( &
      &       nsoil, zsoil , dzs  ,isltyp, ivgtyp,wtddt , &
      &       fdepthxy, ht, riverbedxy, eqzwt, rivercondxy, pexpxy , areaxy, zwtxy,   &
      &       rechclim,                                     &
      &       smois,sh2o, smoiseq, smcwtdxy, deeprechxy, rechxy, qslatxy, qrfsxy, qspringsxy, &
      &       ids,ide, jds,jde, kds,kde,                    &
      &       ims,ime, jms,jme, kms,kme,                    &
      &       its,ite, jts,jte, kts,kte,                    &
      &       KLAT2D=MMF_KLAT )
             ELSE
              CALL groundwater_init ( &
      &       nsoil, zsoil , dzs  ,isltyp, ivgtyp,wtddt , &
      &       fdepthxy, ht, riverbedxy, eqzwt, rivercondxy, pexpxy , areaxy, zwtxy,   &
      &       rechclim,                                     &
      &       smois,sh2o, smoiseq, smcwtdxy, deeprechxy, rechxy, qslatxy, qrfsxy, qspringsxy, &
      &       ids,ide, jds,jde, kds,kde,                    &
      &       ims,ime, jms,jme, kms,kme,                    &
      &       its,ite, jts,jte, kts,kte,                    &
      &       SMCMAX3D=SMCMAX_COL3D, BEXP3D=BEXP_3D, PSISAT3D=PSISAT_3D, &
      &       DKSAT3D=DKSAT_3D, DWSAT3D=DWSAT_3D, KLAT2D=MMF_KLAT )
             ENDIF

          ELSE
             CALL wrf_error_fatal ('Not enough fields to use groundwater option in Noah-MP')
          END IF
       endif

    ENDIF
  END SUBROUTINE NOAHMP_INIT

!------------------------------------------------------------------------------------------
!------------------------------------------------------------------------------------------

  SUBROUTINE SNOW_INIT ( ims , ime , jms , jme , its , itf , jts , jtf ,                  &
       &                 NSNOW , NSOIL , ZSOIL , SWE , TGXY , SNODEP ,                    &
       &                 ZSNSOXY , TSNOXY , SNICEXY ,SNLIQXY , ISNOWXY )
!------------------------------------------------------------------------------------------
!   Initialize snow arrays for Noah-MP LSM, based in input SNOWDEP, NSNOW
!   ISNOWXY is an index array, indicating the index of the top snow layer.  Valid indices
!           for snow layers range from 0 (no snow) and -1 (shallow snow) to (-NSNOW)+1 (deep snow).
!   TSNOXY holds the temperature of the snow layer.  Snow layers are initialized with
!          temperature = ground temperature [?].  Snow-free levels in the array have value 0.0
!   SNICEXY is the frozen content of a snow layer.  Initial estimate based on SNODEP and SWE
!   SNLIQXY is the liquid content of a snow layer.  Initialized to 0.0
!   ZNSNOXY is the layer depth from the surface.
!------------------------------------------------------------------------------------------
    IMPLICIT NONE
!------------------------------------------------------------------------------------------
    INTEGER, INTENT(IN)                              :: ims, ime, jms, jme
    INTEGER, INTENT(IN)                              :: its, itf, jts, jtf
    INTEGER, INTENT(IN)                              :: NSNOW
    INTEGER, INTENT(IN)                              :: NSOIL
    REAL,    INTENT(IN), DIMENSION(ims:ime, jms:jme) :: SWE
    REAL,    INTENT(IN), DIMENSION(ims:ime, jms:jme) :: SNODEP
    REAL,    INTENT(IN), DIMENSION(ims:ime, jms:jme) :: TGXY
    REAL,    INTENT(IN), DIMENSION(1:NSOIL)          :: ZSOIL

    INTEGER, INTENT(OUT), DIMENSION(ims:ime, jms:jme)                :: ISNOWXY ! Top snow layer index
    REAL,    INTENT(OUT), DIMENSION(ims:ime, -NSNOW+1:NSOIL,jms:jme) :: ZSNSOXY ! Snow/soil layer depth from surface [m]
    REAL,    INTENT(OUT), DIMENSION(ims:ime, -NSNOW+1:    0,jms:jme) :: TSNOXY  ! Snow layer temperature [K]
    REAL,    INTENT(OUT), DIMENSION(ims:ime, -NSNOW+1:    0,jms:jme) :: SNICEXY ! Snow layer ice content [mm]
    REAL,    INTENT(OUT), DIMENSION(ims:ime, -NSNOW+1:    0,jms:jme) :: SNLIQXY ! snow layer liquid content [mm]

! Local variables:
!   DZSNO   holds the thicknesses of the various snow layers.
!   DZSNOSO holds the thicknesses of the various soil/snow layers.
    INTEGER                           :: I,J,IZ
    REAL,   DIMENSION(-NSNOW+1:    0) :: DZSNO
    REAL,   DIMENSION(-NSNOW+1:NSOIL) :: DZSNSO

!------------------------------------------------------------------------------------------

    DO J = jts , jtf
       DO I = its , itf
          IF ( SNODEP(I,J) < 0.025 ) THEN
             ISNOWXY(I,J) = 0
             DZSNO(-NSNOW+1:0) = 0.
          ELSE
             IF ( ( SNODEP(I,J) >= 0.025 ) .AND. ( SNODEP(I,J) <= 0.05 ) ) THEN
                ISNOWXY(I,J)    = -1
                DZSNO(0)  = SNODEP(I,J)
             ELSE IF ( ( SNODEP(I,J) > 0.05 ) .AND. ( SNODEP(I,J) <= 0.10 ) ) THEN
                ISNOWXY(I,J)    = -2
                DZSNO(-1) = SNODEP(I,J)/2.
                DZSNO( 0) = SNODEP(I,J)/2.
             ELSE IF ( (SNODEP(I,J) > 0.10 ) .AND. ( SNODEP(I,J) <= 0.25 ) ) THEN
                ISNOWXY(I,J)    = -2
                DZSNO(-1) = 0.05
                DZSNO( 0) = SNODEP(I,J) - DZSNO(-1)
             ELSE IF ( ( SNODEP(I,J) > 0.25 ) .AND. ( SNODEP(I,J) <= 0.45 ) ) THEN
                ISNOWXY(I,J)    = -3
                DZSNO(-2) = 0.05
                DZSNO(-1) = 0.5*(SNODEP(I,J)-DZSNO(-2))
                DZSNO( 0) = 0.5*(SNODEP(I,J)-DZSNO(-2))
             ELSE IF ( SNODEP(I,J) > 0.45 ) THEN
                ISNOWXY(I,J)     = -3
                DZSNO(-2) = 0.05
                DZSNO(-1) = 0.20
                DZSNO( 0) = SNODEP(I,J) - DZSNO(-1) - DZSNO(-2)
             ELSE
                CALL wrf_error_fatal("Problem with the logic assigning snow layers.")
             END IF
          END IF

          TSNOXY (I,-NSNOW+1:0,J) = 0.
          SNICEXY(I,-NSNOW+1:0,J) = 0.
          SNLIQXY(I,-NSNOW+1:0,J) = 0.
          DO IZ = ISNOWXY(I,J)+1 , 0
             TSNOXY(I,IZ,J)  = TGXY(I,J)  ! [k]
             SNLIQXY(I,IZ,J) = 0.00
             SNICEXY(I,IZ,J) = 1.00 * DZSNO(IZ) * (SWE(I,J)/SNODEP(I,J))  ! [kg/m3]
          END DO

          ! Assign local variable DZSNSO, the soil/snow layer thicknesses, for snow layers
          DO IZ = ISNOWXY(I,J)+1 , 0
             DZSNSO(IZ) = -DZSNO(IZ)
          END DO

          ! Assign local variable DZSNSO, the soil/snow layer thicknesses, for soil layers
          DZSNSO(1) = ZSOIL(1)
          DO IZ = 2 , NSOIL
             DZSNSO(IZ) = (ZSOIL(IZ) - ZSOIL(IZ-1))
          END DO

          ! Assign ZSNSOXY, the layer depths, for soil and snow layers
          ZSNSOXY(I,ISNOWXY(I,J)+1,J) = DZSNSO(ISNOWXY(I,J)+1)
          DO IZ = ISNOWXY(I,J)+2 , NSOIL
             ZSNSOXY(I,IZ,J) = ZSNSOXY(I,IZ-1,J) + DZSNSO(IZ)
          ENDDO

       END DO
    END DO

  END SUBROUTINE SNOW_INIT
! ==================================================================================================
! ----------------------------------------------------------------------
    SUBROUTINE GROUNDWATER_INIT (   &
            &            NSOIL , ZSOIL , DZS, ISLTYP, IVGTYP, WTDDT , &
            &            FDEPTH, TOPO, RIVERBED, EQWTD, RIVERCOND, PEXP , AREA ,WTD ,  &
            &            RECHCLIM,                                     &
            &            SMOIS,SH2O, SMOISEQ, SMCWTDXY, DEEPRECHXY, RECHXY ,  &
            &            QSLATXY, QRFSXY, QSPRINGSXY,                  &
            &            ids,ide, jds,jde, kds,kde,                    &
            &            ims,ime, jms,jme, kms,kme,                    &
            &            its,ite, jts,jte, kts,kte,                    &
            &            SMCMAX3D, BEXP3D, PSISAT3D, DKSAT3D, DWSAT3D, &
            &            KLAT2D )
#ifdef MPP_LAND
  USE module_mpp_land, ONLY : mpp_land_max_int1
#endif

! ----------------------------------------------------------------------
  IMPLICIT NONE
! ----------------------------------------------------------------------

    INTEGER,  INTENT(IN   )   ::     ids,ide, jds,jde, kds,kde,  &
         &                           ims,ime, jms,jme, kms,kme,  &
         &                           its,ite, jts,jte, kts,kte
    INTEGER, INTENT(IN)                              :: NSOIL
    REAL,   INTENT(IN)                               ::     WTDDT
    REAL,    INTENT(IN), DIMENSION(1:NSOIL)          :: ZSOIL,DZS
    INTEGER, INTENT(IN), DIMENSION(ims:ime, jms:jme) :: ISLTYP, IVGTYP
    REAL,    INTENT(IN), DIMENSION(ims:ime, jms:jme) :: FDEPTH, TOPO, AREA, RECHCLIM
    REAL,    INTENT(INOUT), DIMENSION(ims:ime, jms:jme) :: RIVERBED, EQWTD, RIVERCOND, PEXP
    REAL,    INTENT(INOUT), DIMENSION(ims:ime, jms:jme) :: WTD
    REAL,     DIMENSION( ims:ime , 1:nsoil, jms:jme ), &
         &    INTENT(INOUT)   ::                          SMOIS, &
         &                                                 SH2O, &
         &                                                 SMOISEQ
    REAL,    INTENT(INOUT), DIMENSION(ims:ime, jms:jme) ::  &
                                                           SMCWTDXY, &
                                                           DEEPRECHXY, &
                                                           RECHXY, &
                                                           QSLATXY, &
                                                           QRFSXY, &
                                                           QSPRINGSXY
    ! Per-layer soil parameters (SPATIAL_SOIL; all five or none). SMCMAX3D is
    ! the column's porosity (COLUMN_SMCMAX_3D). When present, the equilibrium
    ! profile and the saturated layers below the water table use each layer's
    ! values, and the deep soil moisture uses the bottom layer's.
    REAL, DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(IN), OPTIONAL :: &
                                     SMCMAX3D, BEXP3D, PSISAT3D, DKSAT3D, DWSAT3D
    ! MMF lateral conductivity [m/s] replacing the soil-type table value where
    ! > 0 (calibration). Used in the equilibrium water table spin-up, so it also
    ! shapes the adjusted EQZWT/RIVERBED and the derived RIVERCOND.
    REAL, DIMENSION(ims:ime, jms:jme), INTENT(IN), OPTIONAL :: KLAT2D
! local
    INTEGER  :: I,J,K,ITER,itf,jtf,NITER,NCOUNT
    REAL :: BEXP,SMCMAX,PSISAT,SMCWLT,DWSAT,DKSAT
    REAL, DIMENSION(1:NSOIL) :: SMCMAXK, BEXPK, DWSATK, DKSATK   ! per layer
    LOGICAL :: LAYERED
    REAL :: FRLIQ,SMCEQDEEP
    REAL :: DELTAT,RCOND,TOTWATER
    REAL :: AA,BBB,CC,DD,DX,FUNC,DFUNC,DDZ,EXPON,SMC,FLUX
    LOGICAL :: NRCONV
    INTEGER :: NBIS
    DOUBLE PRECISION :: DLO, DHI, DMID, FLO, FMID
    REAL, DIMENSION(1:NSOIL) :: SMCEQ
    REAL,      DIMENSION( ims:ime, jms:jme )    :: QLAT, QRF
    INTEGER,   DIMENSION( ims:ime, jms:jme )    :: LANDMASK !-1 for water (ice or no ice) and glacial areas, 1 for land where the LSM does its soil moisture calculations


       itf=min0(ite,ide-1)
       jtf=min0(jte,jde-1)

    LAYERED = PRESENT(SMCMAX3D) .AND. PRESENT(BEXP3D) .AND. PRESENT(PSISAT3D) .AND. &
              PRESENT(DKSAT3D)  .AND. PRESENT(DWSAT3D)

    WHERE(IVGTYP.NE.NoahmpIO_sub%ISWATER_TABLE.AND.IVGTYP.NE.NoahmpIO_sub%ISICE_TABLE)
         LANDMASK=1
    ELSEWHERE
         LANDMASK=-1
    ENDWHERE

! Derive WTD, RIVERCOND and PEXP from EQWTD, RECHCLIM and RIVERBED, following
! NoahmpGroundwaterInitMain in Noah-MP v5 (drivers/hrldas/NoahmpGroundwaterInitMod.F90).
! On input RIVERBED is an elevation (m above sea level); on output it is a depth
! below the surface (m, <= 0). Lateral flow uses LATERALFLOW from Noah-MP v5
! GroundWaterMmfMod (KLAT from the bridge's DKSAT_TABLE, i.e. NoahmpTable.TBL),
! which does the MPP_LAND tile halo exchange; NCOUNT is reduced across ranks
! so all ranks iterate (and call the collective halo exchange) the same
! number of times.

    CALL INIT_NOAHMPIO_BRIDGE(NSOIL)

    PEXP = 1.0
    DELTAT = 365. * 24. * 3600. ! 1 year

! read just the raw aggregated water table from hi-res map, so that it is better compatible with topography
    WTD = EQWTD
    NCOUNT = 0

    DO NITER = 1, 500
       IF ( (NCOUNT > 0) .OR. (NITER == 1) ) THEN
          QLAT = 0.
          CALL LATERALFLOW_v5(NoahmpIO_sub                              &
                          ,ISLTYP,WTD,QLAT,FDEPTH,TOPO,LANDMASK,DELTAT,AREA &
                          ,ids,ide,jds,jde,kds,kde                      &
                          ,ims,ime,jms,jme,kms,kme                      &
                          ,its,ite,jts,jte,kts,kte                      &
                          ,KLAT2D=KLAT2D                                )
          NCOUNT = 0
          DO J=jts,jtf
             DO I=its,itf
                IF(LANDMASK(I,J).GT.0)THEN
                   IF(QLAT(I,J) .GT. 1.E-2)THEN
                      NCOUNT = NCOUNT + 1
                      WTD(I,J) = MIN(WTD(I,J)+0.25, 0.)
                   ENDIF
                ENDIF
             ENDDO
          ENDDO
#ifdef MPP_LAND
          call mpp_land_max_int1(NCOUNT)
#endif
       ENDIF
    ENDDO

    EQWTD = WTD

! after adjusting, where qlat > 1cm/year now wtd is at the surface.
! it may still happen that qlat + rech > 0 and eqwtd-rbed <0. There the wtd can
! rise to the surface (poor drainage) but the et will then increase.

! now, calculate river conductivity
    DO J=jts,jtf
       DO I=its,itf
          DDZ = EQWTD(I,J) - ( RIVERBED(I,J) - TOPO(I,J) )
! dont allow riverbed above water table
          IF(DDZ .LT. 0.)THEN
             RIVERBED(I,J) = TOPO(I,J) + EQWTD(I,J)
             DDZ = 0.
          ENDIF
          TOTWATER = AREA(I,J) * ( QLAT(I,J) + RECHCLIM(I,J)*0.001 ) / DELTAT
          IF(TOTWATER .GT. 0.)THEN
             RIVERCOND(I,J) = TOTWATER / MAX(DDZ,0.05)
          ELSE
             RIVERCOND(I,J) = 0.01
! make riverbed equal to eqwtd, otherwise qrf might be too big...
             RIVERBED(I,J) = TOPO(I,J) + EQWTD(I,J)
          ENDIF
       ENDDO
    ENDDO

! make riverbed to be height down from the surface instead of above sea level
    RIVERBED = MIN( RIVERBED - TOPO, 0. )

!now recompute lateral flow and flow to rivers to initialize deep soil moisture

    DELTAT = WTDDT * 60. !timestep in seconds for this calculation

!Calculate lateral flow

    QLAT = 0.
    CALL LATERALFLOW_v5(NoahmpIO_sub                                &
                        ,ISLTYP,WTD,QLAT,FDEPTH,TOPO,LANDMASK,DELTAT,AREA &
                        ,ids,ide,jds,jde,kds,kde                      &
                        ,ims,ime,jms,jme,kms,kme                      &
                        ,its,ite,jts,jte,kts,kte                      &
                        ,KLAT2D=KLAT2D                                )


!compute flux from grounwater to rivers in the cell

    DO J=jts,jtf
       DO I=its,itf
          IF(LANDMASK(I,J).GT.0)THEN
             IF(WTD(I,J) .GT. RIVERBED(I,J) .AND.  EQWTD(I,J) .GT. RIVERBED(I,J)) THEN
               RCOND = RIVERCOND(I,J) * EXP(PEXP(I,J)*(WTD(I,J)-EQWTD(I,J)))
             ELSE
               RCOND = RIVERCOND(I,J)
             ENDIF
             QRF(I,J) = RCOND * (WTD(I,J)-RIVERBED(I,J)) * DELTAT/AREA(I,J)
!for now, dont allow it to go from river to groundwater
             QRF(I,J) = MAX(QRF(I,J),0.)
          ELSE
             QRF(I,J) = 0.
          ENDIF
       ENDDO
    ENDDO

!now compute eq. soil moisture, change soil moisture to be compatible with the water table and compute deep soil moisture

       DO J = jts,jtf
          DO I = its,itf
             SMCWLT = NoahmpIO_sub%SMCWLT_TABLE(ISLTYP(I,J))
             IF (LAYERED) THEN
                SMCMAXK(1:NSOIL) = SMCMAX3D(I,1:NSOIL,J)
                BEXPK  (1:NSOIL) = BEXP3D  (I,1:NSOIL,J)
                DWSATK (1:NSOIL) = DWSAT3D (I,1:NSOIL,J)
                DKSATK (1:NSOIL) = DKSAT3D (I,1:NSOIL,J)
                ! below the resolved soil: the bottom layer's parameters
                SMCMAX = SMCMAXK(NSOIL)
                BEXP   = BEXPK  (NSOIL)
                DWSAT  = DWSATK (NSOIL)
                DKSAT  = DKSATK (NSOIL)
                PSISAT = -PSISAT3D(I,NSOIL,J)
             ELSE
             BEXP   =   NoahmpIO_sub%BEXP_TABLE(ISLTYP(I,J))
             SMCMAX = NoahmpIO_sub%SMCMAX_TABLE(ISLTYP(I,J))
             IF(IVGTYP(I,J)==NoahmpIO_sub%ISURBAN_TABLE)THEN
                 SMCMAX = 0.45
                 SMCWLT = 0.40
             ENDIF
             DWSAT  =   NoahmpIO_sub%DWSAT_TABLE(ISLTYP(I,J))
             DKSAT  =   NoahmpIO_sub%DKSAT_TABLE(ISLTYP(I,J))
             PSISAT = -NoahmpIO_sub%PSISAT_TABLE(ISLTYP(I,J))
                SMCMAXK = SMCMAX
                BEXPK   = BEXP
                DWSATK  = DWSAT
                DKSATK  = DKSAT
             ENDIF
           ! Only land points (LANDMASK > 0, as in the MMF update): at water and
           ! glacier points the LSM keeps SMOIS = 1 and does not run the soil
           ! column, so saturating SH2O there to a real porosity (e.g. spatial
           ! soil data present under water bodies) leaves SMOIS - SH2O looking
           ! like soil ice to the routing, which then spills the "liquid" water
           ! to the surface on its first call.
           IF ( ( LANDMASK(I,J) > 0 ) .AND. &
                ( BEXP > 0.0 ) .AND. ( smcmax > 0.0 ) .AND. ( -psisat > 0.0 ) ) THEN
             !initialize equilibrium soil moisture for water table diagnostic
                    CALL EQSMOISTURE(NSOIL ,  ZSOIL , SMCMAXK , SMCWLT ,DWSATK, DKSATK  ,BEXPK  , & !in
                                     SMCEQ                          )  !out

             SMOISEQ (I,1:NSOIL,J) = SMCEQ (1:NSOIL)


              !make sure that below the water table the layers are saturated and initialize the deep soil moisture
             IF(WTD(I,J) < ZSOIL(NSOIL)-DZS(NSOIL)) THEN

!initialize deep soil moisture so that the flux compensates qlat+qrf
!use Newton-Raphson method to find soil moisture

                         EXPON = 2. * BEXP + 3.
                         DDZ = ZSOIL(NSOIL) - WTD(I,J)
                         CC = PSISAT/DDZ
                         FLUX = (QLAT(I,J)-QRF(I,J))/DELTAT

                         SMC = 0.5 * SMCMAX
                         NRCONV = .FALSE.

                         DO ITER = 1, 100
                           DD = (SMC+SMCMAX)/(2.*SMCMAX)
                           AA = -DKSAT * DD  ** EXPON
                           BBB = CC * ( (SMCMAX/SMC)**BEXP - 1. ) + 1.
                           FUNC =  AA * BBB - FLUX
                           DFUNC = -DKSAT * (EXPON/(2.*SMCMAX)) * DD ** (EXPON - 1.) * BBB &
                                   + AA * CC * (-BEXP) * SMCMAX ** BEXP * SMC ** (-BEXP-1.)

                           DX = FUNC/DFUNC
                           SMC = SMC - DX
                           IF ( ABS (DX) < 1.E-6) THEN
                              NRCONV = .TRUE.
                              EXIT
                           ENDIF
                         ENDDO

! Newton-Raphson can overshoot to SMC <= 0 (then NaN) when the root is far
! below the SMCMAX/2 starting point, e.g. a deep water table with a small
! BEXP; SMCWTD then sat at the 1.E-4 floor, and the explicit deep flux in the
! MMF update drew the whole unsaturated zone up from the water table. In that
! case (or without convergence), solve by bisection in log(SMC) between 1.E-4
! and SMCMAX, where the flux decreases with SMC. Converged cells are unchanged.
                         IF ( (.NOT. NRCONV) .OR. (.NOT. (SMC > 0. .AND. SMC < HUGE(SMC))) ) THEN
                            DLO = LOG(1.D-4)
                            DHI = LOG(DBLE(SMCMAX))
                            FLO = DEEPFLUX_RESID(1.D-4)
                            IF ( DEEPFLUX_RESID(DBLE(SMCMAX)) >= 0.D0 ) THEN
                               SMC = SMCMAX       ! needed downward flux exceeds the conductivity at saturation
                            ELSEIF ( FLO <= 0.D0 ) THEN
                               SMC = 1.E-4        ! needed upward flux exceeds what the driest state gives
                            ELSE
                               DO NBIS = 1, 60
                                  DMID = 0.5D0 * (DLO + DHI)
                                  FMID = DEEPFLUX_RESID(EXP(DMID))
                                  IF ( FMID > 0.D0 ) THEN
                                     DLO = DMID
                                  ELSE
                                     DHI = DMID
                                  ENDIF
                               ENDDO
                               SMC = REAL(EXP(0.5D0 * (DLO + DHI)))
                            ENDIF
                         ENDIF

                  SMCWTDXY(I,J) = MAX(SMC,1.E-4)

             ELSEIF(WTD(I,J) < ZSOIL(NSOIL))THEN
                  SMCEQDEEP = SMCMAX * ( PSISAT / ( PSISAT - DZS(NSOIL) ) ) ** (1./BEXP)
!                  SMCEQDEEP = MAX(SMCEQDEEP,SMCWLT)
                  SMCEQDEEP = MAX(SMCEQDEEP,1.E-4)
                  SMCWTDXY(I,J) = SMCMAX * ( WTD(I,J) -  (ZSOIL(NSOIL)-DZS(NSOIL))) + &
                                  SMCEQDEEP * (ZSOIL(NSOIL) - WTD(I,J))

             ELSE !water table within the resolved layers
                  SMCWTDXY(I,J) = SMCMAX
                  DO K=NSOIL,2,-1
                     IF(WTD(I,J) .GE. ZSOIL(K-1))THEN
                          FRLIQ = SH2O(I,K,J) / SMOIS(I,K,J)
                          SMOIS(I,K,J) = SMCMAXK(K)
                          SH2O(I,K,J) = SMCMAXK(K) * FRLIQ
                     ELSE
                          IF(SMOIS(I,K,J).LT.SMCEQ(K))THEN
                              WTD(I,J) = ZSOIL(K)
                          ELSE
                              WTD(I,J) = ( SMOIS(I,K,J)*DZS(K) - SMCEQ(K)*ZSOIL(K-1) + SMCMAXK(K)*ZSOIL(K) ) / &
                                         (SMCMAXK(K) - SMCEQ(K))
                          ENDIF
                          EXIT
                     ENDIF
                  ENDDO
             ENDIF
            ELSE
              SMOISEQ (I,1:NSOIL,J) = SMCMAXK(1:NSOIL)
              SMCWTDXY(I,J) = SMCMAX
              WTD(I,J) = 0.
            ENDIF

!zero out some arrays

             DEEPRECHXY(I,J) = 0.
             RECHXY(I,J) = 0.
             QSLATXY(I,J) = 0.
             QRFSXY(I,J) = 0.
             QSPRINGSXY(I,J) = 0.

          ENDDO
       ENDDO




    CONTAINS

    ! Residual of the deep-soil flux balance solved above (same expression as
    ! FUNC), in double precision so (SMCMAX/SMC)**BEXP cannot overflow.
    DOUBLE PRECISION FUNCTION DEEPFLUX_RESID(SMCD)
      DOUBLE PRECISION, INTENT(IN) :: SMCD
      DOUBLE PRECISION :: DDD
      DDD = (SMCD + DBLE(SMCMAX)) / (2.D0*DBLE(SMCMAX))
      DEEPFLUX_RESID = -DBLE(DKSAT) * DDD**DBLE(EXPON) *                          &
                       ( DBLE(CC) * ( (DBLE(SMCMAX)/SMCD)**DBLE(BEXP) - 1.D0 ) + 1.D0 ) &
                       - DBLE(FLUX)
    END FUNCTION DEEPFLUX_RESID

    END  SUBROUTINE GROUNDWATER_INIT
! ==================================================================================================
! ----------------------------------------------------------------------
  SUBROUTINE EQSMOISTURE(NSOIL  ,  ZSOIL , SMCMAX , SMCWLT, DWSAT , DKSAT ,BEXP , & !in
                         SMCEQ                          )  !out
! ----------------------------------------------------------------------
  IMPLICIT NONE
! ----------------------------------------------------------------------
! input
  INTEGER,                         INTENT(IN) :: NSOIL !no. of soil layers
  REAL, DIMENSION(       1:NSOIL), INTENT(IN) :: ZSOIL !depth of soil layer-bottom [m]
  REAL,                            INTENT(IN) :: SMCWLT
  REAL, DIMENSION(       1:NSOIL), INTENT(IN) :: SMCMAX , BEXP , DWSAT, DKSAT  !per layer
!output
  REAL,  DIMENSION(      1:NSOIL), INTENT(OUT) :: SMCEQ  !equilibrium soil water  content [m3/m3]
!local
  INTEGER                                     :: K , ITER
  REAL                                        :: DDZ , SMC, FUNC, DFUNC , AA, BB , EXPON, DX

!gmmcompute equilibrium soil moisture content for the layer when wtd=zsoil(k)


   DO K=1,NSOIL

            IF ( K == 1 )THEN
                DDZ = -ZSOIL(K+1) * 0.5
            ELSEIF ( K < NSOIL ) THEN
                DDZ = ( ZSOIL(K-1) - ZSOIL(K+1) ) * 0.5
            ELSE
                DDZ = ZSOIL(K-1) - ZSOIL(K)
            ENDIF

!use Newton-Raphson method to find eq soil moisture

            EXPON = BEXP(K) +1.
            AA = DWSAT(K)/DDZ
            BB = DKSAT(K) / SMCMAX(K) ** EXPON

            SMC = 0.5 * SMCMAX(K)

         DO ITER = 1, 100
            FUNC = (SMC - SMCMAX(K)) * AA +  BB * SMC ** EXPON
            DFUNC = AA + BB * EXPON * SMC ** BEXP(K)

            DX = FUNC/DFUNC
            SMC = SMC - DX
            IF ( ABS (DX) < 1.E-6)EXIT
         ENDDO

!             SMCEQ(K) = MIN(MAX(SMC,SMCWLT),SMCMAX*0.99)
             SMCEQ(K) = MIN(MAX(SMC,1.E-4),SMCMAX(K)*0.99)
   ENDDO

END  SUBROUTINE EQSMOISTURE
!
!------------------------------------------------------------------------------------------
!------------------------------------------------------------------------------------------
!
! ==================================================================================================
  SUBROUTINE NOAHMP_WTABLE_MMF (NSOIL     ,XLAND    ,XICE    ,XICE_THRESHOLD  ,ISICE ,& !in
                                ISLTYP    ,SMOISEQ  ,DZS     ,WTDDT                  ,& !in
                                FDEPTH    ,AREA     ,TOPO    ,ISURBAN ,IVGTYP        ,& !in
                                RIVERCOND ,RIVERBED ,EQWTD   ,PEXP                   ,& !in
                                SMOIS     ,SH2OXY   ,SMCWTD  ,WTD  ,QRF              ,& !inout
                                DEEPRECH  ,QSPRING  ,QSLAT   ,QRFS ,QSPRINGS  ,RECH  ,& !inout
                                QLAT                                         ,& !out
                                ids,ide, jds,jde, kds,kde,                    &
                                ims,ime, jms,jme, kms,kme,                    &
                                its,ite, jts,jte, kts,kte                     &
                               ,SMCMAX_3D ,BEXP_3D  ,PSISAT_3D ,DKSAT_3D, IOPT_IMPERV ,&  !optional in
                                KLAT2D, SY2D )                                        !optional in
! ----------------------------------------------------------------------
! Per-timestep MMF groundwater (lateral flow, groundwater-river exchange,
! water table update) using the Noah-MP v5 GroundWaterMmfMod. Same argument
! list as the former WRF-Hydro WTABLE_mmf_noahmp (module_sf_noahmp_groundwater) plus QLAT
! (lateral flow this call [m], returned for output); the v5
! routine reads its soil parameters (BEXP/DKSAT/PSISAT/SMCMAX/SMCWLT_TABLE)
! and urban category from the NoahmpIO_sub bridge, which must already have
! been initialized by the first NOAHMPLSM call.
!
! With SPATIAL_SOIL the driver passes the per-layer soil parameters (and
! IMPERV_OPTION); the water table update then uses the column's porosity
! (COLUMN_SMCMAX_3D) instead of the soil-type table value, so MMF and the
! column agree on saturation and a frozen layer cannot be left with less
! total water than ice.
! ----------------------------------------------------------------------
  IMPLICIT NONE
! ----------------------------------------------------------------------
    INTEGER,  INTENT(IN   )   ::     ids,ide, jds,jde, kds,kde,  &
         &                           ims,ime, jms,jme, kms,kme,  &
         &                           its,ite, jts,jte, kts,kte
    REAL,   INTENT(IN)        ::     WTDDT
    REAL,   INTENT(IN)        ::     XICE_THRESHOLD
    INTEGER,  INTENT(IN   )   ::     ISICE
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN) :: XLAND, XICE
    INTEGER, DIMENSION( ims:ime, jms:jme ), INTENT(IN) :: ISLTYP, IVGTYP
    INTEGER, INTENT(IN)       ::     NSOIL
    INTEGER, INTENT(IN)       ::     ISURBAN
    REAL,    DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(IN) :: SMOISEQ
    REAL,    DIMENSION( 1:NSOIL ), INTENT(IN) :: DZS
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN) :: FDEPTH, AREA, TOPO, EQWTD, PEXP, &
                                                          RIVERBED, RIVERCOND
    REAL,    DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(INOUT) :: SMOIS, SH2OXY
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: WTD, SMCWTD, DEEPRECH, QSLAT, &
                                                             QRFS, QSPRINGS, RECH
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(OUT)   :: QRF, QSPRING, QLAT
    REAL,    DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(IN), OPTIONAL :: SMCMAX_3D, BEXP_3D, &
                                                                             PSISAT_3D, DKSAT_3D
    INTEGER, INTENT(IN), OPTIONAL :: IOPT_IMPERV
    ! MMF lateral conductivity [m/s] replacing the table value where > 0 (calibration)
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN), OPTIONAL :: KLAT2D
    ! Specific yield [-] of a falling deep water table where > 0 (calibration)
    REAL,    DIMENSION( ims:ime, jms:jme ), INTENT(IN), OPTIONAL :: SY2D
    REAL,    DIMENSION( ims:ime, 1:NSOIL, jms:jme ) :: SMCMAX_COL3D

    IF (.NOT. submodule_initialized) &
       CALL wrf_error_fatal('NOAHMP_WTABLE_MMF called before the NoahmpIO_sub bridge was initialized')

    ! v5 uses NoahmpIO%ISURBAN (set from the setup file header in HRLDAS);
    ! the bridge never sets it otherwise.
    NoahmpIO_sub%ISURBAN = ISURBAN

    IF (PRESENT(SMCMAX_3D) .AND. PRESENT(BEXP_3D) .AND. PRESENT(PSISAT_3D) .AND. &
        PRESENT(DKSAT_3D)) THEN
    CALL COLUMN_SMCMAX_3D(NSOIL, IVGTYP, IOPT_IMPERV, SMCMAX_3D, SMCMAX_COL3D, ims, ime, jms, jme)
    CALL WTABLE_mmf_noahmp_v5 (NoahmpIO_sub,                                         &
                               NSOIL     ,XLAND    ,XICE    ,XICE_THRESHOLD,         &
                               ISICE     ,ISLTYP   ,SMOISEQ ,DZS     ,WTDDT  ,       &
                               FDEPTH    ,AREA     ,TOPO    ,ISURBAN ,IVGTYP ,       &
                               RIVERCOND ,RIVERBED ,EQWTD   ,PEXP            ,       &
                               SMOIS     ,SH2OXY   ,SMCWTD  ,WTD  , QLAT, QRF,       &
                               DEEPRECH  ,QSPRING  ,QSLAT   ,QRFS ,QSPRINGS  ,RECH , &
                               ids,ide, jds,jde, kds,kde,                            &
                               ims,ime, jms,jme, kms,kme,                            &
                               its,ite, jts,jte, kts,kte,                            &
                               SMCMAX3D=SMCMAX_COL3D, BEXP3D=BEXP_3D,                &
                               PSISAT3D=PSISAT_3D,    DKSAT3D=DKSAT_3D,              &
                               KLAT2D=KLAT2D, SY2D=SY2D )
    ELSE
    CALL WTABLE_mmf_noahmp_v5 (NoahmpIO_sub,                                         &
                               NSOIL     ,XLAND    ,XICE    ,XICE_THRESHOLD,         &
                               ISICE     ,ISLTYP   ,SMOISEQ ,DZS     ,WTDDT  ,       &
                               FDEPTH    ,AREA     ,TOPO    ,ISURBAN ,IVGTYP ,       &
                               RIVERCOND ,RIVERBED ,EQWTD   ,PEXP            ,       &
                               SMOIS     ,SH2OXY   ,SMCWTD  ,WTD  , QLAT, QRF,       &
                               DEEPRECH  ,QSPRING  ,QSLAT   ,QRFS ,QSPRINGS  ,RECH , &
                               ids,ide, jds,jde, kds,kde,                            &
                               ims,ime, jms,jme, kms,kme,                            &
                               its,ite, jts,jte, kts,kte,                            &
                               KLAT2D=KLAT2D, SY2D=SY2D )
    ENDIF

  END SUBROUTINE NOAHMP_WTABLE_MMF

! ----------------------------------------------------------------------
! Per-layer porosity of the land model column with SPATIAL_SOIL: the soil
! properties file value, the IMPERV_OPTION = 9 urban override (0.45; urban
! as URBAN_CELL in NOAHMPLSM) and a 1.0 cap, as SMCMAX_COL. Used where MMF
! and the cold-start initialization must agree with the column.
! ----------------------------------------------------------------------
  SUBROUTINE COLUMN_SMCMAX_3D(NSOIL, IVGTYP, IOPT_IMPERV, SMCMAX_3D, SMCMAX_COL3D, &
                              ims, ime, jms, jme)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: NSOIL, ims, ime, jms, jme
    INTEGER, DIMENSION( ims:ime, jms:jme ), INTENT(IN) :: IVGTYP
    INTEGER, INTENT(IN), OPTIONAL :: IOPT_IMPERV
    REAL, DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(IN)  :: SMCMAX_3D
    REAL, DIMENSION( ims:ime, 1:NSOIL, jms:jme ), INTENT(OUT) :: SMCMAX_COL3D
    INTEGER :: I, J
    LOGICAL :: URBAN9

    URBAN9 = .false.
    IF (PRESENT(IOPT_IMPERV)) URBAN9 = (IOPT_IMPERV == 9)
    DO J = jms, jme
       DO I = ims, ime
          SMCMAX_COL3D(I,1:NSOIL,J) = SMCMAX_3D(I,1:NSOIL,J)
          IF (URBAN9 .AND. (IVGTYP(I,J) == NoahmpIO_sub%ISURBAN_TABLE .or. &
                            IVGTYP(I,J) == 31 .or. IVGTYP(I,J) == 32 .or. IVGTYP(I,J) == 33)) &
             SMCMAX_COL3D(I,1:NSOIL,J) = 0.45
          SMCMAX_COL3D(I,1:NSOIL,J) = MIN(SMCMAX_COL3D(I,1:NSOIL,J), 1.0)
       ENDDO
    ENDDO
  END SUBROUTINE COLUMN_SMCMAX_3D

!
! ==================================================================================================
  SUBROUTINE INIT_NOAHMPIO_BRIDGE(NSOIL)
! ----------------------------------------------------------------------
! One-time setup of the 1x1 NoahmpIO_sub bridge: default-initialize it and
! read NoahmpTable.TBL. Called from noahmplsm and, on cold start, from
! GROUNDWATER_INIT (which runs inside NOAHMP_INIT before the first noahmplsm
! call and needs DKSAT_TABLE for the Noah-MP v5 LATERALFLOW). saved_landuse
! must already be set by NOAHMP_INIT.
!
! The submodule is driven one column at a time via a 1x1 NoahmpIO bridge.
! All per-call assignments use (1,1)/(1,:,1) indices, so the bridge arrays
! only need to be sized 1x1. Setting these to the full WRF-Hydro domain
! (ids:ide, jds:jde) would cause NoahmpIOVarInitDefault to allocate ~200
! full-domain arrays on every MPI rank, which exhausts memory on large
! domains (e.g. CONUS) and produces heap corruption / NaN output.
! ----------------------------------------------------------------------
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NSOIL

    if (submodule_initialized) return
    NoahmpIO_sub%XSTART = 1
    NoahmpIO_sub%XEND   = 1
    NoahmpIO_sub%YSTART = 1
    NoahmpIO_sub%YEND   = 1
    NoahmpIO_sub%KDS    = 1
    NoahmpIO_sub%KDE    = 2                     ! P8W needs 2 interface levels (surface + next)
    NoahmpIO_sub%KMS    = 1
    NoahmpIO_sub%KME    = 1
    NoahmpIO_sub%KTS    = 1
    NoahmpIO_sub%KTE    = 1
    NoahmpIO_sub%NSOIL  = NSOIL
    NoahmpIO_sub%NSNOW  = NOAHMP_NSNOW
    NoahmpIO_sub%LLANDUSE = saved_landuse
    ! NoahmpIOVarInitDefault allocates the SNICAR arrays only when IOPT_ALB = 3,
    ! sized by SNICAR_BANDNUMBER_OPT, so these must be set before it runs.
    ! The remaining SNICAR options and file names are needed by
    ! SnowInputSnicar and ConfigVarInTransfer.
    NoahmpIO_sub%IOPT_ALB                 = noahmp_io_singleton%IOPT_ALB
    NoahmpIO_sub%SNICAR_BANDNUMBER_OPT    = noahmp_io_singleton%SNICAR_BANDNUMBER_OPT
    NoahmpIO_sub%SNICAR_SOLARSPEC_OPT     = noahmp_io_singleton%SNICAR_SOLARSPEC_OPT
    NoahmpIO_sub%SNICAR_SNOWOPTICS_OPT    = noahmp_io_singleton%SNICAR_SNOWOPTICS_OPT
    NoahmpIO_sub%SNICAR_DUSTOPTICS_OPT    = noahmp_io_singleton%SNICAR_DUSTOPTICS_OPT
    NoahmpIO_sub%SNICAR_RTSOLVER_OPT      = noahmp_io_singleton%SNICAR_RTSOLVER_OPT
    NoahmpIO_sub%SNICAR_SNOWSHAPE_OPT     = noahmp_io_singleton%SNICAR_SNOWSHAPE_OPT
    NoahmpIO_sub%SNICAR_USE_AEROSOL       = noahmp_io_singleton%SNICAR_USE_AEROSOL
    NoahmpIO_sub%SNICAR_SNOWBC_INTMIX     = noahmp_io_singleton%SNICAR_SNOWBC_INTMIX
    NoahmpIO_sub%SNICAR_SNOWDUST_INTMIX   = noahmp_io_singleton%SNICAR_SNOWDUST_INTMIX
    NoahmpIO_sub%SNICAR_USE_OC            = noahmp_io_singleton%SNICAR_USE_OC
    NoahmpIO_sub%SNICAR_AEROSOL_READTABLE = noahmp_io_singleton%SNICAR_AEROSOL_READTABLE
    NoahmpIO_sub%snicar_optic_flnm        = noahmp_io_singleton%snicar_optic_flnm
    NoahmpIO_sub%snicar_age_flnm          = noahmp_io_singleton%snicar_age_flnm
    call NoahmpIOVarInitDefault(NoahmpIO_sub)
    call NoahmpReadTable(NoahmpIO_sub)
    ! SNICAR snow/aerosol optics and snow aging lookup tables (as HRLDAS does
    ! in its driver init). Every rank reads its own copy: the WRF-Hydro build
    ! does not define _PARALLEL_, so SnowInputSnicar uses serial nf90_open.
    if (NoahmpIO_sub%IOPT_ALB == 3) call SnowInputSnicar(NoahmpIO_sub)
    submodule_initialized = .true.

  END SUBROUTINE INIT_NOAHMPIO_BRIDGE

  SUBROUTINE SNICAR_STATE_INIT(XS, XE, YS, YE)
! ----------------------------------------------------------------------
! Allocate the SNICAR per-snow-layer state on the driver grid and zero it
! (cold-start values, as in NoahmpSnowInitMod). Called by the driver when
! SNOW_ALBEDO_OPTION = 3, before any restart read. On a restart, variables
! missing from the restart file keep these zeros; a zero grain radius is
! raised to SnowRadiusMin by SnowAgingSnicar on the first step.
! ----------------------------------------------------------------------
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: XS, XE, YS, YE

    if (allocated(SNICAR_STATE)) return
    allocate(SNICAR_STATE(XS:XE, -NOAHMP_NSNOW+1:0, YS:YE, NUM_SNICAR_VARS))
    SNICAR_STATE = 0.0

  END SUBROUTINE SNICAR_STATE_INIT

  SUBROUTINE SNICAR_MASSCONC_INIT(SNICEXY, SNLIQXY)
! ----------------------------------------------------------------------
! Rebuild the aerosol mass concentrations from the aerosol masses and snow
! layer mass, as NoahmpInitMain does for HRLDAS. Called by the driver after
! the initial state is set (cold start or restart read).
! ----------------------------------------------------------------------
  IMPLICIT NONE
  REAL, DIMENSION(:,:,:), INTENT(IN) :: SNICEXY, SNLIQXY  ! (x, -NSNOW+1:0, y)
  INTEGER :: I, J, IZ, K, N, I0, J0
  REAL    :: SNOWMASS

    if (.not. allocated(SNICAR_STATE)) return
    I0 = lbound(SNICAR_STATE,1) - 1
    J0 = lbound(SNICAR_STATE,3) - 1
    do J = lbound(SNICAR_STATE,3), ubound(SNICAR_STATE,3)
       do K = 1, NOAHMP_NSNOW
          IZ = K - NOAHMP_NSNOW            ! snow layer index -NSNOW+1..0
          do I = lbound(SNICAR_STATE,1), ubound(SNICAR_STATE,1)
             SNOWMASS = SNICEXY(I-I0,K,J-J0) + SNLIQXY(I-I0,K,J-J0)
             do N = 0, 8                   ! BCPHI,BCPHO,OCPHI,OCPHO,DUST1..5
                if (SNOWMASS > 0.0) then
                   SNICAR_STATE(I,IZ,J,SNICAR_MCBCPHI+N) = SNICAR_STATE(I,IZ,J,SNICAR_BCPHI+N) / SNOWMASS
                else
                   SNICAR_STATE(I,IZ,J,SNICAR_MCBCPHI+N) = 0.0
                endif
             enddo
          enddo
       enddo
    enddo

  END SUBROUTINE SNICAR_MASSCONC_INIT

END MODULE module_sf_noahmpdrv
