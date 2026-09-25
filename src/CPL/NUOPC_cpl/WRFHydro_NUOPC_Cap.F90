!>
!! @mainpage NCAR's WRF-Hydro NUOPC Cap
!! @tableofcontents
!!
!! @section Overview Overview
!!
!! The Weather Research and Forecasting Hydrological (WRF-Hydro) model is a
!! hydrometerological forecasting model developed and maintained by the
!! National Center for Atmospheric Research (NCAR). The WRF-Hydro cap wraps
!! the WRF-Hydro model with NUOPC compliant interfaces. The result is a
!! WRF-Hydro model capable of coupling with other models using National
!! Unified Operational Prediction Capability (NUOPC).
!!
!! This page documents the technical design of the specialized NUOPC model and
!! the WRF-Hydro gluecode. For generic NUOPC model documentation please see
!! the NUOPC reference manual: https://www.earthsystemcog.org/projects/nuopc/refmans.
!!
!! @section NuopcSpecialization NUOPC Model Specialized Entry Points
!!
!! This cap specializes the cap configuration, initialization, advertised
!! fields, realized fields, data initialization, clock, run, and finalize.
!!
!! @subsection SetServices Set Services (Register Subroutines)
!!
!! Table summarizing the NUOPC specialized subroutines registered during
!! [SetServices] (@ref WRFHYDRO_NUOPC::SetServices).  The "Phase" column says
!! whether the subroutine is called during the initialization, run, or
!! finalize part of the coupled system run.
!!
!! Phase  |     Cap Subroutine                                | Description
!! -------|---------------------------------------------------|-------------------------------------------------------------
!! Init   | [InitializeP0] (@ref WRFHYDRO_NUOPC::InitializeP0)     | Set the Initialize Phase Definition (IPD). Configure model
!! Init   | [InitializeP1] (@ref WRFHYDRO_NUOPC::InitializeP1)     | Initialize model.  Advertize import and export fields
!! Init   | [InitializeP3] (@ref WRFHYDRO_NUOPC::InitializeP3)     | Realize import and export fields
!! Init   | [DataInitialize] (@ref WRFHYDRO_NUOPC::DataInitialize) | Initialize import and export data
!! Init   | [SetClock] (@ref WRFHYDRO_NUOPC::SetClock)             | Set model clock during initialization
!! Run    | [CheckImport] (@ref WRFHYDRO_NUOPC::CheckImport)       | Check timestamp on import data.
!! Run    | [ModelAdvance] (@ref WRFHYDRO_NUOPC::ModelAdvance)     | Advances the model by a timestep
!! Final  | [ModelFinalize] (@ref WRFHYDRO_NUOPC::ModelFinalize)   | Releases memory
!!
!!
!! @section Initialize Initialize
!!
!! Description of the initialization phases and internal model calls.
!! - [InitializeP0] (@ref WRFHYDRO_NUOPC::InitializeP0)
!! - [InitializeP1] (@ref WRFHYDRO_NUOPC::InitializeP1)
!! - [InitializeP3] (@ref WRFHYDRO_NUOPC::InitializeP3)
!! - [DataInitialize] (@ref WRFHYDRO_NUOPC::DataInitialize)
!! - [SetClock] (@ref WRFHYDRO_NUOPC::SetClock)
!!
!! @subsection InitializeP0 InitializeP0
!!
!! During initialize phase 0 the runtime configuration is read in from model
!! attributes and the initialization phase definition version is set to
!! IPDv03.
!!
!! @subsection InitializeP1 InitializeP1
!!
!! During initialize phase 1 the model is initialized and the import and
!! export fields are advertised in a state labeled with the domain ID.
!!
!! @subsection InitializeP3 InitializeP3
!!
!! During initialize phase 3 import and export fields are realized if they are
!! connected through NUOPC. Realized fields are created on the WRF-Hydro grid.
!!
!! @subsection DataInitialize DataInitialize
!!
!! During data initialize this cap checks the timestamp of all import fields
!! dependent on a coupled model.  Once all dependent import fields have been
!! initialized this cap is marked initalized.
!!
!! @subsection SetClock SetClock
!!
!! During set clock the cap creates a new clock using the timestep configured
!! in te WRF-Hydro configuration file. The restart write time step is also
!! created and the restart write time accumulation tracker is reset to zero.
!!
!!
!! @section Run Run
!!
!! Description of the run phase(s) and internal model calls.
!! - [CheckImport] (@ref WRFHYDRO_NUOPC::CheckImport)
!! - [ModelAdvance] (@ref WRFHYDRO_NUOPC::ModelAdvance)
!!
!! @subsection CheckImport CheckImport
!!
!! During check import the import data is checked to verify that it is at
!! the beginning or end of the timestep.
!!
!! @subsection ModelAdvance ModelAdvance
!!
!! Calls WRF-Hydro advance for the configured domain.
!!
!!
!! @section Finalize Finalize
!!
!! Description of the finalize phase and internal model calls.
!! - [ModelFinalize] (@ref WRFHYDRO_NUOPC::ModelFinalize)
!!
!! @subsection ModelFinalize ModelFinalize
!!
!! During model finalize WRF-Hydro finalize subroutines are called and memory
!! allocated during cap initialization is released.
!!
!!
!! @section ModelConfiguration Model Configuration
!!
!! Custom model attributes are used to configure the model.
!!
!! Attribute          | Default         | Description
!! -------------------|------------------|-----------------------------------------------------------------------------------
!! Verbosity          | 0                | String, converted into an integer. Bit 16: LIS cap information will be logged.
!! Diagnostic         | 0                | String, converted into an integer. Bit 16: LIS cap diagnostics will be written.
!! realize_all_export | false            | Realize all export fields including non connected fields.
!! config_file        | hydro.namelist   | Override the WRF-Hydro configuration file.
!! das_config_file    | namelist.hrldas  | Override the WRF-Hydro DAS configuration file.
!! time_step          | 0                | Override the WRF-Hydro time step. Value 0: Does not override time step.
!! forcings_directory | WRFHYDRO_FORCING | Override the WRF-Hydro forcings directory.
!! domain_id          | 1                | Set the WRF-Hydro domain identifier.
!! nest_to_nest       | false            | Turn on nest to nest coupling. Each nest will be identified with an integer.
!! import_dependency  | false            | Data initialization will loop until all import field dependencies are satisfied.
!! output_directory   | [CNAME]_OUTPUT   | Configure the WRF-Hydro Cap output directory.
!! multi_instance_hyd | false            | Run multiple instances of WRF-Hydro, each in a different directory.
!!
!!
!! @section ModelFields Model Fields
!!
!! The following tables list the import and export fields.
!!
!! @subsection ImportFields Import Fields
!!
!! Import fields are listed in the import_list parameter.
!!
!! Standard Name  | Units  | Model Variable  | Description                                | Notes
!! ---------------|--------|-----------------|--------------------------------------------|--------------------------------------
!! dummy_field_1  | Pa     | forcing_1       | field description for first import field   | |
!! dummy_field_2  | kg     | forcing_2       | field description for second import field  | |
!! dummy_field_3  | W m-2  | forcing_3       | field description for third import field   | field notes
!!
!! @subsection ExportField Export Fields
!!
!! Export fields are listed in the export_list parameter.
!!
!! Standard Name  | Units   | Model Variable  | Description                               | Notes
!! ---------------|---------|-----------------|-------------------------------------------|---------------------------
!! dummy_field_1  | m       | output_1        | field description for first export field  | field notes
!! dummy_field_2  | kg      | output_2        | field description for second export field | |
!! dummy_field_3  | m s-1   | output_3        | field description for third export field  | field notes
!!
!!
!! @section MemoryManagement Memory Management
!!
!! Model configuration is stored in a custom internal state data type. A
!! pointer to the custom internal state data type is stored in the component.
!!
!! The cap allocates new memory for each field.  This will be updated so that
!! NUOPC fields directly access the WRF-Hydro field memory.
!!
!! @section IO Input and Output
!!
!! Cap diagnostic output is written to the ESMF PET Logs. Cap diagnostic
!! output can be increased or decreased by setting the Verbosity attribute.
!!
!! NUOPC state restart write files are written depending on the
!! RestartInterval attribute. If set to 0 then NUOPC state restart write files
!! will never be written.
!!
!! WRF-Hydro diagnostics output is written to standard out. To increase the
!! diagnostic output compile WRF-Hydro with -DHYDRO_D.
!!
!! WRF-Hydro writes several output files.  Please see the
!! [WRF-Hydro documentation] (https://www.ral.ucar.edu/projects/wrf_hydro).
!!
!! @section Dependencies Dependencies
!!
!! Dependencies
!! - [ESMF v7.0.0+] (https://www.earthsystemcog.org/projects/esmf/)
!! - [NetCDF v4.3.0+] (http://www.unidata.ucar.edu/software/netcdf/docs/)
!! - [NetCDF FORTRAN] (http://www.unidata.ucar.edu/software/netcdf/docs/building_netcdf_fortran.html)
!!
!! @subsection ESMF ESMF
!!
!! See the [ESMF User's Guide]
!! (http://www.earthsystemmodeling.org/esmf_releases/public/last/ESMF_usrdoc).
!!
!! @section BuildingAndInstalling Building and Installing
!!
!! Environment Variables
!! - ESMFMKFILE
!!
!! NUOPC Makefile Targets
!! - nuopc
!! - nuopcinstall
!! - nuopcclean
!!
!! The build system in [Makefile] (@ref Makefile) wraps the WRF-Hydro build
!! system and adds the nuopc, nuopcinstall, and nuopcclean targets. Before
!! building make sure to configure the internal model.
!!
!! To build and install into the current directory run:
!!    $ make nuopc
!!
!! To install into an alternative directory run:
!!    $ make nuopcinstall DESTDIR=<INSTALL_DIR> INSTDIR=<SUBDIR>
!!
!! To build with debugging information run:
!!    $ make nuopc DEBUG=on
!!
!! @section Repository
!! The WRF-Hydro NUOPC cap is maintained in a GitHub repository:
!! https://github.com/NESII/wrfhydro_cap
!!
!! @section References
!!
!! - [WRF-Hydro] (https://www.ral.ucar.edu/projects/wrf_hydro)
!! - [ESPS] (https://www.earthsystemcog.org/projects/esps)
!! - [ESMF] (https://www.earthsystemcog.org/projects/esmf)
!! - [NUOPC] (https://www.earthsystemcog.org/projects/nuopc/)

#define FILENAME "WRFHydro_NUOPC_Cap.F90"
#define MODNAME "WRFHydro_NUOPC"
#include "WRFHydro_NUOPC_Macros.h"

module WRFHydro_NUOPC
  use ESMF
  use NUOPC
  use MPI
  use NUOPC_Model, &
    model_routine_SS        => SetServices, &
    model_label_DataInitialize => label_DataInitialize, &
    model_label_SetClock    => label_SetClock, &
    model_label_CheckImport => label_CheckImport, &
    model_label_Advance     => label_Advance, &
    model_label_Finalize    => label_Finalize
  use WRFHYDRO_NUOPC_Gluecode, only: wrfhydro_nuopc_ini, wrfhydro_nuopc_run, &
       wrfhydro_nuopc_fin, wrfhydro_regrid_mesh, wrfhydro_open_mesh, &
       wrfhydro_GridCreate, &
       wrfhydro_get_timestep, wrfhydro_set_timestep, wrfhydro_get_hgrid, &
       wrfhydro_get_restart, wrfhydro_grid_create_from_fulldom, &
       wrfhydro_write_full_resolution_file, regrid_import_mesh_to_grid, &
       regrid_export_grid_to_mesh, ensure_regrid_scrip_files, &
       full_resolution_file
  use WRFHYDRO_NUOPC_Fields, only: cap_fld_list, field_dictionary_add, &
       initialize_cap_fld_list, &
       field_create, field_realize, field_advertise, check_lsm_forcings, &
       field_advertise_log, field_realize_log, read_impexp_config_flnm, &
       field_find_standardname, field_find_statename, state_fill_uniform, &
       state_fill_prescribe, state_fill_file, state_copy_tohyd, &
       state_copy_frhyd, state_check_missing, state_prescribe_missing, &
       model_debug
  ! TESTING
  use module_rt_data, only: &
    rt_domain
  use config_base, only: nlst

  use WRFHYDRO_NUOPC_Flags
  use WRFHydro_ESMF_Extensions
  use wrfhydro_nuopc_utils, only: check, printa
#ifdef MPP_LAND
  use module_mpp_land, only: left_id, down_id
#endif


  implicit none

  private

  public SetServices
  public SetVM

  logical, parameter :: cap_debug = .false.
  character(len=ESMF_MAXSTR), parameter :: file = __FILE__
  character(len=*), PARAMETER :: label_InternalState = 'InternalState'
  character(len=8), dimension(4) :: specialStringList = &
       ["min     ", "max     ", "bit16   ", "maxplus "]


  type type_InternalStateStruct
    logical                  :: realizeAllImport = .FALSE.
    logical                  :: realizeAllExport = .FALSE.
    character(len=64)        :: configFile       = 'hydro.namelist'
    character(len=64)        :: dasConfigFile    = 'namelist.hrldas'
    integer                  :: timeStepInt      = 0
    character(len=128)       :: forcingDir       = 'WRFHYDRO_FORCING'
    integer                  :: did              = 1
    logical                  :: nestToNest       = .FALSE.
    type(memory_flag)        :: memr_import      = MEMORY_POINTER
    type(memory_flag)        :: memr_export      = MEMORY_POINTER
    type(fillv_flag)         :: init_import      = FILLV_MODEL
    type(fillv_flag)         :: init_export      = FILLV_MODEL
    type(checkclock_flag)    :: chck_import      = CHECKCLOCK_CURRT
    type(missingval_flag)    :: misg_import      = MISSINGVAL_FAIL
    logical                  :: reset_import     = .FALSE.
    character(len=128)       :: dirOutput        = "./HYD_OUTPUT"
    character(len=128)       :: dirInput         = "./HYD_INPUT"
    logical                  :: writeRestart     = .FALSE.
    logical                  :: multiInstance    = .FALSE.
    character                :: hgrid            = '0'
    integer                  :: nnests           = 1
    type (ESMF_Clock)        :: clock(1)
    type (ESMF_TimeInterval) :: stepTimer(1)
    type(ESMF_State)         :: NStateImp(1)
    type(ESMF_State)         :: NStateExp(1)
    logical                  :: lsm_forcings(1)  = .false.
    logical                  :: hasImports = .false.
    logical                  :: hasExports = .false.
  endtype

  type type_InternalState
    type(type_InternalStateStruct), pointer :: wrap
  end type

  type(ESMF_Grid)            :: wrfhydro_grid
  type(ESMF_Mesh)            :: wrfhydro_mesh
  type(ESMF_RouteHandle)     :: regrid_handle_nn_stod, regrid_handle_bl
  type(ESMF_RouteHandle)     :: regrid_handle_nn_dtos, regrid_handle_con

  !-----------------------------------------------------------------------------
  contains
  !-----------------------------------------------------------------------------

  subroutine SetServices(gcomp, rc)
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    integer                    :: stat
    type(type_InternalState)   :: is

    rc = ESMF_SUCCESS

    call ESMF_LogWrite("Entering WRF-Hydro SetServices", &
         ESMF_LOGMSG_INFO, rc=rc)

    ! allocate memory for this internal state and set it in the component
    allocate(is%wrap, stat=stat)
    if (ESMF_LogFoundAllocError(statusToCheck=stat, &
      msg='WRFHYDRO: Allocation of internal state memory failed.', &
      file=FILENAME, rcToReturn=rc)) return ! bail out
    call ESMF_UserCompSetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! the NUOPC model component will register the generic methods
    call NUOPC_CompDerive(gcomp, model_routine_SS, rc=rc)
    call check(rc, __LINE__, file)

    ! switching to IPD versions
    call ESMF_GridCompSetEntryPoint(gcomp, ESMF_METHOD_INITIALIZE, &
      userRoutine=InitializeP0, phase=0, rc=rc)
    call check(rc, __LINE__, file)

    ! set entry point for methods that require specific implementation
    call NUOPC_CompSetEntryPoint(gcomp, ESMF_METHOD_INITIALIZE, &
      phaseLabelList=(/"IPDv03p1"/), userRoutine=InitializeP1, rc=rc)
    call check(rc, __LINE__, file)

    call NUOPC_CompSetEntryPoint(gcomp, ESMF_METHOD_INITIALIZE, &
      phaseLabelList=(/"IPDv03p3"/), userRoutine=InitializeP3, rc=rc)
    call check(rc, __LINE__, file)

    ! attach specializing method(s)
    call NUOPC_CompSpecialize(gcomp, specLabel=model_label_DataInitialize, &
       specRoutine=DataInitialize, rc=rc)
    call check(rc, __LINE__, file)
    call NUOPC_CompSpecialize(gcomp, speclabel=model_label_SetClock, &
      specRoutine=SetClock, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_MethodRemove(gcomp, label=model_label_CheckImport, rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return  ! bail ou
    call NUOPC_CompSpecialize(gcomp, specLabel=model_label_CheckImport, &
       specRoutine=CheckImport, rc=rc)
    if (ESMF_STDERRORCHECK(rc)) return  ! bail ou
    call NUOPC_CompSpecialize(gcomp, speclabel=model_label_Advance, &
      specRoutine=ModelAdvance, rc=rc)
    call check(rc, __LINE__, file)
    call NUOPC_CompSpecialize(gcomp, specLabel=model_label_Finalize, &
      specRoutine=ModelFinalize, rc=rc)
    call check(rc, __LINE__, file)

  end subroutine

  !-----------------------------------------------------------------------------

  subroutine InitializeP0(gcomp, importState, exportState, clock, rc)
    type(ESMF_GridComp)   :: gcomp
    type(ESMF_State)      :: importState, exportState
    type(ESMF_Clock)      :: clock
    integer, intent(out)  :: rc

    ! local variables
    character(32)              :: cname
    character(*), parameter    :: rname="InitializeP0"
    integer                    :: verbosity, diagnostic
    character(len=64)          :: value
    type(type_InternalState)   :: is
    integer                    :: stat

    rc = ESMF_SUCCESS

    call ESMF_LogWrite("WRFH: entering Initializep0", ESMF_LOGMSG_INFO, rc=rc)
    ! crank up verbosity + flush every write
    if (cap_debug) then
       call ESMF_LogSet(logmsgList=ESMF_LOGMSG_ALL, trace=.false., &
            maxElements=1, flush=.true., &
            highResTimestampFlag=.true., rc=rc)
    end if


    ! Query component for name, verbosity, and diagnostic values
!    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
!      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
         defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! Switch to IPDv03 by filtering all other phaseMap entries
    call NUOPC_CompFilterPhaseMap(gcomp, ESMF_METHOD_INITIALIZE, &
      acceptStringList=(/"IPDv03p"/), rc=rc)
    call check(rc, __LINE__, file)

    call WRFHydro_AttributeGet(rc)
    call check(rc, __LINE__, file)

    ! change directory for multiple instances
    if (is%wrap%multiInstance) then
      if (btest(verbosity,16)) then
        call ESMF_LogWrite(trim(cname)//": Change working directory", &
          ESMF_LOGMSG_INFO)
      endif
      call WRFHYDRO_ESMF_ChDir(trim(cname),rc=rc)
      call check(rc, __LINE__, file)
    endif

    ! prepare diagnostics folder
    if (btest(diagnostic,16) .OR. is%wrap%writeRestart) then
      call ESMF_UtilIOMkDir(pathName=trim(is%wrap%dirOutput), &
        relaxedFlag=.true., rc=rc)
      call check(rc, __LINE__, file)
    endif
    call ESMF_LogWrite("WRFH: exiting Initializep0", ESMF_LOGMSG_INFO, rc=rc)
    contains ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    subroutine WRFHydro_AttributeGet(rc)
      integer, intent(out)  :: rc

      ! local variables
      logical                    :: configIsPresent
      type(ESMF_Config)          :: config
      type(NUOPC_FreeFormat)     :: attrFF
      character(32)              :: atName
      logical                    :: atPres
      character(32)              :: atVal
      character(ESMF_MAXSTR)     :: logMsg

      ! check gcomp for config
      call ESMF_GridCompGet(gcomp, configIsPresent=configIsPresent, rc=rc)
      call check(rc, __LINE__, file)

      if (configIsPresent) then
        ! read and ingest free format component attributes
        call ESMF_GridCompGet(gcomp, config=config, rc=rc)
        call check(rc, __LINE__, file)
        attrFF = NUOPC_FreeFormatCreate(config, &
          label=trim(cname)//"_attributes::", relaxedflag=.true., rc=rc)
        call check(rc, __LINE__, file)
        call NUOPC_CompAttributeIngest(gcomp, attrFF, addFlag=.true., rc=rc)
        call check(rc, __LINE__, file)
        call NUOPC_FreeFormatDestroy(attrFF, rc=rc)
        call check(rc, __LINE__, file)
      endif

      ! Realize all import fields
      atName="realize_all_import"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%realizeAllImport = (trim(atVal)=="TRUE")
      endif

      ! Realize all export fields
      atName="realize_all_export"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%realizeAllExport = (trim(atVal)=="TRUE")
      endif

      ! Determine hydro configuration filename
      atName="config_file"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%configFile = atVal
      endif

      ! Determine DAS configuration filename
      atName="das_config_file"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%dasConfigFile = atVal
      endif

      ! Time Step
      atName="time_step"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        read (atVal,*,iostat=stat) is%wrap%timeStepInt
        if (stat /= 0) then
          call ESMF_LogSetError(ESMF_FAILURE, &
            msg="Cannot convert "//trim(atVal)//" to integer.", &
            line=__LINE__,file=__FILE__,rcToReturn=rc)
          return  ! bail out
        endif
      endif

      ! Forcing Directory
      atName="forcings_directory"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%forcingDir = trim(atVal)
      endif

      ! Determine Domain ID
      atName="did"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%did = ESMF_UtilString2Int(atVal, rc=rc)
        call check(rc, __LINE__, file)
      endif

      ! Connect Nest to Nest
      atName="nest_to_nest"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%nestToNest = (trim(atVal)=="TRUE")
      endif

      ! import data memory type
      atName="field_memory_import"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%memr_import = atVal
      endif

      ! export data memory type
      atName="field_memory_export"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%memr_export = atVal
      endif

      ! import data initialization type
      atName="initialize_import"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%init_import = atVal
      endif

      ! backwards compatible setting (overrides initialize_import)
      atName="import_dependency"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        if (trim(atVal)=="TRUE") is%wrap%init_import = FILLV_DEPENDENCY
      endif

      ! export data initialization type
      atName="initialize_export"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%init_export = atVal
      endif

      ! backwards compatible setting (overrides initialize_export)
      atName="read_restart"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        if (trim(atVal)=="TRUE") is%wrap%init_export = FILLV_FILE
      endif

      ! Get check import
      atName="check_import"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%chck_import = atVal
      endif

      ! Get missing import handler
      atName="missing_import"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%misg_import = atVal
      endif

      ! Get reset import handler
      atName="reset_import"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%reset_import = (trim(atVal)=="TRUE")
      endif

      ! Get component output directory
      atName="output_directory"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%dirOutput = trim(atVal)
      endif

      ! Get component input directory
      atName="input_directory"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%dirInput = trim(atVal)
      endif

      ! Write cap restart state
      atName="write_restart"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%writeRestart = (trim(atVal)=="TRUE")
      endif

      ! Determine Import Dependency
      atName="multi_instance_hyd"
      call NUOPC_CompAttributeGet(gcomp, name=atName, isPresent=atPres, rc=rc)
      call check(rc, __LINE__, file)
      if (atPres) then
        call NUOPC_CompAttributeGet(gcomp, name=atName, value=atVal, rc=rc)
        call check(rc, __LINE__, file)
        atVal = ESMF_UtilStringUpperCase(atVal, rc=rc)
        call check(rc, __LINE__, file)
        is%wrap%multiInstance = (trim(atVal)=="TRUE")
      endif

      ! if (btest(verbosity,16)) then
      if (.true.) then
        call ESMF_LogWrite(trim(cname)//": Settings",ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,I0))") trim(cname)//": ", &
          "Verbosity              = ",verbosity
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,I0))") trim(cname)//": ", &
          "Diagnostic             = ",diagnostic
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,L1))") trim(cname)//": ", &
          "Realze All Imports     = ",is%wrap%realizeAllImport
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,L1))") trim(cname)//": ", &
          "Realze All Exports     = ",is%wrap%realizeAllExport
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Config File            = ",trim(is%wrap%configFile)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "DAS Config File        = ",trim(is%wrap%dasConfigFile)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,I0))") trim(cname)//": ", &
          "Time Step Config       = ",is%wrap%timeStepInt
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Forcing Directory      = ",trim(is%wrap%forcingDir)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,I0))") trim(cname)//": ", &
          "Domain ID              = ",is%wrap%did
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,L1))") trim(cname)//": ", &
          "Nest To Nest           = ",is%wrap%nestToNest
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        atVal = is%wrap%memr_import
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Field Memory Import    = ",trim(atVal)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        atVal = is%wrap%memr_export
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Field Memory Export    = ",trim(atVal)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        atVal = is%wrap%init_import
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Initialize Import      = ",trim(atVal)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        atVal = is%wrap%init_export
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Initialize Export      = ",trim(atVal)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        atVal = is%wrap%chck_import
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Check Imports          = ",trim(atVal)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        atVal = is%wrap%misg_import
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Missing Imports        = ",trim(atVal)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,L1))") trim(cname)//': ', &
          "Reset Import           = ",is%wrap%reset_import
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Output Directory       = ",trim(is%wrap%dirOutput)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,A))") trim(cname)//": ", &
          "Input Directory        = ",trim(is%wrap%dirInput)
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,L1))") trim(cname)//': ', &
          "Write Restart          = ",is%wrap%writeRestart
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
        write (logMsg, "(A,(A,L1))") trim(cname)//': ', &
          "Multiple Instances     = ",is%wrap%multiInstance
        call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
      endif
    end subroutine

  end subroutine

  !-----------------------------------------------------------------------------

  subroutine InitializeP1(gcomp, importState, exportState, clock, rc)
    type(ESMF_GridComp)  :: gcomp
    type(ESMF_State)     :: importState, exportState
    type(ESMF_Clock)     :: clock
    integer, intent(out) :: rc

    ! local variables
    character(32)               :: cname
    character(*), parameter     :: rname="InitializeP1"
    integer                     :: verbosity, diagnostic
    character(len=64)           :: value
    type(type_InternalState)    :: is
    type(ESMF_VM)               :: vm
    integer                     :: fIndex
    character(len=9)            :: nStr
    integer :: rank, np, comm, ierr

    type(ESMF_Grid)            :: wrfhydro_grid_p1
    logical :: geo_file_exists
    integer :: create_fullres(1)

    rc = ESMF_SUCCESS


    ! call ESMF_LogWrite("WRFH: entering Initializep1", ESMF_LOGMSG_INFO, rc=rc)
    call printa("WRFH: entering Initializep1")

    ! Query component for name, verbosity, and diagnostic values
    ! call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
    !   diagnostic=diagnostic, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)


    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_VMGet(vm, petCount=np, localPet=rank, mpiCommunicator=comm, &
         rc=rc)
    call check(rc, __LINE__, file)

    call ensure_regrid_scrip_files(vm, rc)
    call check(rc, __LINE__, file)

    ! print *, rank, ": nx=", nx, "ny=",ny
    ! print *, rank, ": np=", np
    ! print *, rank, ": did =", is%wrap%did

    ! All PETs must take the same branch before entering collective regridding.
    create_fullres = 0
    if (rank == 0) then
       inquire(file=full_resolution_file, exist=geo_file_exists)
       if (.not. geo_file_exists) create_fullres = 1
    end if
    call ESMF_VMBroadcast(vm, create_fullres, count=1, rootPet=0, rc=rc)
    call check(rc, __LINE__, file)
    if (create_fullres(1) == 1) then
       print *, rank, "entering wrfhydro grid create, mesh regrid section"
       wrfhydro_mesh = wrfhydro_open_mesh(vm, rc)
       call check(rc, __LINE__, file)

       ! wrfhydro_grid_p1 = wrfhydro_GridCreate(is%wrap%did, rc=rc)
       wrfhydro_grid_p1 = wrfhydro_grid_create_from_fulldom(rc=rc)
       call check(rc, __LINE__, file)
       call ESMF_GridValidate(wrfhydro_grid_p1, rc=rc)
       call check(rc, __LINE__, file)

       regrid_handle_bl = wrfhydro_regrid_mesh( &
            wrfhydro_grid_p1, &
            wrfhydro_mesh, &
            ESMF_REGRIDMETHOD_BILINEAR, &
            is%wrap%did, &
            is%wrap%NStateImp(1), &
            vm, rc)
       call check(rc, __LINE__, file)

       regrid_handle_nn_stod = wrfhydro_regrid_mesh( &
            wrfhydro_grid_p1, &
            wrfhydro_mesh, &
            ESMF_REGRIDMETHOD_NEAREST_STOD, &
            is%wrap%did, &
            is%wrap%NStateImp(1), &
            vm, rc)
       call check(rc, __LINE__, file)

       regrid_handle_nn_dtos = wrfhydro_regrid_mesh( &
            wrfhydro_grid_p1, &
            wrfhydro_mesh, &
            ESMF_REGRIDMETHOD_NEAREST_DTOS, &
            is%wrap%did, &
            is%wrap%NStateImp(1), &
            vm, rc)
       call check(rc, __LINE__, file)

       regrid_handle_con = wrfhydro_regrid_mesh( &
            wrfhydro_grid_p1, &
            wrfhydro_mesh, &
            ESMF_REGRIDMETHOD_CONSERVE, &
            is%wrap%did, &
            is%wrap%NStateImp(1), &
            vm, rc)
       call check(rc, __LINE__, file)

       ! write to hydro.fullres.nc
       call wrfhydro_write_full_resolution_file(wrfhydro_grid_p1, &
            wrfhydro_mesh, regrid_handle_con, regrid_handle_nn_stod, &
            regrid_handle_nn_dtos, vm)
       if (rank == 0) print *, "Created ", full_resolution_file
       stop "Full Resolution File Created, Restart Hydro With Any NP"
    else
       print *, trim(full_resolution_file), &
            " full resolution file exists, continuing"
    end if

    ! initialize wrfhydro
    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return ! bail out
    call wrfhydro_nuopc_ini(is%wrap%did,vm,clock,is%wrap%forcingDir,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return ! bail out
    ! SFCRUNOFF IS 0 AT THIS POINT

    ! get hgrid for domain id
    call WRFHYDRO_get_hgrid(is%wrap%did,is%wrap%hgrid,rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return ! bail out

    ! add namespace
    if(.NOT.is%wrap%nestToNest) then
      is%wrap%NStateImp(1) = importState
      is%wrap%NStateExp(1) = exportState
      call ESMF_LogWrite("WRFH: not nested export state", ESMF_LOGMSG_INFO, rc&
           &=rc)
    else
      write (nStr,"(I0)") is%wrap%did
      call NUOPC_AddNestedState(importState, &
        CplSet=trim(is%wrap%hgrid), &
        nestedStateName="NestedStateImp_N"//trim(nStr), &
        nestedState=is%wrap%NStateImp(1), rc=rc)
      call check(rc, __LINE__, file)
      call NUOPC_AddNestedState(exportState, &
        CplSet=trim(is%wrap%hgrid), &
        nestedStateName="NestedStateExp_N"//trim(nStr), &
        nestedState=is%wrap%NStateExp(1), rc=rc)
      call check(rc, __LINE__, file)
    endif

    call initialize_cap_fld_list()
    call field_dictionary_add(fieldList=cap_fld_list, rc=rc)
    call check(rc, __LINE__, file)

    !!
    !! advertise import and export fields
    !!
    call field_advertise(fieldList=cap_fld_list, &
      importState=is%wrap%NStateImp(1), &
      exportState=is%wrap%NStateExp(1), &
      rc=rc)
    call check(rc, __LINE__, file)

    if (btest(verbosity,16)) call field_advertise_log(cap_fld_list,cname,rc=rc)
    call field_advertise_log(cap_fld_list,cname,rc=rc)
    ! call ESMF_LogWrite("WRFH: exiting Initializep1: advertise", ESMF_LOGMSG_INFO, rc=rc)
    call printa("WRFH: exiting Initializep1: advertise")
    ! stop "looking at end of initializep1"
  end subroutine InitializeP1

  !-----------------------------------------------------------------------------

  subroutine InitializeP3(gcomp, importState, exportState, clock, rc)
    use module_mpp_land, only: HYDRO_COMM_WORLD
    type(ESMF_GridComp)         :: gcomp
    type(ESMF_State)            :: importState, exportState
    type(ESMF_Clock)            :: clock
    integer, intent(out)        :: rc

    ! local variables
    type(ESMF_VM)               :: vm
    character(32)              :: cname
    character(*), parameter    :: rname="InitializeP3"
    integer                    :: verbosity, diagnostic
    character(len=64)          :: value
    type(type_InternalState)   :: is
    type(ESMF_Grid)            :: wrfhydro_grid_l
    type(ESMF_Mesh)            :: wrfhydro_mesh
    type(ESMF_RouteHandle)     :: regrid_handle_l
    type(ESMF_Field)           :: field
    logical                    :: importConnected, exportConnected
    integer                    :: fIndex
    character(len=9)           :: nStr

    integer :: nvars
    type(ESMF_Mesh) :: mesh

    ! debugging variables
    integer :: rank, ncount, nelem, sdim, ierr

    rc = ESMF_SUCCESS

    call printa("WRFH: entering Initializep3: realize")
    call ESMF_LogWrite("WRFH: entering Initializep3: realize", ESMF_LOGMSG_INFO, rc=rc)

    ! Query component for name, verbosity, and diagnostic values
!    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
!      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    write (nStr,"(I0)") is%wrap%did

    ! ------  REMOVED THIS SECTION, DOESN"T GET USED?? ------
    ! call gluecode to create grid
    wrfhydro_grid_l = wrfhydro_GridCreate(is%wrap%did, rc=rc)
    call check(rc, __LINE__, file)

    wrfhydro_grid = wrfhydro_grid_l
    call ESMF_GridValidate(wrfhydro_grid, rc=rc)
    call check(rc, __LINE__, file)

    ! wrfhydro_grid = wrfhydro_GridCreate_tmp(is%wrap%did, &
    !      nx=204, ny=120, &
    !      lon0=-105.1205, lat0=39.83927, &
    !      dlon=0.003, dlat=.00001, &
    !      rc=rc)
    call check(rc, __LINE__, file)

    ! wrfhydro_mesh = wrfhydro_open_mesh(vm, rc)
    ! call check(rc, __LINE__, file)

    print *, "TODO: remove this regrid mesh??"
    ! removed it, handle doesn't get used here
    ! regrid_handle_l = wrfhydro_regrid_mesh( &
    !      wrfhydro_grid_l, &
    !      wrfhydro_mesh, &
    !      is%wrap%did, &
    !      is%wrap%NStateImp(1), &
    !      rc)
    if(ESMF_STDERRORCHECK(rc)) return
    ! stop "RIGHT HERE in WRFH Cap"
    ! ------------------- REMOVED TO HERE  ------------

    ! if (btest(verbosity,16)) then
    !   call WRFHYDRO_ESMF_LogGrid(WRFHYDRO_Grid, &
    !     trim(cname)//"_"//rname//"_D"//trim(nStr),rc=rc)
    !   call check(rc, __LINE__, file)
    ! endif

    ! ! Write grid to NetCDF file.
    ! if (btest(diagnostic,16)) then
    !   call WRFHYDRO_ESMF_GridWrite(WRFHYDRO_Grid, &
    !     trim(is%wrap%dirOutput)//"/diag_"//trim(cname)//"_"// &
    !     rname//'_grid_D'//trim(nStr)//".nc", rc=rc)
    !   call check(rc, __LINE__, file)
    ! endif

    ! THIS GET NOT IN CODE
    ! call NUOPC_ModelGet(gcomp, importState=importState, &
    !   exportState=exportState, rc=rc)
    ! call check(rc, __LINE__, file)
    ! ! STATES OBJECTS ARE NOT VALID HERE
    ! call ESMF_StateLog(importState, logMsgFlag=ESMF_LOGMSG_INFO, rc=rc)
    ! call check(rc, __LINE__, file)
    ! call ESMF_StateLog(exportState, logMsgFlag=ESMF_LOGMSG_INFO, rc=rc)
    ! call check(rc, __LINE__, file)
    ! stop "WRFH: in realize printing states"

    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return ! bail out
    call ESMF_VMGet(vm, localPet=rank, rc=rc)
    if(ESMF_STDERRORCHECK(rc)) return ! bail out

    mesh = wrfhydro_open_mesh(vm, rc)

    call ESMF_MeshGet(mesh, nodeCount=ncount, elementCount=nElem,&
         & rc=rc)
    call ESMF_MeshGet(mesh, spatialDim=sDim, rc=rc)
    call check(rc, __LINE__, file, is%wrap%did)
    if (rank == 0) then
       print *, rank, ": hydro : frontrange mesh ncount=", ncount, &
            "nelem=", nelem, "sdim=", sdim
    end if

    ! call field_realize(fieldList=cap_fld_list, &
    !   importState=is%wrap%NStateImp(1), &
    !   exportState=is%wrap%NStateExp(1), &
    !   grid=WRFHYDRO_grid, did=is%wrap%did, &
    !   realizeAllImport=is%wrap%realizeAllImport, &
    !   realizeAllExport=is%wrap%realizeAllExport, &
    !   memr_import=is%wrap%memr_import, &
    !   memr_export=is%wrap%memr_export, &
    !   rc=rc)
    call field_realize(fieldList=cap_fld_list, &
      importState=is%wrap%NStateImp(1), &
      exportState=is%wrap%NStateExp(1), &
      mesh=mesh, did=is%wrap%did, &
      realizeAllImport=is%wrap%realizeAllImport, &
      realizeAllExport=is%wrap%realizeAllExport, &
      memr_import=is%wrap%memr_import, &
      memr_export=is%wrap%memr_export, &
      rc=rc)
    call check(rc, __LINE__, file)

    is%wrap%lsm_forcings(1) = check_lsm_forcings(is%wrap%NStateImp(1),rc)
    call check(rc, __LINE__, file)

    if (btest(verbosity,16)) call field_realize_log(cap_fld_list,cname,rc=rc)
    if (btest(verbosity,16)) call LogMode()
    call ESMF_LogWrite("WRFH: exiting Initializep3: realize", &
         ESMF_LOGMSG_INFO, rc=rc)

    ! call ESMF_StateValidate(is%wrap%NStateImp(1), rc=rc)
    ! call check(rc, __LINE__, file)
    ! stop "HJI"
    ! call field_advertise_log(cap_fld_list,"HYDRO",rc=rc)


    ! print *, "trying to print export state"
    ! call ESMF_LogWrite("WRFH: checking export state", ESMF_LOGMSG_INFO, rc=rc)
    ! call check(rc, __LINE__, file)
    ! call ESMF_StateValidate(is%wrap%NStateExp(1), rc=rc)
    ! call check(rc, __LINE__, file)
    ! call ESMF_LogWrite("WRFH: printing export state", ESMF_LOGMSG_INFO, rc=rc)
    ! call check(rc, __LINE__, file)
    ! call ESMF_StateLog(is%wrap%NStateExp(1), logMsgFlag=ESMF_LOGMSG_INFO, rc=rc)
    ! call check(rc, __LINE__, file)
    ! call ESMF_LogWrite("WRFH:afterprintexport state", ESMF_LOGMSG_INFO, rc=rc)
    ! stop "TRYING TO LOOK AT WRFH EXPORT STATE"

    ! note if WRF-Hydro has export and imports
    call ESMF_StateGet(is%wrap%NStateExp(1), itemCount=nvars, rc=rc)
    call check(rc, __LINE__, file)
    if (nvars > 0) then
       is%wrap%hasExports = .true.
    end if

    call ESMF_StateGet(is%wrap%NStateImp(1), itemCount=nvars, rc=rc)
    call check(rc, __LINE__, file)
    if (nvars > 0) then
       is%wrap%hasImports = .true.
    end if


    contains ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    !---------------------------------------------------------------------------

    subroutine LogMode()
      ! local variables
      character(ESMF_MAXSTR)     :: logMsg
      character(len=64)          :: modeStr

      if(is%wrap%lsm_forcings(1)) then
        modeStr = "WRFHYDRO_Coupled"
      else
        modeStr = "WRFHYDRO_Offline"
      endif
      write (logMsg, "(A,(A,A))") trim(cname)//": ", &
        "Mode = ",trim(modeStr)
      call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)

    end subroutine LogMode

  end subroutine InitializeP3

  !-----------------------------------------------------------------------------

  subroutine DataInitialize(gcomp, rc)
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    character(32)                          :: cname
    character(*), parameter                :: rname="DataInitialize"
    integer                                :: verbosity, diagnostic
    character(len=64)                      :: value
    type(type_InternalState)               :: is
    type(ESMF_Clock)                       :: modelClock
    type(ESMF_Time)                        :: currTime
    type(ESMF_Time)                        :: invalidTime
    character(len=32)                      :: currTimeStr
    character(len=9)                       :: nStr
    logical                                :: importCurrent
    logical                                :: importUpdated
    logical                                :: exportUpdated
    character(len=32)                      :: initTypeStr
    logical                                :: mdlRestart
    integer                                :: stat

    type(ESMF_Time)                        :: nextTime
    type(ESMF_TimeInterval)                :: timeStep


    rc = ESMF_SUCCESS

    ! Query component for name, verbosity, and diagnostic values
!    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
!      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! query the Component for its clock
    call NUOPC_ModelGet(gcomp, modelClock=modelClock, rc=rc)
    call check(rc, __LINE__, file)

    ! set up invalid time (by convention)
    call ESMF_TimeSet(invalidTime, yy=99999999, mm=01, dd=01, &
      h=00, m=00, s=00, rc=rc)
    call check(rc, __LINE__, file)

    ! get the current time out of the clock
    call ESMF_ClockGet(modelClock, currTime=currTime, timeStep=timeStep, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_TimeGet(currTime, timeString=currTimeStr, rc=rc)
    call check(rc, __LINE__, file)
    ! calculate next timeStep
    nextTime = currTime + timeStep

    write (nStr,"(I0)") is%wrap%did

    ! initialize import state
    if (is%wrap%init_import .eq. FILLV_MISSING) then
      call state_fill_uniform(is%wrap%NStateImp(1), &
        fillValue=ESMF_MISSING_VALUE, rc=rc)
      if (ESMF_STDERRORCHECK(rc)) return
      call NUOPC_SetTimestamp(is%wrap%NStateImp(1), time=invalidTime, rc=rc)
      call check(rc, __LINE__, file)
      importUpdated = .TRUE.
    elseif (is%wrap%init_import .eq. FILLV_ZERO) then
      call state_fill_uniform(is%wrap%NStateImp(1), &
        fillValue=0.0_ESMF_KIND_R8, rc=rc)
      if (ESMF_STDERRORCHECK(rc)) return
      call NUOPC_SetTimestamp(is%wrap%NStateImp(1), time=invalidTime, rc=rc)
      call check(rc, __LINE__, file)
      importUpdated = .TRUE.
    elseif (is%wrap%init_import .eq. FILLV_DEPENDENCY) then
      importCurrent = NUOPC_IsAtTime(is%wrap%NStateImp(1), &
        time=currTime, rc=rc)
      call check(rc, __LINE__, file)
      if (importCurrent) then
        call ESMF_LogWrite( &
          trim(cname)//': '//rname//' Initialize-Data-Dependency SATISFIED!!! Nest='//trim(nStr), &
          ESMF_LOGMSG_INFO)
        importUpdated = .TRUE.
      else
        call ESMF_LogWrite( &
          trim(cname)//': '//rname//' Initialize-Data-Dependency NOT YET SATISFIED!!! Nest='//trim(nStr), &
          ESMF_LOGMSG_INFO)
        importUpdated = .FALSE.
      endif
    elseif (is%wrap%init_import .eq. FILLV_PRESCRIBE) then
      call state_fill_prescribe(is%wrap%NStateImp(1), &
        fieldList=cap_fld_list, rc=rc)
      if (ESMF_STDERRORCHECK(rc)) return
      importUpdated = .TRUE.
    elseif (is%wrap%init_import .eq. FILLV_FILE) then
      call state_fill_file(is%wrap%NStateImp(1), &
        filePrefix=trim(is%wrap%dirInput)//"/restart_"//trim(cname)// &
          "_imp_D"//trim(nStr)//"_"//trim(currTimeStr), rc=rc)
      if (ESMF_STDERRORCHECK(rc)) return
      call NUOPC_SetTimestamp(is%wrap%NStateImp(1), time=currTime, rc=rc)
      call check(rc, __LINE__, file)
      importUpdated = .TRUE.
    elseif (is%wrap%init_import .eq. FILLV_MODEL) then
      if (is%wrap%memr_import .eq. MEMORY_COPY) then
        call state_copy_frhyd(is%wrap%NStateImp(1), is%wrap%did, rc=rc)
        call check(rc, __LINE__, file)
      endif
      call WRFHYDRO_get_restart(is%wrap%did, restart=mdlRestart, rc=rc)
      call check(rc, __LINE__, file)
      if (mdlRestart) then
        call NUOPC_SetTimestamp(is%wrap%NStateImp(1), time=currTime, rc=rc)
        call check(rc, __LINE__, file)
      else
        call NUOPC_SetTimestamp(is%wrap%NStateImp(1), time=invalidTime, rc=rc)
        call check(rc, __LINE__, file)
      endif
      importUpdated = .TRUE.
    else
      initTypeStr = is%wrap%init_import
      call ESMF_LogSetError(ESMF_FAILURE, &
        msg="Import data initialize routine unknown "//trim(initTypeStr), &
        line=__LINE__,file=__FILE__,rcToReturn=rc)
      return  ! bail out
      importUpdated = .FALSE.
    endif

    ! initialize export state
    if (is%wrap%init_export .eq. FILLV_MISSING) then
       call printa("initialize export state FILLV_MISSING")
       call state_fill_uniform(is%wrap%NStateExp(1), &
            fillValue=ESMF_MISSING_VALUE, rc=rc)
       if (ESMF_STDERRORCHECK(rc)) return
       call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=invalidTime, rc=rc)
       call check(rc, __LINE__, file)
       exportUpdated = .TRUE.
    elseif (is%wrap%init_export .eq. FILLV_ZERO) then
       call printa("initialize export state FILLV_ZERO")
       call state_fill_uniform(is%wrap%NStateExp(1), &
            fillValue=0.0_ESMF_KIND_R8, rc=rc)
       if (ESMF_STDERRORCHECK(rc)) return
       call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=invalidTime, rc=rc)
       call check(rc, __LINE__, file)
       exportUpdated = .TRUE.
    elseif (is%wrap%init_export .eq. FILLV_PRESCRIBE) then
       call printa("initialize export state FILLV_PRESCRIBE")
       call state_fill_prescribe(is%wrap%NStateExp(1), &
            fieldList=cap_fld_list, rc=rc)
       if (ESMF_STDERRORCHECK(rc)) return
       exportUpdated = .TRUE.
    elseif (is%wrap%init_export .eq. FILLV_FILE) then
       call printa("initialize export state FILLV_FILE")
       call state_fill_file(is%wrap%NStateExp(1), &
            filePrefix=trim(is%wrap%dirInput)//"/restart_"//trim(cname)// &
            "_exp_D"//trim(nStr)//"_"//trim(currTimeStr), rc=rc)
       if (ESMF_STDERRORCHECK(rc)) return
       call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=currTime, rc=rc)
       call check(rc, __LINE__, file)
       exportUpdated = .TRUE.
    elseif (is%wrap%init_export .eq. FILLV_MODEL) then
       call printa("initialize export state FILLV_MODEL") ! THIS ONE
       if (is%wrap%memr_export .eq. MEMORY_COPY) then
          call state_copy_frhyd(is%wrap%NStateExp(1), is%wrap%did, rc=rc)
          call check(rc, __LINE__, file)
       endif
       call WRFHYDRO_get_restart(is%wrap%did, restart=mdlRestart, rc=rc)
       call check(rc, __LINE__, file)
       if (mdlRestart) then
          call printa("TIME STAMP CURR TIME")
          call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=currTime, rc=rc)
          call check(rc, __LINE__, file)
       else
          call printa("TIME STAMP INVALID TIME")
          call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=invalidTime, rc=rc)
          call check(rc, __LINE__, file)
       endif
       call printa("setting timestamp of export to current, maybe wrong")
       call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=currTime, rc=rc)
       ! call NUOPC_SetTimestamp(is%wrap%NStateExp(1), time=nextTime, rc=rc)
       call check(rc, __LINE__, file)
       ! error stop "debugging time"
       exportUpdated = .TRUE.
    else
       initTypeStr = is%wrap%init_export
       call ESMF_LogSetError(ESMF_FAILURE, &
            msg="Export data initialize routine unknown "//trim(initTypeStr), &
            line=__LINE__,file=__FILE__,rcToReturn=rc)
       return  ! bail out
       exportUpdated = .FALSE.
    endif

    ! set InitializeDataComplete Attribute to "true", indicating to the
    ! generic code that all inter-model data dependencies are satisfied
    if (importUpdated.AND.exportUpdated) then
      call NUOPC_CompAttributeSet(gcomp, name="InitializeDataComplete", value="true", rc=rc)
      call check(rc, __LINE__, file)
      ! Write initialization files
      if (btest(diagnostic,16)) then
        call NUOPC_Write(is%wrap%NStateImp(1), &
          fileNamePrefix=trim(is%wrap%dirOutput)//"/diag_"//trim(cname)//"_"// &
          rname//"_imp_D"//trim(nStr)//"_"//trim(currTimeStr)//"_", &
          overwrite=.true., status=ESMF_FILESTATUS_REPLACE, timeslice=1, rc=rc)
        call check(rc, __LINE__, file)
        call NUOPC_Write(is%wrap%NStateExp(1), &
          fileNamePrefix=trim(is%wrap%dirOutput)//"/diag_"//trim(cname)//"_"// &
          rname//"_exp_D"//trim(nStr)//"_"//trim(currTimeStr)//"_", &
          overwrite=.true., status=ESMF_FILESTATUS_REPLACE, timeslice=1, rc=rc)
        call check(rc, __LINE__, file)
      endif
    endif
  end subroutine

  !-----------------------------------------------------------------------------

  subroutine SetClock(gcomp, rc)
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    character(32)              :: cname
    character(*), parameter    :: rname="SetClock"
    integer                    :: verbosity, diagnostic
    character(len=64)          :: value
    type(type_InternalState)   :: is
    integer                    :: dt
    type(ESMF_Clock)           :: modelClock
    type(ESMF_TimeInterval)    :: timeStep

    type(ESMF_VM)               :: vm
    integer :: np, rank
    character(len=64) :: s

    rc = ESMF_SUCCESS
    call ESMF_LogWrite("WRFH: entering SetClock", ESMF_LOGMSG_INFO, rc=rc)
    ! Query component for name, verbosity, and diagnostic values
!    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
!      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, vm=vm, name=cname, rc=rc)
    call check(rc, __LINE__, file)

    call ESMF_VMGet(vm, petCount=np, localPet=rank, rc=rc)
    call check(rc, __LINE__, file)


    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! query the Component for its clock
    call NUOPC_ModelGet(gcomp, modelClock=modelClock, rc=rc)
    call check(rc, __LINE__, file)

    ! query the clock for its timestep
    call ESMF_ClockGet(modelClock, timeStep=timeStep, rc=rc)
    call check(rc, __LINE__, file)

    ! query the timestep for seconds
    call ESMF_TimeIntervalGet(timestep,s=dt,rc=rc)
    call check(rc, __LINE__, file)
    if (rank == 0) print *, "WRFH: dt = ", dt

    call ESMF_TimeIntervalGet(timeStep, timeString=s, rc=rc)
    call check(rc, __LINE__, file)
    if (rank == 0) print *, "WRFH: timestep = ", trim(s)

    ! is%wrap%timeStepInt = 60
    ! is%wrap%timeStepInt = 1
    ! print *, "WRFH: Manually setting timeStepInt"
    if (rank == 0) print *, "is%wrap%timeStepInt = ", is%wrap%timeStepInt
    ! s = "P0Y0M0DT0H1M0S"
    ! stop "INVESTIGATING TIME"
    ! override timestep
    if (is%wrap%timeStepInt /= 0) then
      call ESMF_TimeIntervalSet(timestep, &
        s=is%wrap%timeStepInt, rc=rc)
      call check(rc, __LINE__, file)
      call WRFHYDRO_set_timestep(is%wrap%did,real(is%wrap%timeStepInt),rc)
      call check(rc, __LINE__, file)
      call ESMF_ClockSet(modelClock, timeStep=timeStep, rc=rc)
      call check(rc, __LINE__, file)
    else
      call WRFHYDRO_set_timestep(is%wrap%did,real(dt),rc)
      call check(rc, __LINE__, file)
    endif

    call NUOPC_CompSetClock(gcomp, modelClock, timeStep, rc=rc)
    call check(rc, __LINE__, file)

    is%wrap%clock(1) = modelClock

    ! Reset Timers
    call ESMF_TimeIntervalSet(is%wrap%stepTimer(1), &
      s_r8=0._ESMF_KIND_R8, rc=rc)
    call check(rc, __LINE__, file)

    if (btest(verbosity,16)) call LogClock()

    call LogClock()
    call ESMF_LogWrite("WRFH: exiting SetClock", ESMF_LOGMSG_INFO, rc=rc)

    contains ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    subroutine LogClock()
      ! local variables
      character(ESMF_MAXSTR)     :: logMsg
      type(ESMF_Time)            :: currTime
      type(ESMF_TimeInterval)    :: timestep
      character(len=64)          :: currTimeStr
      character(len=64)          :: timestepStr

      if (ESMF_ClockIsCreated(is%wrap%clock(1))) then
        call ESMF_ClockGet(is%wrap%clock(1), &
          currTime=currTime,timeStep=timestep,rc=rc)
        call check(rc, __LINE__, file)
        call ESMF_TimeGet(currTime, &
          timeString=currTimeStr,rc=rc)
        call check(rc, __LINE__, file)
        call ESMF_TimeIntervalGet(timestep, &
          timeString=timestepStr,rc=rc)
        call check(rc, __LINE__, file)
      else
        currTimeStr = "(not_created)"
        timestepStr = "(not_created)"
      endif

      write (logMsg, "(A,(A,A))") trim(cname)//": ", &
        "Current Time = ",trim(currTimeStr)
      call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
      write (logMsg, "(A,(A,A))") trim(cname)//": ", &
        "Time Step    = ",trim(timestepStr)
      call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)

    end subroutine

  end subroutine

  !-----------------------------------------------------------------------------

subroutine CheckImport(gcomp, rc)
    type(ESMF_GridComp) :: gcomp
    integer,intent(out) :: rc

    ! local variables
    character(32)               :: cname
    character(*), parameter     :: rname="CheckImport"
    integer                     :: verbosity, diagnostic
    character(len=64)           :: value
    type(type_InternalState)    :: is
    integer                     :: nIndex
    character(len=10)           :: sStr
    type(ESMF_Clock)            :: modelClock
    type(ESMF_Time)             :: modelCurrTime
    logical                     :: allCurrTime

    rc = ESMF_SUCCESS

    ! Query component for name, verbosity, and diagnostic values
!    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
!      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! query the Component for its clock
    call NUOPC_ModelGet(gcomp, modelClock=modelClock, rc=rc)
    call check(rc, __LINE__, file)

    ! get the curr time out of the clock
    call ESMF_ClockGet(modelClock, currTime=modelCurrTime, rc=rc)
    call check(rc, __LINE__, file)

    ! check that Fields in the importState show correct timestamp

    allCurrTime = NUOPC_IsAtTime(is%wrap%NStateImp(1), modelCurrTime, rc=rc)
    call check(rc, __LINE__, file)
    if (.not.allCurrTime) then
      call ESMF_LogWrite(trim(cname)//": NUOPC INCOMPATIBILITY DETECTED: "// &
        "Import Fields not at correct time", &
        ESMF_LOGMSG_WARNING)
    endif

  end subroutine

  !-----------------------------------------------------------------------------

  subroutine ModelAdvance(gcomp, rc)
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    type(ESMF_VM)               :: vm
    character(32)               :: cname
    character(*), parameter     :: rname="ModelAdvance"
    integer                     :: verbosity, diagnostic
    character(len=64)           :: value
    type(type_InternalState)    :: is
    character(len=10)           :: sStr
    type(ESMF_Clock)            :: modelClock
    type(ESMF_State)            :: importState, exportState
    type(ESMF_Time)             :: currTime, advEndTime
    character(len=32)           :: currTimeStr, advEndTimeStr
    type(ESMF_TimeInterval)     :: timeStep
    character(len=9)            :: nStr
    character(len=16)           :: misgValTypeStr

    type(ESMF_Grid)            :: wrfhydro_grid_l

    ! infxsrt rescale using sfcheadrecv + surface_water_head_routing (see
    ! below). infxsrt and sfcheadrecv_buf both round-trip through MPAS's
    ! real, coarse, unstructured mesh -- the only grid MPAS has -- so on
    ! WRF-Hydro's fine/dummy grid (AGGFACTRT=1: dummy grid IS the routing
    ! grid) they each come out uniform within a given real-mesh-cell
    ! footprint: infxsrt is this cycle's Noah-MP total for that footprint,
    ! sfcheadrecv_buf is MPAS's echo of the footprint mean of WRF-Hydro's own
    ! surface_water_head_routing from last cycle (the value WRF-Hydro
    ! exported as sfchead, aggregated onto the real mesh, then broadcast
    ! back unchanged). The actual fine-grid heterogeneity lives only in
    ! surface_water_head_routing itself, which still holds its
    ! end-of-last-cycle value here (this cycle's disaggregateDomain/OV_RTNG
    ! haven't run yet). Applying the correction to infxsrt rather than
    ! surface_water_head_routing is what makes it stick: infxsrt persists
    ! unchanged across every internal WRF-Hydro timestep until the next
    ! NUOPC exchange, whereas surface_water_head_routing gets unconditionally
    ! rebuilt from infiltration_excess (itself derived from infxsrt) on every
    ! single call to OverlandRouting/OV_RTNG -- see the flat
    ! "surface_water_head_routing = infiltration_excess" overwrites in
    ! Noah_distr_routing_overland.F90.
    integer                    :: infxs_i, infxs_j
    integer                    :: infxs_ixxrt, infxs_jyyrt
    real(ESMF_KIND_R8)         :: infxs_share, infxs_carried, infxs_fresh
    real(ESMF_KIND_R8)         :: infxs_in_mean
    logical                    :: infxs_redist
    character(len=8)           :: infxs_env
    integer                    :: infxs_envlen, infxs_envstat
    ! sfcheadrecv_buf is a ponding depth in mm; below this, treat WRF-Hydro
    ! as having reported "dry" and fall back to raw infxsrt passthrough
    ! rather than dividing by a near-zero denominator. Same value/reasoning
    ! as mpas_fields.F90's retired sfchead_ratio_eps.
    real(ESMF_KIND_R8), parameter :: sfchead_ratio_eps = 1.0d-2

    rc = ESMF_SUCCESS
    infxs_in_mean = 0.0_ESMF_KIND_R8

    if (cap_debug) then
       call printa("entering advance")
    end if

    ! 0 here
    ! print *, "sfchead=",&
    !      rt_domain(1)%overland%control%surface_water_head_lsm(25:50,25:50)
    ! stop "SEARCHING FOR non-0"


    ! Query component for name, verbosity, and diagnostic values
!    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
!      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)

    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
      defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
      specialStringList=specialStringList, &
      specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! query the component for its clock, importState, and exportState
    call NUOPC_ModelGet(gcomp, &
      modelClock=modelClock, &
      importState=importState, &
      exportState=exportState, &
      rc=rc)
    call check(rc, __LINE__, file)

    ! query the clock for its current time and timestep
    call ESMF_ClockGet(modelClock, &
      currTime=currTime, timeStep=timeStep, rc=rc)
    call check(rc, __LINE__, file)
    advEndTime = currTime + timeStep
    call ESMF_TimeGet(currTime, timeString=currTimeStr, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_TimeGet(advEndTime, timeString=advEndTimeStr, rc=rc)
    call check(rc, __LINE__, file)

    write (nStr,"(I0)") is%wrap%did

    ! Write import files
    if (btest(diagnostic,16)) then
      call NUOPC_Write(is%wrap%NStateImp(1), &
        ! fileNamePrefix=trim(is%wrap%dirOutput)//"/diag_"//trim(cname)//"_"// &
        !   rname//"_imp_D"//trim(nStr)//"_"//trim(currTimeStr)//"_", &
        fileNamePrefix="HYD_OUTPUT/diag_"//trim(cname)//"_"// &
          rname//"_imp_D"//trim(nStr)//"_"//trim(currTimeStr)//"_", &
        overwrite=.true., status=ESMF_FILESTATUS_REPLACE, timeslice=1, rc=rc)
      call check(rc, __LINE__, file)
    endif
    ! calling NOUPC_Write didn't work
    ! print *, "check directory ",trim(is%wrap%dirOutput)
    ! stop "FOOBAR DEBUGGING"

    if (is%wrap%memr_import .eq. MEMORY_COPY) then
      call state_copy_tohyd(is%wrap%NStateImp(1), is%wrap%did, rc=rc)
      call check(rc, __LINE__, file)
    endif

    if (is%wrap%misg_import .eq. MISSINGVAL_FAIL) then
      call state_check_missing(is%wrap%NStateImp(1), did=is%wrap%did, rc=rc)
      call check(rc, __LINE__, file)
    elseif (is%wrap%misg_import .eq. MISSINGVAL_PRESCRIBE) then
      call state_prescribe_missing(is%wrap%NStateImp(1), did=is%wrap%did, &
        fieldList=cap_fld_list, rc=rc)
      call check(rc, __LINE__, file)
    elseif (is%wrap%misg_import .eq. MISSINGVAL_IGNORE) then
    ! DO NOTHING
    else
      misgValTypeStr = is%wrap%misg_import
      call ESMF_LogSetError(ESMF_FAILURE, &
        msg="Unknown missing value handler "//trim(misgValTypeStr), &
        line=__LINE__,file=__FILE__,rcToReturn=rc)
      return  ! bail out
    endif

    if (btest(diagnostic,16)) then
      call model_debug(is%wrap%NStateImp(1), did=is%wrap%did, &
        memflg=is%wrap%memr_import, &
        filePrefix=trim(is%wrap%dirOutput)//"/wrfhydro_"// &
          rname//"_imp_D"//trim(nStr)//"_"//trim(currTimeStr)//"_", rc=rc)
      call check(rc, __LINE__, file)
    endif

    is%wrap%stepTimer(1) = is%wrap%stepTimer(1) + timeStep

    call ESMF_ClockGet(is%wrap%clock(1),timeStep=timestep,rc=rc)
    call check(rc, __LINE__, file)

    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    call check(rc, __LINE__, file)
    wrfhydro_mesh = wrfhydro_open_mesh(vm, rc)

    if (is%wrap%hasImports) then
       ! THIS GRIDCREATE BROKE THINGS IN SERIAL !!
       wrfhydro_grid_l = wrfhydro_grid ! this works
       ! wrfhydro_grid_l = wrfhydro_GridCreate(is%wrap%did, rc=rc)
       !!! wrfhydro_grid_l = wrfhydro_GridRead(is%wrap%did, rc=rc)
       ! stop "THIS HYDRO GRID IS CREATED WRONG??"
       call ESMF_GridValidate(wrfhydro_grid_l, rc=rc)
       call check(rc, __LINE__, file)
       ! print *, "grid validated in advance"
       ! stop "GRID VALIDATED in advance"

       ! Working on the mesh
       call check(rc, __LINE__, file)
       ! not a function call
       ! call ESMF_MeshValidate(wrfhydro_mesh, rc=rc)

       if (cap_debug) then
          call ESMF_MeshWrite(wrfhydro_mesh, "wrfhydro_mesh", rc=rc)
          call check(rc, __LINE__, file)
       end if

       call regrid_import_mesh_to_grid(wrfhydro_grid_l, wrfhydro_mesh, &
            is%wrap%NStateImp(1), did=is%wrap%did, memflg=is%wrap%memr_import)
       ! print *, " -- this is where it was breaking in parallel, still? --"

       ! regrid_import_mesh_to_grid (above) regrids the MPAS soil-moisture
       ! ratio fields directly into the smcratioK_buf staging arrays (they are
       ! farray-bound to those buffers, not to smc itself, in
       ! field_create_grid). Apply the ratios to hydro's smc here.
       print *, "ADCHECK_Hydro: smcratio1_buf min/max/mean=", &
         minval(rt_domain(is%wrap%did)%smcratio1_buf), &
         maxval(rt_domain(is%wrap%did)%smcratio1_buf), &
         sum(rt_domain(is%wrap%did)%smcratio1_buf)/size(rt_domain(is%wrap%did)%smcratio1_buf)
       print *, "ADCHECK_Hydro: smc1_pre min/max/mean=", &
         minval(rt_domain(is%wrap%did)%smc(:,:,1)), &
         maxval(rt_domain(is%wrap%did)%smc(:,:,1)), &
         sum(rt_domain(is%wrap%did)%smc(:,:,1))/size(rt_domain(is%wrap%did)%smc(:,:,1))

       rt_domain(is%wrap%did)%smc(:,:,1) = rt_domain(is%wrap%did)%smc(:,:,1) * &
         rt_domain(is%wrap%did)%smcratio1_buf
       rt_domain(is%wrap%did)%smc(:,:,2) = rt_domain(is%wrap%did)%smc(:,:,2) * &
         rt_domain(is%wrap%did)%smcratio2_buf
       rt_domain(is%wrap%did)%smc(:,:,3) = rt_domain(is%wrap%did)%smc(:,:,3) * &
         rt_domain(is%wrap%did)%smcratio3_buf
       rt_domain(is%wrap%did)%smc(:,:,4) = rt_domain(is%wrap%did)%smc(:,:,4) * &
         rt_domain(is%wrap%did)%smcratio4_buf

       print *, "ADCHECK_Hydro: smc1_post min/max/mean=", &
         minval(rt_domain(is%wrap%did)%smc(:,:,1)), &
         maxval(rt_domain(is%wrap%did)%smc(:,:,1)), &
         sum(rt_domain(is%wrap%did)%smc(:,:,1))/size(rt_domain(is%wrap%did)%smc(:,:,1))

       ! Same pattern for sh2o: regrid_import_mesh_to_grid regrids the MPAS
       ! sh2o ratio fields into the sh2oratioK_buf staging arrays; apply the
       ! ratios to hydro's sh2ox here.
       print *, "ADCHECK_Hydro: sh2oratio1_buf min/max/mean=", &
         minval(rt_domain(is%wrap%did)%sh2oratio1_buf), &
         maxval(rt_domain(is%wrap%did)%sh2oratio1_buf), &
         sum(rt_domain(is%wrap%did)%sh2oratio1_buf)/size(rt_domain(is%wrap%did)%sh2oratio1_buf)
       print *, "ADCHECK_Hydro: sh2ox1_pre min/max/mean=", &
         minval(rt_domain(is%wrap%did)%sh2ox(:,:,1)), &
         maxval(rt_domain(is%wrap%did)%sh2ox(:,:,1)), &
         sum(rt_domain(is%wrap%did)%sh2ox(:,:,1))/size(rt_domain(is%wrap%did)%sh2ox(:,:,1))

       rt_domain(is%wrap%did)%sh2ox(:,:,1) = rt_domain(is%wrap%did)%sh2ox(:,:,1) * &
         rt_domain(is%wrap%did)%sh2oratio1_buf
       rt_domain(is%wrap%did)%sh2ox(:,:,2) = rt_domain(is%wrap%did)%sh2ox(:,:,2) * &
         rt_domain(is%wrap%did)%sh2oratio2_buf
       rt_domain(is%wrap%did)%sh2ox(:,:,3) = rt_domain(is%wrap%did)%sh2ox(:,:,3) * &
         rt_domain(is%wrap%did)%sh2oratio3_buf
       rt_domain(is%wrap%did)%sh2ox(:,:,4) = rt_domain(is%wrap%did)%sh2ox(:,:,4) * &
         rt_domain(is%wrap%did)%sh2oratio4_buf

       print *, "ADCHECK_Hydro: sh2ox1_post min/max/mean=", &
         minval(rt_domain(is%wrap%did)%sh2ox(:,:,1)), &
         maxval(rt_domain(is%wrap%did)%sh2ox(:,:,1)), &
         sum(rt_domain(is%wrap%did)%sh2ox(:,:,1))/size(rt_domain(is%wrap%did)%sh2ox(:,:,1))

       ! sfcheadrecv_buf carries MPAS's round-tripped echo of the sfchead
       ! value WRF-Hydro reported back this cycle -- an ordinary depth (mm),
       ! seeded/blended at 0.0, never a sentinel (see field declaration in
       ! WRFHydro_NUOPC_Fields.F90 for why that distinction matters). Where
       ! it exceeds sfchead_ratio_eps, redistribute this cycle's
       ! (footprint-uniform) infxsrt according to WRF-Hydro's own known
       ! fine-grid ponding pattern from last cycle:
       !   relative_share = surface_water_head_routing / sfcheadrecv_buf
       !   infxsrt_new    = infxsrt * relative_share
       ! sfcheadrecv_buf approximates the footprint mean of
       ! surface_water_head_routing (that is literally what the export/
       ! aggregate regrid computed), so the footprint average of infxsrt_new
       ! comes back out to infxsrt exactly -- mass-conserving -- while
       ! putting more of the new water where WRF-Hydro's own routing had it
       ! pooling last cycle and less where it didn't. infxsrt and
       ! sfcheadrecv_buf live on the LSM/dummy grid (IX,JX), which under
       ! AGGFACTRT=1 is index-for-index the same grid as the routing grid
       ! (IXRT,JXRT) surface_water_head_routing lives on -- a direct
       ! one-to-one index map (with the same MPP_LAND offset
       ! disaggregateDomain uses), not a block broadcast. Applying the
       ! correction to infxsrt rather than surface_water_head_routing is
       ! what makes it stick: infxsrt persists unchanged across every
       ! internal WRF-Hydro timestep until the next NUOPC exchange, whereas
       ! surface_water_head_routing gets unconditionally rebuilt from
       ! infiltration_excess (itself derived from infxsrt) on every single
       ! call to OverlandRouting/OV_RTNG -- see the flat
       ! "surface_water_head_routing = infiltration_excess" overwrites in
       ! Noah_distr_routing_overland.F90. Where sfcheadrecv_buf is at/near
       ! zero (this footprint was dry entering this cycle, nothing to
       ! redistribute against), leave infxsrt untouched: it flows through
       ! disaggregateDomain as new inflow, exactly as it always has.
       print *, "ADCHECK_Hydro: sfcheadrecv_buf min/max/mean=", &
         minval(rt_domain(is%wrap%did)%sfcheadrecv_buf), &
         maxval(rt_domain(is%wrap%did)%sfcheadrecv_buf), &
         sum(rt_domain(is%wrap%did)%sfcheadrecv_buf)/size(rt_domain(is%wrap%did)%sfcheadrecv_buf)
       print *, "ADCHECK_Hydro: sfcheadrecv_buf ratio-applied/fallback counts=", &
         count(rt_domain(is%wrap%did)%sfcheadrecv_buf > sfchead_ratio_eps), &
         count(rt_domain(is%wrap%did)%sfcheadrecv_buf <= sfchead_ratio_eps)
       print *, "ADCHECK_Hydro: infxsrt_pre min/max/mean=", &
         minval(rt_domain(is%wrap%did)%infxsrt), &
         maxval(rt_domain(is%wrap%did)%infxsrt), &
         sum(rt_domain(is%wrap%did)%infxsrt)/size(rt_domain(is%wrap%did)%infxsrt)

       ! Set INFXS_REDIST=0 in the environment to skip the redistribution
       ! entirely (raw infxsrt passthrough) for an A/B comparison.
       infxs_redist = .true.
       call get_environment_variable("INFXS_REDIST", infxs_env, &
            length=infxs_envlen, status=infxs_envstat)
       if (infxs_envstat == 0 .and. infxs_envlen > 0) then
          if (infxs_env(1:1) == "0") infxs_redist = .false.
       end if

       ! infxsrt (from Noah-MP) mixes two things: ponding WRF-Hydro returned
       ! last cycle that Noah-MP did not infiltrate ("carried"), and water
       ! newly generated this cycle from rain/melt ("fresh"). Only the
       ! carried part should follow WRF-Hydro's ponding pattern; a
       ! multiplicative share cannot create water where a cell had none, and
       ! multiplies new rain by the share of whichever cell it lands on.
       ! Noah-MP cannot return more of last cycle's ponding than it was
       ! given, so split:
       !   carried = min(infxsrt, sfcheadrecv)   (0 where sfcheadrecv <= eps)
       !   fresh   = infxsrt - carried           (added uniformly, unscaled)
       !   infxsrt_new = carried * (surface_water_head_routing/sfcheadrecv)
       !                 + fresh
       ! The footprint mean of the share is 1, so the footprint mean of
       ! infxsrt_new is still infxsrt.
       if (infxs_redist) then
       do infxs_j = 1, rt_domain(is%wrap%did)%jx
          do infxs_i = 1, rt_domain(is%wrap%did)%ix
             if (rt_domain(is%wrap%did)%sfcheadrecv_buf(infxs_i,infxs_j) &
                  > sfchead_ratio_eps) then
                infxs_ixxrt = infxs_i*nlst(is%wrap%did)%AGGFACTRT
                infxs_jyyrt = infxs_j*nlst(is%wrap%did)%AGGFACTRT
#ifdef MPP_LAND
                if (left_id.ge.0) infxs_ixxrt = infxs_ixxrt + 1
                if (down_id.ge.0) infxs_jyyrt = infxs_jyyrt + 1
#endif
                infxs_share = &
                     rt_domain(is%wrap%did)%overland%control%surface_water_head_routing( &
                       infxs_ixxrt,infxs_jyyrt) / &
                     rt_domain(is%wrap%did)%sfcheadrecv_buf(infxs_i,infxs_j)
                infxs_carried = min( &
                     rt_domain(is%wrap%did)%infxsrt(infxs_i,infxs_j), &
                     rt_domain(is%wrap%did)%sfcheadrecv_buf(infxs_i,infxs_j))
                infxs_fresh = &
                     rt_domain(is%wrap%did)%infxsrt(infxs_i,infxs_j) - infxs_carried
                rt_domain(is%wrap%did)%infxsrt(infxs_i,infxs_j) = &
                     infxs_carried * infxs_share + infxs_fresh
             end if
          end do
       end do
       end if
       print *, "ADCHECK_Hydro: infxsrt_post min/max/mean=", &
         minval(rt_domain(is%wrap%did)%infxsrt), &
         maxval(rt_domain(is%wrap%did)%infxsrt), &
         sum(rt_domain(is%wrap%did)%infxsrt)/size(rt_domain(is%wrap%did)%infxsrt)
       infxs_in_mean = &
         sum(rt_domain(is%wrap%did)%infxsrt)/size(rt_domain(is%wrap%did)%infxsrt)
    end if

    ! it is zero here, good!
    ! print *, "sfchead=",&
    !      rt_domain(1)%overland%control%surface_water_head_lsm(25:50,25:50)
    ! stop "IT IS non-0 here??, FIX!"


    do while (is%wrap%stepTimer(1) >= timestep)
      ! call wrfhydro advance
      if (btest(verbosity,16)) then
        call LogAdvance(nIndex=1,nStr=nStr)
      endif
      call wrfhydro_nuopc_run(is%wrap%did,is%wrap%lsm_forcings(1), &
        is%wrap%clock(1),is%wrap%NStateImp(1),is%wrap%NStateExp(1),rc)
      if(ESMF_STDERRORCHECK(rc)) return ! bail out
      call ESMF_ClockAdvance(is%wrap%clock(1),rc=rc)
        call check(rc, __LINE__, file)
      is%wrap%stepTimer(1) = &
           is%wrap%stepTimer(1) - timestep
    end do
    ! Per-cycle hydro-side water budget (domain-mean mm): water entering
    ! routing (infxsrt after redistribution) vs. water leaving as ponding
    ! returned to Noah-MP (surface_water_head_lsm) and as channel inflow this
    ! step. residual = in - head_out - chan_out should be ~0 (plus small
    ! subsurface/lake terms); a persistent positive residual means water is
    ! being lost, negative means it is being created inside WRF-Hydro.
    print *, "ADCHECK_Hydro: budget in/head_out/chan_out/residual=", &
      infxs_in_mean, &
      sum(rt_domain(is%wrap%did)%overland%control%surface_water_head_lsm) / &
        size(rt_domain(is%wrap%did)%overland%control%surface_water_head_lsm), &
      sum(rt_domain(is%wrap%did)%QSTRMVOLRT_TS) / &
        size(rt_domain(is%wrap%did)%QSTRMVOLRT_TS), &
      infxs_in_mean - &
      sum(rt_domain(is%wrap%did)%overland%control%surface_water_head_lsm) / &
        size(rt_domain(is%wrap%did)%overland%control%surface_water_head_lsm) - &
      sum(rt_domain(is%wrap%did)%QSTRMVOLRT_TS) / &
        size(rt_domain(is%wrap%did)%QSTRMVOLRT_TS)
      ! it is non-zero here, big
      ! print *, "sfchead=",&
      !    rt_domain(1)%overland%control%surface_water_head_lsm(25:50,25:50)
      ! stop "IT IS non-0 here??, but how big?!"

    if (is%wrap%memr_export .eq. MEMORY_COPY) then
      call state_copy_frhyd(is%wrap%NStateExp(1), is%wrap%did, rc=rc)
      call check(rc, __LINE__, file)
      print *, "POST CALL TO STATE_COPY_FRHYD"
    endif


    ! call print_wrap(is%wrap)

    if (cap_debug) then
       call ESMF_StateLog(is%wrap%NStateExp(1), logMsgFlag=ESMF_LOGMSG_INFO, rc=rc)
    end if

    if (is%wrap%hasExports) then
       call ESMF_GridValidate(wrfhydro_grid_l, rc=rc)
       call check(rc, __LINE__, file)

       call regrid_export_grid_to_mesh(wrfhydro_grid_l, wrfhydro_mesh, &
            is%wrap%NStateExp(1), is%wrap%NStateImp(1), &
            did=is%wrap%did, memflg=is%wrap%memr_export)
    end if

    ! this is where it is breaking now

    if (is%wrap%reset_import) then
      if ((is%wrap%memr_import .eq. MEMORY_POINTER) .AND. &
          (is%wrap%memr_export .eq. MEMORY_POINTER)) then
        call ESMF_LogSetError(ESMF_FAILURE, &
          msg="Cannot reset import field if pointer is shared with export.", &
          line=__LINE__,file=__FILE__,rcToReturn=rc)
        return  ! bail out
      else
        call state_fill_uniform(is%wrap%NStateImp(1), &
          fillValue=ESMF_MISSING_VALUE, rc=rc)
        if (ESMF_STDERRORCHECK(rc)) return
      endif
    endif

    ! Write export files
    if (btest(diagnostic,16)) then
       call NUOPC_Write(is%wrap%NStateExp(1), &
            fileNamePrefix=trim(is%wrap%dirOutput)//"/diag_"//trim(cname)//"_"// &
            rname//"_exp_D"//trim(nStr)//"_"//trim(advEndTimeStr)//"_", &
            overwrite=.true., status=ESMF_FILESTATUS_REPLACE, timeslice=1, rc=rc)
       call check(rc, __LINE__, file)
    endif

    if (cap_debug) then
       call ESMF_LogWrite("WRFH: exiting Advance", ESMF_LOGMSG_INFO, rc=rc)
    end if

    ! print *, "sfchead=",&
    !      rt_domain(1)%overland%control%surface_water_head_lsm(45:50,45:50)
    ! stop "IT IS non-0 here, FIX!"


    contains ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

    subroutine LogAdvance(nIndex,nStr)
      integer                    :: nIndex
      character(len=9)           :: nStr
      ! local variables
      character(ESMF_MAXSTR)     :: logMsg
      character(len=32)          :: nModeStr
      type(ESMF_Time)            :: nestCurrTime
      type(ESMF_TimeInterval)    :: nestTimestep
      character(len=32)          :: nCurrTimeStr
      character(len=32)          :: nTimeStepStr

      call ESMF_LogWrite(trim(cname)//': '//rname//&
        ' Advancing Nest='//trim(nStr),ESMF_LOGMSG_INFO)

      if (is%wrap%lsm_forcings(nIndex)) then
        nModeStr = "WRFHYDRO_Coupled"
      else
        nModeStr = "WRFHYDRO_Offline"
      endif

      write (logMsg, "(A,(A,A,A),(A,A))") trim(cname)//': ', &
        'Nest(',trim(nStr),') ', &
        'Mode = ',trim(nModeStr)
      call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)

      if (ESMF_ClockIsCreated(is%wrap%clock(nIndex))) then
        call ESMF_ClockGet(is%wrap%clock(nIndex), &
          currTime=nestCurrTime,timeStep=nestTimestep,rc=rc)
        call check(rc, __LINE__, file)
        call ESMF_TimeGet(nestCurrTime, &
          timeString=nCurrTimeStr,rc=rc)
        call check(rc, __LINE__, file)
        call ESMF_TimeIntervalGet(nestTimestep, &
          timeString=nTimeStepStr,rc=rc)
        call check(rc, __LINE__, file)
      else
        nCurrTimeStr = "(not_created)"
        nTimestepStr = "(not_created)"
      endif
      write (logMsg, "(A,(A,A,A),(A,A))") trim(cname)//": ", &
        "Nest(",trim(nStr),") ", &
        "Current Time = ",trim(nCurrTimeStr)
      call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)
      write (logMsg, "(A,(A,A,A),(A,A))") trim(cname)//": ", &
        "Nest(",trim(nStr),") ", &
        "Time Step    = ",trim(nTimestepStr)
      call ESMF_LogWrite(trim(logMsg),ESMF_LOGMSG_INFO)

    end subroutine LogAdvance

  end subroutine ModelAdvance

  !-----------------------------------------------------------------------------

  subroutine ModelFinalize(gcomp,rc)
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! Local Variables
    character(32)              :: cname
    character(*), parameter    :: rname="ModelFinalize"
    integer                    :: verbosity, diagnostic
    character(len=64)          :: value
    type(type_InternalState)   :: is
    integer                    :: stat
    type(ESMF_Clock)           :: modelClock
    type(ESMF_Time)            :: currTime
    character(len=32)          :: currTimeStr
    character(len=9)           :: nStr

    rc = ESMF_SUCCESS

    ! Query component for name, verbosity, and diagnostic values
    !    call NUOPC_CompGet(gcomp, name=name, verbosity=verbosity, &
    !      diagnostic=diagnostic, rc=rc)
    call ESMF_GridCompGet(gcomp, name=cname, rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Diagnostic", value=value, &
         defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    diagnostic = ESMF_UtilString2Int(value, &
         specialStringList=specialStringList, &
         specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)
    call ESMF_AttributeGet(gcomp, name="Verbosity", value=value, &
         defaultValue="0", convention="NUOPC", purpose="Instance", rc=rc)
    call check(rc, __LINE__, file)
    verbosity = ESMF_UtilString2Int(value, &
         specialStringList=specialStringList, &
         specialValueList=(/0,65535,65536,131071/), rc=rc)
    call check(rc, __LINE__, file)

    ! query Component for its internal State
    nullify(is%wrap)
    call ESMF_UserCompGetInternalState(gcomp, label_InternalState, is, rc)
    call check(rc, __LINE__, file)

    ! query the Component for its clock
    call NUOPC_ModelGet(gcomp, modelClock=modelClock, rc=rc)
    call check(rc, __LINE__, file)

    call ESMF_ClockGet(modelClock, currTime=currTime, rc=rc)
    call check(rc, __LINE__, file)

    call ESMF_TimeGet(currTime, timeString=currTimeStr, rc=rc)
    call check(rc, __LINE__, file)

    write (nStr,"(I0)") is%wrap%did

    ! Write export file
    if (is%wrap%writeRestart) then
       call NUOPC_Write(is%wrap%NStateExp(1), &
            fileNamePrefix=trim(is%wrap%dirOutput)//"/restart_"//trim(cname)// &
            "_exp_D"//trim(nStr)//"_"//trim(currTimeStr)//"_", &
            overwrite=.true., status=ESMF_FILESTATUS_REPLACE, timeslice=1, rc=rc)
       call check(rc, __LINE__, file)
    endif

    call wrfhydro_nuopc_fin(is%wrap%did,rc)
    call check(rc, __LINE__, file)

    deallocate(is%wrap, stat=stat)
    if (ESMF_LogFoundDeallocError(statusToCheck=stat, &
         msg='WRFHYDRO: Deallocation of internal state memory failed.', &
         file=FILENAME,rcToReturn=rc)) return ! bail out

  end subroutine ModelFinalize
  !-----------------------------------------------------------------------------

  subroutine print_wrap(wrap)
    type(type_InternalStateStruct), intent(in) :: wrap
    integer :: rc
    print *, "=========================================="
    print *, "realizeAllImport = ", wrap%realizeAllImport
    print *, "realizeAllExport = ", wrap%realizeAllExport
    print *, "configFile = ", wrap%configFile
    print *, "dasConfigFile = ", wrap%dasConfigFile
    print *, "timeStepInt = ", wrap%timeStepInt
    print *, "forcingDir = ", wrap%forcingDir
    print *, "did = ", wrap%did
    print *, "nestToNest = ", wrap%nestToNest
    ! print *, "memr_import = ", wrap%memr_import
    ! print *, "memr_export = ", wrap%memr_export
    ! print *, "init_import = ", wrap%init_import
    ! print *, "init_export = ", wrap%init_export
    ! print *, "chck_import = ", wrap%chck_import
    ! print *, "misg_import = ", wrap%misg_import
    print *, "reset_import = ", wrap%reset_import
    print *, "dirOutput = ", wrap%dirOutput
    print *, "dirInput = ", wrap%dirInput
    print *, "writeRestart = ", wrap%writeRestart
    print *, "multiInstance = ", wrap%multiInstance
    print *, "hgrid = ", wrap%hgrid
    print *, "nnests = ", wrap%nnests
    ! print *, "clock(1) = ", wrap%clock(1)
    ! print *, "stepTimer(1) = ", wrap%stepTimer(1)
    ! print *, "NStateImp(1) = check LOG"
    call ESMF_StatePrint(wrap%NStateImp(1), rc=rc)
    call check(rc, __LINE__, file)
    ! print *, "NStateExp(1) = check LOG"
    call ESMF_StatePrint(wrap%NStateExp(1), rc=rc)
    call check(rc, __LINE__, file)
    ! print *, "lsm_forcings(1) = ", wrap%lsm_forcings(1)

  end subroutine print_wrap
end module
