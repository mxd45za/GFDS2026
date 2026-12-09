!------------------------------------------------------------------------------
! Module: G_HT1D
! Purpose: GPU HT1D heat transfer and pyrolysis.
!------------------------------------------------------------------------------
MODULE G_HT1D
    USE PRECISION_PARAMETERS, ONLY: EB,MAX_LAYERS
    USE GLOBAL_CONSTANTS, ONLY: CHECK_FO,WALL_INCREMENT,PYROLYSIS_NONE,PYROLYSIS_SOLID,PYROLYSIS_PREDICTED, &
                                PYROLYSIS_SPECIFIED,SOLID_BOUNDARY,NULL_BOUNDARY,R0, &
                                SURF_CARTESIAN,THERMALLY_THICK,SIGMA,TWO_EPSILON_EB, &
                                N_TRACKED_SPECIES,N_REACTIONS,DEPOSITION,LIQUID_DROPLETS,RADIATION,I_MAX_TEMP,NMESHES,VOID,INSULATED,EXPOSED, &
                                DEFAULT_HTC_MODEL,GRAV,PR_AIR,MY_RANK,LU_ERR,PROCESS,SOLID_PHASE_ONLY,T_BEGIN,TIME_TGB,TIME_TB,ONTH,ICYC
    USE MESH_POINTERS
    USE TYPES, ONLY: WALL_TYPE,THIN_WALL_TYPE,BOUNDARY_ONE_D_TYPE,BOUNDARY_COORD_TYPE,SURFACE_TYPE,BOUNDARY_PROP1_TYPE,MATERIAL_TYPE
    USE G_MESH, ONLY: GPU_MESH_TYPE,GPU_MESHES,WALL_TOPO_AOS_TYPE,MU_RSQMW_ZD,K_RSQMW_ZD,RSQ_MW_ZD, &
                      SF_THERMAL_BC_INDEX,SF_H_FIXED,SF_CONV_LENGTH,SF_PYROLYSIS_MODEL,SF_TMP_IGN,SF_TMP_EXT,SF_H_V, &
                      SF_TMP_FRONT,SF_RAMP_TEMP_INDEX,SF_RAMP_TEMP_TAU, &
                      REAC_FUEL_SMIX_INDEXD,RAMP_T_MIN_D,RAMP_SPAN_D,RAMP_RDT_D,RAMP_NPOINTS_D,RAMP_OFFSET_D,RAMP_INTERP_D
    USE G_FUNC, ONLY: EVALUATE_RAMP_DEVICE
    USE PHYSICAL_FUNCTIONS, ONLY: GET_EMISSIVITY
    USE CUDAFOR
    USE G_ERRO, ONLY: GPU_WAIT
    IMPLICIT NONE
    INTEGER, PARAMETER :: HT1D_THREADS = 128

    CONTAINS


        SUBROUTINE GET_HT1D_LINE_SIZE(NM,IW,ELIGIBLE,NWP,NMATL,IS_THIN)
            INTEGER, INTENT(IN) :: NM,IW
            LOGICAL, INTENT(IN), OPTIONAL :: IS_THIN
            LOGICAL, INTENT(OUT) :: ELIGIBLE
            INTEGER, INTENT(OUT) :: NWP,NMATL
            LOGICAL :: THIN_MODE

            TYPE(MESH_TYPE), POINTER :: M
            TYPE(WALL_TYPE), POINTER :: WC
            TYPE(THIN_WALL_TYPE), POINTER :: TW
            TYPE(BOUNDARY_ONE_D_TYPE), POINTER :: ONE_D
            TYPE(BOUNDARY_COORD_TYPE), POINTER :: BC
            TYPE(SURFACE_TYPE), POINTER :: SF

            ELIGIBLE = .FALSE.
            NWP = 0
            NMATL = 0
            THIN_MODE = .FALSE.
            IF (PRESENT(IS_THIN)) THIN_MODE = IS_THIN
            M => MESHES(NM)

            IF (THIN_MODE) THEN
                IF (IW<1 .OR. IW>M%N_THIN_WALL_CELLS .OR. .NOT.ALLOCATED(M%THIN_WALL)) RETURN
                TW => M%THIN_WALL(IW)
                IF (TW%BOUNDARY_TYPE/=SOLID_BOUNDARY) RETURN
                IF (TW%OD_INDEX<1 .OR. .NOT.ALLOCATED(M%BOUNDARY_ONE_D)) RETURN
                IF (TW%OD_INDEX>SIZE(M%BOUNDARY_ONE_D)) RETURN
                IF (TW%BC_INDEX<1 .OR. .NOT.ALLOCATED(M%BOUNDARY_COORD)) RETURN
                IF (TW%BC_INDEX>SIZE(M%BOUNDARY_COORD)) RETURN
                IF (TW%SURF_INDEX<1 .OR. TW%SURF_INDEX>SIZE(SURFACE)) RETURN
                BC => M%BOUNDARY_COORD(TW%BC_INDEX)
                SF => SURFACE(TW%SURF_INDEX)
            ELSE
                IF (IW<1 .OR. IW>M%N_EXTERNAL_WALL_CELLS+M%N_INTERNAL_WALL_CELLS) RETURN
                WC => M%WALL(IW)
                ! Preserve wall slots for consumable cells exposed later.
                IF (WC%BOUNDARY_TYPE/=SOLID_BOUNDARY) THEN
                    IF (WC%BOUNDARY_TYPE/=NULL_BOUNDARY .OR. WC%OBST_INDEX<1) RETURN
                    IF (.NOT.M%OBSTRUCTION(WC%OBST_INDEX)%CONSUMABLE) RETURN
                ENDIF
                IF (WC%OD_INDEX<1 .OR. .NOT.ALLOCATED(M%BOUNDARY_ONE_D)) RETURN
                IF (WC%OD_INDEX>SIZE(M%BOUNDARY_ONE_D)) RETURN
                IF (WC%BC_INDEX<1 .OR. .NOT.ALLOCATED(M%BOUNDARY_COORD)) RETURN
                IF (WC%BC_INDEX>SIZE(M%BOUNDARY_COORD)) RETURN
                IF (WC%SURF_INDEX<1 .OR. WC%SURF_INDEX>SIZE(SURFACE)) RETURN
                BC => M%BOUNDARY_COORD(WC%BC_INDEX)
                SF => SURFACE(WC%SURF_INDEX)
            ENDIF
            IF (SF%THERMAL_BC_INDEX/=THERMALLY_THICK) RETURN

            ! Fixed-thickness Cartesian conduction with prescribed burning or
            ! the constrained one-reaction GPU solid-pyrolysis path.
            IF (SF%GEOMETRY/=SURF_CARTESIAN .OR. SF%VARIABLE_THICKNESS) RETURN
            IF (THIN_MODE) THEN
                IF (SF%HT_DIM/=3) RETURN
            ELSEIF (SF%HT_DIM/=1 .AND. SF%HT_DIM/=3) THEN
                RETURN
            ENDIF
            IF (SF%H_FIXED<0._EB .AND. SF%HEAT_TRANSFER_MODEL/=DEFAULT_HTC_MODEL) RETURN
            IF (SF%TMP_GAS_FRONT>0._EB .OR. ANY(ABS(SF%VEL_T)>TWO_EPSILON_EB)) RETURN
            IF (THIN_MODE) THEN
                ONE_D => M%BOUNDARY_ONE_D(TW%OD_INDEX)
            ELSE
                ONE_D => M%BOUNDARY_ONE_D(WC%OD_INDEX)
            ENDIF
            IF (ONE_D%PYROLYSIS_MODEL/=PYROLYSIS_NONE .AND. ONE_D%PYROLYSIS_MODEL/=PYROLYSIS_SPECIFIED .AND. &
                ONE_D%PYROLYSIS_MODEL/=PYROLYSIS_PREDICTED) RETURN
            IF (ONE_D%PYROLYSIS_MODEL==PYROLYSIS_PREDICTED) THEN
                IF (THIN_MODE .OR. SF%HT_DIM/=1) RETURN
                IF (.NOT. HT1D_PREDICTED_PYROLYSIS_SUPPORTED(ONE_D)) RETURN
            ENDIF
            IF (ONE_D%PYROLYSIS_MODEL==PYROLYSIS_SPECIFIED .AND. SOLID_PHASE_ONLY .AND. .NOT.SF%INERT_Q_REF) RETURN
            IF (ONE_D%INTERNAL_RADIATION) RETURN
            IF (ONE_D%N_LPC>0 .OR. SF%N_LPC>0 .OR. SF%BOUNDARY_FUEL_MODEL) RETURN
            ! Match the FDS wall ordering: advance eligible thermally thick
            ! walls, then apply HVAC boundary updates. HVAC_SOLVE is not a
            ! per-wall incompatibility and must not suppress HT1D for the mesh.
            IF (DEPOSITION .OR. LIQUID_DROPLETS) RETURN
            IF (ALLOCATED(ONE_D%HEAT_SOURCE)) THEN
                IF (ANY(ABS(ONE_D%HEAT_SOURCE(1:ONE_D%N_LAYERS))>TWO_EPSILON_EB)) THEN
                    ! The device substep uses constant volumetric sources.
                    IF (ALLOCATED(ONE_D%RAMP_IHS_INDEX)) THEN
                        IF (ANY(ONE_D%RAMP_IHS_INDEX(1:ONE_D%N_LAYERS)/=0)) RETURN
                    ENDIF
                ENDIF
            ENDIF
            IF (ALLOCATED(SF%MASS_FLUX)) THEN
                IF (ANY(ABS(SF%MASS_FLUX)>TWO_EPSILON_EB) .AND. ONE_D%PYROLYSIS_MODEL/=PYROLYSIS_SPECIFIED) RETURN
            ENDIF
            IF (ONE_D%N_LAYERS<1 .OR. .NOT.ALLOCATED(ONE_D%N_LAYER_CELLS)) RETURN

            NWP = SUM(ONE_D%N_LAYER_CELLS(1:ONE_D%N_LAYERS))
            NMATL = ONE_D%N_MATL
            IF (NWP<1 .OR. NMATL<1) RETURN
            IF (.NOT.ALLOCATED(ONE_D%X) .OR. .NOT.ALLOCATED(ONE_D%TMP)) RETURN
            IF (.NOT.ALLOCATED(ONE_D%MATL_INDEX)) RETURN
            IF (UBOUND(ONE_D%X,1)<NWP .OR. UBOUND(ONE_D%TMP,1)<NWP+1) RETURN
            IF (SIZE(ONE_D%MATL_INDEX)<NMATL) RETURN

            IF (SF%HT_DIM==1) THEN
                IF (.NOT.ALLOCATED(SF%DX) .OR. .NOT.ALLOCATED(SF%RDX) .OR. &
                    .NOT.ALLOCATED(SF%RDXN) .OR. .NOT.ALLOCATED(SF%DX_WGT) .OR. &
                    .NOT.ALLOCATED(SF%LAYER_INDEX)) RETURN
                IF (UBOUND(SF%DX,1)<NWP .OR. UBOUND(SF%RDX,1)<NWP+1 .OR. &
                    UBOUND(SF%RDXN,1)<NWP .OR. UBOUND(SF%DX_WGT,1)<NWP .OR. &
                    UBOUND(SF%LAYER_INDEX,1)<NWP+1) RETURN
            ELSE
                ! HT3D uses the wall-specific solid grid.
                ! Prescribed HRRPUA burning is supported by the directional
                ! sweeps below; only predicted solid pyrolysis is excluded
                ! by the model check above.
                IF (UBOUND(ONE_D%X,1)<NWP) RETURN
            ENDIF

            ELIGIBLE = .TRUE.
        END SUBROUTINE GET_HT1D_LINE_SIZE


        LOGICAL FUNCTION HT1D_PREDICTED_PYROLYSIS_SUPPORTED(ONE_D)
            TYPE(BOUNDARY_ONE_D_TYPE), INTENT(IN) :: ONE_D
            TYPE(MATERIAL_TYPE), POINTER :: ML
            INTEGER :: N,MAT,REACTING_MATERIALS,GAS_COUNT,GAS_INDEX,RESIDUE_MATERIAL
            REAL(EB) :: PRODUCT_MASS

            HT1D_PREDICTED_PYROLYSIS_SUPPORTED = .FALSE.
            IF (ONE_D%N_LAYERS<1 .OR. ONE_D%N_LAYERS>MAX_LAYERS .OR. ONE_D%N_MATL<1) RETURN
            IF (.NOT.ALLOCATED(ONE_D%MATL_INDEX)) RETURN

            REACTING_MATERIALS = 0
            DO N=1,ONE_D%N_MATL
                MAT = ONE_D%MATL_INDEX(N)
                IF (MAT<1 .OR. MAT>SIZE(MATERIAL)) RETURN
                ML => MATERIAL(MAT)
                IF (ML%PYROLYSIS_MODEL==PYROLYSIS_NONE) CYCLE
                IF (ML%PYROLYSIS_MODEL/=PYROLYSIS_SOLID) RETURN
                REACTING_MATERIALS = REACTING_MATERIALS + 1
                ! Advance each reacting material independently; allow one reaction per material.
                IF (ML%N_REACTIONS/=1) RETURN
                IF (.NOT.ALLOCATED(ML%A) .OR. .NOT.ALLOCATED(ML%E) .OR. .NOT.ALLOCATED(ML%N_S) .OR. &
                    .NOT.ALLOCATED(ML%N_T) .OR. .NOT.ALLOCATED(ML%N_O2) .OR. .NOT.ALLOCATED(ML%MAX_REACTION_RATE) .OR. &
                    .NOT.ALLOCATED(ML%NU_GAS) .OR. .NOT.ALLOCATED(ML%NU_GAS_M) .OR. &
                    .NOT.ALLOCATED(ML%ADJUST_BURN_RATE) .OR. .NOT.ALLOCATED(ML%H_R) .OR. &
                    .NOT.ALLOCATED(ML%N_RESIDUE) .OR. .NOT.ALLOCATED(ML%NU_RESIDUE)) RETURN
                IF (SIZE(ML%A)<1 .OR. SIZE(ML%E)<1 .OR. SIZE(ML%N_S)<1 .OR. SIZE(ML%N_T)<1 .OR. &
                    SIZE(ML%N_O2)<1 .OR. SIZE(ML%MAX_REACTION_RATE)<1 .OR. SIZE(ML%N_RESIDUE)<1) RETURN
                IF (SIZE(ML%NU_GAS,2)<1 .OR. SIZE(ML%NU_GAS_M,2)<1 .OR. SIZE(ML%ADJUST_BURN_RATE,2)<1 .OR. &
                    SIZE(ML%H_R,1)<1 .OR. UBOUND(ML%H_R,2)<I_MAX_TEMP) RETURN
                IF (ML%A(1)<=0._EB .OR. ML%E(1)<0._EB .OR. ML%MAX_REACTION_RATE(1)<=0._EB) RETURN
                IF (ABS(ML%N_O2(1))>TWO_EPSILON_EB) RETURN
                IF (ANY(ABS(ML%NU_GAS_M(:,1))>TWO_EPSILON_EB)) RETURN
                IF (ALLOCATED(ML%NU_LPC)) THEN
                    IF (SIZE(ML%NU_LPC,2)>=1) THEN
                        IF (ANY(ABS(ML%NU_LPC(:,1))>TWO_EPSILON_EB)) RETURN
                    ENDIF
                ENDIF

                GAS_COUNT = 0
                GAS_INDEX = 0
                DO MAT=1,SIZE(ML%NU_GAS,1)
                    IF (ABS(ML%NU_GAS(MAT,1))<=TWO_EPSILON_EB) CYCLE
                    IF (ML%NU_GAS(MAT,1)<0._EB) RETURN
                    GAS_COUNT = GAS_COUNT + 1
                    GAS_INDEX = MAT
                ENDDO
                IF (GAS_COUNT/=1 .OR. GAS_INDEX<1 .OR. GAS_INDEX>N_TRACKED_SPECIES) RETURN
                IF (ML%ADJUST_BURN_RATE(GAS_INDEX,1)<=TWO_EPSILON_EB) RETURN
                IF (ML%N_RESIDUE(1)>1) RETURN
                PRODUCT_MASS = ML%NU_GAS(GAS_INDEX,1)
                RESIDUE_MATERIAL = 0
                IF (ML%N_RESIDUE(1)==1) THEN
                    IF (.NOT.ALLOCATED(ML%RESIDUE_MATL_INDEX)) RETURN
                    IF (SIZE(ML%RESIDUE_MATL_INDEX,1)<1 .OR. SIZE(ML%NU_RESIDUE,1)<1) RETURN
                    RESIDUE_MATERIAL = ML%RESIDUE_MATL_INDEX(1,1)
                    IF (RESIDUE_MATERIAL<1 .OR. RESIDUE_MATERIAL>SIZE(MATERIAL)) RETURN
                    IF (ML%NU_RESIDUE(1,1)<=0._EB) RETURN
                    PRODUCT_MASS = PRODUCT_MASS + ML%NU_RESIDUE(1,1)
                    IF (MATERIAL(RESIDUE_MATERIAL)%N_REACTIONS>0) RETURN
                    IF (FINDLOC(ONE_D%MATL_INDEX(1:ONE_D%N_MATL),RESIDUE_MATERIAL,DIM=1)==0) RETURN
                ENDIF
                IF (ABS(PRODUCT_MASS-1._EB)>1.E-4_EB) RETURN
            ENDDO

            HT1D_PREDICTED_PYROLYSIS_SUPPORTED = (REACTING_MATERIALS>=1)
        END FUNCTION HT1D_PREDICTED_PYROLYSIS_SUPPORTED

        SUBROUTINE INITIALIZE_GPU_HT1D(NM)
            INTEGER, INTENT(IN) :: NM
            INTEGER :: IW,ITW,IL,I,J,NWP,NWP_CAP,NMATL,BASE,NODE_TOTAL,MATL_TOTAL,COMP_TOTAL,MATL_LAYER_TOTAL
            INTEGER :: ITMP
            INTEGER :: GLOBAL_MATL,LOCAL_MATL,NL,RESIDUE_MATERIAL
            INTEGER :: SLOT,TOTAL_WALL,TOTAL_THIN,N_WALL_RECV
            LOGICAL :: ELIGIBLE,STATIC_TABLE
            TYPE(MESH_TYPE), POINTER :: M
            TYPE(WALL_TYPE), POINTER :: WC
            TYPE(THIN_WALL_TYPE), POINTER :: TW
            TYPE(BOUNDARY_ONE_D_TYPE), POINTER :: ONE_D
            TYPE(BOUNDARY_COORD_TYPE), POINTER :: BC
            TYPE(SURFACE_TYPE), POINTER :: SF
            TYPE(MATERIAL_TYPE), POINTER :: ML
            TYPE(GPU_MESH_TYPE), POINTER :: GM

            INTEGER, ALLOCATABLE :: WALL_INDEX_H(:),THIN_INDEX_H(:),LINE_TYPE_H(:),OD_INDEX_H(:),B1_INDEX_H(:),BC_INDEX_H(:)
            INTEGER, ALLOCATABLE :: SURF_INDEX_H(:),IEC_H(:),IOR_H(:),HT_DIM_H(:),BACK_INDEX_H(:),BACK_MESH_H(:),BACK_TYPE_H(:)
            INTEGER, ALLOCATABLE :: NODE_OFFSET_H(:),NWP_H(:)
            INTEGER, ALLOCATABLE :: MATL_OFFSET_H(:),N_MATL_H(:),LAYER_INDEX_H(:),MATL_INDEX_H(:),MATL_GLOBAL_INDEX_H(:)
            INTEGER, ALLOCATABLE :: MATL_COMP_OFFSET_H(:),MATL_LAYER_OFFSET_H(:),N_LAYERS_H(:)
            INTEGER, ALLOCATABLE :: NWP_CAP_H(:),N_LAYER_CELLS_MAX_H(:)
            INTEGER, ALLOCATABLE :: N_LAYER_CELLS_LAYER_H(:,:),N_LAYER_CELLS_MAX_LAYER_H(:,:)
            INTEGER, ALLOCATABLE :: PYRO_REACTANT_COMP_H(:),PYRO_RESIDUE_COMP_H(:)
            INTEGER, ALLOCATABLE :: UNIQUE_MATL_H(:)
            INTEGER, ALLOCATABLE :: PYRO_GAS_INDEX_H(:)
            REAL(EB), ALLOCATABLE :: X_H(:),DX_H(:),RDX_H(:),RDXN_H(:),DX_WGT_H(:),TMP_H(:)
            REAL(EB), ALLOCATABLE :: MATL_COMP_RHO_H(:),DENSITY_ADJUST_H(:),PACKING_RATIO_H(:)
            REAL(EB), ALLOCATABLE :: MATL_RHO_S_H(:),MATL_K_S_H(:,:),MATL_C_S_H(:,:)
            REAL(EB), ALLOCATABLE :: MATL_H_H(:,:),MIN_DIFFUSIVITY_H(:),STRETCH_FACTOR_H(:),CELL_SIZE_FACTOR_H(:),CELL_SIZE_H(:)
            REAL(EB), ALLOCATABLE :: SMALLEST_CELL_SIZE_H(:)
            REAL(EB), ALLOCATABLE :: LAYER_THICKNESS_H(:,:),MIN_LAYER_THICKNESS_LAYER_H(:,:)
            REAL(EB), ALLOCATABLE :: MIN_DIFFUSIVITY_LAYER_H(:,:),STRETCH_FACTOR_LAYER_H(:,:)
            REAL(EB), ALLOCATABLE :: CELL_SIZE_FACTOR_LAYER_H(:,:),CELL_SIZE_LAYER_H(:,:)
            REAL(EB), ALLOCATABLE :: SMALLEST_CELL_SIZE_LAYER_H(:,:),PACKING_RATIO_LAYER_H(:,:)
            INTEGER, ALLOCATABLE :: MATL_SHRINK_H(:),MATL_SWELL_H(:)
            REAL(EB), ALLOCATABLE :: MIN_THICKNESS_H(:)
            REAL(EB), ALLOCATABLE :: PYRO_A_H(:),PYRO_E_H(:),PYRO_N_S_H(:),PYRO_N_T_H(:),PYRO_MAX_RATE_H(:)
            REAL(EB), ALLOCATABLE :: PYRO_NU_GAS_H(:),PYRO_ADJUST_H(:),PYRO_NU_RESIDUE_H(:),PYRO_H_R_H(:,:)
            REAL(EB), ALLOCATABLE :: TIME_STEP_FACTOR_H(:),DELTA_TMP_MAX_H(:)
            REAL(EB), ALLOCATABLE :: H_FIXED_B_H(:),TMP_G_BACK_H(:),EMISSIVITY_B_H(:)
            INTEGER, ALLOCATABLE :: RAMP_H_FIXED_B_H(:),RAMP_TMP_G_BACK_H(:),RAMP_TMP_BACK_H(:)
            REAL(EB), ALLOCATABLE :: TMP_BACK_H(:),EMISSIVITY_F_H(:)
            INTEGER, ALLOCATABLE :: THIN_WALL_M_H(:),THIN_WALL_P_H(:),LINE_K_H(:)

            M => MESHES(NM)
            GM => GPU_MESHES(NM)
            IF (GM%HT1D_INITIALIZED) RETURN

            GM%HT1D_N_LINES = 0
            GM%HT1D_N_NODES = 0
            GM%HT1D_N_MATL_TOTAL = 0
            TOTAL_WALL = M%N_EXTERNAL_WALL_CELLS+M%N_INTERNAL_WALL_CELLS
            TOTAL_THIN = M%N_THIN_WALL_CELLS
            GM%HT1D_N_WALL_TOTAL = TOTAL_WALL
            GM%HT1D_N_THIN_TOTAL = TOTAL_THIN
            GM%HT1D_N_FALLBACK = TOTAL_WALL+TOTAL_THIN
            GM%HT1D_INITIALIZED = .TRUE.

            ALLOCATE(GM%HT1D_THIN_WALL_TO_LINE_D(MAX(1,TOTAL_THIN)))
            GM%HT1D_THIN_WALL_TO_LINE_D = 0

            IF (GM%HT1D_N_FALLBACK<=0) RETURN

            ! First pass determines compact sizes. Node arrays share one offset;
            ! local indices 0:NWP+1 are stored at BASE+0:BASE+NWP+1.
            NODE_TOTAL = 0
            MATL_TOTAL = 0
            COMP_TOTAL = 0
            MATL_LAYER_TOTAL = 0
            GM%HT1D_MAX_SUBSTEPS = 1
            DO IW=1,TOTAL_WALL
                CALL GET_HT1D_LINE_SIZE(NM,IW,ELIGIBLE,NWP,NMATL)
                IF (.NOT.ELIGIBLE) CYCLE
                ONE_D => M%BOUNDARY_ONE_D(M%WALL(IW)%OD_INDEX)
                SF => SURFACE(M%WALL(IW)%SURF_INDEX)
                GM%HT1D_N_LINES = GM%HT1D_N_LINES + 1
                NWP_CAP = NWP
                IF (ONE_D%PYROLYSIS_MODEL==PYROLYSIS_PREDICTED) NWP_CAP = MAX(NWP,ONE_D%N_CELLS_MAX)
                NODE_TOTAL = NODE_TOTAL + NWP_CAP + 2
                MATL_TOTAL = MATL_TOTAL + NMATL
                COMP_TOTAL = COMP_TOTAL + NMATL*(NWP_CAP+2)
                MATL_LAYER_TOTAL = MATL_LAYER_TOTAL + NMATL*ONE_D%N_LAYERS
                ! A zero source completes in one device substep because the
                ! CPU reduction is min(TIME_STEP_FACTOR,source_ratio). Expand
                ! the launch bound only when source/Fourier control can require
                ! additional substeps.
                IF (CHECK_FO .OR. ONE_D%PYROLYSIS_MODEL==PYROLYSIS_PREDICTED .OR. &
                    ABS(SF%H_V)>TWO_EPSILON_EB .OR. (ALLOCATED(ONE_D%HEAT_SOURCE) .AND. &
                    ANY(ABS(ONE_D%HEAT_SOURCE(1:ONE_D%N_LAYERS))>TWO_EPSILON_EB))) THEN
                    GM%HT1D_MAX_SUBSTEPS = MAX(GM%HT1D_MAX_SUBSTEPS, &
                        MAX(1,NINT(SF%TIME_STEP_FACTOR*REAL(WALL_INCREMENT,EB))))
                ENDIF
            ENDDO
            DO ITW=1,TOTAL_THIN
                CALL GET_HT1D_LINE_SIZE(NM,ITW,ELIGIBLE,NWP,NMATL,.TRUE.)
                IF (.NOT.ELIGIBLE) CYCLE
                ONE_D => M%BOUNDARY_ONE_D(M%THIN_WALL(ITW)%OD_INDEX)
                SF => SURFACE(M%THIN_WALL(ITW)%SURF_INDEX)
                GM%HT1D_N_LINES = GM%HT1D_N_LINES + 1
                NWP_CAP = NWP
                NODE_TOTAL = NODE_TOTAL + NWP_CAP + 2
                MATL_TOTAL = MATL_TOTAL + NMATL
                COMP_TOTAL = COMP_TOTAL + NMATL*(NWP_CAP+2)
                MATL_LAYER_TOTAL = MATL_LAYER_TOTAL + NMATL*ONE_D%N_LAYERS
                IF (CHECK_FO .OR. ABS(SF%H_V)>TWO_EPSILON_EB .OR. (ALLOCATED(ONE_D%HEAT_SOURCE) .AND. &
                    ANY(ABS(ONE_D%HEAT_SOURCE(1:ONE_D%N_LAYERS))>TWO_EPSILON_EB))) THEN
                    GM%HT1D_MAX_SUBSTEPS = MAX(GM%HT1D_MAX_SUBSTEPS, &
                        MAX(1,NINT(SF%TIME_STEP_FACTOR*REAL(WALL_INCREMENT,EB))))
                ENDIF
            ENDDO
            GM%HT1D_N_NODES = NODE_TOTAL
            GM%HT1D_N_MATL_TOTAL = MATL_TOTAL
            GM%HT1D_N_MATL_COMP_VALUES = COMP_TOTAL
            GM%HT1D_N_MATL_LAYER_VALUES = MATL_LAYER_TOTAL
            GM%HT1D_N_FALLBACK = TOTAL_WALL+TOTAL_THIN-GM%HT1D_N_LINES

            IF (GM%HT1D_N_LINES<=0) RETURN

            ALLOCATE(WALL_INDEX_H(1:GM%HT1D_N_LINES),THIN_INDEX_H(1:GM%HT1D_N_LINES),LINE_TYPE_H(1:GM%HT1D_N_LINES), &
                     OD_INDEX_H(1:GM%HT1D_N_LINES))
            ALLOCATE(B1_INDEX_H(1:GM%HT1D_N_LINES),BC_INDEX_H(1:GM%HT1D_N_LINES))
            ALLOCATE(SURF_INDEX_H(1:GM%HT1D_N_LINES),IEC_H(1:GM%HT1D_N_LINES),IOR_H(1:GM%HT1D_N_LINES), &
                     HT_DIM_H(1:GM%HT1D_N_LINES))
            ALLOCATE(BACK_INDEX_H(1:GM%HT1D_N_LINES),BACK_MESH_H(1:GM%HT1D_N_LINES),BACK_TYPE_H(1:GM%HT1D_N_LINES))
            ALLOCATE(NODE_OFFSET_H(1:GM%HT1D_N_LINES),NWP_H(1:GM%HT1D_N_LINES),NWP_CAP_H(1:GM%HT1D_N_LINES))
            ALLOCATE(N_LAYER_CELLS_MAX_H(1:GM%HT1D_N_LINES),MIN_DIFFUSIVITY_H(1:GM%HT1D_N_LINES), &
                STRETCH_FACTOR_H(1:GM%HT1D_N_LINES),CELL_SIZE_FACTOR_H(1:GM%HT1D_N_LINES),CELL_SIZE_H(1:GM%HT1D_N_LINES), &
                SMALLEST_CELL_SIZE_H(1:GM%HT1D_N_LINES))
            ALLOCATE(N_LAYER_CELLS_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES), &
                N_LAYER_CELLS_MAX_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES))
            ALLOCATE(LAYER_THICKNESS_H(MAX_LAYERS,GM%HT1D_N_LINES),MIN_LAYER_THICKNESS_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES), &
                MIN_DIFFUSIVITY_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES),STRETCH_FACTOR_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES), &
                CELL_SIZE_FACTOR_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES),CELL_SIZE_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES), &
                SMALLEST_CELL_SIZE_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES),PACKING_RATIO_LAYER_H(MAX_LAYERS,GM%HT1D_N_LINES))
            ALLOCATE(MATL_OFFSET_H(1:GM%HT1D_N_LINES),N_MATL_H(1:GM%HT1D_N_LINES))
            ALLOCATE(MATL_LAYER_OFFSET_H(1:GM%HT1D_N_LINES),N_LAYERS_H(1:GM%HT1D_N_LINES))
            ALLOCATE(LAYER_INDEX_H(1:GM%HT1D_N_NODES),X_H(1:GM%HT1D_N_NODES))
            ALLOCATE(DX_H(1:GM%HT1D_N_NODES),RDX_H(1:GM%HT1D_N_NODES))
            ALLOCATE(RDXN_H(1:GM%HT1D_N_NODES),DX_WGT_H(1:GM%HT1D_N_NODES))
            ALLOCATE(TMP_H(1:GM%HT1D_N_NODES),MATL_INDEX_H(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(MATL_GLOBAL_INDEX_H(1:GM%HT1D_N_MATL_TOTAL),MATL_COMP_OFFSET_H(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(UNIQUE_MATL_H(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(MATL_COMP_RHO_H(1:GM%HT1D_N_MATL_COMP_VALUES),DENSITY_ADJUST_H(1:GM%HT1D_N_MATL_LAYER_VALUES))
            ALLOCATE(PACKING_RATIO_H(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_WALL_TO_LINE_H(MAX(1,TOTAL_WALL)),GM%HT1D_THIN_WALL_TO_LINE_H(MAX(1,TOTAL_THIN)))
            ALLOCATE(GM%HT1D_MATL_COMP_OFFSET_H(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(GM%HT1D_MATL_COMP_RHO_H(1:GM%HT1D_N_MATL_COMP_VALUES))
            ALLOCATE(GM%HT1D_X_H(GM%HT1D_N_NODES),MIN_THICKNESS_H(GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_MATL_OFFSET_H(1:GM%HT1D_N_LINES),GM%HT1D_N_MATL_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_PYRO_REACTANT_COMP_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_PYRO_RESIDUE_COMP_H(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(PYRO_REACTANT_COMP_H(1:GM%HT1D_N_LINES),PYRO_RESIDUE_COMP_H(1:GM%HT1D_N_MATL_TOTAL))
            PYRO_REACTANT_COMP_H = 0
            PYRO_RESIDUE_COMP_H = 0
            ALLOCATE(GM%HT1D_NODE_OFFSET_H(1:GM%HT1D_N_LINES),GM%HT1D_NWP_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_NWP_CAP_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACK_INDEX_H(1:GM%HT1D_N_LINES),GM%HT1D_BACK_MESH_H(1:GM%HT1D_N_LINES), &
                GM%HT1D_BACK_LINE_H(1:GM%HT1D_N_LINES),GM%HT1D_BACK_REMOTE_H(1:GM%HT1D_N_LINES), &
                GM%HT1D_BACK_TYPE_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACK_SLOT_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACKSIDE_VALID_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACKING_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_RAD_FRONT_H(1:GM%HT1D_N_LINES),GM%HT1D_RAD_BACK_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_DIRICHLET_FRONT_H(1:GM%HT1D_N_LINES),GM%HT1D_DIRICHLET_BACK_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_TMP_H(1:GM%HT1D_N_NODES),GM%HT1D_Q_S_H(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_DXF_H(1:GM%HT1D_N_LINES),GM%HT1D_DXB_H(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_TMP_B_H(1:GM%HT1D_N_LINES),GM%HT1D_Q_CON_ACCUM_H(1:GM%HT1D_N_LINES), &
                GM%HT1D_Q_RAD_ACCUM_H(1:GM%HT1D_N_LINES))
            ALLOCATE(TIME_STEP_FACTOR_H(1:GM%HT1D_N_LINES),DELTA_TMP_MAX_H(1:GM%HT1D_N_LINES))
            ALLOCATE(H_FIXED_B_H(GM%HT1D_N_LINES),TMP_G_BACK_H(GM%HT1D_N_LINES),EMISSIVITY_B_H(GM%HT1D_N_LINES))
            ALLOCATE(RAMP_H_FIXED_B_H(GM%HT1D_N_LINES),RAMP_TMP_G_BACK_H(GM%HT1D_N_LINES),RAMP_TMP_BACK_H(GM%HT1D_N_LINES))
            ALLOCATE(TMP_BACK_H(GM%HT1D_N_LINES),EMISSIVITY_F_H(GM%HT1D_N_LINES))
            ALLOCATE(THIN_WALL_M_H(MAX(1,TOTAL_THIN)),THIN_WALL_P_H(MAX(1,TOTAL_THIN)),LINE_K_H(GM%HT1D_N_LINES))
            GM%HT1D_WALL_TO_LINE_H = 0
            GM%HT1D_THIN_WALL_TO_LINE_H = 0
            GM%HT1D_BACK_INDEX_H = 0
            GM%HT1D_BACK_MESH_H = 0
            GM%HT1D_BACK_LINE_H = 0
            GM%HT1D_BACK_REMOTE_H = 0
            GM%HT1D_BACK_TYPE_H = 0
            GM%HT1D_BACK_SLOT_H = 0
            GM%HT1D_BACKSIDE_VALID_H = 0
            GM%HT1D_BACKING_H = INSULATED
            THIN_WALL_M_H = 0
            THIN_WALL_P_H = 0
            LINE_K_H = 0
            LINE_TYPE_H = 0
            THIN_INDEX_H = 0
            EMISSIVITY_F_H = 0._EB
            TIME_STEP_FACTOR_H = 1._EB
            DELTA_TMP_MAX_H = 10._EB
            LAYER_INDEX_H = 0
            X_H = 0._EB
            DX_H = 0._EB
            RDX_H = 0._EB
            RDXN_H = 0._EB
            DX_WGT_H = 0._EB
            TMP_H = 0._EB
            MATL_INDEX_H = 0
            MATL_GLOBAL_INDEX_H = 0
            MATL_COMP_OFFSET_H = 0
            MATL_LAYER_OFFSET_H = 0
            N_LAYERS_H = 0
            NWP_CAP_H = 0
            N_LAYER_CELLS_MAX_H = 1
            MIN_DIFFUSIVITY_H = 0._EB
            STRETCH_FACTOR_H = 1._EB
            CELL_SIZE_FACTOR_H = 1._EB
            CELL_SIZE_H = 0._EB
            SMALLEST_CELL_SIZE_H = 0._EB
            N_LAYER_CELLS_LAYER_H = 0
            N_LAYER_CELLS_MAX_LAYER_H = 1
            LAYER_THICKNESS_H = 0._EB
            MIN_LAYER_THICKNESS_LAYER_H = 0._EB
            MIN_DIFFUSIVITY_LAYER_H = 0._EB
            STRETCH_FACTOR_LAYER_H = 1._EB
            CELL_SIZE_FACTOR_LAYER_H = 1._EB
            CELL_SIZE_LAYER_H = 0._EB
            SMALLEST_CELL_SIZE_LAYER_H = 0._EB
            PACKING_RATIO_LAYER_H = 1._EB
            UNIQUE_MATL_H = 0
            MATL_COMP_RHO_H = 0._EB
            DENSITY_ADJUST_H = 0._EB
            PACKING_RATIO_H = 1._EB

            IL = 0
            NODE_TOTAL = 0
            MATL_TOTAL = 0
            COMP_TOTAL = 0
            MATL_LAYER_TOTAL = 0
            GM%HT1D_N_UNIQUE_MATL = 0
            DO IW=1,TOTAL_WALL+TOTAL_THIN
                IF (IW<=TOTAL_WALL) THEN
                    CALL GET_HT1D_LINE_SIZE(NM,IW,ELIGIBLE,NWP,NMATL)
                    IF (.NOT.ELIGIBLE) CYCLE
                    IL = IL + 1
                    LINE_TYPE_H(IL) = 0
                    THIN_INDEX_H(IL) = 0
                    WALL_INDEX_H(IL) = IW
                    WC => M%WALL(IW)
                    ONE_D => M%BOUNDARY_ONE_D(WC%OD_INDEX)
                    BC => M%BOUNDARY_COORD(WC%BC_INDEX)
                    SF => SURFACE(WC%SURF_INDEX)
                    OD_INDEX_H(IL) = WC%OD_INDEX
                    B1_INDEX_H(IL) = WC%B1_INDEX
                    BC_INDEX_H(IL) = WC%BC_INDEX
                    SURF_INDEX_H(IL) = WC%SURF_INDEX
                    GM%HT1D_WALL_TO_LINE_H(IW) = IL
                ELSE
                    ITW = IW-TOTAL_WALL
                    CALL GET_HT1D_LINE_SIZE(NM,ITW,ELIGIBLE,NWP,NMATL,.TRUE.)
                    IF (.NOT.ELIGIBLE) CYCLE
                    IL = IL + 1
                    LINE_TYPE_H(IL) = 1
                    THIN_INDEX_H(IL) = ITW
                    WALL_INDEX_H(IL) = 0
                    TW => M%THIN_WALL(ITW)
                    ONE_D => M%BOUNDARY_ONE_D(TW%OD_INDEX)
                    BC => M%BOUNDARY_COORD(TW%BC_INDEX)
                    SF => SURFACE(TW%SURF_INDEX)
                    OD_INDEX_H(IL) = TW%OD_INDEX
                    B1_INDEX_H(IL) = TW%B1_INDEX
                    BC_INDEX_H(IL) = TW%BC_INDEX
                    SURF_INDEX_H(IL) = TW%SURF_INDEX
                    GM%HT1D_THIN_WALL_TO_LINE_H(ITW) = IL
                    THIN_WALL_M_H(ITW) = TW%WALL_INDEX_M
                    THIN_WALL_P_H(ITW) = TW%WALL_INDEX_P
                ENDIF
                IEC_H(IL) = ABS(BC%IOR)
                IOR_H(IL) = BC%IOR
                HT_DIM_H(IL) = SF%HT_DIM
                BACK_INDEX_H(IL) = ONE_D%BACK_INDEX
                BACK_MESH_H(IL) = ONE_D%BACK_MESH
                BACK_TYPE_H(IL) = LINE_TYPE_H(IL)
                LINE_K_H(IL) = BC%KK
                EMISSIVITY_F_H(IL) = SF%EMISSIVITY
                NWP_H(IL) = NWP
                NWP_CAP_H(IL) = NWP
                IF (LINE_TYPE_H(IL)==0 .AND. ONE_D%PYROLYSIS_MODEL==PYROLYSIS_PREDICTED) &
                    NWP_CAP_H(IL) = MAX(NWP,ONE_D%N_CELLS_MAX)
                N_MATL_H(IL) = NMATL
                NODE_OFFSET_H(IL) = NODE_TOTAL + 1
                MATL_OFFSET_H(IL) = MATL_TOTAL + 1
                MATL_LAYER_OFFSET_H(IL) = MATL_LAYER_TOTAL + 1
                N_LAYERS_H(IL) = ONE_D%N_LAYERS
                BASE = NODE_OFFSET_H(IL)
                N_LAYER_CELLS_MAX_H(IL) = ONE_D%N_LAYER_CELLS_MAX(1)
                MIN_DIFFUSIVITY_H(IL) = ONE_D%MIN_DIFFUSIVITY(1)
                STRETCH_FACTOR_H(IL) = ONE_D%STRETCH_FACTOR(1)
                CELL_SIZE_FACTOR_H(IL) = ONE_D%CELL_SIZE_FACTOR(1)
                CELL_SIZE_H(IL) = ONE_D%CELL_SIZE(1)
                SMALLEST_CELL_SIZE_H(IL) = ONE_D%SMALLEST_CELL_SIZE(1)
                DO NL=1,ONE_D%N_LAYERS
                    N_LAYER_CELLS_LAYER_H(NL,IL) = ONE_D%N_LAYER_CELLS(NL)
                    N_LAYER_CELLS_MAX_LAYER_H(NL,IL) = ONE_D%N_LAYER_CELLS_MAX(NL)
                    LAYER_THICKNESS_H(NL,IL) = ONE_D%LAYER_THICKNESS(NL)
                    MIN_LAYER_THICKNESS_LAYER_H(NL,IL) = ONE_D%MIN_LAYER_THICKNESS(NL)
                    MIN_DIFFUSIVITY_LAYER_H(NL,IL) = ONE_D%MIN_DIFFUSIVITY(NL)
                    STRETCH_FACTOR_LAYER_H(NL,IL) = ONE_D%STRETCH_FACTOR(NL)
                    CELL_SIZE_FACTOR_LAYER_H(NL,IL) = ONE_D%CELL_SIZE_FACTOR(NL)
                    CELL_SIZE_LAYER_H(NL,IL) = ONE_D%CELL_SIZE(NL)
                    SMALLEST_CELL_SIZE_LAYER_H(NL,IL) = ONE_D%SMALLEST_CELL_SIZE(NL)
                    PACKING_RATIO_LAYER_H(NL,IL) = SF%PACKING_RATIO(NL)
                ENDDO

                GM%HT1D_NODE_OFFSET_H(IL) = NODE_OFFSET_H(IL)
                GM%HT1D_NWP_H(IL) = NWP
                GM%HT1D_BACK_INDEX_H(IL) = ONE_D%BACK_INDEX
                GM%HT1D_BACK_MESH_H(IL) = ONE_D%BACK_MESH
                GM%HT1D_BACK_REMOTE_H(IL) = MERGE(1,0,ONE_D%BACK_INDEX>0 .AND. ONE_D%BACK_MESH>0 .AND. ONE_D%BACK_MESH/=NM)
                GM%HT1D_BACK_TYPE_H(IL) = BACK_TYPE_H(IL)
                GM%HT1D_BACKING_H(IL) = SF%BACKING
                IF (ONE_D%BACK_INDEX==0 .AND. GM%HT1D_BACKING_H(IL)==EXPOSED) GM%HT1D_BACKING_H(IL) = VOID
                H_FIXED_B_H(IL) = SF%H_FIXED_B
                TMP_G_BACK_H(IL) = SF%TMP_GAS_BACK
                RAMP_H_FIXED_B_H(IL) = SF%RAMP_H_FIXED_B_INDEX
                RAMP_TMP_G_BACK_H(IL) = SF%RAMP(TIME_TGB)%INDEX
                TMP_BACK_H(IL) = SF%TMP_BACK
                RAMP_TMP_BACK_H(IL) = SF%RAMP(TIME_TB)%INDEX
                IF (SF%EMISSIVITY_BACK_SPECIFIED) THEN
                    EMISSIVITY_B_H(IL) = SF%EMISSIVITY_BACK
                ELSE
                    CALL GET_EMISSIVITY(ONE_D,NWP,EMISSIVITY_B_H(IL))
                ENDIF
                GM%HT1D_DXF_H(IL) = SF%DXF
                GM%HT1D_DXB_H(IL) = SF%DXB
                TIME_STEP_FACTOR_H(IL) = SF%TIME_STEP_FACTOR
                DELTA_TMP_MAX_H(IL) = SF%DELTA_TMP_MAX
                MIN_THICKNESS_H(IL) = MINVAL(SF%MIN_LAYER_THICKNESS(1:ONE_D%N_LAYERS))

                X_H(BASE:BASE+NWP) = ONE_D%X(0:NWP)
                TMP_H(BASE:BASE+NWP+1) = ONE_D%TMP(0:NWP+1)
                IF (SF%HT_DIM==1 .AND. ONE_D%PYROLYSIS_MODEL/=PYROLYSIS_PREDICTED .AND. .NOT.SF%VARIABLE_THICKNESS) THEN
                    LAYER_INDEX_H(BASE:BASE+NWP+1) = SF%LAYER_INDEX(0:NWP+1)
                    DO I=1,NWP
                        DX_H(BASE+I) = SF%DX(I)
                    ENDDO
                    RDX_H(BASE:BASE+NWP+1) = SF%RDX(0:NWP+1)
                    RDXN_H(BASE:BASE+NWP) = SF%RDXN(0:NWP)
                    DX_WGT_H(BASE:BASE+NWP) = SF%DX_WGT(0:NWP)
                ELSE
                    LAYER_INDEX_H(BASE)=1
                    NL=0
                    DO J=1,ONE_D%N_LAYERS
                        DO I=1,ONE_D%N_LAYER_CELLS(J)
                            NL=NL+1
                            LAYER_INDEX_H(BASE+NL)=J
                        ENDDO
                    ENDDO
                    LAYER_INDEX_H(BASE+NWP+1)=ONE_D%N_LAYERS
                    DO I=1,NWP
                        DX_H(BASE+I)=ONE_D%X(I)-ONE_D%X(I-1)
                        RDX_H(BASE+I)=1._EB/DX_H(BASE+I)
                    ENDDO
                    RDX_H(BASE)=RDX_H(BASE+1)
                    RDX_H(BASE+NWP+1)=RDX_H(BASE+NWP)
                    RDXN_H(BASE)=1._EB/(ONE_D%X(1)-ONE_D%X(0))
                    RDXN_H(BASE+NWP)=1._EB/(ONE_D%X(NWP)-ONE_D%X(NWP-1))
                    DO I=1,NWP-1
                        RDXN_H(BASE+I)=2._EB/(ONE_D%X(I+1)-ONE_D%X(I-1))
                    ENDDO
                    DX_WGT_H(BASE)=0.5_EB
                    DX_WGT_H(BASE+NWP)=0.5_EB
                    DO I=1,NWP-1
                        DX_WGT_H(BASE+I)=(ONE_D%X(I)-ONE_D%X(I-1))/(ONE_D%X(I+1)-ONE_D%X(I-1))
                    ENDDO
                    GM%HT1D_DXF_H(IL)=ONE_D%X(1)-ONE_D%X(0)
                    GM%HT1D_DXB_H(IL)=ONE_D%X(NWP)-ONE_D%X(NWP-1)
                ENDIF
                DO I=1,NMATL
                    GLOBAL_MATL = ONE_D%MATL_INDEX(I)
                    LOCAL_MATL = 0
                    DO J=1,GM%HT1D_N_UNIQUE_MATL
                        IF (UNIQUE_MATL_H(J)==GLOBAL_MATL) THEN
                            LOCAL_MATL = J
                            EXIT
                        ENDIF
                    ENDDO
                    IF (LOCAL_MATL==0) THEN
                        GM%HT1D_N_UNIQUE_MATL = GM%HT1D_N_UNIQUE_MATL + 1
                        LOCAL_MATL = GM%HT1D_N_UNIQUE_MATL
                        UNIQUE_MATL_H(LOCAL_MATL) = GLOBAL_MATL
                    ENDIF
                    MATL_INDEX_H(MATL_OFFSET_H(IL)+I-1) = LOCAL_MATL
                    MATL_GLOBAL_INDEX_H(MATL_OFFSET_H(IL)+I-1) = GLOBAL_MATL
                    MATL_COMP_OFFSET_H(MATL_OFFSET_H(IL)+I-1) = COMP_TOTAL + 1
                    GM%HT1D_MATL_COMP_OFFSET_H(MATL_OFFSET_H(IL)+I-1) = COMP_TOTAL + 1
                    MATL_COMP_RHO_H(COMP_TOTAL+1:COMP_TOTAL+NWP+2) = ONE_D%MATL_COMP(I)%RHO(0:NWP+1)
                    COMP_TOTAL = COMP_TOTAL + NWP_CAP_H(IL) + 2
                ENDDO
                IF (LINE_TYPE_H(IL)==0 .AND. ONE_D%PYROLYSIS_MODEL==PYROLYSIS_PREDICTED) THEN
                    DO I=1,NMATL
                        GLOBAL_MATL = ONE_D%MATL_INDEX(I)
                        ML => MATERIAL(GLOBAL_MATL)
                        IF (ML%PYROLYSIS_MODEL/=PYROLYSIS_SOLID) CYCLE
                        IF (PYRO_REACTANT_COMP_H(IL)==0) PYRO_REACTANT_COMP_H(IL) = I
                        IF (ML%N_RESIDUE(1)==1) THEN
                            RESIDUE_MATERIAL = ML%RESIDUE_MATL_INDEX(1,1)
                            DO J=1,NMATL
                                IF (ONE_D%MATL_INDEX(J)==RESIDUE_MATERIAL) THEN
                                    PYRO_RESIDUE_COMP_H(MATL_OFFSET_H(IL)+I-1) = J
                                    EXIT
                                ENDIF
                            ENDDO
                        ENDIF
                    ENDDO
                ENDIF
                DO NL=1,ONE_D%N_LAYERS
                    DO I=1,NMATL
                        DENSITY_ADJUST_H(MATL_LAYER_OFFSET_H(IL)+(NL-1)*NMATL+I-1) = SF%DENSITY_ADJUST_FACTOR(NL,I)
                    ENDDO
                ENDDO
                DO I=0,NWP+1
                    NL = MAX(1,MIN(ONE_D%N_LAYERS,LAYER_INDEX_H(BASE+I)))
                    PACKING_RATIO_H(BASE+I) = SF%PACKING_RATIO(NL)
                ENDDO

                NODE_TOTAL = NODE_TOTAL + NWP_CAP_H(IL) + 2
                MATL_TOTAL = MATL_TOTAL + NMATL
                MATL_LAYER_TOTAL = MATL_LAYER_TOTAL + NMATL*ONE_D%N_LAYERS
            ENDDO

            ! Resolve same-mesh backside lines after all WALL-to-line entries
            ! have been populated. A zero value means that the backside is
            ! remote, absent, or not eligible for this GPU HT1D subset.
            DO IL=1,GM%HT1D_N_LINES
                IF (GM%HT1D_BACK_REMOTE_H(IL)/=0) CYCLE
                IF (BACK_TYPE_H(IL)==0) THEN
                    IF (GM%HT1D_BACK_INDEX_H(IL)<1 .OR. GM%HT1D_BACK_INDEX_H(IL)>SIZE(GM%HT1D_WALL_TO_LINE_H)) CYCLE
                    GM%HT1D_BACK_LINE_H(IL) = GM%HT1D_WALL_TO_LINE_H(GM%HT1D_BACK_INDEX_H(IL))
                ELSE
                    IF (GM%HT1D_BACK_INDEX_H(IL)<1 .OR. GM%HT1D_BACK_INDEX_H(IL)>SIZE(GM%HT1D_THIN_WALL_TO_LINE_H)) CYCLE
                    GM%HT1D_BACK_LINE_H(IL) = GM%HT1D_THIN_WALL_TO_LINE_H(GM%HT1D_BACK_INDEX_H(IL))
                ENDIF
            ENDDO

            ! Front and exposed-back boundary flags come from their respective SURFs.
            DO IL=1,GM%HT1D_N_LINES
                GM%HT1D_DIRICHLET_FRONT_H(IL) = 0
                GM%HT1D_DIRICHLET_BACK_H(IL) = 0
                IF (LINE_TYPE_H(IL)==0) THEN
                    WC => M%WALL(WALL_INDEX_H(IL))
                    SF => SURFACE(WC%SURF_INDEX)
                ELSE
                    TW => M%THIN_WALL(THIN_INDEX_H(IL))
                    SF => SURFACE(TW%SURF_INDEX)
                ENDIF
                GM%HT1D_DIRICHLET_FRONT_H(IL) = MERGE(1,0,SF%DIRICHLET_FRONT)
                IF (GM%HT1D_BACKING_H(IL)==VOID) THEN
                    GM%HT1D_DIRICHLET_BACK_H(IL) = MERGE(1,0,SF%DIRICHLET_BACK)
                ELSEIF (GM%HT1D_BACKING_H(IL)==EXPOSED .AND. GM%HT1D_BACK_LINE_H(IL)>0) THEN
                    IF (LINE_TYPE_H(GM%HT1D_BACK_LINE_H(IL))==0) THEN
                        WC => M%WALL(WALL_INDEX_H(GM%HT1D_BACK_LINE_H(IL)))
                        SF => SURFACE(WC%SURF_INDEX)
                    ELSE
                        TW => M%THIN_WALL(THIN_INDEX_H(GM%HT1D_BACK_LINE_H(IL)))
                        SF => SURFACE(TW%SURF_INDEX)
                    ENDIF
                    GM%HT1D_DIRICHLET_BACK_H(IL) = MERGE(1,0,SF%DIRICHLET_FRONT)
                ELSEIF (GM%HT1D_BACKING_H(IL)==EXPOSED .AND. GM%HT1D_BACK_REMOTE_H(IL)/=0 .AND. &
                    GM%HT1D_BACK_MESH_H(IL)>=1 .AND. GM%HT1D_BACK_MESH_H(IL)<=NMESHES) THEN
                    IF (ALLOCATED(MESHES(GM%HT1D_BACK_MESH_H(IL))%WALL) .AND. &
                        GM%HT1D_BACK_INDEX_H(IL)>=1 .AND. GM%HT1D_BACK_INDEX_H(IL)<= &
                        MESHES(GM%HT1D_BACK_MESH_H(IL))%N_EXTERNAL_WALL_CELLS + &
                        MESHES(GM%HT1D_BACK_MESH_H(IL))%N_INTERNAL_WALL_CELLS) THEN
                        WC => MESHES(GM%HT1D_BACK_MESH_H(IL))%WALL(GM%HT1D_BACK_INDEX_H(IL))
                        IF (WC%SURF_INDEX>=1 .AND. WC%SURF_INDEX<=SIZE(SURFACE)) THEN
                            SF => SURFACE(WC%SURF_INDEX)
                            GM%HT1D_DIRICHLET_BACK_H(IL) = MERGE(1,0,SF%DIRICHLET_FRONT)
                        ENDIF
                    ENDIF
                ENDIF
            ENDDO

            ! Map a remote backside to the combined WALL/THIN_WALL receive
            ! list. The exchange layer copies the time-dependent values before
            ! the solve.
            DO IL=1,GM%HT1D_N_LINES
                IF (GM%HT1D_BACK_REMOTE_H(IL)==0) CYCLE
                IF (GM%HT1D_BACK_MESH_H(IL)<1 .OR. GM%HT1D_BACK_MESH_H(IL)>NMESHES) CYCLE
                IF (PROCESS(GM%HT1D_BACK_MESH_H(IL))==MY_RANK) THEN
                    IF (GM%HT1D_BACK_TYPE_H(IL)==0) THEN
                        IF (.NOT.ALLOCATED(MESHES(GM%HT1D_BACK_MESH_H(IL))%WALL)) CYCLE
                        IF (GM%HT1D_BACK_INDEX_H(IL)<1 .OR. GM%HT1D_BACK_INDEX_H(IL)> &
                            MESHES(GM%HT1D_BACK_MESH_H(IL))%N_EXTERNAL_WALL_CELLS + &
                            MESHES(GM%HT1D_BACK_MESH_H(IL))%N_INTERNAL_WALL_CELLS) CYCLE
                    ELSE
                        IF (.NOT.ALLOCATED(MESHES(GM%HT1D_BACK_MESH_H(IL))%THIN_WALL)) CYCLE
                        IF (GM%HT1D_BACK_INDEX_H(IL)<1 .OR. GM%HT1D_BACK_INDEX_H(IL)> &
                            MESHES(GM%HT1D_BACK_MESH_H(IL))%N_THIN_WALL_CELLS) CYCLE
                    ENDIF
                    GM%HT1D_BACKSIDE_VALID_H(IL) = 1
                    CYCLE
                ENDIF
                IF (.NOT.ALLOCATED(M%OMESH)) CYCLE
                N_WALL_RECV = M%OMESH(GM%HT1D_BACK_MESH_H(IL))%WALL_RECV_BUFFER%N_ITEMS
                IF (GM%HT1D_BACK_TYPE_H(IL)==0) THEN
                    IF (.NOT.ALLOCATED(M%OMESH(GM%HT1D_BACK_MESH_H(IL))%WALL_RECV_BUFFER%ITEM_INDEX)) CYCLE
                    DO SLOT=1,N_WALL_RECV
                        IF (M%OMESH(GM%HT1D_BACK_MESH_H(IL))%WALL_RECV_BUFFER%ITEM_INDEX(SLOT)==GM%HT1D_BACK_INDEX_H(IL)) THEN
                            GM%HT1D_BACK_SLOT_H(IL) = SLOT
                            IF (ALLOCATED(GPU_MESHES(NM)%OMESH(GM%HT1D_BACK_MESH_H(IL))%HT1D_RECV_PKG_D)) &
                                GM%HT1D_BACKSIDE_VALID_H(IL) = 1
                            EXIT
                        ENDIF
                    ENDDO
                ELSE
                    IF (.NOT.ALLOCATED(M%OMESH(GM%HT1D_BACK_MESH_H(IL))%THIN_WALL_RECV_BUFFER%ITEM_INDEX)) CYCLE
                    DO SLOT=1,M%OMESH(GM%HT1D_BACK_MESH_H(IL))%THIN_WALL_RECV_BUFFER%N_ITEMS
                        IF (M%OMESH(GM%HT1D_BACK_MESH_H(IL))%THIN_WALL_RECV_BUFFER%ITEM_INDEX(SLOT)==GM%HT1D_BACK_INDEX_H(IL)) THEN
                            GM%HT1D_BACK_SLOT_H(IL) = N_WALL_RECV + SLOT
                            IF (ALLOCATED(GPU_MESHES(NM)%OMESH(GM%HT1D_BACK_MESH_H(IL))%HT1D_RECV_PKG_D)) &
                                GM%HT1D_BACKSIDE_VALID_H(IL) = 1
                            EXIT
                        ENDIF
                    ENDDO
                ENDIF
            ENDDO

            ALLOCATE(MATL_RHO_S_H(1:GM%HT1D_N_UNIQUE_MATL),MATL_H_H(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(MATL_SHRINK_H(GM%HT1D_N_UNIQUE_MATL),MATL_SWELL_H(GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(MATL_K_S_H(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(MATL_C_S_H(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(PYRO_GAS_INDEX_H(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(PYRO_A_H(1:GM%HT1D_N_UNIQUE_MATL),PYRO_E_H(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(PYRO_N_S_H(1:GM%HT1D_N_UNIQUE_MATL),PYRO_N_T_H(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(PYRO_MAX_RATE_H(1:GM%HT1D_N_UNIQUE_MATL),PYRO_NU_GAS_H(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(PYRO_ADJUST_H(1:GM%HT1D_N_UNIQUE_MATL),PYRO_NU_RESIDUE_H(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(PYRO_H_R_H(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            PYRO_GAS_INDEX_H = 0
            PYRO_A_H = 0._EB
            PYRO_E_H = 0._EB
            PYRO_N_S_H = 0._EB
            PYRO_N_T_H = 0._EB
            PYRO_MAX_RATE_H = 0._EB
            PYRO_NU_GAS_H = 0._EB
            PYRO_ADJUST_H = 0._EB
            PYRO_NU_RESIDUE_H = 0._EB
            PYRO_H_R_H = 0._EB
            DO I=1,GM%HT1D_N_UNIQUE_MATL
                GLOBAL_MATL = UNIQUE_MATL_H(I)
                MATL_RHO_S_H(I) = MATERIAL(GLOBAL_MATL)%RHO_S
                MATL_H_H(:,I) = MATERIAL(GLOBAL_MATL)%H(0:I_MAX_TEMP)
                MATL_SHRINK_H(I) = MERGE(1,0,MATERIAL(GLOBAL_MATL)%ALLOW_SHRINKING)
                MATL_SWELL_H(I) = MERGE(1,0,MATERIAL(GLOBAL_MATL)%ALLOW_SWELLING)
                MATL_K_S_H(:,I) = MATERIAL(GLOBAL_MATL)%K_S(0:I_MAX_TEMP)
                MATL_C_S_H(:,I) = MATERIAL(GLOBAL_MATL)%C_S(0:I_MAX_TEMP)
                ML => MATERIAL(GLOBAL_MATL)
                IF (ML%PYROLYSIS_MODEL/=PYROLYSIS_SOLID) CYCLE
                PYRO_A_H(I) = ML%A(1)
                PYRO_E_H(I) = ML%E(1)
                PYRO_N_S_H(I) = ML%N_S(1)
                PYRO_N_T_H(I) = ML%N_T(1)
                PYRO_MAX_RATE_H(I) = ML%MAX_REACTION_RATE(1)
                PYRO_H_R_H(:,I) = ML%H_R(1,0:I_MAX_TEMP)
                DO J=1,N_TRACKED_SPECIES
                    IF (ML%NU_GAS(J,1)<=TWO_EPSILON_EB) CYCLE
                    PYRO_GAS_INDEX_H(I) = J
                    PYRO_NU_GAS_H(I) = ML%NU_GAS(J,1)
                    PYRO_ADJUST_H(I) = ML%ADJUST_BURN_RATE(J,1)
                    EXIT
                ENDDO
                IF (ML%N_RESIDUE(1)==1) THEN
                    RESIDUE_MATERIAL = ML%RESIDUE_MATL_INDEX(1,1)
                    PYRO_NU_RESIDUE_H(I) = ML%NU_RESIDUE(1,1)
                ENDIF
            ENDDO

            ! Cache node properties when every material table is temperature independent.
            STATIC_TABLE = .TRUE.
            DO I=1,GM%HT1D_N_UNIQUE_MATL
                DO ITMP=1,I_MAX_TEMP
                    IF (MATL_K_S_H(ITMP,I)/=MATL_K_S_H(0,I)) STATIC_TABLE = .FALSE.
                    IF (MATL_C_S_H(ITMP,I)/=MATL_C_S_H(0,I)) STATIC_TABLE = .FALSE.
                ENDDO
                IF (PYRO_GAS_INDEX_H(I)>0) STATIC_TABLE = .FALSE.
            ENDDO
            GM%HT1D_STATIC_MATERIALS = STATIC_TABLE

            ALLOCATE(GM%HT1D_WALL_INDEX_D(1:GM%HT1D_N_LINES),GM%HT1D_OD_INDEX_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_LINE_TYPE_D(1:GM%HT1D_N_LINES),GM%HT1D_THIN_INDEX_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_B1_INDEX_D(1:GM%HT1D_N_LINES),GM%HT1D_BC_INDEX_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_SURF_INDEX_D(1:GM%HT1D_N_LINES),GM%HT1D_IEC_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_HT_DIM_D(1:GM%HT1D_N_LINES),GM%HT1D_LINE_ELIGIBLE_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_IOR_D(1:GM%HT1D_N_LINES),GM%HT1D_BACK_INDEX_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACK_MESH_D(1:GM%HT1D_N_LINES),GM%HT1D_BACK_LINE_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_BACK_REMOTE_D(1:GM%HT1D_N_LINES),GM%HT1D_BACK_TYPE_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACK_SLOT_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_BACKSIDE_VALID_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_NODE_OFFSET_D(1:GM%HT1D_N_LINES),GM%HT1D_NWP_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_NWP_CAP_D(1:GM%HT1D_N_LINES),GM%HT1D_N_LAYER_CELLS_MAX_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_COEFF_VALID_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_MATL_VALID_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_MATL_OFFSET_D(1:GM%HT1D_N_LINES),GM%HT1D_N_MATL_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_LAYER_INDEX_D(1:GM%HT1D_N_NODES),GM%HT1D_MATL_INDEX_D(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(GM%HT1D_MATL_GLOBAL_INDEX_D(1:GM%HT1D_N_MATL_TOTAL),GM%HT1D_MATL_COMP_OFFSET_D(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(GM%HT1D_MATL_LAYER_OFFSET_D(1:GM%HT1D_N_LINES),GM%HT1D_N_LAYERS_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_N_LAYER_CELLS_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_N_LAYER_CELLS_MAX_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_N_LAYER_CELLS_H(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_LAYER_THICKNESS_H(MAX_LAYERS,GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_X_D(1:GM%HT1D_N_NODES),GM%HT1D_DX_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_RDX_D(1:GM%HT1D_N_NODES),GM%HT1D_RDXN_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_DX_WGT_D(1:GM%HT1D_N_NODES),GM%HT1D_TMP_D(1:GM%HT1D_N_NODES), &
                GM%HT1D_OLD_TMP_D(1:GM%HT1D_N_NODES),GM%HT1D_DELTA_TMP_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_MATL_COMP_RHO_D(1:GM%HT1D_N_MATL_COMP_VALUES),GM%HT1D_DENSITY_ADJUST_D(1:GM%HT1D_N_MATL_LAYER_VALUES))
            ALLOCATE(GM%HT1D_PYRO_REACTANT_COMP_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_PYRO_RESIDUE_COMP_D(1:GM%HT1D_N_MATL_TOTAL))
            ALLOCATE(GM%HT1D_PACKING_RATIO_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_MATL_RHO_S_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_MATL_SHRINK_D(GM%HT1D_N_UNIQUE_MATL),GM%HT1D_MATL_SWELL_D(GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_MIN_THICKNESS_D(GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_MIN_DIFFUSIVITY_D(GM%HT1D_N_LINES),GM%HT1D_STRETCH_FACTOR_D(GM%HT1D_N_LINES), &
                GM%HT1D_CELL_SIZE_FACTOR_D(GM%HT1D_N_LINES),GM%HT1D_CELL_SIZE_D(GM%HT1D_N_LINES), &
                GM%HT1D_SMALLEST_CELL_SIZE_D(GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_LAYER_THICKNESS_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_MIN_LAYER_THICKNESS_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_MIN_DIFFUSIVITY_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_STRETCH_FACTOR_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_CELL_SIZE_FACTOR_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_CELL_SIZE_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_SMALLEST_CELL_SIZE_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES), &
                GM%HT1D_PACKING_RATIO_LAYER_D(MAX_LAYERS,GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_REMAP_X_D(GM%HT1D_N_NODES),GM%HT1D_REMAP_DX_D(GM%HT1D_N_NODES), &
                GM%HT1D_REMAP_TMP_D(GM%HT1D_N_NODES),GM%HT1D_REMAP_Q_S_D(GM%HT1D_N_NODES), &
                GM%HT1D_REMAP_Q_BASE_D(GM%HT1D_N_NODES), &
                GM%HT1D_REMAP_MATL_COMP_RHO_D(GM%HT1D_N_MATL_COMP_VALUES))
            ALLOCATE(GM%HT1D_MATL_K_S_D(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_MATL_C_S_D(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_MATL_H_D(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_GAS_INDEX_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_A_D(1:GM%HT1D_N_UNIQUE_MATL),GM%HT1D_PYRO_E_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_N_S_D(1:GM%HT1D_N_UNIQUE_MATL),GM%HT1D_PYRO_N_T_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_MAX_RATE_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_NU_GAS_D(1:GM%HT1D_N_UNIQUE_MATL),GM%HT1D_PYRO_ADJUST_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_NU_RESIDUE_D(1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_PYRO_H_R_D(0:I_MAX_TEMP,1:GM%HT1D_N_UNIQUE_MATL))
            ALLOCATE(GM%HT1D_K_NODE_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_K_S_D(1:GM%HT1D_N_NODES),GM%HT1D_RHO_C_S_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_Q_S_D(1:GM%HT1D_N_NODES),GM%HT1D_Q_BASE_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_AAS_D(1:GM%HT1D_N_NODES),GM%HT1D_BBS_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_DDS_D(1:GM%HT1D_N_NODES),GM%HT1D_CCS_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_DDT_D(1:GM%HT1D_N_NODES))
            ALLOCATE(GM%HT1D_RFACF2_D(1:GM%HT1D_N_LINES),GM%HT1D_QDXKF_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_RFACB2_D(1:GM%HT1D_N_LINES),GM%HT1D_QDXKB_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_DT_SUB_D(1:GM%HT1D_N_LINES),GM%HT1D_DT_FO_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_DT_BC_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_DXF_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_DXB_D(1:GM%HT1D_N_LINES),GM%HT1D_HTCF_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_TIME_STEP_FACTOR_D(1:GM%HT1D_N_LINES),GM%HT1D_DELTA_TMP_MAX_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_HTCB_D(1:GM%HT1D_N_LINES),GM%HT1D_TMP_G_F_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_TMP_G_B_D(1:GM%HT1D_N_LINES),GM%HT1D_TMP_F_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_TMP_B_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_TMP_BACK_D(1:GM%HT1D_N_LINES),GM%HT1D_RAMP_TMP_BACK_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_H_FIXED_B_D(GM%HT1D_N_LINES),GM%HT1D_TMP_G_BACK_D(GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_RAMP_H_FIXED_B_D(GM%HT1D_N_LINES),GM%HT1D_RAMP_TMP_G_BACK_D(GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_Q_LIQUID_F_D(1:GM%HT1D_N_LINES),GM%HT1D_Q_LIQUID_B_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_T_BC_SUB_D(1:GM%HT1D_N_LINES),GM%HT1D_Q_CON_ACCUM_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_Q_RAD_ACCUM_D(1:GM%HT1D_N_LINES),GM%HT1D_LINE_ACTIVE_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_Q_RAD_IN_F_D(1:GM%HT1D_N_LINES),GM%HT1D_Q_RAD_IN_B_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_EMISSIVITY_F_D(1:GM%HT1D_N_LINES),GM%HT1D_EMISSIVITY_B_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_RAD_FRONT_D(1:GM%HT1D_N_LINES),GM%HT1D_RAD_BACK_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_DIRICHLET_FRONT_D(1:GM%HT1D_N_LINES),GM%HT1D_DIRICHLET_BACK_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_THIN_WALL_M_D(MAX(1,TOTAL_THIN)),GM%HT1D_THIN_WALL_P_D(MAX(1,TOTAL_THIN)), &
                GM%HT1D_LINE_K_D(1:GM%HT1D_N_LINES))
            ALLOCATE(GM%HT1D_THIN_TMP_G_D(1:GM%HT1D_N_LINES),GM%HT1D_THIN_HTC_D(1:GM%HT1D_N_LINES), &
                GM%HT1D_THIN_Q_RAD_IN_D(1:GM%HT1D_N_LINES))

            ! Transfer the fixed line maps and initial state to the device.
            GM%HT1D_WALL_INDEX_D = WALL_INDEX_H
            GM%HT1D_THIN_WALL_TO_LINE_D = GM%HT1D_THIN_WALL_TO_LINE_H
            GM%HT1D_OD_INDEX_D = OD_INDEX_H
            GM%HT1D_LINE_TYPE_D = LINE_TYPE_H
            GM%HT1D_THIN_INDEX_D = THIN_INDEX_H
            GM%HT1D_B1_INDEX_D = B1_INDEX_H
            GM%HT1D_BC_INDEX_D = BC_INDEX_H
            GM%HT1D_SURF_INDEX_D = SURF_INDEX_H
            GM%HT1D_IEC_D = IEC_H
            GM%HT1D_IOR_D = IOR_H
            GM%HT1D_HT_DIM_D = HT_DIM_H
            GM%HT1D_BACK_TYPE_D = BACK_TYPE_H
            GM%HT1D_THIN_WALL_M_D = THIN_WALL_M_H
            GM%HT1D_THIN_WALL_P_D = THIN_WALL_P_H
            GM%HT1D_LINE_K_D = LINE_K_H
            GM%HT1D_THIN_TMP_G_D = 0._EB
            GM%HT1D_THIN_HTC_D = 0._EB
            GM%HT1D_THIN_Q_RAD_IN_D = 0._EB
            GM%HT1D_DIRICHLET_FRONT_D = GM%HT1D_DIRICHLET_FRONT_H
            GM%HT1D_DIRICHLET_BACK_D = GM%HT1D_DIRICHLET_BACK_H
            GM%HT1D_TMP_BACK_D = TMP_BACK_H
            GM%HT1D_RAMP_TMP_BACK_D = RAMP_TMP_BACK_H
            GM%HT1D_LINE_ELIGIBLE_D = 0
            GM%HT1D_BACK_INDEX_D = BACK_INDEX_H
            GM%HT1D_BACK_MESH_D = BACK_MESH_H
            GM%HT1D_BACK_LINE_D = GM%HT1D_BACK_LINE_H
            GM%HT1D_BACK_REMOTE_D = GM%HT1D_BACK_REMOTE_H
            GM%HT1D_BACK_SLOT_D = GM%HT1D_BACK_SLOT_H
            GM%HT1D_BACKSIDE_VALID_D = GM%HT1D_BACKSIDE_VALID_H
            GM%HT1D_BACKING_D = GM%HT1D_BACKING_H
            GM%HT1D_BACK_TYPE_D = GM%HT1D_BACK_TYPE_H
            GM%HT1D_NODE_OFFSET_D = NODE_OFFSET_H
            GM%HT1D_NWP_D = NWP_H
            GM%HT1D_NWP_CAP_D = NWP_CAP_H
            GM%HT1D_NWP_CAP_H = NWP_CAP_H
            GM%HT1D_N_LAYER_CELLS_MAX_D = N_LAYER_CELLS_MAX_H
            GM%HT1D_DXF_D = GM%HT1D_DXF_H
            GM%HT1D_DXB_D = GM%HT1D_DXB_H
            GM%HT1D_TIME_STEP_FACTOR_D = TIME_STEP_FACTOR_H
            GM%HT1D_DELTA_TMP_MAX_D = DELTA_TMP_MAX_H
            GM%HT1D_RAD_FRONT_H = 0
            GM%HT1D_RAD_BACK_H = 0
            GM%HT1D_COEFF_VALID_D = 0
            GM%HT1D_MATL_VALID_D = 0
            GM%HT1D_MATL_OFFSET_D = MATL_OFFSET_H
            GM%HT1D_N_MATL_D = N_MATL_H
            GM%HT1D_MATL_OFFSET_H = MATL_OFFSET_H
            GM%HT1D_N_MATL_H = N_MATL_H
            GM%HT1D_LAYER_INDEX_D = LAYER_INDEX_H
            GM%HT1D_MATL_INDEX_D = MATL_INDEX_H
            GM%HT1D_MATL_GLOBAL_INDEX_D = MATL_GLOBAL_INDEX_H
            GM%HT1D_MATL_COMP_OFFSET_D = MATL_COMP_OFFSET_H
            GM%HT1D_MATL_COMP_OFFSET_H = MATL_COMP_OFFSET_H
            GM%HT1D_MATL_LAYER_OFFSET_D = MATL_LAYER_OFFSET_H
            GM%HT1D_N_LAYERS_D = N_LAYERS_H
            GM%HT1D_N_LAYER_CELLS_D = N_LAYER_CELLS_LAYER_H
            GM%HT1D_N_LAYER_CELLS_MAX_LAYER_D = N_LAYER_CELLS_MAX_LAYER_H
            GM%HT1D_LAYER_THICKNESS_D = LAYER_THICKNESS_H
            GM%HT1D_N_LAYER_CELLS_H = N_LAYER_CELLS_LAYER_H
            GM%HT1D_LAYER_THICKNESS_H = LAYER_THICKNESS_H
            GM%HT1D_MIN_LAYER_THICKNESS_D = MIN_LAYER_THICKNESS_LAYER_H
            GM%HT1D_MIN_DIFFUSIVITY_LAYER_D = MIN_DIFFUSIVITY_LAYER_H
            GM%HT1D_STRETCH_FACTOR_LAYER_D = STRETCH_FACTOR_LAYER_H
            GM%HT1D_CELL_SIZE_FACTOR_LAYER_D = CELL_SIZE_FACTOR_LAYER_H
            GM%HT1D_CELL_SIZE_LAYER_D = CELL_SIZE_LAYER_H
            GM%HT1D_SMALLEST_CELL_SIZE_LAYER_D = SMALLEST_CELL_SIZE_LAYER_H
            GM%HT1D_PACKING_RATIO_LAYER_D = PACKING_RATIO_LAYER_H
            GM%HT1D_X_D = X_H
            GM%HT1D_DX_D = DX_H
            GM%HT1D_RDX_D = RDX_H
            GM%HT1D_RDXN_D = RDXN_H
            GM%HT1D_DX_WGT_D = DX_WGT_H
            GM%HT1D_TMP_D = TMP_H
            GM%HT1D_OLD_TMP_D = TMP_H
            GM%HT1D_DELTA_TMP_D = 0._EB
            GM%HT1D_MATL_COMP_RHO_D = MATL_COMP_RHO_H
            GM%HT1D_MATL_COMP_RHO_H = MATL_COMP_RHO_H
            GM%HT1D_PYRO_REACTANT_COMP_H = PYRO_REACTANT_COMP_H
            GM%HT1D_PYRO_RESIDUE_COMP_H = PYRO_RESIDUE_COMP_H
            GM%HT1D_PYRO_REACTANT_COMP_D = PYRO_REACTANT_COMP_H
            GM%HT1D_PYRO_RESIDUE_COMP_D = PYRO_RESIDUE_COMP_H
            GM%HT1D_HAS_PREDICTED_PYROLYSIS = ANY(PYRO_REACTANT_COMP_H>0)
            GM%HT1D_DENSITY_ADJUST_D = DENSITY_ADJUST_H
            GM%HT1D_PACKING_RATIO_D = PACKING_RATIO_H
            GM%HT1D_MATL_RHO_S_D = MATL_RHO_S_H
            GM%HT1D_MATL_SHRINK_D = MATL_SHRINK_H
            GM%HT1D_MATL_SWELL_D = MATL_SWELL_H
            GM%HT1D_MIN_THICKNESS_D = MIN_THICKNESS_H
            GM%HT1D_MIN_DIFFUSIVITY_D = MIN_DIFFUSIVITY_H
            GM%HT1D_STRETCH_FACTOR_D = STRETCH_FACTOR_H
            GM%HT1D_CELL_SIZE_FACTOR_D = CELL_SIZE_FACTOR_H
            GM%HT1D_CELL_SIZE_D = CELL_SIZE_H
            GM%HT1D_SMALLEST_CELL_SIZE_D = SMALLEST_CELL_SIZE_H
            GM%HT1D_MATL_K_S_D = MATL_K_S_H
            GM%HT1D_MATL_C_S_D = MATL_C_S_H
            GM%HT1D_MATL_H_D = MATL_H_H
            GM%HT1D_PYRO_GAS_INDEX_D = PYRO_GAS_INDEX_H
            GM%HT1D_PYRO_A_D = PYRO_A_H
            GM%HT1D_PYRO_E_D = PYRO_E_H
            GM%HT1D_PYRO_N_S_D = PYRO_N_S_H
            GM%HT1D_PYRO_N_T_D = PYRO_N_T_H
            GM%HT1D_PYRO_MAX_RATE_D = PYRO_MAX_RATE_H
            GM%HT1D_PYRO_NU_GAS_D = PYRO_NU_GAS_H
            GM%HT1D_PYRO_ADJUST_D = PYRO_ADJUST_H
            GM%HT1D_PYRO_NU_RESIDUE_D = PYRO_NU_RESIDUE_H
            GM%HT1D_PYRO_H_R_D = PYRO_H_R_H
            GM%HT1D_K_NODE_D = 0._EB
            GM%HT1D_TMP_H = TMP_H
            GM%HT1D_Q_S_H = 0._EB
            GM%HT1D_Q_CON_ACCUM_H = 0._EB
            GM%HT1D_Q_RAD_ACCUM_H = 0._EB
            DO IL=1,GM%HT1D_N_LINES
                BASE = GM%HT1D_NODE_OFFSET_H(IL)
                NWP = GM%HT1D_NWP_H(IL)
                GM%HT1D_TMP_B_H(IL) = 0.5_EB*(TMP_H(BASE+NWP)+TMP_H(BASE+NWP+1))
            ENDDO
            DO IL=1,GM%HT1D_N_LINES
                IW = WALL_INDEX_H(IL)
                IF (LINE_TYPE_H(IL)==0) THEN
                    WC => M%WALL(IW)
                    ONE_D => M%BOUNDARY_ONE_D(WC%OD_INDEX)
                ELSE
                    ITW = THIN_INDEX_H(IL)
                    TW => M%THIN_WALL(ITW)
                    ONE_D => M%BOUNDARY_ONE_D(TW%OD_INDEX)
                ENDIF
                BASE = GM%HT1D_NODE_OFFSET_H(IL)
                DO I=1,GM%HT1D_NWP_H(IL)
                    NL = MAX(1,MIN(ONE_D%N_LAYERS,LAYER_INDEX_H(BASE+I)))
                    IF (ALLOCATED(ONE_D%HEAT_SOURCE)) GM%HT1D_Q_S_H(BASE+I) = ONE_D%HEAT_SOURCE(NL)
                ENDDO
            ENDDO
            GM%HT1D_K_S_D = 0._EB
            GM%HT1D_RHO_C_S_D = 0._EB
            GM%HT1D_Q_S_D = GM%HT1D_Q_S_H
            GM%HT1D_Q_BASE_D = GM%HT1D_Q_S_H
            GM%HT1D_AAS_D = 0._EB
            GM%HT1D_BBS_D = 0._EB
            GM%HT1D_DDS_D = 0._EB
            GM%HT1D_CCS_D = 0._EB
            GM%HT1D_DDT_D = 0._EB
            GM%HT1D_RFACF2_D = 0._EB
            GM%HT1D_QDXKF_D = 0._EB
            GM%HT1D_RFACB2_D = 0._EB
            GM%HT1D_QDXKB_D = 0._EB
            GM%HT1D_DT_FO_D = 0._EB
            GM%HT1D_DT_BC_D = 0._EB
            GM%HT1D_T_BC_SUB_D = 0._EB
            GM%HT1D_Q_CON_ACCUM_D = 0._EB
            GM%HT1D_Q_RAD_ACCUM_D = 0._EB
            GM%HT1D_LINE_ACTIVE_D = 0
            GM%HT1D_TMP_B_D = GM%HT1D_TMP_B_H
            GM%HT1D_H_FIXED_B_D = H_FIXED_B_H
            GM%HT1D_TMP_G_BACK_D = TMP_G_BACK_H
            GM%HT1D_RAMP_H_FIXED_B_D = RAMP_H_FIXED_B_H
            GM%HT1D_RAMP_TMP_G_BACK_D = RAMP_TMP_G_BACK_H
            GM%HT1D_EMISSIVITY_B_D = EMISSIVITY_B_H
            GM%HT1D_EMISSIVITY_F_D = EMISSIVITY_F_H

            IF (GM%HT1D_STATIC_MATERIALS) THEN
                ! Cache invariant node properties and the Fourier limit on the device.
                GM%HT1D_MATL_VALID_D = 1
                CALL HT1D_BUILD_MATERIAL_PROPERTIES_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_MATL_OFFSET_D,GM%HT1D_N_MATL_D,GM%HT1D_LAYER_INDEX_D, &
                    GM%HT1D_MATL_INDEX_D,GM%HT1D_MATL_COMP_OFFSET_D,GM%HT1D_MATL_COMP_RHO_D,GM%HT1D_MATL_LAYER_OFFSET_D, &
                    GM%HT1D_DENSITY_ADJUST_D,GM%HT1D_PACKING_RATIO_D,GM%HT1D_MATL_RHO_S_D,GM%HT1D_MATL_K_S_D, &
                    GM%HT1D_MATL_C_S_D,GM%HT1D_TMP_D,GM%HT1D_DX_WGT_D,GM%HT1D_K_NODE_D,GM%HT1D_K_S_D, &
                    GM%HT1D_RHO_C_S_D,GM%HT1D_MATL_VALID_D,I_MAX_TEMP)
                CALL GPU_WAIT(GM%STRM)
                CALL HT1D_BUILD_FO_LIMIT_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_DX_D,GM%HT1D_K_S_D,GM%HT1D_RHO_C_S_D, &
                    GM%HT1D_DT_FO_D,MERGE(1,0,CHECK_FO))
                CALL GPU_WAIT(GM%STRM)
                GM%HT1D_STATIC_PROPERTIES_INITIALIZED = .TRUE.
            ENDIF

            DEALLOCATE(WALL_INDEX_H,THIN_INDEX_H,LINE_TYPE_H,OD_INDEX_H,B1_INDEX_H,BC_INDEX_H,SURF_INDEX_H,IEC_H,IOR_H,HT_DIM_H)
            DEALLOCATE(MATL_SHRINK_H,MATL_SWELL_H,MIN_THICKNESS_H)
            DEALLOCATE(H_FIXED_B_H,TMP_G_BACK_H,TMP_BACK_H,EMISSIVITY_B_H,EMISSIVITY_F_H,RAMP_H_FIXED_B_H,RAMP_TMP_G_BACK_H,RAMP_TMP_BACK_H)
            DEALLOCATE(THIN_WALL_M_H,THIN_WALL_P_H,LINE_K_H)
            DEALLOCATE(BACK_INDEX_H,BACK_MESH_H,BACK_TYPE_H,NODE_OFFSET_H,NWP_H,NWP_CAP_H,N_LAYER_CELLS_MAX_H, &
                MIN_DIFFUSIVITY_H,STRETCH_FACTOR_H,CELL_SIZE_FACTOR_H,CELL_SIZE_H,SMALLEST_CELL_SIZE_H)
            DEALLOCATE(MATL_OFFSET_H,N_MATL_H,MATL_LAYER_OFFSET_H,N_LAYERS_H,LAYER_INDEX_H,MATL_INDEX_H,MATL_GLOBAL_INDEX_H, &
                MATL_COMP_OFFSET_H,UNIQUE_MATL_H,X_H,DX_H,RDX_H,RDXN_H,DX_WGT_H,TMP_H,MATL_COMP_RHO_H,DENSITY_ADJUST_H, &
                PACKING_RATIO_H,MATL_RHO_S_H,MATL_K_S_H,MATL_C_S_H,MATL_H_H,TIME_STEP_FACTOR_H,DELTA_TMP_MAX_H)
        END SUBROUTINE INITIALIZE_GPU_HT1D


        LOGICAL FUNCTION HT1D_GPU_WALL_ACTIVE(NM,WALL_INDEX)
            INTEGER, INTENT(IN) :: NM,WALL_INDEX
            INTEGER :: LINE
            TYPE(GPU_MESH_TYPE), POINTER :: GM

            HT1D_GPU_WALL_ACTIVE = .FALSE.
            GM => GPU_MESHES(NM)
            IF (.NOT.GM%HT1D_INITIALIZED .OR. .NOT.ALLOCATED(GM%HT1D_WALL_TO_LINE_H)) RETURN
            IF (WALL_INDEX<1 .OR. WALL_INDEX>SIZE(GM%HT1D_WALL_TO_LINE_H)) RETURN
            LINE = GM%HT1D_WALL_TO_LINE_H(WALL_INDEX)
            IF (LINE<1 .OR. LINE>GM%HT1D_N_LINES) RETURN
            IF (GM%HT1D_BACK_REMOTE_H(LINE)/=0) THEN
                IF (.NOT.ALLOCATED(GM%HT1D_BACKSIDE_VALID_H)) RETURN
                IF (GM%HT1D_BACKSIDE_VALID_H(LINE)==0) RETURN
            ENDIF
            ! An exposed backside may be either another GPU HT1D line or a
            ! regular thin WALL (for example FIRE in cabinet_06). The latter
            ! uses the ordinary device wall arrays directly.
            IF (GM%HT1D_BACKING_H(LINE)==EXPOSED .AND. GM%HT1D_BACK_INDEX_H(LINE)<=0) RETURN
            HT1D_GPU_WALL_ACTIVE = .TRUE.
        END FUNCTION HT1D_GPU_WALL_ACTIVE

        LOGICAL FUNCTION HT1D_GPU_THIN_WALL_ACTIVE(NM,THIN_INDEX)
            INTEGER, INTENT(IN) :: NM,THIN_INDEX
            INTEGER :: LINE
            TYPE(GPU_MESH_TYPE), POINTER :: GM

            HT1D_GPU_THIN_WALL_ACTIVE = .FALSE.
            GM => GPU_MESHES(NM)
            IF (.NOT.GM%HT1D_INITIALIZED .OR. .NOT.ALLOCATED(GM%HT1D_THIN_WALL_TO_LINE_H)) RETURN
            IF (THIN_INDEX<1 .OR. THIN_INDEX>SIZE(GM%HT1D_THIN_WALL_TO_LINE_H)) RETURN
            LINE = GM%HT1D_THIN_WALL_TO_LINE_H(THIN_INDEX)
            IF (LINE<1 .OR. LINE>GM%HT1D_N_LINES) RETURN
            IF (GM%HT1D_BACK_REMOTE_H(LINE)/=0) THEN
                IF (.NOT.ALLOCATED(GM%HT1D_BACKSIDE_VALID_H)) RETURN
                IF (GM%HT1D_BACKSIDE_VALID_H(LINE)==0) RETURN
            ENDIF
            IF (GM%HT1D_BACKING_H(LINE)==EXPOSED .AND. GM%HT1D_BACK_INDEX_H(LINE)<=0) RETURN
            HT1D_GPU_THIN_WALL_ACTIVE = .TRUE.
        END FUNCTION HT1D_GPU_THIN_WALL_ACTIVE

        SUBROUTINE SOLID_HEAT_TRANSFER_GPU(NM,T,DT_BC,TMPMIN_IN,TMPMAX_IN,RADIATION_FLAG)
            INTEGER, INTENT(IN) :: NM,RADIATION_FLAG
            REAL(EB), INTENT(IN) :: T,DT_BC,TMPMIN_IN,TMPMAX_IN

            INTEGER :: GRDD,ISUB,MAX_SUBSTEPS
            TYPE(GPU_MESH_TYPE), POINTER :: GM

            IF (DT_BC<=TWO_EPSILON_EB) RETURN
            GM => GPU_MESHES(NM)
            IF (.NOT.GM%HT1D_INITIALIZED .OR. GM%HT1D_N_LINES<=0) RETURN
            IF (.NOT.ALLOCATED(GM%HT1D_WALL_INDEX_D)) RETURN

            ! Advance the device-resident line state using the cached index maps.
            GRDD = (GM%HT1D_N_LINES+HT1D_THREADS-1)/HT1D_THREADS
            CALL HT1D_COPY_STATE_GPU<<<(GM%HT1D_N_NODES+HT1D_THREADS-1)/HT1D_THREADS,HT1D_THREADS,0,GM%STRM>>>( &
                GM%HT1D_N_NODES,GM%HT1D_TMP_D,GM%HT1D_OLD_TMP_D)
            CALL HT1D_COMPUTE_HTC_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%WALL_UB,GM%HT1D_WALL_INDEX_D, &
                GM%WALL_TOPO_AOS,GM%WALL_SF_INDEX,SF_THERMAL_BC_INDEX,SF_H_FIXED,SF_CONV_LENGTH,GM%WALL_RDN,GM%WALL_U_TANG, &
                GM%WALL_TMP_G,GM%WALL_TMP_F,GM%WALL_RHO_G,GM%WALL_ZZ_G_WORKD,MU_RSQMW_ZD,K_RSQMW_ZD,RSQ_MW_ZD, &
                GM%WALL_HEAT_TRANS_COEF,GRAV,PR_AIR,N_TRACKED_SPECIES,I_MAX_TEMP)
            CALL HT1D_LOAD_THIN_BOUNDARY_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_LINE_TYPE_D,GM%HT1D_THIN_INDEX_D, &
                GM%HT1D_THIN_WALL_M_D,GM%HT1D_THIN_WALL_P_D,GM%WALL_TMP_G,GM%WALL_HEAT_TRANS_COEF,GM%WALL_Q_RAD_IN, &
                GM%HT1D_THIN_TMP_G_D,GM%HT1D_THIN_HTC_D,GM%HT1D_THIN_Q_RAD_IN_D)
            CALL HT1D_LOAD_BOUNDARY_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_WALL_INDEX_D, &
                GM%HT1D_BACK_INDEX_D,GM%HT1D_BACK_LINE_D,GM%HT1D_BACK_MESH_D,GM%HT1D_BACK_REMOTE_D, &
                GM%HT1D_BACKSIDE_VALID_D,GM%HT1D_BACKING_D,GM%HT1D_LINE_TYPE_D,GM%HT1D_BACK_TYPE_D,GM%HT1D_NODE_OFFSET_D, &
                GM%HT1D_NWP_D,GM%HT1D_TMP_D,GM%HT1D_LINE_K_D,GM%HT1D_THIN_TMP_G_D,GM%HT1D_THIN_HTC_D,GM%HT1D_THIN_Q_RAD_IN_D, &
                GM%WALL_TOPO_AOS,GM%WALL_TMP_G,GM%WALL_TMP_F, &
                GM%WALL_HEAT_TRANS_COEF,GM%WALL_Q_RAD_IN,GM%WALL_EMISSIVITY,GM%TMP_0D, &
                GM%HT1D_TMP_G_F_D,GM%HT1D_TMP_G_B_D,GM%HT1D_TMP_F_D,GM%HT1D_TMP_B_D,GM%HT1D_HTCF_D, &
                GM%HT1D_HTCB_D,GM%HT1D_Q_RAD_IN_F_D,GM%HT1D_Q_RAD_IN_B_D,GM%HT1D_EMISSIVITY_F_D, &
                GM%HT1D_EMISSIVITY_B_D,GM%HT1D_RAD_FRONT_D,GM%HT1D_RAD_BACK_D,GM%HT1D_DIRICHLET_FRONT_D, &
                GM%HT1D_DIRICHLET_BACK_D,GM%HT1D_TMP_BACK_D,GM%HT1D_RAMP_TMP_BACK_D,GM%HT1D_COEFF_VALID_D, &
                GM%HT1D_DT_SUB_D,GM%HT1D_DXF_D,GM%HT1D_DXB_D, &
                RADIATION_FLAG,T-T_BEGIN,GM%HT1D_H_FIXED_B_D,GM%HT1D_TMP_G_BACK_D,GM%HT1D_RAMP_H_FIXED_B_D, &
                GM%HT1D_RAMP_TMP_G_BACK_D,RAMP_T_MIN_D,RAMP_SPAN_D,RAMP_RDT_D,RAMP_NPOINTS_D,RAMP_OFFSET_D,RAMP_INTERP_D, &
                GM%HT1D_SURF_INDEX_D,SF_TMP_FRONT,SF_RAMP_TEMP_INDEX,SF_RAMP_TEMP_TAU)

            CALL HT1D_PREPARE_STEP_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_HT_DIM_D,GM%HT1D_IOR_D, &
                MESHES(NM)%HT_3D_SWEEP_DIRECTION,DT_BC,GM%HT1D_DT_BC_D,GM%HT1D_LINE_ELIGIBLE_D,GM%HT1D_COEFF_VALID_D)

            CALL HT1D_PREPARE_SOURCE_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                GM%HT1D_WALL_INDEX_D,GM%HT1D_LINE_TYPE_D,GM%HT1D_SURF_INDEX_D,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_DX_D, &
                GM%HT1D_Q_BASE_D,GM%HT1D_Q_S_D,GM%HT1D_HT_DIM_D,GM%WALL_M_DOT_G_PP_ADJUST,SF_PYROLYSIS_MODEL,SF_H_V, &
                REAC_FUEL_SMIX_INDEXD,N_REACTIONS,N_TRACKED_SPECIES,GM%WALL_LB,GM%WALL_UB)

            IF (GM%HT1D_HAS_PREDICTED_PYROLYSIS) &
                CALL HT1D_CLEAR_PYRO_FLUX_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_WALL_INDEX_D,GM%HT1D_PYRO_REACTANT_COMP_D,GM%WALL_M_DOT_G_PP_ADJUST, &
                    GM%WALL_M_DOT_G_PP_ACTUAL,N_TRACKED_SPECIES,GM%WALL_LB,GM%WALL_UB)

            CALL HT1D_INIT_SUBSTEP_BATCH_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_COEFF_VALID_D, &
                GM%HT1D_T_BC_SUB_D,GM%HT1D_Q_CON_ACCUM_D,GM%HT1D_Q_RAD_ACCUM_D,GM%HT1D_LINE_ACTIVE_D, &
                GM%HT1D_DT_BC_D,GM%HT1D_DT_SUB_D)

            ! LINE_ACTIVE_D disables completed lines within the fixed substep launch bound.
            MAX_SUBSTEPS = MAX(1,GM%HT1D_MAX_SUBSTEPS)
            DO ISUB=1,MAX_SUBSTEPS
                IF (GM%HT1D_HAS_PREDICTED_PYROLYSIS) CALL LAUNCH_HT1D_PYROLYSIS(GM,DT_BC,0)
                IF (.NOT.GM%HT1D_STATIC_PROPERTIES_INITIALIZED) THEN
                    CALL HT1D_BUILD_MATERIAL_PROPERTIES_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                        GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_MATL_OFFSET_D,GM%HT1D_N_MATL_D,GM%HT1D_LAYER_INDEX_D, &
                        GM%HT1D_MATL_INDEX_D,GM%HT1D_MATL_COMP_OFFSET_D,GM%HT1D_MATL_COMP_RHO_D,GM%HT1D_MATL_LAYER_OFFSET_D, &
                        GM%HT1D_DENSITY_ADJUST_D,GM%HT1D_PACKING_RATIO_D,GM%HT1D_MATL_RHO_S_D,GM%HT1D_MATL_K_S_D, &
                        GM%HT1D_MATL_C_S_D,GM%HT1D_TMP_D,GM%HT1D_DX_WGT_D,GM%HT1D_K_NODE_D,GM%HT1D_K_S_D, &
                        GM%HT1D_RHO_C_S_D,GM%HT1D_COEFF_VALID_D,I_MAX_TEMP)
                ENDIF
                IF (CHECK_FO) THEN
                    CALL HT1D_BUILD_FO_LIMIT_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                        GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_DX_D,GM%HT1D_K_S_D,GM%HT1D_RHO_C_S_D, &
                        GM%HT1D_DT_FO_D,1)
                ENDIF
                CALL HT1D_SELECT_SUBSTEP_BATCH_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_Q_S_D,GM%HT1D_RHO_C_S_D, &
                    GM%HT1D_DT_FO_D,GM%HT1D_T_BC_SUB_D,GM%HT1D_DT_SUB_D,GM%HT1D_LINE_ACTIVE_D,GM%HT1D_DT_BC_D, &
                    GM%HT1D_DELTA_TMP_MAX_D,GM%HT1D_TIME_STEP_FACTOR_D,WALL_INCREMENT,TWO_EPSILON_EB, &
                    MERGE(1,0,CHECK_FO),MERGE(1,0,ICYC>WALL_INCREMENT))
                IF (GM%HT1D_HAS_PREDICTED_PYROLYSIS) THEN
                    CALL LAUNCH_HT1D_PYROLYSIS(GM,DT_BC,1)
                    ! Apply pyrolysis and remesh before the next conduction substep.
                    CALL HT1D_SHRINK_PYROLYSIS_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                        GM%HT1D_PYRO_REACTANT_COMP_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D, &
                        GM%HT1D_N_LAYERS_D,GM%HT1D_LAYER_INDEX_D, &
                        GM%HT1D_MATL_OFFSET_D,GM%HT1D_N_MATL_D,GM%HT1D_MATL_INDEX_D,GM%HT1D_MATL_COMP_OFFSET_D, &
                        GM%HT1D_MATL_COMP_RHO_D,GM%HT1D_MATL_LAYER_OFFSET_D,GM%HT1D_DENSITY_ADJUST_D, &
                        GM%HT1D_MATL_RHO_S_D,GM%HT1D_MATL_SHRINK_D,GM%HT1D_MATL_SWELL_D,GM%HT1D_MIN_THICKNESS_D, &
                        GM%HT1D_X_D,GM%HT1D_DX_D,GM%HT1D_RDX_D,GM%HT1D_RDXN_D,GM%HT1D_DX_WGT_D, &
                        GM%HT1D_DXF_D,GM%HT1D_DXB_D,GM%HT1D_TMP_D,GM%HT1D_Q_S_D,GM%HT1D_TMP_F_D,GM%HT1D_TMP_B_D, &
                        GM%HT1D_TMP_G_B_D)
                    CALL HT1D_REMESH_PYROLYSIS_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                        GM%HT1D_PYRO_REACTANT_COMP_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D, &
                        GM%HT1D_NWP_CAP_D,GM%HT1D_N_LAYERS_D,GM%HT1D_N_LAYER_CELLS_D,GM%HT1D_N_LAYER_CELLS_MAX_LAYER_D, &
                        GM%HT1D_MATL_OFFSET_D,GM%HT1D_N_MATL_D,GM%HT1D_MATL_INDEX_D,GM%HT1D_MATL_COMP_OFFSET_D, &
                        GM%HT1D_LAYER_INDEX_D,GM%HT1D_MATL_COMP_RHO_D,GM%HT1D_MATL_H_D,GM%HT1D_LAYER_THICKNESS_D, &
                        GM%HT1D_MIN_LAYER_THICKNESS_D,GM%HT1D_MIN_DIFFUSIVITY_LAYER_D,GM%HT1D_STRETCH_FACTOR_LAYER_D, &
                        GM%HT1D_CELL_SIZE_FACTOR_LAYER_D,GM%HT1D_CELL_SIZE_LAYER_D,GM%HT1D_SMALLEST_CELL_SIZE_LAYER_D, &
                        GM%HT1D_PACKING_RATIO_D,GM%HT1D_PACKING_RATIO_LAYER_D,GM%HT1D_X_D,GM%HT1D_DX_D,GM%HT1D_RDX_D, &
                        GM%HT1D_RDXN_D,GM%HT1D_DX_WGT_D,GM%HT1D_TMP_D,GM%HT1D_Q_S_D,GM%HT1D_Q_BASE_D, &
                        GM%HT1D_TMP_F_D,GM%HT1D_TMP_B_D,GM%HT1D_REMAP_X_D,GM%HT1D_REMAP_DX_D,GM%HT1D_REMAP_TMP_D, &
                        GM%HT1D_REMAP_Q_S_D,GM%HT1D_REMAP_Q_BASE_D,GM%HT1D_REMAP_MATL_COMP_RHO_D, &
                        GM%HT1D_DXF_D,GM%HT1D_DXB_D,TWO_EPSILON_EB,I_MAX_TEMP)
                    CALL HT1D_BUILD_MATERIAL_PROPERTIES_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                        GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_MATL_OFFSET_D,GM%HT1D_N_MATL_D,GM%HT1D_LAYER_INDEX_D, &
                        GM%HT1D_MATL_INDEX_D,GM%HT1D_MATL_COMP_OFFSET_D,GM%HT1D_MATL_COMP_RHO_D,GM%HT1D_MATL_LAYER_OFFSET_D, &
                        GM%HT1D_DENSITY_ADJUST_D,GM%HT1D_PACKING_RATIO_D,GM%HT1D_MATL_RHO_S_D,GM%HT1D_MATL_K_S_D, &
                        GM%HT1D_MATL_C_S_D,GM%HT1D_TMP_D,GM%HT1D_DX_WGT_D,GM%HT1D_K_NODE_D,GM%HT1D_K_S_D, &
                        GM%HT1D_RHO_C_S_D,GM%HT1D_COEFF_VALID_D,I_MAX_TEMP)
                ENDIF
                CALL HT1D_BUILD_INTERIOR_COEFFICIENTS_BATCH_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>( &
                    GM%HT1D_N_LINES,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_K_S_D, &
                    GM%HT1D_RHO_C_S_D,GM%HT1D_Q_S_D,GM%HT1D_TMP_D,GM%HT1D_RDX_D,GM%HT1D_RDXN_D,GM%HT1D_DT_SUB_D, &
                    GM%HT1D_AAS_D,GM%HT1D_BBS_D,GM%HT1D_DDS_D,GM%HT1D_CCS_D,GM%HT1D_DDT_D)
                CALL HT1D_CLOSE_BOUNDARIES_BATCH_GPU<<<GM%HT1D_N_LINES,1,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_K_S_D,GM%HT1D_TMP_D, &
                    GM%HT1D_DXF_D,GM%HT1D_DXB_D,GM%HT1D_HTCF_D,GM%HT1D_HTCB_D,GM%HT1D_TMP_G_F_D,GM%HT1D_TMP_G_B_D, &
                    GM%HT1D_TMP_F_D,GM%HT1D_TMP_B_D,GM%HT1D_Q_LIQUID_F_D,GM%HT1D_Q_LIQUID_B_D,GM%HT1D_Q_RAD_IN_F_D, &
                    GM%HT1D_Q_RAD_IN_B_D,GM%HT1D_EMISSIVITY_F_D,GM%HT1D_EMISSIVITY_B_D,GM%HT1D_RAD_FRONT_D, &
                    GM%HT1D_RAD_BACK_D,GM%HT1D_DIRICHLET_FRONT_D,GM%HT1D_DIRICHLET_BACK_D,GM%HT1D_AAS_D, &
                    GM%HT1D_BBS_D,GM%HT1D_CCS_D,GM%HT1D_DDT_D,GM%HT1D_RFACF2_D,GM%HT1D_QDXKF_D,GM%HT1D_RFACB2_D, &
                    GM%HT1D_QDXKB_D,GM%HT1D_BACKING_D,GM%HT1D_H_FIXED_B_D)
                CALL HT1D_THOMAS_SOLVE_BATCH_GPU<<<GM%HT1D_N_LINES,1,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_AAS_D,GM%HT1D_BBS_D, &
                    GM%HT1D_CCS_D,GM%HT1D_DDT_D,TMPMIN_IN,TMPMAX_IN)
                CALL HT1D_COMMIT_TEMPERATURE_BATCH_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>( &
                    GM%HT1D_N_LINES,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_CCS_D,GM%HT1D_TMP_D, &
                    GM%HT1D_RFACF2_D,GM%HT1D_QDXKF_D,GM%HT1D_RFACB2_D,GM%HT1D_QDXKB_D,GM%HT1D_COEFF_VALID_D, &
                    TMPMIN_IN,TMPMAX_IN)
                CALL HT1D_UPDATE_SURFACE_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_WALL_INDEX_D,GM%HT1D_LINE_TYPE_D, &
                    GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_TMP_D,GM%HT1D_TMP_G_F_D,GM%HT1D_TMP_F_D, &
                    GM%HT1D_TMP_B_D,GM%HT1D_HTCF_D,GM%HT1D_EMISSIVITY_F_D,GM%HT1D_COEFF_VALID_D, &
                    GM%HT1D_DT_SUB_D,GM%HT1D_Q_CON_ACCUM_D,GM%HT1D_Q_RAD_ACCUM_D,GM%WALL_TMP_F,GM%WALL_Q_CON_F, &
                    GM%WALL_Q_RAD_OUT,RADIATION_FLAG)
                CALL HT1D_ADVANCE_SUBSTEP_BATCH_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                    GM%HT1D_COEFF_VALID_D,GM%HT1D_LINE_ACTIVE_D,GM%HT1D_T_BC_SUB_D,GM%HT1D_DT_SUB_D, &
                    GM%HT1D_DT_BC_D,TWO_EPSILON_EB)
            ENDDO
            CALL HT1D_FINALIZE_SURFACE_BATCH_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_WALL_INDEX_D,GM%HT1D_LINE_TYPE_D, &
                GM%HT1D_Q_CON_ACCUM_D,GM%HT1D_Q_RAD_ACCUM_D,GM%HT1D_EMISSIVITY_F_D,GM%WALL_Q_CON_F, &
                GM%WALL_Q_RAD_OUT,GM%HT1D_DT_BC_D,GM%HT1D_LINE_ELIGIBLE_D,RADIATION_FLAG)
            CALL HT1D_UPDATE_IGNITION_GPU<<<GRDD,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES,GM%HT1D_WALL_INDEX_D,GM%HT1D_LINE_TYPE_D, &
                GM%HT1D_SURF_INDEX_D,GM%WALL_TMP_F,GM%WALL_M_DOT_G_PP_ADJUST,GM%WALL_T_IGN,SF_PYROLYSIS_MODEL, &
                SF_TMP_IGN,SF_TMP_EXT,N_TRACKED_SPECIES,GM%WALL_LB,GM%WALL_UB,T)

            ! Preserve DELTA_TMP for lines outside the current sweep.
            CALL HT1D_UPDATE_DELTA_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>( &
                GM%HT1D_N_LINES,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D,GM%HT1D_HT_DIM_D,GM%HT1D_IOR_D, &
                GM%HT1D_LINE_ELIGIBLE_D,MESHES(NM)%HT_3D_SWEEP_DIRECTION,GM%HT1D_TMP_D,GM%HT1D_OLD_TMP_D, &
                GM%HT1D_DELTA_TMP_D)

            ! Following wall kernels consume WALL_TMP_F, WALL_Q_CON_F and WALL_Q_RAD_OUT.
        END SUBROUTINE SOLID_HEAT_TRANSFER_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_COPY_STATE_GPU(N_NODES,TMP_D,OLD_TMP_D)
            INTEGER, VALUE :: N_NODES
            REAL(EB), DEVICE :: TMP_D(*),OLD_TMP_D(*)
            INTEGER :: ID

            ID = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (ID<1 .OR. ID>N_NODES) RETURN
            OLD_TMP_D(ID) = TMP_D(ID)
        END SUBROUTINE HT1D_COPY_STATE_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_UPDATE_DELTA_GPU(N_LINES,NODE_OFFSET_D,NWP_D,HT_DIM_D,IOR_D,LINE_ELIGIBLE_D, &
            SWEEP_DIRECTION,TMP_D,OLD_TMP_D,DELTA_TMP_D)
            INTEGER, VALUE :: N_LINES,SWEEP_DIRECTION
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),HT_DIM_D(*),IOR_D(*),LINE_ELIGIBLE_D(*)
            REAL(EB), DEVICE :: TMP_D(*),OLD_TMP_D(*),DELTA_TMP_D(*)
            INTEGER :: LINE,I,BASE,NWP

            LINE = BLOCKIDX%X
            I = THREADIDX%X-1
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            IF (LINE_ELIGIBLE_D(LINE)==0) RETURN
            IF (HT_DIM_D(LINE)>1 .AND. ABS(IOR_D(LINE))/=SWEEP_DIRECTION) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            DO WHILE (I<=NWP+1)
                DELTA_TMP_D(BASE+I) = TMP_D(BASE+I)-OLD_TMP_D(BASE+I)
                I = I + BLOCKDIM%X
            ENDDO
        END SUBROUTINE HT1D_UPDATE_DELTA_GPU


        SUBROUTINE LAUNCH_HT1D_PYROLYSIS(GM,DT_BC,COMMIT_FLAG)
            TYPE(GPU_MESH_TYPE), INTENT(INOUT) :: GM
            REAL(EB), INTENT(IN) :: DT_BC
            INTEGER, INTENT(IN) :: COMMIT_FLAG

            CALL HT1D_PREDICTED_PYROLYSIS_GPU<<<GM%HT1D_N_LINES,HT1D_THREADS,0,GM%STRM>>>(GM%HT1D_N_LINES, &
                GM%HT1D_LINE_TYPE_D,GM%HT1D_WALL_INDEX_D,GM%HT1D_COEFF_VALID_D,GM%HT1D_NODE_OFFSET_D,GM%HT1D_NWP_D, &
                GM%HT1D_N_LAYERS_D,GM%HT1D_LAYER_INDEX_D,GM%HT1D_LAYER_THICKNESS_D,GM%HT1D_MIN_LAYER_THICKNESS_D, &
                GM%HT1D_DX_D,GM%HT1D_X_D,GM%HT1D_TMP_D,GM%HT1D_Q_S_D,GM%HT1D_MATL_OFFSET_D,GM%HT1D_MATL_INDEX_D, &
                GM%HT1D_N_MATL_D,GM%HT1D_MATL_COMP_OFFSET_D,GM%HT1D_MATL_COMP_RHO_D,GM%HT1D_PYRO_REACTANT_COMP_D, &
                GM%HT1D_PYRO_RESIDUE_COMP_D,GM%HT1D_PYRO_GAS_INDEX_D,GM%HT1D_PYRO_A_D,GM%HT1D_PYRO_E_D, &
                GM%HT1D_PYRO_N_S_D,GM%HT1D_PYRO_N_T_D,GM%HT1D_PYRO_MAX_RATE_D,GM%HT1D_PYRO_NU_GAS_D, &
                GM%HT1D_PYRO_ADJUST_D,GM%HT1D_PYRO_NU_RESIDUE_D,GM%HT1D_PYRO_H_R_D, &
                GM%WALL_M_DOT_G_PP_ADJUST,GM%WALL_M_DOT_G_PP_ACTUAL,GM%WALL_AREA_ADJUST,DT_BC,R0,I_MAX_TEMP, &
                N_TRACKED_SPECIES,GM%WALL_LB,GM%WALL_UB,GM%HT1D_DT_SUB_D,GM%HT1D_Q_BASE_D, &
                GM%HT1D_MIN_THICKNESS_D,GM%HT1D_LINE_ACTIVE_D,COMMIT_FLAG)
        END SUBROUTINE LAUNCH_HT1D_PYROLYSIS

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_CLEAR_PYRO_FLUX_GPU(N_LINES,WALL_INDEX_D,REACTANT_COMP_D, &
            M_DOT_ADJUST_D,M_DOT_ACTUAL_D,N_TRACKED,WALL_LB,WALL_UB)
            INTEGER, VALUE :: N_LINES,N_TRACKED,WALL_LB,WALL_UB
            INTEGER, DEVICE :: WALL_INDEX_D(*),REACTANT_COMP_D(*)
            REAL(EB), DEVICE :: M_DOT_ADJUST_D(WALL_LB:WALL_UB,1:*),M_DOT_ACTUAL_D(WALL_LB:WALL_UB,1:*)
            INTEGER :: LINE,IW,N

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X+THREADIDX%X
            IF (LINE>N_LINES) RETURN
            IF (REACTANT_COMP_D(LINE)<=0) RETURN
            IW = WALL_INDEX_D(LINE)
            IF (IW<1) RETURN
            DO N=1,N_TRACKED
                M_DOT_ADJUST_D(IW,N) = 0._EB
                M_DOT_ACTUAL_D(IW,N) = 0._EB
            ENDDO
        END SUBROUTINE HT1D_CLEAR_PYRO_FLUX_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_PREDICTED_PYROLYSIS_GPU(N_LINES,LINE_TYPE_D,WALL_INDEX_D,LINE_ELIGIBLE_D, &
            NODE_OFFSET_D,NWP_D,N_LAYERS_D,LAYER_INDEX_D,LAYER_THICKNESS_D,MIN_LAYER_THICKNESS_D, &
            DX_D,X_D,TMP_D,Q_S_D,MATL_OFFSET_D,MATL_INDEX_D,N_MATL_D,MATL_COMP_OFFSET_D,MATL_COMP_RHO_D, &
            REACTANT_COMP_D,RESIDUE_COMP_D,PYRO_GAS_INDEX_D,PYRO_A_D,PYRO_E_D,PYRO_N_S_D,PYRO_N_T_D,PYRO_MAX_RATE_D, &
            PYRO_NU_GAS_D,PYRO_ADJUST_D,PYRO_NU_RESIDUE_D,PYRO_H_R_D,WALL_M_DOT_ADJUST_D,WALL_M_DOT_ACTUAL_D, &
            WALL_AREA_ADJUST_D,DT_BC,R0_IN,I_MAX_TEMP_IN,N_TRACKED_SPECIES_IN,WALL_LB,WALL_UB,DT_SUB_D,Q_BASE_D, &
            MIN_THICKNESS_D,LINE_ACTIVE_D,COMMIT_FLAG)
            INTEGER, VALUE :: N_LINES,I_MAX_TEMP_IN,N_TRACKED_SPECIES_IN,WALL_LB,WALL_UB,COMMIT_FLAG
            REAL(EB), VALUE :: DT_BC,R0_IN
            INTEGER, DEVICE :: LINE_TYPE_D(*),WALL_INDEX_D(*),LINE_ELIGIBLE_D(*),NODE_OFFSET_D(*),NWP_D(*),N_LAYERS_D(*),LAYER_INDEX_D(*)
            INTEGER, DEVICE :: MATL_OFFSET_D(*),MATL_INDEX_D(*),N_MATL_D(*),MATL_COMP_OFFSET_D(*)
            INTEGER, DEVICE :: REACTANT_COMP_D(*),RESIDUE_COMP_D(*),PYRO_GAS_INDEX_D(*)
            INTEGER, DEVICE :: LINE_ACTIVE_D(*)
            REAL(EB), DEVICE :: LAYER_THICKNESS_D(MAX_LAYERS,*),MIN_LAYER_THICKNESS_D(MAX_LAYERS,*)
            REAL(EB), DEVICE :: DX_D(*),X_D(*),TMP_D(*),Q_S_D(*),MATL_COMP_RHO_D(*),MIN_THICKNESS_D(*)
            REAL(EB), DEVICE :: PYRO_A_D(*),PYRO_E_D(*),PYRO_N_S_D(*),PYRO_N_T_D(*),PYRO_MAX_RATE_D(*)
            REAL(EB), DEVICE :: PYRO_NU_GAS_D(*),PYRO_ADJUST_D(*),PYRO_NU_RESIDUE_D(*)
            REAL(EB), DEVICE :: PYRO_H_R_D(0:I_MAX_TEMP_IN,1:*)
            REAL(EB), DEVICE :: WALL_M_DOT_ADJUST_D(WALL_LB:WALL_UB,1:*),WALL_M_DOT_ACTUAL_D(WALL_LB:WALL_UB,1:*)
            REAL(EB), DEVICE :: WALL_AREA_ADJUST_D(0:*)
            REAL(EB), DEVICE :: DT_SUB_D(*),Q_BASE_D(*)

            INTEGER :: LINE,I,IM,IW,BASE,NWP,NMATL,MATL_BASE,REACT_COMP,RESIDUE_COMP,REACT_MATL,RESIDUE_MATL,NL,LAYER
            INTEGER :: GAS_INDEX,ITMP,IERR
            REAL(EB) :: TEMP,RHO_S,RHO_DOT,DELTA_RHO,RATE,FLUX,DT_SAFE,THICKNESS
            LOGICAL :: REMOVE_LAYER

            LINE = BLOCKIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            REACT_COMP = REACTANT_COMP_D(LINE)
            IF (REACT_COMP<=0 .OR. LINE_TYPE_D(LINE)/=0 .OR. LINE_ELIGIBLE_D(LINE)==0 .OR. &
                LINE_ACTIVE_D(LINE)==0) RETURN
            IW = WALL_INDEX_D(LINE)
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            MATL_BASE = MATL_OFFSET_D(LINE)
            NMATL = N_MATL_D(LINE)
            IF (NMATL<1 .OR. DT_BC<=TWO_EPSILON_EB) RETURN
            NL = N_LAYERS_D(LINE)
            IF (NL<1 .OR. NL>MAX_LAYERS) RETURN
            ! Predict with the current substep; commit using the accepted substep.
            DT_SAFE = DT_SUB_D(LINE)
            IF (DT_SAFE<=TWO_EPSILON_EB) RETURN
            DO I=THREADIDX%X,NWP,BLOCKDIM%X
                Q_S_D(BASE+I) = Q_BASE_D(BASE+I)
                TEMP = MAX(1._EB,TMP_D(BASE+I))
                LAYER = MAX(1,MIN(NL,LAYER_INDEX_D(BASE+I)))
                REMOVE_LAYER = LAYER_THICKNESS_D(LAYER,LINE)<MIN_LAYER_THICKNESS_D(LAYER,LINE)
                DO IM=1,NMATL
                    REACT_MATL = MATL_INDEX_D(MATL_BASE+IM-1)
                    GAS_INDEX = PYRO_GAS_INDEX_D(REACT_MATL)
                    IF (GAS_INDEX<1 .OR. GAS_INDEX>N_TRACKED_SPECIES_IN) CYCLE
                    RHO_S = MAX(0._EB,MATL_COMP_RHO_D(MATL_COMP_OFFSET_D(MATL_BASE+IM-1)+I))
                    IF (RHO_S<=TWO_EPSILON_EB) CYCLE
                    RATE = PYRO_A_D(REACT_MATL)*RHO_S**PYRO_N_S_D(REACT_MATL) * &
                        EXP(MAX(-700._EB,-PYRO_E_D(REACT_MATL)/(R0_IN*TEMP)))
                    IF (ABS(PYRO_N_T_D(REACT_MATL))>TWO_EPSILON_EB) RATE = RATE*TEMP**PYRO_N_T_D(REACT_MATL)
                    RATE = MIN(MAX(0._EB,RATE),PYRO_MAX_RATE_D(REACT_MATL))
                    IF (RATE<=0._EB .AND. .NOT.REMOVE_LAYER) CYCLE
                    IF (REMOVE_LAYER) THEN
                        ! Force remaining mass to react for each component.
                        DELTA_RHO = RHO_S
                    ELSE
                        RHO_DOT = MIN(RATE,RHO_S/DT_SAFE)
                        DELTA_RHO = MIN(RHO_S,RHO_DOT*DT_SAFE)
                    ENDIF
                    RHO_DOT = DELTA_RHO/DT_SAFE
                    ITMP = MAX(0,MIN(I_MAX_TEMP_IN,NINT(TEMP)))
                    Q_S_D(BASE+I) = Q_S_D(BASE+I)-RHO_DOT*PYRO_H_R_D(ITMP,REACT_MATL)
                    IF (COMMIT_FLAG==0) CYCLE
                    MATL_COMP_RHO_D(MATL_COMP_OFFSET_D(MATL_BASE+IM-1)+I) = MAX(0._EB,RHO_S-DELTA_RHO)
                    RESIDUE_COMP = RESIDUE_COMP_D(MATL_BASE+IM-1)
                    RESIDUE_MATL = 0
                    IF (RESIDUE_COMP>0 .AND. RESIDUE_COMP<=NMATL) &
                        RESIDUE_MATL = MATL_INDEX_D(MATL_BASE+RESIDUE_COMP-1)
                    IF (RESIDUE_COMP>0 .AND. RESIDUE_MATL>0) THEN
                        MATL_COMP_RHO_D(MATL_COMP_OFFSET_D(MATL_BASE+RESIDUE_COMP-1)+I) = &
                            MATL_COMP_RHO_D(MATL_COMP_OFFSET_D(MATL_BASE+RESIDUE_COMP-1)+I) + &
                            PYRO_NU_RESIDUE_D(REACT_MATL)*DELTA_RHO
                    ENDIF
                    ! Accumulate gas production and adjusted flux.
                    FLUX = DELTA_RHO/DT_BC*DX_D(BASE+I)*PYRO_NU_GAS_D(REACT_MATL)
                    IERR = atomicAdd(WALL_M_DOT_ACTUAL_D(IW,GAS_INDEX),FLUX)
                    IERR = atomicAdd(WALL_M_DOT_ADJUST_D(IW,GAS_INDEX), &
                        FLUX*PYRO_ADJUST_D(REACT_MATL)*WALL_AREA_ADJUST_D(IW))
                ENDDO
            ENDDO
        END SUBROUTINE HT1D_PREDICTED_PYROLYSIS_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_SHRINK_PYROLYSIS_GPU(N_LINES,REACTANT_D,VALID_D,NODE_OFFSET_D,NWP_D, &
            N_LAYERS_D,LAYER_INDEX_D, &
            MATL_OFFSET_D,N_MATL_D,MATL_INDEX_D,COMP_OFFSET_D,RHO_D,LAYER_OFFSET_D,DENSITY_ADJUST_D, &
            MATL_RHO_D,SHRINK_D,SWELL_D,MIN_THICKNESS_D,X_D,DX_D,RDX_D,RDXN_D,DX_WGT_D,DXF_D,DXB_D, &
            TMP_D,Q_S_D,TMP_F_D,TMP_B_D,TMP_G_B_D)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: REACTANT_D(*),VALID_D(*),NODE_OFFSET_D(*),NWP_D(*),N_LAYERS_D(*),LAYER_INDEX_D(*)
            INTEGER, DEVICE :: MATL_OFFSET_D(*),N_MATL_D(*)
            INTEGER, DEVICE :: MATL_INDEX_D(*),COMP_OFFSET_D(*),LAYER_OFFSET_D(*),SHRINK_D(*),SWELL_D(*)
            REAL(EB), DEVICE :: RHO_D(*),DENSITY_ADJUST_D(*),MATL_RHO_D(*),MIN_THICKNESS_D(*)
            REAL(EB), DEVICE :: X_D(*),DX_D(*),RDX_D(*),RDXN_D(*),DX_WGT_D(*),DXF_D(*),DXB_D(*)
            REAL(EB), DEVICE :: TMP_D(*),Q_S_D(*),TMP_F_D(*),TMP_B_D(*),TMP_G_B_D(*)
            INTEGER :: LINE,BASE,NWP,I,M,MB,CB,MAT,NMATL,LB,LAYER
            REAL(EB) :: FACTOR,DX_NEW,THICKNESS,RHO_REF
            LOGICAL :: CAN_SHRINK,CAN_SWELL,CELL_ZERO

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X+THREADIDX%X
            IF (LINE>N_LINES) RETURN
            IF (REACTANT_D(LINE)<=0 .OR. VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            MB = MATL_OFFSET_D(LINE)
            LB = LAYER_OFFSET_D(LINE)
            NMATL = N_MATL_D(LINE)
            THICKNESS = 0._EB
            CELL_ZERO = .FALSE.
            X_D(BASE) = 0._EB

            ! Shrink cell volumes, preserve integrated heat, then remesh conservatively.
            DO I=1,NWP
                FACTOR = 0._EB
                LAYER = MAX(1,MIN(N_LAYERS_D(LINE),LAYER_INDEX_D(BASE+I)))
                CAN_SHRINK = .TRUE.
                CAN_SWELL = .TRUE.
                DO M=1,NMATL
                    MAT = MATL_INDEX_D(MB+M-1)
                    CB = COMP_OFFSET_D(MB+M-1)
                    RHO_REF = MATL_RHO_D(MAT)*DENSITY_ADJUST_D(LB+(LAYER-1)*NMATL+M-1)
                    FACTOR = FACTOR+MAX(0._EB,RHO_D(CB+I))/RHO_REF
                    IF (RHO_D(CB+I)<=TWO_EPSILON_EB) CYCLE
                    IF (SHRINK_D(MAT)==0) CAN_SHRINK = .FALSE.
                    IF (SWELL_D(MAT)==0) CAN_SWELL = .FALSE.
                ENDDO
                IF (.NOT.CAN_SHRINK) FACTOR = MAX(FACTOR,1._EB)
                IF (.NOT.CAN_SWELL) FACTOR = MIN(FACTOR,1._EB)
                Q_S_D(BASE+I) = Q_S_D(BASE+I)*DX_D(BASE+I)
                DX_NEW = DX_D(BASE+I)*FACTOR
                IF (DX_NEW<=TWO_EPSILON_EB) THEN
                    DX_NEW = 0._EB
                    CELL_ZERO = .TRUE.
                ELSE
                    IF (ABS(FACTOR-1._EB)>=TWO_EPSILON_EB) THEN
                        DO M=1,NMATL
                            CB = COMP_OFFSET_D(MB+M-1)
                            RHO_D(CB+I) = RHO_D(CB+I)/FACTOR
                        ENDDO
                    ENDIF
                    THICKNESS = THICKNESS+DX_NEW
                ENDIF
                DX_D(BASE+I) = DX_NEW
                X_D(BASE+I) = THICKNESS
            ENDDO
            IF (THICKNESS<=TWO_EPSILON_EB .OR. &
                (N_LAYERS_D(LINE)==1 .AND. THICKNESS<0.1_EB*MIN_THICKNESS_D(LINE))) THEN
                NWP_D(LINE) = 0
                VALID_D(LINE) = 0
                TMP_D(BASE:BASE+1) = TMP_G_B_D(LINE)
                TMP_F_D(LINE) = TMP_G_B_D(LINE)
                TMP_B_D(LINE) = TMP_G_B_D(LINE)
                X_D(BASE) = 0._EB
                X_D(BASE+1) = 0._EB
                Q_S_D(BASE:BASE+1) = 0._EB
                DO M=1,NMATL
                    CB = COMP_OFFSET_D(MB+M-1)
                    RHO_D(CB) = 0._EB
                    RHO_D(CB+1) = 0._EB
                ENDDO
                RETURN
            ENDIF
            ! Defer node removal until conservative remapping completes.
            IF (CELL_ZERO) RETURN
        END SUBROUTINE HT1D_SHRINK_PYROLYSIS_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_REMESH_PYROLYSIS_GPU(N_LINES,REACTANT_D,VALID_D,NODE_OFFSET_D,NWP_D, &
            NWP_CAP_D,N_LAYERS_D,N_LAYER_CELLS_D,N_LAYER_CELLS_MAX_D,MATL_OFFSET_D,N_MATL_D,MATL_INDEX_D,COMP_OFFSET_D, &
            LAYER_INDEX_D,RHO_D,MATL_H_D,LAYER_THICKNESS_D,MIN_LAYER_THICKNESS_D,MIN_DIFFUSIVITY_D,STRETCH_FACTOR_D, &
            CELL_SIZE_FACTOR_D,CELL_SIZE_D,SMALLEST_CELL_SIZE_D,PACKING_RATIO_D,PACKING_RATIO_LAYER_D,X_D,DX_D,RDX_D, &
            RDXN_D,DX_WGT_D,TMP_D,Q_S_D,Q_BASE_D,TMP_F_D,TMP_B_D,REMAP_X_D,REMAP_DX_D,REMAP_TMP_D,REMAP_Q_S_D, &
            REMAP_Q_BASE_D,REMAP_RHO_D,DXF_D,DXB_D,EPSILON,I_MAX_TEMP_IN)
            INTEGER, VALUE :: N_LINES,I_MAX_TEMP_IN
            REAL(EB), VALUE :: EPSILON
            INTEGER, DEVICE :: REACTANT_D(*),VALID_D(*),NODE_OFFSET_D(*),NWP_D(*),NWP_CAP_D(*),N_LAYERS_D(*)
            INTEGER, DEVICE :: N_LAYER_CELLS_D(MAX_LAYERS,*),N_LAYER_CELLS_MAX_D(MAX_LAYERS,*)
            INTEGER, DEVICE :: MATL_OFFSET_D(*),N_MATL_D(*),MATL_INDEX_D(*),COMP_OFFSET_D(*),LAYER_INDEX_D(*)
            REAL(EB), DEVICE :: RHO_D(*),MATL_H_D(0:I_MAX_TEMP_IN,1:*)
            REAL(EB), DEVICE :: LAYER_THICKNESS_D(MAX_LAYERS,*),MIN_LAYER_THICKNESS_D(MAX_LAYERS,*)
            REAL(EB), DEVICE :: MIN_DIFFUSIVITY_D(MAX_LAYERS,*),STRETCH_FACTOR_D(MAX_LAYERS,*)
            REAL(EB), DEVICE :: CELL_SIZE_FACTOR_D(MAX_LAYERS,*),CELL_SIZE_D(MAX_LAYERS,*),SMALLEST_CELL_SIZE_D(MAX_LAYERS,*)
            REAL(EB), DEVICE :: PACKING_RATIO_D(*),PACKING_RATIO_LAYER_D(MAX_LAYERS,*)
            REAL(EB), DEVICE :: X_D(*),DX_D(*),RDX_D(*),RDXN_D(*),DX_WGT_D(*),TMP_D(*),Q_S_D(*),Q_BASE_D(*)
            REAL(EB), DEVICE :: TMP_F_D(*),TMP_B_D(*),REMAP_X_D(*),REMAP_DX_D(*),REMAP_TMP_D(*)
            REAL(EB), DEVICE :: REMAP_Q_S_D(*),REMAP_Q_BASE_D(*),REMAP_RHO_D(*)
            REAL(EB), DEVICE :: DXF_D(*),DXB_D(*)

            INTEGER :: LINE,BASE,OLD_NWP,NWP,NWP_NEW,NWP_CAP,NL,N_LAYERS,NMATL,MB,CB,MAT,ITMP,ITER
            INTEGER :: I,J,M,OLD_CURSOR,NEW_CURSOR,N_OLD,N_NEW,N_MAX,NCELL_START,LEFT_CELL,RIGHT_CELL
            INTEGER :: OLD_LAYER_CELLS(MAX_LAYERS),NEW_LAYER_CELLS(MAX_LAYERS)
            REAL(EB) :: OLD_LAYER_START(MAX_LAYERS),OLD_LAYER_THICKNESS(MAX_LAYERS),NEW_LAYER_THICKNESS(MAX_LAYERS)
            REAL(EB) :: NEW_LAYER_START,THICKNESS,DDSUM,DX_MIN,DX_CELL,DX_SUM,STRETCH,MIN_DIFF,CELL_SIZE,CELL_SIZE_FACTOR
            REAL(EB) :: OVERLAP,WGT,MASS,H_NODE,T_NODE,T_GUESS,H_S,C_S,CP1,CP2,DENOM,H_CELL,Q_NODE,T_MASS
            REAL(EB) :: Q_CELL,LEFT_WIDTH,RIGHT_WIDTH
            LOGICAL :: HAS_ZERO,REMESH,REMESH_LAYER(MAX_LAYERS),LAYER_ZERO

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X+THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            IF (REACTANT_D(LINE)<=0 .OR. VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            OLD_NWP = NWP_D(LINE)
            IF (OLD_NWP<1) RETURN
            NWP_CAP = NWP_CAP_D(LINE)
            N_LAYERS = MIN(MAX_LAYERS,N_LAYERS_D(LINE))
            IF (N_LAYERS<1 .OR. NWP_CAP<1) RETURN
            MB = MATL_OFFSET_D(LINE)
            NMATL = N_MATL_D(LINE)
            IF (NMATL<1) RETURN

            HAS_ZERO = .FALSE.
            OLD_CURSOR = 0
            THICKNESS = 0._EB
            DO NL=1,N_LAYERS
                N_OLD = MAX(0,N_LAYER_CELLS_D(NL,LINE))
                OLD_LAYER_CELLS(NL) = N_OLD
                OLD_LAYER_START(NL) = THICKNESS
                OLD_LAYER_THICKNESS(NL) = MAX(0._EB,LAYER_THICKNESS_D(NL,LINE))
                OLD_LAYER_THICKNESS(NL) = 0._EB
                DO I=1,N_OLD
                    IF (DX_D(BASE+OLD_CURSOR+I)<=EPSILON) THEN
                        HAS_ZERO = .TRUE.
                    ELSE
                        OLD_LAYER_THICKNESS(NL) = OLD_LAYER_THICKNESS(NL)+DX_D(BASE+OLD_CURSOR+I)
                    ENDIF
                ENDDO
                THICKNESS = THICKNESS+OLD_LAYER_THICKNESS(NL)
                OLD_CURSOR = OLD_CURSOR+N_OLD
            ENDDO
            IF (OLD_CURSOR/=OLD_NWP) RETURN

            NWP_NEW = 0
            REMESH = HAS_ZERO
            OLD_CURSOR = 0
            DO NL=1,N_LAYERS
                N_OLD = OLD_LAYER_CELLS(NL)
                N_MAX = MAX(1,N_LAYER_CELLS_MAX_D(NL,LINE))
                THICKNESS = OLD_LAYER_THICKNESS(NL)
                NEW_LAYER_THICKNESS(NL) = THICKNESS
                REMESH_LAYER(NL) = .FALSE.
                N_NEW = N_OLD
                IF (N_OLD>0 .AND. (THICKNESS<=EPSILON .OR. &
                    THICKNESS<0.1_EB*MIN_LAYER_THICKNESS_D(NL,LINE))) THEN
                    N_NEW = 0
                    NEW_LAYER_THICKNESS(NL) = 0._EB
                    REMESH_LAYER(NL) = .TRUE.
                ELSEIF (N_OLD>0) THEN
                    CELL_SIZE = CELL_SIZE_D(NL,LINE)
                    STRETCH = MAX(1._EB,STRETCH_FACTOR_D(NL,LINE))
                    MIN_DIFF = MAX(0._EB,MIN_DIFFUSIVITY_D(NL,LINE))
                    CELL_SIZE_FACTOR = MAX(0._EB,CELL_SIZE_FACTOR_D(NL,LINE))
                    IF (CELL_SIZE>0._EB) THEN
                        N_NEW = MAX(1,NINT(THICKNESS/CELL_SIZE))
                    ELSEIF (N_MAX==1) THEN
                        N_NEW = 1
                    ELSE
                        N_NEW = 1
                        DO I=1,N_MAX-1
                            DDSUM = 0._EB
                            DO J=1,I
                                DDSUM = DDSUM+STRETCH**MIN(J-1,I-J)
                            ENDDO
                            IF (THICKNESS/DDSUM<CELL_SIZE_FACTOR*SQRT(MIN_DIFF) .OR. I==N_MAX-1) THEN
                                N_NEW = I
                                EXIT
                            ENDIF
                        ENDDO
                    ENDIF
                    N_NEW = MIN(MAX(1,N_NEW),N_MAX)
                    IF (N_OLD==1 .AND. THICKNESS<LAYER_THICKNESS_D(NL,LINE)) N_NEW=1
                    IF (N_OLD-N_NEW>1) N_NEW=N_OLD-1
                    IF (N_NEW/=N_OLD .OR. ANY(DX_D(BASE+OLD_CURSOR+1:BASE+OLD_CURSOR+N_OLD)<=EPSILON)) &
                        REMESH_LAYER(NL)=.TRUE.
                    IF (LAYER_THICKNESS_D(NL,LINE)-THICKNESS>1.5_EB*SMALLEST_CELL_SIZE_D(NL,LINE)) &
                        REMESH_LAYER(NL)=.TRUE.
                ENDIF
                NEW_LAYER_CELLS(NL) = N_NEW
                IF (REMESH_LAYER(NL)) REMESH=.TRUE.
                NWP_NEW=NWP_NEW+N_NEW
                OLD_CURSOR=OLD_CURSOR+N_OLD
            ENDDO

            IF (NWP_NEW>NWP_CAP) RETURN
            THICKNESS=SUM(NEW_LAYER_THICKNESS(1:N_LAYERS))
            IF (NWP_NEW==0 .OR. THICKNESS<=EPSILON) THEN
                NWP_D(LINE)=0
                N_LAYER_CELLS_D(:,LINE)=0
                LAYER_THICKNESS_D(:,LINE)=0._EB
                VALID_D(LINE)=0
                X_D(BASE)=0._EB
                X_D(BASE+1)=0._EB
                TMP_D(BASE)=TMP_B_D(LINE)
                TMP_D(BASE+1)=TMP_B_D(LINE)
                TMP_F_D(LINE)=TMP_B_D(LINE)
                Q_S_D(BASE:BASE+1)=0._EB
                DO M=1,NMATL
                    CB=COMP_OFFSET_D(MB+M-1)
                    RHO_D(CB)=0._EB
                    RHO_D(CB+1)=0._EB
                ENDDO
                DXF_D(LINE)=0._EB
                DXB_D(LINE)=0._EB
                RETURN
            ENDIF

            IF (.NOT.REMESH) THEN
                DO NL=1,N_LAYERS
                    LAYER_THICKNESS_D(NL,LINE)=NEW_LAYER_THICKNESS(NL)
                ENDDO
                DO I=1,OLD_NWP
                    IF (DX_D(BASE+I)<=EPSILON) RETURN
                    Q_S_D(BASE+I)=Q_S_D(BASE+I)/DX_D(BASE+I)
                ENDDO
            ELSE
                DO I=0,OLD_NWP
                    REMAP_X_D(BASE+I)=X_D(BASE+I)
                ENDDO
                DO I=1,OLD_NWP
                    REMAP_DX_D(BASE+I)=DX_D(BASE+I)
                    REMAP_TMP_D(BASE+I)=TMP_D(BASE+I)
                    REMAP_Q_S_D(BASE+I)=Q_S_D(BASE+I)
                    REMAP_Q_BASE_D(BASE+I)=Q_BASE_D(BASE+I)*DX_D(BASE+I)
                ENDDO
                DO M=1,NMATL
                    CB=COMP_OFFSET_D(MB+M-1)
                    DO I=1,OLD_NWP
                        REMAP_RHO_D(CB+I)=RHO_D(CB+I)
                    ENDDO
                ENDDO

                ! Preserve integrated source energy when cells collapse.
                OLD_CURSOR=0
                DO NL=1,N_LAYERS
                    N_OLD=OLD_LAYER_CELLS(NL)
                    DO I=1,N_OLD
                        J=OLD_CURSOR+I
                        IF (REMAP_DX_D(BASE+J)>EPSILON) CYCLE
                        Q_CELL=REMAP_Q_S_D(BASE+J)
                        IF (ABS(Q_CELL)<=EPSILON) CYCLE
                        LEFT_CELL=0
                        RIGHT_CELL=0
                        DO M=I-1,1,-1
                            IF (REMAP_DX_D(BASE+OLD_CURSOR+M)>EPSILON) THEN
                                LEFT_CELL=OLD_CURSOR+M
                                EXIT
                            ENDIF
                        ENDDO
                        DO M=I+1,N_OLD
                            IF (REMAP_DX_D(BASE+OLD_CURSOR+M)>EPSILON) THEN
                                RIGHT_CELL=OLD_CURSOR+M
                                EXIT
                            ENDIF
                        ENDDO
                        IF (LEFT_CELL>0 .AND. RIGHT_CELL>0) THEN
                            LEFT_WIDTH=REMAP_DX_D(BASE+LEFT_CELL)
                            RIGHT_WIDTH=REMAP_DX_D(BASE+RIGHT_CELL)
                            REMAP_Q_S_D(BASE+LEFT_CELL)=REMAP_Q_S_D(BASE+LEFT_CELL)+Q_CELL*LEFT_WIDTH/(LEFT_WIDTH+RIGHT_WIDTH)
                            REMAP_Q_S_D(BASE+RIGHT_CELL)=REMAP_Q_S_D(BASE+RIGHT_CELL)+Q_CELL*RIGHT_WIDTH/(LEFT_WIDTH+RIGHT_WIDTH)
                        ELSEIF (LEFT_CELL>0) THEN
                            REMAP_Q_S_D(BASE+LEFT_CELL)=REMAP_Q_S_D(BASE+LEFT_CELL)+Q_CELL
                        ELSEIF (RIGHT_CELL>0) THEN
                            REMAP_Q_S_D(BASE+RIGHT_CELL)=REMAP_Q_S_D(BASE+RIGHT_CELL)+Q_CELL
                        ENDIF
                        REMAP_Q_S_D(BASE+J)=0._EB
                    ENDDO
                    OLD_CURSOR=OLD_CURSOR+N_OLD
                ENDDO

                ! Rebuild each layer independently; deleted layers have zero cells.
                NEW_CURSOR=0
                NEW_LAYER_START=0._EB
                OLD_CURSOR=0
                DO NL=1,N_LAYERS
                    N_OLD=OLD_LAYER_CELLS(NL)
                    N_NEW=NEW_LAYER_CELLS(NL)
                    THICKNESS=NEW_LAYER_THICKNESS(NL)
                    LAYER_THICKNESS_D(NL,LINE)=THICKNESS
                    N_LAYER_CELLS_D(NL,LINE)=N_NEW
                    IF (N_NEW>0) THEN
                        STRETCH=MAX(1._EB,STRETCH_FACTOR_D(NL,LINE))
                        IF (CELL_SIZE_D(NL,LINE)>0._EB) THEN
                            DX_MIN=THICKNESS/REAL(N_NEW,EB)
                        ELSE
                            DDSUM=0._EB
                            DO I=1,N_NEW
                                DDSUM=DDSUM+STRETCH**MIN(I-1,N_NEW-I)
                            ENDDO
                            DX_MIN=THICKNESS/DDSUM
                        ENDIF
                        DX_SUM=0._EB
                        X_D(BASE+NEW_CURSOR)=NEW_LAYER_START
                        DO I=1,N_NEW
                            IF (REMESH_LAYER(NL)) THEN
                                IF (I<N_NEW .AND. CELL_SIZE_D(NL,LINE)<=0._EB) THEN
                                    DX_CELL=DX_MIN*STRETCH**MIN(I-1,N_NEW-I)
                                ELSEIF (I<N_NEW) THEN
                                    DX_CELL=DX_MIN
                                ELSE
                                    DX_CELL=THICKNESS-DX_SUM
                                ENDIF
                            ELSEIF (I<N_NEW) THEN
                                DX_CELL=REMAP_DX_D(BASE+OLD_CURSOR+I)
                            ELSE
                                DX_CELL=THICKNESS-DX_SUM
                            ENDIF
                            DX_D(BASE+NEW_CURSOR+I)=DX_CELL
                            X_D(BASE+NEW_CURSOR+I)=X_D(BASE+NEW_CURSOR+I-1)+DX_CELL
                            DX_SUM=DX_SUM+DX_CELL
                            LAYER_INDEX_D(BASE+NEW_CURSOR+I)=NL
                            PACKING_RATIO_D(BASE+NEW_CURSOR+I)=PACKING_RATIO_LAYER_D(NL,LINE)
                        ENDDO
                        SMALLEST_CELL_SIZE_D(NL,LINE)=DX_MIN
                        NEW_LAYER_START=NEW_LAYER_START+THICKNESS
                    ELSE
                        SMALLEST_CELL_SIZE_D(NL,LINE)=0._EB
                    ENDIF
                    OLD_CURSOR=OLD_CURSOR+N_OLD
                    NEW_CURSOR=NEW_CURSOR+N_NEW
                ENDDO
                NWP_D(LINE)=NEW_CURSOR
                NWP_NEW=NEW_CURSOR

                ! Conservative overlap remap of temperature, heat, and each material component.
                NEW_CURSOR=0
                OLD_CURSOR=0
                NEW_LAYER_START=0._EB
                DO NL=1,N_LAYERS
                    N_OLD=OLD_LAYER_CELLS(NL)
                    N_NEW=NEW_LAYER_CELLS(NL)
                    THICKNESS=NEW_LAYER_THICKNESS(NL)
                    DO I=1,N_NEW
                        DX_CELL=DX_D(BASE+NEW_CURSOR+I)
                        H_NODE=0._EB
                        T_MASS=0._EB
                        Q_NODE=0._EB
                        DO J=1,N_OLD
                            IF (REMAP_DX_D(BASE+OLD_CURSOR+J)<=EPSILON) CYCLE
                            OVERLAP=MAX(0._EB,MIN(X_D(BASE+NEW_CURSOR+I)-NEW_LAYER_START, &
                                REMAP_X_D(BASE+OLD_CURSOR+J)-OLD_LAYER_START(NL)+REMAP_DX_D(BASE+OLD_CURSOR+J))- &
                                MAX(X_D(BASE+NEW_CURSOR+I-1)-NEW_LAYER_START, &
                                REMAP_X_D(BASE+OLD_CURSOR+J-1)-OLD_LAYER_START(NL)))
                            IF (OVERLAP<=0._EB) CYCLE
                            WGT=OVERLAP/REMAP_DX_D(BASE+OLD_CURSOR+J)
                            T_MASS=T_MASS+OVERLAP*REMAP_TMP_D(BASE+OLD_CURSOR+J)
                            Q_NODE=Q_NODE+WGT*REMAP_Q_S_D(BASE+OLD_CURSOR+J)
                            ITMP=MAX(0,MIN(I_MAX_TEMP_IN-1,INT(REMAP_TMP_D(BASE+OLD_CURSOR+J))))
                            H_CELL=0._EB
                            DO M=1,NMATL
                                CB=COMP_OFFSET_D(MB+M-1)
                                MAT=MATL_INDEX_D(MB+M-1)
                                T_GUESS=MATL_H_D(ITMP,MAT)+(REMAP_TMP_D(BASE+OLD_CURSOR+J)-REAL(ITMP,EB))* &
                                    (MATL_H_D(ITMP+1,MAT)-MATL_H_D(ITMP,MAT))
                                H_CELL=H_CELL+REMAP_RHO_D(CB+OLD_CURSOR+J)*T_GUESS
                            ENDDO
                            H_NODE=H_NODE+OVERLAP*H_CELL
                        ENDDO
                        Q_S_D(BASE+NEW_CURSOR+I)=Q_NODE/DX_CELL
                        Q_BASE_D(BASE+NEW_CURSOR+I)=0._EB
                        DO J=1,N_OLD
                            IF (REMAP_DX_D(BASE+OLD_CURSOR+J)<=EPSILON) CYCLE
                            OVERLAP=MAX(0._EB,MIN(X_D(BASE+NEW_CURSOR+I)-NEW_LAYER_START, &
                                REMAP_X_D(BASE+OLD_CURSOR+J)-OLD_LAYER_START(NL)+REMAP_DX_D(BASE+OLD_CURSOR+J))- &
                                MAX(X_D(BASE+NEW_CURSOR+I-1)-NEW_LAYER_START, &
                                REMAP_X_D(BASE+OLD_CURSOR+J-1)-OLD_LAYER_START(NL)))
                            IF (OVERLAP<=0._EB) CYCLE
                            WGT=OVERLAP/REMAP_DX_D(BASE+OLD_CURSOR+J)
                            Q_BASE_D(BASE+NEW_CURSOR+I)=Q_BASE_D(BASE+NEW_CURSOR+I)+WGT*REMAP_Q_BASE_D(BASE+OLD_CURSOR+J)
                        ENDDO
                        Q_BASE_D(BASE+NEW_CURSOR+I)=Q_BASE_D(BASE+NEW_CURSOR+I)/DX_CELL
                        DO M=1,NMATL
                            CB=COMP_OFFSET_D(MB+M-1)
                            MASS=0._EB
                            DO J=1,N_OLD
                                IF (REMAP_DX_D(BASE+OLD_CURSOR+J)<=EPSILON) CYCLE
                                OVERLAP=MAX(0._EB,MIN(X_D(BASE+NEW_CURSOR+I)-NEW_LAYER_START, &
                                    REMAP_X_D(BASE+OLD_CURSOR+J)-OLD_LAYER_START(NL)+REMAP_DX_D(BASE+OLD_CURSOR+J))- &
                                    MAX(X_D(BASE+NEW_CURSOR+I-1)-NEW_LAYER_START, &
                                    REMAP_X_D(BASE+OLD_CURSOR+J-1)-OLD_LAYER_START(NL)))
                                MASS=MASS+OVERLAP*REMAP_RHO_D(CB+OLD_CURSOR+J)
                            ENDDO
                            RHO_D(CB+NEW_CURSOR+I)=MASS/DX_CELL
                        ENDDO
                        H_NODE=H_NODE/DX_CELL
                        T_NODE=MAX(1._EB,T_MASS/DX_CELL)
                        ITER=0
                        DO
                            ITER=ITER+1
                            ITMP=MAX(0,MIN(I_MAX_TEMP_IN-1,INT(T_NODE)))
                            H_S=0._EB
                            CP1=0._EB
                            CP2=0._EB
                            DO M=1,NMATL
                                CB=COMP_OFFSET_D(MB+M-1)
                                MAT=MATL_INDEX_D(MB+M-1)
                                IF (RHO_D(CB+NEW_CURSOR+I)<=0._EB) CYCLE
                                H_S=H_S+(MATL_H_D(ITMP,MAT)+(T_NODE-REAL(ITMP,EB))* &
                                    (MATL_H_D(ITMP+1,MAT)-MATL_H_D(ITMP,MAT)))*RHO_D(CB+NEW_CURSOR+I)
                                IF (ITMP>0) CP1=CP1+MATL_H_D(ITMP,MAT)/REAL(ITMP,EB)*RHO_D(CB+NEW_CURSOR+I)
                                CP2=CP2+MATL_H_D(ITMP+1,MAT)/REAL(ITMP+1,EB)*RHO_D(CB+NEW_CURSOR+I)
                            ENDDO
                            C_S=H_S/T_NODE
                            DENOM=C_S+T_NODE*(CP2-CP1)
                            IF (ABS(DENOM)<EPSILON) EXIT
                            T_GUESS=T_NODE+(H_NODE-H_S)/DENOM
                            IF (ABS(T_GUESS-T_NODE)<0.0001_EB) THEN
                                T_NODE=T_GUESS
                                EXIT
                            ENDIF
                            IF (ITER>20) THEN
                                T_NODE=0.5_EB*(T_GUESS+T_NODE)
                                EXIT
                            ENDIF
                            T_NODE=MAX(1._EB,T_GUESS)
                        ENDDO
                        TMP_D(BASE+NEW_CURSOR+I)=T_NODE
                    ENDDO
                    NEW_LAYER_START=NEW_LAYER_START+THICKNESS
                    OLD_CURSOR=OLD_CURSOR+N_OLD
                    NEW_CURSOR=NEW_CURSOR+N_NEW
                ENDDO
            ENDIF

            NWP=NWP_D(LINE)
            IF (NWP<1) RETURN
            LAYER_INDEX_D(BASE)=LAYER_INDEX_D(BASE+1)
            PACKING_RATIO_D(BASE)=PACKING_RATIO_D(BASE+1)
            LAYER_INDEX_D(BASE+NWP+1)=LAYER_INDEX_D(BASE+NWP)
            PACKING_RATIO_D(BASE+NWP+1)=PACKING_RATIO_D(BASE+NWP)
            X_D(BASE+NWP+1)=X_D(BASE+NWP)
            TMP_D(BASE)=2._EB*TMP_F_D(LINE)-TMP_D(BASE+1)
            TMP_D(BASE+NWP+1)=2._EB*TMP_B_D(LINE)-TMP_D(BASE+NWP)
            DO M=1,NMATL
                CB=COMP_OFFSET_D(MB+M-1)
                RHO_D(CB)=RHO_D(CB+1)
                RHO_D(CB+NWP+1)=RHO_D(CB+NWP)
            ENDDO
            DO I=1,NWP
                RDX_D(BASE+I)=1._EB/DX_D(BASE+I)
            ENDDO
            RDX_D(BASE)=RDX_D(BASE+1)
            RDX_D(BASE+NWP+1)=RDX_D(BASE+NWP)
            RDXN_D(BASE)=1._EB/DX_D(BASE+1)
            RDXN_D(BASE+NWP)=1._EB/DX_D(BASE+NWP)
            DX_WGT_D(BASE)=0.5_EB
            DX_WGT_D(BASE+NWP)=0.5_EB
            DO I=1,NWP-1
                RDXN_D(BASE+I)=2._EB/(DX_D(BASE+I)+DX_D(BASE+I+1))
                DX_WGT_D(BASE+I)=DX_D(BASE+I)/(DX_D(BASE+I)+DX_D(BASE+I+1))
            ENDDO
            DXF_D(LINE)=DX_D(BASE+1)
            DXB_D(LINE)=DX_D(BASE+NWP)
        END SUBROUTINE HT1D_REMESH_PYROLYSIS_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_REMESH_PYROLYSIS_SINGLE_LAYER_GPU(N_LINES,REACTANT_D,VALID_D,NODE_OFFSET_D,NWP_D, &
            NWP_CAP_D,N_LAYER_CELLS_MAX_D,MATL_OFFSET_D,N_MATL_D,MATL_INDEX_D,COMP_OFFSET_D,RHO_D,MATL_H_D, &
            MIN_DIFFUSIVITY_D,STRETCH_FACTOR_D,CELL_SIZE_FACTOR_D,CELL_SIZE_D,SMALLEST_CELL_SIZE_D,MIN_THICKNESS_D, &
            X_D,DX_D,RDX_D,RDXN_D,DX_WGT_D,TMP_D,Q_S_D,Q_BASE_D,TMP_F_D,TMP_B_D,REMAP_X_D,REMAP_DX_D,REMAP_TMP_D, &
            REMAP_Q_S_D,REMAP_Q_BASE_D,REMAP_RHO_D,DXF_D,DXB_D,EPSILON,I_MAX_TEMP_IN)
            INTEGER, VALUE :: N_LINES,I_MAX_TEMP_IN
            REAL(EB), VALUE :: EPSILON
            INTEGER, DEVICE :: REACTANT_D(*),VALID_D(*),NODE_OFFSET_D(*),NWP_D(*),NWP_CAP_D(*),N_LAYER_CELLS_MAX_D(*)
            INTEGER, DEVICE :: MATL_OFFSET_D(*),N_MATL_D(*),MATL_INDEX_D(*),COMP_OFFSET_D(*)
            REAL(EB), DEVICE :: RHO_D(*),MATL_H_D(0:I_MAX_TEMP_IN,1:*)
            REAL(EB), DEVICE :: MIN_DIFFUSIVITY_D(*),STRETCH_FACTOR_D(*),CELL_SIZE_FACTOR_D(*),CELL_SIZE_D(*)
            REAL(EB), DEVICE :: SMALLEST_CELL_SIZE_D(*),MIN_THICKNESS_D(*),X_D(*),DX_D(*),RDX_D(*),RDXN_D(*)
            REAL(EB), DEVICE :: DX_WGT_D(*),TMP_D(*),Q_S_D(*),Q_BASE_D(*),TMP_F_D(*),TMP_B_D(*)
            REAL(EB), DEVICE :: REMAP_X_D(*),REMAP_DX_D(*),REMAP_TMP_D(*),REMAP_Q_S_D(*),REMAP_Q_BASE_D(*),REMAP_RHO_D(*)
            REAL(EB), DEVICE :: DXF_D(*),DXB_D(*)

            INTEGER :: LINE,BASE,NWP,NWP_NEW,NWP_CAP,N_LAYER_MAX,N,M,I,J,MB,CB,MAT,NMATL,ITMP,ITER,OLD_NWP
            REAL(EB) :: THICKNESS,DDSUM,DX_MIN,DX_CELL,DX_SUM,STRETCH,MIN_DIFF,CELL_SIZE,CELL_SIZE_FACTOR
            REAL(EB) :: OVERLAP,WGT,MASS,H_NODE,T_NODE,T_GUESS,H_S,C_S,CP1,CP2,DENOM,H_CELL,Q_NODE,T_MASS
            LOGICAL :: HAS_ZERO,REMESH

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X+THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            IF (REACTANT_D(LINE)<=0 .OR. VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            OLD_NWP = NWP_D(LINE)
            IF (OLD_NWP<1) RETURN
            MB = MATL_OFFSET_D(LINE)
            NMATL = N_MATL_D(LINE)
            NWP_CAP = NWP_CAP_D(LINE)
            N_LAYER_MAX = MAX(1,N_LAYER_CELLS_MAX_D(LINE))
            STRETCH = MAX(1._EB,STRETCH_FACTOR_D(LINE))
            MIN_DIFF = MAX(0._EB,MIN_DIFFUSIVITY_D(LINE))
            CELL_SIZE = CELL_SIZE_D(LINE)
            CELL_SIZE_FACTOR = MAX(0._EB,CELL_SIZE_FACTOR_D(LINE))
            THICKNESS = X_D(BASE+OLD_NWP)-X_D(BASE)
            HAS_ZERO = .FALSE.
            DO I=1,OLD_NWP
                IF (DX_D(BASE+I)<=EPSILON) HAS_ZERO = .TRUE.
            ENDDO

            ! Match GET_N_LAYER_CELLS for one-layer Cartesian walls.
            IF (CELL_SIZE>0._EB) THEN
                NWP_NEW = MAX(1,NINT(THICKNESS/CELL_SIZE))
                DDSUM = REAL(NWP_NEW,EB)
                DX_MIN = THICKNESS/DDSUM
            ELSEIF (N_LAYER_MAX==1) THEN
                NWP_NEW = 1
                DDSUM = 1._EB
                DX_MIN = THICKNESS
            ELSE
                NWP_NEW = 1
                DDSUM = 1._EB
                DX_MIN = THICKNESS
                DO N=1,N_LAYER_MAX-1
                    DDSUM = 0._EB
                    DO I=1,N
                        DDSUM = DDSUM+STRETCH**MIN(I-1,N-I)
                    ENDDO
                    IF ((THICKNESS/DDSUM<CELL_SIZE_FACTOR*SQRT(MIN_DIFF)) .OR. N==N_LAYER_MAX-1) THEN
                        NWP_NEW = N
                        DX_MIN = THICKNESS/DDSUM
                        EXIT
                    ENDIF
                ENDDO
            ENDIF
            NWP_NEW = MIN(NWP_NEW,NWP_CAP)
            NWP_NEW = MAX(1,NWP_NEW)

            ! Remove at most one node per remesh pass.
            IF (OLD_NWP-NWP_NEW>1) THEN
                NWP_NEW = OLD_NWP-1
                DDSUM = 0._EB
                DO I=1,NWP_NEW
                    DDSUM = DDSUM+STRETCH**MIN(I-1,NWP_NEW-I)
                ENDDO
                DX_MIN = THICKNESS/DDSUM
            ENDIF
            NWP_NEW = MIN(NWP_NEW,NWP_CAP)
            REMESH = HAS_ZERO .OR. NWP_NEW/=OLD_NWP

            IF (REMESH) THEN
                ! Save the post-shrink state for conservative remapping.
                DO I=0,OLD_NWP
                    REMAP_X_D(BASE+I) = X_D(BASE+I)
                ENDDO
                DO I=1,OLD_NWP
                    REMAP_DX_D(BASE+I) = DX_D(BASE+I)
                    REMAP_TMP_D(BASE+I) = TMP_D(BASE+I)
                    ! Q_S is already integrated using the old cell width; do not scale it again.
                    REMAP_Q_S_D(BASE+I) = Q_S_D(BASE+I)
                    REMAP_Q_BASE_D(BASE+I) = Q_BASE_D(BASE+I)*DX_D(BASE+I)
                ENDDO
                DO M=1,NMATL
                    CB = COMP_OFFSET_D(MB+M-1)
                    DO I=1,OLD_NWP
                        REMAP_RHO_D(CB+I) = RHO_D(CB+I)
                    ENDDO
                ENDDO

                ! Redistribute heat from collapsed cells before remeshing.
                IF (OLD_NWP>1) THEN
                    IF (DX_D(BASE+1)<=EPSILON) REMAP_Q_S_D(BASE+2) = REMAP_Q_S_D(BASE+2)+REMAP_Q_S_D(BASE+1)
                    IF (DX_D(BASE+OLD_NWP)<=EPSILON) REMAP_Q_S_D(BASE+OLD_NWP-1) = &
                        REMAP_Q_S_D(BASE+OLD_NWP-1)+REMAP_Q_S_D(BASE+OLD_NWP)
                    DO I=2,OLD_NWP-1
                        IF (DX_D(BASE+I)>EPSILON) CYCLE
                        IF (DX_D(BASE+I-1)>EPSILON .AND. DX_D(BASE+I+1)>EPSILON) THEN
                            WGT = DX_D(BASE+I-1)/(DX_D(BASE+I-1)+DX_D(BASE+I+1))
                            REMAP_Q_S_D(BASE+I-1) = REMAP_Q_S_D(BASE+I-1)+REMAP_Q_S_D(BASE+I)*WGT
                            REMAP_Q_S_D(BASE+I+1) = REMAP_Q_S_D(BASE+I+1)+REMAP_Q_S_D(BASE+I)*(1._EB-WGT)
                        ELSEIF (DX_D(BASE+I-1)>EPSILON) THEN
                            REMAP_Q_S_D(BASE+I-1) = REMAP_Q_S_D(BASE+I-1)+REMAP_Q_S_D(BASE+I)
                        ELSEIF (DX_D(BASE+I+1)>EPSILON) THEN
                            REMAP_Q_S_D(BASE+I+1) = REMAP_Q_S_D(BASE+I+1)+REMAP_Q_S_D(BASE+I)
                        ENDIF
                    ENDDO
                ENDIF

                ! Match GET_WALL_NODE_COORDINATES for one-layer Cartesian walls.
                X_D(BASE) = 0._EB
                DX_SUM = 0._EB
                DO I=1,NWP_NEW-1
                    DX_CELL = DX_MIN*STRETCH**MIN(I-1,NWP_NEW-I)
                    DX_SUM = DX_SUM+DX_CELL
                    X_D(BASE+I) = X_D(BASE+I-1)+DX_CELL
                ENDDO
                X_D(BASE+NWP_NEW) = THICKNESS
                DO I=1,NWP_NEW
                    DX_D(BASE+I) = X_D(BASE+I)-X_D(BASE+I-1)
                ENDDO

                ! Remap mass, enthalpy, temperature, and sources by cell overlap.
                DO I=1,NWP_NEW
                    DX_CELL = DX_D(BASE+I)
                    H_NODE = 0._EB
                    T_MASS = 0._EB
                    Q_NODE = 0._EB
                    DO J=1,OLD_NWP
                        IF (REMAP_DX_D(BASE+J)<=EPSILON) CYCLE
                        OVERLAP = MAX(0._EB,MIN(X_D(BASE+I),REMAP_X_D(BASE+J))- &
                            MAX(X_D(BASE+I-1),REMAP_X_D(BASE+J-1)))
                        IF (OVERLAP<=0._EB) CYCLE
                        WGT = OVERLAP/REMAP_DX_D(BASE+J)
                        T_MASS = T_MASS+WGT*REMAP_TMP_D(BASE+J)*REMAP_DX_D(BASE+J)
                        Q_NODE = Q_NODE+WGT*REMAP_Q_S_D(BASE+J)
                        ITMP = MAX(0,MIN(I_MAX_TEMP_IN-1,INT(REMAP_TMP_D(BASE+J))))
                        H_CELL = 0._EB
                        DO M=1,NMATL
                            CB = COMP_OFFSET_D(MB+M-1)
                            MAT = MATL_INDEX_D(MB+M-1)
                            T_GUESS = MATL_H_D(ITMP,MAT)+ &
                                (REMAP_TMP_D(BASE+J)-REAL(ITMP,EB))*(MATL_H_D(ITMP+1,MAT)-MATL_H_D(ITMP,MAT))
                            H_CELL = H_CELL+REMAP_RHO_D(CB+J)*T_GUESS
                        ENDDO
                        H_NODE = H_NODE+WGT*H_CELL*REMAP_DX_D(BASE+J)
                    ENDDO
                    Q_S_D(BASE+I) = Q_NODE/DX_CELL
                    Q_BASE_D(BASE+I) = 0._EB
                    DO J=1,OLD_NWP
                        IF (REMAP_DX_D(BASE+J)<=EPSILON) CYCLE
                        OVERLAP = MAX(0._EB,MIN(X_D(BASE+I),REMAP_X_D(BASE+J))- &
                            MAX(X_D(BASE+I-1),REMAP_X_D(BASE+J-1)))
                        IF (OVERLAP<=0._EB) CYCLE
                        WGT = OVERLAP/REMAP_DX_D(BASE+J)
                        Q_BASE_D(BASE+I) = Q_BASE_D(BASE+I)+WGT*REMAP_Q_BASE_D(BASE+J)
                    ENDDO
                    Q_BASE_D(BASE+I) = Q_BASE_D(BASE+I)/DX_CELL
                    DO M=1,NMATL
                        CB = COMP_OFFSET_D(MB+M-1)
                        MASS = 0._EB
                        DO J=1,OLD_NWP
                            IF (REMAP_DX_D(BASE+J)<=EPSILON) CYCLE
                            OVERLAP = MAX(0._EB,MIN(X_D(BASE+I),REMAP_X_D(BASE+J))- &
                                MAX(X_D(BASE+I-1),REMAP_X_D(BASE+J-1)))
                            IF (OVERLAP<=0._EB) CYCLE
                            WGT = OVERLAP/REMAP_DX_D(BASE+J)
                            MASS = MASS+WGT*REMAP_RHO_D(CB+J)*REMAP_DX_D(BASE+J)
                        ENDDO
                        RHO_D(CB+I) = MASS/DX_CELL
                    ENDDO
                    ! Convert integrated enthalpy (J/m2) to volumetric enthalpy (J/m3).
                    H_NODE = H_NODE/DX_CELL
                    T_NODE = MAX(1._EB,T_MASS/DX_CELL)
                    ITER = 0
                    DO
                        ITER = ITER+1
                        ITMP = MAX(0,MIN(I_MAX_TEMP_IN-1,INT(T_NODE)))
                        H_S = 0._EB
                        CP1 = 0._EB
                        CP2 = 0._EB
                        DO M=1,NMATL
                            CB = COMP_OFFSET_D(MB+M-1)
                            MAT = MATL_INDEX_D(MB+M-1)
                            IF (RHO_D(CB+I)<=0._EB) CYCLE
                            H_S = H_S+(MATL_H_D(ITMP,MAT)+(T_NODE-REAL(ITMP,EB))* &
                                (MATL_H_D(ITMP+1,MAT)-MATL_H_D(ITMP,MAT)))*RHO_D(CB+I)
                            IF (ITMP>0) CP1 = CP1+MATL_H_D(ITMP,MAT)/REAL(ITMP,EB)*RHO_D(CB+I)
                            CP2 = CP2+MATL_H_D(ITMP+1,MAT)/REAL(ITMP+1,EB)*RHO_D(CB+I)
                        ENDDO
                        C_S = H_S/T_NODE
                        DENOM = C_S+T_NODE*(CP2-CP1)
                        IF (ABS(DENOM)<EPSILON) EXIT
                        T_GUESS = T_NODE+(H_NODE-H_S)/DENOM
                        IF (ABS(T_GUESS-T_NODE)<0.0001_EB) THEN
                            T_NODE = T_GUESS
                            EXIT
                        ENDIF
                        IF (ITER>20) THEN
                            T_NODE = 0.5_EB*(T_GUESS+T_NODE)
                            EXIT
                        ENDIF
                        T_NODE = MAX(1._EB,T_GUESS)
                    ENDDO
                    TMP_D(BASE+I) = T_NODE
                ENDDO
                NWP_D(LINE) = NWP_NEW
                SMALLEST_CELL_SIZE_D(LINE) = DX_MIN
            ELSE
                DO I=1,OLD_NWP
                    IF (DX_D(BASE+I)<=EPSILON) RETURN
                    Q_S_D(BASE+I) = Q_S_D(BASE+I)/DX_D(BASE+I)
                ENDDO
            ENDIF

            NWP = NWP_D(LINE)
            X_D(BASE+NWP+1) = X_D(BASE+NWP)
            TMP_D(BASE) = 2._EB*TMP_F_D(LINE)-TMP_D(BASE+1)
            TMP_D(BASE+NWP+1) = 2._EB*TMP_B_D(LINE)-TMP_D(BASE+NWP)
            DO M=1,NMATL
                CB = COMP_OFFSET_D(MB+M-1)
                RHO_D(CB) = RHO_D(CB+1)
                RHO_D(CB+NWP+1) = RHO_D(CB+NWP)
            ENDDO
            DO I=1,NWP
                RDX_D(BASE+I) = 1._EB/DX_D(BASE+I)
            ENDDO
            RDX_D(BASE) = RDX_D(BASE+1)
            RDX_D(BASE+NWP+1) = RDX_D(BASE+NWP)
            RDXN_D(BASE) = 1._EB/DX_D(BASE+1)
            RDXN_D(BASE+NWP) = 1._EB/DX_D(BASE+NWP)
            DX_WGT_D(BASE) = 0.5_EB
            DX_WGT_D(BASE+NWP) = 0.5_EB
            DO I=1,NWP-1
                RDXN_D(BASE+I) = 2._EB/(DX_D(BASE+I)+DX_D(BASE+I+1))
                DX_WGT_D(BASE+I) = DX_D(BASE+I)/(DX_D(BASE+I)+DX_D(BASE+I+1))
            ENDDO
            DXF_D(LINE) = DX_D(BASE+1)
            DXB_D(LINE) = DX_D(BASE+NWP)
        END SUBROUTINE HT1D_REMESH_PYROLYSIS_SINGLE_LAYER_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_PREPARE_STEP_GPU(N_LINES,HT_DIM_D,IOR_D,SWEEP_DIRECTION,DT_BC,DT_BC_D, &
            LINE_ELIGIBLE_D,COEFF_VALID_D)
            INTEGER, VALUE :: N_LINES,SWEEP_DIRECTION
            INTEGER, DEVICE :: HT_DIM_D(*),IOR_D(*),LINE_ELIGIBLE_D(*),COEFF_VALID_D(*)
            REAL(EB), VALUE :: DT_BC
            REAL(EB), DEVICE :: DT_BC_D(*)
            INTEGER :: LINE

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            DT_BC_D(LINE) = DT_BC*REAL(MAX(1,HT_DIM_D(LINE)),EB)
            LINE_ELIGIBLE_D(LINE) = COEFF_VALID_D(LINE)
            IF (HT_DIM_D(LINE)>1 .AND. ABS(IOR_D(LINE))/=SWEEP_DIRECTION) THEN
                LINE_ELIGIBLE_D(LINE) = 0
                ! Boundary loading restores validity before the next sweep.
                COEFF_VALID_D(LINE) = 0
            ENDIF
        END SUBROUTINE HT1D_PREPARE_STEP_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_PREPARE_SOURCE_GPU(N_LINES,WALL_INDEX_D,LINE_TYPE_D,SURF_INDEX_D,NODE_OFFSET_D,NWP_D, &
            DX_D,Q_BASE_D,Q_S_D,HT_DIM_D,WALL_M_DOT_ADJUST_D,SF_PYROLYSIS_MODEL_D,SF_H_V_D,REAC_FUEL_INDEX_D,N_REACTIONS_IN, &
            N_TRACKED_SPECIES_IN,WALL_LB,WALL_UB)
            INTEGER, VALUE :: N_LINES,N_REACTIONS_IN,N_TRACKED_SPECIES_IN,WALL_LB,WALL_UB
            INTEGER, DEVICE :: WALL_INDEX_D(*),LINE_TYPE_D(*),SURF_INDEX_D(*),NODE_OFFSET_D(*),NWP_D(*),HT_DIM_D(*)
            INTEGER, DEVICE :: SF_PYROLYSIS_MODEL_D(0:*),REAC_FUEL_INDEX_D(*)
            REAL(EB), DEVICE :: DX_D(*),Q_BASE_D(*),Q_S_D(*),SF_H_V_D(0:*)
            REAL(EB), DEVICE :: WALL_M_DOT_ADJUST_D(WALL_LB:WALL_UB,1:*)

            INTEGER :: LINE,I,IW,SF_IDX,BASE,NWP,FUEL_INDEX

            LINE = BLOCKIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            DO I=THREADIDX%X,NWP,BLOCKDIM%X
                Q_S_D(BASE+I) = Q_BASE_D(BASE+I)/REAL(MAX(1,HT_DIM_D(LINE)),EB)
            ENDDO
            IF (THREADIDX%X/=1 .OR. NWP<1 .OR. N_REACTIONS_IN<1) RETURN

            IW = WALL_INDEX_D(LINE)
            IF (LINE_TYPE_D(LINE)/=0) RETURN
            SF_IDX = SURF_INDEX_D(LINE)
            IF (SF_PYROLYSIS_MODEL_D(SF_IDX)/=PYROLYSIS_SPECIFIED) RETURN
            FUEL_INDEX = REAC_FUEL_INDEX_D(1)
            IF (FUEL_INDEX<1 .OR. FUEL_INDEX>N_TRACKED_SPECIES_IN) RETURN
            IF (DX_D(BASE+1)>TWO_EPSILON_EB) Q_S_D(BASE+1) = Q_S_D(BASE+1) - &
                WALL_M_DOT_ADJUST_D(IW,FUEL_INDEX)*SF_H_V_D(SF_IDX)/ &
                (DX_D(BASE+1)*REAL(MAX(1,HT_DIM_D(LINE)),EB))
        END SUBROUTINE HT1D_PREPARE_SOURCE_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_UPDATE_IGNITION_GPU(N_LINES,WALL_INDEX_D,LINE_TYPE_D,SURF_INDEX_D,WALL_TMP_F_D, &
            WALL_M_DOT_G_PP_ADJUST_D,WALL_T_IGN_D,SF_PYROLYSIS_MODEL_D,SF_TMP_IGN_D,SF_TMP_EXT_D, &
            N_TRACKED_SPECIES_IN,WALL_LB,WALL_UB,T_IN)
            INTEGER, VALUE :: N_LINES,N_TRACKED_SPECIES_IN,WALL_LB,WALL_UB
            REAL(EB), VALUE :: T_IN
            INTEGER, DEVICE :: WALL_INDEX_D(*),LINE_TYPE_D(*),SURF_INDEX_D(*),SF_PYROLYSIS_MODEL_D(0:*)
            REAL(EB), DEVICE :: WALL_TMP_F_D(0:*),WALL_T_IGN_D(0:*),SF_TMP_IGN_D(0:*),SF_TMP_EXT_D(0:*)
            REAL(EB), DEVICE :: WALL_M_DOT_G_PP_ADJUST_D(WALL_LB:WALL_UB,1:*)

            INTEGER :: LINE,IW,SF_IDX,N
            REAL(EB) :: M_DOT_SUM

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            IW = WALL_INDEX_D(LINE)
            IF (LINE_TYPE_D(LINE)/=0) RETURN
            SF_IDX = SURF_INDEX_D(LINE)
            IF (SF_PYROLYSIS_MODEL_D(SF_IDX)==PYROLYSIS_PREDICTED) THEN
                ! Predicted solid pyrolysis starts from Arrhenius mass loss, not
                ! SF%TMP_IGN. Release the wall-flux gate once the GPU solid
                ! solver has produced gaseous fuel; otherwise WALL_T_IGN stays
                ! at the predicted-pyrolysis sentinel (typically 1.E6 s) and
                ! WALL_SPECIFIED_MASS_FLUX_GPU clears the flux every step.
                IF (WALL_T_IGN_D(IW)>T_IN) THEN
                    M_DOT_SUM = 0._EB
                    DO N=1,N_TRACKED_SPECIES_IN
                        M_DOT_SUM = M_DOT_SUM + WALL_M_DOT_G_PP_ADJUST_D(IW,N)
                    ENDDO
                    IF (M_DOT_SUM>TWO_EPSILON_EB) WALL_T_IGN_D(IW) = T_IN
                ENDIF
                RETURN
            ENDIF
            IF (SF_PYROLYSIS_MODEL_D(SF_IDX)/=PYROLYSIS_SPECIFIED) RETURN

            IF (WALL_T_IGN_D(IW)>T_IN) THEN
                M_DOT_SUM = 0._EB
                DO N=1,N_TRACKED_SPECIES_IN
                    M_DOT_SUM = M_DOT_SUM + WALL_M_DOT_G_PP_ADJUST_D(IW,N)
                ENDDO
                IF (M_DOT_SUM>0._EB .OR. WALL_TMP_F_D(IW)>=SF_TMP_IGN_D(SF_IDX)) WALL_T_IGN_D(IW) = T_IN
            ENDIF
            IF (SF_TMP_IGN_D(SF_IDX)<50000._EB .AND. WALL_TMP_F_D(IW)<SF_TMP_EXT_D(SF_IDX) .AND. &
                WALL_T_IGN_D(IW)<T_IN) WALL_T_IGN_D(IW) = HUGE(1._EB)
        END SUBROUTINE HT1D_UPDATE_IGNITION_GPU

        SUBROUTINE HT1D_SYNC_OUTPUT_D2H(NM)
            INTEGER, INTENT(IN) :: NM
            INTEGER :: IW,ITW,LINE,BASE,NWP,MATL_BASE,NMATL,N,COMP_BASE,NL
            TYPE(MESH_TYPE), POINTER :: M
            TYPE(WALL_TYPE), POINTER :: WC
            TYPE(THIN_WALL_TYPE), POINTER :: TW
            TYPE(BOUNDARY_ONE_D_TYPE), POINTER :: ONE_D
            TYPE(BOUNDARY_PROP1_TYPE), POINTER :: B1
            TYPE(GPU_MESH_TYPE), POINTER :: GM

            GM => GPU_MESHES(NM)
            IF (.NOT.GM%HT1D_INITIALIZED .OR. GM%HT1D_N_LINES<=0) RETURN
            IF (.NOT.ALLOCATED(GM%HT1D_TMP_D) .OR. .NOT.ALLOCATED(GM%HT1D_TMP_H)) RETURN

            ! Copy the compact solid state for CPU DEVC output through ONE_D%TMP.
            CALL GPU_WAIT(GM%STRM)
            GM%HT1D_TMP_H = GM%HT1D_TMP_D
            GM%HT1D_TMP_B_H = GM%HT1D_TMP_B_D
            GM%HT1D_Q_CON_ACCUM_H = GM%HT1D_Q_CON_ACCUM_D
            GM%HT1D_Q_RAD_ACCUM_H = GM%HT1D_Q_RAD_ACCUM_D
            GM%HT1D_MATL_COMP_RHO_H = GM%HT1D_MATL_COMP_RHO_D
            IF (GM%HT1D_HAS_PREDICTED_PYROLYSIS) THEN
                GM%HT1D_NWP_H = GM%HT1D_NWP_D
                GM%HT1D_X_H = GM%HT1D_X_D
                GM%HT1D_N_LAYER_CELLS_H = GM%HT1D_N_LAYER_CELLS_D
                GM%HT1D_LAYER_THICKNESS_H = GM%HT1D_LAYER_THICKNESS_D
            ENDIF

            M => MESHES(NM)
            IF (.NOT.ALLOCATED(GM%HT1D_WALL_TO_LINE_H) .OR. .NOT.ALLOCATED(M%BOUNDARY_ONE_D)) RETURN
            DO IW=1,SIZE(GM%HT1D_WALL_TO_LINE_H)
                LINE = GM%HT1D_WALL_TO_LINE_H(IW)
                IF (LINE<1 .OR. LINE>GM%HT1D_N_LINES) CYCLE
                WC => M%WALL(IW)
                IF (WC%BOUNDARY_TYPE/=SOLID_BOUNDARY) CYCLE
                IF (WC%OD_INDEX<1 .OR. WC%OD_INDEX>SIZE(M%BOUNDARY_ONE_D)) CYCLE
                ONE_D => M%BOUNDARY_ONE_D(WC%OD_INDEX)
                NWP = GM%HT1D_NWP_H(LINE)
                BASE = GM%HT1D_NODE_OFFSET_H(LINE)
                IF (.NOT.ALLOCATED(ONE_D%TMP)) CYCLE
                IF (UBOUND(ONE_D%TMP,1)<NWP+1) CYCLE
                ONE_D%TMP(0:NWP+1) = GM%HT1D_TMP_H(BASE:BASE+NWP+1)
                IF (GM%HT1D_PYRO_REACTANT_COMP_H(LINE)>0) THEN
                    NL = ONE_D%N_LAYERS
                    IF (NWP==0) THEN
                        ONE_D%N_LAYER_CELLS(1:NL)=0
                        ONE_D%LAYER_THICKNESS(1:NL)=0._EB
                    ELSE
                        ONE_D%N_LAYER_CELLS(1:NL) = GM%HT1D_N_LAYER_CELLS_H(1:NL,LINE)
                        ONE_D%LAYER_THICKNESS(1:NL) = GM%HT1D_LAYER_THICKNESS_H(1:NL,LINE)
                    ENDIF
                    IF (ALLOCATED(ONE_D%REMESH_NWP)) ONE_D%REMESH_NWP(1:NL) = ONE_D%N_LAYER_CELLS(1:NL)
                    IF (ALLOCATED(ONE_D%LAYER_THICKNESS_OLD)) &
                        ONE_D%LAYER_THICKNESS_OLD(1:NL) = ONE_D%LAYER_THICKNESS(1:NL)
                    ONE_D%X(0:NWP) = GM%HT1D_X_H(BASE:BASE+NWP)
                    IF (ALLOCATED(ONE_D%DX_OLD)) THEN
                        DO N=1,NWP
                            ONE_D%DX_OLD(N) = ONE_D%X(N)-ONE_D%X(N-1)
                        ENDDO
                    ENDIF
                    M%BOUNDARY_PROP1(WC%B1_INDEX)%BURNAWAY = (NWP==0)
                ENDIF
                MATL_BASE = GM%HT1D_MATL_OFFSET_H(LINE)
                NMATL = GM%HT1D_N_MATL_H(LINE)
                DO N=1,NMATL
                    COMP_BASE = GM%HT1D_MATL_COMP_OFFSET_H(MATL_BASE+N-1)
                    ONE_D%MATL_COMP(N)%RHO(0:NWP+1) = GM%HT1D_MATL_COMP_RHO_H(COMP_BASE:COMP_BASE+NWP+1)
                ENDDO
                M%BOUNDARY_PROP1(WC%B1_INDEX)%TMP_B = 0.5_EB*(ONE_D%TMP(NWP)+ONE_D%TMP(NWP+1))
            ENDDO
            IF (.NOT.ALLOCATED(GM%HT1D_THIN_WALL_TO_LINE_H)) RETURN
            DO ITW=1,SIZE(GM%HT1D_THIN_WALL_TO_LINE_H)
                LINE = GM%HT1D_THIN_WALL_TO_LINE_H(ITW)
                IF (LINE<1 .OR. LINE>GM%HT1D_N_LINES) CYCLE
                TW => M%THIN_WALL(ITW)
                IF (TW%OD_INDEX<1 .OR. TW%OD_INDEX>SIZE(M%BOUNDARY_ONE_D)) CYCLE
                ONE_D => M%BOUNDARY_ONE_D(TW%OD_INDEX)
                NWP = GM%HT1D_NWP_H(LINE)
                BASE = GM%HT1D_NODE_OFFSET_H(LINE)
                IF (.NOT.ALLOCATED(ONE_D%TMP)) CYCLE
                IF (UBOUND(ONE_D%TMP,1)<NWP+1) CYCLE
                ONE_D%TMP(0:NWP+1) = GM%HT1D_TMP_H(BASE:BASE+NWP+1)
                B1 => M%BOUNDARY_PROP1(TW%B1_INDEX)
                B1%TMP_F = 0.5_EB*(ONE_D%TMP(0)+ONE_D%TMP(1))
                B1%TMP_B = 0.5_EB*(ONE_D%TMP(NWP)+ONE_D%TMP(NWP+1))
                B1%Q_CON_F = GM%HT1D_Q_CON_ACCUM_H(LINE)
                B1%Q_RAD_OUT = GM%HT1D_Q_RAD_ACCUM_H(LINE)
            ENDDO
        END SUBROUTINE HT1D_SYNC_OUTPUT_D2H

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_COMPUTE_HTC_GPU(N_LINES,TOTAL_WALL_CELLS,WALL_INDEX_D,WALL_TOPO,WALL_SF_INDEX_D, &
            SF_THERMAL_BC_INDEX_D,SF_H_FIXED_D,SF_CONV_LENGTH_D,WALL_RDN_D,WALL_U_TANG_D,WALL_TMP_G_D,WALL_TMP_F_D, &
            WALL_RHO_G_D,WALL_ZZ_GD,MU_RSQMW_ZD_IN,K_RSQMW_ZD_IN,RSQ_MW_ZD_IN,WALL_HEAT_TRANS_COEF_D, &
            GRAV_IN,PR_AIR_IN,N_TRACKED_SPECIES,I_MAX_TEMP_IN)
            INTEGER, VALUE :: N_LINES,TOTAL_WALL_CELLS,N_TRACKED_SPECIES,I_MAX_TEMP_IN
            INTEGER, DEVICE :: WALL_INDEX_D(*),WALL_SF_INDEX_D(0:*),SF_THERMAL_BC_INDEX_D(0:*)
            TYPE(WALL_TOPO_AOS_TYPE), DEVICE :: WALL_TOPO(0:*)
            REAL(EB), DEVICE :: SF_H_FIXED_D(0:*),SF_CONV_LENGTH_D(0:*),WALL_RDN_D(0:*),WALL_U_TANG_D(0:*)
            REAL(EB), DEVICE :: WALL_TMP_G_D(0:*),WALL_TMP_F_D(0:*),WALL_RHO_G_D(0:*)
            REAL(EB), DEVICE :: WALL_ZZ_GD(1:TOTAL_WALL_CELLS,1:*),MU_RSQMW_ZD_IN(0:I_MAX_TEMP_IN,1:*), &
                                K_RSQMW_ZD_IN(0:I_MAX_TEMP_IN,1:*),RSQ_MW_ZD_IN(*)
            REAL(EB), DEVICE :: WALL_HEAT_TRANS_COEF_D(0:*)
            REAL(EB), VALUE :: GRAV_IN,PR_AIR_IN

            INTEGER :: LINE,IW,SF_IDX,ITMP,N,IOR
            REAL(EB) :: H_FIXED,CONV_LENGTH,DN,TMP_G,TMP_F,DTMP,TMP_FILM,RE,GR,RA,NUSSELT_FORCED,NUSSELT_FREE
            REAL(EB) :: MU_G,K_G,NUMER,DENOM,PR_ONTH,ONTH,ONSI

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            IW = WALL_INDEX_D(LINE)
            IF (IW<=0) RETURN
            IF (WALL_TOPO(IW)%BOUNDARY_TYPE==0) RETURN
            SF_IDX = WALL_SF_INDEX_D(IW)
            IF (SF_THERMAL_BC_INDEX_D(SF_IDX)/=THERMALLY_THICK) RETURN

            H_FIXED = SF_H_FIXED_D(SF_IDX)
            IF (H_FIXED>=0._EB) THEN
                WALL_HEAT_TRANS_COEF_D(IW) = H_FIXED
                RETURN
            ENDIF

            CONV_LENGTH = SF_CONV_LENGTH_D(SF_IDX)
            TMP_G = WALL_TMP_G_D(IW)
            TMP_F = WALL_TMP_F_D(IW)
            DTMP = TMP_G-TMP_F
            TMP_FILM = MAX(1._EB,TMP_F+(1._EB/3._EB)*DTMP)
            ITMP = MAX(0,MIN(I_MAX_TEMP_IN,NINT(TMP_FILM)))
            NUMER = 0._EB
            DENOM = 0._EB
            DO N=1,N_TRACKED_SPECIES
                NUMER = NUMER+K_RSQMW_ZD_IN(ITMP,N)*WALL_ZZ_GD(IW,N)
                DENOM = DENOM+WALL_ZZ_GD(IW,N)*RSQ_MW_ZD_IN(N)
            ENDDO
            IF (ABS(DENOM)>TWO_EPSILON_EB) THEN
                K_G = NUMER/DENOM
            ELSE
                K_G = 0._EB
            ENDIF
            NUMER = 0._EB
            DENOM = 0._EB
            DO N=1,N_TRACKED_SPECIES
                NUMER = NUMER+MU_RSQMW_ZD_IN(ITMP,N)*WALL_ZZ_GD(IW,N)
                DENOM = DENOM+WALL_ZZ_GD(IW,N)*RSQ_MW_ZD_IN(N)
            ENDDO
            IF (ABS(DENOM)>TWO_EPSILON_EB) THEN
                MU_G = NUMER/DENOM
            ELSE
                MU_G = 0._EB
            ENDIF
            IF (ABS(MU_G)<=TWO_EPSILON_EB .OR. ABS(K_G)<=TWO_EPSILON_EB .OR. CONV_LENGTH<=TWO_EPSILON_EB) THEN
                WALL_HEAT_TRANS_COEF_D(IW) = 0._EB
                RETURN
            ENDIF

            ONTH = 1._EB/3._EB
            ONSI = 1._EB/6._EB
            PR_ONTH = PR_AIR_IN**ONTH
            RE = MAX(0._EB,WALL_RHO_G_D(IW)*WALL_U_TANG_D(IW)*CONV_LENGTH/MU_G)
            GR = GRAV_IN*ABS(DTMP)*CONV_LENGTH**3*(WALL_RHO_G_D(IW)/MU_G)**2/TMP_FILM
            NUSSELT_FORCED = 0.0296_EB*RE**0.8_EB*PR_ONTH
            RA = GR*PR_AIR_IN
            IOR = WALL_TOPO(IW)%IOR
            SELECT CASE(ABS(IOR))
                CASE(0:2)
                    NUSSELT_FREE = (0.825_EB+0.324_EB*RA**ONSI)**2
                CASE(3)
                    IF ((IOR==3 .AND. DTMP<0._EB) .OR. (IOR==-3 .AND. DTMP>=0._EB)) THEN
                        IF (RA<1.E7_EB) THEN
                            NUSSELT_FREE = 0.54_EB*RA**0.25_EB
                        ELSE
                            NUSSELT_FREE = 0.15_EB*RA**ONTH
                        ENDIF
                    ELSE
                        NUSSELT_FREE = 0.52_EB*RA**0.2_EB
                    ENDIF
                CASE DEFAULT
                    NUSSELT_FREE = 0._EB
            END SELECT
            WALL_HEAT_TRANS_COEF_D(IW) = MAX(NUSSELT_FREE,NUSSELT_FORCED,2._EB*CONV_LENGTH*MAX(0._EB,WALL_RDN_D(IW)))* &
                K_G/CONV_LENGTH
        END SUBROUTINE HT1D_COMPUTE_HTC_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_LOAD_THIN_BOUNDARY_GPU(N_LINES,LINE_TYPE_D,THIN_INDEX_D,THIN_WALL_M_D,THIN_WALL_P_D, &
            WALL_TMP_G_D,WALL_HEAT_TRANS_COEF_D,WALL_Q_RAD_IN_D,THIN_TMP_G_D,THIN_HTC_D,THIN_Q_RAD_IN_D)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: LINE_TYPE_D(*),THIN_INDEX_D(*),THIN_WALL_M_D(*),THIN_WALL_P_D(*)
            REAL(EB), DEVICE :: WALL_TMP_G_D(0:*),WALL_HEAT_TRANS_COEF_D(0:*),WALL_Q_RAD_IN_D(0:*)
            REAL(EB), DEVICE :: THIN_TMP_G_D(*),THIN_HTC_D(*),THIN_Q_RAD_IN_D(*)
            INTEGER :: LINE,IW_M,IW_P,N
            REAL(EB) :: TMP_M,TMP_P,Q_M,Q_P

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. LINE_TYPE_D(LINE)==0) RETURN
            N = THIN_INDEX_D(LINE)
            IF (N<=0) RETURN
            IW_M = THIN_WALL_M_D(N)
            IW_P = THIN_WALL_P_D(N)
            N = 0
            TMP_M = 0._EB
            TMP_P = 0._EB
            Q_M = 0._EB
            Q_P = 0._EB
            IF (IW_M>0) THEN
                N = N + 1
                TMP_M = WALL_TMP_G_D(IW_M)
                Q_M = WALL_Q_RAD_IN_D(IW_M)
                THIN_HTC_D(LINE) = MAX(0._EB,WALL_HEAT_TRANS_COEF_D(IW_M))
            ENDIF
            IF (IW_P>0) THEN
                N = N + 1
                TMP_P = WALL_TMP_G_D(IW_P)
                Q_P = WALL_Q_RAD_IN_D(IW_P)
                IF (IW_M<=0) THIN_HTC_D(LINE) = MAX(0._EB,WALL_HEAT_TRANS_COEF_D(IW_P))
            ENDIF
            IF (N>0) THEN
                THIN_TMP_G_D(LINE) = (TMP_M+TMP_P)/REAL(N,EB)
                THIN_Q_RAD_IN_D(LINE) = (Q_M+Q_P)/REAL(N,EB)
            ELSE
                THIN_TMP_G_D(LINE) = 0._EB
                THIN_Q_RAD_IN_D(LINE) = 0._EB
                THIN_HTC_D(LINE) = 0._EB
            ENDIF
        END SUBROUTINE HT1D_LOAD_THIN_BOUNDARY_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_LOAD_BOUNDARY_GPU(N_LINES,WALL_INDEX_D,BACK_INDEX_D,BACK_LINE_D,BACK_MESH_D, &
            BACK_REMOTE_D,BACKSIDE_VALID_D,BACKING_D,LINE_TYPE_D,BACK_TYPE_D,NODE_OFFSET_D,NWP_D,TMP_D,LINE_K_D, &
            THIN_TMP_G_D,THIN_HTC_D,THIN_Q_RAD_IN_D,WALL_TOPO, &
            WALL_TMP_G_D,WALL_TMP_F_D,WALL_HEAT_TRANS_COEF_D,WALL_Q_RAD_IN_D,WALL_EMISSIVITY_D,TMP_0D, &
            TMP_G_F_D,TMP_G_B_D,TMP_F_D,TMP_B_D,HTCF_D,HTCB_D,Q_RAD_IN_F_D,Q_RAD_IN_B_D,EMISSIVITY_F_D, &
            EMISSIVITY_B_D,RAD_FRONT_D,RAD_BACK_D,DIRICHLET_FRONT_D,DIRICHLET_BACK_D,TMP_BACK_TARGET_D,RAMP_TMP_BACK_D, &
            COEFF_VALID_D,DT_SUB_D, &
            DXF_D,DXB_D,RADIATION_FLAG,T_ELAPSED,H_FIXED_B_D,TMP_G_BACK_D,RAMP_H_FIXED_B_D,RAMP_TMP_G_BACK_D, &
            RAMP_T_MIN,RAMP_SPAN,RAMP_RDT,RAMP_NPOINTS,RAMP_OFFSET,RAMP_INTERP, &
            SURF_INDEX_D,SF_TMP_FRONT_D,SF_RAMP_TEMP_INDEX_D,SF_RAMP_TEMP_TAU_D)
            INTEGER, VALUE :: N_LINES,RADIATION_FLAG
            INTEGER, DEVICE :: WALL_INDEX_D(*),BACK_INDEX_D(*),BACK_LINE_D(*),BACK_MESH_D(*),BACK_REMOTE_D(*), &
                                BACKSIDE_VALID_D(*),BACKING_D(*),LINE_TYPE_D(*),BACK_TYPE_D(*),NODE_OFFSET_D(*),NWP_D(*), &
                                LINE_K_D(*),COEFF_VALID_D(*)
            INTEGER, DEVICE :: RAD_FRONT_D(*),RAD_BACK_D(*),DIRICHLET_FRONT_D(*),DIRICHLET_BACK_D(*)
            INTEGER, DEVICE :: RAMP_TMP_BACK_D(*)
            TYPE(WALL_TOPO_AOS_TYPE), DEVICE :: WALL_TOPO(0:*)
            REAL(EB), DEVICE :: WALL_TMP_G_D(0:*),WALL_TMP_F_D(0:*),WALL_HEAT_TRANS_COEF_D(0:*),WALL_Q_RAD_IN_D(0:*), &
                                WALL_EMISSIVITY_D(0:*)
            REAL(EB), DEVICE :: TMP_0D(0:*),TMP_G_F_D(*),TMP_G_B_D(*),TMP_F_D(*),TMP_B_D(*),TMP_D(*)
            REAL(EB), DEVICE :: HTCF_D(*),HTCB_D(*),Q_RAD_IN_F_D(*),Q_RAD_IN_B_D(*),EMISSIVITY_F_D(*),EMISSIVITY_B_D(*)
            REAL(EB), DEVICE :: THIN_TMP_G_D(*),THIN_HTC_D(*),THIN_Q_RAD_IN_D(*)
            REAL(EB), DEVICE :: DT_SUB_D(*),DXF_D(*),DXB_D(*)
            REAL(EB), DEVICE :: TMP_BACK_TARGET_D(*)
            REAL(EB), VALUE :: T_ELAPSED
            REAL(EB), DEVICE :: H_FIXED_B_D(*),TMP_G_BACK_D(*)
            INTEGER, DEVICE :: RAMP_H_FIXED_B_D(*),RAMP_TMP_G_BACK_D(*)
            REAL(EB), DEVICE :: RAMP_T_MIN(0:*),RAMP_SPAN(0:*),RAMP_RDT(0:*),RAMP_INTERP(*)
            INTEGER, DEVICE :: RAMP_NPOINTS(0:*),RAMP_OFFSET(0:*)
            INTEGER, DEVICE :: SURF_INDEX_D(*),SF_RAMP_TEMP_INDEX_D(0:*)
            REAL(EB), DEVICE :: SF_TMP_FRONT_D(0:*),SF_RAMP_TEMP_TAU_D(0:*)

            INTEGER :: LINE,IW,BL,BACKING,BASE,NWP,SF_INDEX,K_FRONT

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN

            COEFF_VALID_D(LINE) = 1
            IF (NWP_D(LINE)<1) THEN
                COEFF_VALID_D(LINE) = 0
                RETURN
            ENDIF
            IW = WALL_INDEX_D(LINE)
            IF (LINE_TYPE_D(LINE)==0) THEN
                IF (WALL_TOPO(IW)%BOUNDARY_TYPE/=SOLID_BOUNDARY) THEN
                    COEFF_VALID_D(LINE) = 0
                    RETURN
                ENDIF
                TMP_G_F_D(LINE) = WALL_TMP_G_D(IW)
                TMP_F_D(LINE) = WALL_TMP_F_D(IW)
                HTCF_D(LINE) = MAX(0._EB,WALL_HEAT_TRANS_COEF_D(IW))
                Q_RAD_IN_F_D(LINE) = WALL_Q_RAD_IN_D(IW)
                EMISSIVITY_F_D(LINE) = MAX(0._EB,WALL_EMISSIVITY_D(IW))
            ELSE
                BASE = NODE_OFFSET_D(LINE)
                NWP = NWP_D(LINE)
                TMP_G_F_D(LINE) = THIN_TMP_G_D(LINE)
                TMP_F_D(LINE) = 0.5_EB*(TMP_D(BASE)+TMP_D(BASE+1))
                HTCF_D(LINE) = MAX(0._EB,THIN_HTC_D(LINE))
                Q_RAD_IN_F_D(LINE) = THIN_Q_RAD_IN_D(LINE)
                EMISSIVITY_F_D(LINE) = MAX(0._EB,EMISSIVITY_F_D(LINE))
            ENDIF
            ! TMP_FRONT, not the previous wall temperature, is the Dirichlet target.
            IF (DIRICHLET_FRONT_D(LINE)/=0) THEN
                SF_INDEX = SURF_INDEX_D(LINE)
                K_FRONT = LINE_K_D(LINE)
                IF (LINE_TYPE_D(LINE)==0) K_FRONT = WALL_TOPO(IW)%KKG
                TMP_F_D(LINE) = TMP_0D(K_FRONT) + &
                    EVALUATE_RAMP_DEVICE(T_ELAPSED,SF_RAMP_TEMP_INDEX_D(SF_INDEX),SF_RAMP_TEMP_TAU_D(SF_INDEX), &
                        RAMP_T_MIN,RAMP_SPAN,RAMP_RDT,RAMP_NPOINTS,RAMP_OFFSET,RAMP_INTERP)* &
                    (SF_TMP_FRONT_D(SF_INDEX)-TMP_0D(K_FRONT))
            ENDIF
            RAD_FRONT_D(LINE) = RADIATION_FLAG
            RAD_BACK_D(LINE) = 0

            BACKING = BACKING_D(LINE)
            IF (BACKING==EXPOSED .AND. BACK_REMOTE_D(LINE)/=0) THEN
                IF (BACKSIDE_VALID_D(LINE)==0) THEN
                    COEFF_VALID_D(LINE) = 0
                    RETURN
                ENDIF
                RAD_BACK_D(LINE) = RADIATION_FLAG
            ELSEIF (BACKING==VOID) THEN
                IF (LINE_TYPE_D(LINE)==0) THEN
                    TMP_G_B_D(LINE) = TMP_0D(WALL_TOPO(IW)%KK)
                ELSE
                    TMP_G_B_D(LINE) = TMP_0D(LINE_K_D(LINE))
                ENDIF
                IF (DIRICHLET_BACK_D(LINE)/=0) TMP_B_D(LINE) = TMP_G_B_D(LINE) + &
                    EVALUATE_RAMP_DEVICE(T_ELAPSED,RAMP_TMP_BACK_D(LINE),1._EB, &
                        RAMP_T_MIN,RAMP_SPAN,RAMP_RDT,RAMP_NPOINTS,RAMP_OFFSET,RAMP_INTERP)* &
                    (TMP_BACK_TARGET_D(LINE)-TMP_G_B_D(LINE))
                IF (TMP_G_BACK_D(LINE)>0._EB) TMP_G_B_D(LINE) = TMP_G_B_D(LINE) + &
                    EVALUATE_RAMP_DEVICE(T_ELAPSED,RAMP_TMP_G_BACK_D(LINE),1._EB, &
                        RAMP_T_MIN,RAMP_SPAN,RAMP_RDT,RAMP_NPOINTS,RAMP_OFFSET,RAMP_INTERP)* &
                    (TMP_G_BACK_D(LINE)-TMP_G_B_D(LINE))
                RAD_BACK_D(LINE) = RADIATION_FLAG
                Q_RAD_IN_B_D(LINE) = EMISSIVITY_B_D(LINE)*SIGMA*TMP_G_B_D(LINE)**4
                IF (H_FIXED_B_D(LINE)>=0._EB) THEN
                    HTCB_D(LINE) = H_FIXED_B_D(LINE)
                    IF (RAMP_H_FIXED_B_D(LINE)>0) HTCB_D(LINE) = HTCB_D(LINE)* &
                        EVALUATE_RAMP_DEVICE(T_ELAPSED,RAMP_H_FIXED_B_D(LINE),1._EB, &
                            RAMP_T_MIN,RAMP_SPAN,RAMP_RDT,RAMP_NPOINTS,RAMP_OFFSET,RAMP_INTERP)
                ENDIF
                Q_RAD_IN_B_D(LINE) = EMISSIVITY_B_D(LINE)*SIGMA*TMP_G_B_D(LINE)**4
                RAD_BACK_D(LINE) = RADIATION_FLAG
            ELSEIF (BACKING==EXPOSED) THEN
                BL = BACK_LINE_D(LINE)
                IF (BL>0) THEN
                    IF (BACK_TYPE_D(LINE)==0) THEN
                        IW = WALL_INDEX_D(BL)
                    ELSE
                        IW = 0
                    ENDIF
                ELSE
                    IW = BACK_INDEX_D(LINE)
                ENDIF
                IF (IW>0) THEN
                    TMP_G_B_D(LINE) = WALL_TMP_G_D(IW)
                    ! Use the opposite wall temperature for fixed and exposed backsides.
                    TMP_B_D(LINE) = WALL_TMP_F_D(IW)
                    HTCB_D(LINE) = MAX(0._EB,WALL_HEAT_TRANS_COEF_D(IW))
                    Q_RAD_IN_B_D(LINE) = WALL_Q_RAD_IN_D(IW)
                    EMISSIVITY_B_D(LINE) = MAX(0._EB,WALL_EMISSIVITY_D(IW))
                    RAD_BACK_D(LINE) = RADIATION_FLAG
                ELSEIF (BL>0 .AND. BACK_TYPE_D(LINE)/=0) THEN
                    BASE = NODE_OFFSET_D(BL)
                    NWP = NWP_D(BL)
                    TMP_G_B_D(LINE) = THIN_TMP_G_D(BL)
                    TMP_B_D(LINE) = 0.5_EB*(TMP_D(BASE+NWP)+TMP_D(BASE+NWP+1))
                    HTCB_D(LINE) = MAX(0._EB,THIN_HTC_D(BL))
                    Q_RAD_IN_B_D(LINE) = THIN_Q_RAD_IN_D(BL)
                    EMISSIVITY_B_D(LINE) = MAX(0._EB,EMISSIVITY_F_D(BL))
                    RAD_BACK_D(LINE) = RADIATION_FLAG
                ENDIF
            ELSE
                Q_RAD_IN_B_D(LINE) = 0._EB
                EMISSIVITY_B_D(LINE) = 0._EB
                HTCB_D(LINE) = 0._EB
                TMP_G_B_D(LINE) = TMP_F_D(LINE)
                TMP_B_D(LINE) = TMP_F_D(LINE)
            ENDIF
        END SUBROUTINE HT1D_LOAD_BOUNDARY_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_UPDATE_SURFACE_GPU(N_LINES,WALL_INDEX_D,LINE_TYPE_D,NODE_OFFSET_D,NWP_D,TMP_D,TMP_G_F_D, &
            TMP_F_OLD_D,TMP_B_D,HTCF_D,EMISSIVITY_D,COEFF_VALID_D,DT_SUB_D,Q_CON_ACCUM_D,Q_RAD_ACCUM_D,WALL_TMP_F_D, &
            WALL_Q_CON_F_D,WALL_Q_RAD_OUT_D,RADIATION_FLAG)
            INTEGER, VALUE :: N_LINES,RADIATION_FLAG
            INTEGER, DEVICE :: WALL_INDEX_D(*),LINE_TYPE_D(*),NODE_OFFSET_D(*),NWP_D(*),COEFF_VALID_D(*)
            REAL(EB), DEVICE :: TMP_D(*),TMP_G_F_D(*),TMP_F_OLD_D(*),TMP_B_D(*),HTCF_D(*),EMISSIVITY_D(*)
            REAL(EB), DEVICE :: DT_SUB_D(*),Q_CON_ACCUM_D(*),Q_RAD_ACCUM_D(*)
            REAL(EB), DEVICE :: WALL_TMP_F_D(0:*),WALL_Q_CON_F_D(0:*),WALL_Q_RAD_OUT_D(0:*)

            INTEGER :: LINE,IW,BASE,NWP
            REAL(EB) :: TMP_F_OLD,TMP_F_NEW,TMP_B_NEW,DTMP,EMISSIVITY,DT_SUB

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. COEFF_VALID_D(LINE)==0) RETURN
            IW = WALL_INDEX_D(LINE)
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            IF (NWP<1) RETURN

            TMP_F_OLD = TMP_F_OLD_D(LINE)
            TMP_F_NEW = 0.5_EB*(TMP_D(BASE)+TMP_D(BASE+1))
            TMP_B_NEW = 0.5_EB*(TMP_D(BASE+NWP)+TMP_D(BASE+NWP+1))
            DTMP = TMP_G_F_D(LINE)-0.5_EB*(TMP_F_OLD+TMP_F_NEW)
            DT_SUB = DT_SUB_D(LINE)
            IF (LINE_TYPE_D(LINE)==0) WALL_TMP_F_D(IW) = TMP_F_NEW
            Q_CON_ACCUM_D(LINE) = Q_CON_ACCUM_D(LINE)+HTCF_D(LINE)*DTMP*DT_SUB
            TMP_F_OLD_D(LINE) = TMP_F_NEW
            TMP_B_D(LINE) = TMP_B_NEW
            EMISSIVITY = MAX(0._EB,EMISSIVITY_D(LINE))
            IF (RADIATION_FLAG/=0) THEN
                Q_RAD_ACCUM_D(LINE) = Q_RAD_ACCUM_D(LINE)+DT_SUB*(TMP_F_OLD**4 + &
                    2._EB*TMP_F_OLD**3*(TMP_F_NEW-TMP_F_OLD))
            ENDIF
        END SUBROUTINE HT1D_UPDATE_SURFACE_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_INIT_SUBSTEP_BATCH_GPU(N_LINES,COEFF_VALID_D,T_BC_SUB_D,Q_CON_ACCUM_D, &
            Q_RAD_ACCUM_D,LINE_ACTIVE_D,DT_BC_D,DT_SUB_D)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: COEFF_VALID_D(*),LINE_ACTIVE_D(*)
            REAL(EB), DEVICE :: T_BC_SUB_D(*),Q_CON_ACCUM_D(*),Q_RAD_ACCUM_D(*),DT_BC_D(*),DT_SUB_D(*)

            INTEGER :: LINE

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            T_BC_SUB_D(LINE) = 0._EB
            DT_SUB_D(LINE) = DT_BC_D(LINE)
            Q_CON_ACCUM_D(LINE) = 0._EB
            Q_RAD_ACCUM_D(LINE) = 0._EB
            LINE_ACTIVE_D(LINE) = COEFF_VALID_D(LINE)
        END SUBROUTINE HT1D_INIT_SUBSTEP_BATCH_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_ADVANCE_SUBSTEP_BATCH_GPU(N_LINES,COEFF_VALID_D,LINE_ACTIVE_D,T_BC_SUB_D, &
            DT_SUB_D,DT_BC_D,TWO_EPS_D)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: COEFF_VALID_D(*),LINE_ACTIVE_D(*)
            REAL(EB), DEVICE :: T_BC_SUB_D(*),DT_SUB_D(*),DT_BC_D(*)
            REAL(EB), VALUE :: TWO_EPS_D

            INTEGER :: LINE
            REAL(EB) :: T_BC_SUB,DT_SUB

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. LINE_ACTIVE_D(LINE)==0) RETURN
            DT_SUB = DT_SUB_D(LINE)
            T_BC_SUB = MIN(DT_BC_D(LINE),T_BC_SUB_D(LINE)+MAX(0._EB,DT_SUB))
            T_BC_SUB_D(LINE) = T_BC_SUB
            IF (DT_SUB<=TWO_EPS_D .OR. T_BC_SUB>=DT_BC_D(LINE)-TWO_EPS_D) THEN
                LINE_ACTIVE_D(LINE) = 0
                COEFF_VALID_D(LINE) = 0
            ENDIF
        END SUBROUTINE HT1D_ADVANCE_SUBSTEP_BATCH_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_FINALIZE_SURFACE_BATCH_GPU(N_LINES,WALL_INDEX_D,LINE_TYPE_D,Q_CON_ACCUM_D,Q_RAD_ACCUM_D, &
            EMISSIVITY_D,WALL_Q_CON_F_D,WALL_Q_RAD_OUT_D,DT_BC_D,LINE_ELIGIBLE_D,RADIATION_FLAG)
            INTEGER, VALUE :: N_LINES,RADIATION_FLAG
            INTEGER, DEVICE :: WALL_INDEX_D(*),LINE_TYPE_D(*),LINE_ELIGIBLE_D(*)
            REAL(EB), DEVICE :: Q_CON_ACCUM_D(*),Q_RAD_ACCUM_D(*),EMISSIVITY_D(*)
            REAL(EB), DEVICE :: WALL_Q_CON_F_D(0:*),WALL_Q_RAD_OUT_D(0:*),DT_BC_D(*)

            INTEGER :: LINE,IW
            REAL(EB) :: EMISSIVITY

            LINE = (BLOCKIDX%X-1)*BLOCKDIM%X + THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. LINE_ELIGIBLE_D(LINE)==0 .OR. DT_BC_D(LINE)<=TWO_EPSILON_EB) RETURN
            IW = WALL_INDEX_D(LINE)
            IF (LINE_TYPE_D(LINE)==0) WALL_Q_CON_F_D(IW) = Q_CON_ACCUM_D(LINE)/DT_BC_D(LINE)
            IF (LINE_TYPE_D(LINE)/=0) Q_CON_ACCUM_D(LINE) = Q_CON_ACCUM_D(LINE)/DT_BC_D(LINE)
            IF (RADIATION_FLAG/=0) THEN
                EMISSIVITY = MAX(0._EB,EMISSIVITY_D(LINE))
                IF (LINE_TYPE_D(LINE)==0) THEN
                    WALL_Q_RAD_OUT_D(IW) = SIGMA*EMISSIVITY*Q_RAD_ACCUM_D(LINE)/DT_BC_D(LINE)
                ELSE
                    Q_RAD_ACCUM_D(LINE) = SIGMA*EMISSIVITY*Q_RAD_ACCUM_D(LINE)/DT_BC_D(LINE)
                ENDIF
            ELSE
                IF (LINE_TYPE_D(LINE)==0) THEN
                    WALL_Q_RAD_OUT_D(IW) = 0._EB
                ELSE
                    Q_RAD_ACCUM_D(LINE) = 0._EB
                ENDIF
            ENDIF
        END SUBROUTINE HT1D_FINALIZE_SURFACE_BATCH_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_BUILD_FO_LIMIT_GPU(N_LINES,NODE_OFFSET_D,NWP_D,DX_D,K_S_D,RHO_C_S_D, &
            DT_FO_D,CHECK_FO_IN)
            INTEGER, VALUE :: N_LINES,CHECK_FO_IN
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*)
            REAL(EB), DEVICE :: DX_D(*),K_S_D(*),RHO_C_S_D(*),DT_FO_D(*)

            INTEGER :: LINE,BASE,NWP,TID,I,IDX,OFFSET
            REAL(EB) :: DT_LOCAL
            REAL(EB), SHARED :: DT_SHARED(HT1D_THREADS)

            LINE = BLOCKIDX%X
            TID = THREADIDX%X
            DT_LOCAL = HUGE(1._EB)
            IF (LINE>=1 .AND. LINE<=N_LINES .AND. CHECK_FO_IN/=0) THEN
                BASE = NODE_OFFSET_D(LINE)
                NWP = NWP_D(LINE)
                DO I=TID,NWP,BLOCKDIM%X
                    IDX = BASE + I
                    IF (K_S_D(IDX)>TWO_EPSILON_EB .AND. RHO_C_S_D(IDX)>TWO_EPSILON_EB) &
                        DT_LOCAL = MIN(DT_LOCAL,DX_D(IDX)**2*RHO_C_S_D(IDX)/K_S_D(IDX))
                ENDDO
            ENDIF

            DT_SHARED(TID) = DT_LOCAL
            CALL SYNCTHREADS()
            OFFSET = BLOCKDIM%X/2
            DO WHILE (OFFSET>=1)
                IF (TID<=OFFSET) DT_SHARED(TID) = MIN(DT_SHARED(TID),DT_SHARED(TID+OFFSET))
                CALL SYNCTHREADS()
                OFFSET = OFFSET/2
            ENDDO
            IF (TID==1 .AND. LINE>=1 .AND. LINE<=N_LINES) DT_FO_D(LINE) = DT_SHARED(1)
        END SUBROUTINE HT1D_BUILD_FO_LIMIT_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_SELECT_SUBSTEP_BATCH_GPU(N_LINES,NODE_OFFSET_D,NWP_D,COEFF_VALID_D,Q_S_D, &
            RHO_C_S_D,DT_FO_D,T_BC_SUB_D,DT_SUB_D,LINE_ACTIVE_D,DT_BC_D,DELTA_TMP_MAX_D,TIME_STEP_FACTOR_D, &
            WALL_INCREMENT,TWO_EPS_D,USE_FO,ADAPT_SUBSTEP)
            INTEGER, VALUE :: N_LINES,WALL_INCREMENT,USE_FO,ADAPT_SUBSTEP
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),COEFF_VALID_D(*),LINE_ACTIVE_D(*)
            REAL(EB), DEVICE :: Q_S_D(*),RHO_C_S_D(*),DT_FO_D(*),T_BC_SUB_D(*),DT_SUB_D(*),DT_BC_D(*)
            REAL(EB), DEVICE :: DELTA_TMP_MAX_D(*),TIME_STEP_FACTOR_D(*)
            REAL(EB), VALUE :: TWO_EPS_D

            INTEGER :: LINE,BASE,NWP,TID,I,IDX,NREDUCE,OFFSET
            REAL(EB) :: TMP_RATIO,DELTA_TMP,DT_SUB,DT_FO_USE,DELTA_TMP_MAX
            REAL(EB), SHARED :: MAX_RATIO(HT1D_THREADS)

            LINE = BLOCKIDX%X
            TID = THREADIDX%X
            TMP_RATIO = TWO_EPS_D
            IF (LINE>=1 .AND. LINE<=N_LINES .AND. LINE_ACTIVE_D(LINE)/=0 .AND. COEFF_VALID_D(LINE)/=0) THEN
                BASE = NODE_OFFSET_D(LINE)
                NWP = NWP_D(LINE)
                DELTA_TMP_MAX = DELTA_TMP_MAX_D(LINE)
                IF (DELTA_TMP_MAX>TWO_EPS_D) THEN
                    DO I=TID,NWP,BLOCKDIM%X
                        IDX = BASE + I
                        IF (RHO_C_S_D(IDX)>TWO_EPS_D) THEN
                            DELTA_TMP = DT_BC_D(LINE)*Q_S_D(IDX)/RHO_C_S_D(IDX)
                            TMP_RATIO = MAX(TMP_RATIO,ABS(DELTA_TMP)/DELTA_TMP_MAX)
                        ENDIF
                    ENDDO
                ENDIF
            ENDIF

            MAX_RATIO(TID) = TMP_RATIO
            CALL SYNCTHREADS()
            OFFSET = BLOCKDIM%X/2
            DO WHILE (OFFSET>=1)
                IF (TID<=OFFSET) MAX_RATIO(TID) = MAX(MAX_RATIO(TID),MAX_RATIO(TID+OFFSET))
                CALL SYNCTHREADS()
                OFFSET = OFFSET/2
            ENDDO

            IF (TID==1 .AND. LINE>=1 .AND. LINE<=N_LINES .AND. LINE_ACTIVE_D(LINE)/=0 .AND. &
                COEFF_VALID_D(LINE)/=0) THEN
                NREDUCE = MAX(1,MIN(NINT(TIME_STEP_FACTOR_D(LINE)*REAL(WALL_INCREMENT,EB)), &
                    MAX(1,NINT(MAX_RATIO(1)))))
                DT_SUB = DT_BC_D(LINE)/REAL(NREDUCE,EB)
                IF (USE_FO/=0) THEN
                    DT_FO_USE = DT_FO_D(LINE)
                ELSE
                    DT_FO_USE = HUGE(1._EB)
                ENDIF
                DT_SUB = MIN(DT_BC_D(LINE)-T_BC_SUB_D(LINE),DT_SUB,DT_FO_USE)
                IF (ADAPT_SUBSTEP==0) DT_SUB = DT_BC_D(LINE)-T_BC_SUB_D(LINE)
                DT_SUB_D(LINE) = MAX(0._EB,DT_SUB)
                IF (DT_SUB_D(LINE)<=TWO_EPS_D) THEN
                    LINE_ACTIVE_D(LINE) = 0
                    COEFF_VALID_D(LINE) = 0
                ENDIF
            ENDIF
        END SUBROUTINE HT1D_SELECT_SUBSTEP_BATCH_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_BUILD_MATERIAL_PROPERTIES_GPU(N_LINES,NODE_OFFSET_D,NWP_D,MATL_OFFSET_D, &
            N_MATL_D,LAYER_INDEX_D,MATL_INDEX_D,MATL_COMP_OFFSET_D,MATL_COMP_RHO_D,MATL_LAYER_OFFSET_D,DENSITY_ADJUST_D, &
            PACKING_RATIO_D,MATL_RHO_S_D,MATL_K_S_D,MATL_C_S_D,TMP_D,DX_WGT_D,K_NODE_D,K_S_D,RHO_C_S_D,VALID_D,I_MAX_TEMP_IN)
            INTEGER, VALUE :: N_LINES,I_MAX_TEMP_IN
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),MATL_OFFSET_D(*),N_MATL_D(*)
            INTEGER, DEVICE :: LAYER_INDEX_D(*),MATL_INDEX_D(*),MATL_COMP_OFFSET_D(*),MATL_LAYER_OFFSET_D(*),VALID_D(*)
            REAL(EB), DEVICE :: MATL_COMP_RHO_D(*),DENSITY_ADJUST_D(*),PACKING_RATIO_D(*)
            REAL(EB), DEVICE :: MATL_RHO_S_D(*),MATL_K_S_D(0:I_MAX_TEMP_IN,1:*),MATL_C_S_D(0:I_MAX_TEMP_IN,1:*)
            REAL(EB), DEVICE :: TMP_D(*),DX_WGT_D(*),K_NODE_D(*),K_S_D(*),RHO_C_S_D(*)

            INTEGER :: LINE,BASE,NWP,NMATL,MATL_BASE,LAYER_BASE,I,M,ITMP,IDX,LOCAL_MATL,LAYER
            INTEGER :: COMP_BASE
            REAL(EB) :: RHO_COMP,RHO_ADJUSTED,VOLSUM,KSUM,RHOCSUM,PACKING

            LINE = BLOCKIDX%X
            IF (LINE<1 .OR. LINE>N_LINES) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            NMATL = N_MATL_D(LINE)
            MATL_BASE = MATL_OFFSET_D(LINE)
            LAYER_BASE = MATL_LAYER_OFFSET_D(LINE)

            IF (VALID_D(LINE)/=0) THEN
                DO I=THREADIDX%X,NWP,BLOCKDIM%X
                    IDX = BASE + I
                    LAYER = MAX(1,LAYER_INDEX_D(IDX))
                    ITMP = MAX(0,MIN(I_MAX_TEMP_IN-1,INT(TMP_D(IDX))))
                    VOLSUM = 0._EB
                    KSUM = 0._EB
                    RHOCSUM = 0._EB
                    DO M=1,NMATL
                        LOCAL_MATL = MATL_INDEX_D(MATL_BASE+M-1)
                        COMP_BASE = MATL_COMP_OFFSET_D(MATL_BASE+M-1)
                        RHO_COMP = MATL_COMP_RHO_D(COMP_BASE+I)
                        IF (RHO_COMP<=TWO_EPSILON_EB) CYCLE
                        RHO_ADJUSTED = MATL_RHO_S_D(LOCAL_MATL)*DENSITY_ADJUST_D(LAYER_BASE+(LAYER-1)*NMATL+M-1)
                        VOLSUM = VOLSUM + RHO_COMP/RHO_ADJUSTED
                        KSUM = KSUM + RHO_COMP*MATL_K_S_D(ITMP,LOCAL_MATL)/RHO_ADJUSTED
                        RHOCSUM = RHOCSUM + RHO_COMP*MATL_C_S_D(ITMP,LOCAL_MATL)
                    ENDDO
                    PACKING = PACKING_RATIO_D(IDX)
                    IF (PACKING>0._EB) KSUM = KSUM*PACKING
                    IF (VOLSUM>0._EB) KSUM = KSUM/VOLSUM
                    IF (KSUM<=TWO_EPSILON_EB) KSUM = 10000._EB
                    IF (RHOCSUM<=TWO_EPSILON_EB) RHOCSUM = 0.001_EB
                    K_NODE_D(IDX) = KSUM
                    RHO_C_S_D(IDX) = RHOCSUM
                ENDDO
            ENDIF

            CALL SYNCTHREADS()
            IF (THREADIDX%X==1 .AND. VALID_D(LINE)/=0 .AND. NWP>0) THEN
                K_S_D(BASE) = K_NODE_D(BASE+1)
                K_S_D(BASE+NWP) = K_NODE_D(BASE+NWP)
                K_S_D(BASE+NWP+1) = K_NODE_D(BASE+NWP)
                DO I=1,NWP-1
                    IDX = BASE + I
                    K_S_D(IDX) = 1._EB/(DX_WGT_D(IDX)/K_NODE_D(IDX)+ &
                        (1._EB-DX_WGT_D(IDX))/K_NODE_D(IDX+1))
                ENDDO
            ENDIF
        END SUBROUTINE HT1D_BUILD_MATERIAL_PROPERTIES_GPU



        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_BUILD_INTERIOR_COEFFICIENTS_BATCH_GPU(N_LINES,NODE_OFFSET_D,NWP_D, &
            COEFF_VALID_D,K_S_D,RHO_C_S_D,Q_S_D,TMP_D,RDX_D,RDXN_D,DT_SUB_D,AAS_D,BBS_D,DDS_D,CCS_D,DDT_D)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),COEFF_VALID_D(*)
            REAL(EB), DEVICE :: K_S_D(*),RHO_C_S_D(*),Q_S_D(*),TMP_D(*),RDX_D(*),RDXN_D(*),DT_SUB_D(*)
            REAL(EB), DEVICE :: AAS_D(*),BBS_D(*),DDS_D(*),CCS_D(*),DDT_D(*)

            INTEGER :: LINE,BASE,NWP,I,IDX
            REAL(EB) :: DT_SUB

            LINE = BLOCKIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. COEFF_VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            DT_SUB = DT_SUB_D(LINE)

            ! Interior nodes are independent. A block owns one complete wall
            ! line; strided threads cover lines longer than the block size.
            DO I=THREADIDX%X,NWP,BLOCKDIM%X
                IDX = BASE + I
                BBS_D(IDX) = -0.5_EB*DT_SUB*K_S_D(BASE+I-1)*RDXN_D(BASE+I-1)*RDX_D(BASE+I)/RHO_C_S_D(IDX)
                AAS_D(IDX) = -0.5_EB*DT_SUB*K_S_D(BASE+I)*RDXN_D(BASE+I)*RDX_D(BASE+I)/RHO_C_S_D(IDX)
                DDS_D(IDX) = 1._EB-AAS_D(IDX)-BBS_D(IDX)
                CCS_D(IDX) = TMP_D(IDX)-AAS_D(IDX)*(TMP_D(BASE+I+1)-TMP_D(IDX)) + &
                    BBS_D(IDX)*(TMP_D(IDX)-TMP_D(BASE+I-1)) + DT_SUB*Q_S_D(IDX)/RHO_C_S_D(IDX)
                DDT_D(IDX) = DDS_D(IDX)
            ENDDO
        END SUBROUTINE HT1D_BUILD_INTERIOR_COEFFICIENTS_BATCH_GPU



        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_CLOSE_BOUNDARIES_BATCH_GPU(N_LINES,NODE_OFFSET_D,NWP_D,COEFF_VALID_D, &
            K_S_D,TMP_D,DXF_D,DXB_D,HTCF_D,HTCB_D,TMP_G_F_D,TMP_G_B_D,TMP_F_D,TMP_B_D,Q_LIQUID_F_D, &
            Q_LIQUID_B_D,Q_RAD_IN_F_D,Q_RAD_IN_B_D,EMISSIVITY_F_D,EMISSIVITY_B_D,RAD_FRONT_D,RAD_BACK_D, &
            DIR_FRONT_D,DIR_BACK_D,AAS_D,BBS_D,CCS_D,DDT_D,RFACF2_D,QDXKF_D,RFACB2_D,QDXKB_D,BACKING_D,H_FIXED_B_D)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),COEFF_VALID_D(*)
            INTEGER, DEVICE :: RAD_FRONT_D(*),RAD_BACK_D(*),DIR_FRONT_D(*),DIR_BACK_D(*)
            REAL(EB), DEVICE :: K_S_D(*),TMP_D(*),DXF_D(*),DXB_D(*),HTCF_D(*),HTCB_D(*)
            REAL(EB), DEVICE :: TMP_G_F_D(*),TMP_G_B_D(*),TMP_F_D(*),TMP_B_D(*)
            REAL(EB), DEVICE :: Q_LIQUID_F_D(*),Q_LIQUID_B_D(*),Q_RAD_IN_F_D(*),Q_RAD_IN_B_D(*)
            REAL(EB), DEVICE :: EMISSIVITY_F_D(*),EMISSIVITY_B_D(*)
            REAL(EB), DEVICE :: AAS_D(*),BBS_D(*),CCS_D(*),DDT_D(*)
            REAL(EB), DEVICE :: RFACF2_D(*),QDXKF_D(*),RFACB2_D(*),QDXKB_D(*)
            INTEGER, DEVICE :: BACKING_D(*)
            REAL(EB), DEVICE :: H_FIXED_B_D(*)

            INTEGER :: LINE,BASE,NWP
            REAL(EB) :: KODXF,KODXB,RFACF,RFACB

            LINE = BLOCKIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. THREADIDX%X/=1) RETURN
            IF (COEFF_VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)
            IF (NWP<1) RETURN

            KODXF = K_S_D(BASE)/DXF_D(LINE)
            KODXB = K_S_D(BASE+NWP)/DXB_D(LINE)
            IF (BACKING_D(LINE)==VOID .AND. H_FIXED_B_D(LINE)<0._EB) &
                HTCB_D(LINE) = 1.31_EB*ABS(TMP_G_B_D(LINE)-TMP_B_D(LINE))**ONTH

            IF (DIR_FRONT_D(LINE)/=0) THEN
                RFACF2_D(LINE) = -1._EB
                QDXKF_D(LINE) = 2._EB*TMP_F_D(LINE)
            ELSEIF (RAD_FRONT_D(LINE)==0) THEN
                RFACF = 0.5_EB*HTCF_D(LINE)
                RFACF2_D(LINE) = (KODXF-RFACF)/(KODXF+RFACF)
                QDXKF_D(LINE) = (HTCF_D(LINE)*TMP_G_F_D(LINE)+Q_LIQUID_F_D(LINE))/(KODXF+RFACF)
            ELSE
                RFACF = 0.5_EB*HTCF_D(LINE)+2._EB*EMISSIVITY_F_D(LINE)*SIGMA*TMP_F_D(LINE)**3
                RFACF2_D(LINE) = (KODXF-RFACF)/(KODXF+RFACF)
                QDXKF_D(LINE) = (HTCF_D(LINE)*TMP_G_F_D(LINE)+Q_LIQUID_F_D(LINE)+Q_RAD_IN_F_D(LINE)+ &
                    3._EB*EMISSIVITY_F_D(LINE)*SIGMA*TMP_F_D(LINE)**4)/(KODXF+RFACF)
            ENDIF

            IF (DIR_BACK_D(LINE)/=0) THEN
                RFACB2_D(LINE) = -1._EB
                QDXKB_D(LINE) = 2._EB*TMP_B_D(LINE)
            ELSEIF (RAD_BACK_D(LINE)==0) THEN
                RFACB = 0.5_EB*HTCB_D(LINE)
                RFACB2_D(LINE) = (KODXB-RFACB)/(KODXB+RFACB)
                QDXKB_D(LINE) = (HTCB_D(LINE)*TMP_G_B_D(LINE)+Q_LIQUID_B_D(LINE))/(KODXB+RFACB)
            ELSE
                RFACB = 0.5_EB*HTCB_D(LINE)+2._EB*EMISSIVITY_B_D(LINE)*SIGMA*TMP_B_D(LINE)**3
                RFACB2_D(LINE) = (KODXB-RFACB)/(KODXB+RFACB)
                QDXKB_D(LINE) = (HTCB_D(LINE)*TMP_G_B_D(LINE)+Q_LIQUID_B_D(LINE)+Q_RAD_IN_B_D(LINE)+ &
                    3._EB*EMISSIVITY_B_D(LINE)*SIGMA*TMP_B_D(LINE)**4)/(KODXB+RFACB)
            ENDIF

            CCS_D(BASE+1) = CCS_D(BASE+1)-BBS_D(BASE+1)*QDXKF_D(LINE)
            CCS_D(BASE+NWP) = CCS_D(BASE+NWP)-AAS_D(BASE+NWP)*QDXKB_D(LINE)
            DDT_D(BASE+1) = DDT_D(BASE+1)+BBS_D(BASE+1)*RFACF2_D(LINE)
            DDT_D(BASE+NWP) = DDT_D(BASE+NWP)+AAS_D(BASE+NWP)*RFACB2_D(LINE)
        END SUBROUTINE HT1D_CLOSE_BOUNDARIES_BATCH_GPU

        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_THOMAS_SOLVE_BATCH_GPU(N_LINES,NODE_OFFSET_D,NWP_D,COEFF_VALID_D,AAS_D, &
            BBS_D,CCS_D,DDT_D,TMPMIN_IN,TMPMAX_IN)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),COEFF_VALID_D(*)
            REAL(EB), DEVICE :: AAS_D(*),BBS_D(*),CCS_D(*),DDT_D(*)
            REAL(EB), VALUE :: TMPMIN_IN,TMPMAX_IN

            INTEGER :: LINE,BASE,NWP,I,IDX
            REAL(EB) :: RR

            LINE = BLOCKIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. THREADIDX%X/=1) RETURN
            IF (COEFF_VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)

            DO I=2,NWP
                IDX = BASE + I
                RR = BBS_D(IDX)/DDT_D(IDX-1)
                DDT_D(IDX) = DDT_D(IDX) - RR*AAS_D(IDX-1)
                CCS_D(IDX) = CCS_D(IDX) - RR*CCS_D(IDX-1)
            ENDDO
            IDX = BASE + NWP
            CCS_D(IDX) = CCS_D(IDX)/DDT_D(IDX)
            DO I=NWP-1,1,-1
                IDX = BASE + I
                CCS_D(IDX) = (CCS_D(IDX)-AAS_D(IDX)*CCS_D(IDX+1))/DDT_D(IDX)
            ENDDO
            DO I=1,NWP
                IDX = BASE + I
                CCS_D(IDX) = MIN(TMPMAX_IN,MAX(TMPMIN_IN,CCS_D(IDX)))
            ENDDO
        END SUBROUTINE HT1D_THOMAS_SOLVE_BATCH_GPU


        ATTRIBUTES(GLOBAL) SUBROUTINE HT1D_COMMIT_TEMPERATURE_BATCH_GPU(N_LINES,NODE_OFFSET_D,NWP_D,CCS_D,TMP_D, &
            RFACF2_D,QDXKF_D,RFACB2_D,QDXKB_D,STATE_VALID_D,TMPMIN_IN,TMPMAX_IN)
            INTEGER, VALUE :: N_LINES
            INTEGER, DEVICE :: NODE_OFFSET_D(*),NWP_D(*),STATE_VALID_D(*)
            REAL(EB), VALUE :: TMPMIN_IN,TMPMAX_IN
            REAL(EB), DEVICE :: CCS_D(*),TMP_D(*),RFACF2_D(*),QDXKF_D(*),RFACB2_D(*),QDXKB_D(*)

            INTEGER :: LINE,TID,I,BASE,NWP

            LINE = BLOCKIDX%X
            TID = THREADIDX%X
            IF (LINE<1 .OR. LINE>N_LINES .OR. STATE_VALID_D(LINE)==0) RETURN
            BASE = NODE_OFFSET_D(LINE)
            NWP = NWP_D(LINE)

            DO I=TID,NWP,BLOCKDIM%X
                TMP_D(BASE+I) = MIN(TMPMAX_IN,MAX(TMPMIN_IN,CCS_D(BASE+I)))
            ENDDO
            CALL SYNCTHREADS()
            IF (TID==1) THEN
                TMP_D(BASE) = MAX(TMPMIN_IN,TMP_D(BASE+1)*RFACF2_D(LINE)+QDXKF_D(LINE))
                TMP_D(BASE+NWP+1) = MAX(TMPMIN_IN,TMP_D(BASE+NWP)*RFACB2_D(LINE)+QDXKB_D(LINE))
            ENDIF
        END SUBROUTINE HT1D_COMMIT_TEMPERATURE_BATCH_GPU


END MODULE G_HT1D
