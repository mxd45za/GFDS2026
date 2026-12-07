!------------------------------------------------------------------------------
! Module: G_INIT
! Purpose: Allocate, initialize, and release GPU mesh state and launch metadata.
!------------------------------------------------------------------------------
MODULE G_INIT
    USE G_MESH_POINTERS
    USE G_CONS
    USE GLOBAL_CONSTANTS, ONLY: HVAC_SOLVE,PYROLYSIS_PREDICTED,PYROLYSIS_SPECIFIED,NMESHES
    USE DEVICE_VARIABLES, ONLY: N_DEVC
    USE G_POIS, ONLY: INITIALIZE_GPU_POISSON_SOLVER
    USE G_HT1D, ONLY: INITIALIZE_GPU_HT1D,HT1D_GPU_WALL_ACTIVE
    USE G_CTRL, ONLY: INITIALIZE_GPU_BURN_AWAY
    USE G_ERRO, ONLY: GPU_CREATE_STREAM
    USE CUDAFOR

    CONTAINS

        SUBROUTINE CHECK_GPU_WALL_SETUP
            INTEGER :: NM,IW
            TYPE(WALL_TYPE), POINTER :: WC
            TYPE(SURFACE_TYPE), POINTER :: SF

            IF (.NOT.WALL_BC_ON) RETURN

            ! Predicted material pyrolysis is accepted only for the constrained
            ! one-reaction GPU HT1D subset; reject unsupported models explicitly.
            DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
                DO IW=1,MESHES(NM)%N_EXTERNAL_WALL_CELLS+MESHES(NM)%N_INTERNAL_WALL_CELLS
                    WC => MESHES(NM)%WALL(IW)
                    IF (WC%BOUNDARY_TYPE==NULL_BOUNDARY) CYCLE
                    IF (WC%SURF_INDEX<1 .OR. WC%SURF_INDEX>SIZE(SURFACE)) CYCLE
                    SF => SURFACE(WC%SURF_INDEX)
                    IF (SF%THERMAL_BC_INDEX/=THERMALLY_THICK .OR. SF%PYROLYSIS_MODEL/=PYROLYSIS_PREDICTED) CYCLE
                    IF (HT1D_GPU_WALL_ACTIVE(NM,IW)) CYCLE
                    WRITE(LU_ERR,'(A,I0,A,I0,A,A)') 'ERROR: GPU solid pyrolysis is not supported yet, mesh ',NM, &
                        ', wall ',IW,', SURF=',TRIM(SF%ID)
                    ERROR STOP 'GPU pyrolysis requires one solid reaction, one gaseous product, <=1 inert residue, 1D fixed-thickness wall; use --c/--gc'
                ENDDO
            ENDDO

            ! HVAC boundaries have a separate GPU boundary treatment; skip
            ! the generic HT1D eligibility check for the remaining surfaces.
            IF (HVAC_SOLVE) RETURN
            DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
                DO IW=1,MESHES(NM)%N_EXTERNAL_WALL_CELLS+MESHES(NM)%N_INTERNAL_WALL_CELLS
                    WC => MESHES(NM)%WALL(IW)
                    IF (WC%BOUNDARY_TYPE==NULL_BOUNDARY) CYCLE
                    IF (WC%SURF_INDEX<1 .OR. WC%SURF_INDEX>SIZE(SURFACE)) CYCLE
                    SF => SURFACE(WC%SURF_INDEX)
                    IF (SF%THERMAL_BC_INDEX/=THERMALLY_THICK) CYCLE
                    IF (HT1D_GPU_WALL_ACTIVE(NM,IW)) CYCLE
                    WRITE(LU_ERR,'(A,I0,A,I0,A,A)') 'ERROR: GPU wall setup, mesh ',NM, &
                        ', wall ',IW,', SURF=',TRIM(SF%ID)
                    ERROR STOP 'GPU wall model unavailable for this surface; use --c/--gc'
                ENDDO
            ENDDO
        END SUBROUTINE CHECK_GPU_WALL_SETUP

        SUBROUTINE CHECK_GPU_OBST_SETUP
            INTEGER :: NM,N
            TYPE(OBSTRUCTION_TYPE), POINTER :: OB

            DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
                DO N=1,MESHES(NM)%N_OBST
                    OB => MESHES(NM)%OBSTRUCTION(N)
                    IF (.NOT.OB%REMOVABLE .AND. .NOT.OB%CONSUMABLE .AND. OB%CTRL_INDEX<=0 .AND. OB%DEVC_INDEX<=0) CYCLE
                    IF (OB%CONSUMABLE) THEN
                        ! Split obstructions require GPU mesh mass exchange.
                        IF (OB%THIN .OR. OB%HOLE_FILLER .OR. &
                            OB%CTRL_INDEX>0 .OR. OB%DEVC_INDEX>0 .OR. &
                            ANY(OB%SURF_INDEX(-3:-1)/=OB%SURF_INDEX(-3)) .OR. &
                            ANY(OB%SURF_INDEX(1:3)/=OB%SURF_INDEX(-3)) .OR. &
                            (OB%SURF_INDEX_INTERIOR/=0 .AND. OB%SURF_INDEX_INTERIOR/=OB%SURF_INDEX(-3))) THEN
                            WRITE(LU_ERR,'(A,I0,A,A)') 'ERROR: GPU BURN_AWAY setup, mesh ',NM,', ID=',TRIM(OB%ID)
                            ERROR STOP 'GPU BURN_AWAY requires a non-thin, non-hole, uncontrolled obstruction with one common SURF_ID'
                        ENDIF
                        CYCLE
                    ENDIF
                    IF (NMESHES/=1 .OR. OB%THIN .OR. OB%HOLE_FILLER .OR. &
                        OB%I1<=0 .OR. OB%I2>=MESHES(NM)%IBAR .OR. OB%J1<=0 .OR. OB%J2>=MESHES(NM)%JBAR .OR. &
                        OB%K1<=0 .OR. OB%K2>=MESHES(NM)%KBAR .OR. ANY(OB%SURF_INDEX/=DEFAULT_SURF_INDEX) .OR. &
                        (OB%SURF_INDEX_INTERIOR/=0 .AND. OB%SURF_INDEX_INTERIOR/=DEFAULT_SURF_INDEX)) THEN
                        WRITE(LU_ERR,'(A,I0,A,A)') 'ERROR: GPU dynamic OBST, mesh ',NM,', ID=',TRIM(OB%ID)
                        ERROR STOP 'GPU supports only interior, default-surface dynamic OBST on one mesh; use --c/--gc'
                    ENDIF
                ENDDO
            ENDDO
        END SUBROUTINE CHECK_GPU_OBST_SETUP

        SUBROUTINE CHECK_GPU_BURN_AWAY_HT1D(NM)
            INTEGER, INTENT(IN) :: NM
            INTEGER :: IW,IO,NOM,IC_OTHER,IO_OTHER
            LOGICAL :: FOUND_WALL,CONSUMABLE_WALL
            TYPE(WALL_TYPE), POINTER :: WC
            TYPE(SURFACE_TYPE), POINTER :: SF
            TYPE(EXTERNAL_WALL_TYPE), POINTER :: EWC
            TYPE(BOUNDARY_ONE_D_TYPE), POINTER :: ONE_D

            ! Validate consumable walls on both sides of mesh interfaces.
            DO IW=1,MESHES(NM)%N_EXTERNAL_WALL_CELLS+MESHES(NM)%N_INTERNAL_WALL_CELLS
                WC => MESHES(NM)%WALL(IW)
                IF (WC%BOUNDARY_TYPE==NULL_BOUNDARY) CYCLE
                CONSUMABLE_WALL = .FALSE.
                IO = WC%OBST_INDEX
                IF (IO>0 .AND. IO<=MESHES(NM)%N_OBST) CONSUMABLE_WALL = MESHES(NM)%OBSTRUCTION(IO)%CONSUMABLE
                IF (IW<=MESHES(NM)%N_EXTERNAL_WALL_CELLS) THEN
                    EWC => MESHES(NM)%EXTERNAL_WALL(IW)
                    NOM = EWC%NOM
                    IF (NOM>0) THEN
                        IC_OTHER = MESHES(NOM)%CELL_INDEX(EWC%IIO_MIN,EWC%JJO_MIN,EWC%KKO_MIN)
                        IO_OTHER = MESHES(NOM)%CELL(IC_OTHER)%OBST_INDEX
                        IF (IO_OTHER>0 .AND. IO_OTHER<=MESHES(NOM)%N_OBST) &
                            CONSUMABLE_WALL = CONSUMABLE_WALL .OR. MESHES(NOM)%OBSTRUCTION(IO_OTHER)%CONSUMABLE
                    ENDIF
                ENDIF
                IF (.NOT.CONSUMABLE_WALL) CYCLE
                IF (WC%SURF_INDEX<1 .OR. WC%SURF_INDEX>SIZE(SURFACE)) THEN
                    WRITE(LU_ERR,'(A,I0,A,I0)') 'ERROR: invalid GPU BURN_AWAY surface index, mesh ',NM,', wall ',IW
                    ERROR STOP 'GPU BURN_AWAY wall has invalid SURF_INDEX'
                ENDIF
                SF => SURFACE(WC%SURF_INDEX)
                IF (.NOT.HT1D_GPU_WALL_ACTIVE(NM,IW) .OR. &
                    (SF%PYROLYSIS_MODEL/=PYROLYSIS_PREDICTED .AND. SF%PYROLYSIS_MODEL/=PYROLYSIS_SPECIFIED) .OR. &
                    SF%N_LPC>0 .OR. SF%PART_INDEX>0) THEN
                    WRITE(LU_ERR,'(A,I0,A,I0,A,A)') 'ERROR: GPU BURN_AWAY needs supported HT1D pyrolysis, mesh ',NM, &
                        ', wall ',IW,', SURF=',TRIM(SF%ID)
                    ERROR STOP 'GPU BURN_AWAY supports GPU HT1D predicted or specified burning without particle coupling'
                ENDIF
            ENDDO

            DO IO=1,MESHES(NM)%N_OBST
                IF (.NOT.MESHES(NM)%OBSTRUCTION(IO)%CONSUMABLE) CYCLE
                IF (MESHES(NM)%OBSTRUCTION(IO)%HIDDEN) CYCLE
                FOUND_WALL = .FALSE.
                DO IW=1,MESHES(NM)%N_EXTERNAL_WALL_CELLS+MESHES(NM)%N_INTERNAL_WALL_CELLS
                    WC => MESHES(NM)%WALL(IW)
                    IF (WC%OBST_INDEX/=IO .OR. WC%BOUNDARY_TYPE==NULL_BOUNDARY) CYCLE
                    FOUND_WALL = .TRUE.
                ENDDO
                IF (.NOT.FOUND_WALL) THEN
                    WRITE(LU_ERR,'(A,I0,A,A)') 'ERROR: GPU BURN_AWAY has no exposed wall, mesh ',NM,', ID=', &
                        TRIM(MESHES(NM)%OBSTRUCTION(IO)%ID)
                    ERROR STOP 'GPU BURN_AWAY requires exposed HT1D walls'
                ENDIF
            ENDDO
        END SUBROUTINE CHECK_GPU_BURN_AWAY_HT1D

        SUBROUTINE CHECK_GPU_RAMP_SETUP
            INTEGER :: IS,N

            DO IS=LBOUND(SURFACE,1),UBOUND(SURFACE,1)
                CALL CHECK_GPU_TIME_RAMP_SUPPORTED(SURFACE(IS)%RAMP(TIME_HEAT)%INDEX,'SURF RAMP_Q')
                CALL CHECK_GPU_TIME_RAMP_SUPPORTED(SURFACE(IS)%RAMP(TIME_TEMP)%INDEX,'SURF RAMP_T')
                CALL CHECK_GPU_TIME_RAMP_SUPPORTED(SURFACE(IS)%RAMP(TIME_VELO)%INDEX,'SURF RAMP_V')
                CALL CHECK_GPU_TIME_RAMP_SUPPORTED(SURFACE(IS)%RAMP(TIME_EFLUX)%INDEX,'SURF RAMP_EF')
                DO N=1,N_TRACKED_SPECIES
                    IF (ABS(SURFACE(IS)%MASS_FLUX(N))>TWO_EPSILON_EB) &
                        CALL CHECK_GPU_TIME_RAMP_SUPPORTED(SURFACE(IS)%RAMP(N)%INDEX,'SURF RAMP_MF')
                ENDDO
            ENDDO
        END SUBROUTINE CHECK_GPU_RAMP_SETUP

        SUBROUTINE CHECK_GPU_TIME_RAMP_SUPPORTED(RAMP_INDEX,CONTEXT)
            IMPLICIT NONE

            INTEGER, INTENT(IN) :: RAMP_INDEX
            CHARACTER(*), INTENT(IN) :: CONTEXT
            CHARACTER(MESSAGE_LENGTH) :: MESSAGE

            IF (RAMP_INDEX <= 0) RETURN

            IF (.NOT.ALLOCATED(RAMPS)) THEN
                WRITE(MESSAGE,'(A,A)') 'ERROR: GPU RAMP support expected RAMPS for ',TRIM(CONTEXT)
                CALL SHUTDOWN(MESSAGE,PROCESS_0_ONLY=.FALSE.)
                RETURN
            ENDIF

            IF (RAMP_INDEX > SIZE(RAMPS)) THEN
                WRITE(MESSAGE,'(A,A,A,I0)') 'ERROR: GPU RAMP support found invalid ramp index for ',TRIM(CONTEXT),': ',RAMP_INDEX
                CALL SHUTDOWN(MESSAGE,PROCESS_0_ONLY=.FALSE.)
                RETURN
            ENDIF

            IF (RAMPS(RAMP_INDEX)%DEVC_INDEX > 0 .OR. RAMPS(RAMP_INDEX)%CTRL_INDEX > 0 .OR. &
                RAMPS(RAMP_INDEX)%DEVC_DEP_INDEX > 0 .OR. RAMPS(RAMP_INDEX)%CTRL_DEP_INDEX > 0 .OR. &
                RAMPS(RAMP_INDEX)%EXTERNAL_FILE) THEN
                WRITE(MESSAGE,'(A,A,A,A)') 'ERROR: GPU wall RAMP only supports time ramps. Unsupported ramp in ', &
                                          TRIM(CONTEXT),': ',TRIM(RAMPS(RAMP_INDEX)%ID)
                CALL SHUTDOWN(MESSAGE,PROCESS_0_ONLY=.FALSE.)
                RETURN
            ENDIF

            IF (.NOT.ALLOCATED(RAMPS(RAMP_INDEX)%INTERPOLATED_DATA)) THEN
                WRITE(MESSAGE,'(A,A,A,A)') 'ERROR: GPU wall RAMP missing interpolated data in ',TRIM(CONTEXT),': ', &
                                          TRIM(RAMPS(RAMP_INDEX)%ID)
                CALL SHUTDOWN(MESSAGE,PROCESS_0_ONLY=.FALSE.)
            ENDIF

        END SUBROUTINE CHECK_GPU_TIME_RAMP_SUPPORTED

        !--------------------------------------------------------------------------
        ! Remote-mesh geometry mirrors
        !--------------------------------------------------------------------------
        SUBROUTINE INITIALIZE_GPU_REMOTE_READ_ONLY_MESHES
            USE MATH_FUNCTIONS, ONLY: EVALUATE_RAMP
            IMPLICIT NONE

            INTEGER :: NM,NOM,IC,K,CELL_LB,CELL_UB
            LOGICAL :: REQUIRED
            TYPE(GPU_MESH_TYPE), POINTER :: REMOTE_GM
            LOGICAL, ALLOCATABLE :: CELL_SOLID_H(:)
            REAL(EB), ALLOCATABLE :: P_0_H(:)

            IF (.NOT.ALLOCATED(GPU_MESHES)) ALLOCATE(GPU_MESHES(1:NMESHES))

            DO NOM=1,NMESHES
                IF (PROCESS(NOM)==MY_RANK) CYCLE
                REQUIRED = .FALSE.
                DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
                    IF (.NOT.ALLOCATED(GPU_MESHES(NM)%OMESH)) CYCLE
                    IF (GPU_MESHES(NM)%OMESH(NOM)%ACTIVE) THEN
                        REQUIRED = .TRUE.
                        EXIT
                    ENDIF
                ENDDO
                IF (.NOT.REQUIRED) CYCLE
                REMOTE_GM => GPU_MESHES(NOM)
                REMOTE_GM%NM = NOM

                ALLOCATE(REMOTE_GM%DXD(LBOUND(MESHES(NOM)%DX,1):UBOUND(MESHES(NOM)%DX,1)))
                ALLOCATE(REMOTE_GM%DYD(LBOUND(MESHES(NOM)%DY,1):UBOUND(MESHES(NOM)%DY,1)))
                ALLOCATE(REMOTE_GM%DZD(LBOUND(MESHES(NOM)%DZ,1):UBOUND(MESHES(NOM)%DZ,1)))
                ALLOCATE(REMOTE_GM%P_0D(0:MESHES(NOM)%KBP1),P_0_H(0:MESHES(NOM)%KBP1))
                P_0_H = P_INF
                IF (STRATIFICATION) THEN
                    DO K=0,MESHES(NOM)%KBP1
                        P_0_H(K) = EVALUATE_RAMP(MESHES(NOM)%ZC(K),I_RAMP_P0_Z)
                    ENDDO
                ENDIF
                REMOTE_GM%P_0D = P_0_H
                DEALLOCATE(P_0_H)
                ALLOCATE(REMOTE_GM%RDXND(LBOUND(MESHES(NOM)%RDXN,1):UBOUND(MESHES(NOM)%RDXN,1)))
                ALLOCATE(REMOTE_GM%RDYND(LBOUND(MESHES(NOM)%RDYN,1):UBOUND(MESHES(NOM)%RDYN,1)))
                ALLOCATE(REMOTE_GM%RDZND(LBOUND(MESHES(NOM)%RDZN,1):UBOUND(MESHES(NOM)%RDZN,1)))
                ALLOCATE(REMOTE_GM%CELL_INDEXD( &
                    LBOUND(MESHES(NOM)%CELL_INDEX,1):UBOUND(MESHES(NOM)%CELL_INDEX,1), &
                    LBOUND(MESHES(NOM)%CELL_INDEX,2):UBOUND(MESHES(NOM)%CELL_INDEX,2), &
                    LBOUND(MESHES(NOM)%CELL_INDEX,3):UBOUND(MESHES(NOM)%CELL_INDEX,3)))

                CELL_LB = LBOUND(MESHES(NOM)%CELL,1)
                CELL_UB = UBOUND(MESHES(NOM)%CELL,1)
                ALLOCATE(REMOTE_GM%CELL_SOLID(CELL_LB:CELL_UB),CELL_SOLID_H(CELL_LB:CELL_UB))
                DO IC=CELL_LB,CELL_UB
                    CELL_SOLID_H(IC) = MESHES(NOM)%CELL(IC)%SOLID
                ENDDO

                REMOTE_GM%DXD = MESHES(NOM)%DX
                REMOTE_GM%DYD = MESHES(NOM)%DY
                REMOTE_GM%DZD = MESHES(NOM)%DZ
                REMOTE_GM%RDXND = MESHES(NOM)%RDXN
                REMOTE_GM%RDYND = MESHES(NOM)%RDYN
                REMOTE_GM%RDZND = MESHES(NOM)%RDZN
                REMOTE_GM%CELL_INDEXD = MESHES(NOM)%CELL_INDEX
                REMOTE_GM%CELL_SOLID = CELL_SOLID_H
                DEALLOCATE(CELL_SOLID_H)
            ENDDO

        END SUBROUTINE INITIALIZE_GPU_REMOTE_READ_ONLY_MESHES

        !--------------------------------------------------------------------------
        ! CUDA launch-shape selection
        !--------------------------------------------------------------------------
        INTEGER FUNCTION INITIAL_GPU_BLOCK_DIM(N)
            IMPLICIT NONE
            INTEGER, INTENT(IN) :: N

            IF (N >= 8) THEN
                INITIAL_GPU_BLOCK_DIM = 8
            ELSEIF (N >= 4) THEN
                INITIAL_GPU_BLOCK_DIM = 4
            ELSEIF (N >= 2) THEN
                INITIAL_GPU_BLOCK_DIM = 2
            ELSE
                INITIAL_GPU_BLOCK_DIM = 1
            ENDIF
        END FUNCTION INITIAL_GPU_BLOCK_DIM

        SUBROUTINE CHOOSE_GPU_BLOCK_3D(NI,NJ,NK,BSX,BSY,BSZ)
            IMPLICIT NONE
            INTEGER, INTENT(IN) :: NI,NJ,NK
            INTEGER, INTENT(OUT) :: BSX,BSY,BSZ
            INTEGER :: THREADS
            REAL(EB) :: SCORE_X,SCORE_Y,SCORE_Z

            BSX = MAX(1,MIN(INITIAL_GPU_BLOCK_DIM(NI),NI))
            BSY = MAX(1,MIN(INITIAL_GPU_BLOCK_DIM(NJ),NJ))
            BSZ = MAX(1,MIN(INITIAL_GPU_BLOCK_DIM(NK),NK))

            ! Assign remaining block threads to the longest grid directions.
            REDISTRIBUTE_FACTORS_OF_TWO: DO
                THREADS = BSX*BSY*BSZ
                IF (THREADS*2 > GPU_3D_TARGET_THREADS) EXIT REDISTRIBUTE_FACTORS_OF_TWO

                SCORE_X = -1._EB
                SCORE_Y = -1._EB
                SCORE_Z = -1._EB

                IF (BSX*2 <= MIN(GPU_3D_MAX_BLOCK_DIM,NI)) SCORE_X = REAL(NI,EB)/REAL(BSX,EB)
                IF (BSY*2 <= MIN(GPU_3D_MAX_BLOCK_DIM,NJ)) SCORE_Y = REAL(NJ,EB)/REAL(BSY,EB)
                IF (BSZ*2 <= MIN(GPU_3D_MAX_BLOCK_DIM,NK)) SCORE_Z = REAL(NK,EB)/REAL(BSZ,EB)

                IF (MAX(SCORE_X,SCORE_Y,SCORE_Z) < 0._EB) EXIT REDISTRIBUTE_FACTORS_OF_TWO

                IF (SCORE_X >= SCORE_Y .AND. SCORE_X >= SCORE_Z) THEN
                    BSX = BSX*2
                ELSEIF (SCORE_Y >= SCORE_Z) THEN
                    BSY = BSY*2
                ELSE
                    BSZ = BSZ*2
                ENDIF
            ENDDO REDISTRIBUTE_FACTORS_OF_TWO
        END SUBROUTINE CHOOSE_GPU_BLOCK_3D

        SUBROUTINE SET_GPU_GRID_CACHE(NM)
            IMPLICIT NONE
            INTEGER, INTENT(IN) :: NM
            INTEGER :: NI,NJ,NK,NEDGE_ACTIVE

            ! Choose a 3D block for arrays A(0:IBP1,0:JBP1,0:KBP1), with contiguous X storage.
            NI = IBP1 + 1
            NJ = JBP1 + 1
            NK = KBP1 + 1

            CALL CHOOSE_GPU_BLOCK_3D(NI,NJ,NK,GPU_BSX_3D_BP1,GPU_BSY_3D_BP1,GPU_BSZ_3D_BP1)

            GPU_BLKD_3D_BP1 = DIM3(GPU_BSX_3D_BP1,GPU_BSY_3D_BP1,GPU_BSZ_3D_BP1)
            GPU_GRDD_3D_BP1 = DIM3((NI + GPU_BSX_3D_BP1 - 1)/GPU_BSX_3D_BP1, &
                                   (NJ + GPU_BSY_3D_BP1 - 1)/GPU_BSY_3D_BP1, &
                                   (NK + GPU_BSZ_3D_BP1 - 1)/GPU_BSZ_3D_BP1)

            NEDGE_ACTIVE = MAX(0,EDGE_COUNT(NM))
            GPU_GRDD_EXTERNAL_WALL_1D = (N_EXTERNAL_WALL_CELLS + N_INTERNAL_WALL_CELLS + GPU_BLKD_1D - 1) / GPU_BLKD_1D
            GPU_GRDD_TOTAL_WALL_1D = (N_EXTERNAL_WALL_CELLS + N_INTERNAL_WALL_CELLS + GPU_BLKD_1D - 1) / GPU_BLKD_1D
            GPU_GRDD_EDGE_ACTIVE_1D = (NEDGE_ACTIVE + GPU_BLKD_1D - 1) / GPU_BLKD_1D
        END SUBROUTINE SET_GPU_GRID_CACHE


        !--------------------------------------------------------------------------
        ! Neighboring-mesh device mirrors
        !--------------------------------------------------------------------------
        SUBROUTINE INITIALIZE_GPU_OMESHES(NM)
            IMPLICIT NONE

            INTEGER, INTENT(IN) :: NM
            INTEGER :: NOM,I1,I2,J1,J2,K1,K2,N_ACTIVE,IJK_SIZE_S,IJK_SIZE_R,N_SEND,N_RECV, &
                       N_WALL_SEND,N_THIN_SEND,N_WALL_RECV,N_THIN_RECV
            TYPE(OMESH_TYPE), POINTER :: CPU_OM
            TYPE(GPU_OMESH_TYPE), POINTER :: GOM_LOCAL

            CALL POINT_TO_MESH(NM)
            GM => GPU_MESHES(NM)

            IF (.NOT.ALLOCATED(MESHES(NM)%OMESH)) RETURN
            IF (.NOT.ALLOCATED(GM%OMESH)) ALLOCATE(GM%OMESH(1:NMESHES))

            N_ACTIVE = 0
            DO NOM=1,NMESHES
                CPU_OM => MESHES(NM)%OMESH(NOM)
                GOM_LOCAL => GM%OMESH(NOM)

                GOM_LOCAL%SOURCE_NM = NOM
                GOM_LOCAL%TARGET_NM = NM
                GOM_LOCAL%SOURCE_IBP1 = MESHES(NOM)%IBP1
                GOM_LOCAL%SOURCE_JBP1 = MESHES(NOM)%JBP1
                GOM_LOCAL%SOURCE_KBP1 = MESHES(NOM)%KBP1
                GOM_LOCAL%I_MIN_R = CPU_OM%I_MIN_R
                GOM_LOCAL%I_MAX_R = CPU_OM%I_MAX_R
                GOM_LOCAL%J_MIN_R = CPU_OM%J_MIN_R
                GOM_LOCAL%J_MAX_R = CPU_OM%J_MAX_R
                GOM_LOCAL%K_MIN_R = CPU_OM%K_MIN_R
                GOM_LOCAL%K_MAX_R = CPU_OM%K_MAX_R
                GOM_LOCAL%NIC_R = CPU_OM%NIC_R
                GOM_LOCAL%I_MIN_S = CPU_OM%I_MIN_S
                GOM_LOCAL%I_MAX_S = CPU_OM%I_MAX_S
                GOM_LOCAL%J_MIN_S = CPU_OM%J_MIN_S
                GOM_LOCAL%J_MAX_S = CPU_OM%J_MAX_S
                GOM_LOCAL%K_MIN_S = CPU_OM%K_MIN_S
                GOM_LOCAL%K_MAX_S = CPU_OM%K_MAX_S
                GOM_LOCAL%NIC_S = CPU_OM%NIC_S

                ! Keep ordinary WALL and THIN_WALL requests in one list. A
                ! positive entry is a WALL index; a negative entry is a
                ! THIN_WALL index.
                N_WALL_SEND = CPU_OM%WALL_SEND_BUFFER%N_ITEMS
                N_THIN_SEND = CPU_OM%THIN_WALL_SEND_BUFFER%N_ITEMS
                N_WALL_RECV = CPU_OM%WALL_RECV_BUFFER%N_ITEMS
                N_THIN_RECV = CPU_OM%THIN_WALL_RECV_BUFFER%N_ITEMS
                N_SEND = N_WALL_SEND + N_THIN_SEND
                N_RECV = N_WALL_RECV + N_THIN_RECV
                GOM_LOCAL%HT1D_N_SEND = N_SEND
                GOM_LOCAL%HT1D_N_RECV = N_RECV
                IF (PROCESS(NM)/=PROCESS(NOM)) THEN
                    IF (N_SEND>0) THEN
                        ALLOCATE(GOM_LOCAL%HT1D_WALL_INDEX_S_D(1:N_SEND))
                        ALLOCATE(GOM_LOCAL%HT1D_SEND_PKG_D(HT1D_BACKSIDE_FIELD_COUNT*N_SEND))
                        IF (N_WALL_SEND>0) GOM_LOCAL%HT1D_WALL_INDEX_S_D(1:N_WALL_SEND) = &
                            CPU_OM%WALL_SEND_BUFFER%ITEM_INDEX(1:N_WALL_SEND)
                        IF (N_THIN_SEND>0) GOM_LOCAL%HT1D_WALL_INDEX_S_D(N_WALL_SEND+1:N_SEND) = -&
                            CPU_OM%THIN_WALL_SEND_BUFFER%ITEM_INDEX(1:N_THIN_SEND)
                    ENDIF
                    IF (N_RECV>0) THEN
                        ALLOCATE(GOM_LOCAL%HT1D_RECV_PKG_D(HT1D_BACKSIDE_FIELD_COUNT*N_RECV))
                    ENDIF
                ENDIF

                ! GPU mesh exchange uses contiguous device packages only for neighbors on another rank.
                IF (PROCESS(NM)/=PROCESS(NOM)) THEN
                    IF (GOM_LOCAL%NIC_S>0) THEN
                        IJK_SIZE_S = (GOM_LOCAL%I_MAX_S-GOM_LOCAL%I_MIN_S+1)* &
                                     (GOM_LOCAL%J_MAX_S-GOM_LOCAL%J_MIN_S+1)* &
                                     (GOM_LOCAL%K_MAX_S-GOM_LOCAL%K_MIN_S+1)
                        ALLOCATE(GOM_LOCAL%SEND_PKG1_D(GOM_LOCAL%NIC_S*(6+2*N_TOTAL_SCALARS)))
                        ALLOCATE(GOM_LOCAL%SEND_PKG3_D(4*IJK_SIZE_S))
                        ALLOCATE(GOM_LOCAL%SEND_PKG7_D(3*GOM_LOCAL%NIC_S))
                    ENDIF
                    IF (GOM_LOCAL%NIC_R>0) THEN
                        IJK_SIZE_R = (GOM_LOCAL%I_MAX_R-GOM_LOCAL%I_MIN_R+1)* &
                                     (GOM_LOCAL%J_MAX_R-GOM_LOCAL%J_MIN_R+1)* &
                                     (GOM_LOCAL%K_MAX_R-GOM_LOCAL%K_MIN_R+1)
                        ALLOCATE(GOM_LOCAL%RECV_PKG1_D(GOM_LOCAL%NIC_R*(6+2*N_TOTAL_SCALARS)))
                        ALLOCATE(GOM_LOCAL%RECV_PKG3_D(4*IJK_SIZE_R))
                        ALLOCATE(GOM_LOCAL%RECV_PKG7_D(3*GOM_LOCAL%NIC_R))
                    ENDIF
                ENDIF

                IF (ALLOCATED(CPU_OM%IIO_R)) THEN
                    ALLOCATE(GOM_LOCAL%IIO_R_H(LBOUND(CPU_OM%IIO_R,1):UBOUND(CPU_OM%IIO_R,1)))
                    ALLOCATE(GOM_LOCAL%JJO_R_H(LBOUND(CPU_OM%JJO_R,1):UBOUND(CPU_OM%JJO_R,1)))
                    ALLOCATE(GOM_LOCAL%KKO_R_H(LBOUND(CPU_OM%KKO_R,1):UBOUND(CPU_OM%KKO_R,1)))
                    ALLOCATE(GOM_LOCAL%IOR_R_H(LBOUND(CPU_OM%IOR_R,1):UBOUND(CPU_OM%IOR_R,1)))
                    ALLOCATE(GOM_LOCAL%IIO_R_D(LBOUND(CPU_OM%IIO_R,1):UBOUND(CPU_OM%IIO_R,1)))
                    ALLOCATE(GOM_LOCAL%JJO_R_D(LBOUND(CPU_OM%JJO_R,1):UBOUND(CPU_OM%JJO_R,1)))
                    ALLOCATE(GOM_LOCAL%KKO_R_D(LBOUND(CPU_OM%KKO_R,1):UBOUND(CPU_OM%KKO_R,1)))
                    ALLOCATE(GOM_LOCAL%IOR_R_D(LBOUND(CPU_OM%IOR_R,1):UBOUND(CPU_OM%IOR_R,1)))
                    GOM_LOCAL%IIO_R_H = CPU_OM%IIO_R
                    GOM_LOCAL%JJO_R_H = CPU_OM%JJO_R
                    GOM_LOCAL%KKO_R_H = CPU_OM%KKO_R
                    GOM_LOCAL%IOR_R_H = CPU_OM%IOR_R
                    GOM_LOCAL%IIO_R_D = GOM_LOCAL%IIO_R_H
                    GOM_LOCAL%JJO_R_D = GOM_LOCAL%JJO_R_H
                    GOM_LOCAL%KKO_R_D = GOM_LOCAL%KKO_R_H
                    GOM_LOCAL%IOR_R_D = GOM_LOCAL%IOR_R_H
                ENDIF

                IF (ALLOCATED(CPU_OM%IIO_S)) THEN
                    ALLOCATE(GOM_LOCAL%IIO_S_H(LBOUND(CPU_OM%IIO_S,1):UBOUND(CPU_OM%IIO_S,1)))
                    ALLOCATE(GOM_LOCAL%JJO_S_H(LBOUND(CPU_OM%JJO_S,1):UBOUND(CPU_OM%JJO_S,1)))
                    ALLOCATE(GOM_LOCAL%KKO_S_H(LBOUND(CPU_OM%KKO_S,1):UBOUND(CPU_OM%KKO_S,1)))
                    ALLOCATE(GOM_LOCAL%IOR_S_H(LBOUND(CPU_OM%IOR_S,1):UBOUND(CPU_OM%IOR_S,1)))
                    ALLOCATE(GOM_LOCAL%IIO_S_D(LBOUND(CPU_OM%IIO_S,1):UBOUND(CPU_OM%IIO_S,1)))
                    ALLOCATE(GOM_LOCAL%JJO_S_D(LBOUND(CPU_OM%JJO_S,1):UBOUND(CPU_OM%JJO_S,1)))
                    ALLOCATE(GOM_LOCAL%KKO_S_D(LBOUND(CPU_OM%KKO_S,1):UBOUND(CPU_OM%KKO_S,1)))
                    ALLOCATE(GOM_LOCAL%IOR_S_D(LBOUND(CPU_OM%IOR_S,1):UBOUND(CPU_OM%IOR_S,1)))
                    GOM_LOCAL%IIO_S_H = CPU_OM%IIO_S
                    GOM_LOCAL%JJO_S_H = CPU_OM%JJO_S
                    GOM_LOCAL%KKO_S_H = CPU_OM%KKO_S
                    GOM_LOCAL%IOR_S_H = CPU_OM%IOR_S
                    GOM_LOCAL%IIO_S_D = GOM_LOCAL%IIO_S_H
                    GOM_LOCAL%JJO_S_D = GOM_LOCAL%JJO_S_H
                    GOM_LOCAL%KKO_S_D = GOM_LOCAL%KKO_S_H
                    GOM_LOCAL%IOR_S_D = GOM_LOCAL%IOR_S_H
                ENDIF

                IF (.NOT.ALLOCATED(CPU_OM%RHO)) THEN
                    GOM_LOCAL%INITIALIZED = .TRUE.
                    CYCLE
                ENDIF

                GOM_LOCAL%ACTIVE = .TRUE.
                N_ACTIVE = N_ACTIVE + 1
                I1 = LBOUND(CPU_OM%RHO,1)
                I2 = UBOUND(CPU_OM%RHO,1)
                J1 = LBOUND(CPU_OM%RHO,2)
                J2 = UBOUND(CPU_OM%RHO,2)
                K1 = LBOUND(CPU_OM%RHO,3)
                K2 = UBOUND(CPU_OM%RHO,3)

                ALLOCATE(GOM_LOCAL%RHO_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%RHOS_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%D_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%DS_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%MU_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%KRES_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%Q_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%H_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%HS_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%U_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%V_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%W_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%US_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%VS_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%WS_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%FVX_D(I1:I2,J1:J2,K1:K2),GOM_LOCAL%FVY_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%FVZ_D(I1:I2,J1:J2,K1:K2))
                ALLOCATE(GOM_LOCAL%ZZ_D(I1:I2,J1:J2,K1:K2,1:N_TOTAL_SCALARS))
                ALLOCATE(GOM_LOCAL%ZZS_D(I1:I2,J1:J2,K1:K2,1:N_TOTAL_SCALARS))

                GOM_LOCAL%RHO_D = CPU_OM%RHO
                GOM_LOCAL%RHOS_D = CPU_OM%RHOS
                GOM_LOCAL%D_D = CPU_OM%D
                GOM_LOCAL%DS_D = CPU_OM%DS
                GOM_LOCAL%MU_D = CPU_OM%MU
                GOM_LOCAL%KRES_D = CPU_OM%KRES
                GOM_LOCAL%Q_D = CPU_OM%Q
                GOM_LOCAL%H_D = CPU_OM%H
                GOM_LOCAL%HS_D = CPU_OM%HS
                GOM_LOCAL%U_D = CPU_OM%U
                GOM_LOCAL%V_D = CPU_OM%V
                GOM_LOCAL%W_D = CPU_OM%W
                GOM_LOCAL%US_D = CPU_OM%US
                GOM_LOCAL%VS_D = CPU_OM%VS
                GOM_LOCAL%WS_D = CPU_OM%WS
                GOM_LOCAL%FVX_D = CPU_OM%FVX
                GOM_LOCAL%FVY_D = CPU_OM%FVY
                GOM_LOCAL%FVZ_D = CPU_OM%FVZ
                GOM_LOCAL%ZZ_D = CPU_OM%ZZ
                GOM_LOCAL%ZZS_D = CPU_OM%ZZS

                GOM_LOCAL%INITIALIZED = .TRUE.
            ENDDO

        END SUBROUTINE INITIALIZE_GPU_OMESHES

        SUBROUTINE RELEASE_GPU_OMESHES(NM)
            IMPLICIT NONE

            INTEGER, INTENT(IN) :: NM

            GM => GPU_MESHES(NM)
            IF (ALLOCATED(GM%OMESH)) DEALLOCATE(GM%OMESH)
            NULLIFY(GOM)
            CURRENT_GPU_OMESH = 0

        END SUBROUTINE RELEASE_GPU_OMESHES

        !--------------------------------------------------------------------------
        ! Per-mesh GPU state allocation and initial H2D transfer
        !--------------------------------------------------------------------------
        SUBROUTINE INIT_GPU_VALUES(NM)
            IMPLICIT NONE
            INTEGER , INTENT(IN) :: NM
            INTEGER :: IW , III ,JJJ ,KKK , ISTAT, N, NR, N_CELL_BLOCKS, N_WALL_BLOCKS
            INTEGER :: IEC_TMP, IS_TMP, ISGN_TMP, IOR_TMP, IS2_TMP, ICD_TMP, SIDE_TMP
            INTEGER :: RAMP_UB, RAMP_DATA_TOTAL, RAMP_OFFSET
            LOGICAL :: HAS_D_SOURCE, HAS_M_DOT_PPP, DO_COMBUSTION_GPU_ALLOC
            REAL(EB),  PARAMETER :: K1DT(3)=(/1.0_EB,2.0_EB,1.0_EB/)
            REAL(EB),  PARAMETER :: K3DT(-1:1,-1:1,-1:1)=RESHAPE((/(((K1DT(III)*K1DT(JJJ)*K1DT(KKK)/64._EB,III=1,3),JJJ=1,3),KKK=1,3)/),(/3,3,3/))

            ! --- host staging ---
            INTEGER, ALLOCATABLE :: CELL_WALL_INDEX_H(:,:), CELL_EDGE_INDEX_H(:,:)
            REAL(EB), ALLOCATABLE :: SF_TMP_FRONT_H(:), SF_H_FIXED_H(:), SF_CONV_LENGTH_H(:), SF_EXTERNAL_FLUX_H(:)
            REAL(EB), ALLOCATABLE :: SF_CONVECTIVE_HEAT_FLUX_H(:), SF_NET_HEAT_FLUX_H(:)
            REAL(EB), ALLOCATABLE :: WALL_ZZ_F_H(:,:), WALL_RHO_D_F_H(:,:), WALL_RHO_D_DZDN_F_H(:,:), &
                                      WALL_M_DOT_G_PP_ADJUST_H(:,:), WALL_M_DOT_G_PP_ACTUAL_H(:,:), &
                                      SF_MASS_FRACTION_H(:,:), SF_MASS_FLUX_H(:,:), SF_MASS_FLUX_TOTAL_H(:), SPECIES_ZZ0_H(:), &
                                      SPECIES_RCON_H(:)
            REAL(EB), ALLOCATABLE :: SF_M_DOT_G_PP_ADJUST_FAC_H(:), SF_M_DOT_G_PP_ACTUAL_FAC_H(:)
            REAL(EB), ALLOCATABLE :: SF_TMP_IGN_H(:), SF_TMP_EXT_H(:), SF_H_V_H(:)
            REAL(EB), ALLOCATABLE :: SF_HRRPUA_END_VALUE_H(:,:)
            REAL(EB), ALLOCATABLE :: SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL_H(:),SF_MINIMUM_SCALING_HEAT_FLUX_H(:), &
                                      SF_MAXIMUM_SCALING_HEAT_FLUX_H(:),SF_SPYRO_TH_FACTOR_H(:,:)
            REAL(EB), ALLOCATABLE :: SF_RAMP_HEAT_TAU_H(:), SF_RAMP_TEMP_TAU_H(:), SF_RAMP_VELO_TAU_H(:), &
                                      SF_RAMP_EFLUX_TAU_H(:), SF_RAMP_MF_TAU_H(:,:)
            INTEGER, ALLOCATABLE :: SF_THERMAL_BC_INDEX_H(:), SF_SPECIES_BC_INDEX_H(:),SF_PYROLYSIS_MODEL_H(:)
            INTEGER, ALLOCATABLE :: SF_N_QDOTPP_REF_H(:),SF_N_THICK_REF_H(:),SF_HRRPUA_INT_INDEX_H(:,:), &
                                    SF_QREF_INDEX_H(:,:),SF_E2T_INDEX_H(:,:),SF_THICK2QREF_H(:,:,:)
            INTEGER, ALLOCATABLE :: SF_RAMP_HEAT_INDEX_H(:), SF_RAMP_TEMP_INDEX_H(:), SF_RAMP_VELO_INDEX_H(:), &
                                    SF_RAMP_EFLUX_INDEX_H(:), SF_RAMP_MF_INDEX_H(:,:)
            LOGICAL, ALLOCATABLE :: SF_ADIABATIC_H(:),SF_INERT_Q_REF_H(:)
            REAL(EB), ALLOCATABLE :: EDGE_OMEGA_H(:,:) , EDGE_TAU_H(:,:)

            TYPE(WALL_TOPO_AOS_TYPE), ALLOCATABLE :: WALL_TOPO_AOS_H(:)
            INTEGER, ALLOCATABLE :: WALL_BOUNDARY_TYPE_H(:), WALL_SF_INDEX_H(:), WALL_PRESSURE_ZONE_H(:), WALL_PRESSURE_BC_TYPE_H(:)
            INTEGER, ALLOCATABLE :: EXTERNAL_WALL_NOM_H(:), EXTERNAL_WALL_NIC_H(:)
            INTEGER, ALLOCATABLE :: WALL_IIO_H(:), WALL_JJO_H(:), WALL_KKO_H(:)
            INTEGER, ALLOCATABLE :: WALL_IIO_MAX_H(:), WALL_JJO_MAX_H(:), WALL_KKO_MAX_H(:)
            REAL(EB), ALLOCATABLE :: EXTERNAL_WALL_AREA_RATIO_H(:)
            REAL(EB), ALLOCATABLE :: WALL_HEAT_TRANS_COEF_H(:), WALL_Q_CON_F_H(:), WALL_Q_LEAK_H(:), &
                                      WALL_RHO_G_H(:), WALL_TMP_G_H(:), WALL_TMP_F_H(:), WALL_RHO_F_H(:), WALL_RDN_H(:)
            REAL(EB), ALLOCATABLE :: WALL_EMISSIVITY_H(:), WALL_Q_RAD_IN_H(:), WALL_Q_RAD_OUT_H(:)
            REAL(EB), ALLOCATABLE :: WALL_K_G_H(:)
            REAL(EB), ALLOCATABLE :: WALL_U_NORMAL_H(:), WALL_U_NORMAL_S_H(:), WALL_U_NORMAL_0_H(:), WALL_AREA_H(:)
            REAL(EB), ALLOCATABLE :: WALL_AREA_ADJUST_H(:), WALL_DUNDT_H(:), WALL_WORK1_H(:)
            REAL(EB), ALLOCATABLE :: WALL_T_IGN_H(:), WALL_BURN_DURATION_H(:),WALL_Q_IN_SMOOTH_H(:)
            REAL(EB), ALLOCATABLE :: WALL_Q_IN_SMOOTH_INT_H(:,:),WALL_QDOTPP_INT_H(:,:)
            INTEGER, ALLOCATABLE :: RAMP_NPOINTS_H(:), RAMP_OFFSET_H(:)
            REAL(EB), ALLOCATABLE :: RAMP_T_MIN_H(:), RAMP_SPAN_H(:), RAMP_RDT_H(:), RAMP_INTERP_H(:)

            LOGICAL, ALLOCATABLE :: CELL_SOLID_H(:), CELL_EXTERIOR_H(:)

            ! Wall-model and velocity-boundary staging arrays.
            INTEGER, ALLOCATABLE :: CELL_I_H(:), CELL_J_H(:), CELL_K_H(:)

            INTEGER, ALLOCATABLE :: EDGE_I_H(:), EDGE_J_H(:), EDGE_K_H(:), EDGE_AXIS_H(:)
            INTEGER, ALLOCATABLE :: EDGE_AXIS1_LIST_H(:), EDGE_AXIS2_LIST_H(:), EDGE_AXIS3_LIST_H(:)
            INTEGER, ALLOCATABLE :: EDGE_SIDE_ISGN_H(:,:), EDGE_SIDE_IOR_H(:,:), EDGE_SIDE_IS2_H(:,:), EDGE_SIDE_ICD_H(:,:)
            INTEGER, ALLOCATABLE :: EDGE_SIDE_IWM_H(:,:), EDGE_SIDE_IWMI_H(:,:), EDGE_SIDE_IWP_H(:,:), EDGE_SIDE_IWPI_H(:,:)
            INTEGER, ALLOCATABLE :: EDGE_CELL_INDEX_MM_H(:), EDGE_CELL_INDEX_PM_H(:), EDGE_CELL_INDEX_MP_H(:), EDGE_CELL_INDEX_PP_H(:)
            INTEGER, ALLOCATABLE :: EDGE_NOM_1_H(:), EDGE_NOM_2_H(:)
            INTEGER, ALLOCATABLE :: EDGE_IIO_1_H(:), EDGE_JJO_1_H(:), EDGE_KKO_1_H(:)
            INTEGER, ALLOCATABLE :: EDGE_IIO_2_H(:), EDGE_JJO_2_H(:), EDGE_KKO_2_H(:)
            REAL(EB), ALLOCATABLE :: EDGE_INTERP_1_H(:), EDGE_INTERP_2_H(:)
            LOGICAL, ALLOCATABLE :: EDGE_EXTERNAL_H(:)

            INTEGER, ALLOCATABLE :: SURF_VELOCITY_BC_INDEX_H(:)
            LOGICAL, ALLOCATABLE :: SURF_SPECIFIED_NORMAL_VELOCITY_H(:), SURF_SPECIFIED_TANGENTIAL_VELOCITY_H(:), &
                                    SURF_SPECIFIED_NORMAL_GRADIENT_H(:)
            REAL(EB), ALLOCATABLE :: SURF_ROUGHNESS_H(:), SURF_VEL_T_1_H(:), SURF_VEL_T_2_H(:)

            ! Combustion-model staging arrays.
            REAL(EB), ALLOCATABLE :: SPECIES_Z2Y_O2_H(:), SPECIES_H_F_H(:), REAC_NU_MW_O_MW_F_H(:,:)
            REAL(EB), ALLOCATABLE :: REAC_A_PRIME_H(:), REAC_RHO_EXPONENT_H(:), REAC_HEAT_OF_COMBUSTION_H(:)
            REAL(EB), ALLOCATABLE :: REAC_CRITICAL_FLAME_TEMPERATURE_H(:), REAC_AUTO_IGNITION_TEMPERATURE_H(:)
            REAL(EB), ALLOCATABLE :: REAC_Y_O2_MIN_H(:), REAC_CHI_R_H(:)
            INTEGER, ALLOCATABLE :: REAC_FUEL_SMIX_INDEX_H(:), REAC_AIR_SMIX_INDEX_H(:), REAC_PRIORITY_H(:)
            INTEGER, ALLOCATABLE :: REAC_N_SMIX_R_H(:), REAC_REACTANT_INDEX_H(:,:)
            LOGICAL, ALLOCATABLE :: REAC_FAST_CHEMISTRY_H(:)

            CALL POINT_TO_MESH(NM)
            IF (.NOT.ALLOCATED(GPU_MESHES)) ALLOCATE(GPU_MESHES(1:NMESHES))
            GM => GPU_MESHES(NM)
            IF (GM%INITIALIZED) RETURN

            GM%NM = NM
            GM%CELL_LB = LBOUND(CELL,1)
            GM%CELL_UB = UBOUND(CELL,1)
            GM%WALL_LB = LBOUND(WALL,1)
            GM%WALL_UB = N_EXTERNAL_WALL_CELLS + N_INTERNAL_WALL_CELLS
            GM%SURF_LB = LBOUND(SURFACE,1)
            GM%SURF_UB = UBOUND(SURFACE,1)
            GM%EDGE_LB = LBOUND(EDGE,1)
            GM%EDGE_UB = UBOUND(EDGE,1)
            GM%WALL_WORK1_LB = LBOUND(WALL_WORK1,1)
            GM%WALL_WORK1_UB = UBOUND(WALL_WORK1,1)
            CALL POINT_GPU_MESHES(NM)

            HAS_D_SOURCE  = ALLOCATED(MESHES(NM)%D_SOURCE)
            HAS_M_DOT_PPP = ALLOCATED(MESHES(NM)%M_DOT_PPP)
            DO_COMBUSTION_GPU_ALLOC = (N_REACTIONS > 0 .OR. INIT_HRRPUV)

            GM%CELL_UB = UBOUND(CELL,1)
            GM%WALL_UB = N_EXTERNAL_WALL_CELLS + N_INTERNAL_WALL_CELLS
            GM%SURF_UB = UBOUND(SURFACE,1)
            GM%EDGE_UB = UBOUND(EDGE,1)
            GM%WALL_WORK1_LB = LBOUND(WALL_WORK1,1)
            GM%WALL_WORK1_UB = UBOUND(WALL_WORK1,1)
            CALL SET_GPU_GRID_CACHE(NM)
            RAMP_UB = 0
            IF (ALLOCATED(RAMPS)) RAMP_UB = SIZE(RAMPS)
            RAMP_DATA_TOTAL = 0
            IF (RAMP_UB > 0) THEN
                DO NR=1,RAMP_UB
                    IF (ALLOCATED(RAMPS(NR)%INTERPOLATED_DATA)) RAMP_DATA_TOTAL = RAMP_DATA_TOTAL + SIZE(RAMPS(NR)%INTERPOLATED_DATA)
                ENDDO
            ENDIF

            !--------------------------------------------------------------------
            ! Stage 1: persistent device structure buffers
            !--------------------------------------------------------------------
            ALLOCATE(GM%WALL_TOPO_AOS(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_SF_INDEX(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_RDN(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_HEAT_TRANS_COEF(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Q_CON_F(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Q_LEAK(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_K_G(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_TMP_F(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_TMP_G(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_RHO_F(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_RHO_G(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_U_TANG(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_U_TAU(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Y_PLUS(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_U_NORMAL(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_U_NORMAL_S(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_U_NORMAL_0(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_AREA(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_AREA_ADJUST(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_DUNDTD(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_WORK1D(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_P_EXTERNALD(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_TMP_EXTERIORD(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_EMISSIVITY(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Q_RAD_IN(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Q_RAD_OUT(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_P_EXTERNAL_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_TMP_EXTERIOR_H(GPU_WALL_LB:GPU_WALL_UB))
            GM%WALL_P_EXTERNALD = 0._EB
            GM%WALL_TMP_EXTERIORD = 0._EB
            ALLOCATE(GM%WALL_ZZ_F(GPU_WALL_LB:GPU_WALL_UB,1:N_TOTAL_SCALARS))
            ALLOCATE(GM%WALL_RHO_D_F(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(GM%WALL_RHO_D_DZDN_F(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(GM%WALL_M_DOT_G_PP_ADJUST(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(GM%WALL_M_DOT_G_PP_ACTUAL(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(GM%WALL_T_IGN(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_BURN_DURATION(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Q_IN_SMOOTH(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_Q_IN_SMOOTH_INT(GPU_WALL_LB:GPU_WALL_UB,1:MAX_QDOTPP_REF))
            ALLOCATE(GM%WALL_QDOTPP_INT(GPU_WALL_LB:GPU_WALL_UB,1:MAX_QDOTPP_REF))
            ALLOCATE(GM%U_GHOSTD(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%V_GHOSTD(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%W_GHOSTD(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%UVW_SAVED(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_BOUNDARY_TYPE_PREVIOUSD(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_BTYPE_PREV_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_SF_PREV_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%EXTERNAL_WALL_NOMD(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%EXTERNAL_WALL_NICD(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_IIO(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_JJO(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_KKO(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_IIO_MAX(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_JJO_MAX(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%WALL_KKO_MAX(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(GM%EXTERNAL_WALL_AREA_RATIOD(1:N_EXTERNAL_WALL_CELLS))

            IF (.NOT.ALLOCATED(SF_TMP_FRONT)) ALLOCATE(SF_TMP_FRONT(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_H_FIXED)) ALLOCATE(SF_H_FIXED(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_CONV_LENGTH)) ALLOCATE(SF_CONV_LENGTH(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_EXTERNAL_FLUX)) ALLOCATE(SF_EXTERNAL_FLUX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_CONVECTIVE_HEAT_FLUX)) ALLOCATE(SF_CONVECTIVE_HEAT_FLUX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_NET_HEAT_FLUX)) ALLOCATE(SF_NET_HEAT_FLUX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_THERMAL_BC_INDEX)) ALLOCATE(SF_THERMAL_BC_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_SPECIES_BC_INDEX)) ALLOCATE(SF_SPECIES_BC_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_PYROLYSIS_MODEL)) ALLOCATE(SF_PYROLYSIS_MODEL(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_N_QDOTPP_REF)) ALLOCATE(SF_N_QDOTPP_REF(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_N_THICK_REF)) ALLOCATE(SF_N_THICK_REF(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_HRRPUA_INT_INDEX)) ALLOCATE(SF_HRRPUA_INT_INDEX(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            IF (.NOT.ALLOCATED(SF_HRRPUA_END_VALUE)) ALLOCATE(SF_HRRPUA_END_VALUE(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            IF (.NOT.ALLOCATED(SF_QREF_INDEX)) ALLOCATE(SF_QREF_INDEX(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            IF (.NOT.ALLOCATED(SF_E2T_INDEX)) ALLOCATE(SF_E2T_INDEX(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            IF (.NOT.ALLOCATED(SF_THICK2QREF)) &
                ALLOCATE(SF_THICK2QREF(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF,0:MAX_QDOTPP_REF))
            IF (.NOT.ALLOCATED(SF_MASS_FRACTION)) ALLOCATE(SF_MASS_FRACTION(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(SF_MASS_FLUX)) ALLOCATE(SF_MASS_FLUX(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(SF_MASS_FLUX_TOTAL)) ALLOCATE(SF_MASS_FLUX_TOTAL(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_M_DOT_G_PP_ADJUST_FAC)) ALLOCATE(SF_M_DOT_G_PP_ADJUST_FAC(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_M_DOT_G_PP_ACTUAL_FAC)) ALLOCATE(SF_M_DOT_G_PP_ACTUAL_FAC(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_TMP_IGN)) ALLOCATE(SF_TMP_IGN(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_TMP_EXT)) ALLOCATE(SF_TMP_EXT(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_H_V)) ALLOCATE(SF_H_V(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL)) &
                ALLOCATE(SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_MINIMUM_SCALING_HEAT_FLUX)) ALLOCATE(SF_MINIMUM_SCALING_HEAT_FLUX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_MAXIMUM_SCALING_HEAT_FLUX)) ALLOCATE(SF_MAXIMUM_SCALING_HEAT_FLUX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_SPYRO_TH_FACTOR)) ALLOCATE(SF_SPYRO_TH_FACTOR(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            IF (.NOT.ALLOCATED(SF_RAMP_HEAT_INDEX)) ALLOCATE(SF_RAMP_HEAT_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_TEMP_INDEX)) ALLOCATE(SF_RAMP_TEMP_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_VELO_INDEX)) ALLOCATE(SF_RAMP_VELO_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_EFLUX_INDEX)) ALLOCATE(SF_RAMP_EFLUX_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_HEAT_TAU)) ALLOCATE(SF_RAMP_HEAT_TAU(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_TEMP_TAU)) ALLOCATE(SF_RAMP_TEMP_TAU(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_VELO_TAU)) ALLOCATE(SF_RAMP_VELO_TAU(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_EFLUX_TAU)) ALLOCATE(SF_RAMP_EFLUX_TAU(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_RAMP_MF_INDEX)) ALLOCATE(SF_RAMP_MF_INDEX(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(SF_RAMP_MF_TAU)) ALLOCATE(SF_RAMP_MF_TAU(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(SF_ADIABATIC)) ALLOCATE(SF_ADIABATIC(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SF_INERT_Q_REF)) ALLOCATE(SF_INERT_Q_REF(GPU_SURF_LB:GPU_SURF_UB))

            IF (.NOT.ALLOCATED(RAMP_NPOINTS_D)) ALLOCATE(RAMP_NPOINTS_D(0:RAMP_UB))
            IF (.NOT.ALLOCATED(RAMP_OFFSET_D)) ALLOCATE(RAMP_OFFSET_D(0:RAMP_UB))
            IF (.NOT.ALLOCATED(RAMP_T_MIN_D)) ALLOCATE(RAMP_T_MIN_D(0:RAMP_UB))
            IF (.NOT.ALLOCATED(RAMP_SPAN_D)) ALLOCATE(RAMP_SPAN_D(0:RAMP_UB))
            IF (.NOT.ALLOCATED(RAMP_RDT_D)) ALLOCATE(RAMP_RDT_D(0:RAMP_UB))
            IF (.NOT.ALLOCATED(RAMP_INTERP_D)) ALLOCATE(RAMP_INTERP_D(1:MAX(1,RAMP_DATA_TOTAL)))

            ALLOCATE(GM%CELL_SOLID(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(GM%CELL_EXTERIOR(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(GM%CELL_SOLID_PREV_H(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(GM%INTERPOLATED_MESHD(1:IBAR,1:JBAR,1:KBAR))
            ALLOCATE(GM%CELL_WALL_INDEX(GPU_CELL_LB:GPU_CELL_UB,-3:3))
            ALLOCATE(GM%CELL_EDGE_INDEX(GPU_CELL_LB:GPU_CELL_UB,1:12))
            ALLOCATE(GM%WALL_PRESSURE_ZONE(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(GM%WALL_PRESSURE_BC_TYPE(GPU_WALL_LB:GPU_WALL_UB))

            ALLOCATE(GM%CELL_I(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(GM%CELL_J(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(GM%CELL_K(GPU_CELL_LB:GPU_CELL_UB))

            IF (.NOT.ALLOCATED(SURF_VELOCITY_BC_INDEX)) ALLOCATE(SURF_VELOCITY_BC_INDEX(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SURF_SPECIFIED_NORMAL_VELOCITY)) ALLOCATE(SURF_SPECIFIED_NORMAL_VELOCITY(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SURF_SPECIFIED_TANGENTIAL_VELOCITY)) ALLOCATE(SURF_SPECIFIED_TANGENTIAL_VELOCITY(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SURF_SPECIFIED_NORMAL_GRADIENT)) ALLOCATE(SURF_SPECIFIED_NORMAL_GRADIENT(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SURF_ROUGHNESS)) ALLOCATE(SURF_ROUGHNESS(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SURF_VEL_T_1)) ALLOCATE(SURF_VEL_T_1(GPU_SURF_LB:GPU_SURF_UB))
            IF (.NOT.ALLOCATED(SURF_VEL_T_2)) ALLOCATE(SURF_VEL_T_2(GPU_SURF_LB:GPU_SURF_UB))

            ALLOCATE(GM%EDGE_I(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_J(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_K(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_AXIS(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_CELL_INDEX_MM(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_CELL_INDEX_PM(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_CELL_INDEX_MP(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_CELL_INDEX_PP(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_NOM_1(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_NOM_2(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_IIO_1(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_JJO_1(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_KKO_1(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_IIO_2(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_JJO_2(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_KKO_2(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_INTERP_1(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_INTERP_2(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_GHOST_1(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_GHOST_2(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_EXTERNAL(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_OMEGA(GPU_EDGE_LB:GPU_EDGE_UB,-2:2))
            ALLOCATE(GM%EDGE_TAU(GPU_EDGE_LB:GPU_EDGE_UB,-2:2))
            ALLOCATE(GM%EDGE_U_AVG(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_V_AVG(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_W_AVG(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(GM%EDGE_SIDE_ISGN(GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_IOR (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_IS2 (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_ICD (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_IWM (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_IWMI(GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_IWP (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(GM%EDGE_SIDE_IWPI(GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            CALL POINT_GPU_MESHES(NM)

            !--------------------------------------------------------------------
            ! Stage 2: CELL staging and indices required by EDGE tables
            !--------------------------------------------------------------------
            ALLOCATE(CELL_WALL_INDEX_H(GPU_CELL_LB:GPU_CELL_UB,-3:3))
            ALLOCATE(CELL_EDGE_INDEX_H(GPU_CELL_LB:GPU_CELL_UB,1:12))
            ALLOCATE(CELL_SOLID_H(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(CELL_EXTERIOR_H(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(CELL_I_H(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(CELL_J_H(GPU_CELL_LB:GPU_CELL_UB))
            ALLOCATE(CELL_K_H(GPU_CELL_LB:GPU_CELL_UB))

            DO IW = GPU_CELL_LB, GPU_CELL_UB
                CELL_WALL_INDEX_H(IW,:) = CELL(IW)%WALL_INDEX(:)
                CELL_EDGE_INDEX_H(IW,:) = CELL(IW)%EDGE_INDEX(:)
                CELL_SOLID_H(IW)    = CELL(IW)%SOLID
                CELL_EXTERIOR_H(IW) = CELL(IW)%EXTERIOR
                CELL_I_H(IW) = CELL(IW)%I
                CELL_J_H(IW) = CELL(IW)%J
                CELL_K_H(IW) = CELL(IW)%K
            ENDDO

            DO N=LBOUND(CELL_WALL_INDEX_H,2),UBOUND(CELL_WALL_INDEX_H,2)
                CELL_WALL_INDEX(:,N) = CELL_WALL_INDEX_H(:,N)
            ENDDO
            DO N=LBOUND(CELL_EDGE_INDEX_H,2),UBOUND(CELL_EDGE_INDEX_H,2)
                CELL_EDGE_INDEX(:,N) = CELL_EDGE_INDEX_H(:,N)
            ENDDO
            CELL_SOLID      = CELL_SOLID_H
            CELL_EXTERIOR   = CELL_EXTERIOR_H
            GM%CELL_SOLID_PREV_H = CELL_SOLID_H
            ALLOCATE(GM%CELL_WALL_INDEX_PREV_H(GPU_CELL_LB:GPU_CELL_UB,-3:3))
            ALLOCATE(GM%CELL_EDGE_INDEX_PREV_H(GPU_CELL_LB:GPU_CELL_UB,1:12))
            GM%CELL_WALL_INDEX_PREV_H = CELL_WALL_INDEX_H
            GM%CELL_EDGE_INDEX_PREV_H = CELL_EDGE_INDEX_H
            GM%INTERPOLATED_MESHD = INTERPOLATED_MESH
            CELL_I = CELL_I_H
            CELL_J = CELL_J_H
            CELL_K = CELL_K_H

            DEALLOCATE(CELL_EDGE_INDEX_H, STAT=ISTAT)
            DEALLOCATE(CELL_SOLID_H, CELL_EXTERIOR_H, STAT=ISTAT)
            DEALLOCATE(CELL_I_H, CELL_J_H, CELL_K_H, STAT=ISTAT)

            !--------------------------------------------------------------------
            ! Stage 3: SURFACE staging
            !--------------------------------------------------------------------
            ALLOCATE(SF_TMP_FRONT_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_H_FIXED_H (GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_CONV_LENGTH_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_EXTERNAL_FLUX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_CONVECTIVE_HEAT_FLUX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_NET_HEAT_FLUX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_THERMAL_BC_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_SPECIES_BC_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_PYROLYSIS_MODEL_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_N_QDOTPP_REF_H(GPU_SURF_LB:GPU_SURF_UB),SF_N_THICK_REF_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_HRRPUA_INT_INDEX_H(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF), &
                     SF_QREF_INDEX_H(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF), &
                     SF_E2T_INDEX_H(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            ALLOCATE(SF_THICK2QREF_H(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF,0:MAX_QDOTPP_REF))
            ALLOCATE(SF_MASS_FRACTION_H(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(SF_MASS_FLUX_H(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(SF_MASS_FLUX_TOTAL_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_M_DOT_G_PP_ADJUST_FAC_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_M_DOT_G_PP_ACTUAL_FAC_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_TMP_IGN_H(GPU_SURF_LB:GPU_SURF_UB),SF_TMP_EXT_H(GPU_SURF_LB:GPU_SURF_UB), &
                     SF_H_V_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL_H(GPU_SURF_LB:GPU_SURF_UB), &
                     SF_MINIMUM_SCALING_HEAT_FLUX_H(GPU_SURF_LB:GPU_SURF_UB), &
                     SF_MAXIMUM_SCALING_HEAT_FLUX_H(GPU_SURF_LB:GPU_SURF_UB), &
                     SF_SPYRO_TH_FACTOR_H(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            ALLOCATE(SF_RAMP_HEAT_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_TEMP_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_VELO_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_EFLUX_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_HEAT_TAU_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_TEMP_TAU_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_VELO_TAU_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_EFLUX_TAU_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_RAMP_MF_INDEX_H(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(SF_RAMP_MF_TAU_H(GPU_SURF_LB:GPU_SURF_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(SPECIES_ZZ0_H(1:N_TRACKED_SPECIES))
            ALLOCATE(SPECIES_RCON_H(1:N_TRACKED_SPECIES))
            ALLOCATE(SF_ADIABATIC_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SF_INERT_Q_REF_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_VELOCITY_BC_INDEX_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_SPECIFIED_NORMAL_VELOCITY_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_SPECIFIED_TANGENTIAL_VELOCITY_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_SPECIFIED_NORMAL_GRADIENT_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_ROUGHNESS_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_VEL_T_1_H(GPU_SURF_LB:GPU_SURF_UB))
            ALLOCATE(SURF_VEL_T_2_H(GPU_SURF_LB:GPU_SURF_UB))

            SF_N_QDOTPP_REF_H = 0
            SF_N_THICK_REF_H = 0
            SF_HRRPUA_INT_INDEX_H = 0
            ALLOCATE(SF_HRRPUA_END_VALUE_H(GPU_SURF_LB:GPU_SURF_UB,1:MAX_QDOTPP_REF))
            SF_HRRPUA_END_VALUE_H = 0._EB
            SF_QREF_INDEX_H = 0
            SF_E2T_INDEX_H = 0
            SF_THICK2QREF_H = 0
            SF_SPYRO_TH_FACTOR_H = 0._EB
            DO IW = GPU_SURF_LB, GPU_SURF_UB
                SF_TMP_FRONT_H(IW) = SURFACE(IW)%TMP_FRONT
                SF_H_FIXED_H(IW)   = SURFACE(IW)%H_FIXED
                SF_CONV_LENGTH_H(IW) = SURFACE(IW)%CONV_LENGTH
                SF_EXTERNAL_FLUX_H(IW) = SURFACE(IW)%EXTERNAL_FLUX
                SF_CONVECTIVE_HEAT_FLUX_H(IW) = SURFACE(IW)%CONVECTIVE_HEAT_FLUX
                SF_NET_HEAT_FLUX_H(IW) = SURFACE(IW)%NET_HEAT_FLUX
                SF_THERMAL_BC_INDEX_H(IW) = SURFACE(IW)%THERMAL_BC_INDEX
                SF_SPECIES_BC_INDEX_H(IW) = SURFACE(IW)%SPECIES_BC_INDEX
                SF_PYROLYSIS_MODEL_H(IW) = SURFACE(IW)%PYROLYSIS_MODEL
                SF_ADIABATIC_H(IW) = SURFACE(IW)%ADIABATIC
                SF_INERT_Q_REF_H(IW) = SURFACE(IW)%INERT_Q_REF
                SF_MASS_FRACTION_H(IW,1:N_TRACKED_SPECIES) = SURFACE(IW)%MASS_FRACTION(1:N_TRACKED_SPECIES)
                SF_MASS_FLUX_H(IW,1:N_TRACKED_SPECIES) = SURFACE(IW)%MASS_FLUX(1:N_TRACKED_SPECIES)
                SF_MASS_FLUX_TOTAL_H(IW) = SURFACE(IW)%MASS_FLUX_TOTAL
                SF_M_DOT_G_PP_ADJUST_FAC_H(IW) = SURFACE(IW)%M_DOT_G_PP_ADJUST_FAC
                SF_M_DOT_G_PP_ACTUAL_FAC_H(IW) = SURFACE(IW)%M_DOT_G_PP_ACTUAL_FAC
                SF_TMP_IGN_H(IW) = SURFACE(IW)%TMP_IGN
                SF_TMP_EXT_H(IW) = SURFACE(IW)%TMP_EXT
                SF_H_V_H(IW) = SURFACE(IW)%H_V
                SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL_H(IW) = SURFACE(IW)%REFERENCE_HEAT_FLUX_TIME_INTERVAL
                SF_MINIMUM_SCALING_HEAT_FLUX_H(IW) = SURFACE(IW)%MINIMUM_SCALING_HEAT_FLUX
                SF_MAXIMUM_SCALING_HEAT_FLUX_H(IW) = SURFACE(IW)%MAXIMUM_SCALING_HEAT_FLUX
                SF_N_QDOTPP_REF_H(IW) = SURFACE(IW)%N_QDOTPP_REF
                SF_N_THICK_REF_H(IW) = SURFACE(IW)%N_THICK_REF
                IF (SURFACE(IW)%N_QDOTPP_REF>0) THEN
                    SF_HRRPUA_INT_INDEX_H(IW,1:SURFACE(IW)%N_QDOTPP_REF) = SURFACE(IW)%HRRPUA_INT_INDEX
                    SF_QREF_INDEX_H(IW,1:SURFACE(IW)%N_QDOTPP_REF) = SURFACE(IW)%QREF_INDEX
                    SF_E2T_INDEX_H(IW,1:SURFACE(IW)%N_QDOTPP_REF) = SURFACE(IW)%E2T_INDEX
                    DO N=1,SURFACE(IW)%N_QDOTPP_REF
                        NR = SURFACE(IW)%RAMP(TIME_HEAT-N+1)%INDEX
                        SF_HRRPUA_END_VALUE_H(IW,N) = RAMPS(NR)%INTERPOLATED_DATA(RAMPS(NR)%NUMBER_INTERPOLATION_POINTS)
                    ENDDO
                ENDIF
                IF (SURFACE(IW)%N_THICK_REF>0) THEN
                    SF_SPYRO_TH_FACTOR_H(IW,1:SURFACE(IW)%N_THICK_REF) = SURFACE(IW)%SPYRO_TH_FACTOR
                    SF_THICK2QREF_H(IW,1:SURFACE(IW)%N_THICK_REF,0:SURFACE(IW)%N_QDOTPP_REF) = SURFACE(IW)%THICK2QREF
                ENDIF
                SF_RAMP_HEAT_INDEX_H(IW) = SURFACE(IW)%RAMP(TIME_HEAT)%INDEX
                SF_RAMP_TEMP_INDEX_H(IW) = SURFACE(IW)%RAMP(TIME_TEMP)%INDEX
                SF_RAMP_VELO_INDEX_H(IW) = SURFACE(IW)%RAMP(TIME_VELO)%INDEX
                SF_RAMP_EFLUX_INDEX_H(IW) = SURFACE(IW)%RAMP(TIME_EFLUX)%INDEX
                SF_RAMP_HEAT_TAU_H(IW) = SURFACE(IW)%RAMP(TIME_HEAT)%TAU
                SF_RAMP_TEMP_TAU_H(IW) = SURFACE(IW)%RAMP(TIME_TEMP)%TAU
                SF_RAMP_VELO_TAU_H(IW) = SURFACE(IW)%RAMP(TIME_VELO)%TAU
                SF_RAMP_EFLUX_TAU_H(IW) = SURFACE(IW)%RAMP(TIME_EFLUX)%TAU
                DO N=1,N_TRACKED_SPECIES
                    SF_RAMP_MF_INDEX_H(IW,N) = SURFACE(IW)%RAMP(N)%INDEX
                    SF_RAMP_MF_TAU_H(IW,N) = SURFACE(IW)%RAMP(N)%TAU
                ENDDO

                SURF_VELOCITY_BC_INDEX_H(IW) = SURFACE(IW)%VELOCITY_BC_INDEX
                SURF_SPECIFIED_NORMAL_VELOCITY_H(IW)     = SURFACE(IW)%SPECIFIED_NORMAL_VELOCITY
                SURF_SPECIFIED_TANGENTIAL_VELOCITY_H(IW) = SURFACE(IW)%SPECIFIED_TANGENTIAL_VELOCITY
                SURF_SPECIFIED_NORMAL_GRADIENT_H(IW)     = SURFACE(IW)%SPECIFIED_NORMAL_GRADIENT
                SURF_ROUGHNESS_H(IW)         = SURFACE(IW)%ROUGHNESS
                SURF_VEL_T_1_H(IW)           = SURFACE(IW)%VEL_T(1)
                SURF_VEL_T_2_H(IW)           = SURFACE(IW)%VEL_T(2)
            ENDDO

            DO N = 1, N_TRACKED_SPECIES
                SPECIES_ZZ0_H(N) = SPECIES_MIXTURE(N)%ZZ0
                SPECIES_RCON_H(N) = SPECIES_MIXTURE(N)%RCON
            ENDDO

            SF_TMP_FRONT = SF_TMP_FRONT_H
            SF_H_FIXED   = SF_H_FIXED_H
            SF_CONV_LENGTH = SF_CONV_LENGTH_H
            SF_EXTERNAL_FLUX = SF_EXTERNAL_FLUX_H
            SF_CONVECTIVE_HEAT_FLUX = SF_CONVECTIVE_HEAT_FLUX_H
            SF_NET_HEAT_FLUX = SF_NET_HEAT_FLUX_H
            SF_THERMAL_BC_INDEX = SF_THERMAL_BC_INDEX_H
            SF_SPECIES_BC_INDEX = SF_SPECIES_BC_INDEX_H
            SF_PYROLYSIS_MODEL = SF_PYROLYSIS_MODEL_H
            SF_N_QDOTPP_REF = SF_N_QDOTPP_REF_H
            SF_N_THICK_REF = SF_N_THICK_REF_H
            SF_HRRPUA_INT_INDEX = SF_HRRPUA_INT_INDEX_H
            SF_HRRPUA_END_VALUE = SF_HRRPUA_END_VALUE_H
            DEALLOCATE(SF_HRRPUA_END_VALUE_H)
            SF_QREF_INDEX = SF_QREF_INDEX_H
            SF_E2T_INDEX = SF_E2T_INDEX_H
            SF_THICK2QREF = SF_THICK2QREF_H
            DO N=1,N_TRACKED_SPECIES
                SF_MASS_FRACTION(:,N) = SF_MASS_FRACTION_H(:,N)
                SF_MASS_FLUX(:,N)     = SF_MASS_FLUX_H(:,N)
            ENDDO
            SF_MASS_FLUX_TOTAL = SF_MASS_FLUX_TOTAL_H
            SF_M_DOT_G_PP_ADJUST_FAC = SF_M_DOT_G_PP_ADJUST_FAC_H
            SF_M_DOT_G_PP_ACTUAL_FAC = SF_M_DOT_G_PP_ACTUAL_FAC_H
            SF_TMP_IGN = SF_TMP_IGN_H
            SF_TMP_EXT = SF_TMP_EXT_H
            SF_H_V = SF_H_V_H
            SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL = SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL_H
            SF_MINIMUM_SCALING_HEAT_FLUX = SF_MINIMUM_SCALING_HEAT_FLUX_H
            SF_MAXIMUM_SCALING_HEAT_FLUX = SF_MAXIMUM_SCALING_HEAT_FLUX_H
            SF_SPYRO_TH_FACTOR = SF_SPYRO_TH_FACTOR_H
            SF_RAMP_HEAT_INDEX = SF_RAMP_HEAT_INDEX_H
            SF_RAMP_TEMP_INDEX = SF_RAMP_TEMP_INDEX_H
            SF_RAMP_VELO_INDEX = SF_RAMP_VELO_INDEX_H
            SF_RAMP_EFLUX_INDEX = SF_RAMP_EFLUX_INDEX_H
            SF_RAMP_HEAT_TAU = SF_RAMP_HEAT_TAU_H
            SF_RAMP_TEMP_TAU = SF_RAMP_TEMP_TAU_H
            SF_RAMP_VELO_TAU = SF_RAMP_VELO_TAU_H
            SF_RAMP_EFLUX_TAU = SF_RAMP_EFLUX_TAU_H
            DO N=1,N_TRACKED_SPECIES
                SF_RAMP_MF_INDEX(:,N) = SF_RAMP_MF_INDEX_H(:,N)
                SF_RAMP_MF_TAU(:,N)   = SF_RAMP_MF_TAU_H(:,N)
            ENDDO
            SF_ADIABATIC = SF_ADIABATIC_H
            SF_INERT_Q_REF = SF_INERT_Q_REF_H
            SURF_VELOCITY_BC_INDEX = SURF_VELOCITY_BC_INDEX_H
            SURF_SPECIFIED_NORMAL_VELOCITY     = SURF_SPECIFIED_NORMAL_VELOCITY_H
            SURF_SPECIFIED_TANGENTIAL_VELOCITY = SURF_SPECIFIED_TANGENTIAL_VELOCITY_H
            SURF_SPECIFIED_NORMAL_GRADIENT     = SURF_SPECIFIED_NORMAL_GRADIENT_H
            SURF_ROUGHNESS         = SURF_ROUGHNESS_H
            SURF_VEL_T_1           = SURF_VEL_T_1_H
            SURF_VEL_T_2           = SURF_VEL_T_2_H

            DEALLOCATE(SF_TMP_FRONT_H, SF_H_FIXED_H, SF_CONV_LENGTH_H, SF_EXTERNAL_FLUX_H, STAT=ISTAT)
            DEALLOCATE(SF_CONVECTIVE_HEAT_FLUX_H, SF_NET_HEAT_FLUX_H, STAT=ISTAT)
            DEALLOCATE(SF_THERMAL_BC_INDEX_H, SF_SPECIES_BC_INDEX_H,SF_PYROLYSIS_MODEL_H,STAT=ISTAT)
            DEALLOCATE(SF_N_QDOTPP_REF_H,SF_N_THICK_REF_H,SF_HRRPUA_INT_INDEX_H,SF_QREF_INDEX_H,SF_E2T_INDEX_H, &
                       SF_THICK2QREF_H,STAT=ISTAT)
            DEALLOCATE(SF_MASS_FRACTION_H, SF_MASS_FLUX_H, SF_MASS_FLUX_TOTAL_H, STAT=ISTAT)
            DEALLOCATE(SF_M_DOT_G_PP_ADJUST_FAC_H, SF_M_DOT_G_PP_ACTUAL_FAC_H, STAT=ISTAT)
            DEALLOCATE(SF_TMP_IGN_H,SF_TMP_EXT_H,SF_H_V_H,SF_REFERENCE_HEAT_FLUX_TIME_INTERVAL_H, &
                       SF_MINIMUM_SCALING_HEAT_FLUX_H,SF_MAXIMUM_SCALING_HEAT_FLUX_H,SF_SPYRO_TH_FACTOR_H,STAT=ISTAT)
            DEALLOCATE(SF_RAMP_HEAT_INDEX_H, SF_RAMP_TEMP_INDEX_H, SF_RAMP_VELO_INDEX_H, SF_RAMP_EFLUX_INDEX_H, STAT=ISTAT)
            DEALLOCATE(SF_RAMP_HEAT_TAU_H, SF_RAMP_TEMP_TAU_H, SF_RAMP_VELO_TAU_H, SF_RAMP_EFLUX_TAU_H, STAT=ISTAT)
            DEALLOCATE(SF_RAMP_MF_INDEX_H, SF_RAMP_MF_TAU_H, STAT=ISTAT)
            DEALLOCATE(SF_ADIABATIC_H,SF_INERT_Q_REF_H,STAT=ISTAT)
            DEALLOCATE(SURF_VELOCITY_BC_INDEX_H, STAT=ISTAT)
            DEALLOCATE(SURF_SPECIFIED_NORMAL_VELOCITY_H, SURF_SPECIFIED_TANGENTIAL_VELOCITY_H, STAT=ISTAT)
            DEALLOCATE(SURF_SPECIFIED_NORMAL_GRADIENT_H, STAT=ISTAT)
            DEALLOCATE(SURF_ROUGHNESS_H, SURF_VEL_T_1_H, SURF_VEL_T_2_H, STAT=ISTAT)

            !--------------------------------------------------------------------
            ! Stage 4: WALL staging
            !--------------------------------------------------------------------
            ALLOCATE(WALL_TOPO_AOS_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_SF_INDEX_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_BOUNDARY_TYPE_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_PRESSURE_ZONE_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_PRESSURE_BC_TYPE_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(EXTERNAL_WALL_NOM_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(EXTERNAL_WALL_NIC_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_IIO_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_JJO_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_KKO_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_IIO_MAX_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_JJO_MAX_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_KKO_MAX_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(EXTERNAL_WALL_AREA_RATIO_H(1:N_EXTERNAL_WALL_CELLS))
            ALLOCATE(WALL_HEAT_TRANS_COEF_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_Q_CON_F_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_Q_LEAK_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_K_G_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_RHO_G_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_TMP_G_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_TMP_F_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_RHO_F_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_RDN_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_U_NORMAL_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_U_NORMAL_S_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_U_NORMAL_0_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_AREA_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_AREA_ADJUST_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_DUNDT_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_WORK1_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_EMISSIVITY_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_Q_RAD_IN_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_Q_RAD_OUT_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_T_IGN_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_BURN_DURATION_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_Q_IN_SMOOTH_H(GPU_WALL_LB:GPU_WALL_UB))
            ALLOCATE(WALL_Q_IN_SMOOTH_INT_H(GPU_WALL_LB:GPU_WALL_UB,1:MAX_QDOTPP_REF))
            ALLOCATE(WALL_QDOTPP_INT_H(GPU_WALL_LB:GPU_WALL_UB,1:MAX_QDOTPP_REF))
            ALLOCATE(WALL_ZZ_F_H(GPU_WALL_LB:GPU_WALL_UB,1:N_TOTAL_SCALARS))
            ALLOCATE(WALL_RHO_D_F_H(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(WALL_RHO_D_DZDN_F_H(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(WALL_M_DOT_G_PP_ADJUST_H(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))
            ALLOCATE(WALL_M_DOT_G_PP_ACTUAL_H(GPU_WALL_LB:GPU_WALL_UB,1:N_TRACKED_SPECIES))

            WALL_TOPO_AOS_H%BOUNDARY_TYPE = NULL_BOUNDARY
            WALL_TOPO_AOS_H%CUT_FACE_INDEX = 0
            WALL_TOPO_AOS_H%NORMAL_VELOCITY_FIXED = 0
            WALL_TOPO_AOS_H%II = 0
            WALL_TOPO_AOS_H%JJ = 0
            WALL_TOPO_AOS_H%KK = 0
            WALL_TOPO_AOS_H%IIG = 0
            WALL_TOPO_AOS_H%JJG = 0
            WALL_TOPO_AOS_H%KKG = 0
            WALL_TOPO_AOS_H%IOR = 0
            WALL_SF_INDEX_H = 0
            WALL_BOUNDARY_TYPE_H = NULL_BOUNDARY
            WALL_PRESSURE_ZONE_H = 0
            WALL_PRESSURE_BC_TYPE_H = NEUMANN
            WALL_HEAT_TRANS_COEF_H = 0._EB
            WALL_Q_CON_F_H = 0._EB
            WALL_Q_LEAK_H = 0._EB
            WALL_K_G_H = 0._EB
            WALL_RHO_G_H = 0._EB
            WALL_TMP_G_H = 0._EB
            WALL_TMP_F_H = 0._EB
            WALL_RHO_F_H = 0._EB
            WALL_RDN_H = 0._EB
            WALL_U_NORMAL_H = 0._EB
            WALL_U_NORMAL_S_H = 0._EB
            WALL_U_NORMAL_0_H = 0._EB
            WALL_AREA_H = 0._EB
            WALL_AREA_ADJUST_H = 0._EB
            WALL_DUNDT_H = 0._EB
            WALL_WORK1_H = 0._EB
            WALL_EMISSIVITY_H = 0._EB
            WALL_Q_RAD_IN_H = 0._EB
            WALL_Q_RAD_OUT_H = 0._EB
            WALL_T_IGN_H = 0._EB
            WALL_BURN_DURATION_H = 0._EB
            WALL_Q_IN_SMOOTH_H = 0._EB
            WALL_Q_IN_SMOOTH_INT_H = 0._EB
            WALL_QDOTPP_INT_H = 0._EB
            WALL_ZZ_F_H = 0._EB
            WALL_RHO_D_F_H = 0._EB
            WALL_RHO_D_DZDN_F_H = 0._EB
            WALL_M_DOT_G_PP_ADJUST_H = 0._EB
            WALL_M_DOT_G_PP_ACTUAL_H = 0._EB
            IF (N_TOTAL_SCALARS >= 1) WALL_ZZ_F_H(:,1) = 1._EB

            DO IW = 1, GPU_WALL_UB
                WALL_SF_INDEX_H(IW) = WALL(IW)%SURF_INDEX
                WALL_TOPO_AOS_H(IW)%BOUNDARY_TYPE = WALL(IW)%BOUNDARY_TYPE
                WALL_TOPO_AOS_H(IW)%CUT_FACE_INDEX = WALL(IW)%CUT_FACE_INDEX
                IF (WALL(IW)%BOUNDARY_TYPE==SOLID_BOUNDARY) THEN
                    IF (SURFACE(WALL(IW)%SURF_INDEX)%SPECIES_BC_INDEX==SPECIFIED_MASS_FLUX .OR. &
                        SURFACE(WALL(IW)%SURF_INDEX)%SPECIES_BC_INDEX==INTERPOLATED_BC .OR. &
                        BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%NODE_INDEX>0 .OR. &
                        ANY(SURFACE(WALL(IW)%SURF_INDEX)%LEAK_PATH>0)) &
                        WALL_TOPO_AOS_H(IW)%NORMAL_VELOCITY_FIXED = 1
                ENDIF
                WALL_TOPO_AOS_H(IW)%II  = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%II
                WALL_TOPO_AOS_H(IW)%JJ  = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%JJ
                WALL_TOPO_AOS_H(IW)%KK  = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%KK
                WALL_TOPO_AOS_H(IW)%IIG = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%IIG
                WALL_TOPO_AOS_H(IW)%JJG = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%JJG
                WALL_TOPO_AOS_H(IW)%KKG = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%KKG
                WALL_TOPO_AOS_H(IW)%IOR = BOUNDARY_COORD(WALL(IW)%BC_INDEX)%IOR

                WALL_HEAT_TRANS_COEF_H(IW) = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%HEAT_TRANS_COEF
                WALL_Q_CON_F_H(IW)         = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_CON_F
                WALL_Q_LEAK_H(IW)          = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_LEAK
                WALL_K_G_H(IW)             = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%K_G
                WALL_RHO_G_H(IW)           = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RHO_G
                WALL_TMP_G_H(IW)           = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%TMP_G
                WALL_TMP_F_H(IW)           = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%TMP_F
                WALL_RHO_F_H(IW)           = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RHO_F
                WALL_RDN_H(IW)             = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RDN
                WALL_U_NORMAL_H(IW)        = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%U_NORMAL
                WALL_U_NORMAL_S_H(IW)      = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%U_NORMAL_S
                WALL_U_NORMAL_0_H(IW)      = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%U_NORMAL_0
                WALL_AREA_H(IW)            = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%AREA
                WALL_AREA_ADJUST_H(IW)     = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%AREA_ADJUST
                WALL_EMISSIVITY_H(IW)       = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%EMISSIVITY
                WALL_Q_RAD_IN_H(IW)         = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_RAD_IN
                WALL_Q_RAD_OUT_H(IW)        = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_RAD_OUT
                WALL_T_IGN_H(IW)            = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%T_IGN
                WALL_BURN_DURATION_H(IW)    = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%BURN_DURATION
                WALL_Q_IN_SMOOTH_H(IW)      = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_IN_SMOOTH
                IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_IN_SMOOTH_INT)) THEN
                    N = MIN(MAX_QDOTPP_REF,SIZE(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_IN_SMOOTH_INT))
                    WALL_Q_IN_SMOOTH_INT_H(IW,1:N) = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%Q_IN_SMOOTH_INT(1:N)
                ENDIF
                IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%QDOTPP_INT)) THEN
                    N = MIN(MAX_QDOTPP_REF,SIZE(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%QDOTPP_INT))
                    WALL_QDOTPP_INT_H(IW,1:N) = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%QDOTPP_INT(1:N)
                ENDIF
                WALL_ZZ_F_H(IW,1:N_TOTAL_SCALARS) = 0._EB
                WALL_RHO_D_F_H(IW,1:N_TRACKED_SPECIES) = 0._EB
                WALL_RHO_D_DZDN_F_H(IW,1:N_TRACKED_SPECIES) = 0._EB
                WALL_M_DOT_G_PP_ADJUST_H(IW,1:N_TRACKED_SPECIES) = 0._EB
                WALL_M_DOT_G_PP_ACTUAL_H(IW,1:N_TRACKED_SPECIES) = 0._EB
                IF (N_TOTAL_SCALARS >= 1) WALL_ZZ_F_H(IW,1) = 1._EB
                IF (IW >= 1 .AND. IW <= N_EXTERNAL_WALL_CELLS+N_INTERNAL_WALL_CELLS) THEN
                    IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%ZZ_F)) THEN
                        DO N = 1, MIN(N_TOTAL_SCALARS,N_TRACKED_SPECIES)
                            WALL_ZZ_F_H(IW,N) = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%ZZ_F(N)
                        ENDDO
                    ENDIF
                    IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RHO_D_F)) THEN
                        WALL_RHO_D_F_H(IW,1:N_TRACKED_SPECIES) = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RHO_D_F(1:N_TRACKED_SPECIES)
                    ENDIF
                    IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RHO_D_DZDN_F)) THEN
                        WALL_RHO_D_DZDN_F_H(IW,1:N_TRACKED_SPECIES) = &
                            BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%RHO_D_DZDN_F(1:N_TRACKED_SPECIES)
                    ENDIF
                    IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%M_DOT_G_PP_ADJUST)) THEN
                        WALL_M_DOT_G_PP_ADJUST_H(IW,1:N_TRACKED_SPECIES) = &
                            BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%M_DOT_G_PP_ADJUST(1:N_TRACKED_SPECIES)
                    ENDIF
                    IF (ALLOCATED(BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%M_DOT_G_PP_ACTUAL)) THEN
                        WALL_M_DOT_G_PP_ACTUAL_H(IW,1:N_TRACKED_SPECIES) = &
                            BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%M_DOT_G_PP_ACTUAL(1:N_TRACKED_SPECIES)
                    ENDIF
                ENDIF
                WALL_BOUNDARY_TYPE_H(IW)   = WALL(IW)%BOUNDARY_TYPE
                WALL_PRESSURE_ZONE_H(IW)   = BOUNDARY_PROP1(WALL(IW)%B1_INDEX)%PRESSURE_ZONE

                IF (IW >= 1 .AND. IW <= N_EXTERNAL_WALL_CELLS) THEN
                    WALL_PRESSURE_BC_TYPE_H(IW) = EXTERNAL_WALL(IW)%PRESSURE_BC_TYPE
                    WALL_DUNDT_H(IW)             = EXTERNAL_WALL(IW)%DUNDT
                ELSE
                    WALL_PRESSURE_BC_TYPE_H(IW) = NEUMANN
                    WALL_DUNDT_H(IW)            = 0._EB
                ENDIF

                IF (IW >= GPU_WALL_WORK1_LB .AND. IW <= GPU_WALL_WORK1_UB) THEN
                    WALL_WORK1_H(IW) = WALL_WORK1(IW)
                ELSE
                    WALL_WORK1_H(IW) = 0._EB
                ENDIF
            ENDDO

            DO IW = 1, N_EXTERNAL_WALL_CELLS
                EXTERNAL_WALL_NOM_H(IW)     = EXTERNAL_WALL(IW)%NOM
                EXTERNAL_WALL_NIC_H(IW)     = EXTERNAL_WALL(IW)%NIC
                WALL_IIO_H(IW)              = EXTERNAL_WALL(IW)%IIO_MIN
                WALL_JJO_H(IW)              = EXTERNAL_WALL(IW)%JJO_MIN
                WALL_KKO_H(IW)              = EXTERNAL_WALL(IW)%KKO_MIN
                WALL_IIO_MAX_H(IW)          = EXTERNAL_WALL(IW)%IIO_MAX
                WALL_JJO_MAX_H(IW)          = EXTERNAL_WALL(IW)%JJO_MAX
                WALL_KKO_MAX_H(IW)          = EXTERNAL_WALL(IW)%KKO_MAX
                EXTERNAL_WALL_AREA_RATIO_H(IW) = EXTERNAL_WALL(IW)%AREA_RATIO
            ENDDO

            WALL_SF_INDEX       = WALL_SF_INDEX_H
            WALL_TOPO_AOS       = WALL_TOPO_AOS_H
            GM%WALL_BTYPE_PREV_H = WALL_BOUNDARY_TYPE_H
            GM%WALL_SF_PREV_H = WALL_SF_INDEX_H
            WALL_HEAT_TRANS_COEF= WALL_HEAT_TRANS_COEF_H
            WALL_Q_CON_F        = WALL_Q_CON_F_H
            GM%WALL_Q_LEAK      = WALL_Q_LEAK_H
            WALL_K_G            = WALL_K_G_H
            WALL_RHO_G          = WALL_RHO_G_H
            WALL_TMP_G          = WALL_TMP_G_H
            WALL_TMP_F          = WALL_TMP_F_H
            WALL_RHO_F          = WALL_RHO_F_H
            GM%WALL_U_TAU       = 0._EB
            GM%WALL_Y_PLUS      = 1._EB
            WALL_RDN            = WALL_RDN_H
            WALL_U_NORMAL       = WALL_U_NORMAL_H
            WALL_U_NORMAL_S     = WALL_U_NORMAL_S_H
            WALL_U_NORMAL_0     = WALL_U_NORMAL_0_H
            WALL_AREA           = WALL_AREA_H
            WALL_AREA_ADJUST    = WALL_AREA_ADJUST_H
            WALL_DUNDTD         = WALL_DUNDT_H
            WALL_WORK1D         = WALL_WORK1_H
            WALL_EMISSIVITY     = WALL_EMISSIVITY_H
            WALL_Q_RAD_IN       = WALL_Q_RAD_IN_H
            WALL_Q_RAD_OUT      = WALL_Q_RAD_OUT_H
            WALL_T_IGN          = WALL_T_IGN_H
            WALL_BURN_DURATION  = WALL_BURN_DURATION_H
            GM%WALL_Q_IN_SMOOTH = WALL_Q_IN_SMOOTH_H
            GM%WALL_Q_IN_SMOOTH_INT = WALL_Q_IN_SMOOTH_INT_H
            GM%WALL_QDOTPP_INT = WALL_QDOTPP_INT_H
            DO N=1,N_TOTAL_SCALARS
                WALL_ZZ_F(:,N) = WALL_ZZ_F_H(:,N)
            ENDDO
            DO N=1,N_TRACKED_SPECIES
                WALL_RHO_D_F(:,N)              = WALL_RHO_D_F_H(:,N)
                WALL_RHO_D_DZDN_F(:,N)         = WALL_RHO_D_DZDN_F_H(:,N)
                WALL_M_DOT_G_PP_ADJUST(:,N)    = WALL_M_DOT_G_PP_ADJUST_H(:,N)
                WALL_M_DOT_G_PP_ACTUAL(:,N)    = WALL_M_DOT_G_PP_ACTUAL_H(:,N)
            ENDDO
            WALL_BOUNDARY_TYPE_PREVIOUSD = WALL_BOUNDARY_TYPE_H
            WALL_PRESSURE_ZONE  = WALL_PRESSURE_ZONE_H
            WALL_PRESSURE_BC_TYPE = WALL_PRESSURE_BC_TYPE_H
            EXTERNAL_WALL_NOMD     = EXTERNAL_WALL_NOM_H
            EXTERNAL_WALL_NICD     = EXTERNAL_WALL_NIC_H
            WALL_IIO               = WALL_IIO_H
            WALL_JJO               = WALL_JJO_H
            WALL_KKO               = WALL_KKO_H
            WALL_IIO_MAX           = WALL_IIO_MAX_H
            WALL_JJO_MAX           = WALL_JJO_MAX_H
            WALL_KKO_MAX           = WALL_KKO_MAX_H
            EXTERNAL_WALL_AREA_RATIOD = EXTERNAL_WALL_AREA_RATIO_H
            IF (N_EXTERNAL_WALL_CELLS > 0) THEN
                U_GHOSTD  = U_GHOST
                V_GHOSTD  = V_GHOST
                W_GHOSTD  = W_GHOST
                UVW_SAVED = UVW_SAVE
            ENDIF

            DEALLOCATE(WALL_TOPO_AOS_H, STAT=ISTAT)
            DEALLOCATE(WALL_BOUNDARY_TYPE_H, WALL_SF_INDEX_H, STAT=ISTAT)
            DEALLOCATE(WALL_PRESSURE_ZONE_H, WALL_PRESSURE_BC_TYPE_H, STAT=ISTAT)
            DEALLOCATE(EXTERNAL_WALL_NOM_H, EXTERNAL_WALL_NIC_H, WALL_IIO_H, WALL_JJO_H, WALL_KKO_H, STAT=ISTAT)
            DEALLOCATE(WALL_IIO_MAX_H, WALL_JJO_MAX_H, WALL_KKO_MAX_H, EXTERNAL_WALL_AREA_RATIO_H, STAT=ISTAT)
            DEALLOCATE(WALL_HEAT_TRANS_COEF_H, WALL_Q_CON_F_H, WALL_Q_LEAK_H, WALL_K_G_H, STAT=ISTAT)
            DEALLOCATE(WALL_RHO_G_H, WALL_TMP_G_H, WALL_TMP_F_H, WALL_RHO_F_H, STAT=ISTAT)
            DEALLOCATE(WALL_RDN_H, WALL_U_NORMAL_H, WALL_U_NORMAL_S_H, WALL_U_NORMAL_0_H, STAT=ISTAT)
            DEALLOCATE(WALL_AREA_H, WALL_AREA_ADJUST_H, WALL_DUNDT_H, WALL_WORK1_H, STAT=ISTAT)
            DEALLOCATE(WALL_EMISSIVITY_H, WALL_Q_RAD_IN_H, WALL_Q_RAD_OUT_H, STAT=ISTAT)
            DEALLOCATE(WALL_T_IGN_H,WALL_BURN_DURATION_H,WALL_Q_IN_SMOOTH_H,WALL_Q_IN_SMOOTH_INT_H,WALL_QDOTPP_INT_H,STAT=ISTAT)
            DEALLOCATE(WALL_ZZ_F_H, WALL_RHO_D_F_H, WALL_RHO_D_DZDN_F_H, STAT=ISTAT)
            DEALLOCATE(WALL_M_DOT_G_PP_ADJUST_H, WALL_M_DOT_G_PP_ACTUAL_H, STAT=ISTAT)

            !--------------------------------------------------------------------
            ! Stage 4b: wall time-ramp staging
            !--------------------------------------------------------------------
            ALLOCATE(RAMP_NPOINTS_H(0:RAMP_UB))
            ALLOCATE(RAMP_OFFSET_H(0:RAMP_UB))
            ALLOCATE(RAMP_T_MIN_H(0:RAMP_UB))
            ALLOCATE(RAMP_SPAN_H(0:RAMP_UB))
            ALLOCATE(RAMP_RDT_H(0:RAMP_UB))
            ALLOCATE(RAMP_INTERP_H(1:MAX(1,RAMP_DATA_TOTAL)))
            RAMP_NPOINTS_H = 0
            RAMP_OFFSET_H = 1
            RAMP_T_MIN_H = 0._EB
            RAMP_SPAN_H = 0._EB
            RAMP_RDT_H = 0._EB
            RAMP_INTERP_H = 1._EB
            RAMP_OFFSET = 1
            IF (RAMP_UB > 0) THEN
                DO NR=1,RAMP_UB
                    IF (.NOT.ALLOCATED(RAMPS(NR)%INTERPOLATED_DATA)) CYCLE
                    RAMP_NPOINTS_H(NR) = UBOUND(RAMPS(NR)%INTERPOLATED_DATA,1)
                    RAMP_OFFSET_H(NR) = RAMP_OFFSET
                    RAMP_T_MIN_H(NR) = RAMPS(NR)%T_MIN
                    RAMP_SPAN_H(NR) = RAMPS(NR)%SPAN
                    RAMP_RDT_H(NR) = RAMPS(NR)%RDT
                    DO N=0,RAMP_NPOINTS_H(NR)
                        RAMP_INTERP_H(RAMP_OFFSET+N) = RAMPS(NR)%INTERPOLATED_DATA(N)
                    ENDDO
                    RAMP_OFFSET = RAMP_OFFSET + RAMP_NPOINTS_H(NR) + 1
                ENDDO
            ENDIF
            RAMP_NPOINTS_D = RAMP_NPOINTS_H
            RAMP_OFFSET_D = RAMP_OFFSET_H
            RAMP_T_MIN_D = RAMP_T_MIN_H
            RAMP_SPAN_D = RAMP_SPAN_H
            RAMP_RDT_D = RAMP_RDT_H
            RAMP_INTERP_D = RAMP_INTERP_H
            DEALLOCATE(RAMP_NPOINTS_H,RAMP_OFFSET_H,RAMP_T_MIN_H,RAMP_SPAN_H,RAMP_RDT_H,RAMP_INTERP_H,STAT=ISTAT)

            !--------------------------------------------------------------------
            ! Stage 5: EDGE staging, after CELL_WALL_INDEX_H is available
            !--------------------------------------------------------------------
            ALLOCATE(EDGE_I_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_J_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_K_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_AXIS_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_CELL_INDEX_MM_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_CELL_INDEX_PM_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_CELL_INDEX_MP_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_CELL_INDEX_PP_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_NOM_1_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_NOM_2_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_IIO_1_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_JJO_1_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_KKO_1_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_IIO_2_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_JJO_2_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_KKO_2_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_INTERP_1_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_INTERP_2_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_EXTERNAL_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_OMEGA_H(GPU_EDGE_LB:GPU_EDGE_UB,-2:2))
            ALLOCATE(EDGE_TAU_H(GPU_EDGE_LB:GPU_EDGE_UB,-2:2))
            ALLOCATE(EDGE_AXIS1_LIST_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_AXIS2_LIST_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_AXIS3_LIST_H(GPU_EDGE_LB:GPU_EDGE_UB))
            ALLOCATE(EDGE_SIDE_ISGN_H(GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_IOR_H (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_IS2_H (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_ICD_H (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_IWM_H (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_IWMI_H(GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_IWP_H (GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            ALLOCATE(EDGE_SIDE_IWPI_H(GPU_EDGE_LB:GPU_EDGE_UB,1:4))
            EDGE_SIDE_ISGN_H = 0
            EDGE_SIDE_IOR_H  = 0
            EDGE_SIDE_IS2_H  = 0
            EDGE_SIDE_ICD_H  = 0
            EDGE_SIDE_IWM_H  = 0
            EDGE_SIDE_IWMI_H = 0
            EDGE_SIDE_IWP_H  = 0
            EDGE_SIDE_IWPI_H = 0

            N_EDGE_AXIS1 = 0
            N_EDGE_AXIS2 = 0
            N_EDGE_AXIS3 = 0

            DO IW = GPU_EDGE_LB, GPU_EDGE_UB
                EDGE_I_H(IW) = EDGE(IW)%I
                EDGE_J_H(IW) = EDGE(IW)%J
                EDGE_K_H(IW) = EDGE(IW)%K
                EDGE_AXIS_H(IW) = EDGE(IW)%AXIS

                EDGE_CELL_INDEX_MM_H(IW) = EDGE(IW)%CELL_INDEX_MM
                EDGE_CELL_INDEX_PM_H(IW) = EDGE(IW)%CELL_INDEX_PM
                EDGE_CELL_INDEX_MP_H(IW) = EDGE(IW)%CELL_INDEX_MP
                EDGE_CELL_INDEX_PP_H(IW) = EDGE(IW)%CELL_INDEX_PP

                EDGE_NOM_1_H(IW) = EDGE(IW)%NOM_1
                EDGE_NOM_2_H(IW) = EDGE(IW)%NOM_2
                EDGE_IIO_1_H(IW) = EDGE(IW)%IIO_1
                EDGE_JJO_1_H(IW) = EDGE(IW)%JJO_1
                EDGE_KKO_1_H(IW) = EDGE(IW)%KKO_1
                EDGE_IIO_2_H(IW) = EDGE(IW)%IIO_2
                EDGE_JJO_2_H(IW) = EDGE(IW)%JJO_2
                EDGE_KKO_2_H(IW) = EDGE(IW)%KKO_2
                EDGE_INTERP_1_H(IW) = EDGE(IW)%EDGE_INTERPOLATION_FACTOR(1)
                EDGE_INTERP_2_H(IW) = EDGE(IW)%EDGE_INTERPOLATION_FACTOR(2)

                EDGE_EXTERNAL_H(IW) = EDGE(IW)%EXTERNAL
                EDGE_OMEGA_H(IW,:) = EDGE(IW)%OMEGA(:)
                EDGE_TAU_H(IW,:) = EDGE(IW)%TAU(:)

                IF (IW > EDGE_COUNT(NM)) CYCLE

                SELECT CASE(EDGE_AXIS_H(IW))
                CASE(1)
                    N_EDGE_AXIS1 = N_EDGE_AXIS1 + 1
                    EDGE_AXIS1_LIST_H(N_EDGE_AXIS1) = IW
                CASE(2)
                    N_EDGE_AXIS2 = N_EDGE_AXIS2 + 1
                    EDGE_AXIS2_LIST_H(N_EDGE_AXIS2) = IW
                CASE(3)
                    N_EDGE_AXIS3 = N_EDGE_AXIS3 + 1
                    EDGE_AXIS3_LIST_H(N_EDGE_AXIS3) = IW
                CASE DEFAULT
                    CYCLE
                END SELECT

                IEC_TMP = EDGE_AXIS_H(IW)
                SIDE_TMP = 0
                DO ISGN_TMP = -1, 1, 2
                    DO IS_TMP = 1, 3
                        IF (IS_TMP == IEC_TMP) CYCLE
                        SIDE_TMP = SIDE_TMP + 1
                        IOR_TMP = ISGN_TMP*IS_TMP
                        IS2_TMP = 6 - IEC_TMP - IS_TMP
                        ICD_TMP = MOD(IS_TMP - IEC_TMP + 2, 3) + 1

                        EDGE_SIDE_ISGN_H(IW,SIDE_TMP) = ISGN_TMP
                        EDGE_SIDE_IOR_H (IW,SIDE_TMP) = IOR_TMP
                        EDGE_SIDE_IS2_H (IW,SIDE_TMP) = IS2_TMP
                        EDGE_SIDE_ICD_H (IW,SIDE_TMP) = ICD_TMP

                        IF (IOR_TMP < 0) THEN
                            EDGE_SIDE_IWM_H (IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_MM_H(IW),-IOR_TMP)
                            EDGE_SIDE_IWMI_H(IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_MM_H(IW), IS2_TMP)
                            IF (ICD_TMP == 1) THEN
                                EDGE_SIDE_IWP_H (IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_MP_H(IW),-IOR_TMP)
                                EDGE_SIDE_IWPI_H(IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_MP_H(IW),-IS2_TMP)
                            ELSE
                                EDGE_SIDE_IWP_H (IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_PM_H(IW),-IOR_TMP)
                                EDGE_SIDE_IWPI_H(IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_PM_H(IW),-IS2_TMP)
                            ENDIF
                        ELSE
                            IF (ICD_TMP == 1) THEN
                                EDGE_SIDE_IWM_H (IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_PM_H(IW),-IOR_TMP)
                                EDGE_SIDE_IWMI_H(IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_PM_H(IW), IS2_TMP)
                            ELSE
                                EDGE_SIDE_IWM_H (IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_MP_H(IW),-IOR_TMP)
                                EDGE_SIDE_IWMI_H(IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_MP_H(IW), IS2_TMP)
                            ENDIF
                            EDGE_SIDE_IWP_H (IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_PP_H(IW),-IOR_TMP)
                            EDGE_SIDE_IWPI_H(IW,SIDE_TMP) = CELL_WALL_INDEX_H(EDGE_CELL_INDEX_PP_H(IW),-IS2_TMP)
                        ENDIF
                    ENDDO
                ENDDO

            ENDDO

            EDGE_I = EDGE_I_H
            EDGE_J = EDGE_J_H
            EDGE_K = EDGE_K_H
            EDGE_AXIS = EDGE_AXIS_H
            EDGE_CELL_INDEX_MM = EDGE_CELL_INDEX_MM_H
            EDGE_CELL_INDEX_PM = EDGE_CELL_INDEX_PM_H
            EDGE_CELL_INDEX_MP = EDGE_CELL_INDEX_MP_H
            EDGE_CELL_INDEX_PP = EDGE_CELL_INDEX_PP_H
            EDGE_NOM_1 = EDGE_NOM_1_H
            EDGE_NOM_2 = EDGE_NOM_2_H
            EDGE_IIO_1 = EDGE_IIO_1_H
            EDGE_JJO_1 = EDGE_JJO_1_H
            EDGE_KKO_1 = EDGE_KKO_1_H
            EDGE_IIO_2 = EDGE_IIO_2_H
            EDGE_JJO_2 = EDGE_JJO_2_H
            EDGE_KKO_2 = EDGE_KKO_2_H
            EDGE_INTERP_1 = EDGE_INTERP_1_H
            EDGE_INTERP_2 = EDGE_INTERP_2_H
            EDGE_GHOST_1 = 0._EB
            EDGE_GHOST_2 = 0._EB
            EDGE_EXTERNAL      = EDGE_EXTERNAL_H
            GM%EDGE_U_AVG = -1.E6_EB
            GM%EDGE_V_AVG = -1.E6_EB
            GM%EDGE_W_AVG = -1.E6_EB
            DO SIDE_TMP=-2,2
                EDGE_OMEGA(:,SIDE_TMP) = EDGE_OMEGA_H(:,SIDE_TMP)
                EDGE_TAU(:,SIDE_TMP)   = EDGE_TAU_H(:,SIDE_TMP)
            ENDDO

            DEALLOCATE(EDGE_I_H, EDGE_J_H, EDGE_K_H, EDGE_AXIS_H, STAT=ISTAT)
            DEALLOCATE(EDGE_CELL_INDEX_MM_H, EDGE_CELL_INDEX_PM_H, STAT=ISTAT)
            DEALLOCATE(EDGE_CELL_INDEX_MP_H, EDGE_CELL_INDEX_PP_H, STAT=ISTAT)
            DEALLOCATE(EDGE_NOM_1_H, EDGE_NOM_2_H, STAT=ISTAT)
            DEALLOCATE(EDGE_IIO_1_H, EDGE_JJO_1_H, EDGE_KKO_1_H, STAT=ISTAT)
            DEALLOCATE(EDGE_IIO_2_H, EDGE_JJO_2_H, EDGE_KKO_2_H, STAT=ISTAT)
            DEALLOCATE(EDGE_INTERP_1_H, EDGE_INTERP_2_H, EDGE_EXTERNAL_H, STAT=ISTAT)
            DEALLOCATE(EDGE_TAU_H, EDGE_OMEGA_H, STAT=ISTAT)

            ! Startup GPU allocation log removed for normal runs.

            !--------------------------------------------------------------------
            ! Stage 6: persistent field and table device arrays
            !--------------------------------------------------------------------
            ALLOCATE(GM%ZZD(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%ZZSD(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%FXD(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%FYD(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%FZD(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%SWORK1D(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%SWORK2D(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%SWORK3D(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%SWORK4D(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%DEL_RHO_D_DEL_ZD(0:IBP1,0:JBP1,0:KBP1,N_TOTAL_SCALARS))
            ALLOCATE(GM%M_DOT_PPPD(0:IBP1,0:JBP1,0:KBP1,N_TRACKED_SPECIES))

            ALLOCATE(GM%UD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%VD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WD(0:IBP1,0:JBP1,0:KBP1))

            ALLOCATE(GM%USD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%VSD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WSD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%DS_D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%D_D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%FVXD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%FVYD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%FVZD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%FVX_BD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%FVY_BD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%FVZ_BD(0:IBP1,0:JBP1,0:KBP1))

            ALLOCATE(GM%DDDTD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%HD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%HSD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%PRHSD(IBP1,JBP1,KBP1))
            ALLOCATE(GM%BXSD(LBOUND(BXS,1):UBOUND(BXS,1),LBOUND(BXS,2):UBOUND(BXS,2)))
            ALLOCATE(GM%BXFD(LBOUND(BXF,1):UBOUND(BXF,1),LBOUND(BXF,2):UBOUND(BXF,2)))
            ALLOCATE(GM%BYSD(LBOUND(BYS,1):UBOUND(BYS,1),LBOUND(BYS,2):UBOUND(BYS,2)))
            ALLOCATE(GM%BYFD(LBOUND(BYF,1):UBOUND(BYF,1),LBOUND(BYF,2):UBOUND(BYF,2)))
            ALLOCATE(GM%BZSD(LBOUND(BZS,1):UBOUND(BZS,1),LBOUND(BZS,2):UBOUND(BZS,2)))
            ALLOCATE(GM%BZFD(LBOUND(BZF,1):UBOUND(BZF,1),LBOUND(BZF,2):UBOUND(BZF,2)))

            ALLOCATE(GM%RHOD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%RHOSD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%RSUMD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%QD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%QRD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%D_SOURCED(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%CHI_RD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%MIX_TIMED(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%D_Z_MAXD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%MUD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%MU_DNSD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%KRESD(0:IBP1,0:JBP1,0:KBP1))

            ALLOCATE(GM%TMPD(0:IBP1,0:JBP1,0:KBP1))

            IF (.NOT.ALLOCATED(MU_RSQMW_ZD)) ALLOCATE(MU_RSQMW_ZD(0:I_MAX_TEMP,N_TOTAL_SCALARS))
            IF (.NOT.ALLOCATED(K_RSQMW_ZD)) ALLOCATE(K_RSQMW_ZD(0:I_MAX_TEMP,N_TOTAL_SCALARS))
            IF (.NOT.ALLOCATED(CP_ZD)) ALLOCATE(CP_ZD(0:I_MAX_TEMP,N_TOTAL_SCALARS))
            IF (.NOT.ALLOCATED(CPBAR_ZD)) THEN
                ALLOCATE(CPBAR_ZD(0:I_MAX_TEMP,N_TOTAL_SCALARS))
                CPBAR_ZD = CPBAR_Z
            ENDIF
            IF (.NOT.ALLOCATED(H_SENS_ZD)) ALLOCATE(H_SENS_ZD(0:I_MAX_TEMP,N_TOTAL_SCALARS))
            IF (.NOT.ALLOCATED(D_Z_TABLED)) ALLOCATE(D_Z_TABLED(0:I_MAX_TEMP,N_TOTAL_SCALARS))
            IF (.NOT.ALLOCATED(SPECIES_Z2YD)) ALLOCATE(SPECIES_Z2YD(1:N_SPECIES,1:N_TRACKED_SPECIES))

            IF (.NOT.ALLOCATED(RSQ_MW_ZD)) ALLOCATE(RSQ_MW_ZD(N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(MWR_ZD)) ALLOCATE(MWR_ZD(N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(SPECIES_ZZ0D)) ALLOCATE(SPECIES_ZZ0D(N_TRACKED_SPECIES))
            IF (.NOT.ALLOCATED(SPECIES_RCOND)) ALLOCATE(SPECIES_RCOND(N_TRACKED_SPECIES))

            ALLOCATE(GM%IWORK1D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK1D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK2D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK3D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK4D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK5D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK6D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK7D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK8D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK9D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK10D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK11D(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%WORK12D(0:IBP1,0:JBP1,0:KBP1))

            ALLOCATE(GM%PBAR_SD(0:KBP1,0:N_ZONE))
            ALLOCATE(GM%PBARD(0:KBP1,0:N_ZONE))

            CALL INITIALIZE_GPU_OMESHES(NM)
            CALL INITIALIZE_GPU_HT1D(NM)
            CALL CHECK_GPU_BURN_AWAY_HT1D(NM)
            CALL INITIALIZE_GPU_BURN_AWAY(NM)

            ALLOCATE(GM%CELL_INDEXD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%PRESSURE_ZONED(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%D_PBAR_DTD(0:N_ZONE))
            ALLOCATE(GM%D_PBAR_DT_SD(0:N_ZONE))

            IF (.NOT.ALLOCATED(K3DTD)) ALLOCATE(K3DTD(-1:1,-1:1,-1:1))
            ALLOCATE(GM%LES_FILTER_WIDTHD(0:IBP1,0:JBP1,0:KBP1))
            ALLOCATE(GM%RDXND(0:IBAR))
            ALLOCATE(GM%RDYND(0:JBAR))
            ALLOCATE(GM%RDZND(0:KBAR))
            ALLOCATE(GM%DXD(0:IBP1))
            ALLOCATE(GM%DYD(0:JBP1))
            ALLOCATE(GM%DZD(0:KBP1))
            ALLOCATE(GM%XCD(0:IBP1),GM%YCD(0:JBP1),GM%ZCD(0:KBP1))
            GM%XCD = XC
            GM%YCD = YC
            GM%ZCD = ZC
            ALLOCATE(GM%HXD(0:IBP1))
            ALLOCATE(GM%HYD(0:JBP1))
            ALLOCATE(GM%HZD(0:KBP1))
            ALLOCATE(GM%RDXD(0:IBP1))
            ALLOCATE(GM%RDYD(0:JBP1))
            ALLOCATE(GM%RDZD(0:KBP1))
            ALLOCATE(GM%RD(0:IBAR))
            ALLOCATE(GM%RRND(0:IBP1))
            ALLOCATE(GM%TMP_0D(0:KBP1))
            ALLOCATE(GM%RHO_0D(0:KBP1))
            ALLOCATE(GM%P_0D(0:KBP1))
            GM%P_0D = P_0
            ALLOCATE(GM%U_WINDD(0:KBP1),GM%V_WINDD(0:KBP1),GM%W_WINDD(0:KBP1))
            GM%U_WINDD = U_WIND
            GM%V_WINDD = V_WIND
            GM%W_WINDD = W_WIND
            ALLOCATE(GM%GXD(0:IBP1))
            ALLOCATE(GM%GYD(0:IBP1))
            ALLOCATE(GM%GZD(0:IBP1))

            ALLOCATE(GM%EDGE_AXIS1_LIST(1:MAX(1,N_EDGE_AXIS1)))
            ALLOCATE(GM%EDGE_AXIS2_LIST(1:MAX(1,N_EDGE_AXIS2)))
            ALLOCATE(GM%EDGE_AXIS3_LIST(1:MAX(1,N_EDGE_AXIS3)))
            CALL POINT_GPU_MESHES(NM)

            ! Initial CPU-to-GPU state transfer.
            GXD = GVEC(1)
            GYD = GVEC(2)
            GZD = GVEC(3)
            DO N=LBOUND(PBAR,2),UBOUND(PBAR,2)
                PBARD(:,N)   = PBAR(:,N)
                PBAR_SD(:,N) = PBAR_S(:,N)
            ENDDO
            D_PBAR_DTD = D_PBAR_DT
            D_PBAR_DT_SD = D_PBAR_DT_S
            R0D = R0
            TMP_0D = TMP_0
            RHO_0D = RHO_0
            MWR_ZD = MWR_Z
            SPECIES_ZZ0D = SPECIES_ZZ0_H
            SPECIES_RCOND = SPECIES_RCON_H
            RSQ_MW_ZD = RSQ_MW_Z
            DO N=LBOUND(CP_Z,2),UBOUND(CP_Z,2)
                CP_ZD(:,N) = CP_Z(:,N)
            ENDDO
            DO N=LBOUND(D_Z,2),UBOUND(D_Z,2)
                D_Z_TABLED(:,N) = D_Z(:,N)
            ENDDO
            DO N=LBOUND(MU_RSQMW_Z,2),UBOUND(MU_RSQMW_Z,2)
                MU_RSQMW_ZD(:,N) = MU_RSQMW_Z(:,N)
            ENDDO
            DO N=LBOUND(K_RSQMW_Z,2),UBOUND(K_RSQMW_Z,2)
                K_RSQMW_ZD(:,N) = K_RSQMW_Z(:,N)
            ENDDO
            DO N=LBOUND(H_SENS_Z,2),UBOUND(H_SENS_Z,2)
                H_SENS_ZD(:,N) = H_SENS_Z(:,N)
            ENDDO
            DO N=1,N_TRACKED_SPECIES
                SPECIES_Z2YD(:,N) = Z2Y(:,N)
            ENDDO

            ! Persistent reduction workspaces for per-step HRR and mass output.
            N_CELL_BLOCKS = MAX(1,(IBAR*JBAR*KBAR+GPU_DUMP_REDUCTION_BLOCK-1)/GPU_DUMP_REDUCTION_BLOCK)
            N_WALL_BLOCKS = MAX(1,(N_EXTERNAL_WALL_CELLS+N_INTERNAL_WALL_CELLS+ &
                                   GPU_DUMP_REDUCTION_BLOCK-1)/GPU_DUMP_REDUCTION_BLOCK)
            ALLOCATE(GM%DUMP)
            GM%DUMP%CELL_BLOCKS = N_CELL_BLOCKS
            GM%DUMP%WALL_BLOCKS = N_WALL_BLOCKS
            ALLOCATE(GM%DUMP%HRR_PARTIAL_D(N_CELL_BLOCKS,4),GM%DUMP%HRR_RESULT_D(4),GM%DUMP%HRR_RESULT_H(4))
            ALLOCATE(GM%DUMP%WALL_PARTIAL_D(N_WALL_BLOCKS,3+N_TRACKED_SPECIES), &
                     GM%DUMP%WALL_RESULT_D(3+N_TRACKED_SPECIES),GM%DUMP%WALL_RESULT_H(3+N_TRACKED_SPECIES))
            ALLOCATE(GM%DUMP%MASS_PARTIAL_D(N_CELL_BLOCKS,1+N_SPECIES+N_TRACKED_SPECIES), &
                     GM%DUMP%MASS_RESULT_D(1+N_SPECIES+N_TRACKED_SPECIES), &
                     GM%DUMP%MASS_RESULT_H(1+N_SPECIES+N_TRACKED_SPECIES))
            ALLOCATE(GM%DUMP%DEVC_PARTIAL_D(N_CELL_BLOCKS),GM%DUMP%DEVC_RESULT_D(MAX(1,N_DEVC)), &
                     GM%DUMP%DEVC_RESULT_H(MAX(1,N_DEVC)))
            ALLOCATE(GM%DUMP%SMOKE_PACK_D(IBP1*JBP1*KBP1),GM%DUMP%SMOKE_PACK_H(IBP1*JBP1*KBP1))

            K3DTD = K3DT
            LES_FILTER_WIDTHD = LES_FILTER_WIDTH
            CELL_INDEXD = CELL_INDEX
            PRESSURE_ZONED = PRESSURE_ZONE

            RDXND = RDXN ; RDYND = RDYN ; RDZND = RDZN
            RDXD = RDX ; RDYD = RDY ; RDZD = RDZ
            RD = R ; RRND = RRN
            DXD = DX ; DYD = DY ; DZD = DZ
            HXD = HX ; HYD = HY ; HZD = HZ

            TWO_EPSILON_EBD = TWO_EPSILON_EB
            VON_KARMAN_CONSTANTD = VON_KARMAN_CONSTANT
            Y_WERNER_WENGLED     = Y_WERNER_WENGLE

            DO N=LBOUND(BXS,2),UBOUND(BXS,2)
                BXSD(:,N) = BXS(:,N)
                BXFD(:,N) = BXF(:,N)
            ENDDO
            DO N=LBOUND(BYS,2),UBOUND(BYS,2)
                BYSD(:,N) = BYS(:,N)
                BYFD(:,N) = BYF(:,N)
            ENDDO
            DO N=LBOUND(BZS,2),UBOUND(BZS,2)
                BZSD(:,N) = BZS(:,N)
                BZFD(:,N) = BZF(:,N)
            ENDDO

            IF (N_EDGE_AXIS1 > 0) EDGE_AXIS1_LIST(1:N_EDGE_AXIS1) = EDGE_AXIS1_LIST_H(1:N_EDGE_AXIS1)
            IF (N_EDGE_AXIS2 > 0) EDGE_AXIS2_LIST(1:N_EDGE_AXIS2) = EDGE_AXIS2_LIST_H(1:N_EDGE_AXIS2)
            IF (N_EDGE_AXIS3 > 0) EDGE_AXIS3_LIST(1:N_EDGE_AXIS3) = EDGE_AXIS3_LIST_H(1:N_EDGE_AXIS3)
            DO SIDE_TMP=1,4
                EDGE_SIDE_ISGN(:,SIDE_TMP) = EDGE_SIDE_ISGN_H(:,SIDE_TMP)
                EDGE_SIDE_IOR(:,SIDE_TMP)  = EDGE_SIDE_IOR_H(:,SIDE_TMP)
                EDGE_SIDE_IS2(:,SIDE_TMP)  = EDGE_SIDE_IS2_H(:,SIDE_TMP)
                EDGE_SIDE_ICD(:,SIDE_TMP)  = EDGE_SIDE_ICD_H(:,SIDE_TMP)
                EDGE_SIDE_IWM(:,SIDE_TMP)  = EDGE_SIDE_IWM_H(:,SIDE_TMP)
                EDGE_SIDE_IWMI(:,SIDE_TMP) = EDGE_SIDE_IWMI_H(:,SIDE_TMP)
                EDGE_SIDE_IWP(:,SIDE_TMP)  = EDGE_SIDE_IWP_H(:,SIDE_TMP)
                EDGE_SIDE_IWPI(:,SIDE_TMP) = EDGE_SIDE_IWPI_H(:,SIDE_TMP)
            ENDDO

            DEALLOCATE(CELL_WALL_INDEX_H, STAT=ISTAT)
            DEALLOCATE(SPECIES_ZZ0_H, SPECIES_RCON_H, STAT=ISTAT)
            DEALLOCATE(EDGE_AXIS1_LIST_H, STAT=ISTAT)
            DEALLOCATE(EDGE_AXIS2_LIST_H, STAT=ISTAT)
            DEALLOCATE(EDGE_AXIS3_LIST_H, STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_ISGN_H, STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_IOR_H,  STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_IS2_H,  STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_ICD_H,  STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_IWM_H,  STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_IWMI_H, STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_IWP_H,  STAT=ISTAT)
            DEALLOCATE(EDGE_SIDE_IWPI_H, STAT=ISTAT)

            ! Combustion-state allocation and initial transfer.
            IF (DO_COMBUSTION_GPU_ALLOC) THEN
                GPU_MAX_REACTIONS = MAX(1,N_REACTIONS)

                ALLOCATE(SPECIES_Z2Y_O2_H(1:N_TRACKED_SPECIES))
                ALLOCATE(SPECIES_H_F_H(1:N_TRACKED_SPECIES))
                ALLOCATE(REAC_NU_MW_O_MW_F_H(1:N_TRACKED_SPECIES,1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_A_PRIME_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_RHO_EXPONENT_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_HEAT_OF_COMBUSTION_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_CRITICAL_FLAME_TEMPERATURE_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_AUTO_IGNITION_TEMPERATURE_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_Y_O2_MIN_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_CHI_R_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_FUEL_SMIX_INDEX_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_AIR_SMIX_INDEX_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_PRIORITY_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_N_SMIX_R_H(1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_REACTANT_INDEX_H(1:N_TRACKED_SPECIES,1:GPU_MAX_REACTIONS))
                ALLOCATE(REAC_FAST_CHEMISTRY_H(1:GPU_MAX_REACTIONS))

                DO N = 1, N_TRACKED_SPECIES
                    SPECIES_H_F_H(N) = SPECIES_MIXTURE(N)%H_F
                ENDDO
                SPECIES_Z2Y_O2_H = 0._EB
                IF (O2_INDEX > 0) SPECIES_Z2Y_O2_H(1:N_TRACKED_SPECIES) = Z2Y(O2_INDEX,1:N_TRACKED_SPECIES)

                REAC_NU_MW_O_MW_F_H = 0._EB
                REAC_A_PRIME_H = 0._EB
                REAC_RHO_EXPONENT_H = 0._EB
                REAC_HEAT_OF_COMBUSTION_H = 0._EB
                REAC_CRITICAL_FLAME_TEMPERATURE_H = 0._EB
                REAC_AUTO_IGNITION_TEMPERATURE_H = 0._EB
                REAC_Y_O2_MIN_H = 0._EB
                REAC_CHI_R_H = 0._EB
                REAC_FUEL_SMIX_INDEX_H = -1
                REAC_AIR_SMIX_INDEX_H = -1
                REAC_PRIORITY_H = 0
                REAC_N_SMIX_R_H = 0
                REAC_REACTANT_INDEX_H = 0
                REAC_FAST_CHEMISTRY_H = .FALSE.
                DO NR = 1, N_REACTIONS
                    REAC_A_PRIME_H(NR) = REACTION(NR)%A_PRIME
                    REAC_RHO_EXPONENT_H(NR) = REACTION(NR)%RHO_EXPONENT
                    REAC_HEAT_OF_COMBUSTION_H(NR) = REACTION(NR)%HEAT_OF_COMBUSTION
                    REAC_CRITICAL_FLAME_TEMPERATURE_H(NR) = REACTION(NR)%CRITICAL_FLAME_TEMPERATURE
                    REAC_AUTO_IGNITION_TEMPERATURE_H(NR) = REACTION(NR)%AUTO_IGNITION_TEMPERATURE
                    REAC_Y_O2_MIN_H(NR) = REACTION(NR)%Y_O2_MIN
                    REAC_CHI_R_H(NR) = REACTION(NR)%CHI_R
                    REAC_FUEL_SMIX_INDEX_H(NR) = REACTION(NR)%FUEL_SMIX_INDEX
                    REAC_AIR_SMIX_INDEX_H(NR) = REACTION(NR)%AIR_SMIX_INDEX
                    REAC_PRIORITY_H(NR) = REACTION(NR)%PRIORITY
                    REAC_N_SMIX_R_H(NR) = REACTION(NR)%N_SMIX_R
                    REAC_FAST_CHEMISTRY_H(NR) = REACTION(NR)%FAST_CHEMISTRY
                    IF (ALLOCATED(REACTION(NR)%REACTANT_INDEX) .AND. REACTION(NR)%N_SMIX_R > 0) THEN
                        REAC_REACTANT_INDEX_H(1:REACTION(NR)%N_SMIX_R,NR) = REACTION(NR)%REACTANT_INDEX(1:REACTION(NR)%N_SMIX_R)
                    ENDIF
                    IF (ALLOCATED(REACTION(NR)%NU_MW_O_MW_F)) THEN
                        REAC_NU_MW_O_MW_F_H(1:N_TRACKED_SPECIES,NR) = REACTION(NR)%NU_MW_O_MW_F(1:N_TRACKED_SPECIES)
                    ENDIF
                ENDDO

                IF (.NOT.ALLOCATED(SPECIES_Z2Y_O2D)) ALLOCATE(SPECIES_Z2Y_O2D(1:N_TRACKED_SPECIES))
                IF (.NOT.ALLOCATED(SPECIES_H_FD)) ALLOCATE(SPECIES_H_FD(1:N_TRACKED_SPECIES))
                IF (.NOT.ALLOCATED(REAC_NU_MW_O_MW_FD)) ALLOCATE(REAC_NU_MW_O_MW_FD(1:N_TRACKED_SPECIES,1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_A_PRIMED)) ALLOCATE(REAC_A_PRIMED(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_RHO_EXPONENTD)) ALLOCATE(REAC_RHO_EXPONENTD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_HEAT_OF_COMBUSTIOND)) ALLOCATE(REAC_HEAT_OF_COMBUSTIOND(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_CRITICAL_FLAME_TEMPERATURED)) ALLOCATE(REAC_CRITICAL_FLAME_TEMPERATURED(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_AUTO_IGNITION_TEMPERATURED)) ALLOCATE(REAC_AUTO_IGNITION_TEMPERATURED(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_Y_O2_MIND)) ALLOCATE(REAC_Y_O2_MIND(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_CHI_RD)) ALLOCATE(REAC_CHI_RD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_FUEL_SMIX_INDEXD)) ALLOCATE(REAC_FUEL_SMIX_INDEXD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_AIR_SMIX_INDEXD)) ALLOCATE(REAC_AIR_SMIX_INDEXD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_PRIORITYD)) ALLOCATE(REAC_PRIORITYD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_N_SMIX_RD)) ALLOCATE(REAC_N_SMIX_RD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_REACTANT_INDEXD)) ALLOCATE(REAC_REACTANT_INDEXD(1:N_TRACKED_SPECIES,1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(REAC_FAST_CHEMISTRYD)) ALLOCATE(REAC_FAST_CHEMISTRYD(1:GPU_MAX_REACTIONS))
                IF (.NOT.ALLOCATED(GM%FIRE)) ALLOCATE(GM%FIRE)
                ALLOCATE(GM%FIRE%N_ACTIVE_CELLS_D(1),GM%FIRE%N_ACTIVE_CC_D(1))
                ALLOCATE(GM%FIRE%ACTIVE_CELLS_D(1:IBP1*JBP1*KBP1,1:3))
                SPECIES_Z2Y_O2D = SPECIES_Z2Y_O2_H
                SPECIES_H_FD = SPECIES_H_F_H
                DO NR=1,GPU_MAX_REACTIONS
                    REAC_NU_MW_O_MW_FD(:,NR) = REAC_NU_MW_O_MW_F_H(:,NR)
                ENDDO
                REAC_A_PRIMED = REAC_A_PRIME_H
                REAC_RHO_EXPONENTD = REAC_RHO_EXPONENT_H
                REAC_HEAT_OF_COMBUSTIOND = REAC_HEAT_OF_COMBUSTION_H
                REAC_CRITICAL_FLAME_TEMPERATURED = REAC_CRITICAL_FLAME_TEMPERATURE_H
                REAC_AUTO_IGNITION_TEMPERATURED = REAC_AUTO_IGNITION_TEMPERATURE_H
                REAC_Y_O2_MIND = REAC_Y_O2_MIN_H
                REAC_CHI_RD = REAC_CHI_R_H
                REAC_FUEL_SMIX_INDEXD = REAC_FUEL_SMIX_INDEX_H
                REAC_AIR_SMIX_INDEXD = REAC_AIR_SMIX_INDEX_H
                REAC_PRIORITYD = REAC_PRIORITY_H
                REAC_N_SMIX_RD = REAC_N_SMIX_R_H
                DO NR=1,GPU_MAX_REACTIONS
                    REAC_REACTANT_INDEXD(:,NR) = REAC_REACTANT_INDEX_H(:,NR)
                ENDDO
                REAC_FAST_CHEMISTRYD = REAC_FAST_CHEMISTRY_H
                GM%FIRE%N_ACTIVE_CELLS_D(1) = 0
                GM%FIRE%N_ACTIVE_CC_D(1) = 0
                GM%FIRE%ACTIVE_CELLS_D = -1

                DEALLOCATE(SPECIES_Z2Y_O2_H, SPECIES_H_F_H, STAT=ISTAT)
                DEALLOCATE(REAC_NU_MW_O_MW_F_H, REAC_A_PRIME_H, REAC_RHO_EXPONENT_H, REAC_HEAT_OF_COMBUSTION_H, STAT=ISTAT)
                DEALLOCATE(REAC_CRITICAL_FLAME_TEMPERATURE_H, REAC_AUTO_IGNITION_TEMPERATURE_H, STAT=ISTAT)
                DEALLOCATE(REAC_Y_O2_MIN_H, REAC_CHI_R_H, STAT=ISTAT)
                DEALLOCATE(REAC_FUEL_SMIX_INDEX_H, REAC_AIR_SMIX_INDEX_H, REAC_PRIORITY_H, STAT=ISTAT)
                DEALLOCATE(REAC_N_SMIX_R_H, REAC_REACTANT_INDEX_H, REAC_FAST_CHEMISTRY_H, STAT=ISTAT)
            ELSE
                GPU_MAX_REACTIONS = 0
            ENDIF

            ! Initial field transfer.
            DS_D = DS ; D_D = D
            USD = US ; UD = U
            VSD = VS ; VD = V
            WSD = WS ; WD = W
            RHOSD = RHOS ; RHOD = RHO
            ZZSD = ZZS ; ZZD = ZZ
            DEL_RHO_D_DEL_ZD = DEL_RHO_D_DEL_Z
            SWORK4D = DEL_RHO_D_DEL_Z
            TMPD = TMP
            RSUMD = RSUM
            QD = Q
            QRD = QR
            CHI_RD = CHI_R
            MIX_TIMED = MIX_TIME
            D_SOURCED = 0._EB
            M_DOT_PPPD = 0._EB
            IF (HAS_D_SOURCE) D_SOURCED = D_SOURCE
            IF (HAS_M_DOT_PPP) THEN
                DO N=1,N_TRACKED_SPECIES
                    M_DOT_PPPD(:,:,:,N) = M_DOT_PPP(:,:,:,N)
                ENDDO
            ENDIF
            MUD = MU
            MU_DNSD = MU_DNS
            KRESD = KRES
            HD = H
            HSD = HS
            DDDTD = DDDT
            FVXD = FVX
            FVYD = FVY
            FVZD = FVZ
            FVX_BD = FVX_B
            FVY_BD = FVY_B
            FVZ_BD = FVZ_B
            PRHSD = 0._EB

            CALL INITIALIZE_GPU_POISSON_SOLVER(NM,DX(1),DY(1),DZ(1),LBC,MBC,NBC,SAVE1)
            GM => GPU_MESHES(NM)
            GM%INITIALIZED = .TRUE.

        END SUBROUTINE INIT_GPU_VALUES

        !--------------------------------------------------------------------------
        ! CUDA stream lifecycle
        !--------------------------------------------------------------------------
        SUBROUTINE INIT_GPU_STREAM
            INTEGER :: NM

            DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
                CALL GPU_CREATE_STREAM(GPU_MESHES(NM)%STRM)
            ENDDO
        END SUBROUTINE INIT_GPU_STREAM

        SUBROUTINE RELEASE_GPU_STREAMS
            IMPLICIT NONE

            INTEGER :: NM,ISTAT

            IF (.NOT.ALLOCATED(GPU_MESHES)) RETURN
            DO NM=LOWER_MESH_INDEX,UPPER_MESH_INDEX
                GM => GPU_MESHES(NM)
                ISTAT = cudaStreamDestroy(GM%STRM)
                GM%STRM = 0
            ENDDO

        END SUBROUTINE RELEASE_GPU_STREAMS

END MODULE G_INIT
