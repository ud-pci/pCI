Module csf

    Use conf_variables
    Use determinants, Only : Rspq, Ndet
    Use formj2, Only : Plj
    Use wigner, Only : FJ3
    Use mpi_f08, Only : MPI_Win, MPI_Comm

    Implicit None

    Private

    Public :: jbasis_init, jbasis, nonequiv_conf, formh_sym, unsym, restore_det_order, idif, ccj_free, ccj_bytes_rank
    Public :: csf_leading, csf_composition

    ! Shell order of CONF.INP (nip, nq), saved by nonequiv_conf before it permutes the members of each
    ! class; restore_det_order puts it back after unsym
    Integer, Allocatable :: nip_input(:), nq_input(:)

    ! CSF coefficients of all nonequivalent configurations (C in H_CSF = C^T H C), double precision.
    ! By default one copy per node in an MPI-3 shared-memory window (ccj_allocate); with CONF_CCJ_SHARED=0
    ! every rank holds its own copy. ccj_bytes_rank is the largest per-rank share over all ranks.
    Real(dp), Pointer, Contiguous :: ccj_module(:) => Null()
    Logical                       :: ccj_shared = .False., ccj_alloc = .False.
    Type(MPI_Win)                 :: ccj_win
    Type(MPI_Comm)                :: ccj_node_comm
    Integer(Kind=int64)           :: ccj_bytes_rank = 0_int64

    ! kCSF=3: coupling labels of the CSFs of every class, kept on the master (collect_labels) for the
    ! table of leading CSFs (csf_leading). lab is the array returned by couple_csf; rep is the class
    ! representative; pos(k) is the position of subshell k of the coupling order in the shell list of a
    ! configuration (the same for all members, whose shells nonequiv_conf has aligned). csf_ntop is the
    ! number of CSFs printed per level (CONF_CSF_NTOP, default 5; 0 switches the table off).
    Type :: t_class_lab
        Integer :: rep = 0
        Integer, Allocatable :: pos(:), lab(:,:)
    End Type
    Type(t_class_lab), Allocatable :: class_lab(:)
    Integer                        :: csf_ntop = 0
    ! kCSF=3: effective L, S of the levels from csf_composition (master; comp_ls(1:2,lev)), used by pconf
    ! in place of lsj when it holds all Nlv levels. Not allocated if the composition did not run.
    Real(dp), Allocatable, Public  :: comp_ls(:,:)
    ! why comp_ls is missing (master; empty if it is there), for the message of pconf
    Character(Len=64), Public      :: comp_note = ''

    ! Spectator prescreen of compute_zzc_block (spectator_prepare): Zobrist keys of the one-electron states,
    ! shell capacities, shell occupations of the two configurations, the sorted key table of the column
    ! configuration (spec_hash, spec_perm; spec_nkey entries), the partner list of one row (spec_part) with
    ! its marker array (spec_mark), and the number of electrons moved between the configurations
    ! (spec_mode = 0, 1, 2)
    Integer(Kind=int64), Allocatable :: zob_key(:), spec_hash(:)
    Integer, Allocatable             :: spec_perm(:), spec_part(:), spec_mark(:), occ_i(:), occ_j(:), spec_cap(:)
    ! compute_zzc_block work arrays (formh_sym): rows of H C_j and of C_i for one DGEMM, partner lists
    Integer, Parameter               :: zz_nb = 128
    Real(dp), Allocatable            :: zz_a(:,:), zz_b(:,:), zz_h(:)
    Integer, Allocatable             :: zz_pj(:)
    Logical, Allocatable             :: spec_shell(:)
    Integer                          :: spec_mode = 0, spec_nkey = 0

Contains

    Subroutine jbasis(nconf,ncsf,nccj,max_ndcs,mype,npes)
        Use mpi_f08
        Use str_fmt, Only : startTimer, stopTimer, FormattedMemSize
        Use env_var, Only : GetEnvLogical
        Implicit None

        Integer :: mype, npes, ierr
        Integer :: nconf, ncsf, max_ndcs
        Integer(Kind=int64) :: nccj
        Integer :: iconf_neq, iconf, ndi, ncsfi, ic1, i1, i2, j, nd_m, nd_m1
        Integer(Kind=int64) :: k1, k2, nblk_max
        Integer :: jp
        Logical :: progress
        Integer :: an_id, nnd, num_done, sender, iconf_neq_task, iconf_neq_rcvd, ncsfi_rcvd, ndi_rcvd
        Integer :: header(2)
        Integer, Allocatable, Dimension(:) :: idet1, idet2, first_iconf_for_neq, dispatch_order, ncsf_exp
        Integer, Parameter :: send_tag = 2001, return_tag = 2002, data_tag = 2003
        Type(MPI_STATUS) :: status
        Type(MPI_Datatype) :: mpi_type_real
        Logical :: do_check, direct, stop_run

        Real(dp), Allocatable :: vec(:,:)


        Type :: t_eigvec_buf
            Real(dp), Allocatable :: data(:)
        End Type
        Type(t_eigvec_buf), Allocatable :: eigvec_bufs(:)

        Character(Len=256) :: strfmt
        Integer(Kind=int64) :: start_time, mem_jbasis, total_work, work_done
        Character(Len=16) :: timeStr, memStr, memStr2

        If (type_real == sp) Then
            mpi_type_real = MPI_REAL
        Else
            mpi_type_real = MPI_DOUBLE_PRECISION
        End If

        If (.not. allocated(mdcs)) Allocate(mdcs(nconf))
        If (.not. allocated(ndcs)) Allocate(ndcs(nconf_neq))
        If (.not. allocated(ndc_neq)) Allocate(ndc_neq(nconf_neq))
        If (.not. allocated(iplace_cj)) Allocate(iplace_cj(nconf_neq))
        If (.not. allocated(idet1)) Allocate(idet1(Ne))
        If (.not. allocated(idet2)) Allocate(idet2(Ne))
        If (.not. Allocated(nc_neq)) Allocate(nc_neq(Nc))
        If (.not. Allocated(Ndc)) Allocate(Ndc(Nc))
        If (.not. allocated(Mdc)) Allocate(Mdc(Nc))
        If (.not. allocated(Iarr)) allocate(Iarr(Ne,Nd))
        If (.not. allocated(Nh)) Allocate(Nh(Nst))
        If (.not. allocated(Jz)) Allocate(Jz(Nst))

        ndcs = 0

        ! Pre-compute ndc_neq and the first representative iconf for each iconf_neq.
        ! All ranks have ndc/nc_neq from jbasis_init, so no MPI needed.
        ndc_neq = 0
        Allocate(first_iconf_for_neq(nconf_neq))
        first_iconf_for_neq = 0
        Do iconf = 1, nconf
            iconf_neq = nc_neq(iconf)
            If (first_iconf_for_neq(iconf_neq) == 0) Then
                first_iconf_for_neq(iconf_neq) = iconf
                ndc_neq(iconf_neq) = ndc(iconf)
            End If
        End Do

        ! kCSF=2,3: expected number of CSFs per class, Ncsf = Nd(M=J) - Nd(M=J+1),
        ! counted on master (configuration arrays Nc0, Nvc, Nip, Nq are not broadcast yet)
        Allocate(ncsf_exp(nconf_neq))
        ncsf_exp = 0
        If (kCSF >= 2) Then
            If (mype == 0) Then
                Do iconf_neq = 1, nconf_neq
                    iconf = first_iconf_for_neq(iconf_neq)
                    nd_m  = count_dets(iconf, mj)
                    nd_m1 = count_dets(iconf, mj+2)
                    If (nd_m /= ndc_neq(iconf_neq)) Then
                        Write(*,'(4X,A,I0,A,I0,A,I0)') 'ERROR: jbasis: Iconf=', iconf, ' has Ndi=', &
                            ndc_neq(iconf_neq), ' but counting gives ', nd_m
                        Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                    End If
                    ncsf_exp(iconf_neq) = nd_m - nd_m1
                End Do
            End If
            Call MPI_Bcast(ncsf_exp, nconf_neq, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        End If
        do_check = GetEnvLogical('CONF_CSF_J2_CHECK', .false.)

        ! kCSF=2,3: the number of CSFs of every class is known before solving (ncsf_exp), so the offsets
        ! and ccj_module can be set up now and the results stored in place, without per-class buffers
        ! (master peak 1x instead of 2x nccj). kCSF=1 finds the counts by diagonalization: buffers.
        direct = (kCSF >= 2)
        If (direct) Then
            ndcs(1:nconf_neq) = ncsf_exp(1:nconf_neq)
            iplace_cj(1) = 0
            Do iconf_neq = 2, nconf_neq
                iplace_cj(iconf_neq) = iplace_cj(iconf_neq-1) + Int(ndcs(iconf_neq-1), int64)*ndc_neq(iconf_neq-1)
            End Do
            nccj = iplace_cj(nconf_neq) + Int(ndcs(nconf_neq), int64)*ndc_neq(nconf_neq)
            ! one class goes in a single MPI message, whose count is a default Integer
            nblk_max = MaxVal(Int(ndcs(1:nconf_neq), int64)*ndc_neq(1:nconf_neq))
            stop_run = .false.
            If (mype == 0) Then
                Call FormattedMemSize(nccj*8_int64, memStr)
                Write(strfmt,'(A,I0,A,I0,A)') 'jbasis: CSF coefficients nccj = ', nccj, ' ('//Trim(memStr)// &
                    '), max class ', nblk_max
                Write( *,'(4X,A)') Trim(strfmt)
                Write(11,'(4X,A)') Trim(strfmt)
                If (nblk_max > Int(Huge(1), int64)) Then
                    Write(*,'(4X,A)') 'ERROR: jbasis: a class has more than 2**31-1 CSF coefficients'
                    Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                End If
                Call csf_size_guard(nconf, npes, stop_run)
            End If
            ! CONF_CSF_NCSF_MAX exceeded: every rank stops here (no MPI_ABORT: no SIGTERM tracebacks)
            Call MPI_Bcast(stop_run, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
            If (stop_run) Then
                If (mype == 0) Close(11)
                Call MPI_Finalize(ierr)
                If (mype == 0) Error Stop 1
                Stop
            End If
            If (nccj > 0) Call ccj_allocate(nccj, mype)
        End If

        If (mype == 0) Then
            Call startTimer(start_time)
            strfmt = '(/4x,"Calculating matrix J**2")'
            Write(*,strfmt)
            Write(11,strfmt)
            If (kCSF == 3) Then
                strfmt = '(4x,"CSFs: subshell states coupled with Clebsch-Gordan coefficients (kCSF=3)")'
            Else If (kCSF == 2) Then
                strfmt = '(4x,"J**2 solver: DSYEVX, lowest Ncsf+1 eigenpairs per class (kCSF=2)")'
            Else
                strfmt = '(4x,"J**2 solver: DSYEVD, full spectrum (kCSF=1)")'
            End If
            Write(*,strfmt)
            Write(11,strfmt)
            If (do_check) Write(*,'(4x,A)') 'CONF_CSF_J2_CHECK set: printing orthonormality and J**2 residual per class'
            Open(unit=18, file='CSF.LOG', status='UNKNOWN')
            strfmt = '(6x,"Iconf_neq",3x,"Iconf",4x,"Ndi",5x,"Ncsfi",5x,"Core")'
            Write(18,strfmt)
        End If

        strfmt = '(6x,i5,3x,i7,4x,i5,3(4x,i5))'
        total_work = sum(int(ndc_neq(1:nconf_neq), int64)**3)
        work_done  = 0_int64
        jp = 1
        ! progress lines only for kCSF=1,2 (the J**2 diagonalizations); kCSF=3 takes seconds
        progress = kCSF < 3

        ! Sort dispatch order by descending ndc_neq so the costliest tasks go out first
        Allocate(dispatch_order(nconf_neq))
        Do i1 = 1, nconf_neq
            dispatch_order(i1) = i1
        End Do
        Do i1 = 2, nconf_neq
            j = dispatch_order(i1)
            ndi = ndc_neq(j)
            i2 = i1 - 1
            Do While (i2 >= 1)
                If (ndc_neq(dispatch_order(i2)) < ndi) Then
                    dispatch_order(i2+1) = dispatch_order(i2)
                    i2 = i2 - 1
                Else
                    Exit
                End If
            End Do
            dispatch_order(i2+1) = j
        End Do

        ! Report estimated memory requirements before dispatch
        ! (kCSF=3 builds no ndi x ndi matrix, and its cost is not ~ndi**3)
        If (mype == 0 .and. kCSF < 3) Then
            ! Worker peak memory: ndi_max x ndi_max matrix (zz)
            mem_jbasis = int(maxval(ndc_neq(1:nconf_neq)), int64)**2 * 8_int64
            Call FormattedMemSize(mem_jbasis, memStr)
            Write(*,'(4X,A,A)') 'jbasis: estimated peak memory per core (zz): ', Trim(memStr)
            Write(11,'(4X,A,A)') 'jbasis: estimated peak memory per core (zz): ', Trim(memStr)
            If (npes > 1 .and. total_work > 0_int64) Then
                ndi = ndc_neq(dispatch_order(1))
                mem_jbasis = int(ndi, int64)**3
                If (mem_jbasis * int(npes-1, int64) > total_work) Then
                    i1 = int(mem_jbasis * 100_int64 / total_work)
                    Write(*,'(4X,A,I0,A,I0,A,I0,A)') &
                        'WARNING: iconf_neq=', dispatch_order(1), ' (ndi=', ndi, &
                        ') accounts for ', i1, '% of work — one core will bottleneck'
                End If
            End If
        End If

        If (npes == 1) Then
            Allocate(eigvec_bufs(nconf_neq))
            Do i1 = 1, nconf_neq
                iconf_neq = dispatch_order(i1)
                iconf = first_iconf_for_neq(iconf_neq)
                ndi   = ndc_neq(iconf_neq)
                Call solve_j2(iconf_neq, iconf, ndi, ncsf_exp(iconf_neq), idet1, idet2, mype, do_check, ncsfi, vec)
                If (direct) Then
                    If (ncsfi > 0) ccj_module(iplace_cj(iconf_neq)+1:iplace_cj(iconf_neq)+ndi*ncsfi) = &
                                   Reshape(vec, [ndi*ncsfi])
                Else
                    ndcs(iconf_neq) = ncsfi
                    If (ncsfi > 0) Then
                        Allocate(eigvec_bufs(iconf_neq)%data(ndi * ncsfi))
                        eigvec_bufs(iconf_neq)%data = Reshape(vec, [ndi*ncsfi])
                    End If
                End If
                Deallocate(vec)
                Write(18,strfmt) iconf_neq, iconf, ndi, ncsfi, mype
                work_done = work_done + int(ndi, int64)**3
                Do While (progress .and. work_done * 10 >= jp * total_work .and. jp < 10)
                    Call stopTimer(start_time, timeStr)
                    Write(*,'(2X,A,1X,I3,A)') 'J**2 calculation:', jp*10, '% done in '//trim(timeStr)
                    jp = jp + 1
                End Do
            End Do
            Call stopTimer(start_time, timeStr)
            If (progress) Write(*,'(2X,A,1X,I3,A)') 'J**2 calculation:', 100, '% done in '//trim(timeStr)
            Close(unit=18)
        Else
            If (mype == 0) Then
                Allocate(eigvec_bufs(nconf_neq))
                nnd = 1
                num_done = 0
                Do an_id = 1, npes-1
                    If (nnd <= nconf_neq) Then
                        Call MPI_SEND(dispatch_order(nnd), 1, MPI_INTEGER, an_id, send_tag, MPI_COMM_WORLD, ierr)
                        nnd = nnd + 1
                    Else
                        Call MPI_SEND(-1, 1, MPI_INTEGER, an_id, send_tag, MPI_COMM_WORLD, ierr)
                        num_done = num_done + 1
                    End If
                End Do
                Do While (num_done < npes-1)
                    Call MPI_RECV(header, 2, MPI_INTEGER, MPI_ANY_SOURCE, return_tag, MPI_COMM_WORLD, status, ierr)
                    sender         = status%MPI_SOURCE
                    iconf_neq_rcvd = header(1)
                    ncsfi_rcvd     = header(2)
                    ndi_rcvd = ndc_neq(iconf_neq_rcvd)
                    If (direct) Then
                        If (ncsfi_rcvd /= ndcs(iconf_neq_rcvd)) Then
                            Write(*,'(4X,A,I0,A,I0,A,I0)') 'ERROR: jbasis: class ', iconf_neq_rcvd, ' returned ', &
                                ncsfi_rcvd, ' CSFs, expected ', ndcs(iconf_neq_rcvd)
                            Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                        End If
                        If (ncsfi_rcvd > 0) Then
                            k1 = iplace_cj(iconf_neq_rcvd) + 1
                            Call MPI_RECV(ccj_module(k1:k1+ndi_rcvd*ncsfi_rcvd-1), ndi_rcvd * ncsfi_rcvd, &
                                          MPI_DOUBLE_PRECISION, sender, data_tag, MPI_COMM_WORLD, status, ierr)
                        End If
                    Else
                        ndcs(iconf_neq_rcvd) = ncsfi_rcvd
                        If (Int(ndi_rcvd, int64)*ncsfi_rcvd > Int(Huge(1), int64)) Then
                            Write(*,'(4X,A,I0,A)') 'ERROR: jbasis: class ', iconf_neq_rcvd, &
                                ' has more than 2**31-1 CSF coefficients'
                            Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                        End If
                        If (ncsfi_rcvd > 0) Then
                            Allocate(eigvec_bufs(iconf_neq_rcvd)%data(ndi_rcvd * ncsfi_rcvd))
                            Call MPI_RECV(eigvec_bufs(iconf_neq_rcvd)%data, ndi_rcvd * ncsfi_rcvd, &
                                          MPI_DOUBLE_PRECISION, sender, data_tag, MPI_COMM_WORLD, status, ierr)
                        End If
                    End If
                    Write(18,strfmt) iconf_neq_rcvd, first_iconf_for_neq(iconf_neq_rcvd), ndi_rcvd, ncsfi_rcvd, sender
                    work_done = work_done + int(ndi_rcvd, int64)**3
                    Do While (progress .and. work_done * 10 >= jp * total_work .and. jp < 10)
                        Call stopTimer(start_time, timeStr)
                        Write(*,'(2X,A,1X,I3,A)') 'J**2 calculation:', jp*10, '% done in '//trim(timeStr)
                        jp = jp + 1
                    End Do
                    If (nnd <= nconf_neq) Then
                        Call MPI_SEND(dispatch_order(nnd), 1, MPI_INTEGER, sender, send_tag, MPI_COMM_WORLD, ierr)
                        nnd = nnd + 1
                    Else
                        Call MPI_SEND(-1, 1, MPI_INTEGER, sender, send_tag, MPI_COMM_WORLD, ierr)
                        num_done = num_done + 1
                    End If
                End Do
                Call stopTimer(start_time, timeStr)
                If (progress) Write(*,'(2X,A,1X,I3,A)') 'J**2 calculation:', 100, '% done in '//trim(timeStr)
                Close(unit=18)
            Else
                Do
                    Call MPI_RECV(iconf_neq_task, 1, MPI_INTEGER, 0, MPI_ANY_TAG, MPI_COMM_WORLD, status, ierr)
                    If (iconf_neq_task == -1) Exit
                    iconf = first_iconf_for_neq(iconf_neq_task)
                    ndi   = ndc_neq(iconf_neq_task)
                    Call solve_j2(iconf_neq_task, iconf, ndi, ncsf_exp(iconf_neq_task), idet1, idet2, mype, &
                                  do_check, ncsfi, vec)
                    header(1) = iconf_neq_task
                    header(2) = ncsfi
                    Call MPI_SEND(header, 2, MPI_INTEGER, 0, return_tag, MPI_COMM_WORLD, ierr)
                    If (ncsfi > 0) Then
                        Call MPI_SEND(vec, ndi*ncsfi, MPI_DOUBLE_PRECISION, 0, data_tag, MPI_COMM_WORLD, ierr)
                    End If
                    Deallocate(vec)
                End Do
            End If
        End If

        Deallocate(dispatch_order)

        ! kCSF=3: coupling labels of the CSFs, for the table of leading CSFs (csf_leading)
        If (mype == 0 .and. kCSF == 3) Call collect_labels(first_iconf_for_neq, ncsf_exp)

        ! Broadcast ndcs from master to all ranks
        Call MPI_Bcast(ndcs, nconf_neq, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

        nccj = 0
        Do iconf_neq = 1, nconf_neq
            nccj = nccj + Int(ndcs(iconf_neq), int64) * ndc_neq(iconf_neq)
        End Do

        ! All ranks: allocate ccj_module (shared window per node, or a private copy per rank);
        ! for kCSF=2,3 this was done before solving
        If (.not. direct .and. nccj > 0) Call ccj_allocate(nccj, mype)

        If (mype == 0) Then
            ! Master peak: for kCSF=1 eigvec_bufs and ccj_module coexist briefly during assembly
            mem_jbasis = int(nccj, int64) * 8_int64
            If (.not. direct) mem_jbasis = 2_int64 * mem_jbasis
            Call FormattedMemSize(mem_jbasis, memStr)
            Write(*,'(4X,A,A)') 'jbasis: master peak memory during ccj assembly: ', Trim(memStr)
            Write(11,'(4X,A,A)') 'jbasis: master peak memory during ccj assembly: ', Trim(memStr)
            mem_jbasis = int(nccj, int64) * 8_int64
            Call FormattedMemSize(mem_jbasis, memStr)
            Call FormattedMemSize(ccj_bytes_rank, memStr2)
            If (ccj_shared) Then
                strfmt = 'jbasis: ccj_module '//Trim(memStr)//', one copy per node (shared memory); '// &
                         'largest share per rank '//Trim(memStr2)
            Else
                strfmt = 'jbasis: ccj_module memory per core: '//Trim(memStr)//' (CONF_CCJ_SHARED=0: a copy on every rank)'
            End If
            Write( *,'(4X,A)') Trim(strfmt)
            Write(11,'(4X,A)') Trim(strfmt)
        End If

        iplace_cj(1) = 0
        Do iconf_neq = 2, nconf_neq
            ic1 = iconf_neq-1
            iplace_cj(iconf_neq) = iplace_cj(ic1) + Int(ndcs(ic1), int64)*ndc_neq(ic1)
        End Do

        ! kCSF=1: master assembles ccj_module from eigvec_bufs; then ccj_module is copied to all nodes/ranks
        If (mype == 0 .and. nccj > 0 .and. .not. direct) Then
            Do iconf_neq = 1, nconf_neq
                ncsfi = ndcs(iconf_neq)
                If (ncsfi > 0) Then
                    ndi = ndc_neq(iconf_neq)
                    k1 = iplace_cj(iconf_neq) + 1
                    k2 = k1 + ndi*ncsfi - 1
                    ccj_module(k1:k2) = eigvec_bufs(iconf_neq)%data
                End If
            End Do
            Do iconf_neq = 1, nconf_neq
                If (Allocated(eigvec_bufs(iconf_neq)%data)) Deallocate(eigvec_bufs(iconf_neq)%data)
            End Do
            Deallocate(eigvec_bufs)
        End If
        If (Allocated(eigvec_bufs)) Deallocate(eigvec_bufs)

        If (nccj > 0) Call ccj_distribute(nccj, mype)

        ncsf = 0
        max_ndcs = 0
        mdcs(1) = 0
        Do iconf = 1, nconf
            iconf_neq = nc_neq(iconf)
            ncsfi = ndcs(iconf_neq)
            ncsf = ncsf + ncsfi
            If (ncsfi > max_ndcs) max_ndcs = ncsfi
            If (iconf > 1) Then
                ic1 = nc_neq(iconf-1)
                mdcs(iconf) = mdcs(iconf-1) + ndcs(ic1)
            End If
        End Do

        If (mype == 0) Then
            Write(*,'(4x,a,i7,2x,a,i8)') 'Nconf=',nconf,'Ncsf=',ncsf
            Write(11,'(4x,a,i7,2x,a,i8)') 'Nconf=',nconf,'Ncsf=',ncsf
            If (ncsf == 0) Then
                Write(*,'(/4x,a,f4.1,a)') 'Term ',jm,' is absent in all configurations'
                Write(11,'(/4x,a,f4.1,a)') 'Term ',jm,' is absent in all configurations'
                Stop
            End If
        End If

        Deallocate(first_iconf_for_neq, ncsf_exp, idet1, idet2)

        If (mype == 0) Then
            Call stopTimer(start_time, timeStr)
            Write(*,'(2X,A)') 'TIMING >>> CSF basis construction took '//trim(timeStr)//' to complete'
            Write(11,'(2X,A)') 'TIMING >>> CSF basis construction took '//trim(timeStr)//' to complete'
        End If

    End Subroutine jbasis

    Subroutine csf_size_guard(nconf, npes, stop_run)
        ! Master only, before the CSF coefficients are allocated. Configurations with many CSFs dominate
        ! jbasis, the memory for nccj and the slowest FormH_sym rows. Prints rough estimates of the
        ! jbasis and FormH_sym times (empirical rates) and warns about configurations with Ncsf > ncsf_warn,
        ! listing the slowest rows. stop_run = a configuration has Ncsf > CONF_CSF_NCSF_MAX (default 0 = never);
        ! jbasis then stops all ranks. Output lines stay within 80 characters.
        ! FormH_sym: rows of configurations with Ncsf > ncsf_warn (at most nfull of them) are summed over all
        ! configurations j <= i that differ by <= 2 orbitals (CompD, as FormConfNeighbors). The slowest of them
        ! is a lower bound of the FormH_sym wall time; printed only if any.
        Use env_var, Only : GetEnvInteger
        Use determinants, Only : CompD
        Implicit None
        Integer, Intent(In) :: nconf, npes
        Logical, Intent(Out) :: stop_run
        Integer, Parameter :: ncsf_warn = 1000, ntop = 10, nfull = 2000
        Real(dp), Parameter :: r_csf = 0.85e-9_dp, r_jb = 1.0e-9_dp, f_pre = 6.0e-3_dp, r_pair = 8.0e-5_dp
        ! compute_zzc_block uses DGEMM for blocks with nci*ncj >= 1024: f_dgemm x the flat rate there
        Real(dp), Parameter :: f_dgemm = 0.080_dp
        Integer :: iconf, jconf, ic, k, ncmax, nbig, nstop, nlimit, nw, icomp
        Real(dp) :: xd, xc, yd, yc, t_row_max, t_jb, t_jb_max, t_jb_sum, nccj_big, nccj_all
        Real(dp), Allocatable :: trow(:)
        Integer, Allocatable :: orb(:,:), id1(:), id2(:)
        Logical, Allocatable :: used(:), full(:)
        Character(Len=256) :: str

        nlimit = GetEnvInteger('CONF_CSF_NCSF_MAX', 0)
        nw = Max(npes - 1, 1)
        Allocate(trow(nconf), used(nconf), full(nconf))
        ncmax = 0; nbig = 0; nstop = 0
        Do iconf = 1, nconf
            xd = Real(Ndc(iconf), dp); xc = Real(ndcs(nc_neq(iconf)), dp)
            trow(iconf) = pair_cost(xd, xc, xd, xc)       ! diagonal block
            If (xc == 0) trow(iconf) = 0
            ncmax = Max(ncmax, ndcs(nc_neq(iconf)))
            If (ndcs(nc_neq(iconf)) > ncsf_warn) nbig = nbig + 1
            If (nlimit > 0 .and. ndcs(nc_neq(iconf)) > nlimit) nstop = nstop + 1
        End Do

        ! full rows for the heaviest configurations with Ncsf > ncsf_warn
        full = .false.
        If (nbig > 0) Then
            Allocate(orb(Ne, nconf), id1(Ne), id2(Ne))
            Do iconf = 1, nconf
                If (Ndc(iconf) > 0) orb(:, iconf) = Nh(Iarr(1:Ne, Mdc(iconf) + 1))
            End Do
            used = .false.
            Do k = 1, Min(nbig, nfull)
                iconf = MaxLoc(trow, 1, .not. used)
                used(iconf) = .true.
                full(iconf) = .true.
            End Do
            Do iconf = 1, nconf
                If (.not. full(iconf)) Cycle
                xd = Real(Ndc(iconf), dp); xc = Real(ndcs(nc_neq(iconf)), dp)
                id1 = orb(:, iconf)
                Do jconf = 1, iconf - 1
                    If (Ndc(jconf) == 0) Cycle
                    If (ndcs(nc_neq(jconf)) == 0) Cycle
                    id2 = orb(:, jconf)
                    Call CompD(id1, id2, icomp)
                    If (icomp > 2) Cycle
                    yd = Real(Ndc(jconf), dp); yc = Real(ndcs(nc_neq(jconf)), dp)
                    trow(iconf) = trow(iconf) + pair_cost(xd, xc, yd, yc)
                End Do
            End Do
            Deallocate(orb, id1, id2)
        End If
        t_row_max = MaxVal(trow)

        ! jbasis: one class per worker, cost Nd*Ncsf**2 (orthonormality check); nccj is stored per class
        t_jb_max = 0; t_jb_sum = 0; nccj_big = 0; nccj_all = 0
        Do ic = 1, nconf_neq
            xd = Real(ndc_neq(ic), dp); xc = Real(ndcs(ic), dp)
            t_jb = r_jb * Max(1.0_dp, xc / 1500.0_dp)**0.78_dp * xd * xc * xc
            t_jb_sum = t_jb_sum + t_jb
            t_jb_max = Max(t_jb_max, t_jb)
            nccj_all = nccj_all + xd * xc
            If (ndcs(ic) > ncsf_warn) nccj_big = nccj_big + xd * xc
        End Do

        Write(str,'(A,I0,A,I0,A,I0)') 'CSF size check: largest Ncsf = ', ncmax, '; ', nbig, &
            ' configurations with Ncsf > ', ncsf_warn
        Call put(str)
        str = 'CSF size check: jbasis ~ '//Trim(hm(Max(t_jb_max, t_jb_sum / nw)))
        If (nbig > 0) str = Trim(str)//', FormH_sym >= '//Trim(hm(t_row_max))//' (slowest row)'
        Call put(str)

        If (nbig > 0) Then
            Write(str,'(A,I0,A,I0,A,F0.1,A)') 'WARNING: ', nbig, ' configurations with Ncsf > ', ncsf_warn, &
                ' hold ', 100 * nccj_big / Max(nccj_all, 1.0_dp), '% of the CSF'
            Call put(str)
            Call put('coefficients. The slowest FormH_sym rows:')
            Call put('     conf    Ncsf        Nd   FormH_sym row')
            used = .false.
            Do k = 1, Min(ntop, nconf)
                iconf = MaxLoc(trow, 1, .not. used)
                used(iconf) = .true.
                If (.not. full(iconf)) Exit
                Write(str,'(I9,I8,I10,3X,A)') iconf, ndcs(nc_neq(iconf)), Ndc(iconf), Trim(hm(trow(iconf)))
                Call put(str)
            End Do
            Call put('Check their weights; drop small ones from CONF.INP.')
            Call put('CONF_CSF_NCSF_MAX=N stops runs with Ncsf > N.')
        End If
        stop_run = (nstop > 0)
        If (stop_run) Then
            Write(str,'(A,I0,A,I0,A)') 'STOP: ', nstop, ' configurations with Ncsf > CONF_CSF_NCSF_MAX = ', &
                nlimit, '.'
            Call put(str)
        End If
        Deallocate(trow, used, full)

    Contains

        Subroutine put(s)
            Character(Len=*), Intent(In) :: s
            Write( *,'(4X,A)') Trim(s)
            Write(11,'(4X,A)') Trim(s)
        End Subroutine put

        Function hm(t) Result(r)
            Real(dp), Intent(In) :: t
            Character(Len=16) :: r
            If (t < 120) Then
                Write(r,'(I0,A)') Nint(t), ' s'
            Else If (t < 7200) Then
                Write(r,'(I0,A)') Nint(t / 60), ' min'
            Else If (t < 3 * 86400) Then
                Write(r,'(F0.1,A)') t / 3600, ' h'
            Else
                Write(r,'(F0.1,A)') t / 86400, ' d'
            End If
        End Function hm

        Real(dp) Function pair_cost(di, ci, dj, cj)
            ! estimator cost of block (i, j) of row i: CSF transform + determinant prescreen + per-pair overhead
            Real(dp), Intent(In) :: di, ci, dj, cj
            Real(dp) :: r
            If (ci * cj >= 1024.0_dp) Then
                r = r_csf * f_dgemm
            Else
                r = r_csf * Max(1.0_dp, Max(ci, cj) / 1000.0_dp)**0.75_dp
            End If
            pair_cost = r * (di * ci * cj + f_pre * di * dj * (cj + 100.0_dp)) + r_pair
        End Function pair_cost

    End Subroutine csf_size_guard

    Subroutine solve_j2(iconf_neq, iconf, ndi, ncsf_expected, idet1, idet2, mype, do_check, ncsfi, vec)
        ! Eigenvectors of J**2 with J=Jm for one class of nonequivalent configurations
        ! (representative iconf), returned in vec(ndi,ncsfi).
        ! kCSF=1: full spectrum by DSYEVD (DSYEV if LWORK exceeds the 32-bit limit)
        ! kCSF=2: lowest ncsf_expected+1 eigenpairs by DSYEVX; Z is separate from A,
        !         the extra eigenvalue checks the gap above J=Jm
        ! kCSF=3: no diagonalization in the full M space; subshell states coupled with
        !         Clebsch-Gordan coefficients (couple_csf)
        Use mpi_f08
        Implicit None
        Integer, Intent(In)  :: iconf_neq, iconf, ndi, ncsf_expected, mype
        Integer, Allocatable, Intent(InOut) :: idet1(:), idet2(:)
        Logical, Intent(In)  :: do_check
        Integer, Intent(Out) :: ncsfi
        Real(dp), Allocatable, Intent(Out) :: vec(:,:)

        External :: DSYEV, DSYEVD, DSYEVX, DGEMM
        Real(dp), External :: DLAMCH
        Integer :: n1, n2, i1, k, ifail, jtt, lwork, liwork, nev, nfound, ierr, info
        Integer, Allocatable :: iwork(:), ifl(:)
        Real(dp) :: tj, lam0, lam1, abstol, vl, vu, err_orth, err_res
        Real(dp), Allocatable :: zz(:,:), de(:), dd(:), z(:,:), s(:,:)
        Real(dp), Dimension(4) :: realtmp
        Real(dp), Parameter :: limint32 = 2147483647.d0

        n1 = mdc(iconf)+1
        n2 = n1+ndi-1
        lam0 = Real(mj*(mj+2), dp)          ! 4J(J+1) for J=Jm: build_j2 works in units of 2j, 2m
        lam1 = Real((mj+2)*(mj+4), dp)      ! next eigenvalue allowed in the M=Jm sector

        If (kCSF == 3) Then
            ncsfi = ncsf_expected
            Allocate(vec(ndi,ncsfi))
            If (ncsfi == 0) Return
            Call couple_csf(n1, ndi, ncsfi, vec, info)
            If (info /= 0) Then
                Write(*,'(4X,A,I0,A,I0,A,I0)') 'ERROR: Core ', mype, ' couple_csf failed for Iconf=', iconf, &
                    ', info=', info
                Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
            End If
        Else If (kCSF == 2) Then
            ncsfi = ncsf_expected
            Allocate(vec(ndi,ncsfi))
            If (ncsfi == 0) Return
            Allocate(zz(ndi,ndi))
            zz = 0.d0
            Call build_j2(n1, n2, ndi, idet1, idet2, zz)
            nev = Min(ncsfi+1, ndi)
            Allocate(de(ndi), z(ndi,nev), iwork(5*ndi), ifl(ndi))
            abstol = 2.d0*DLAMCH('S')
            vl = 0.d0
            vu = 0.d0
            Call DSYEVX('V','I','U',ndi,zz,ndi,vl,vu,1,nev,abstol,nfound,de,z,ndi,realtmp,-1,iwork,ifl,ifail)
            lwork = Nint(realtmp(1))
            Allocate(dd(lwork))
            Call DSYEVX('V','I','U',ndi,zz,ndi,vl,vu,1,nev,abstol,nfound,de,z,ndi,dd,lwork,iwork,ifl,ifail)
            Deallocate(dd, iwork, ifl)
            If (ifail /= 0 .or. nfound /= nev) Then
                Write(*,'(4X,A,I0,A,I0,A,I0,A,I0)') 'ERROR: Core ', mype, ' DSYEVX failed for Iconf=', iconf, &
                    ', info=', ifail, ', eigenpairs found ', nfound
                Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
            End If
            Do i1 = 1, ncsfi
                If (dabs(de(i1)-lam0) > 1.d-6*Max(1.d0,lam0)) Then
                    Write(*,'(4X,A,I0,A,I0,A,F16.8,A,F12.4)') 'ERROR: Core ', mype, ' Iconf=', iconf, &
                        ': eigenvalue of 4J**2 ', de(i1), ' expected ', lam0
                    Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                End If
            End Do
            If (nev > ncsfi) Then
                If (de(nev) < 0.5d0*(lam0+lam1)) Then
                    Write(*,'(4X,A,I0,A,I0,A,I0,A)') 'ERROR: Core ', mype, ' Iconf=', iconf, &
                        ': more than ', ncsfi, ' states with J=Jm'
                    Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                End If
            End If
            vec = z(:,1:ncsfi)
            Deallocate(z)
        Else
            Allocate(zz(ndi,ndi), de(ndi))
            zz = 0.d0
            Call build_j2(n1, n2, ndi, idet1, idet2, zz)
            If (ndi > 0) Then
                Allocate(iwork(3+5*ndi))
                Call DSYEVD('V','U',ndi,zz,ndi,de,realtmp,-1,iwork,-1,ifail)
                If (ifail == 0 .and. realtmp(1) <= limint32) Then
                    lwork = Nint(realtmp(1))
                    liwork = iwork(1)
                    deallocate(iwork)
                    Allocate(dd(lwork), iwork(liwork))
                    Call DSYEVD('V','U',ndi,zz,ndi,de,dd,lwork,iwork,liwork,ifail)
                    Deallocate(dd,iwork)
                Else
                    Deallocate(iwork)
                    Write(*,'(4X,A,I0,A,I0,A,F12.0,A)') 'WARNING: Core ', mype, &
                    ' uses DSYEV. DSYEVD for Ndi=', ndi, &
                    ' requires LWORK ', realtmp(1), ' That exceeds 32-bit limit.'
                    Call DSYEV('V','U',ndi,zz,ndi,de,realtmp,-1,ifail)
                    lwork = Nint(realtmp(1))
                    Allocate(dd(lwork))
                    Call DSYEV('V','U',ndi,zz,ndi,de,dd,lwork,ifail)
                    Deallocate(dd)
                End If
                If (ifail /= 0) Then
                    Write(*,*) mype, ' core: Solver failed with ifail =', ifail
                    Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                End If
            End If
            ncsfi = 0
            Do i1 = 1, ndi
                tj  = 0.5d0*(dsqrt(1.d0+de(i1))-1.d0)
                jtt = 2*tj+0.0001
                If (dabs(2*tj-jtt) > 1.d-7) Then
                    Write(*,'(/2x,a/2x,a,f16.8,/2x,2(2x,a,i3))') &
                        '*** Value of j in jbasis is wrong ***','J=',tj,'Configuration:',iconf,'Core',mype
                    Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
                End If
                If (jtt == mj) ncsfi = ncsfi + 1
            End Do
            Allocate(vec(ndi,ncsfi))
            k = 0
            Do i1 = 1, ndi
                tj  = 0.5d0*(dsqrt(1.d0+de(i1))-1.d0)
                jtt = 2*tj+0.0001
                If (jtt == mj) Then
                    k = k + 1
                    vec(1:ndi,k) = zz(1:ndi,i1)
                End If
            End Do
        End If

        ! Orthonormality of the returned vectors (always for kCSF=2,3);
        ! with CONF_CSF_J2_CHECK also the residual |4J**2 v - lam0 v|, from a rebuilt J**2 block
        If (ncsfi > 0 .and. (kCSF >= 2 .or. do_check)) Then
            Allocate(s(ncsfi,ncsfi))
            Call DGEMM('T','N',ncsfi,ncsfi,ndi,1.d0,vec,ndi,vec,ndi,0.d0,s,ncsfi)
            Do i1 = 1, ncsfi
                s(i1,i1) = s(i1,i1) - 1.d0
            End Do
            err_orth = Maxval(Abs(s))
            Deallocate(s)
            If (do_check) Then
                If (.not. Allocated(zz)) Allocate(zz(ndi,ndi))
                zz = 0.d0
                Call build_j2(n1, n2, ndi, idet1, idet2, zz)
                Allocate(s(ndi,ncsfi))
                s = vec
                Call DGEMM('N','N',ndi,ncsfi,ndi,1.d0,zz,ndi,vec,ndi,-lam0,s,ndi)
                err_res = Maxval(Abs(s))
                Deallocate(s)
                Write(*,'(4X,A,I0,A,I0,A,I0,A,I0,2(A,ES9.2))') 'J**2 check: Iconf_neq=', iconf_neq, &
                    ' Ndi=', ndi, ' Ncsfi=', ncsfi, ' core ', mype, ' orth=', err_orth, ' resid=', err_res
            Else If (err_orth > 1.d-10) Then
                Write(*,'(4X,A,I0,A,I0,A,ES9.2)') 'WARNING: Core ', mype, ' Iconf=', iconf, &
                    ': CSF vectors not orthonormal, max|V^T V - 1| =', err_orth
            End If
        End If
        If (Allocated(zz)) Deallocate(zz)
        If (Allocated(de)) Deallocate(de)
    End Subroutine solve_j2

    Subroutine couple_csf(n1, ndi, ncsfi, vec, info, lab, lshl)
        ! kCSF=3: the ncsfi CSFs (J=M=Jm) of the class whose determinants are Iarr(:,n1:n1+ndi-1),
        ! built without diagonalization in the full M space:
        ! 1) subshell states |alpha J_k M_k>: null space of J+ in the M_k=J_k sector of each open
        !    subshell, then lowered with J- (Condon-Shortley phases);
        ! 2) coupling tree X_1=J_1, X_k in X_{k-1} x J_k, X_s=Jm:
        !    C(D,path) = sign(D) prod_k c_k(d_k) prod_{k>=2} <X_{k-1} mu_{k-1}; J_k M_k | X_k mu_k>,
        !    sign(D) = sign of the permutation from the order in Iarr to subshell order, ascending m.
        ! Angular momenta in units of 1/2. Subshells are ordered as they first appear in Iarr(:,n1).
        ! The subshell states of a repeated J_k are eigenstates of the seniority v_k (quasispin pairing
        ! operator, subshell_states); a remaining (J_k, v_k) degeneracy (j >= 9/2) is an arbitrary
        ! orthonormal set (DSYEV).
        ! info = 1: number of coupling paths differs from ncsfi; info = 2: wrong subshell null space;
        ! info = 4: a pairing eigenvalue matches no seniority.
        ! Optional output, the coupling labels of the CSFs: lshl(k) = orbital of subshell k, and for CSF ip
        ! lab(4k-3,ip) = 2J_k, lab(4k-2,ip) = v_k, lab(4k-1,ip) = a_k, lab(4k,ip) = 2X_k. a_k numbers the
        ! states of subshell k that have the same J_k and v_k (0 if there is only one).
        ! With ndi = 0 only the labels are built.
        Implicit None
        Integer, Intent(In)   :: n1, ndi, ncsfi
        Real(dp), Intent(Out) :: vec(ndi,ncsfi)
        Integer, Intent(Out)  :: info
        Integer, Allocatable, Intent(Out), Optional :: lab(:,:), lshl(:)

        Type :: t_subshell
            Integer :: tj, q, nsub, nst, j2max
            Integer, Allocatable  :: smask(:), sm2(:), idx(:), stj2(:), sv(:)  ! subsets of m as bit masks,
                                                                     ! their 2M, index of a mask, 2J and
                                                                     ! seniority of each state
            Real(dp), Allocatable :: c(:,:)                         ! c(s,st) = <subset s|state st, M=sm2(s)>
        End Type
        Type(t_subshell), Allocatable :: sh(:)

        Integer :: ns, iq, i, k, n, p, ip, it, ntri, npath, nx, nm, mu, mk, ind, ninv
        Integer :: shl(Ne), mask(Ne), key(Ne), t3(3)
        Integer, Allocatable :: sk(:,:), mkn(:,:), mun(:,:), sgn(:), jrem(:)
        Integer, Allocatable :: pst(:,:), px(:,:), ptri(:,:), tri(:,:), toff(:), cur_st(:), cur_x(:)
        Real(dp), Allocatable :: cgpool(:)
        Real(dp) :: val, x1, x2, x3, y1, y2

        info = 0
        vec = 0.d0

        ! Open subshells of the class and their occupations
        ns = 0
        Do iq = 1, Ne
            i = Nh(Iarr(iq,n1))
            If (Any(shl(1:ns) == i)) Cycle
            ns = ns + 1
            shl(ns) = i
        End Do
        Allocate(sh(ns))
        Do k = 1, ns
            sh(k)%tj = Jj(shl(k))
            sh(k)%q  = Count(Nh(Iarr(1:Ne,n1)) == shl(k))
            Call subshell_states(sh(k))
            If (info /= 0) Return
        End Do

        ! Per determinant: subset index and 2M of each subshell, partial sums mu_k, permutation sign
        Allocate(sk(ns,ndi), mkn(ns,ndi), mun(ns,ndi), sgn(ndi))
        Do n = 1, ndi
            mask(1:ns) = 0
            Do iq = 1, Ne
                i = Iarr(iq,n1+n-1)
                k = Findloc(shl(1:ns), Nh(i), 1)
                p = (Jz(i)+sh(k)%tj)/2
                mask(k) = Ibset(mask(k), p)
                key(iq) = k*64 + p
            End Do
            ninv = 0
            Do iq = 1, Ne-1
                ninv = ninv + Count(key(iq+1:Ne) < key(iq))
            End Do
            sgn(n) = 1 - 2*Mod(ninv,2)
            mu = 0
            Do k = 1, ns
                sk(k,n)  = sh(k)%idx(mask(k))
                mkn(k,n) = sh(k)%sm2(sk(k,n))
                mu = mu + mkn(k,n)
                mun(k,n) = mu
            End Do
        End Do

        ! Coupling paths (state of each subshell, intermediate X_k), pruned by |X_k - Jm| <= sum of later J
        Allocate(jrem(0:ns))
        jrem(ns) = 0
        Do k = ns, 1, -1
            jrem(k-1) = jrem(k) + sh(k)%j2max
        End Do
        Allocate(pst(ns,ncsfi), px(ns,ncsfi), cur_st(ns), cur_x(ns))
        npath = 0
        Call walk(1, 0)
        If (npath /= ncsfi) Then
            info = 1
            Return
        End If

        If (Present(lshl)) Then
            Allocate(lshl(ns))
            lshl = shl(1:ns)
        End If
        If (Present(lab)) Then
            Allocate(lab(4*ns,ncsfi))
            Do ip = 1, ncsfi
                Do k = 1, ns
                    i = pst(k,ip)
                    n = sh(k)%stj2(i)
                    p = sh(k)%sv(i)
                    lab(4*k-3,ip) = n
                    lab(4*k-2,ip) = p
                    lab(4*k-1,ip) = 0
                    If (Count(sh(k)%stj2 == n .and. sh(k)%sv == p) > 1) &
                        lab(4*k-1,ip) = Count(sh(k)%stj2(1:i) == n .and. sh(k)%sv(1:i) == p)
                    lab(4*k,ip)   = px(k,ip)
                End Do
            End Do
        End If
        If (ndi == 0) Return

        ! Clebsch-Gordan tables, one per distinct (X_{k-1}, J_k, X_k), over (mu_{k-1}, M_k)
        Allocate(ptri(2:ns,ncsfi), tri(3,Max(1,(ns-1)*ncsfi)), toff(Max(1,(ns-1)*ncsfi)+1))
        ntri = 0
        Do ip = 1, ncsfi
            Do k = 2, ns
                t3 = [px(k-1,ip), sh(k)%stj2(pst(k,ip)), px(k,ip)]
                it = 0
                Do i = 1, ntri
                    If (All(tri(:,i) == t3)) Then
                        it = i
                        Exit
                    End If
                End Do
                If (it == 0) Then
                    ntri = ntri + 1
                    tri(:,ntri) = t3
                    it = ntri
                End If
                ptri(k,ip) = it
            End Do
        End Do
        toff(1) = 0
        Do it = 1, ntri
            toff(it+1) = toff(it) + (tri(1,it)+1)*(tri(2,it)+1)
        End Do
        Allocate(cgpool(Max(1,toff(ntri+1))))
        Do it = 1, ntri
            nx = tri(1,it)
            nm = tri(2,it)
            x1 = 0.5d0*nx
            x2 = 0.5d0*nm
            x3 = 0.5d0*tri(3,it)
            Do mu = -nx, nx, 2
                Do mk = -nm, nm, 2
                    y1 = 0.5d0*mu
                    y2 = 0.5d0*mk
                    ind = toff(it) + ((mu+nx)/2)*(nm+1) + (mk+nm)/2 + 1
                    cgpool(ind) = (1 - 2*Modulo((nx-nm+mu+mk)/2, 2)) * Sqrt(2.d0*x3+1.d0) * &
                                  FJ3(x1, x2, x3, y1, y2, -y1-y2)
                End Do
            End Do
        End Do

        ! CSF coefficients
        Do ip = 1, ncsfi
            Do n = 1, ndi
                val = sgn(n) * sh(1)%c(sk(1,n),pst(1,ip))
                Do k = 2, ns
                    If (val == 0.d0) Exit
                    it = ptri(k,ip)
                    nx = tri(1,it)
                    nm = tri(2,it)
                    mk = mkn(k,n)
                    mu = mun(k-1,n)
                    If (Abs(mk) > nm .or. Abs(mu) > nx) Then
                        val = 0.d0
                        Exit
                    End If
                    ind = toff(it) + ((mu+nx)/2)*(nm+1) + (mk+nm)/2 + 1
                    val = val * sh(k)%c(sk(k,n),pst(k,ip)) * cgpool(ind)
                End Do
                vec(n,ip) = val
            End Do
        End Do

    Contains

        Recursive Subroutine walk(k, xprev)
            Integer, Intent(In) :: k, xprev
            Integer :: st, x, xlo, xhi
            Do st = 1, sh(k)%nst
                If (k == 1) Then
                    xlo = sh(k)%stj2(st)
                    xhi = xlo
                Else
                    xlo = Abs(xprev-sh(k)%stj2(st))
                    xhi = xprev+sh(k)%stj2(st)
                End If
                Do x = xlo, xhi, 2
                    If (Abs(x-mj) > jrem(k)) Cycle
                    cur_st(k) = st
                    cur_x(k)  = x
                    If (k == ns) Then
                        npath = npath + 1
                        If (npath <= ncsfi) Then
                            pst(:,npath) = cur_st
                            px(:,npath)  = cur_x
                        End If
                    Else
                        Call walk(k+1, x)
                    End If
                End Do
            End Do
        End Subroutine walk

        Subroutine subshell_states(b)
            ! All states |alpha J M> of j^q (2j = b%tj, q = b%q) over the q-subsets of m = -j..j.
            ! Subsets are products of creation operators in ascending m. The highest-weight states of each J
            ! are eigenstates of the quasispin pairing operator P = S+ S-, S+ = sum_{m>0} (-1)^(j-m)
            ! a+_m a+_-m, which commutes with J; its eigenvalue (q-v)(2j+3-q-v)/4 gives the seniority v
            ! (quasispin, e.g. Talmi, Simple Models of Complex Nuclei). States of one J are stored by
            ! increasing v.
            Type(t_subshell), Intent(InOut) :: b
            External :: DSYEV
            Integer :: np, msk, s, s2, pp, j2, m2, mc, mult, ntop, nup, st, i1, i2, lwork, ifail, v, vmax
            Integer, Allocatable :: top(:), up(:), loc(:)
            Real(dp), Allocatable :: bm(:,:), a(:,:), w(:), work(:), pa(:,:), pm(:,:), wp(:)
            Real(dp) :: tmp(1), cnorm, pv

            np = b%tj + 1
            Allocate(b%idx(0:2**np-1))
            b%idx = 0
            b%nsub = 0
            Do msk = 0, 2**np-1
                If (Popcnt(msk) /= b%q) Cycle
                b%nsub = b%nsub + 1
                b%idx(msk) = b%nsub
            End Do
            Allocate(b%smask(b%nsub), b%sm2(b%nsub))
            Do msk = 0, 2**np-1
                s = b%idx(msk)
                If (s == 0) Cycle
                b%smask(s) = msk
                b%sm2(s) = 0
                Do pp = 0, np-1
                    If (Btest(msk,pp)) b%sm2(s) = b%sm2(s) + 2*pp - b%tj
                End Do
            End Do
            b%j2max = Maxval(b%sm2)
            b%nst = 0
            Do j2 = b%j2max, Mod(b%j2max,2), -2
                b%nst = b%nst + Count(b%sm2 == j2) - Count(b%sm2 == j2+2)
            End Do
            Allocate(b%stj2(b%nst), b%sv(b%nst), b%c(b%nsub,b%nst), loc(b%nsub))
            b%c = 0.d0
            vmax = Min(b%q, b%tj+1-b%q)

            st = 0
            Do j2 = b%j2max, Mod(b%j2max,2), -2
                ntop = Count(b%sm2 == j2)
                nup  = Count(b%sm2 == j2+2)
                mult = ntop - nup
                If (mult == 0) Cycle
                top = Pack([(s, s=1,b%nsub)], b%sm2 == j2)
                Allocate(a(ntop,ntop), w(ntop))
                If (nup == 0) Then
                    a = 0.d0
                    Do i1 = 1, ntop
                        a(i1,i1) = 1.d0
                    End Do
                Else
                    ! highest-weight states: null space of J+ from M=J to M=J+1, from B^T B
                    up = Pack([(s, s=1,b%nsub)], b%sm2 == j2+2)
                    Allocate(bm(nup,ntop))
                    bm = 0.d0
                    Do i1 = 1, ntop
                        msk = b%smask(top(i1))
                        Do pp = 0, np-2
                            If (.not. Btest(msk,pp) .or. Btest(msk,pp+1)) Cycle
                            m2 = 2*pp - b%tj
                            s2 = b%idx(Ibclr(Ibset(msk,pp+1),pp))
                            i2 = Findloc(up, s2, 1)
                            bm(i2,i1) = bm(i2,i1) + 0.5d0*Sqrt(Real(b%tj*(b%tj+2)-m2*(m2+2), dp))
                        End Do
                    End Do
                    a = Matmul(Transpose(bm), bm)
                    Deallocate(bm)
                    Call DSYEV('V','U',ntop,a,ntop,w,tmp,-1,ifail)
                    lwork = Nint(tmp(1))
                    Allocate(work(lwork))
                    Call DSYEV('V','U',ntop,a,ntop,w,work,lwork,ifail)
                    Deallocate(work)
                    If (ifail /= 0 .or. w(mult) > 1.d-8) info = 2
                    If (mult < ntop) Then
                        If (w(mult+1) < 1.d-8) info = 2
                    End If
                    If (info /= 0) Return
                End If
                ! seniority: P in the null space a(:,1:mult); for mult > 1 its eigenvectors
                loc(top) = [(i1, i1=1,ntop)]
                Allocate(pa(ntop,mult), pm(mult,mult), wp(mult))
                Do i1 = 1, mult
                    Call apply_pairing(b, top, loc, a(:,i1), pa(:,i1))
                End Do
                pm = Matmul(Transpose(a(:,1:mult)), pa)
                If (mult == 1) Then
                    wp(1) = pm(1,1)
                Else
                    Call DSYEV('V','U',mult,pm,mult,wp,tmp,-1,ifail)
                    lwork = Nint(tmp(1))
                    Allocate(work(lwork))
                    Call DSYEV('V','U',mult,pm,mult,wp,work,lwork,ifail)
                    Deallocate(work)
                    If (ifail /= 0) info = 4
                    ! decreasing P = increasing v
                    a(:,1:mult) = Matmul(a(:,1:mult), pm(:,mult:1:-1))
                    wp = wp(mult:1:-1)
                End If
                Deallocate(pa, pm)
                Do i1 = 1, mult
                    st = st + 1
                    b%stj2(st) = j2
                    b%sv(st) = -1
                    Do v = Mod(b%q,2), vmax, 2
                        pv = 0.25d0*(b%q-v)*(b%tj+3-b%q-v)
                        If (Abs(wp(i1)-pv) < 1.d-6) b%sv(st) = v
                    End Do
                    If (b%sv(st) < 0) info = 4
                    If (info /= 0) Return
                    b%c(top,st) = a(:,i1)
                    ! lowering: |J M-1> = J-|J M> / sqrt(J(J+1)-M(M-1))
                    Do mc = j2, -j2+2, -2
                        cnorm = 0.5d0*Sqrt(Real(j2*(j2+2)-mc*(mc-2), dp))
                        Do s = 1, b%nsub
                            If (b%sm2(s) /= mc) Cycle
                            If (b%c(s,st) == 0.d0) Cycle
                            msk = b%smask(s)
                            Do pp = 1, np-1
                                If (.not. Btest(msk,pp) .or. Btest(msk,pp-1)) Cycle
                                m2 = 2*pp - b%tj
                                s2 = b%idx(Ibclr(Ibset(msk,pp-1),pp))
                                b%c(s2,st) = b%c(s2,st) + &
                                    0.5d0*Sqrt(Real(b%tj*(b%tj+2)-m2*(m2-2), dp))*b%c(s,st)/cnorm
                            End Do
                        End Do
                    End Do
                End Do
                Deallocate(a, w, wp)
            End Do
        End Subroutine subshell_states

        Subroutine apply_pairing(b, top, loc, x, y)
            ! y = P x on the subsets top(:) of subshell b (one M sector; P conserves M); loc inverts top.
            ! Fermion signs: a+_p and a_p act on a product in ascending m with sign
            ! (-1)**(number of occupied positions below p).
            Type(t_subshell), Intent(In) :: b
            Integer, Intent(In)   :: top(:), loc(:)
            Real(dp), Intent(In)  :: x(:)
            Real(dp), Intent(Out) :: y(:)
            Integer :: ia, ib, p1, p2, l1, l2, m0, m1, sg
            y = 0.d0
            Do ia = 1, Size(x)
                If (x(ia) == 0.d0) Cycle
                m0 = b%smask(top(ia))
                Do p1 = (b%tj+1)/2, b%tj                ! S-: a_-m a_m, m > 0
                    l1 = b%tj - p1
                    If (.not. (Btest(m0,p1) .and. Btest(m0,l1))) Cycle
                    sg = 1 - 2*Mod(b%tj-p1 + Popcnt(Ibits(m0,0,p1)) + Popcnt(Ibits(m0,0,l1)), 2)
                    m1 = Ibclr(Ibclr(m0,p1),l1)
                    Do p2 = (b%tj+1)/2, b%tj            ! S+: a+_m a+_-m, m > 0
                        l2 = b%tj - p2
                        If (Btest(m1,p2) .or. Btest(m1,l2)) Cycle
                        ib = loc(b%idx(Ibset(Ibset(m1,l2),p2)))
                        y(ib) = y(ib) + sg * (1 - 2*Mod(b%tj-p2 + Popcnt(Ibits(m1,0,l2)) + &
                                Popcnt(Ibits(Ibset(m1,l2),0,p2)), 2)) * x(ia)
                    End Do
                End Do
            End Do
        End Subroutine apply_pairing

    End Subroutine couple_csf

    Integer(Kind=int64) Function rss_bytes()
        ! resident size of this process (VmRSS of /proc/self/status), 0 if it cannot be read
        Integer :: iu, ios
        Integer(Kind=int64) :: kb
        Character(Len=256) :: line
        rss_bytes = 0_int64
        Open(newunit=iu, file='/proc/self/status', status='OLD', action='READ', iostat=ios)
        If (ios /= 0) Return
        Do
            Read(iu,'(A)',iostat=ios) line
            If (ios /= 0) Exit
            If (line(1:6) == 'VmRSS:') Then
                Read(line(7:),*,iostat=ios) kb
                If (ios == 0) rss_bytes = kb * 1024_int64
                Exit
            End If
        End Do
        Close(iu)
    End Function rss_bytes

    Integer Function count_dets(iconf, m2)
        ! Number of determinants of configuration iconf with 2M = m2: coefficient of t**m2 in
        ! prod_k e_{q_k}(t**(-2j_k), t**(-2j_k+2), ..., t**(2j_k)), e_q = elementary symmetric polynomial
        Implicit None
        Integer, Intent(In) :: iconf, m2

        Integer :: nii, tj, q, mmax, qmax, k, mo, ms, is
        Integer(Kind=int64), Allocatable :: tot(:), new(:), sub(:,:)

        mmax = 0
        Do nii = Nc0(iconf)+1, Nc0(iconf)+Nvc(iconf)
            mmax = mmax + Nq(nii)*Jj(Nip(nii))
        End Do
        Allocate(tot(-mmax:mmax), new(-mmax:mmax))
        tot = 0
        tot(0) = 1
        Do nii = Nc0(iconf)+1, Nc0(iconf)+Nvc(iconf)
            tj = Jj(Nip(nii))
            q  = Nq(nii)
            qmax = q*tj
            ! sub(k,ms): number of k-subsets of {-tj,...,tj} (step 2) with sum ms
            Allocate(sub(0:q,-qmax:qmax))
            sub = 0
            sub(0,0) = 1
            Do mo = -tj, tj, 2
                Do k = q, 1, -1
                    Do ms = -qmax, qmax
                        If (ms-mo < -qmax .or. ms-mo > qmax) Cycle
                        sub(k,ms) = sub(k,ms) + sub(k-1,ms-mo)
                    End Do
                End Do
            End Do
            new = 0
            Do is = -mmax, mmax
                If (tot(is) == 0) Cycle
                Do ms = -qmax, qmax
                    If (sub(q,ms) == 0 .or. Abs(is+ms) > mmax) Cycle
                    new(is+ms) = new(is+ms) + tot(is)*sub(q,ms)
                End Do
            End Do
            tot = new
            Deallocate(sub)
        End Do
        count_dets = 0
        If (Abs(m2) <= mmax) count_dets = Int(tot(m2))
        Deallocate(tot, new)
    End Function count_dets

    Subroutine collect_labels(first_iconf, ncsf_cls)
        ! kCSF=3, master only: coupling labels of the CSFs of every class (couple_csf with ndi = 0, which
        ! repeats the walk over the coupling paths without building coefficients) and the position of each
        ! coupled subshell in the shell list of the class representative. Needs Iarr.
        Use mpi_f08
        Use env_var, Only : GetEnvInteger
        Implicit None
        Integer, Intent(In) :: first_iconf(:), ncsf_cls(:)

        Integer :: iconf_neq, iconf, k, info, ierr
        Integer, Allocatable :: lshl(:)
        Real(dp) :: vdum(1)

        csf_ntop = GetEnvInteger('CONF_CSF_NTOP', 5)
        If (csf_ntop <= 0) Return
        If (Allocated(class_lab)) Deallocate(class_lab)
        Allocate(class_lab(nconf_neq))
        Do iconf_neq = 1, nconf_neq
            If (ncsf_cls(iconf_neq) == 0) Cycle
            iconf = first_iconf(iconf_neq)
            class_lab(iconf_neq)%rep = iconf
            Call couple_csf(mdc(iconf)+1, 0, ncsf_cls(iconf_neq), vdum, info, class_lab(iconf_neq)%lab, lshl)
            If (info == 0) Then
                Allocate(class_lab(iconf_neq)%pos(Size(lshl)))
                Do k = 1, Size(lshl)
                    class_lab(iconf_neq)%pos(k) = Findloc(nip(ni_conf(iconf):nf_conf(iconf)), lshl(k), 1)
                End Do
                If (Any(class_lab(iconf_neq)%pos == 0)) info = 3
            End If
            If (info /= 0) Then
                Write(*,'(4X,A,I0,A,I0)') 'ERROR: collect_labels failed for Iconf=', iconf, ', info=', info
                Call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
            End If
        End Do

    End Subroutine collect_labels

    Subroutine csf_designation(iconf, ic, str)
        ! Coupling designation of CSF ic of configuration iconf (kCSF=3), subshells in coupling order:
        ! "4f5/2^2(2) 4f7/2^4(4,v2)[2] 6s1/2^2" = n l j^q (J_k) [X_k]. J_k is the subshell angular
        ! momentum, followed by ",v" and the seniority when the subshell has several states with this J_k,
        ! and by a, b, ... when it has several states with this J_k and v_k (j >= 9/2); X_k is the angular
        ! momentum of subshells 1..k, printed from the second open subshell on. Closed subshells have no
        ! labels. A subshell has several states of J_k exactly when the class has two CSFs that differ in
        ! the (v_k, a_k) of subshell k at equal J_k (the coupling walk treats all states of a J_k alike).
        ! The shell names are those of configuration iconf in the order aligned by nonequiv_conf, so this
        ! must be called before restore_det_order.
        Implicit None
        Integer, Intent(In) :: iconf, ic
        Character(Len=*), Intent(Out) :: str

        Integer :: iconf_neq, k, nii, nir, ni, nr, q, nopen, a, j2k
        Logical :: rep_j
        Character(Len=48) :: s1
        Character(Len=12) :: s2

        str = ''
        iconf_neq = nc_neq(iconf)
        nopen = 0
        Do k = 1, Size(class_lab(iconf_neq)%pos)
            nii = ni_conf(iconf) + class_lab(iconf_neq)%pos(k) - 1
            nir = ni_conf(class_lab(iconf_neq)%rep) + class_lab(iconf_neq)%pos(k) - 1
            ni = nip(nii)
            nr = nip(nir)
            q  = nq(nii)
            If (jj(ni) /= jj(nr) .or. q /= nq(nir)) Then
                str = '(shells not aligned with the class representative)'
                Return
            End If
            Write(s1,'(I0,A1,I0,"/2")') Nn(ni), OrbLabels(Ll(ni)+1), jj(ni)
            If (q > 1) Then
                Write(s2,'("^",I0)') q
                s1 = Trim(s1)//s2
            End If
            If (q < jj(ni)+1) Then
                nopen = nopen + 1
                Associate (lb => class_lab(iconf_neq)%lab)
                    j2k = lb(4*k-3,ic)
                    a = lb(4*k-1,ic)
                    rep_j = Any(lb(4*k-3,:) == j2k .and. (lb(4*k-2,:) /= lb(4*k-2,ic) .or. lb(4*k-1,:) /= a))
                    s1 = Trim(s1)//'('//Trim(jstr(j2k))
                    If (rep_j) Then
                        Write(s2,'(",v",I0)') lb(4*k-2,ic)
                        s1 = Trim(s1)//s2
                    End If
                End Associate
                If (a > 26) Then
                    Write(s2,'("#",I0)') a
                    s1 = Trim(s1)//s2
                Else If (a > 0) Then
                    s1 = Trim(s1)//Achar(96+a)
                End If
                s1 = Trim(s1)//')'
                If (nopen > 1) s1 = Trim(s1)//'['//Trim(jstr(class_lab(iconf_neq)%lab(4*k,ic)))//']'
            End If
            str = Trim(str)//' '//s1
        End Do
        str = AdjustL(str)

    Contains

        Function jstr(j2)
            ! angular momentum j2/2 as "3" or "5/2"
            Integer, Intent(In) :: j2
            Character(Len=12) :: jstr
            If (Mod(j2,2) == 0) Then
                Write(jstr,'(I0)') j2/2
            Else
                Write(jstr,'(I0,"/2")') j2
            End If
        End Function jstr

    End Subroutine csf_designation

    Subroutine csf_leading(ncsf, nconf)
        ! kCSF=3, master only: writes the csf_ntop CSFs of largest weight of every level with their
        ! coupling designation (csf_designation) to CSF.RES; stdout gets one line, CONF.RES nothing.
        ! The CSF vectors are read from CONF.WFS, as in unsym. Must be called before restore_det_order.
        ! class_lab is freed by csf_composition (called next).
        Implicit None
        Integer, Intent(In) :: ncsf, nconf

        Integer :: j, jmax, idum, i, k, m, ntop, iconf, ilo, ihi, ios, iu, nlev
        Integer, Allocatable :: itop(:)
        Real(type_real) :: ek, xj
        Real(type_real), Allocatable :: ccs(:)
        Character(Len=512) :: str
        Character(Len=256) :: strfmt
        Character(Len=64) :: pre

        If (csf_ntop <= 0 .or. .not. Allocated(class_lab)) Return
        ntop = Min(csf_ntop, ncsf)
        Open(unit=17,file='CONF.WFS',status='OLD',form='UNFORMATTED',iostat=ios)
        If (ios /= 0) Return
        Open(newunit=iu,file='CSF.RES',status='REPLACE',action='WRITE',iostat=ios)
        If (ios /= 0) Then
            Write(*,'(4X,A)') 'WARNING: cannot open CSF.RES; leading CSFs not written'
            Close(unit=17)
            Return
        End If
        Allocate(ccs(ncsf), itop(ntop))

        Write(iu,'(1X,A,I0,A,I0,A,F5.1)') 'kCSF=3 CSF basis: Nc = ', nconf, ', Ncsf = ', ncsf, ', J = ', 0.5d0*mj
        Write(iu,'(/1X,A,I0,A)') 'Leading CSFs of the levels (up to ', ntop, ' per level; CONF_CSF_NTOP)'
        Write(iu,'(1X,A)') 'CSF = a jj-coupled basis state of kCSF=3: subshells n l j^q in coupling'
        Write(iu,'(1X,A)') '  order; (J_k) = J of subshell k, with ",v" = seniority if the subshell'
        Write(iu,'(1X,A)') '  has several states of this J, and a, b, ... if several of this J and v;'
        Write(iu,'(1X,A)') '  [X_k] = J of subshells 1..k, from the second open subshell on;'
        Write(iu,'(1X,A)') '  closed subshells carry no labels. conf = configuration number in'
        Write(iu,'(1X,A)') '  CONF.INP, csf = CSF number within it, weight = squared coefficient;'
        Write(iu,'(1X,A)') '  # = rank by weight.'
        Write(iu,'(1X,79("="))')
        Write(iu,'(1X,A4,A8,A5,A9,2X,A)') '#', 'conf', 'csf', 'weight', 'CSF'
        strfmt = '(1X,I4,I8,I5,F9.6,2X)'
        jmax = Min(Nlv, ncsf)
        nlev = 0
        Do j = 1, jmax
            Read(17,iostat=ios) ek, xj, idum, (ccs(i),i=1,ncsf)
            If (ios /= 0) Exit
            nlev = j
            Write(iu,'(1X,79("-"))')
            Write(iu,'(1X,A,I0)') 'level ', j
            ! the ntop coefficients of largest magnitude, in decreasing order
            m = 0
            Do k = 1, ncsf
                If (m == ntop) Then
                    If (Abs(ccs(k)) <= Abs(ccs(itop(m)))) Cycle
                Else
                    m = m + 1
                End If
                i = m
                Do While (i > 1)
                    If (Abs(ccs(itop(i-1))) >= Abs(ccs(k))) Exit
                    itop(i) = itop(i-1)
                    i = i - 1
                End Do
                itop(i) = k
            End Do
            Do i = 1, m
                k = itop(i)
                ! configuration of CSF k: the last one with mdcs < k
                ilo = 1
                ihi = nconf
                Do While (ilo < ihi)
                    iconf = (ilo+ihi+1)/2
                    If (mdcs(iconf) < k) Then
                        ilo = iconf
                    Else
                        ihi = iconf - 1
                    End If
                End Do
                iconf = ilo
                Call csf_designation(iconf, k-mdcs(iconf), str)
                Write(pre,strfmt) i, iconf, k-mdcs(iconf), ccs(k)**2
                Call write_wrapped(iu, pre(1:29), Trim(str))
            End Do
        End Do
        Write(iu,'(1X,79("="))')
        Close(unit=iu)
        Close(unit=17)
        Write(*,'(4X,A,I0,A)') 'kCSF=3: leading CSFs of ', nlev, ' levels written to CSF.RES'
        Deallocate(ccs, itop)

    End Subroutine csf_leading

    Subroutine write_wrapped(iu, pre, text)
        ! writes pre//text; if that is longer than 80 characters, text is broken at blanks and the
        ! continuation lines are indented by Len(pre) (a word longer than the room is not broken)
        Implicit None
        Integer, Intent(In) :: iu
        Character(Len=*), Intent(In) :: pre, text
        Integer, Parameter :: wmax = 80
        Integer :: room, p, n, cut
        Character(Len=Len(pre)) :: blank
        Logical :: first
        blank = ''
        room = Max(wmax - Len(pre), 20)
        p = 1
        n = Len_Trim(text)
        first = .True.
        Do
            If (n - p + 1 <= room) Then
                cut = n
            Else
                cut = Index(text(p:p+room), ' ', Back=.True.)
                If (cut <= 1) Then
                    cut = Index(text(p:n), ' ')
                    If (cut == 0) Then
                        cut = n
                    Else
                        cut = p + cut - 2
                    End If
                Else
                    cut = p + cut - 2
                End If
            End If
            If (first) Then
                Write(iu,'(2A)') pre, text(p:cut)
            Else
                Write(iu,'(2A)') blank, text(p:cut)
            End If
            first = .False.
            p = cut + 1
            Do While (p <= n)
                If (text(p:p) /= ' ') Exit
                p = p + 1
            End Do
            If (p > n) Exit
        End Do
    End Subroutine write_wrapped

    Subroutine csf_composition(ncsf, nconf, mype, npes)
        ! kCSF=3, master only, after csf_leading and before unsym/restore_det_order (it needs ccj and the
        ! determinant order of jbasis). Appends to CSF.RES the composition of every level in two coupling
        ! schemes (the jj scheme is the CSF basis itself, csf_leading). Per nonrelativistic configuration
        ! (block), with p = the open n l shell of lowest orbital index:
        !  LS : joint eigenspaces of L^2, S^2, L_p^2, S_p^2: "4f6(7F) 6s 5d  9D";
        !  J1j: at fixed occupations of the other relativistic subshells o_1, o_2, ... (orbital order), joint
        !       eigenspaces of L_p^2, S_p^2, J_p^2, J_{o_k}^2 and J^2(p + o_1 + ... + o_k):
        !       "4f6(7F1) 6s1/2(1/2)[3/2] 5d3/2(3/2)[0]".
        ! Both are defined by operators only, so they do not depend on the coupling order of the CSFs.
        ! The operators are built in the CSF basis of the block from one-electron operators (build_fast):
        ! O^2 = 2 O_{+1}^+ O_{+1} + O_z^2 + O_z (spherical O_{+1}; O = L, S, J restricted to a set of
        ! orbitals), so C^T O^2 C = 2 X^T X + Z^T Z + C^T Z with X = O_{+1} C on the determinants with
        ! 2M = Jm+2 and Z = O_z C. The one-electron elements are those of lsj (pconf plus_l, p0_l, plus_s,
        ! p0_s, copied in lsc_one; j = l + s), with the same radial approximation
        ! <P_{n l j=l-1/2}|P_{n l j=l+1/2}> = 1. CONF_CSF_COMP=3 builds L^2, S^2, L_p^2, S_p^2 instead from
        ! all determinant pairs with the two-electron formulas of lsj_det (lsc_term; slow, for checks).
        ! The operators are diagonalized one after the other in the eigenspaces of the previous ones;
        ! weights are summed over what remains degenerate (repeated terms with the same labels).
        ! L_p, S_p and the J-type operators conserve the occupations of o_1, o_2, ..., so they are built
        ! and stored per group of equal occupations; only L^2 and S^2 are full block matrices. Order:
        ! L_p^2, S_p^2 per group; LS = L^2, S^2 projected on each (L_p, S_p) eigenspace; J1j = the
        ! J-type operators per group, after L_p^2, S_p^2.
        ! Eigenvalues must be (2L)(2L+2) etc.: the largest deviation is printed, and so is the largest
        ! one-electron element of a group operator on a move between different groups (must vanish).
        ! CONF_CSF_COMP=0 switches it off; 2 (and 3) also list the dimension of every LS eigenspace and
        ! the time per block on stdout ("CSF_COMP LS block nCSF 2L 2S 2Lc 2Sc dim term").
        ! Terms per level: CONF_CSF_NTOP (default 5). Frees class_lab.
        ! Collective: the blocks are shared among the ranks (largest estimated cost first, to the least
        ! loaded rank); the master gathers the results and writes CSF.RES. The workers need ccj_module,
        ! so with CONF_CCJ_SHARED=0 (private copies, freed on the workers after FormH) the master does
        ! all blocks alone.
        ! Before the blocks start, comp_block_cost estimates the time (one core, x f_node) and the peak
        ! memory of every block. Memory: a block whose estimate exceeds 90% of CONF_MAX_BYTES_PER_CPU
        ! minus the largest resident size of any rank (H, Davidson arrays and ccj are still allocated)
        ! is skipped (no check if the variable is not set). Time: blocks above CONF_CSF_COMP_TMAX seconds
        ! (default 0 = no cap) are skipped. Skipped blocks are listed in CSF.RES with their weight per
        ! level; L, S for FINAL.RES then come from lsj unless the skipped weight is <= 1e-6 for every
        ! level. The other blocks go to the ranks by their estimated time; the master prints the slowest
        ! rank, the largest block and the sum. If the slowest rank exceeds CONF_CSF_COMP_TTOT seconds
        ! (default 1800; 0 = no limit) the composition is switched off (a note in CSF.RES; lsj gives
        ! L, S). CONF_CSF_COMP=2 also prints the estimate of every block next to its timers.
        Use env_var, Only : GetEnvInteger
        Use str_fmt, Only : FormattedMemSize
        Use mpi_f08
        Implicit None
        Integer, Intent(In) :: ncsf, nconf, mype, npes
        Integer(Kind=int64) :: mem_rss, mem_budget
        Real(dp) :: mem_blk
        Real(dp), Allocatable :: blk_skip(:), wskip(:), wblk(:,:)
        Integer :: nskip
        Character(Len=16) :: memS1, memS2
        ! time model (comp_block_cost): node factor f_node (full node against one core, empirical)
        ! and a fixed cost per block; the cap CONF_CSF_COMP_TMAX (s, 0 = none)
        Real(dp), Parameter :: f_node = 1.2d0, r_blk = 1.d-3
        Real(dp), Allocatable :: blk_tc(:,:), blk_t(:), blk_tskip(:)
        Real(dp) :: t_slow
        Integer :: tmax_comp, nskip_t, ttot_comp
        ! CONF_CSF_COMP=2: resident size at the start of the block and its largest value inside it
        ! (sampled where the temporaries of each phase are allocated), to check the memory estimate
        Integer(Kind=int64) :: rss_b0, rss_pk
        Real(dp), Allocatable :: blk_mem(:)
        Type :: t_lt
            Real(dp), Allocatable :: n(:,:)
        End Type
        Type(t_lt), Allocatable :: ltc(:,:)

        External :: DSYEV, DGEMM, DSYRK
        Integer, Parameter :: nch = 256, lstr = 200
        Integer :: icomp_on, nlev, j, i, k, ios, iu, idum, ntop, ib, nblk, nbk, a, b, ic, jc, ia
        Integer :: iconf, jconf, ndi, ndj, nci, ncj, n, n0, n1e, ncfg, op, mxsh, nsh, nmax_blk
        Integer :: n_par, l_par, q_par, g, ihead, nop, no, ngrp
        Integer, Allocatable :: sgn_n(:,:), sgn_q(:,:), nsg(:), ord(:), blk_first(:), blk_cfg(:), cfg_off(:)
        Integer, Allocatable :: csf_cfg(:), csf_ic(:), obo(:), otype(:), gcf(:), gs(:), gn(:), gfc(:), goff(:)
        Integer(Kind=int64), Allocatable :: hsh(:)
        Integer, Allocatable :: idet1(:), idet2(:)
        Real(dp), Allocatable :: cc(:,:), opf(:,:,:), opg(:,:), cb(:,:), y(:,:,:), aij(:,:,:), w1(:), wpar(:), wst(:,:)
        Real(dp), Allocatable :: pll(:,:), p0l(:,:), pls(:,:), p0s(:,:), wtop(:,:,:), wsum(:), wsum2(:), xl(:), xs(:), jjp(:)
        Real(type_real), Allocatable :: ccs(:)
        Real(type_real) :: ek, xj
        Real(dp) :: t(4), devmax, leakmax, tstart, tend, tb0, tb1, tb2, tmv, tmm, tx0, tx1
        Logical :: same, comp_off
        Character(Len=lstr), Allocatable :: stop_(:,:,:)
        Character(Len=lstr) :: str
        Character(Len=16) :: tstr
        Type :: t_dl
            Integer, Allocatable :: d(:,:)
        End Type
        Type(t_dl), Allocatable :: dl(:)
        Type :: t_gv
            ! eigenvectors of one group (columns over its CSFs), split into clusters st(k)..st(k)+ln(k)-1
            ! with labels lb(:,k)
            Real(dp), Allocatable :: v(:,:)
            Integer, Allocatable :: st(:), ln(:), lb(:,:)
            Integer :: ns = 0
        End Type
        Type(t_gv), Allocatable :: gv(:)
        Logical :: par
        Integer :: ierr, ir
        Integer, Allocatable :: own(:)
        Real(dp), Allocatable :: red(:), red2(:), wall(:)
        Character(Len=lstr), Allocatable :: sall(:,:,:,:)
        Character(Len=5), Parameter :: sname(3) = ['LS   ', 'J1j  ', 'J1j/p']

        If (Allocated(class_lab)) Deallocate(class_lab)
        par = npes > 1
        If (mype == 0) Then
            icomp_on = GetEnvInteger('CONF_CSF_COMP', 1)
            ntop = GetEnvInteger('CONF_CSF_NTOP', 5)
            If (ntop <= 0) ntop = 5
            tmax_comp = Max(GetEnvInteger('CONF_CSF_COMP_TMAX', 0), 0)
            ttot_comp = Max(GetEnvInteger('CONF_CSF_COMP_TTOT', 1800), 0)
            comp_note = ''
            If (icomp_on <= 0) comp_note = 'CONF_CSF_COMP=0'
        End If
        If (par) Then
            Call MPI_Bcast(icomp_on, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Bcast(ntop, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Bcast(tmax_comp, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Bcast(ttot_comp, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        End If
        If (icomp_on <= 0) Return
        ! the workers can take part only if they still have ccj_module (shared window)
        If (par) par = ccj_shared
        If (.not. par .and. mype /= 0) Return
        Call Cpu_time(tstart)

        ! level vectors in the CSF basis
        nlev = 0
        If (mype == 0) Then
            Open(unit=17,file='CONF.WFS',status='OLD',form='UNFORMATTED',iostat=ios)
            If (ios == 0) Then
                nlev = Min(Nlv, ncsf)
                Allocate(ccs(ncsf), cc(ncsf,nlev), jjp(nlev))
                Do j = 1, nlev
                    Read(17,iostat=ios) ek, xj, idum, (ccs(i),i=1,ncsf)
                    If (ios /= 0) Then
                        nlev = j - 1
                        Exit
                    End If
                    cc(:,j) = ccs
                    jjp(j) = Maxval(cc(:,j)**2)
                End Do
                Close(unit=17)
                Deallocate(ccs)
            End If
        End If
        If (par) Call MPI_Bcast(nlev, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        If (nlev == 0) Then
            If (Allocated(cc)) Deallocate(cc, jjp)
            If (mype == 0) comp_note = 'no level vectors in CONF.WFS'
            Return
        End If
        If (par) Then
            If (mype /= 0) Allocate(cc(ncsf,nlev), jjp(nlev))
            Call MPI_Bcast(cc, ncsf*nlev, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
            ! determinant generation (Ndet) on the workers: arrays that only the master has by now
            If (mype /= 0) Then
                If (Allocated(Nc0)) Then
                    If (Size(Nc0) /= Nc) Deallocate(Nc0)
                End If
                If (Allocated(Nvc)) Then
                    If (Size(Nvc) /= Nc) Deallocate(Nvc)
                End If
                If (Allocated(Nq0)) Then
                    If (Size(Nq0) /= Nsp) Deallocate(Nq0)
                End If
                If (.not. Allocated(Nc0)) Allocate(Nc0(Nc))
                If (.not. Allocated(Nvc)) Allocate(Nvc(Nc))
                If (.not. Allocated(Nq0)) Allocate(Nq0(Nsp))
            End If
            Call MPI_Bcast(Nc0, Nc, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Bcast(Nvc, Nc, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Bcast(Nq0, Nsp, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Bcast(Nf0, Ns, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        End If

        ! one-electron matrix elements of l+, l0, s+, s0 between the one-electron states (as in lsj)
        Allocate(pll(Nst,Nst), p0l(Nst,Nst), pls(Nst,Nst), p0s(Nst,Nst), w1(Nst), wpar(Nst))
        Do i = 1, Nst
            Do k = 1, Nst
                pll(i,k) = lsc_one(1, i, k)
                p0l(i,k) = lsc_one(2, i, k)
                pls(i,k) = lsc_one(3, i, k)
                p0s(i,k) = lsc_one(4, i, k)
            End Do
        End Do
        w1 = 1.d0

        ! nonrelativistic signature of every configuration with CSFs: (n, l, occupation) per n l shell,
        ! in the order of first appearance in the shell list
        mxsh = Maxval(nf_conf(1:nconf) - ni_conf(1:nconf) + 1)
        Allocate(sgn_n(2*mxsh,nconf), sgn_q(mxsh,nconf), nsg(nconf), hsh(nconf), ord(nconf))
        ncfg = 0
        ! (all configurations, also those without CSFs at this J: one-electron moves reach their determinants)
        Do iconf = 1, nconf
            nsh = 0
            Do i = ni_conf(iconf), nf_conf(iconf)
                k = nip(i)
                ia = 0
                Do b = 1, nsh
                    If (sgn_n(2*b-1,iconf) == Nn(k) .and. sgn_n(2*b,iconf) == Ll(k)) ia = b
                End Do
                If (ia == 0) Then
                    nsh = nsh + 1
                    sgn_n(2*nsh-1,iconf) = Nn(k)
                    sgn_n(2*nsh,iconf) = Ll(k)
                    sgn_q(nsh,iconf) = 0
                    ia = nsh
                End If
                sgn_q(ia,iconf) = sgn_q(ia,iconf) + nq(i)
            End Do
            nsg(iconf) = nsh
            ! order-independent hash of the multiset of (n, l, q)
            hsh(iconf) = 0_int64
            Do b = 1, nsh
                hsh(iconf) = hsh(iconf) + mix64(Int(sgn_n(2*b-1,iconf),int64)*1000003_int64 + &
                             Int(sgn_n(2*b,iconf),int64)*1009_int64 + Int(sgn_q(b,iconf),int64))
            End Do
            ncfg = ncfg + 1
            ord(ncfg) = iconf
        End Do
        Block
            Integer(Kind=int64), Allocatable :: hs(:)
            Allocate(hs(ncfg))
            hs = hsh(ord(1:ncfg))
            Call sort_hash(ncfg, hs, ord)
            Deallocate(hs)
        End Block

        ! blocks: runs of equal signature in the sorted list (equal hash checked shell by shell)
        Allocate(blk_first(ncfg+1), blk_cfg(ncfg))
        nblk = 0
        Do i = 1, ncfg
            same = .False.
            If (i > 1) same = same_sig(ord(i), ord(i-1))
            If (.not. same) Then
                nblk = nblk + 1
                blk_first(nblk) = i
            End If
            blk_cfg(i) = ord(i)
        End Do
        blk_first(nblk+1) = ncfg + 1
        ! a block may be split by a hash tie between different signatures; merge equal signatures that
        ! are not adjacent (rare) by a final pass that compares block heads
        Call merge_blocks()

        ! memory budget of one block, the same on every rank (see the header)
        mem_rss = rss_bytes()
        If (par) Then
            mem_budget = mem_rss
            Call MPI_Allreduce(mem_budget, mem_rss, 1, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, ierr)
        End If
        mem_budget = -1_int64
        If (memTotalPerCPU > 0) mem_budget = Max(memTotalPerCPU - mem_rss, 0_int64)
        ! the variable may not reach ranks on other nodes: the master's value for all
        If (par) Call MPI_Bcast(mem_budget, 1, MPI_INTEGER8, 0, MPI_COMM_WORLD, ierr)

        ! estimated time and memory of every block (comp_block_cost; the same on every rank). Blocks
        ! above the memory budget (blk_skip = bytes) or the time cap (blk_tskip = s) are skipped
        Allocate(blk_tc(3,nblk), blk_t(nblk), blk_tskip(nblk), blk_skip(nblk), blk_mem(nblk))
        Allocate(ltc(0:Maxval(Ll(1:Ns)),0:4*Maxval(Ll(1:Ns))+2))
        blk_tskip = 0.d0
        blk_skip = 0.d0
        Do ib = 1, nblk
            Call comp_block_cost(ib, blk_tc(:,ib), mem_blk)
            blk_mem(ib) = mem_blk
            blk_t(ib) = 0.d0
            If (Sum(blk_tc(:,ib)) > 0.d0) blk_t(ib) = f_node * Sum(blk_tc(:,ib)) + r_blk
            If (mem_budget >= 0 .and. mem_blk > 0.9d0*Real(mem_budget,dp)) Then
                blk_skip(ib) = mem_blk
            Else If (tmax_comp > 0 .and. blk_t(ib) > Real(tmax_comp,dp)) Then
                blk_tskip(ib) = blk_t(ib)
            End If
        End Do
        Deallocate(ltc)
        nskip_t = Count(blk_tskip > 0.d0)
        nskip = nskip_t + Count(blk_skip > 0.d0)

        ! owner rank of every block: largest estimated time first to the least loaded rank (the same on
        ! every rank); skipped blocks are left out
        Allocate(own(nblk))
        own = 0
        t_slow = Sum(blk_t, Mask=blk_tskip <= 0.d0 .and. blk_skip <= 0.d0)
        If (par) Then
            Block
                Real(dp) :: cost(nblk), load(0:npes-1)
                Logical :: taken(nblk)
                Integer :: kb
                cost = Merge(blk_t, 0.d0, blk_tskip <= 0.d0 .and. blk_skip <= 0.d0)
                load = 0.d0
                taken = .False.
                Do kb = 1, nblk
                    ib = Maxloc(cost, 1, Mask=.not. taken)
                    taken(ib) = .True.
                    ir = Minloc(load, 1) - 1
                    own(ib) = ir
                    load(ir) = load(ir) + cost(ib)
                End Do
                t_slow = Maxval(load)
            End Block
        End If
        ! the whole composition is switched off above CONF_CSF_COMP_TTOT (s on the slowest rank)
        comp_off = (ttot_comp > 0 .and. t_slow > Real(ttot_comp,dp))
        If (mype == 0) Then
            ! estimate of the blocks that run (lines < 80 characters)
            ib = Maxloc(blk_t, 1, Mask=blk_tskip <= 0.d0 .and. blk_skip <= 0.d0)
            nbk = 0
            If (ib > 0) Then
                Do i = blk_first(ib), blk_first(ib+1)-1
                    nbk = nbk + ndcs(nc_neq(blk_cfg(i)))
                End Do
            End If
            Write(*,'(4X,A)') 'kCSF=3 composition estimate (rough): slowest rank '//Trim(fmt_t(t_slow))//','
            If (ib > 0) Write(*,'(4X,A,I0,A)') '        largest block '//Trim(fmt_t(blk_t(ib)))//' (', nbk, &
                ' CSFs), all blocks '//Trim(fmt_t(Sum(blk_t, Mask=blk_tskip <= 0.d0 .and. blk_skip <= 0.d0)))
            If (nskip > 0) Write(*,'(4X,A,I0,A,I0,A)') '        not counted: blocks skipped for memory ', &
                nskip-nskip_t, ', for time ', nskip_t, ' (see CSF.RES)'
            If (comp_off) Then
                Write(*,'(4X,A,I0,A)') '        above CONF_CSF_COMP_TTOT = ', ttot_comp, &
                    ' s: composition switched off'
                comp_note = 'composition estimate above CONF_CSF_COMP_TTOT'
                Open(newunit=iu,file='CSF.RES',status='UNKNOWN',position='APPEND',action='WRITE',iostat=ios)
                If (ios == 0) Then
                    Write(iu,'(/1X,A)') 'Level composition switched off: estimated '//Trim(fmt_t(t_slow))// &
                        ' on the slowest rank'
                    Write(iu,'(1X,A,I0,A)') 'exceeds CONF_CSF_COMP_TTOT = ', ttot_comp, &
                        ' s (0 = no limit). L, S of FINAL.RES from lsj.'
                    Close(iu)
                End If
            End If
        End If
        If (comp_off) Return

        Allocate(wtop(ntop,nlev,3), stop_(ntop,nlev,3), wsum(nlev), wsum2(nlev), xl(nlev), xs(nlev))
        wtop = -1.d0
        stop_ = ''
        wsum = 0.d0
        wsum2 = 0.d0
        xl = 0.d0
        xs = 0.d0
        devmax = 0.d0
        leakmax = 0.d0
        nmax_blk = 0
        Allocate(idet1(Ne), idet2(Ne))

        Do ib = 1, nblk
            ! CSFs of the block
            nbk = 0
            Do i = blk_first(ib), blk_first(ib+1)-1
                nbk = nbk + ndcs(nc_neq(blk_cfg(i)))
            End Do
            If (nbk == 0) Cycle
            nmax_blk = Max(nmax_blk, nbk)
            If (own(ib) /= mype) Cycle
            If (blk_tskip(ib) > 0.d0 .or. blk_skip(ib) > 0.d0) Cycle
            If (icomp_on >= 2) Then
                rss_b0 = rss_bytes()
                rss_pk = rss_b0
            End If
            ihead = blk_cfg(blk_first(ib))

            ! parent shell p: the open n l shell of lowest orbital index (else the shell of lowest index)
            Call parent_of(ihead, n_par, l_par, q_par)
            ! other relativistic subshells of the block, in orbital order
            Block
                Logical :: used(Ns)
                used = .False.
                Do a = blk_first(ib), blk_first(ib+1)-1
                    Do i = ni_conf(blk_cfg(a)), nf_conf(blk_cfg(a))
                        k = nip(i)
                        If (.not. (Nn(k) == n_par .and. Ll(k) == l_par)) used(k) = .True.
                    End Do
                End Do
                no = Count(used)
                Allocate(obo(no))
                no = 0
                Do k = 1, Ns
                    If (used(k)) Then
                        no = no + 1
                        obo(no) = k
                    End If
                End Do
            End Block
            ! operators: 1 L, 2 S (all), 3 L_p, 4 S_p, 5 J_p, 5+k J_{o_k}, 5+no+k J(p+o_1..o_k), k < no
            nop = 5 + no + Max(no-1, 0)
            Allocate(otype(nop), wst(Nst,nop))
            otype(1:5) = [1, 2, 1, 2, 3]
            otype(6:nop) = 3
            Do i = 1, Nst
                k = Nh(i)
                wpar(i) = Merge(1.d0, 0.d0, Nn(k) == n_par .and. Ll(k) == l_par)
                wst(i,1:2) = 1.d0
                wst(i,3:5) = wpar(i)
                Do a = 1, no
                    wst(i,5+a) = Merge(1.d0, 0.d0, k == obo(a))
                End Do
                Do a = 1, no-1
                    wst(i,5+no+a) = Merge(1.d0, 0.d0, wpar(i) > 0.d0 .or. Any(obo(1:a) == k))
                End Do
            End Do

            ! groups: equal occupations of the subshells o_1..o_no. L_p, S_p and the J-type operators
            ! conserve them, so their matrices are stored per group; the configurations of the block are
            ! reordered group by group, so that every group is a contiguous range of the block CSFs
            Block
                Integer, Allocatable :: okc(:,:), gtmp(:), cfgs(:)
                Integer :: nbq_, q0_, p_, r_
                q0_ = blk_first(ib) - 1
                nbq_ = blk_first(ib+1) - blk_first(ib)
                Allocate(okc(no,nbq_), gtmp(nbq_), cfgs(nbq_), gcf(blk_first(ib):blk_first(ib+1)-1))
                Do p_ = 1, nbq_
                    Do a = 1, no
                        okc(a,p_) = occ_of(blk_cfg(q0_+p_), obo(a))
                    End Do
                End Do
                gtmp = 0
                ngrp = 0
                Do p_ = 1, nbq_
                    If (gtmp(p_) /= 0) Cycle
                    ngrp = ngrp + 1
                    gtmp(p_) = ngrp
                    Do r_ = p_+1, nbq_
                        If (gtmp(r_) == 0) Then
                            If (All(okc(:,r_) == okc(:,p_))) gtmp(r_) = ngrp
                        End If
                    End Do
                End Do
                n = 0
                Do g = 1, ngrp
                    Do p_ = 1, nbq_
                        If (gtmp(p_) /= g) Cycle
                        n = n + 1
                        cfgs(n) = blk_cfg(q0_+p_)
                        gcf(q0_+n) = g
                    End Do
                End Do
                blk_cfg(q0_+1:q0_+nbq_) = cfgs
                Deallocate(okc, gtmp, cfgs)
            End Block

            Allocate(cfg_off(blk_first(ib):blk_first(ib+1)-1), csf_cfg(nbk), csf_ic(nbk))
            ! determinants of the block, in the (permuted) order of jbasis/ccj; Iarr is freed by now
            Allocate(dl(blk_first(ib):blk_first(ib+1)-1))
            Do i = blk_first(ib), blk_first(ib+1)-1
                Call conf_dets(blk_cfg(i), Ndc(blk_cfg(i)), dl(i)%d)
            End Do
            n = 0
            Do i = blk_first(ib), blk_first(ib+1)-1
                iconf = blk_cfg(i)
                cfg_off(i) = n
                Do ic = 1, ndcs(nc_neq(iconf))
                    n = n + 1
                    csf_cfg(n) = iconf
                    csf_ic(n) = ic
                End Do
            End Do
            ! CSF range of every group: gs(g)+1 .. gs(g)+gn(g); its matrices at opg(goff(g)+1:goff(g+1),.)
            Allocate(gs(ngrp), gn(ngrp), gfc(ngrp), goff(ngrp+1))
            gn = 0
            gs = -1
            Do i = blk_first(ib), blk_first(ib+1)-1
                g = gcf(i)
                If (gs(g) < 0) Then
                    gs(g) = cfg_off(i)
                    gfc(g) = blk_cfg(i)
                End If
                gn(g) = gn(g) + ndcs(nc_neq(blk_cfg(i)))
            End Do
            goff(1) = 0
            Do g = 1, ngrp
                goff(g+1) = goff(g) + gn(g)**2
            End Do
            ! level vectors on the block CSFs
            Allocate(cb(nbk,nlev))
            Do n = 1, nbk
                cb(n,:) = cc(mdcs(csf_cfg(n)) + csf_ic(n), :)
            End Do

            ! operators in the CSF basis of the block, in units of 4 (eigenvalues (2x)(2x+2)):
            ! opf(:,:,1:2) = L^2, S^2 (full); opg(:,op) for op = 3..nop (per group)
            Allocate(opf(nbk,nbk,2), opg(goff(ngrp+1),3:nop))
            opf = 0.d0
            opg = 0.d0
            Call Cpu_time(tb0)
            tmv = 0.d0
            tmm = 0.d0
            Call build_fast()
            If (icomp_on >= 3) Then
            ! CONF_CSF_COMP=3: L^2, S^2, L_p^2, S_p^2 again from all determinant pairs (lsj_det formulas)
            Do a = blk_first(ib), blk_first(ib+1)-1
                iconf = blk_cfg(a)
                ndi = Ndc(iconf)
                nci = ndcs(nc_neq(iconf))
                If (nci == 0) Cycle
                Do b = a, blk_first(ib+1)-1
                    jconf = blk_cfg(b)
                    ndj = Ndc(jconf)
                    ncj = ndcs(nc_neq(jconf))
                    If (ncj == 0) Cycle
                    Allocate(aij(nci,ncj,4), y(nch,ncj,4))
                    aij = 0.d0
                    Do n0 = 1, ndi, nch
                        n1e = Min(ndi, n0+nch-1)
                        y = 0.d0
                        Do n = n0, n1e
                            idet1 = dl(a)%d(:,n)
                            Do k = 1, ndj
                                idet2 = dl(b)%d(:,k)
                                Call lsc_det(idet1, idet2, t)
                                Do op = 1, 4
                                    If (t(op) == 0.d0) Cycle
                                    Do jc = 1, ncj
                                        y(n-n0+1,jc,op) = y(n-n0+1,jc,op) + t(op) * &
                                            ccj_module(iplace_cj(nc_neq(jconf)) + k + (jc-1)*ndj)
                                    End Do
                                End Do
                            End Do
                        End Do
                        Do op = 1, 4
                            Call DGEMM('T', 'N', nci, ncj, n1e-n0+1, 1.d0, &
                                       ccj_module(iplace_cj(nc_neq(iconf))+n0), ndi, y(1,1,op), nch, &
                                       1.d0, aij(1,1,op), nci)
                        End Do
                    End Do
                    Do op = 1, 2
                        opf(cfg_off(a)+1:cfg_off(a)+nci, cfg_off(b)+1:cfg_off(b)+ncj, op) = aij(:,:,op)
                        If (b /= a) opf(cfg_off(b)+1:cfg_off(b)+ncj, cfg_off(a)+1:cfg_off(a)+nci, op) = &
                            Transpose(aij(:,:,op))
                    End Do
                    Do op = 3, 4
                        If (gcf(a) == gcf(b)) Then
                            g = gcf(a)
                            Do jc = 1, ncj
                                Do ia = 1, nci
                                    opg(goff(g) + cfg_off(a)-gs(g) + ia + (cfg_off(b)-gs(g)+jc-1)*gn(g), op) = &
                                        aij(ia,jc,op)
                                    opg(goff(g) + cfg_off(b)-gs(g) + jc + (cfg_off(a)-gs(g)+ia-1)*gn(g), op) = &
                                        aij(ia,jc,op)
                                End Do
                            End Do
                        Else
                            leakmax = Max(leakmax, Maxval(Abs(aij(:,:,op))))
                        End If
                    End Do
                    Deallocate(aij, y)
                End Do
            End Do
            End If

            Call Cpu_time(tb1)
            ! ---- per group: L_p^2, S_p^2 (shared by LS and J1j)
            Allocate(gv(ngrp))
            Do g = 1, ngrp
                If (gn(g) == 0) Cycle
                Call group_start(g)
                Do op = 3, 4
                    Call refine_group(g, op)
                End Do
            End Do

            ! ---- LS: in every (L_p, S_p) eigenspace (spread over the groups), L^2 and then S^2
            Call ls_spaces()

            ! ---- J1j: per group, J_p^2, J_{o_k}^2 and the chain J^2(p+o_1..o_k)
            Block
                Integer :: gg, cl, nk, ik
                Integer :: okg(no)
                Real(dp), Allocatable :: z(:,:), wv(:), wk(:,:)
                Character(Len=lstr), Allocatable :: keys(:)
                Allocate(wv(nlev))
                Do gg = 1, ngrp
                    If (gn(gg) == 0) Cycle
                    Do op = 5, nop
                        Call refine_group(gg, op)
                    End Do
                    Do a = 1, no
                        okg(a) = occ_of(gfc(gg), obo(a))
                    End Do
                    ! J1j/p: the same weights summed over the parent term at fixed outer labels (one group
                    ! holds all parent terms of given outer occupations)
                    Allocate(keys(gv(gg)%ns), wk(nlev,gv(gg)%ns))
                    nk = 0
                    Do cl = 1, gv(gg)%ns
                        Allocate(z(gv(gg)%ln(cl),nlev))
                        Call DGEMM('T', 'N', gv(gg)%ln(cl), nlev, gn(gg), 1.d0, gv(gg)%v(1,gv(gg)%st(cl)), gn(gg), &
                                   cb(gs(gg)+1,1), nbk, 0.d0, z, gv(gg)%ln(cl))
                        Do j = 1, nlev
                            wv(j) = Sum(z(:,j)**2)
                        End Do
                        Deallocate(z)
                        Call j1j_string(okg, gv(gg)%lb(:,cl), str)
                        Call add_w(2, wv, str, 0, 0)
                        Call j1j_string(okg, gv(gg)%lb(:,cl), str, nopar=.True.)
                        ik = 0
                        Do k = 1, nk
                            If (keys(k) == str) ik = k
                        End Do
                        If (ik == 0) Then
                            nk = nk + 1
                            ik = nk
                            keys(ik) = str
                            wk(:,ik) = 0.d0
                        End If
                        wk(:,ik) = wk(:,ik) + wv
                        If (icomp_on >= 2) Write(*,'(A,I0,4(1X,I0),99(1X,I0))') 'CSF_COMP J1j ', ib, gv(gg)%ln(cl), &
                            l_par, q_par, no, (Ll(obo(k)), Jj(obo(k)), okg(k), k=1,no), gv(gg)%lb(3:nop,cl)
                    End Do
                    Do ik = 1, nk
                        Call add_w(3, wk(:,ik), keys(ik), 0, 0)
                    End Do
                    Deallocate(keys, wk)
                End Do
                Deallocate(wv)
            End Block
            Call Cpu_time(tb2)
            If (icomp_on >= 2) Write(*,'(A,I0,A,I0,A,I0,A,I0,A,F9.2,A,F8.2,A,F8.2,A,F9.2,A)') 'CSF_COMP block ', ib, ': ', &
                blk_first(ib+1)-blk_first(ib), ' configurations, ', nbk, ' CSFs, ', ngrp, &
                ' groups; operators ', tb1-tb0, ' s (moves ', tmv, ', products ', tmm, &
                '), diagonalization and weights ', tb2-tb1, ' s'
            If (icomp_on >= 2) Then
                Call FormattedMemSize(Int(blk_mem(ib), int64), memS1)
                Call FormattedMemSize(rss_pk - rss_b0, memS2)
                Write(*,'(A,I0,A,F9.2,A,F9.2,A,F9.2,A)') 'CSF_COMP estimate ', ib, ': moves ', &
                    blk_tc(1,ib), ', products ', blk_tc(2,ib), ', diagonalization ', blk_tc(3,ib), &
                    ' s (one core, no node factor); memory '//Trim(memS1)//', measured (RSS) '//Trim(memS2)
            End If
            Deallocate(opf, opg, gv, cb, gs, gn, gfc, goff, gcf, cfg_off, csf_cfg, csf_ic, dl, obo, otype, wst)
        End Do
        Call Cpu_time(tend)
        ! weight of the skipped blocks (memory or time) in every level (master)
        Allocate(wskip(nlev))
        wskip = 0.d0
        ! weight of every block (nonrelativistic configuration) in every level, skipped or not (master)
        If (mype == 0) Then
            Allocate(wblk(nblk,nlev))
            wblk = 0.d0
            Do ib = 1, nblk
                Do i = blk_first(ib), blk_first(ib+1)-1
                    iconf = blk_cfg(i)
                    Do ic = 1, ndcs(nc_neq(iconf))
                        wblk(ib,:) = wblk(ib,:) + cc(mdcs(iconf) + ic, 1:nlev)**2
                    End Do
                End Do
            End Do
        End If
        If (mype == 0 .and. nskip > 0) Then
            Do ib = 1, nblk
                If (blk_skip(ib) <= 0.d0 .and. blk_tskip(ib) <= 0.d0) Cycle
                Do i = blk_first(ib), blk_first(ib+1)-1
                    iconf = blk_cfg(i)
                    Do ic = 1, ndcs(nc_neq(iconf))
                        wskip(:) = wskip(:) + cc(mdcs(iconf) + ic, 1:nlev)**2
                    End Do
                End Do
            End Do
        End If

        ! results of all ranks to the master: sums, maxima, and the top terms of every rank
        If (par) Then
            n = 4*nlev + 3
            Allocate(red(n), red2(n))
            red(1:nlev) = wsum
            red(nlev+1:2*nlev) = wsum2
            red(2*nlev+1:3*nlev) = xl
            red(3*nlev+1:4*nlev) = xs
            Call MPI_Allreduce(red(1:4*nlev), red2(1:4*nlev), 4*nlev, MPI_DOUBLE_PRECISION, MPI_SUM, &
                               MPI_COMM_WORLD, ierr)
            red(4*nlev+1:n) = [devmax, leakmax, tend-tstart]
            Call MPI_Allreduce(red(4*nlev+1:n), red2(4*nlev+1:n), 3, MPI_DOUBLE_PRECISION, MPI_MAX, &
                               MPI_COMM_WORLD, ierr)
            wsum = red2(1:nlev)
            wsum2 = red2(nlev+1:2*nlev)
            xl = red2(2*nlev+1:3*nlev)
            xs = red2(3*nlev+1:4*nlev)
            devmax = red2(4*nlev+1)
            leakmax = red2(4*nlev+2)
            tstart = 0.d0
            tend = red2(4*nlev+3)
            k = ntop*nlev*3
            If (mype == 0) Then
                Allocate(wall(k*npes), sall(ntop,nlev,3,0:npes-1))
            Else
                Allocate(wall(1), sall(1,1,1,1))
            End If
            Call MPI_Gather(wtop, k, MPI_DOUBLE_PRECISION, wall, k, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
            Call MPI_Gather(stop_, k*lstr, MPI_CHARACTER, sall, k*lstr, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
            If (mype == 0) Then
                wtop = -1.d0
                stop_ = ''
                Do ir = 0, npes-1
                    Do a = 1, 3
                        Do j = 1, nlev
                            Do i = 1, ntop
                                t(1) = wall(ir*k + i + (j-1)*ntop + (a-1)*ntop*nlev)
                                If (t(1) < 0.d0) Exit
                                Call put_top(a, j, t(1), sall(i,j,a,ir))
                            End Do
                        End Do
                    End Do
                End Do
            End If
            Deallocate(red, red2, wall, sall)
        End If

        ! L, S of the levels for FINAL.RES (pconf skips lsj when they are there for all levels)
        If (mype == 0) Then
            If (Allocated(comp_ls)) Deallocate(comp_ls)
            ! <L^2>, <S^2> are sums over blocks: without the skipped ones only if their weight is negligible
            If (Maxval(wskip) > 1.d-6) comp_note = 'skipped blocks, see CSF.RES'
            If (Maxval(wskip) <= 1.d-6) Then
                Allocate(comp_ls(2,nlev))
                comp_ls(1,:) = 0.5d0*(Sqrt(xl(1:nlev)+1.d0)-1.d0)
                comp_ls(2,:) = 0.5d0*(Sqrt(xs(1:nlev)+1.d0)-1.d0)
            End If
        End If

        If (mype == 0) Then
        ! output, appended to CSF.RES
        Open(newunit=iu,file='CSF.RES',status='UNKNOWN',position='APPEND',action='WRITE',iostat=ios)
        If (ios /= 0) Then
            Write(*,'(4X,A)') 'WARNING: cannot open CSF.RES; level composition not written'
        Else
            Write(iu,'(/1X,A,I0,A)') 'Level composition in three coupling schemes (up to ', ntop, &
                ' terms per level;'
            Write(iu,'(1X,A)') 'legend at the end of the file)'
            Write(iu,'(1X,79("="))')
            Write(iu,'(1X,A5,A3,A10,2X,A)') 'basis', '#', 'weight', 'term'
            Do j = 1, nlev
                Write(iu,'(1X,79("-"))')
                t(1) = 0.5d0*(Sqrt(xl(j)+1.d0)-1.d0)
                t(2) = 0.5d0*(Sqrt(xs(j)+1.d0)-1.d0)
                ! LS term from the rounded L, S, as pconf's term() for FINAL.RES: 2S of the parity of 2J
                If (Mod(mj,2) == 0) Then
                    i = 2*Nint(t(2))
                Else
                    i = 2*Max(0, Nint(t(2)-0.5d0)) + 1
                End If
                If (wskip(j) > 1.d-6) Then
                    ! <L^2>, <S^2> miss the skipped blocks
                    Write(iu,'(1X,A,I0,A,ES8.1,A)') 'level ', j, '   L, S incomplete: skipped weight ', wskip(j), &
                        ' (see below)'
                Else
                    Write(iu,'(1X,A,I0,A,F10.6,A,F10.6,3X,A)') 'level ', j, '   L =', t(1), '   S =', t(2), &
                        Trim(term_str(2*Nint(t(1)), i, mj))
                End If
                Call write_conf_weights(iu, j)
                Do a = 1, 3
                    Do i = 1, ntop
                        If (wtop(i,j,a) < 0.d0) Exit
                        ! the scheme name only on its first row
                        Write(str,'(1X,A5,I3,F10.6,2X)') Merge(sname(a), '     ', i == 1), i, wtop(i,j,a)
                        Call write_wrapped(iu, str(1:21), Trim(stop_(i,j,a)))
                    End Do
                End Do
                t(1) = jjp(j)
                t(2) = Max(wtop(1,j,2),0.d0)
                t(3) = Max(wtop(1,j,1),0.d0)
                i = Maxloc(t(1:3), 1)
                Write(iu,'(1X,A,F7.4,A,F7.4,A,F7.4,3X,A)') 'purity: jj', t(1), '   J1j', t(2), &
                    '   LS', t(3), '-> '//Trim(Merge('jj ', Merge('J1j', 'LS ', i == 2), i == 1))
            End Do
            Write(iu,'(1X,79("="))')
            Write(iu,'(1X,A,I0,A,I0,A)') 'blocks (nonrelativistic configurations): ', nblk, ', largest ', &
                nmax_blk, ' CSFs'
            Write(iu,'(1X,A,ES9.2,A,ES9.2)') 'max |eigenvalue - integer value| = ', devmax, &
                ';  max J1j leakage = ', leakmax
            Write(iu,'(1X,A,ES9.2,A,ES9.2)') 'max |sum of weights - 1|: LS ', Maxval(Abs(wsum(1:nlev)-1.d0)), &
                ',  J1j ', Maxval(Abs(wsum2(1:nlev)-1.d0))
            If (nskip > 0) Call write_skipped(iu)
            Write(iu,'(1X,79("="))')
            Write(iu,'(1X,A)') 'Legend of the level composition'
            Write(iu,'(1X,A)') 'parent = the open n l shell of lowest orbital index of each configuration'
            Write(iu,'(1X,A)') 'jj   : the kCSF=3 CSFs themselves, see the first table'
            Write(iu,'(1X,A)') 'LS   : total L and S, with the LS term of the parent shell in parentheses'
            Write(iu,'(1X,A)') 'J1j  : the parent LS coupled to its J_p; the other subshells in orbital'
            Write(iu,'(1X,A)') '       order, (J_k) and [J of all subshells up to k] as in the first table'
            Write(iu,'(1X,A)') 'J1j/p: J1j weights summed over the parent term L_p S_p J_p (J_p too);'
            Write(iu,'(1X,A)') '       the other subshells keep their labels, (J_k) and [..]'
            Write(iu,'(1X,A)') 'conf : weights of the nonrelativistic configurations (sums over their'
            Write(iu,'(1X,A)') '       CSFs, skipped blocks included), largest first'
            ! examples from this run: the leading LS and J1j terms of level 1
            If (wtop(1,1,1) >= 0.d0) Call write_wrapped(iu, ' e.g. LS : ', Trim(stop_(1,1,1)))
            If (wtop(1,1,2) >= 0.d0) Call write_wrapped(iu, ' e.g. J1j: ', Trim(stop_(1,1,2)))
            Write(iu,'(1X,A)') 'Weights within a scheme sum to 1 (checked in the summary). purity = largest'
            Write(iu,'(1X,A)') 'weight of a scheme (jj: the leading CSF of the first table); the scheme with'
            Write(iu,'(1X,A)') 'the largest purity is marked "->". L, S = effective values from <L^2>,'
            Write(iu,'(1X,A)') '<S^2>, as in FINAL.RES. Same radial approximation as lsj (KLSJ=1):'
            Write(iu,'(1X,A)') 'equal radial functions for j = l -+ 1/2. CONF_CSF_COMP=0: no composition.'
            Write(iu,'(1X,A)') '# = rank of the term within its scheme. The term after L, S in the level'
            Write(iu,'(1X,A)') 'line is that of FINAL.RES: L and S rounded, 2S+1 odd for integer J and'
            Write(iu,'(1X,A)') 'even for half-integer J.'
            Close(iu)
        End If
        ! two lines of < 80 characters; numbers without padding
        Write(*,'(4X,A,I0,A)') 'kCSF=3: LS/J1j composition of ', nlev, ' levels written to CSF.RES'
        Write(str,'(ES9.2)') devmax
        Write(tstr,'(F12.1)') tend-tstart
        Write(*,'(4X,A,I0,A,I0,A)') '        ', nblk, ' blocks on ', Merge(npes, 1, par), &
            ' ranks, max |eig-int| = '//Trim(Adjustl(str))//', slowest rank '//Trim(Adjustl(tstr))//' s'
        If (devmax > 1.d-6 .or. leakmax > 1.d-6) Write(*,'(4X,A,2ES10.2)') &
            'WARNING: csf_composition: non-integer L^2/S^2 eigenvalues or J1j leakage:', devmax, leakmax
        If (nskip > 0) Then
            Write(str,'(ES8.1)') Maxval(wskip)
            Write(*,'(4X,A,I0,A,I0,A,I0,A)') 'WARNING: csf_composition: skipped blocks: ', nskip, &
                ' (memory ', nskip-nskip_t, ', time ', nskip_t, '),'
            Write(*,'(4X,A)') 'largest weight in a level '//Trim(Adjustl(str))//'; see CSF.RES'
        End If
        If (mem_budget < 0) Write(*,'(4X,A)') 'csf_composition: CONF_MAX_BYTES_PER_CPU not set, no memory check'
        End If

        Deallocate(cc, jjp, pll, p0l, pls, p0s, w1, wpar, sgn_n, sgn_q, nsg, hsh, ord, blk_first, blk_cfg, own)
        Deallocate(wtop, stop_, wsum, wsum2, xl, xs, idet1, idet2, blk_skip, wskip, blk_tc, blk_t, blk_tskip, blk_mem)
        If (Allocated(wblk)) Deallocate(wblk)

    Contains

        Integer(Kind=int64) Function mix64(x)
            ! splitmix64 finalizer (wrapping arithmetic on the bit pattern)
            Integer(Kind=int64), Intent(In) :: x
            Integer(Kind=int64) :: z
            z = x + 7046029254386353131_int64
            z = Ieor(z, Shiftr(z, 30))
            z = z * (-4658895280553007687_int64)
            z = Ieor(z, Shiftr(z, 27))
            z = z * (-7723592293110705685_int64)
            mix64 = Ieor(z, Shiftr(z, 31))
        End Function mix64

        Subroutine nr_name(iconf_, s)
            ! "4f13 6s2": n l shells of configuration iconf_ in orbital order, occupations summed over j
            Integer, Intent(In) :: iconf_
            Character(Len=*), Intent(Out) :: s
            Integer :: r_, kk, qq
            Logical :: done(Ns)
            Character(Len=16) :: tok
            s = ''
            done = .False.
            Do kk = 1, Ns
                If (done(kk)) Cycle
                If (.not. Any(nip(ni_conf(iconf_):nf_conf(iconf_)) == kk)) Cycle
                Do r_ = kk, Ns
                    If (Nn(r_) == Nn(kk) .and. Ll(r_) == Ll(kk)) done(r_) = .True.
                End Do
                qq = 0
                Do r_ = 1, nsg(iconf_)
                    If (sgn_n(2*r_-1,iconf_) == Nn(kk) .and. sgn_n(2*r_,iconf_) == Ll(kk)) qq = sgn_q(r_,iconf_)
                End Do
                If (qq == 0) Cycle
                Write(tok,'(I0,A1)') Nn(kk), OrbLabels(Ll(kk)+1)
                If (qq > 1) Write(tok,'(A,I0)') Trim(tok), qq
                s = Trim(s)//' '//tok
            End Do
            s = AdjustL(s)
        End Subroutine nr_name

        Subroutine write_conf_weights(iu_, j_)
            ! "conf :  0.9407 4f13 6s2;  0.0402 4f13 6p2; ...": the ntop largest block weights of level j_
            ! (>= 5e-5), as many as fit in one line of 80 characters
            Integer, Intent(In) :: iu_, j_
            Integer :: k_, ib_
            Logical :: used_(nblk)
            Character(Len=lstr) :: nm_
            Character(Len=4*lstr) :: line_
            Character(Len=8) :: w_
            used_ = .False.
            line_ = ''
            Do k_ = 1, Min(ntop, nblk)
                ib_ = Maxloc(wblk(:,j_), 1, Mask=.not. used_)
                used_(ib_) = .True.
                If (wblk(ib_,j_) < 5.d-5) Exit
                Call nr_name(Minval(blk_cfg(blk_first(ib_):blk_first(ib_+1)-1)), nm_)
                Write(w_,'(F6.4)') wblk(ib_,j_)
                If (7 + Len_Trim(line_) + 1 + 2 + Len_Trim(w_) + 1 + Len_Trim(nm_) > 80) Exit
                If (k_ > 1) line_ = Trim(line_)//';'
                line_ = Trim(line_)//'  '//Trim(w_)//' '//Trim(nm_)
            End Do
            If (Len_Trim(line_) > 0) Write(iu_,'(A)') ' conf :'//Trim(line_)
        End Subroutine write_conf_weights

        Subroutine write_skipped(iu_)
            ! the blocks skipped for memory or time, with their weight per level (master, CSF.RES)
            Integer, Intent(In) :: iu_
            Integer :: ib_, r_, nb_, j_, c1_
            Real(dp) :: w_(nlev)
            Character(Len=lstr) :: s_
            Write(iu_,'(1X,79("="))')
            Write(iu_,'(1X,A,I0,A,I0,A,I0,A)') 'WARNING: skipped blocks: ', nskip, ' (memory ', nskip-nskip_t, &
                ', time ', nskip_t, ').'
            If (nskip > nskip_t) Then
                Call FormattedMemSize(mem_budget, memS1)
                Write(iu_,'(1X,A)') 'memory: the matrices of the block need more than 90% of'
                Write(iu_,'(1X,A)') 'CONF_MAX_BYTES_PER_CPU - largest resident size of a rank = '//Trim(memS1)//'.'
            End If
            If (nskip_t > 0) Write(iu_,'(1X,A,I0,A)') &
                'time: the estimated time of the block exceeds CONF_CSF_COMP_TMAX = ', tmax_comp, ' s.'
            Write(iu_,'(1X,A)') 'Their weight is missing from the level sums above.'
            Write(iu_,'(1X,A)') ' first conf    CSFs  mem./time  max weight  configuration'
            Do ib_ = 1, nblk
                If (blk_skip(ib_) <= 0.d0 .and. blk_tskip(ib_) <= 0.d0) Cycle
                nb_ = 0
                w_ = 0.d0
                c1_ = Huge(1)
                Do r_ = blk_first(ib_), blk_first(ib_+1)-1
                    c1_ = Min(c1_, blk_cfg(r_))
                    nb_ = nb_ + ndcs(nc_neq(blk_cfg(r_)))
                    Do j_ = 1, ndcs(nc_neq(blk_cfg(r_)))
                        w_ = w_ + cc(mdcs(blk_cfg(r_)) + j_, 1:nlev)**2
                    End Do
                End Do
                If (blk_tskip(ib_) > 0.d0) Then
                    memS2 = fmt_t(blk_tskip(ib_))
                Else
                    Call FormattedMemSize(Int(blk_skip(ib_), int64), memS2)
                End If
                Call nr_name(c1_, s_)
                Write(str,'(I11,I8,A11,ES12.2,2X)') c1_, nb_, Trim(memS2), Maxval(w_)
                Call write_wrapped(iu_, str(1:44), Trim(s_))
            End Do
            If (Maxval(wskip) > 1.d-6) Then
                Write(iu_,'(1X,A)') 'Skipped weight > 1e-6: L, S of FINAL.RES are taken from lsj.'
            Else
                Write(iu_,'(1X,A)') 'Skipped weight <= 1e-6 in every level: L, S as above.'
            End If
        End Subroutine write_skipped

        Logical Function same_sig(i1, i2)
            Integer, Intent(In) :: i1, i2
            Integer :: p, r
            Logical :: found
            same_sig = nsg(i1) == nsg(i2)
            If (.not. same_sig) Return
            Do p = 1, nsg(i1)
                found = .False.
                Do r = 1, nsg(i2)
                    If (sgn_n(2*p-1,i1) == sgn_n(2*r-1,i2) .and. sgn_n(2*p,i1) == sgn_n(2*r,i2) .and. &
                        sgn_q(p,i1) == sgn_q(r,i2)) found = .True.
                End Do
                If (.not. found) Then
                    same_sig = .False.
                    Return
                End If
            End Do
        End Function same_sig

        Subroutine merge_blocks()
            ! join blocks with equal signatures (only needed after a hash collision inside a run)
            Integer :: p, r, s, nb2
            Integer, Allocatable :: tag(:), nf(:), ncf(:)
            Logical :: any_merge
            Allocate(tag(nblk))
            any_merge = .False.
            Do p = 1, nblk
                tag(p) = p
                Do r = 1, p-1
                    If (tag(r) /= r) Cycle
                    If (hsh(blk_cfg(blk_first(r))) /= hsh(blk_cfg(blk_first(p)))) Cycle
                    If (same_sig(blk_cfg(blk_first(r)), blk_cfg(blk_first(p)))) Then
                        tag(p) = r
                        any_merge = .True.
                        Exit
                    End If
                End Do
            End Do
            If (.not. any_merge) Then
                Deallocate(tag)
                Return
            End If
            Allocate(nf(ncfg), ncf(nblk+1))
            s = 0
            nb2 = 0
            Do p = 1, nblk
                If (tag(p) /= p) Cycle
                nb2 = nb2 + 1
                ncf(nb2) = s + 1
                Do r = p, nblk
                    If (tag(r) /= p) Cycle
                    Do i = blk_first(r), blk_first(r+1)-1
                        s = s + 1
                        nf(s) = blk_cfg(i)
                    End Do
                End Do
            End Do
            ncf(nb2+1) = s + 1
            nblk = nb2
            blk_cfg(1:ncfg) = nf(1:ncfg)
            blk_first(1:nblk+1) = ncf(1:nblk+1)
            Deallocate(tag, nf, ncf)
        End Subroutine merge_blocks

        Subroutine refine(nn_, aop, iop, v, ngr, gst, gln, lb)
            ! splits every group of columns of v (orthonormal) into eigenspaces of v_g^T aop v_g;
            ! eigenvalue (2x)(2x+2) gives label lb(iop,.) = 2x, the deviation goes into devmax
            Integer, Intent(In) :: nn_, iop
            Real(dp), Intent(In), Contiguous :: aop(:,:)
            Real(dp), Intent(InOut), Contiguous :: v(:,:)
            Integer, Intent(InOut) :: ngr, gst(:), gln(:), lb(:,:)
            Integer :: gq, mg, s1, nnew, p, info, lwork, i0, x2
            Integer, Allocatable :: nst_(:), nln(:), nlb(:,:)
            Real(dp), Allocatable :: tt(:,:), bb(:,:), ev(:), work(:)
            Real(dp) :: xm
            Allocate(nst_(nn_), nln(nn_), nlb(Size(lb,1),nn_))
            nnew = 0
            Do gq = 1, ngr
                s1 = gst(gq)
                mg = gln(gq)
                Allocate(tt(nn_,mg), bb(mg,mg), ev(mg))
                Call DGEMM('N', 'N', nn_, mg, nn_, 1.d0, aop, nn_, v(1,s1), nn_, 0.d0, tt, nn_)
                Call DGEMM('T', 'N', mg, mg, nn_, 1.d0, v(1,s1), nn_, tt, nn_, 0.d0, bb, mg)
                lwork = -1
                Allocate(work(1))
                Call DSYEV('V', 'U', mg, bb, mg, ev, work, lwork, info)
                lwork = Max(1, Int(work(1)))
                Deallocate(work)
                Allocate(work(lwork))
                Call DSYEV('V', 'U', mg, bb, mg, ev, work, lwork, info)
                Deallocate(work)
                If (info /= 0) Write(*,'(4X,A,I0)') 'WARNING: csf_composition: DSYEV info = ', info
                Call DGEMM('N', 'N', nn_, mg, mg, 1.d0, v(1,s1), nn_, bb, mg, 0.d0, tt, nn_)
                v(:,s1:s1+mg-1) = tt
                ! clusters of equal eigenvalue (distinct values differ by >= 3)
                i0 = 1
                Do p = 2, mg+1
                    If (p <= mg) Then
                        If (ev(p) - ev(p-1) < 0.5d0) Cycle
                    End If
                    xm = Sum(ev(i0:p-1)) / (p-i0)
                    x2 = Nint(Sqrt(Max(xm,0.d0)+1.d0) - 1.d0)
                    devmax = Max(devmax, Maxval(Abs(ev(i0:p-1) - Real(x2*(x2+2),dp))))
                    nnew = nnew + 1
                    nst_(nnew) = s1 + i0 - 1
                    nln(nnew) = p - i0
                    nlb(:,nnew) = lb(:,gq)
                    nlb(iop,nnew) = x2
                    i0 = p
                End Do
                Call rss_mark()
                Deallocate(tt, bb, ev)
            End Do
            ngr = nnew
            gst(1:nnew) = nst_(1:nnew)
            gln(1:nnew) = nln(1:nnew)
            lb(:,1:nnew) = nlb(:,1:nnew)
            Deallocate(nst_, nln, nlb)
        End Subroutine refine

        Subroutine group_start(g_)
            ! eigenvector state of group g_: the identity, one cluster, no labels
            Integer, Intent(In) :: g_
            Integer :: r_
            Allocate(gv(g_)%v(gn(g_),gn(g_)), gv(g_)%st(gn(g_)), gv(g_)%ln(gn(g_)), gv(g_)%lb(nop,gn(g_)))
            gv(g_)%v = 0.d0
            Do r_ = 1, gn(g_)
                gv(g_)%v(r_,r_) = 1.d0
            End Do
            gv(g_)%lb = 0
            gv(g_)%ns = 1
            gv(g_)%st(1) = 1
            gv(g_)%ln(1) = gn(g_)
        End Subroutine group_start

        Subroutine refine_group(g_, op_)
            ! split the clusters of group g_ by operator op_ (stored per group)
            Integer, Intent(In) :: g_, op_
            Real(dp), Allocatable :: sub(:,:)
            sub = Reshape(opg(goff(g_)+1:goff(g_+1),op_), [gn(g_), gn(g_)])
            Call refine(gn(g_), sub, op_, gv(g_)%v, gv(g_)%ns, gv(g_)%st, gv(g_)%ln, gv(g_)%lb)
            Deallocate(sub)
        End Subroutine refine_group

        Subroutine ls_spaces()
            ! LS eigenspaces. For every (L_p, S_p) label: W = the group eigenvectors with that label, as
            ! columns over the block CSFs (block-sparse, one group per column); L^2 and S^2 are projected
            ! on W (W^T L^2 W, cost ~ 2 nbk sum_g gn(g)^2 per operator over all labels) and refined there
            Integer :: npair, p_, r_, m, g_, s_, l_, nq_, cl, lv, nm, mr
            Integer, Allocatable :: pg(:), pc(:), mem(:), moff(:), qst(:), qln(:), qlb(:,:)
            Logical, Allocatable :: done_(:)
            Real(dp), Allocatable :: tm(:,:), ml(:,:,:), yw(:,:), q(:,:), z(:,:), wv(:)
            npair = 0
            Do g_ = 1, ngrp
                If (gn(g_) > 0) npair = npair + gv(g_)%ns
            End Do
            Allocate(pg(npair), pc(npair), done_(npair), mem(npair), moff(npair+1), wv(nlev))
            npair = 0
            Do g_ = 1, ngrp
                If (gn(g_) == 0) Cycle
                Do cl = 1, gv(g_)%ns
                    npair = npair + 1
                    pg(npair) = g_
                    pc(npair) = cl
                End Do
            End Do
            done_ = .False.
            Do p_ = 1, npair
                If (done_(p_)) Cycle
                nm = 0
                m = 0
                Do r_ = p_, npair
                    If (done_(r_)) Cycle
                    If (gv(pg(r_))%lb(3,pc(r_)) /= gv(pg(p_))%lb(3,pc(p_))) Cycle
                    If (gv(pg(r_))%lb(4,pc(r_)) /= gv(pg(p_))%lb(4,pc(p_))) Cycle
                    done_(r_) = .True.
                    nm = nm + 1
                    mem(nm) = r_
                    moff(nm) = m
                    m = m + gv(pg(r_))%ln(pc(r_))
                End Do
                moff(nm+1) = m
                Allocate(tm(nbk,m), ml(m,m,2), yw(m,nlev), q(m,m), qst(m), qln(m), qlb(4,m))
                Do l_ = 1, 2
                    ! tm = O W, then ml = W^T tm
                    Do r_ = 1, nm
                        g_ = pg(mem(r_))
                        s_ = gv(g_)%st(pc(mem(r_)))
                        mr = moff(r_+1) - moff(r_)
                        Call DGEMM('N', 'N', nbk, mr, gn(g_), 1.d0, opf(1,gs(g_)+1,l_), nbk, &
                                   gv(g_)%v(1,s_), gn(g_), 0.d0, tm(1,moff(r_)+1), nbk)
                    End Do
                    Do r_ = 1, nm
                        g_ = pg(mem(r_))
                        s_ = gv(g_)%st(pc(mem(r_)))
                        mr = moff(r_+1) - moff(r_)
                        Call DGEMM('T', 'N', mr, m, gn(g_), 1.d0, gv(g_)%v(1,s_), gn(g_), &
                                   tm(gs(g_)+1,1), nbk, 0.d0, ml(moff(r_)+1,1,l_), m)
                    End Do
                End Do
                ! level amplitudes on W
                Do r_ = 1, nm
                    g_ = pg(mem(r_))
                    s_ = gv(g_)%st(pc(mem(r_)))
                    mr = moff(r_+1) - moff(r_)
                    Call DGEMM('T', 'N', mr, nlev, gn(g_), 1.d0, gv(g_)%v(1,s_), gn(g_), &
                               cb(gs(g_)+1,1), nbk, 0.d0, yw(moff(r_)+1,1), m)
                End Do
                q = 0.d0
                Do r_ = 1, m
                    q(r_,r_) = 1.d0
                End Do
                nq_ = 1
                qst(1) = 1
                qln(1) = m
                qlb = 0
                qlb(3,1) = gv(pg(p_))%lb(3,pc(p_))
                qlb(4,1) = gv(pg(p_))%lb(4,pc(p_))
                Call refine(m, ml(:,:,1), 1, q, nq_, qst, qln, qlb)
                Call refine(m, ml(:,:,2), 2, q, nq_, qst, qln, qlb)
                Do cl = 1, nq_
                    Allocate(z(qln(cl),nlev))
                    Call DGEMM('T', 'N', qln(cl), nlev, m, 1.d0, q(1,qst(cl)), m, yw, m, 0.d0, z, qln(cl))
                    Do lv = 1, nlev
                        wv(lv) = Sum(z(:,lv)**2)
                    End Do
                    Deallocate(z)
                    Call ls_string(ihead, qlb(1:4,cl), str)
                    Call add_w(1, wv, str, qlb(1,cl), qlb(2,cl))
                    If (icomp_on >= 2) Write(*,'(A,I0,1X,I0,5(1X,I0),2X,A)') 'CSF_COMP LS ', ib, nbk, &
                        qlb(1:4,cl), qln(cl), Trim(str)
                End Do
                Call rss_mark()
                Deallocate(tm, ml, yw, q, qst, qln, qlb)
            End Do
            Deallocate(pg, pc, done_, mem, moff, wv)
        End Subroutine ls_spaces

        Subroutine add_w(isch, wv, lstr_, x2l, x2s)
            ! weights wv(1:nlev) of one term (isch = 1 LS, with 2L = x2l, 2S = x2s; 2 J1j; 3 J1j summed
            ! over the parent term)
            Integer, Intent(In) :: isch, x2l, x2s
            Real(dp), Intent(In) :: wv(:)
            Character(Len=*), Intent(In) :: lstr_
            Integer :: lv
            Do lv = 1, nlev
                If (isch == 1) Then
                    wsum(lv) = wsum(lv) + wv(lv)
                    xl(lv) = xl(lv) + wv(lv) * x2l*(x2l+2)
                    xs(lv) = xs(lv) + wv(lv) * x2s*(x2s+2)
                Else If (isch == 2) Then
                    wsum2(lv) = wsum2(lv) + wv(lv)
                End If
                Call put_top(isch, lv, wv(lv), lstr_)
            End Do
        End Subroutine add_w

        Subroutine put_top(isch, lv, wv, lstr_)
            Integer, Intent(In) :: isch, lv
            Real(dp), Intent(In) :: wv
            Character(Len=*), Intent(In) :: lstr_
            Integer :: p
            If (wv <= wtop(ntop,lv,isch)) Return
            p = ntop
            Do While (p > 1)
                If (wtop(p-1,lv,isch) >= wv) Exit
                wtop(p,lv,isch) = wtop(p-1,lv,isch)
                stop_(p,lv,isch) = stop_(p-1,lv,isch)
                p = p - 1
            End Do
            wtop(p,lv,isch) = wv
            stop_(p,lv,isch) = lstr_
        End Subroutine put_top

        Subroutine rss_mark()
            ! CONF_CSF_COMP=2: largest resident size inside the current block
            If (icomp_on >= 2) rss_pk = Max(rss_pk, rss_bytes())
        End Subroutine rss_mark

        Subroutine parent_of(iconf_, np_, lp_, qp_)
            ! parent shell of configuration iconf_: the open n l shell of lowest orbital index (else the
            ! shell of lowest index); np_, lp_ = its n, l; qp_ = its nonrelativistic occupation
            Integer, Intent(In) :: iconf_
            Integer, Intent(Out) :: np_, lp_, qp_
            Integer :: i_, k_, r_
            k_ = 0
            Do i_ = ni_conf(iconf_), nf_conf(iconf_)
                If (shell_open(iconf_, nip(i_))) Then
                    If (k_ == 0) k_ = nip(i_)
                    If (k_ > 0) k_ = Min(k_, nip(i_))
                End If
            End Do
            If (k_ == 0) k_ = Minval(nip(ni_conf(iconf_):nf_conf(iconf_)))
            np_ = Nn(k_)
            lp_ = Ll(k_)
            qp_ = 0
            Do r_ = 1, nsg(iconf_)
                If (sgn_n(2*r_-1,iconf_) == np_ .and. sgn_n(2*r_,iconf_) == lp_) qp_ = sgn_q(r_,iconf_)
            End Do
        End Subroutine parent_of

        Subroutine comp_block_cost(ib_, tc_, mem_)
            ! Time model of block ib_: tc_ = (moves, products, diagonalization) in s on one core, without
            ! the node factor, and mem_ = its peak memory in bytes.
            ! Per configuration: d = determinants at M = J, c = CSFs, d - c = determinants at M = J+1.
            ! For every target t of build_fast (all configurations, at M = J+1 and M = J) with ndb > 0
            ! determinants and the sources s (with CSFs, <= one electron away; totc CSFs, totg of them in
            ! the group of t):
            !   moves    sum_s Ne d_s (c_s + k_mv)
            !   products ndb (totc^2 + totg^2 + nj c_t^2 (1 at J+1, 2 at J)) + ndb c_t (totc + totg) at J
            ! Diagonalizations: per group 8 gn^3 + 2 gn sum mL^2 + 4 sum mL^3 + nj (gn^3 + 2 gn sum m^2
            ! + 4 sum m^3), per (L_p, S_p) label 2 nbk G + 2 m G + 8 m^3 (G = sum_g gn m_g). The label
            ! dimensions m_g(L_p, S_p) are counted from the LS terms of the parent l^q and the J
            ! multiplicities of the other subshells of the group (scaled to gn if the block is incomplete);
            ! mL = sum over S_p. Rates fitted to per-block timers.
            ! Memory, in 8-byte words: opf (2 nbk^2), opg ((nop-2) sum gn^2), cb (nbk nlev) and the
            ! determinants of the block (Ne sum d integers) for the whole block, plus the larger of
            !   build_fast, per target: x (2 totc ndb), xc (2 totg ndb), xj (c_t ndb nj), sq (totc^2), dt;
            !   diagonalizations: the group eigenvectors (sum gn^2) and the larger of an LS label space
            !   (nbk m + 5 m^2 + m nlev) and a group refinement (4 gn^2: sub, its Reshape temporary, tt, bb).
            ! Times 1.1, plus 96 MiB for the allocator and the LAPACK/BLAS buffers: the resident-size
            ! increase measured per block (CONF_CSF_COMP=2) was up to 1.12 x the plain sum
            ! for blocks of several GiB and up to 80 MiB above it for blocks of 100-300 MiB.
            Integer, Intent(In) :: ib_
            Real(dp), Intent(Out) :: tc_(3), mem_
            Real(dp), Parameter :: r_mv = 2.5d-9, k_mv = 80.d0, r_pr = 8.2d-11, r_dg = 1.0d-10
            Integer :: nbq_, q0_, a_, b_, ns_, no_, ng_, g_, nj_, np_, lp_, qp_, ndb_, sp_, i_, k_, lx_, sx_
            Integer, Allocatable :: sub_(:), oc_(:,:), gr_(:), c_(:), d_(:), ob_(:), oj_(:), oq_(:)
            Real(dp), Allocatable :: gn_(:), md_(:,:), lm_(:,:), lg_(:,:), ml_(:)
            Real(dp) :: mv_, pr_, dg_, totc_, totg_, smv_, tot_, nbk_, gg_, wb_, wl_
            Logical, Allocatable :: used_(:)

            tc_ = 0.d0
            mem_ = 0.d0
            nbq_ = blk_first(ib_+1) - blk_first(ib_)
            q0_ = blk_first(ib_) - 1
            Allocate(c_(nbq_), d_(nbq_))
            Do a_ = 1, nbq_
                c_(a_) = ndcs(nc_neq(blk_cfg(q0_+a_)))
                d_(a_) = Ndc(blk_cfg(q0_+a_))
            End Do
            nbk_ = Real(Sum(c_), dp)
            If (nbk_ == 0.d0) Then
                Deallocate(c_, d_)
                Return
            End If
            Call parent_of(blk_cfg(q0_+1), np_, lp_, qp_)
            ! subshells of the block and their occupations
            Allocate(used_(Ns))
            used_ = .False.
            Do a_ = 1, nbq_
                Do i_ = ni_conf(blk_cfg(q0_+a_)), nf_conf(blk_cfg(q0_+a_))
                    used_(nip(i_)) = .True.
                End Do
            End Do
            ns_ = Count(used_)
            Allocate(sub_(ns_), oc_(ns_,nbq_), ob_(ns_), oj_(ns_), oq_(ns_))
            ns_ = 0
            Do k_ = 1, Ns
                If (.not. used_(k_)) Cycle
                ns_ = ns_ + 1
                sub_(ns_) = k_
            End Do
            oc_ = 0
            Do a_ = 1, nbq_
                Do i_ = ni_conf(blk_cfg(q0_+a_)), nf_conf(blk_cfg(q0_+a_))
                    k_ = Findloc(sub_, nip(i_), 1)
                    oc_(k_,a_) = oc_(k_,a_) + nq(i_)
                End Do
            End Do
            ! subshells outside the parent n l; groups of equal occupations of them
            no_ = 0
            Do k_ = 1, ns_
                If (Nn(sub_(k_)) == np_ .and. Ll(sub_(k_)) == lp_) Cycle
                no_ = no_ + 1
                ob_(no_) = k_
            End Do
            nj_ = 1 + no_ + Max(no_-1, 0)
            Allocate(gr_(nbq_))
            gr_ = 0
            ng_ = 0
            Do a_ = 1, nbq_
                If (gr_(a_) /= 0) Cycle
                ng_ = ng_ + 1
                gr_(a_) = ng_
                Do b_ = a_+1, nbq_
                    If (gr_(b_) /= 0) Cycle
                    If (All(oc_(ob_(1:no_),b_) == oc_(ob_(1:no_),a_))) gr_(b_) = ng_
                End Do
            End Do
            Allocate(gn_(ng_))
            gn_ = 0.d0
            Do a_ = 1, nbq_
                gn_(gr_(a_)) = gn_(gr_(a_)) + c_(a_)
            End Do

            ! one-electron moves and products; wb_ = largest temporaries of build_fast (8-byte words)
            mv_ = 0.d0
            pr_ = 0.d0
            wb_ = 0.d0
            Do a_ = 1, nbq_
                totc_ = 0.d0
                totg_ = 0.d0
                smv_ = 0.d0
                Do b_ = 1, nbq_
                    If (c_(b_) == 0) Cycle
                    If (Sum(Abs(oc_(:,b_) - oc_(:,a_))) > 2) Cycle
                    totc_ = totc_ + c_(b_)
                    If (gr_(b_) == gr_(a_)) totg_ = totg_ + c_(b_)
                    smv_ = smv_ + Real(Ne,dp) * Real(d_(b_),dp) * (Real(c_(b_),dp) + k_mv)
                End Do
                If (totc_ == 0.d0) Cycle
                Do sp_ = 1, 2
                    ndb_ = Merge(d_(a_) - c_(a_), d_(a_), sp_ == 1)
                    If (ndb_ <= 0) Cycle
                    mv_ = mv_ + smv_
                    pr_ = pr_ + Real(ndb_,dp) * (totc_**2 + totg_**2 + &
                          Real(nj_*sp_,dp) * Real(c_(a_),dp)**2)
                    If (sp_ == 2) pr_ = pr_ + Real(ndb_,dp) * Real(c_(a_),dp) * (totc_ + totg_)
                    wb_ = Max(wb_, Real(ndb_,dp) * (2.d0*totc_ + 2.d0*Max(totg_,1.d0) + &
                          Real(Max(c_(a_),1)*Max(nj_,1),dp) + 0.5d0*Real(Ne+1,dp)) + totc_**2)
                End Do
            End Do

            ! diagonalizations, from the label dimensions
            k_ = Min(qp_, 4*lp_+2-qp_)
            lx_ = lp_ * k_
            sx_ = k_
            Allocate(md_(0:lx_,0:sx_), lm_(0:lx_,0:sx_), lg_(0:lx_,0:sx_), ml_(0:lx_))
            lm_ = 0.d0
            lg_ = 0.d0
            dg_ = 0.d0
            Do g_ = 1, ng_
                If (gn_(g_) == 0.d0) Cycle
                a_ = Findloc(gr_, g_, 1)
                k_ = 0
                Do i_ = 1, no_
                    k_ = k_ + 1
                    oj_(k_) = Jj(sub_(ob_(i_)))
                    oq_(k_) = oc_(ob_(i_),a_)
                End Do
                Call label_dims(lp_, qp_, k_, oj_, oq_, lx_, sx_, md_)
                tot_ = Sum(md_)
                If (Abs(tot_ - gn_(g_)) > 0.5d0) Then
                    If (tot_ > 0.d0) Then
                        md_ = md_ * (gn_(g_) / tot_)
                    Else
                        md_(0,0) = gn_(g_)
                    End If
                End If
                gg_ = gn_(g_)
                ml_ = Sum(md_, Dim=2)
                dg_ = dg_ + 8.d0*gg_**3 + 2.d0*gg_*Sum(ml_**2) + 4.d0*Sum(ml_**3) + &
                      Real(nj_,dp) * (gg_**3 + 2.d0*gg_*Sum(md_**2) + 4.d0*Sum(md_**3))
                lm_ = lm_ + md_
                lg_ = lg_ + gg_ * md_
            End Do
            dg_ = dg_ + Sum(2.d0*nbk_*lg_ + 2.d0*lm_*lg_ + 8.d0*lm_**3)
            tc_ = [r_mv*mv_, r_pr*pr_, r_dg*dg_]
            ! peak memory: kept arrays + the larger of the build and diagonalization temporaries
            wl_ = Max(Maxval(nbk_*lm_ + 5.d0*lm_**2 + Real(nlev,dp)*lm_), 4.d0*Maxval(gn_)**2) + Sum(gn_**2)
            mem_ = 1.1d0 * 8.d0 * (2.d0*nbk_**2 + Real(nj_+2,dp)*Sum(gn_**2) + nbk_*Real(nlev,dp) + &
                   0.5d0*Real(Ne,dp)*Real(Sum(d_),dp) + Max(wb_, wl_)) + 96.d0*2.d0**20
            Deallocate(c_, d_, used_, sub_, oc_, ob_, oj_, oq_, gr_, gn_, md_, lm_, lg_, ml_)
        End Subroutine comp_block_cost

        Subroutine label_dims(lp_, qp_, no_, oj_, oq_, lx_, sx_, md_)
            ! md_(L, 2S): dimension of the (L_p = L, S_p = S) space at J = Mj/2 of the parent l^q coupled
            ! to the subshells (2j = oj_, occupation oq_): number of l^q terms (L, S) times the number of
            ! couplings of J_p = |L-S| .. L+S with the J multiplicities of the other subshells
            Integer, Intent(In) :: lp_, qp_, no_, oj_(:), oq_(:), lx_, sx_
            Real(dp), Intent(Out) :: md_(0:lx_,0:sx_)
            Real(dp), Allocatable :: dm_(:), sd_(:,:), t_(:)
            Integer :: mx_, k_, q_, j2_, m_, mm_, l_, s_, jp_, jo_, c_
            Real(dp) :: nj_
            ! M distribution of the other subshells (2M from -mx_ to mx_)
            mx_ = 0
            Do k_ = 1, no_
                If (oq_(k_) > 0 .and. oq_(k_) < oj_(k_)+1) mx_ = mx_ + Min(oq_(k_), oj_(k_)+1-oq_(k_)) * oj_(k_)
            End Do
            Allocate(dm_(-mx_:mx_), t_(-mx_:mx_))
            dm_ = 0.d0
            dm_(0) = 1.d0
            Do k_ = 1, no_
                j2_ = oj_(k_)
                q_ = Min(oq_(k_), j2_+1-oq_(k_))
                If (q_ <= 0) Cycle
                ! distribution of j^q: one m at a time, occupations up to q_
                Allocate(sd_(0:q_,-q_*j2_:q_*j2_))
                sd_ = 0.d0
                sd_(0,0) = 1.d0
                Do m_ = -j2_, j2_, 2
                    Do c_ = q_, 1, -1
                        Do mm_ = q_*j2_, -q_*j2_, -1
                            If (mm_-m_ < -q_*j2_ .or. mm_-m_ > q_*j2_) Cycle
                            sd_(c_,mm_) = sd_(c_,mm_) + sd_(c_-1,mm_-m_)
                        End Do
                    End Do
                End Do
                t_ = 0.d0
                Do mm_ = -mx_, mx_
                    If (dm_(mm_) == 0.d0) Cycle
                    Do m_ = -q_*j2_, q_*j2_
                        If (sd_(q_,m_) == 0.d0) Cycle
                        If (Abs(mm_+m_) > mx_) Cycle
                        t_(mm_+m_) = t_(mm_+m_) + dm_(mm_) * sd_(q_,m_)
                    End Do
                End Do
                dm_ = t_
                Deallocate(sd_)
            End Do
            ! LS terms of the parent (cached per l, q)
            Call ls_terms(lp_, qp_)
            md_ = 0.d0
            Do l_ = 0, lx_
                Do s_ = 0, sx_
                    If (ltc(lp_,qp_)%n(l_,s_) == 0.d0) Cycle
                    nj_ = 0.d0
                    Do jp_ = Abs(2*l_-s_), 2*l_+s_, 2
                        Do jo_ = Mod(mx_,2), mx_, 2
                            If (jo_ < Abs(jp_-Mj) .or. jo_ > jp_+Mj) Cycle
                            ! multiplicity of J_o: N(M = J_o) - N(M = J_o + 1)
                            If (jo_+2 <= mx_) Then
                                nj_ = nj_ + dm_(jo_) - dm_(jo_+2)
                            Else
                                nj_ = nj_ + dm_(jo_)
                            End If
                        End Do
                    End Do
                    md_(l_,s_) = ltc(lp_,qp_)%n(l_,s_) * nj_
                End Do
            End Do
            Deallocate(dm_, t_)
        End Subroutine label_dims

        Subroutine ls_terms(lp_, qp_)
            ! ltc(lp_,qp_)%n(L, 2S) = number of LS terms of l^q (q and 4l+2-q alike), from the (M_L, 2M_S)
            ! distribution of its determinants
            Integer, Intent(In) :: lp_, qp_
            Real(dp), Allocatable :: cn_(:,:,:)
            Integer :: q_, lx_, ml_, ms_, c_, a_, b_
            If (Allocated(ltc(lp_,qp_)%n)) Return
            q_ = Min(qp_, 4*lp_+2-qp_)
            lx_ = lp_ * q_
            Allocate(cn_(0:q_,-lx_-1:lx_+1,-q_-2:q_+2), ltc(lp_,qp_)%n(0:lx_,0:q_))
            cn_ = 0.d0
            cn_(0,0,0) = 1.d0
            Do ml_ = -lp_, lp_
                Do ms_ = -1, 1, 2
                    Do c_ = q_, 1, -1
                        Do a_ = lx_, -lx_, -1
                            If (a_-ml_ < -lx_ .or. a_-ml_ > lx_) Cycle
                            Do b_ = q_, -q_, -1
                                If (b_-ms_ < -q_ .or. b_-ms_ > q_) Cycle
                                cn_(c_,a_,b_) = cn_(c_,a_,b_) + cn_(c_-1,a_-ml_,b_-ms_)
                            End Do
                        End Do
                    End Do
                End Do
            End Do
            ltc(lp_,qp_)%n = 0.d0
            Do a_ = 0, lx_
                Do b_ = Mod(q_,2), q_, 2
                    ltc(lp_,qp_)%n(a_,b_) = cn_(q_,a_,b_) - cn_(q_,a_+1,b_) - cn_(q_,a_,b_+2) + cn_(q_,a_+1,b_+2)
                End Do
            End Do
            Deallocate(cn_)
        End Subroutine ls_terms

        Function fmt_t(x) Result(s)
            ! "45 s", "8.3 min", "1.2 h", "3.1 d"
            Real(dp), Intent(In) :: x
            Character(Len=12) :: s
            If (x < 59.5d0) Then
                Write(s,'(I0,A)') Nint(x), ' s'
            Else If (x < 3600.d0) Then
                Write(s,'(F0.1,A)') x/60.d0, ' min'
            Else If (x < 172800.d0) Then
                Write(s,'(F0.1,A)') x/3600.d0, ' h'
            Else
                Write(s,'(F0.1,A)') x/86400.d0, ' d'
            End If
        End Function fmt_t

        Logical Function shell_open(iconf_, korb)
            ! the n l shell of orbital korb is open in configuration iconf_
            Integer, Intent(In) :: iconf_, korb
            Integer :: r_
            shell_open = .False.
            Do r_ = 1, nsg(iconf_)
                If (sgn_n(2*r_-1,iconf_) == Nn(korb) .and. sgn_n(2*r_,iconf_) == Ll(korb)) &
                    shell_open = sgn_q(r_,iconf_) > 0 .and. sgn_q(r_,iconf_) < 4*Ll(korb)+2
            End Do
        End Function shell_open

        Subroutine ls_string(iconf_, lb, s)
            ! "4f6(7F) 6s 5d  9D": n l shells in orbital order, the parent term after the parent shell
            ! if it is open, then the total term
            Integer, Intent(In) :: iconf_, lb(4)
            Character(Len=*), Intent(Out) :: s
            Integer :: r_, kk, qq
            Logical :: done(Ns)
            Character(Len=32) :: tok
            s = ''
            done = .False.
            Do kk = 1, Ns
                If (done(kk)) Cycle
                If (.not. Any(nip(ni_conf(iconf_):nf_conf(iconf_)) == kk)) Cycle
                qq = 0
                Do r_ = 1, nsg(iconf_)
                    If (sgn_n(2*r_-1,iconf_) == Nn(kk) .and. sgn_n(2*r_,iconf_) == Ll(kk)) qq = sgn_q(r_,iconf_)
                End Do
                If (qq == 0) Cycle
                Do r_ = kk, Ns
                    If (Nn(r_) == Nn(kk) .and. Ll(r_) == Ll(kk)) done(r_) = .True.
                End Do
                Write(tok,'(I0,A1)') Nn(kk), OrbLabels(Ll(kk)+1)
                If (qq > 1) Write(tok,'(A,I0)') Trim(tok), qq
                If (Nn(kk) == n_par .and. Ll(kk) == l_par .and. qq < 4*Ll(kk)+2) &
                    tok = Trim(tok)//'('//Trim(term_str(lb(3),lb(4),-1))//')'
                s = Trim(s)//' '//tok
            End Do
            s = Trim(AdjustL(s))//'  '//Trim(term_str(lb(1),lb(2),-1))
        End Subroutine ls_string

        Subroutine j1j_string(oq, lb, s, nopar)
            ! "4f6(7F1) 6s1/2(1/2)[3/2] 5d3/2(3/2)[0]": parent shell with term and J, then the other
            ! subshells in orbital order with (J_k) if open and [J of everything up to k] once two parts are open.
            ! nopar: without the parent term ("4f6 6s1/2(1/2)[3/2] 5d3/2(3/2)[0]"), for the J1j/p sums
            Integer, Intent(In) :: oq(:), lb(:)
            Character(Len=*), Intent(Out) :: s
            Logical, Intent(In), Optional :: nopar
            Integer :: kk, nopen, x2
            Character(Len=48) :: tok
            Character(Len=12) :: s2
            Write(tok,'(I0,A1)') n_par, OrbLabels(l_par+1)
            If (q_par > 1) Write(tok,'(A,I0)') Trim(tok), q_par
            nopen = 0
            If (q_par > 0 .and. q_par < 4*l_par+2) Then
                If (.not. Present(nopar)) Then
                    tok = Trim(tok)//'('//Trim(term_str(lb(3),lb(4),lb(5)))//')'
                Else If (.not. nopar) Then
                    tok = Trim(tok)//'('//Trim(term_str(lb(3),lb(4),lb(5)))//')'
                End If
                nopen = 1
            End If
            s = tok
            If (q_par == 0) s = ''
            Do kk = 1, no
                If (oq(kk) == 0) Cycle
                Write(tok,'(I0,A1,I0,"/2")') Nn(obo(kk)), OrbLabels(Ll(obo(kk))+1), Jj(obo(kk))
                If (oq(kk) > 1) Then
                    Write(s2,'("^",I0)') oq(kk)
                    tok = Trim(tok)//s2
                End If
                If (oq(kk) < Jj(obo(kk))+1) Then
                    nopen = nopen + 1
                    tok = Trim(tok)//'('//Trim(jstr2(lb(5+kk)))//')'
                    If (nopen > 1) Then
                        If (kk < no) Then
                            x2 = lb(5+no+kk)
                        Else
                            x2 = mj
                        End If
                        tok = Trim(tok)//'['//Trim(jstr2(x2))//']'
                    End If
                End If
                s = Trim(s)//' '//tok
            End Do
            s = AdjustL(s)
        End Subroutine j1j_string

        Function jstr2(j2)
            Integer, Intent(In) :: j2
            Character(Len=12) :: jstr2
            If (Mod(j2,2) == 0) Then
                Write(jstr2,'(I0)') j2/2
            Else
                Write(jstr2,'(I0,"/2")') j2
            End If
        End Function jstr2

        Function term_str(x2l, x2s, x2j)
            ! "7F" (x2j < 0) or "7F1", "6H5/2"; arguments are 2L, 2S, 2J
            Integer, Intent(In) :: x2l, x2s, x2j
            Character(Len=24) :: term_str
            Character(Len=*), Parameter :: lt = 'SPDFGHIKLMNOQRTUVWXYZ'
            Character(Len=4) :: ls
            If (x2l/2+1 <= Len(lt)) Then
                ls = lt(x2l/2+1:x2l/2+1)
            Else
                Write(ls,'("[",I0,"]")') x2l/2
            End If
            Write(term_str,'(I0,A)') x2s+1, Trim(ls)
            If (x2j >= 0) Then
                If (Mod(x2j,2) == 0) Then
                    Write(term_str,'(A,I0)') Trim(term_str), x2j/2
                Else
                    Write(term_str,'(A,I0,"/2")') Trim(term_str), x2j
                End If
            End If
        End Function term_str

        Subroutine build_fast()
            ! 4 O^2 of the block in its CSF basis from one-electron moves: opf(:,:,1:2) = L^2, S^2 (full),
            ! opg(:,op) = L_p^2, S_p^2 (op 3, 4) and the J-type operators (op 5..nop, type otype, orbital
            ! mask wst), per group. For every target configuration tb of the block and every source
            ! configuration sa that differs from it by at most one electron (always within one n l),
            ! X = O C_sa on the determinants of tb, O = l_{+1}, s_{+1} (target 2M = Jm+2) or l_z, s_z
            ! (target 2M = Jm). Then O^2(sa,sc) += 4*2 X_sa^T X_sc (raising) or 4 X_sa^T X_sc (z), and for
            ! the z part also O^2(tb,sa) += 4 C_tb^T X_sa. Sources: L, S all; L_p, S_p the group of tb (a
            ! move inside shell p keeps the other occupations); J-type operators tb itself (they conserve
            ! every subshell occupation). A move that lands in tb from another source with a nonzero
            ! element of such an operator would be lost: its size goes into leakmax. The upper triangle in
            ! configuration order is accumulated and mirrored at the end.
            Integer :: sp, tq, aq, ndb, nsrc, isrc, jsrc, nn_, p, sst, bst, it, idx, sg, totc, totg, op_
            Integer :: cfa, cfc, ncia, ncic, ndia, tcf, ntg, nbq, q0, gq, nct, nj, ldg, ra, rc, rt, ii, jj
            Integer, Allocatable :: dt(:,:), prm(:), srcq(:), soff(:), coff(:), occ(:,:), tg(:,:), ntgs(:), dnew(:)
            Real(dp), Allocatable :: x(:,:,:), xc(:,:,:), xj(:,:,:), crow(:), sq(:,:)
            Real(dp) :: v(3), val, fac
            Logical :: ingrp, self

            nbq = blk_first(ib+1) - blk_first(ib)
            q0 = blk_first(ib) - 1
            nj = nop - 4
            ! relativistic occupations of the block configurations, per orbital
            Allocate(occ(Ns, nbq))
            occ = 0
            Do aq = 1, nbq
                cfa = blk_cfg(q0+aq)
                Do ii = ni_conf(cfa), nf_conf(cfa)
                    occ(nip(ii), aq) = occ(nip(ii), aq) + nq(ii)
                End Do
            End Do
            Allocate(tg(4,Nst), ntgs(Nst), dnew(Ne), crow(Maxval(ndcs)))
            Do sp = 1, 2
                ! one-electron targets of every state: same n l, 2m+2 (sp = 1) or 2m (sp = 2)
                ntgs = 0
                Do sst = 1, Nst
                    Do bst = 1, Nst
                        If (sp == 1) Then
                            If (pll(bst,sst) == 0.d0 .and. pls(bst,sst) == 0.d0) Cycle
                        Else
                            If (p0l(bst,sst) == 0.d0 .and. p0s(bst,sst) == 0.d0) Cycle
                        End If
                        If (ntgs(sst) == 4) Stop 'csf_composition: more than 4 one-electron targets'
                        ntgs(sst) = ntgs(sst) + 1
                        tg(ntgs(sst),sst) = bst
                    End Do
                End Do
                fac = Merge(8.d0, 4.d0, sp == 1)
                Do tq = 1, nbq
                    tcf = blk_cfg(q0+tq)
                    gq = gcf(q0+tq)
                    ldg = gn(gq)
                    nct = ndcs(nc_neq(tcf))
                    If (sp == 1) Then
                        Call conf_dets_m(tcf, Mj+2, dt)
                    Else
                        If (Allocated(dt)) Deallocate(dt)
                        Allocate(dt, source=dl(q0+tq)%d)
                    End If
                    ndb = Size(dt, 2)
                    If (ndb == 0) Cycle
                    Call sort_dets(dt, prm)
                    ! sources: configurations with CSFs within one electron move of tb
                    Allocate(srcq(nbq), soff(nbq+1), coff(nbq))
                    nsrc = 0
                    totc = 0
                    totg = 0
                    Do aq = 1, nbq
                        If (Sum(Abs(occ(:,aq) - occ(:,tq))) > 2) Cycle
                        ncia = ndcs(nc_neq(blk_cfg(q0+aq)))
                        If (ncia == 0) Cycle
                        nsrc = nsrc + 1
                        srcq(nsrc) = aq
                        soff(nsrc) = totc
                        totc = totc + ncia
                        coff(nsrc) = -1
                        If (gcf(q0+aq) == gq) Then
                            coff(nsrc) = totg
                            totg = totg + ncia
                        End If
                    End Do
                    soff(nsrc+1) = totc
                    If (nsrc == 0) Then
                        Deallocate(srcq, soff, coff, prm)
                        Cycle
                    End If
                    Call Cpu_time(tx0)
                    Allocate(x(totc,ndb,2), xc(Max(totg,1),ndb,2), xj(Max(nct,1),ndb,Max(nj,1)))
                    x = 0.d0
                    xc = 0.d0
                    xj = 0.d0
                    Do isrc = 1, nsrc
                        aq = srcq(isrc)
                        cfa = blk_cfg(q0+aq)
                        ndia = Ndc(cfa)
                        ncia = ndcs(nc_neq(cfa))
                        ingrp = coff(isrc) >= 0
                        self = aq == tq
                        Do nn_ = 1, ndia
                            Do it = 1, ncia
                                crow(it) = ccj_module(iplace_cj(nc_neq(cfa)) + nn_ + (it-1)*ndia)
                            End Do
                            Do p = 1, Ne
                                sst = dl(q0+aq)%d(p,nn_)
                                Do ntg = 1, ntgs(sst)
                                    bst = tg(ntg,sst)
                                    If (bst /= sst) Then
                                        If (Any(dl(q0+aq)%d(:,nn_) == bst)) Cycle
                                    End If
                                    Call move_electron(dl(q0+aq)%d(:,nn_), p, bst, dnew, sg)
                                    idx = find_det(dt, prm, dnew)
                                    If (idx == 0) Cycle
                                    If (sp == 1) Then
                                        v(1) = pll(bst,sst)
                                        v(2) = pls(bst,sst)
                                    Else
                                        v(1) = p0l(bst,sst)
                                        v(2) = p0s(bst,sst)
                                    End If
                                    v(3) = v(1) + v(2)
                                    Do op_ = 1, 2
                                        If (v(op_) == 0.d0) Cycle
                                        x(soff(isrc)+1:soff(isrc)+ncia, idx, op_) = &
                                            x(soff(isrc)+1:soff(isrc)+ncia, idx, op_) + (sg*v(op_)) * crow(1:ncia)
                                    End Do
                                    Do op_ = 3, nop
                                        val = v(otype(op_)) * wst(sst,op_) * wst(bst,op_)
                                        If (val == 0.d0) Cycle
                                        If (op_ <= 4) Then
                                            If (ingrp) Then
                                                xc(coff(isrc)+1:coff(isrc)+ncia, idx, op_-2) = &
                                                    xc(coff(isrc)+1:coff(isrc)+ncia, idx, op_-2) + (sg*val) * crow(1:ncia)
                                            Else
                                                leakmax = Max(leakmax, Abs(val))
                                            End If
                                        Else
                                            If (self) Then
                                                xj(1:ncia, idx, op_-4) = xj(1:ncia, idx, op_-4) + (sg*val) * crow(1:ncia)
                                            Else
                                                leakmax = Max(leakmax, Abs(val))
                                            End If
                                        End If
                                    End Do
                                End Do
                            End Do
                        End Do
                    End Do
                    Call Cpu_time(tx1)
                    tmv = tmv + (tx1 - tx0)
                    ! L^2, S^2: all source pairs at once (X X^T of all sources, one DSYRK), scattered to the
                    ! upper configuration blocks (srcq is ascending)
                    Allocate(sq(totc,totc))
                    Do op_ = 1, 2
                        Call DSYRK('U', 'N', totc, ndb, fac, x(1,1,op_), totc, 0.d0, sq, totc)
                        Call fill_lower(sq, totc)
                        Do isrc = 1, nsrc
                            ra = cfg_off(q0+srcq(isrc))
                            ncia = ndcs(nc_neq(blk_cfg(q0+srcq(isrc))))
                            Do jsrc = isrc, nsrc
                                rc = cfg_off(q0+srcq(jsrc))
                                ncic = ndcs(nc_neq(blk_cfg(q0+srcq(jsrc))))
                                opf(ra+1:ra+ncia, rc+1:rc+ncic, op_) = opf(ra+1:ra+ncia, rc+1:rc+ncic, op_) + &
                                    sq(soff(isrc)+1:soff(isrc)+ncia, soff(jsrc)+1:soff(jsrc)+ncic)
                            End Do
                            If (sp == 2 .and. nct > 0 .and. srcq(isrc) >= tq) Then
                                ! linear term C_tb^T (O_z C_sa): rows of tb, columns of sa
                                Call DGEMM('T', 'T', nct, ncia, ndb, 4.d0, ccj_module(iplace_cj(nc_neq(tcf))+1), &
                                           ndb, x(soff(isrc)+1,1,op_), totc, 1.d0, &
                                           opf(cfg_off(q0+tq)+1,ra+1,op_), nbk)
                            End If
                        End Do
                    End Do
                    ! L_p^2, S_p^2: source pairs of the group of tb (one DSYRK), into the group matrix
                    Call rss_mark()
                    Deallocate(sq)
                    Allocate(sq(Max(totg,1),Max(totg,1)))
                    Do op_ = 3, 4
                        If (totg == 0) Exit
                        Call DSYRK('U', 'N', totg, ndb, fac, xc(1,1,op_-2), totg, 0.d0, sq, totg)
                        Call fill_lower(sq, totg)
                        Do isrc = 1, nsrc
                            If (coff(isrc) < 0) Cycle
                            ra = cfg_off(q0+srcq(isrc)) - gs(gq)
                            ncia = ndcs(nc_neq(blk_cfg(q0+srcq(isrc))))
                            Do jsrc = isrc, nsrc
                                If (coff(jsrc) < 0) Cycle
                                rc = cfg_off(q0+srcq(jsrc)) - gs(gq)
                                ncic = ndcs(nc_neq(blk_cfg(q0+srcq(jsrc))))
                                Do jj = 1, ncic
                                    Do ii = 1, ncia
                                        opg(goff(gq)+ra+ii+(rc+jj-1)*ldg,op_) = opg(goff(gq)+ra+ii+(rc+jj-1)*ldg,op_) &
                                            + sq(coff(isrc)+ii, coff(jsrc)+jj)
                                    End Do
                                End Do
                            End Do
                            If (sp == 2 .and. nct > 0 .and. srcq(isrc) >= tq) Then
                                rt = cfg_off(q0+tq) - gs(gq)
                                Call DGEMM('T', 'T', nct, ncia, ndb, 4.d0, ccj_module(iplace_cj(nc_neq(tcf))+1), &
                                           ndb, xc(coff(isrc)+1,1,op_-2), totg, 1.d0, opg(goff(gq)+rt+1+ra*ldg,op_), ldg)
                            End If
                        End Do
                    End Do
                    ! J-type: tb only
                    If (nct > 0) Then
                        rt = cfg_off(q0+tq) - gs(gq)
                        Do op_ = 5, nop
                            Call DGEMM('N', 'T', nct, nct, ndb, fac, xj(1,1,op_-4), nct, xj(1,1,op_-4), nct, &
                                       1.d0, opg(goff(gq)+rt+1+rt*ldg,op_), ldg)
                            If (sp == 2) Call DGEMM('T', 'T', nct, nct, ndb, 4.d0, &
                                ccj_module(iplace_cj(nc_neq(tcf))+1), ndb, xj(1,1,op_-4), nct, 1.d0, &
                                opg(goff(gq)+rt+1+rt*ldg,op_), ldg)
                        End Do
                    End If
                    Call Cpu_time(tx0)
                    tmm = tmm + (tx0 - tx1)
                    Call rss_mark()
                    Deallocate(x, xc, xj, sq, srcq, soff, coff, prm)
                End Do
            End Do
            If (Allocated(dt)) Deallocate(dt)
            ! mirror the upper configuration blocks: L^2, S^2 over the block, L_p^2, S_p^2 in the groups
            Do aq = 1, nbq
                ncia = ndcs(nc_neq(blk_cfg(q0+aq)))
                If (ncia == 0) Cycle
                Do it = aq+1, nbq
                    ncic = ndcs(nc_neq(blk_cfg(q0+it)))
                    If (ncic == 0) Cycle
                    ra = cfg_off(q0+aq)
                    rc = cfg_off(q0+it)
                    Do op_ = 1, 2
                        opf(rc+1:rc+ncic, ra+1:ra+ncia, op_) = Transpose(opf(ra+1:ra+ncia, rc+1:rc+ncic, op_))
                    End Do
                    If (gcf(q0+aq) /= gcf(q0+it)) Cycle
                    gq = gcf(q0+aq)
                    ldg = gn(gq)
                    ra = ra - gs(gq)
                    rc = rc - gs(gq)
                    Do op_ = 3, 4
                        Do jj = 1, ncic
                            Do ii = 1, ncia
                                opg(goff(gq)+rc+jj+(ra+ii-1)*ldg,op_) = opg(goff(gq)+ra+ii+(rc+jj-1)*ldg,op_)
                            End Do
                        End Do
                    End Do
                End Do
            End Do
            Deallocate(occ, tg, ntgs, dnew, crow)
        End Subroutine build_fast

        Subroutine fill_lower(sq_, n_)
            ! copy the upper triangle of sq_(1:n_,1:n_) to the lower one
            Integer, Intent(In) :: n_
            Real(dp), Intent(InOut) :: sq_(:,:)
            Integer :: r_, c_
            Do c_ = 1, n_
                Do r_ = c_+1, n_
                    sq_(r_,c_) = sq_(c_,r_)
                End Do
            End Do
        End Subroutine fill_lower

        Integer Function occ_of(iconf_, korb)
            Integer, Intent(In) :: iconf_, korb
            Integer :: r_
            occ_of = 0
            Do r_ = ni_conf(iconf_), nf_conf(iconf_)
                If (nip(r_) == korb) occ_of = occ_of + nq(r_)
            End Do
        End Function occ_of

        Subroutine move_electron(d, p, bnew, dn, sg)
            ! dn = d with the state in position p replaced by bnew, sorted; sg = sign of a+_bnew a_d(p) |d>
            Integer, Intent(In) :: d(:), p, bnew
            Integer, Intent(Out) :: dn(:), sg
            Integer :: r, w, nbetween, lo, hi
            lo = Min(d(p), bnew)
            hi = Max(d(p), bnew)
            nbetween = 0
            w = 0
            Do r = 1, Ne
                If (r == p) Cycle
                If (d(r) > lo .and. d(r) < hi) nbetween = nbetween + 1
                w = w + 1
                dn(w) = d(r)
            End Do
            sg = 1 - 2*Mod(nbetween, 2)
            ! insert bnew into the sorted list dn(1:Ne-1)
            w = Ne - 1
            Do While (w >= 1)
                If (dn(w) < bnew) Exit
                dn(w+1) = dn(w)
                w = w - 1
            End Do
            dn(w+1) = bnew
        End Subroutine move_electron

        Subroutine sort_dets(d, pr)
            ! pr = permutation that sorts the columns of d lexicographically (heapsort)
            Integer, Intent(In) :: d(:,:)
            Integer, Allocatable, Intent(InOut) :: pr(:)
            Integer :: nd_, r, iend, tp
            nd_ = Size(d, 2)
            If (Allocated(pr)) Deallocate(pr)
            Allocate(pr(nd_))
            Do r = 1, nd_
                pr(r) = r
            End Do
            Do r = nd_/2, 1, -1
                Call sift_dets(d, pr, r, nd_)
            End Do
            Do iend = nd_, 2, -1
                tp = pr(1)
                pr(1) = pr(iend)
                pr(iend) = tp
                Call sift_dets(d, pr, 1, iend-1)
            End Do
        End Subroutine sort_dets

        Subroutine sift_dets(d, pr, start, last)
            Integer, Intent(In) :: d(:,:), start, last
            Integer, Intent(InOut) :: pr(:)
            Integer :: root, child, tp
            root = start
            Do While (2*root <= last)
                child = 2*root
                If (child < last) Then
                    If (det_lt(d(:,pr(child)), d(:,pr(child+1)))) child = child + 1
                End If
                If (det_lt(d(:,pr(root)), d(:,pr(child)))) Then
                    tp = pr(root)
                    pr(root) = pr(child)
                    pr(child) = tp
                    root = child
                Else
                    Return
                End If
            End Do
        End Subroutine sift_dets

        Logical Function det_lt(d1, d2)
            Integer, Intent(In) :: d1(:), d2(:)
            Integer :: r
            det_lt = .False.
            Do r = 1, Size(d1)
                If (d1(r) /= d2(r)) Then
                    det_lt = d1(r) < d2(r)
                    Return
                End If
            End Do
        End Function det_lt

        Integer Function find_det(d, pr, key)
            ! column of d equal to key (binary search in the order pr), 0 if absent
            Integer, Intent(In) :: d(:,:), pr(:), key(:)
            Integer :: lo, hi, mid
            find_det = 0
            lo = 1
            hi = Size(pr)
            Do While (lo <= hi)
                mid = (lo + hi)/2
                If (All(d(:,pr(mid)) == key)) Then
                    find_det = pr(mid)
                    Return
                End If
                If (det_lt(d(:,pr(mid)), key)) Then
                    lo = mid + 1
                Else
                    hi = mid - 1
                End If
            End Do
        End Function find_det

        Subroutine conf_dets_m(ic, m2, d)
            ! all determinants of configuration ic with 2M = m2, electrons sorted (two passes of Ndet)
            Integer, Intent(In) :: ic, m2
            Integer, Allocatable, Intent(InOut) :: d(:,:)
            Integer, Allocatable :: idet(:)
            Integer :: nn_, pass, aa, bb, tq
            Logical :: fin
            Allocate(idet(Ne))
            Do pass = 1, 2
                nn_ = 0
                fin = .True.
                Call Ndet(ic, fin, idet)
                Do While (.not. fin)
                    If (M == m2) Then
                        nn_ = nn_ + 1
                        If (pass == 2) Then
                            d(:,nn_) = idet
                            Do aa = 2, Ne
                                tq = d(aa,nn_)
                                bb = aa - 1
                                Do While (bb >= 1)
                                    If (d(bb,nn_) <= tq) Exit
                                    d(bb+1,nn_) = d(bb,nn_)
                                    bb = bb - 1
                                End Do
                                d(bb+1,nn_) = tq
                            End Do
                        End If
                    End If
                    Call Ndet(ic, fin, idet)
                End Do
                If (pass == 1) Then
                    If (Allocated(d)) Deallocate(d)
                    Allocate(d(Ne,nn_))
                End If
            End Do
            Deallocate(idet)
        End Subroutine conf_dets_m

        Subroutine conf_dets(ic, ndi, d)
            ! determinants of configuration ic with M = Mj in the order of Det_List, electrons sorted
            ! (copy of the routine in restore_det_order)
            Integer, Intent(In) :: ic, ndi
            Integer, Allocatable, Intent(InOut) :: d(:,:)
            Integer, Allocatable :: idet(:)
            Integer :: nn_, aa, bb, tq
            Logical :: fin
            If (Allocated(d)) Deallocate(d)
            Allocate(d(Ne,ndi), idet(Ne))
            nn_ = 0
            fin = .True.
            Call Ndet(ic, fin, idet)
            Do While (.not. fin)
                If (M == Mj) Then
                    nn_ = nn_ + 1
                    If (nn_ > ndi) Exit
                    d(:,nn_) = idet
                    Do aa = 2, Ne
                        tq = d(aa,nn_)
                        bb = aa - 1
                        Do While (bb >= 1)
                            If (d(bb,nn_) <= tq) Exit
                            d(bb+1,nn_) = d(bb,nn_)
                            bb = bb - 1
                        End Do
                        d(bb+1,nn_) = tq
                    End Do
                End If
                Call Ndet(ic, fin, idet)
            End Do
            If (nn_ /= ndi) Write(*,'(4X,A,I0)') 'WARNING: csf_composition: determinant count differs for Iconf=', ic
            Deallocate(idet)
        End Subroutine conf_dets

        Subroutine lsc_det(id1, id2, tt)
            ! 4L^2, 4S^2, 4L_c^2, 4S_c^2 between two determinants (lsj_det of pconf with a shell mask)
            Integer, Allocatable, Intent(InOut) :: id1(:), id2(:)
            Real(dp), Intent(Out) :: tt(4)
            Integer :: is, nf, i1, j1, i2, j2
            tt = 0.d0
            Call Rspq(id1, id2, is, nf, i1, j1, i2, j2)
            If (nf > 2) Return
            Call lsc_term(id1, is, nf, i1, j1, i2, j2, w1, tt(1), tt(2))
            If (Any(wpar(id1(1:Ne)) > 0.d0) .or. Any(wpar(id2(1:Ne)) > 0.d0)) &
                Call lsc_term(id1, is, nf, i1, j1, i2, j2, wpar, tt(3), tt(4))
        End Subroutine lsc_det

        Subroutine lsc_term(id1, is, nf, i1, j1, i2, j2, wm, tl, ts)
            ! formulas of lsj_det; electron (state) ia contributes with weight wm(ia) (0 or 1)
            Integer, Intent(In) :: id1(:), is, nf, i1, j1, i2, j2
            Real(dp), Intent(In) :: wm(:)
            Real(dp), Intent(Out) :: tl, ts
            Integer :: iq, jq, ia_, ib_, ic_, id_, la
            Real(dp) :: w
            tl = 0.d0
            ts = 0.d0
            If (nf == 0) Then
                Do iq = 1, Ne
                    ia_ = id1(iq)
                    If (wm(ia_) == 0.d0) Cycle
                    la = Ll(Nh(ia_))
                    ts = ts + 0.75d0
                    tl = tl + la*(la+1)
                    Do jq = iq+1, Ne
                        ib_ = id1(jq)
                        If (wm(ib_) == 0.d0) Cycle
                        ts = ts + 2*(p0s(ia_,ia_)*p0s(ib_,ib_) - p0s(ia_,ib_)**2)
                        ts = ts - 2*(pls(ia_,ib_)**2 + pls(ib_,ia_)**2)
                        tl = tl + 2*(p0l(ia_,ia_)*p0l(ib_,ib_) - p0l(ia_,ib_)**2)
                        tl = tl - 2*(pll(ia_,ib_)**2 + pll(ib_,ia_)**2)
                    End Do
                End Do
            Else If (nf == 1) Then
                ia_ = i2
                ib_ = j2
                If (Nn(Nh(ia_)) == Nn(Nh(ib_)) .and. wm(ia_)*wm(ib_) /= 0.d0) Then
                    Do iq = 1, Ne
                        ic_ = id1(iq)
                        If (ic_ == i2) Cycle
                        If (wm(ic_) == 0.d0) Cycle
                        ts = ts + 2*(p0s(ia_,ib_)*p0s(ic_,ic_) - p0s(ia_,ic_)*p0s(ib_,ic_))
                        ts = ts - 2*(pls(ia_,ic_)*pls(ib_,ic_) + pls(ic_,ia_)*pls(ic_,ib_))
                        tl = tl + 2*(p0l(ia_,ib_)*p0l(ic_,ic_) - p0l(ia_,ic_)*p0l(ib_,ic_))
                        tl = tl - 2*(pll(ia_,ic_)*pll(ib_,ic_) + pll(ic_,ia_)*pll(ic_,ib_))
                    End Do
                    ts = ts*is
                    tl = tl*is
                End If
            Else If (nf == 2) Then
                ia_ = i1
                ic_ = j1
                ib_ = i2
                id_ = j2
                w = wm(ia_)*wm(ib_)*wm(ic_)*wm(id_)
                If (w /= 0.d0 .and. ((Nn(Nh(ia_)) == Nn(Nh(ic_)) .and. Nn(Nh(ib_)) == Nn(Nh(id_))) .or. &
                    (Nn(Nh(ia_)) == Nn(Nh(id_)) .and. Nn(Nh(ib_)) == Nn(Nh(ic_))))) Then
                    ts = 2*(p0s(ia_,ic_)*p0s(id_,ib_) - p0s(ia_,id_)*p0s(ic_,ib_))
                    ts = ts + 2*(pls(ia_,ic_)*pls(id_,ib_) + pls(ic_,ia_)*pls(ib_,id_) - &
                         pls(ia_,id_)*pls(ic_,ib_) - pls(id_,ia_)*pls(ib_,ic_))
                    tl = 2*(p0l(ia_,ic_)*p0l(id_,ib_) - p0l(ia_,id_)*p0l(ic_,ib_))
                    tl = tl + 2*(pll(ia_,ic_)*pll(id_,ib_) + pll(ic_,ia_)*pll(ib_,id_) - &
                         pll(ia_,id_)*pll(ic_,ib_) - pll(id_,ia_)*pll(ib_,ic_))
                    ts = ts*is
                    tl = tl*is
                End If
            End If
            ts = ts*4
            tl = tl*4
        End Subroutine lsc_term

    End Subroutine csf_composition

    Real(dp) Function lsc_one(iop, ia, ib)
        ! one-electron matrix elements <ia|o|ib> between relativistic one-electron states, copied from the
        ! pconf functions plus_l (iop=1), p0_l (2), plus_s (3), p0_s (4) used by lsj; the radial overlap
        ! of the two j of one n l is taken as 1
        Implicit None
        Integer, Intent(In) :: iop, ia, ib
        Integer :: na, nb, ja, jb, la, lb, msa, msb, mja, mjb, mla, mlb
        Real(dp) :: t, ta, tb

        t = 0.d0
        lsc_one = 0.d0
        If (iop == 1 .or. iop == 3) Then
            If (Jz(ia) /= Jz(ib)+2) Return
        Else
            If (Jz(ia) /= Jz(ib)) Return
        End If
        na = Nh(ia)
        nb = Nh(ib)
        If (Nn(na) /= Nn(nb) .or. Ll(na) /= Ll(nb)) Return
        ja = Jj(na)
        jb = Jj(nb)
        la = Ll(na)
        lb = Ll(nb)
        mja = Jz(ia)
        mjb = Jz(ib)
        Select Case (iop)
        Case (1)        ! plus_l
            Do msa = -1, 1, 2
                msb = msa
                mla = (mja-msa)/2
                mlb = (mjb-msb)/2
                If (Abs(mla) > la .or. Abs(mlb) > lb) Cycle
                Call cg_pair(msa, ta, tb)
                t = t - Sqrt(0.5d0*(lb*(lb+1.d0)-mlb*(mlb+1.d0)))*ta*tb
            End Do
        Case (2)        ! p0_l
            Do msa = -1, 1, 2
                mla = (mja-msa)/2
                If (Abs(mla) > la) Cycle
                Call cg_pair(msa, ta, tb)
                t = t + mla*(ta*tb)
            End Do
        Case (3)        ! plus_s
            msa = 1
            mla = (mja-msa)/2
            If (Abs(mla) > la) Return
            ta = 0.d0
            If (ja == 2*la+1) ta =  Sqrt((ja+mja)/(2.d0*ja))
            If (ja == 2*la-1) ta = -Sqrt((ja-mja+2.d0)/(2.d0*ja+4.d0))
            tb = 0.d0
            If (jb == 2*lb+1) tb = Sqrt((jb-mjb)/(2.d0*jb))
            If (jb == 2*lb-1) tb = Sqrt((jb+mjb+2.d0)/(2.d0*jb+4.d0))
            t = -Sqrt(0.5d0)*ta*tb
        Case (4)        ! p0_s
            Do msa = -1, 1, 2
                mla = (mja-msa)/2
                If (Abs(mla) > la) Cycle
                Call cg_pair(msa, ta, tb)
                t = t + 0.5d0*msa*(ta*tb)
            End Do
        End Select
        lsc_one = t

    Contains

        Subroutine cg_pair(ms, xa, xb)
            ! <l m_l 1/2 m_s|j m_j> of states ia and ib for spin projection ms (units of 1/2)
            Integer, Intent(In) :: ms
            Real(dp), Intent(Out) :: xa, xb
            xa = 0.d0
            xb = 0.d0
            If (ms == 1) Then
                If (ja == 2*la+1) xa =  Sqrt((ja+mja)/(2.d0*ja))
                If (ja == 2*la-1) xa = -Sqrt((ja-mja+2.d0)/(2.d0*ja+4.d0))
                If (jb == 2*lb+1) xb =  Sqrt((jb+mjb)/(2.d0*jb))
                If (jb == 2*lb-1) xb = -Sqrt((jb-mjb+2.d0)/(2.d0*jb+4.d0))
            Else
                If (ja == 2*la+1) xa = Sqrt((ja-mja)/(2.d0*ja))
                If (ja == 2*la-1) xa = Sqrt((ja+mja+2.d0)/(2.d0*ja+4.d0))
                If (jb == 2*lb+1) xb = Sqrt((jb-mjb)/(2.d0*jb))
                If (jb == 2*lb-1) xb = Sqrt((jb+mjb+2.d0)/(2.d0*jb+4.d0))
            End If
        End Subroutine cg_pair

    End Function lsc_one

    Subroutine build_j2(n1, n2, ndi, idet1, idet2, zz)
        Implicit None
        Integer, Intent(In)    :: n1, n2, ndi
        Integer, Allocatable, Intent(InOut) :: idet1(:), idet2(:)
        Real(dp), Intent(InOut) :: zz(ndi,ndi)

        Integer :: n, k, nf, is, ia, ib, ic, id, iq, na, ja, ma, jq0, jq, i1, i2
        Real(dp) :: t

        Do n = n1, n2
            idet1(1:Ne) = Iarr(1:Ne,n)
            Do k = n1, n
                idet2(1:Ne) = Iarr(1:Ne,k)
                t = 0.d0
                If (k /= n) Then
                    Call Rspq(idet1,idet2,is,nf,ia,ic,ib,id)
                    If (nf /= 2) Cycle
                    t = plj(ia,ic)*plj(id,ib)+plj(ic,ia)*plj(ib,id)-plj(ia,id)*plj(ic,ib)-plj(id,ia)*plj(ib,ic)
                    t = t*is
                    If (t == 0.d0) Cycle
                Else
                    t = mj*mj
                    Do iq = 1, Ne
                        ia = idet1(iq)
                        na = nh(ia)
                        ja = jj(na)
                        ma = jz(ia)
                        t  = t + ja*(ja+2) - ma**2
                        jq0 = iq+1
                        If (jq0 > Ne) Cycle
                        Do jq = jq0, Ne
                            ib = idet1(jq)
                            t  = t - plj(ia,ib)**2 - plj(ib,ia)**2
                        End Do
                    End Do
                    If (t == 0.d0) Cycle
                End If
                i1 = n-n1+1
                i2 = k-n1+1
                zz(i1,i2) = t
                zz(i2,i1) = t
            End Do
        End Do
    End Subroutine build_j2

    Subroutine nonequiv_conf(nconf)
        ! Groups the configurations into classes with the same multiset of (l, j, q) and permutes the
        ! shells of every later member of a class (nip, nq) so that each position has the same (l, j, q)
        ! as in the class representative. The CSF coefficients of the representative are then reused for
        ! the member, so this position match is required. The original permutation loop can fail when a
        ! class holds two pairs of same-type shells; such members are
        ! redone with a first-match loop. Unaffected members keep their old permutation, so their CSFs
        ! and H elements are unchanged. Runs on the master only.
        Use mpi_f08
        Implicit None
        Integer :: nconf

        Integer :: iconf, iconf_neq, jconf, njj, nj, nii, ni, nsj, nj0, nsi, ni0, nii1, ni1, i, nfixed, ierr
        Integer, Allocatable, Dimension(:) :: ind_nj, nip_save, nq_save
        Character(Len=256) :: strfmt

        write( *,'(/4x,a)') 'Creating list of nonequivalent  configurations...'

        Allocate(ni_conf(nconf), nf_conf(nconf), nc_neq(nconf), ind_nj(Ns))
        nfixed = 0
        nip_input = nip
        nq_input  = nq

        do iconf=1,nconf
          ni_conf(iconf)=nc0(iconf)+1
          nf_conf(iconf)=nc0(iconf)+Nvc(iconf)
        end do

        iconf_neq=0

        conf1: do iconf=1,nconf
            conf2: do jconf=1,iconf-1
                do njj=ni_conf(jconf),nf_conf(jconf)
                    nj=nip(njj)
                    ind_nj(nj)=0
                enddo
                inner: do nii=ni_conf(iconf),nf_conf(iconf)
                    ni=nip(nii)
                    Do njj=ni_conf(jconf),nf_conf(jconf)
                        nj=nip(njj)
                        if (ind_nj(nj).eq.1) Cycle
                        if (ll(ni).ne.ll(nj)) Cycle
                        if (jj(ni).ne.jj(nj)) Cycle
                        if (nq(nii).ne.nq(njj)) Cycle
                        ind_nj(nj)=1
                        Cycle inner
                    End Do
                    Cycle conf2
                End Do inner
                do nii=ni_conf(iconf),nf_conf(iconf)
                    ni=nip(nii)
                    ind_nj(ni)=0
                end do
                nip_save = nip(ni_conf(iconf):nf_conf(iconf))
                nq_save  = nq(ni_conf(iconf):nf_conf(iconf))
                nsj=nf_conf(jconf)-ni_conf(jconf)+1
                do nj0=1,nsj
                    njj=nj0+ni_conf(jconf)-1
                    nj=nip(njj)
                    nsi=nf_conf(iconf)-ni_conf(iconf)+1
                    Do ni0=1,nsi
                        nii=ni0+ni_conf(iconf)-1
                        ni=nip(nii)
                        If (ind_nj(ni).eq.1) Cycle
                        If (ll(ni).ne.ll(nj)) Cycle
                        If (jj(ni).ne.jj(nj)) Cycle
                        If (nq(nii).ne.nq(njj)) Cycle
                        If (nj0.ne.ni0) Then
                            nii1=nj0+ni_conf(iconf)-1
                            ni1=nip(nii1)
                            i=nip(nii1)
                            nip(nii1)=nip(nii)
                            nip(nii)=i
                            i=nq(nii1)
                            nq(nii1)=nq(nii)
                            nq(nii)=i
                            i=ind_nj(ni1)
                            ind_nj(ni1)=ind_nj(ni)
                            ind_nj(ni)=i
                        End If
                    End Do
                End Do
                If (.not. same_order(iconf, jconf)) Then
                    ! redo from the original order: for each position of the representative, take the first
                    ! matching shell among the member positions not fixed yet
                    nip(ni_conf(iconf):nf_conf(iconf)) = nip_save
                    nq(ni_conf(iconf):nf_conf(iconf))  = nq_save
                    nsi=nf_conf(iconf)-ni_conf(iconf)+1
                    Do nj0=1,Min(nsj,nsi)
                        njj=nj0+ni_conf(jconf)-1
                        nj=nip(njj)
                        Do ni0=nj0,nsi
                            nii=ni0+ni_conf(iconf)-1
                            ni=nip(nii)
                            If (ll(ni) /= ll(nj) .or. jj(ni) /= jj(nj) .or. nq(nii) /= nq(njj)) Cycle
                            If (ni0 /= nj0) Then
                                nii1=nj0+ni_conf(iconf)-1
                                i=nip(nii1); nip(nii1)=nip(nii); nip(nii)=i
                                i=nq(nii1);  nq(nii1)=nq(nii);   nq(nii)=i
                            End If
                            Exit
                        End Do
                    End Do
                    If (.not. same_order(iconf, jconf)) Then
                        write( *,'(4x,a,i0,a,i0)') 'ERROR: nonequiv_conf cannot match the shells of configuration ', &
                            iconf, ' to its class representative ', jconf
                        write(11,'(4x,a,i0,a,i0)') 'ERROR: nonequiv_conf cannot match the shells of configuration ', &
                            iconf, ' to its class representative ', jconf
                        Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
                    End If
                    nfixed = nfixed + 1
                End If
                nc_neq(iconf)=nc_neq(jconf)
                Cycle conf1
            end do conf2
            iconf_neq=iconf_neq+1
            nc_neq(iconf)=iconf_neq
        end do conf1

        Deallocate(ind_nj)

        nconf_neq=iconf_neq
        strfmt = '(4x,"Number of nonequivalent configurations:",i7,/)'
        write( *,strfmt) nconf_neq
        write(11,strfmt) nconf_neq
        If (nfixed > 0) Then
            strfmt = '(4x,"nonequiv_conf: shell order of ",i0," configurations rebuilt by the first-match loop",/)'
            write( *,strfmt) nfixed
            write(11,strfmt) nfixed
        End If

    Contains

        Logical Function same_order(ic, jc)
            ! True if configuration ic has the same number of shells as jc and the same (l, j, q) at
            ! every position
            Integer, Intent(In) :: ic, jc
            Integer :: k, a, b
            same_order = (nf_conf(ic)-ni_conf(ic) == nf_conf(jc)-ni_conf(jc))
            If (.not. same_order) Return
            Do k = 0, nf_conf(ic)-ni_conf(ic)
                a = ni_conf(ic)+k
                b = ni_conf(jc)+k
                If (ll(nip(a)) /= ll(nip(b)) .or. jj(nip(a)) /= jj(nip(b)) .or. nq(a) /= nq(b)) Then
                    same_order = .False.
                    Return
                End If
            End Do
        End Function same_order

    End Subroutine nonequiv_conf

    Subroutine formh_sym(nconf,ncsf,nccj,max_ndcs,mype,npes)
        Use mpi_f08
        Use vaccumulator
        Use determinants, Only : calcNd0
        Use str_fmt, Only : startTimer, stopTimer, FormattedMemSize
        Implicit None

        Integer :: mype, npes, mpierr
        Integer :: nconf, ncsf, max_ndcs
        Integer(Kind=int64) :: nccj
        Integer :: iconf, iconf_neq, nci, ndi, jconf, jconf_neq, ncj, ndj, idf
        Integer(Kind=int64) :: numzero
        Integer :: n, k, jc, jc2, ic
        Logical :: skip_emu
        Integer(Kind=int64) :: counter1, counter2
        Integer :: j, mesplit, iconf_local_count
        Integer :: an_id, num_done, sender, iconf_task
        Integer(Kind=int64) :: ih8_max
        Integer, Parameter    :: nhthr = 8
        Real(dp), Parameter   :: hthr(nhthr) = [1.d-14, 1.d-12, 1.d-10, 1.d-8, 1.d-6, 1.d-5, 1.d-4, 1.d-3]
        Integer(Kind=int64)   :: hcount(nhthr), ihval, nkeep, nkeep_tot
        Integer :: ihthr, envStat
        Character(Len=32) :: envStr
        Type(MPI_STATUS) :: status
        Integer, Allocatable, Dimension(:) :: idet1, idet2
        Integer(Kind=int64) :: val_pos
        Type(IVAccumulator)   :: iva1, iva2
        Integer               :: vaGrowBy
        Integer(Kind=int64)   :: s1, stot, ih8_before
        Integer(Kind=int64)   :: maxmem, statmem, statmem_copy, NumH_running, maxme_running
        Real(dp) :: Hmin, hij
        Real(dp), Allocatable, Dimension(:) :: buf
        Real(dp), Allocatable, Dimension(:,:) :: zzc
        Character(Len=16)     :: memStr, memStr2, memStr3, memStr4, memStr5, memTotStr, memTotStr2, counterStr, timeStr
        Integer, Parameter    :: send_tag = 2001, return_tag = 2002
        Type(MPI_Datatype) :: mpi_type_real

        If (type_real == sp) Then
            mpi_type_real = MPI_REAL
        Else
            mpi_type_real = MPI_DOUBLE_PRECISION
        End If

        If (.not. allocated(zzc)) allocate(zzc(max_ndcs,max_ndcs))
        If (.not. allocated(buf)) allocate(buf(max_ndcs))
        If (.not. allocated(idet1)) allocate(idet1(Ne))
        If (.not. allocated(idet2)) allocate(idet2(Ne))

        vaGrowBy = vaBinSize
        Call startTimer(stot)

        If (mype==0) Then
            Write(counterStr,fmt='(I16)') vaGrowBy
            Write(*,'(A)') ' vaGrowBy = '//Trim(AdjustL(counterStr))
            If (npes == 1) Then
                print*, '========== Starting comparison stage of FormH_sym =========='
            Else
                print*, '========== Estimating row costs of FormH_sym =========='
            End If
        End If

        Call IVAccumulatorInit(iva1, vaGrowBy)
        Call IVAccumulatorInit(iva2, vaGrowBy)

        mesplit = max(1, nconf / 10)
        j = 1
        iconf_local_count = 0
        Call startTimer(s1)
        NumH_running   = 0_int64
        maxme_running  = 0_int64

        NumH=0
        Kherr=0
        Kgerr=0
        numzero=0_int64
        hcount = 0_int64
        Hmin=0.d0
        Hamil%minval = 0.d0

        ! Stored elements with |H| <= hdrop are dropped, diagonal elements excepted. Positions of whole
        ! interacting blocks are generated, so many values are exact or rounding-level zeros (most of them
        ! for kCSF=3). hdrop = Drop of CONF.INP (params; read on the master, broadcast with Nemu;
        ! default 1e-12; 0 drops exact zeros only; a negative value keeps every element, as before).
        ! The environment variable CONF_HDROP of earlier versions of this branch is no longer read.
        If (mype == 0) Then
            Call Get_Environment_Variable('CONF_HDROP', envStr, status=envStat)
            If (envStat == 0 .and. Len_Trim(envStr) > 0) Write(*,'(A)') ' WARNING: CONF_HDROP="'// &
                Trim(envStr)//'" is ignored; set Drop= in the CONF.INP header instead'
        End If
        if (Ksig.EQ.2) then
           iscr=0
           xscr=0
           If (mype == 0) write(*,*) 'Screening is included'
        end if

        ! calculation of the matrix elements
        If (npes == 1) Then
            do iconf=1,nconf
                iconf_local_count = iconf_local_count + 1
                If (mod(iconf_local_count, mesplit)==0 .and. j < 10) Then
                    Call stopTimer(s1, timeStr)
                    maxmem  = ih8 * (8_int64 + int(type_real, int64))
                    statmem_copy = memEstimate + maxmem
                    statmem = max(memEstimate + memDvdsn - memFormH + maxmem, statmem_copy)
                    Call FormattedMemSize(maxmem, memStr3)
                    Call FormattedMemSize(maxmem, memStr2)
                    Call FormattedMemSize(statmem, memTotStr)
                    Call FormattedMemSize(memTotalPerCPU, memTotStr2)
                    Write(counterStr,fmt='(I16)') ih8
                    Write(*,'(2X,A,1X,I3,A)'), 'FormH_sym comparison stage:', j*10, '% done in '// trim(timeStr)// '; '// &
                                                Trim(AdjustL(counterStr)) // ' elements'
                    Write(*,'(4X,A)'), 'Memory: (HamiltonianTotal='// trim(memStr3)//', HamiltonianMaxMemPerCore='// trim(memStr2)//')'
                    If (memTotalPerCPU /= 0 .and. statmem > memTotalPerCPU) Then
                        Write(*,'(A,A,A,A)'), 'At least '// Trim(memTotStr), ' is required to finish conf, but only ', &
                                                Trim(memTotStr2) ,' is available.'
                        Stop
                    End If
                    j = j + 1
                End If
                iconf_neq=nc_neq(iconf)
                nci=ndcs(iconf_neq)
                if (nci.eq.0) cycle
                ndi=ndc(iconf)
                do jconf=1,iconf
                    jconf_neq=nc_neq(jconf)
                    ncj=ndcs(jconf_neq)
                    if (ncj.eq.0) cycle
                    ndj=ndc(jconf)
                    skip_emu = (jconf > Nemu)
                    idf=idif(iconf,jconf)
                    if (idf.gt.2) cycle
                    If (skip_emu .and. idf > 0) Cycle
                    do ic=1,nci
                        jc2=ncj
                        if (iconf.eq.jconf) jc2=ic
                        do jc=1,jc2
                            If (skip_emu .and. jc /= ic) Cycle
                            ih8=ih8+1
                            n=ic+mdcs(iconf)
                            k=jc+mdcs(jconf)
                            Call IVAccumulatorAdd(iva1, n)
                            Call IVAccumulatorAdd(iva2, k)
                        end do
                    end do
                end do
            end do
            NumH=ih8
            maxmem  = ih8 * (8_int64 + int(type_real, int64))
            statmem_copy = memEstimate + maxmem
            statmem = max(memEstimate + memDvdsn - memFormH + maxmem, statmem_copy)
            Call stopTimer(s1, timeStr)
            Call FormattedMemSize(maxmem, memStr3)
            Call FormattedMemSize(maxmem, memStr2)
            Call FormattedMemSize(memStaticArrays, memStr4)
            Call FormattedMemSize(memDvdsn, memStr5)
            Call FormattedMemSize(statmem, memStr)
            Call FormattedMemSize(memTotalPerCPU, memTotStr2)
            Write(counterStr,fmt='(I16)') ih8
            Write(*,'(2X,A,1X,I3,A)') 'FormH_sym comparison stage:', 100, '% done in '//trim(timeStr)// '; '// &
                                        Trim(AdjustL(counterStr)) // ' elements'
            Write(*,'(4X,A)') 'Memory: (HamiltonianTotal='// trim(memStr3)//', HamiltonianMaxMemPerCore='// trim(memStr2)//')'
            Write(*,'(A)') 'SUMMARY - (total = '// trim(memStr) // ', static = ' // trim(memStr4) &
                                // ', davidson = ' // trim(memStr5) &
                                // ', Hamiltonian = ' // trim(memStr2) // ')'
            If (memTotalPerCPU /= 0) Then
                If (statmem > memTotalPerCPU) Then
                    Write(*,'(A,A,A,A)') 'At least '// Trim(memStr), ' is required to finish conf, but only ', &
                                            Trim(memTotStr2) ,' is available.'
                    Stop
                Else If (statmem < memTotalPerCPU) Then
                    Write(*,'(A,A,A,A)') 'At least '// Trim(memStr), ' is required to finish conf, and ' , &
                                            Trim(memTotStr2) ,' is available.'
                End If
            Else
                Write(*,'(2X,A,A)') 'At least '// Trim(memStr), ' is required to finish conf, &
                                        but available memory was not saved to environment'
            End If
        Else
            ! MPI: rows are dispatched by estimated cost and formed in one stage
            Call dynamic_stage
        End If

        ! ===================== CALCULATION STAGE (serial path) =====================
        If (npes == 1) Then
        Call MPI_AllReduce(ih8, NumH, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpierr)
        Call MPI_AllReduce(ih8, ih8_max, 1, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, mpierr)

        Call IVAccumulatorCopy(iva1, Hamil%row, counter1)
        Call IVAccumulatorReset(iva1)
        Call IVAccumulatorCopy(iva2, Hamil%col, counter2)
        Call IVAccumulatorReset(iva2)
        
        Allocate(Hamil%val(ih8))
        If (mype == 0) Then
            print*, '========== Starting calculation stage of FormH_sym =========='
        End If

        j = 1
        Call startTimer(s1)
        val_pos = 0_int64
        Hmin = 0.d0
        Hamil%minval = 0.d0
            do iconf=1,nconf
                If (ih8 > 0 .and. val_pos * 10 / ih8 >= int(j, int64) .and. j <= 10) Then
                    Call stopTimer(s1, timeStr)
                    Write(*,'(2X,A,1X,I3,A)') 'FormH_sym calculation stage:', j*10, '% done in '// trim(timeStr)
                    j = j + 1
                End If
                iconf_neq=nc_neq(iconf)
                nci=ndcs(iconf_neq)
                if (nci.eq.0) cycle
                ndi=ndc(iconf)
                do jconf=1,iconf
                    jconf_neq=nc_neq(jconf)
                    ncj=ndcs(jconf_neq)
                    if (ncj.eq.0) cycle
                    ndj=ndc(jconf)
                    skip_emu = (jconf > Nemu)
                    idf=idif(iconf,jconf)
                    if (idf.gt.2) cycle
                    If (skip_emu .and. idf > 0) Cycle  
                    If (skip_emu) Then
                        Do ic=1,nci
                            val_pos = val_pos + 1
                            hij = Eav(iconf)
                            Hamil%val(val_pos) = hij
                            If (hij /= 0.d0) Then
                                n=ic+mdcs(iconf)
                                If (n == 1) Hmin=hij
                                If (hij < Hmin) Hmin = hij
                                Hamil%minval = Hmin
                            Else
                                numzero=numzero+1
                            End If
                        End Do
                    Else
                        Call compute_zzc_block(iconf, jconf, idf, nci, ndi, ncj, ndj, iconf_neq, jconf_neq, ccj_module, zzc, buf, idet1, idet2)
                        do ic=1,nci
                            jc2=ncj
                            if (iconf.eq.jconf) jc2=ic
                            do jc=1,jc2
                                val_pos = val_pos + 1
                                hij = zzc(ic,jc)
                                Hamil%val(val_pos) = hij
                                if (hij.NE.0.d0) then
                                    n=ic+mdcs(iconf)
                                    k=jc+mdcs(jconf)
                                    if (n.EQ.1.AND.k.EQ.1) Hmin=hij
                                    if (n.EQ.k.AND.hij.LT.Hmin) Hmin=hij
                                    Hamil%minval = Hmin
                                else
                                    numzero=numzero+1
                                end if
                            end do
                        end do
                    End If
                end do
            end do
            If (ih8 > 0 .and. j == 10) Then
                Call stopTimer(s1, timeStr)
                Write(*,'(2X,A,1X,I3,A)') 'FormH_sym calculation stage:', 100, '% done in '// trim(timeStr)
            End If
        End If

        memEstimate = memEstimate + ih8_max * 16

        Call MPI_AllReduce(MPI_IN_PLACE, numzero, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpierr)

        ! give all cores Hmin, the minimum matrix element value (local min first, then global reduce)
        Hamil%minval = minval(Hamil%val(1:ih8))
        Call MPI_AllReduce(MPI_IN_PLACE, Hamil%minval, 1, mpi_type_real, MPI_MIN, MPI_COMM_WORLD, mpierr)
        
        ! Size distribution of the stored elements: what a threshold on H would keep. All elements of an
        ! interacting block are stored, so this count shows the sparsity of the CSF basis that NumH hides.
        ! (the MPI path counts them in dynamic_stage, before dropping)
        If (npes == 1) Then
            Do ihval = 1_int64, ih8
                Do ihthr = 1, nhthr
                    If (Abs(Hamil%val(ihval)) > hthr(ihthr)) hcount(ihthr) = hcount(ihthr) + 1_int64
                End Do
            End Do
        End If
        Call MPI_AllReduce(MPI_IN_PLACE, hcount, nhthr, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpierr)

        ! Serial path: drop the stored elements with |H| <= hdrop, diagonal elements excepted (the MPI path
        ! drops them as they are formed, in dynamic_stage).
        ! (row and col are not allocated on a rank without elements)
        If (npes == 1 .and. hdrop >= 0.d0 .and. ih8 > 0_int64) Then
            nkeep = 0_int64
            Do ihval = 1_int64, ih8
                If (Abs(Hamil%val(ihval)) > hdrop .or. Hamil%row(ihval) == Hamil%col(ihval)) Then
                    nkeep = nkeep + 1_int64
                    Hamil%row(nkeep) = Hamil%row(ihval)
                    Hamil%col(nkeep) = Hamil%col(ihval)
                    Hamil%val(nkeep) = Hamil%val(ihval)
                End If
            End Do
            ! shrink the arrays so that the memory is returned before RedistributeHamCSR
            Call resize_int(Hamil%row, nkeep, nkeep)
            Call resize_int(Hamil%col, nkeep, nkeep)
            Call resize_real(Hamil%val, nkeep, nkeep)
            ih8 = nkeep
        End If
        Call MPI_AllReduce(ih8, nkeep_tot, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpierr)

        If (mype == 0) print*, '========== Formation of Hamiltonian matrix completed =========='

        If (mype == 0) Then
            ! Write number of non-zero matrix elements
            Write(counterStr,fmt='(I16)') NumH-numzero
            Write( 6,'(4X,"NumH = ",A)') Trim(AdjustL(counterStr))
            Write(11,'(4X,"NumH = ",A)') Trim(AdjustL(counterStr))

            ! Write number of zero-valued matrix elements
            Write(counterStr,fmt='(I16)') numzero
            Write( 6,'(4X,"numzero = ",A)') Trim(AdjustL(counterStr))
            Write(11,'(4X,"numzero = ",A)') Trim(AdjustL(counterStr))

            ! Write value of lowest matrix element
            Write(counterStr,fmt='(F14.8)') Hamil%minval
            Write( 6,'(4X,"Hmin = ",A)') Trim(AdjustL(counterStr))
            Write(11,'(4X,"Hmin = ",A)') Trim(AdjustL(counterStr))

            ! Write number of stored elements above each threshold
            Do ihthr = 1, nhthr
                Write(counterStr,fmt='(I16)') hcount(ihthr)
                Write( 6,'(4X,"NumH(|H| > ",ES7.0,") = ",A)') hthr(ihthr), Trim(AdjustL(counterStr))
                Write(11,'(4X,"NumH(|H| > ",ES7.0,") = ",A)') hthr(ihthr), Trim(AdjustL(counterStr))
            End Do

            ! Number of elements kept for the Davidson procedure
            Write(counterStr,fmt='(I16)') nkeep_tot
            If (hdrop >= 0.d0) Then
                Write( 6,'(4X,"NumH kept (|H| > ",ES8.1," or diagonal) = ",A)') hdrop, Trim(AdjustL(counterStr))
                Write(11,'(4X,"NumH kept (|H| > ",ES8.1," or diagonal) = ",A)') hdrop, Trim(AdjustL(counterStr))
            Else
                Write( 6,'(4X,"NumH kept (all stored, Drop < 0) = ",A)') Trim(AdjustL(counterStr))
                Write(11,'(4X,"NumH kept (all stored, Drop < 0) = ",A)') Trim(AdjustL(counterStr))
            End If
        End If

        deallocate(buf)
        deallocate(zzc)
        If (Allocated(zz_a)) Deallocate(zz_a, zz_b, zz_h, zz_pj)
        ! Private copies (CONF_CCJ_SHARED=0) are needed after FormH only by the master (unsym)
        If (.not. ccj_shared .and. mype /= 0 .and. ccj_alloc) Then
            Deallocate(ccj_module)
            ccj_alloc = .False.
        End If

        If (mype == 0) Then
            Call stopTimer(stot, timeStr)
            write(*,'(2X,A)') 'TIMING >>> FormH_sym took '// trim(timeStr) // ' to complete'
        End If

    Contains

        Subroutine dynamic_stage
            ! MPI path of formh_sym. First the cost of every configuration row is estimated (the ranks share
            ! the rows, then sum). The master then sends rows to the workers in order of decreasing cost, each
            ! to the next worker that becomes free, and a worker forms the positions and values of a row at
            ! once, keeping |H| > hdrop and the diagonal (keep_element). Largest-first dynamic dispatch
            ! bounds the finishing time by the average load plus the cost of one row and adapts to ranks of
            ! different speed; the old scheme handed out rows in order 1..nconf (the largest last) by the
            ! speed of a cheap comparison pass and kept that split for the expensive stage.
            ! Every CSF row is still formed by one rank in jconf order, so after RedistributeHamCSR the
            ! matrix is the same as with the old dispatch, for the same hdrop.
            ! Cost model of an (iconf, jconf) block (a proxy in units of about one operation, not timed):
            !   ndi*nci*ncj                  zzc update
            !   + fpre*ndi*ndj*(ncj + cpair)   prescreened determinant pairs: Hmatrix and the buf update
            ! fpre = 0.006 is a typical fraction of pairs the spectator prescreen keeps for idif = 0, 1
            ! and 2; cpair is the cost of one Hmatrix call relative to one multiply-add.
            Real(dp), Parameter :: fpre = 6.d-3, cpair = 1.d2
            Real(dp), Allocatable :: rcost(:)
            Integer(Kind=int64), Allocatable :: rcnt(:), okey(:)
            Integer, Allocatable :: order(:)
            Integer(Kind=int64) :: msg(3), rcnt_max, bound
            Real(dp) :: cost_tot, cost_done
            Integer :: nrow, irow

            ! ---- cost and element count per row ----
            Call startTimer(s1)
            Call IVAccumulatorReset(iva1)   ! not used on this path
            Call IVAccumulatorReset(iva2)
            Allocate(rcost(nconf), rcnt(nconf))
            rcost = 0.d0
            rcnt = 0_int64
            Do iconf = mype + 1, nconf, npes
                iconf_neq = nc_neq(iconf)
                nci = ndcs(iconf_neq)
                If (nci == 0) Cycle
                ndi = ndc(iconf)
                Do jconf = 1, iconf
                    jconf_neq = nc_neq(jconf)
                    ncj = ndcs(jconf_neq)
                    If (ncj == 0) Cycle
                    ndj = ndc(jconf)
                    skip_emu = (jconf > Nemu)
                    idf = idif(iconf, jconf)
                    If (idf > 2) Cycle
                    If (skip_emu .and. idf > 0) Cycle
                    If (skip_emu) Then
                        rcnt(iconf) = rcnt(iconf) + nci
                        rcost(iconf) = rcost(iconf) + nci
                    Else
                        If (iconf == jconf) Then
                            rcnt(iconf) = rcnt(iconf) + Int(nci, int64) * (nci + 1) / 2
                        Else
                            rcnt(iconf) = rcnt(iconf) + Int(nci, int64) * ncj
                        End If
                        rcost(iconf) = rcost(iconf) + Real(ndi, dp) * nci * ncj &
                                       + fpre * Real(ndi, dp) * ndj * (ncj + cpair)
                    End If
                End Do
            End Do
            Call MPI_AllReduce(MPI_IN_PLACE, rcost, nconf, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpierr)
            Call MPI_AllReduce(MPI_IN_PLACE, rcnt, nconf, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpierr)
            NumH = Sum(rcnt)
            rcnt_max = Maxval(rcnt)

            If (mype == 0) Then
                ! before dropping: total, and the dynamic-dispatch bound per worker (average + largest row)
                bound = NumH / (npes - 1) + rcnt_max
                maxmem = bound * (8_int64 + Int(type_real, int64))
                statmem_copy = memEstimate + maxmem
                statmem = Max(memEstimate + memDvdsn - memFormH + maxmem, statmem_copy)
                Call stopTimer(s1, timeStr)
                Call FormattedMemSize(NumH * (8_int64 + Int(type_real, int64)), memStr3)
                Call FormattedMemSize(maxmem, memStr2)
                Call FormattedMemSize(statmem, memStr)
                Call FormattedMemSize(memTotalPerCPU, memTotStr2)
                Write(counterStr, fmt='(I16)') NumH
                Write(*,'(2X,A)') 'FormH_sym row costs estimated in '//Trim(timeStr)//'; '// &
                                  Trim(AdjustL(counterStr))//' elements before dropping'
                Write(*,'(4X,A)') 'Memory before dropping: (HamiltonianTotal='//Trim(memStr3)// &
                                  ', HamiltonianMaxMemPerCore <= '//Trim(memStr2)//')'
                If (memTotalPerCPU /= 0 .and. statmem > memTotalPerCPU) Then
                    Write(*,'(A)') ' WARNING: up to '//Trim(memStr)//' per rank if nothing is dropped; '// &
                                   Trim(memTotStr2)//' available. The run stops if the kept elements exceed it.'
                End If
                Write(*,'(A)') ' ========== Starting calculation stage of FormH_sym (rows by decreasing cost) =========='
            End If

            Call startTimer(s1)
            If (mype == 0) Then
                ! ---- master: rows by decreasing estimated cost, to the next free worker ----
                Allocate(order(nconf), okey(nconf))
                nrow = 0
                Do iconf = 1, nconf
                    If (rcnt(iconf) == 0_int64) Cycle
                    nrow = nrow + 1
                    order(nrow) = iconf
                    okey(nrow) = -Nint(rcost(iconf), int64)
                End Do
                Call sort_hash(nrow, okey, order)
                cost_tot = Sum(rcost)
                cost_done = 0.d0
                NumH_running = 0_int64
                maxme_running = 0_int64
                j = 1
                irow = 0
                num_done = 0
                Do an_id = 1, npes - 1
                    If (irow < nrow) Then
                        irow = irow + 1
                        Call MPI_SEND(order(irow), 1, MPI_INTEGER, an_id, send_tag, MPI_COMM_WORLD, mpierr)
                    Else
                        Call MPI_SEND(-1, 1, MPI_INTEGER, an_id, send_tag, MPI_COMM_WORLD, mpierr)
                        num_done = num_done + 1
                    End If
                End Do
                Do While (num_done < npes - 1)
                    ! msg = (row, elements kept from it, elements kept on that worker so far)
                    Call MPI_RECV(msg, 3, MPI_INTEGER8, MPI_ANY_SOURCE, return_tag, MPI_COMM_WORLD, status, mpierr)
                    sender = status%MPI_SOURCE
                    cost_done = cost_done + rcost(msg(1))
                    NumH_running = NumH_running + msg(2)
                    maxme_running = Max(maxme_running, msg(3))
                    maxmem = maxme_running * (8_int64 + Int(type_real, int64))
                    statmem = Max(memEstimate + memDvdsn - memFormH + maxmem, memEstimate + maxmem)
                    If (memTotalPerCPU /= 0 .and. statmem > memTotalPerCPU) Then
                        Call FormattedMemSize(statmem, memStr)
                        Call FormattedMemSize(memTotalPerCPU, memTotStr2)
                        Write(*,'(A)') 'At least '//Trim(memStr)//' is required to finish conf, but only '// &
                                       Trim(memTotStr2)//' is available.'
                        Call MPI_Abort(MPI_COMM_WORLD, 1, mpierr)
                    End If
                    Do While (j <= 10 .and. cost_done >= cost_tot * j / 10.d0 * (1.d0 - 1.d-9))
                        Call stopTimer(s1, timeStr)
                        Call FormattedMemSize(NumH_running * (8_int64 + Int(type_real, int64)), memStr3)
                        Call FormattedMemSize(maxmem, memStr2)
                        Write(counterStr, fmt='(I16)') NumH_running
                        Write(*,'(2X,A,1X,I3,A)') 'FormH_sym calculation stage:', j*10, '% of estimated cost done in '// &
                                                  Trim(timeStr)//'; '//Trim(AdjustL(counterStr))//' elements kept'
                        Write(*,'(4X,A)') 'Memory: (HamiltonianTotal='//Trim(memStr3)// &
                                          ', HamiltonianMaxMemPerCore='//Trim(memStr2)//')'
                        j = j + 1
                    End Do
                    If (irow < nrow) Then
                        irow = irow + 1
                        Call MPI_SEND(order(irow), 1, MPI_INTEGER, sender, send_tag, MPI_COMM_WORLD, mpierr)
                    Else
                        Call MPI_SEND(-1, 1, MPI_INTEGER, sender, send_tag, MPI_COMM_WORLD, mpierr)
                        num_done = num_done + 1
                    End If
                End Do
                Deallocate(order, okey)
                ih8 = 0_int64
                Allocate(Hamil%val(0))
            Else
                ! ---- worker: form the rows it is sent ----
                ih8 = 0_int64
                Allocate(Hamil%row(2**20), Hamil%col(2**20), Hamil%val(2**20))
                Do
                    Call MPI_RECV(iconf_task, 1, MPI_INTEGER, 0, MPI_ANY_TAG, MPI_COMM_WORLD, status, mpierr)
                    If (iconf_task == -1) Exit
                    iconf = iconf_task
                    ih8_before = ih8
                    iconf_neq = nc_neq(iconf)
                    nci = ndcs(iconf_neq)
                    ndi = ndc(iconf)
                    Do jconf = 1, iconf
                        jconf_neq = nc_neq(jconf)
                        ncj = ndcs(jconf_neq)
                        If (ncj == 0) Cycle
                        ndj = ndc(jconf)
                        skip_emu = (jconf > Nemu)
                        idf = idif(iconf, jconf)
                        If (idf > 2) Cycle
                        If (skip_emu .and. idf > 0) Cycle
                        If (skip_emu) Then
                            Do ic = 1, nci
                                n = ic + mdcs(iconf)
                                Call keep_element(n, n, Eav(iconf))
                            End Do
                        Else
                            Call compute_zzc_block(iconf, jconf, idf, nci, ndi, ncj, ndj, iconf_neq, jconf_neq, &
                                                   ccj_module, zzc, buf, idet1, idet2)
                            Do ic = 1, nci
                                jc2 = ncj
                                If (iconf == jconf) jc2 = ic
                                Do jc = 1, jc2
                                    Call keep_element(ic + mdcs(iconf), jc + mdcs(jconf), zzc(ic,jc))
                                End Do
                            End Do
                        End If
                    End Do
                    msg = [Int(iconf, int64), ih8 - ih8_before, ih8]
                    Call MPI_SEND(msg, 3, MPI_INTEGER8, 0, return_tag, MPI_COMM_WORLD, mpierr)
                End Do
                Call resize_int(Hamil%row, ih8, ih8)
                Call resize_int(Hamil%col, ih8, ih8)
                Call resize_real(Hamil%val, ih8, ih8)
            End If
            Call MPI_AllReduce(ih8, ih8_max, 1, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, mpierr)
            If (mype == 0) Then
                Call stopTimer(s1, timeStr)
                Write(*,'(2X,A)') 'FormH_sym calculation stage: all rows done in '//Trim(timeStr)
            End If
            Deallocate(rcost, rcnt)
        End Subroutine dynamic_stage

        Subroutine keep_element(n, k, hij)
            ! Count the element (numzero, hcount) and append it to Hamil unless |H| <= hdrop off the diagonal
            Integer, Intent(In)  :: n, k
            Real(dp), Intent(In) :: hij
            Real(type_real) :: hv
            Integer :: it
            Integer(Kind=int64) :: cap

            hv = Real(hij, type_real)
            If (hij == 0.d0) numzero = numzero + 1_int64
            Do it = 1, nhthr
                If (Abs(hv) > hthr(it)) hcount(it) = hcount(it) + 1_int64
            End Do
            If (hdrop >= 0.d0 .and. Abs(hv) <= hdrop .and. n /= k) Return
            If (ih8 == Size(Hamil%val, kind=int64)) Then
                cap = Max(2_int64**20, ih8 + ih8 / 2)
                Call resize_int(Hamil%row, cap, ih8)
                Call resize_int(Hamil%col, cap, ih8)
                Call resize_real(Hamil%val, cap, ih8)
            End If
            ih8 = ih8 + 1_int64
            Hamil%row(ih8) = n
            Hamil%col(ih8) = k
            Hamil%val(ih8) = hv
        End Subroutine keep_element
    End Subroutine formh_sym

    Subroutine resize_int(a, n, nused)
        ! Reallocate a to n elements, keeping a(1:nused)
        Implicit None
        Integer, Allocatable, Intent(InOut) :: a(:)
        Integer(Kind=int64), Intent(In) :: n, nused
        Integer, Allocatable :: t(:)
        If (.not. Allocated(a)) Return
        If (Size(a, kind=int64) == n) Return
        Allocate(t(n))
        t(1:nused) = a(1:nused)
        Call Move_Alloc(t, a)
    End Subroutine resize_int

    Subroutine resize_real(a, n, nused)
        ! Reallocate a to n elements, keeping a(1:nused)
        Implicit None
        Real(type_real), Allocatable, Intent(InOut) :: a(:)
        Integer(Kind=int64), Intent(In) :: n, nused
        Real(type_real), Allocatable :: t(:)
        If (.not. Allocated(a)) Return
        If (Size(a, kind=int64) == n) Return
        Allocate(t(n))
        t(1:nused) = a(1:nused)
        Call Move_Alloc(t, a)
    End Subroutine resize_real

    Subroutine compute_zzc_block(iconf, jconf, idf, nci, ndi, ncj, ndj, iconf_neq, jconf_neq, ccj, zzc, buf, idet1, idet2)
        ! Compute the CSF-level matrix element block zzc(nci,ncj) = C_i^T H C_j for a given (iconf, jconf) pair.
        ! Called by the calculation stage of formh_sym.
        ! Only the determinant pairs whose spectator orbitals can allow a nonzero element reach Hmatrix
        ! (see spectator_prepare; idif = 0, 1, 2); every other pair of the block is zero.
        ! Small blocks (nci*ncj < zz_small): per determinant n of iconf, buf = (H C_j)(n,:), then the rank-1
        ! update zzc += C_i(n,:)^T buf, as before.
        ! Larger blocks: the nonzero H(n,k) of zz_nb determinants n are kept as partner lists (CSR); then
        ! B = (H C_j)(rows,:) is formed column by column of C_j (one column of ndj values stays in cache for
        ! all rows), A = C_i(rows,:) is gathered, and zzc += A^T B is one DGEMM. The rank-1 update read zzc
        ! along its second index (stride max_ndcs) and C_i with stride ndi, and was memory bound.
        ! The sums of a block are reordered, so zzc changes at the rounding level.
        Implicit None

        Integer,  Intent(In)    :: iconf, jconf, idf, nci, ndi, ncj, ndj, iconf_neq, jconf_neq
        Real(dp), Intent(In)    :: ccj(:)
        Real(dp), Intent(Out)   :: zzc(:,:)
        Real(dp), Intent(InOut) :: buf(:)
        Integer, Allocatable, Intent(InOut) :: idet1(:), idet2(:)
        External :: DGEMM
        Integer, Parameter :: zz_small = 1024
        Integer  :: n1, n2, k1, k2, n, k, id, jd, ic, jc, ip, npart, p, p0, nrow, ldz, r
        Integer  :: rp(zz_nb+1), rid(zz_nb)
        Integer(Kind=int64) :: iccj, jccj, ibase, jbase, off
        Logical  :: grouped, any_h, small
        Real(dp) :: hij, sm

        zzc(1:nci,1:ncj) = 0.d0
        ldz = Size(zzc, 1)
        n1 = mdc(iconf) + 1
        n2 = n1 + ndc(iconf) - 1
        k1 = mdc(jconf) + 1
        k2 = k1 + ndc(jconf) - 1
        ibase = iplace_cj(iconf_neq)
        jbase = iplace_cj(jconf_neq)
        small = (nci*ncj < zz_small)
        If (.not. small) Then
            ! work arrays: zz_nb rows of width max_ndcs; partner lists start with room for zz_nb full rows
            ! of 64 partners and grow when a row could overflow them
            If (.not. Allocated(zz_a)) Allocate(zz_a(zz_nb, Size(zzc,1)), zz_b(zz_nb, Size(zzc,2)))
            If (.not. Allocated(zz_h)) Allocate(zz_h(64*zz_nb), zz_pj(64*zz_nb))
        End If
        grouped = .false.
        If (idf <= 2) Call spectator_prepare(n1, k1, ndj, grouped)
        nrow = 0
        rp(1) = 0
        do n = n1, n2
            id = n - n1 + 1
            idet1(1:Ne) = Iarr(1:Ne,n)
            If (small) Then
                buf(1:ncj) = 0.d0
                any_h = .false.
            Else
                ! room for every partner of this row
                If (rp(nrow+1) + ndj > Size(zz_h)) Call zz_grow(rp(nrow+1) + ndj)
                p0 = rp(nrow+1)
                p = p0
            End If
            If (grouped) Then
                ! possible partners of determinant n, in determinant order
                Call spectator_partners(n, npart)
                do ip = 1, npart
                    jd = spec_part(ip)
                    k = k1 + jd - 1
                    idet2(1:Ne) = Iarr(1:Ne,k)
                    if (Kdsig.NE.0) E_k = Diag(k)
                    call Hmatrix(idf, idet1, idet2, hij)
                    if (dabs(hij).lt.1.d-20) cycle
                    If (small) Then
                        any_h = .true.
                        do jc = 1, ncj
                            jccj = jd + (jc-1)*ndj + jbase
                            buf(jc) = buf(jc) + hij*ccj(jccj)
                        end do
                    Else
                        p = p + 1
                        zz_h(p) = hij
                        zz_pj(p) = jd
                    End If
                end do
            Else
                do k = k1, k2
                    idet2(1:Ne) = Iarr(1:Ne,k)
                    if (Kdsig.NE.0) E_k = Diag(k)
                    call Hmatrix(idf, idet1, idet2, hij)
                    if (dabs(hij).lt.1.d-20) cycle
                    jd = k - k1 + 1
                    If (small) Then
                        any_h = .true.
                        do jc = 1, ncj
                            jccj = jd + (jc-1)*ndj + jbase
                            buf(jc) = buf(jc) + hij*ccj(jccj)
                        end do
                    Else
                        p = p + 1
                        zz_h(p) = hij
                        zz_pj(p) = jd
                    End If
                end do
            End If
            If (small) Then
                ! a row without partners adds nothing to zzc
                If (.not. any_h) cycle
                do ic = 1, nci
                    iccj = id + (ic-1)*ndi + ibase
                    do jc = 1, ncj
                        zzc(ic,jc) = zzc(ic,jc) + buf(jc)*ccj(iccj)
                    end do
                end do
            Else
                If (p == p0) cycle
                nrow = nrow + 1
                rp(nrow+1) = p
                rid(nrow) = id
                If (nrow == zz_nb) Call zz_flush()
            End If
        end do
        If (nrow > 0) Call zz_flush()

    Contains

        Subroutine zz_flush()
            ! zzc += A^T B for the nrow collected rows
            do jc = 1, ncj
                off = jbase + Int(jc-1, int64)*ndj
                do r = 1, nrow
                    sm = 0.d0
                    do p = rp(r)+1, rp(r+1)
                        sm = sm + zz_h(p)*ccj(off + zz_pj(p))
                    end do
                    zz_b(r, jc) = sm
                end do
            end do
            do ic = 1, nci
                off = ibase + Int(ic-1, int64)*ndi
                do r = 1, nrow
                    zz_a(r, ic) = ccj(off + rid(r))
                end do
            end do
            Call DGEMM('T', 'N', nci, ncj, nrow, 1.d0, zz_a, zz_nb, zz_b, zz_nb, 1.d0, zzc, ldz)
            nrow = 0
            rp(1) = 0
        End Subroutine zz_flush

        Subroutine zz_grow(nneed)
            Integer, Intent(In) :: nneed
            Real(dp), Allocatable :: th(:)
            Integer, Allocatable :: tj(:)
            Integer :: nn, nold
            nold = Size(zz_h)
            nn = Max(nneed, 2*nold)
            Allocate(th(nn), tj(nn))
            th(1:nold) = zz_h
            tj(1:nold) = zz_pj
            Call Move_alloc(th, zz_h)
            Call Move_alloc(tj, zz_pj)
        End Subroutine zz_grow

    End Subroutine compute_zzc_block

    Subroutine spectator_prepare(n1, k1, ndj, grouped)
        ! Prescreen for a block of compute_zzc_block. n1 and k1 are the first determinants of the row and
        ! column configurations, ndj the number of column determinants.
        ! Spectator shells have the same occupation in both configurations. If d electrons move between
        ! the configurations, a determinant pair differs by at least d orbitals outside the spectator shells,
        ! so its matrix element can be nonzero only if the spectator orbitals differ by at most 2-d orbitals.
        ! Full spectator shells are the same in every determinant and are left out; the other spectator
        ! shells are "active" (nact orbitals per determinant). The keys of a determinant are Zobrist hashes
        ! (XOR of fixed random keys) of its active spectator orbitals with 2-d of them removed:
        !   d = 2: one key, the hash of all active spectator orbitals (identical spectators).
        !   d = 1: nact "delete-one" keys. A pair one orbital apart shares exactly one key.
        !   d = 0: nact*(nact-1)/2 "delete-two" keys (diagonal blocks). A pair two orbitals apart shares
        !          exactly one key, a pair one apart nact-1 keys.
        ! Every pair that can interact shares a key; a hash collision only adds a pair that Hmatrix returns
        ! as zero. The column keys are sorted, ties in determinant order; spectator_partners returns the
        ! columns that share a key with a row determinant, without repeats and in determinant order.
        ! grouped = .false. (use the full loop) if d > 2 or nact <= 2-d (then every pair can interact).
        Implicit None

        Integer, Intent(In)  :: n1, k1, ndj
        Logical, Intent(Out) :: grouped
        Integer :: q, is, nmove, nact, ndel, jd, m, nkey, a, b
        Integer :: la(Ne)
        Integer(Kind=int64) :: x, hd

        If (.not. Allocated(zob_key)) Then
            ! xorshift64 sequence: shifts and XORs only, no integer overflow
            Allocate(zob_key(Nst), occ_i(Ns), occ_j(Ns), spec_shell(Ns), spec_cap(Ns))
            x = 88172645463325252_int64
            Do q = 1, Nst
                x = ieor(x, ishft(x, 13))
                x = ieor(x, ishft(x, -7))
                x = ieor(x, ishft(x, 17))
                zob_key(q) = x
            End Do
            spec_cap(1:Ns) = 0
            Do q = 1, Nst
                spec_cap(Nh(q)) = spec_cap(Nh(q)) + 1
            End Do
        End If

        occ_i(1:Ns) = 0
        occ_j(1:Ns) = 0
        Do q = 1, Ne
            occ_i(Nh(Iarr(q,n1))) = occ_i(Nh(Iarr(q,n1))) + 1
            occ_j(Nh(Iarr(q,k1))) = occ_j(Nh(Iarr(q,k1))) + 1
        End Do
        nmove = 0
        Do is = 1, Ns
            nmove = nmove + Max(0, occ_i(is) - occ_j(is))
        End Do
        grouped = (nmove <= 2)
        If (.not. grouped) Return
        spec_shell(1:Ns) = (occ_i(1:Ns) == occ_j(1:Ns) .and. occ_j(1:Ns) < spec_cap(1:Ns))
        nact = 0
        Do q = 1, Ne
            If (spec_shell(Nh(Iarr(q,k1)))) nact = nact + 1
        End Do
        ndel = 2 - nmove
        If (nact <= ndel) Then
            grouped = .false.
            Return
        End If
        spec_mode = nmove

        Select Case (ndel)
        Case (0)
            nkey = ndj
        Case (1)
            nkey = ndj * nact
        Case Default
            nkey = ndj * (nact * (nact - 1) / 2)
        End Select
        If (Allocated(spec_hash)) Then
            If (Size(spec_hash) < nkey) Deallocate(spec_hash, spec_perm)
        End If
        If (.not. Allocated(spec_hash)) Allocate(spec_hash(nkey), spec_perm(nkey))
        If (Allocated(spec_part)) Then
            If (Size(spec_part) < ndj) Deallocate(spec_part, spec_mark)
        End If
        If (.not. Allocated(spec_part)) Allocate(spec_part(ndj), spec_mark(ndj))

        m = 0
        Do jd = 1, ndj
            Call spectator_orbitals(k1 + jd - 1, la, a, hd)
            Select Case (ndel)
            Case (0)
                m = m + 1
                spec_hash(m) = hd
                spec_perm(m) = jd
            Case (1)
                Do a = 1, nact
                    m = m + 1
                    spec_hash(m) = ieor(hd, zob_key(la(a)))
                    spec_perm(m) = jd
                End Do
            Case Default
                Do a = 1, nact - 1
                    Do b = a + 1, nact
                        m = m + 1
                        spec_hash(m) = ieor(hd, ieor(zob_key(la(a)), zob_key(la(b))))
                        spec_perm(m) = jd
                    End Do
                End Do
            End Select
        End Do
        spec_nkey = m
        Call sort_hash(m, spec_hash, spec_perm)
        ! spec_mark(jd) = last row determinant that listed column jd; row indices n are > 0
        spec_mark(1:ndj) = 0
    End Subroutine spectator_prepare

    Subroutine spectator_orbitals(n, la, na, hd)
        ! Active spectator orbitals of determinant n in la(1:na) and their Zobrist hash hd
        ! (spec_shell set by spectator_prepare)
        Implicit None

        Integer, Intent(In)  :: n
        Integer, Intent(Out) :: la(:), na
        Integer(Kind=int64), Intent(Out) :: hd
        Integer :: q, l

        hd = 0_int64
        na = 0
        Do q = 1, Ne
            l = Iarr(q,n)
            If (.not. spec_shell(Nh(l))) Cycle
            na = na + 1
            la(na) = l
            hd = ieor(hd, zob_key(l))
        End Do
    End Subroutine spectator_orbitals

    Subroutine spectator_partners(n, npart)
        ! Column determinants (1..ndj) that share a key with row determinant n, ascending and without
        ! repeats, in spec_part(1:npart). Uses the table of the last call of spectator_prepare.
        Implicit None

        Integer, Intent(In)  :: n
        Integer, Intent(Out) :: npart
        Integer :: a, b, na, ig1, ig2
        Integer :: la(Ne)
        Integer(Kind=int64) :: hn

        Call spectator_orbitals(n, la, na, hn)
        If (spec_mode == 2) Then
            ! one key per column, sorted in determinant order within equal keys
            Call spectator_range(hn, ig1, ig2)
            npart = Max(0, ig2 - ig1 + 1)
            spec_part(1:npart) = spec_perm(ig1:ig1+npart-1)
            Return
        End If
        npart = 0
        Do a = 1, na
            If (spec_mode == 1) Then
                Call spectator_range(ieor(hn, zob_key(la(a))), ig1, ig2)
                Call add_partners(ig1, ig2)
            Else
                Do b = a + 1, na
                    Call spectator_range(ieor(hn, ieor(zob_key(la(a)), zob_key(la(b)))), ig1, ig2)
                    Call add_partners(ig1, ig2)
                End Do
            End If
        End Do
        Call sort_int(npart, spec_part)

    Contains

        Subroutine add_partners(ig1, ig2)
            ! append the columns at key positions ig1..ig2 that are not listed yet
            Integer, Intent(In) :: ig1, ig2
            Integer :: ig, jd
            Do ig = ig1, ig2
                jd = spec_perm(ig)
                If (spec_mark(jd) == n) Cycle
                spec_mark(jd) = n
                npart = npart + 1
                spec_part(npart) = jd
            End Do
        End Subroutine add_partners
    End Subroutine spectator_partners

    Subroutine spectator_range(hn, ig1, ig2)
        ! Positions ig1..ig2 in spec_hash(1:spec_nkey) that hold the key hn (ig2 < ig1 if there are none),
        ! by binary search
        Implicit None

        Integer(Kind=int64), Intent(In) :: hn
        Integer, Intent(Out) :: ig1, ig2
        Integer :: lo, hi, mid

        lo = 1
        hi = spec_nkey + 1
        Do While (lo < hi)
            mid = (lo + hi) / 2
            If (spec_hash(mid) < hn) Then
                lo = mid + 1
            Else
                hi = mid
            End If
        End Do
        ig1 = lo
        hi = spec_nkey + 1
        Do While (lo < hi)
            mid = (lo + hi) / 2
            If (spec_hash(mid) <= hn) Then
                lo = mid + 1
            Else
                hi = mid
            End If
        End Do
        ig2 = lo - 1
    End Subroutine spectator_range

    Subroutine sort_hash(n, h, p)
        ! Heapsort of the pairs (h(i), p(i)), i = 1..n, ascending in h, ties ascending in p
        Implicit None

        Integer, Intent(In) :: n
        Integer(Kind=int64), Intent(InOut) :: h(:)
        Integer, Intent(InOut) :: p(:)
        Integer :: i, iend, root, child, tp
        Integer(Kind=int64) :: th

        Do i = n/2, 1, -1
            root = i
            iend = n
            Do
                child = 2*root
                If (child > iend) Exit
                If (child < iend) Then
                    If (h(child) < h(child+1) .or. (h(child) == h(child+1) .and. p(child) < p(child+1))) child = child + 1
                End If
                If (h(root) < h(child) .or. (h(root) == h(child) .and. p(root) < p(child))) Then
                    th = h(root); h(root) = h(child); h(child) = th
                    tp = p(root); p(root) = p(child); p(child) = tp
                    root = child
                Else
                    Exit
                End If
            End Do
        End Do
        Do iend = n - 1, 1, -1
            th = h(1); h(1) = h(iend+1); h(iend+1) = th
            tp = p(1); p(1) = p(iend+1); p(iend+1) = tp
            root = 1
            Do
                child = 2*root
                If (child > iend) Exit
                If (child < iend) Then
                    If (h(child) < h(child+1) .or. (h(child) == h(child+1) .and. p(child) < p(child+1))) child = child + 1
                End If
                If (h(root) < h(child) .or. (h(root) == h(child) .and. p(root) < p(child))) Then
                    th = h(root); h(root) = h(child); h(child) = th
                    tp = p(root); p(root) = p(child); p(child) = tp
                    root = child
                Else
                    Exit
                End If
            End Do
        End Do
    End Subroutine sort_hash

    Subroutine sort_int(n, a)
        ! Heapsort of a(1:n), ascending
        Implicit None

        Integer, Intent(In) :: n
        Integer, Intent(InOut) :: a(:)
        Integer :: i, iend, root, child, t

        Do i = n/2, 1, -1
            root = i
            Do
                child = 2*root
                If (child > n) Exit
                If (child < n) Then
                    If (a(child) < a(child+1)) child = child + 1
                End If
                If (a(root) < a(child)) Then
                    t = a(root); a(root) = a(child); a(child) = t
                    root = child
                Else
                    Exit
                End If
            End Do
        End Do
        Do iend = n - 1, 1, -1
            t = a(1); a(1) = a(iend+1); a(iend+1) = t
            root = 1
            Do
                child = 2*root
                If (child > iend) Exit
                If (child < iend) Then
                    If (a(child) < a(child+1)) child = child + 1
                End If
                If (a(root) < a(child)) Then
                    t = a(root); a(root) = a(child); a(child) = t
                    root = child
                Else
                    Exit
                End If
            End Do
        End Do
    End Subroutine sort_int

    Subroutine Hmatrix(icomp,idet1,idet2,t)
        Use integrals, Only : Hint, Gint
        Implicit None

        Integer :: icomp, is, nf, i1, i2, j1, j2, iq, jq, jq0
        Integer, Allocatable, Dimension(:) :: idet1, idet2

        Real(dp) :: t

        call Rspq(idet1,idet2,is,nf,i1,i2,j1,j2)
        t=0.d0
        if (nf.LE.2) then
            if (nf.EQ.2) then
                !    determinants differ by two functions
                t=t+Gint(i2,j2,i1,j1)*is !### det_k goes first!
                if (kCSF.eq.0.and.icomp.EQ.0) t=t+Gj*F_J2(idet1,idet2)
            else
                if (nf.EQ.1) then
                !     determinants differ by one function
                 do iq=1,Ne
                    i1=idet1(iq)
                    if (i1.NE.j1) then
                       t=t+Gint(j2,i1,j1,i1)*is
                    end if
                 end do
                 t=t+Hint(j2,j1)*is
                else
                    !     determinants are equal
                    do iq=1,Ne
                        i1=idet1(iq)
                        jq0=iq+1
                        if (jq0.LE.Ne) then
                           do jq=jq0,Ne
                              j1=idet1(jq)
                              t=t+Gint(i1,j1,i1,j1)*is
                           end do
                        end if
                        t=t+Hint(i1,i1)*is
                    end do
                    if (kCSF.eq.0) t=t+Gj*F_J2(idet1,idet2)
                end if
           end if
        end if
    End Subroutine Hmatrix

    Real(type_real) Function F_J2(idet1, idet2) 
        Implicit None

        Integer, allocatable, dimension(:), intent(InOut) :: idet1, idet2
        Integer :: na, ja, ma, jq0, iq, jq, is, nf, ia, ib, ic, id
        Real(type_real)  :: t

        t=0_type_real
        call Rspq(idet1,idet2,is,nf,ia,ic,ib,id)
        Select Case(nf)
            Case(0) 
                t=mj*mj
                Do iq=1,Ne
                    ia=idet1(iq)
                    na=Nh(ia)
                    ja=Jj(na)
                    ma=Jz(ia)
                    t=t+ja*(ja+2)-ma**2
                    jq0=iq+1
                    If (jq0 <= Ne) Then
                        Do jq=jq0,Ne
                            ib=idet1(jq)
                            t=t-Plj(ia,ib)**2-Plj(ib,ia)**2
                        End Do
                    End If
                End Do
            Case(2)
                t=is*(Plj(ia,ic)*Plj(id,ib)+Plj(ic,ia)*Plj(ib,id)- &
                    Plj(ia,id)*Plj(ic,ib)-Plj(id,ia)*Plj(ib,ic))
        End Select

        F_J2=t
        Return
    End Function F_J2

    Subroutine unsym(ncsf,nconf,nccj)
        Implicit None

        Integer :: ncsf, nconf
        Integer(Kind=int64) :: nccj

        Integer :: jmax, j, idum, i, iconf_neq, nci, ndi, n1, n2, k, n, ic, iconf, id
        Integer(Kind=int64) :: iccj
        Real(dp), Allocatable, Dimension(:) :: ccs, cc

        allocate(ccs(ncsf))
        allocate(cc(nd))

        open(unit=17,file='CONF.WFS',status='UNKNOWN',form='UNFORMATTED')
        jmax=nlv
        if (jmax.gt.ncsf) jmax=ncsf
        do j=1,jmax
            read (17) Tk(j),Tj(j),idum,(ccs(i),i=1,ncsf)
            cc(1:Nd)=0.d0
            do iconf=1,nconf
                iconf_neq=nc_neq(iconf)
                nci=ndcs(iconf_neq)
                if (nci.eq.0) cycle
                ndi=ndc(iconf)
                n1=mdc(iconf)+1
                n2=n1+ndi-1
                do n=n1,n2
                    id=n-n1+1
                    do ic=1,nci
                        k=ic+mdcs(iconf)
                        iccj=id+(ic-1)*ndi+iplace_cj(iconf_neq)
                        cc(n)=cc(n)+ccs(k)*ccj_module(iccj)
                    end do
                end do
            end do
            ArrB(1:Nd,j)=cc(1:Nd)
        end do

        close(unit=17)

        deallocate(cc)
        deallocate(ccs)

    End Subroutine unsym

    Subroutine ccj_allocate(nccj, mype)
        ! Allocates ccj_module(nccj) on all ranks (collective). By default it is one MPI-3 shared-memory
        ! window per node: the lowest rank of the node holds the array and the other ranks of the node read
        ! it directly. CONF_CCJ_SHARED=0 gives every rank a private copy instead. Sets ccj_bytes_rank, the
        ! largest per-rank share of ccj over all ranks (a node with few ranks carries a larger share).
        Use mpi_f08
        Use, Intrinsic :: iso_c_binding, Only : c_ptr, c_f_pointer
        Use env_var, Only : GetEnvLogical
        Implicit None
        Integer(Kind=int64), Intent(In) :: nccj
        Integer, Intent(In) :: mype
        Integer :: node_rank, node_size, disp_unit, ierr
        Integer(Kind=MPI_ADDRESS_KIND) :: wsize
        Integer(Kind=int64) :: share
        Type(c_ptr) :: baseptr

        ! read on the master and broadcast: every rank must take the same branch, because the shared branch
        ! is collective (a rank on another node may not inherit the variable from mpirun)
        If (mype == 0) ccj_shared = GetEnvLogical('CONF_CCJ_SHARED', .true.)
        Call MPI_Bcast(ccj_shared, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
        If (ccj_shared) Then
            Call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, mype, MPI_INFO_NULL, ccj_node_comm, ierr)
            Call MPI_Comm_rank(ccj_node_comm, node_rank, ierr)
            Call MPI_Comm_size(ccj_node_comm, node_size, ierr)
            wsize = 0_MPI_ADDRESS_KIND
            If (node_rank == 0) wsize = Int(nccj, MPI_ADDRESS_KIND) * 8_MPI_ADDRESS_KIND
            Call MPI_Win_allocate_shared(wsize, 8, MPI_INFO_NULL, ccj_node_comm, baseptr, ccj_win, ierr)
            ! every rank of the node addresses the segment of node rank 0
            Call MPI_Win_shared_query(ccj_win, 0, wsize, disp_unit, baseptr, ierr)
            Call c_f_pointer(baseptr, ccj_module, [nccj])
            ! passive-target epoch for load/store access, synchronized by MPI_Win_sync + barrier
            Call MPI_Win_lock_all(MPI_MODE_NOCHECK, ccj_win, ierr)
            share = (Int(nccj, int64) * 8_int64 + node_size - 1) / node_size
        Else
            Allocate(ccj_module(nccj))
            share = Int(nccj, int64) * 8_int64
        End If
        ccj_alloc = .True.
        Call MPI_Allreduce(share, ccj_bytes_rank, 1, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, ierr)
    End Subroutine ccj_allocate

    Subroutine ccj_distribute(nccj, mype)
        ! Copies ccj_module, filled on world rank 0, to every node (shared window: broadcast among the
        ! lowest ranks of the nodes) or to every rank (private copies). Collective on all ranks.
        Use mpi_f08
        Use mpi_utils, Only : BroadcastD_dp
        Implicit None
        Integer(Kind=int64), Intent(In) :: nccj
        Integer, Intent(In) :: mype
        Integer :: node_rank, color, ierr
        Type(MPI_Comm) :: leader_comm

        If (ccj_shared) Then
            Call MPI_Comm_rank(ccj_node_comm, node_rank, ierr)
            color = MPI_UNDEFINED
            If (node_rank == 0) color = 0
            ! world rank 0 is node rank 0 of its node and rank 0 of leader_comm (key = world rank)
            Call MPI_Comm_split(MPI_COMM_WORLD, color, mype, leader_comm, ierr)
            If (node_rank == 0) Then
                Call BroadcastD_dp(ccj_module, Int(nccj, int64), 0, MPI_DOUBLE_PRECISION, 0, leader_comm, ierr)
                Call MPI_Comm_free(leader_comm, ierr)
            End If
            ! make the node leader's stores visible to the other ranks of the node
            Call MPI_Win_sync(ccj_win, ierr)
            Call MPI_Barrier(ccj_node_comm, ierr)
            Call MPI_Win_sync(ccj_win, ierr)
        Else
            Call BroadcastD_dp(ccj_module, Int(nccj, int64), 0, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
        End If
    End Subroutine ccj_distribute

    Subroutine ccj_free
        ! Releases ccj_module. Must be called by all ranks once the CSF coefficients are no longer needed
        ! (after unsym), since freeing the shared window is collective on each node.
        Use mpi_f08
        Implicit None
        Integer :: ierr

        If (ccj_shared) Then
            If (ccj_alloc) Then
                Call MPI_Win_unlock_all(ccj_win, ierr)
                Call MPI_Win_free(ccj_win, ierr)
                Call MPI_Comm_free(ccj_node_comm, ierr)
            End If
            ccj_module => Null()
        Else
            If (ccj_alloc) Deallocate(ccj_module)
        End If
        ccj_alloc = .False.
        ccj_shared = .False.
    End Subroutine ccj_free

    Subroutine restore_det_order
        ! nonequiv_conf permutes the shells of class members, so Det_List, jbasis and unsym work with the
        ! determinants of the permuted shell order, and after unsym ArrB(1:Nd,1:Nlv) refers to that order.
        ! pdtm rebuilds the determinants from CONF.INP. This routine restores the CONF.INP shell order
        ! (nip, nq, Nq0) and permutes the rows of ArrB within each changed configuration, so that they refer
        ! to the list that Det_List builds from CONF.INP (the kCSF=0 list). Both lists hold the same
        ! determinants with sorted electrons and are matched by sorting. The caller then rebuilds Iarr with
        ! Det_List and rewrites CONF.DET. Runs on the master only.
        Use mpi_f08
        Implicit None
        Integer :: ic, ndi, n0, k, nmoved, ierr, i1, i2
        Integer, Allocatable :: dperm(:,:), dorig(:,:), pp(:), po(:)
        Real(type_real), Allocatable :: tmp(:,:)
        Character(Len=256) :: strfmt

        If (.not. Allocated(nip_input)) Return
        nmoved = 0
        Do ic = 1, Nc
            i1 = ni_conf(ic)
            i2 = nf_conf(ic)
            If (All(nip(i1:i2) == nip_input(i1:i2)) .and. All(nq(i1:i2) == nq_input(i1:i2))) Cycle
            ndi = Ndc(ic)
            If (ndi > 0) Call conf_dets(ic, ndi, dperm)
            nip(i1:i2) = nip_input(i1:i2)
            nq(i1:i2)  = nq_input(i1:i2)
            Call set_nq0(ic)
            If (ndi == 0) Cycle
            Call conf_dets(ic, ndi, dorig)
            Call sort_cols(dperm, pp)
            Call sort_cols(dorig, po)
            Do k = 1, ndi
                If (Any(dperm(:,pp(k)) /= dorig(:,po(k)))) Call fail(ic)
            End Do
            n0 = Mdc(ic)
            tmp = ArrB(n0+1:n0+ndi, 1:Nlv)
            Do k = 1, ndi
                ArrB(n0+po(k), 1:Nlv) = tmp(pp(k), 1:Nlv)
            End Do
            nmoved = nmoved + 1
        End Do
        nip = nip_input
        nq  = nq_input
        Deallocate(nip_input, nq_input)

        strfmt = '(4x,"restore_det_order: determinant order of ",i0," configurations restored to CONF.INP")'
        write( *,strfmt) nmoved
        write(11,strfmt) nmoved

    Contains

        Subroutine conf_dets(ic, ndi, d)
            ! Determinants of configuration ic with M = Mj, in the order of Det_List, electrons sorted
            Integer, Intent(In) :: ic, ndi
            Integer, Allocatable, Intent(InOut) :: d(:,:)
            Integer, Allocatable :: idet(:)
            Integer :: n, a, b, t
            Logical :: fin
            If (Allocated(d)) Deallocate(d)
            Allocate(d(Ne,ndi), idet(Ne))
            n = 0
            fin = .True.
            Call Ndet(ic, fin, idet)
            Do While (.not. fin)
                If (M == Mj) Then
                    n = n + 1
                    If (n > ndi) Call fail(ic)
                    ! sort a copy: Ndet builds the next determinant from idet
                    d(:,n) = idet
                    Do a = 2, Ne
                        t = d(a,n)
                        b = a - 1
                        Do While (b >= 1)
                            If (d(b,n) <= t) Exit
                            d(b+1,n) = d(b,n)
                            b = b - 1
                        End Do
                        d(b+1,n) = t
                    End Do
                End If
                Call Ndet(ic, fin, idet)
            End Do
            If (n /= ndi) Call fail(ic)
            Deallocate(idet)
        End Subroutine conf_dets

        Subroutine set_nq0(ic)
            ! Nq0 = number of electrons before each shell position of configuration ic (as in Dinit)
            Integer, Intent(In) :: ic
            Integer :: i, n
            n = 0
            Do i = ni_conf(ic), nf_conf(ic)
                Nq0(i) = n
                n = n + nq(i)
            End Do
        End Subroutine set_nq0

        Subroutine sort_cols(d, p)
            ! Index p that orders the columns of d lexicographically (bottom-up merge sort)
            Integer, Intent(In) :: d(:,:)
            Integer, Allocatable, Intent(InOut) :: p(:)
            Integer, Allocatable :: w(:)
            Integer :: n, width, lo, mid, hi, i, j, k
            n = Size(d, 2)
            If (Allocated(p)) Deallocate(p)
            Allocate(p(n), w(n))
            Do i = 1, n
                p(i) = i
            End Do
            width = 1
            Do While (width < n)
                lo = 1
                Do While (lo <= n)
                    mid = Min(lo+width-1, n)
                    hi  = Min(lo+2*width-1, n)
                    i = lo
                    j = mid + 1
                    k = lo
                    Do While (i <= mid .and. j <= hi)
                        If (col_le(d, p(i), p(j))) Then
                            w(k) = p(i)
                            i = i + 1
                        Else
                            w(k) = p(j)
                            j = j + 1
                        End If
                        k = k + 1
                    End Do
                    w(k:k+mid-i) = p(i:mid)
                    k = k + mid - i + 1
                    w(k:k+hi-j) = p(j:hi)
                    lo = lo + 2*width
                End Do
                p = w
                width = 2*width
            End Do
            Deallocate(w)
        End Subroutine sort_cols

        Logical Function col_le(d, a, b)
            Integer, Intent(In) :: d(:,:), a, b
            Integer :: r
            col_le = .True.
            Do r = 1, Size(d, 1)
                If (d(r,a) /= d(r,b)) Then
                    col_le = d(r,a) < d(r,b)
                    Return
                End If
            End Do
        End Function col_le

        Subroutine fail(ic)
            Integer, Intent(In) :: ic
            write( *,'(4x,a,i0)') 'ERROR: restore_det_order: determinant lists differ for configuration ', ic
            write(11,'(4x,a,i0)') 'ERROR: restore_det_order: determinant lists differ for configuration ', ic
            Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
        End Subroutine fail

    End Subroutine restore_det_order

    Integer Function idif(iconf,jconf)
        Implicit None

        Integer :: iconf, jconf

        Integer :: id, nii, ni, nqi, njj, nj, nqj, i1, i2, i
        Integer, Allocatable, Dimension(:) :: iocc, jocc
        
        id=3
        idif=id

        If (.not. allocated(iocc)) Allocate(iocc(Ns))
        If (.not. allocated(jocc)) Allocate(jocc(Ns))
        iocc(1:Ns)=0
        jocc(1:Ns)=0
        do nii=ni_conf(iconf),nf_conf(iconf)
            if (nii == 0 .or. nii > Nsp) cycle
            ni=nip(nii)
            nqi=nq(nii)
            iocc(ni)=nqi
        enddo
        do njj=ni_conf(jconf),nf_conf(jconf)
            if (njj == 0 .or. njj > Nsp) cycle
            nj=nip(njj)
            nqj=nq(njj)
            jocc(nj)=nqj
        end do
        i1=0
        i2=0
        do ni=1,Ns
          i=iocc(ni)-jocc(ni)
          if (i.gt.0) i1=i1+i
          if (i.lt.0) i2=i2-i
          if (i1.gt.2) return
          if (i2.gt.2) return
        end do
        id=i1
        idif=id
    End Function idif

    Subroutine jbasis_init
        Use mpi_f08
        Use mpi_utils, Only : BroadcastI
        Implicit None

        Integer :: mpierr
        Integer(Kind=int64) :: count

        Call MPI_Bcast(Nc, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Nd, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Ne, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Nst, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Ns, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(nconf_neq, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Jm, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Mj, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)

        If (.not. Allocated(nc_neq)) Allocate(nc_neq(Nc))
        If (.not. Allocated(Ndc)) Allocate(Ndc(Nc))
        If (.not. allocated(Mdc)) Allocate(Mdc(Nc))
        If (.not. allocated(Iarr)) allocate(Iarr(Ne,Nd))
        If (.not. allocated(Nh)) Allocate(Nh(Nst))
        If (.not. allocated(Jz)) Allocate(Jz(Nst))

        Call MPI_Bcast(nc_neq, Nc, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Ndc, Nc, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Mdc, Nc, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        count = Ne*Int(Nd, kind=int64)
        Call BroadcastI(Iarr, count, 0, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Nh, Nst, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Jz, Nst, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
        Call MPI_Bcast(Jj, Ns, MPI_INTEGER, 0, MPI_COMM_WORLD, mpierr)
 
        Return
    End Subroutine jbasis_init

End Module