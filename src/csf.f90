Module csf

    Use conf_variables
    Use determinants, Only : Rspq, Ndet
    Use formj2, Only : Plj
    Use wigner, Only : FJ3
    Use mpi_f08, Only : MPI_Win, MPI_Comm

    Implicit None

    Private

    Public :: jbasis_init, jbasis, nonequiv_conf, formh_sym, unsym, restore_det_order, idif, ccj_free, ccj_bytes_rank
    Public :: csf_leading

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

    ! Spectator prescreen of compute_zzc_block (spectator_prepare): Zobrist keys of the one-electron states,
    ! shell capacities, shell occupations of the two configurations, the sorted key table of the column
    ! configuration (spec_hash, spec_perm; spec_nkey entries), the partner list of one row (spec_part) with
    ! its marker array (spec_mark), and the number of electrons moved between the configurations
    ! (spec_mode = 0, 1, 2)
    Integer(Kind=int64), Allocatable :: zob_key(:), spec_hash(:)
    Integer, Allocatable             :: spec_perm(:), spec_part(:), spec_mark(:), occ_i(:), occ_j(:), spec_cap(:)
    Logical, Allocatable             :: spec_shell(:)
    Integer                          :: spec_mode = 0, spec_nkey = 0

Contains

    Subroutine jbasis(nconf,ncsf,nccj,max_ndcs,mype,npes)
        Use mpi_f08
        Use str_fmt, Only : startTimer, stopTimer, FormattedMemSize
        Use env_var, Only : GetEnvLogical
        Implicit None

        Integer :: mype, npes, ierr
        Integer :: nconf, ncsf, nccj, max_ndcs
        Integer :: iconf_neq, iconf, ndi, ncsfi, ic1, i1, i2, j, nd_m, nd_m1
        Integer :: jp
        Logical :: progress
        Integer :: an_id, nnd, num_done, sender, iconf_neq_task, iconf_neq_rcvd, ncsfi_rcvd, ndi_rcvd
        Integer :: header(2)
        Integer, Allocatable, Dimension(:) :: idet1, idet2, first_iconf_for_neq, dispatch_order, ncsf_exp
        Integer, Parameter :: send_tag = 2001, return_tag = 2002, data_tag = 2003
        Type(MPI_STATUS) :: status
        Type(MPI_Datatype) :: mpi_type_real
        Logical :: do_check, direct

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
                iplace_cj(iconf_neq) = iplace_cj(iconf_neq-1) + ndcs(iconf_neq-1)*ndc_neq(iconf_neq-1)
            End Do
            nccj = iplace_cj(nconf_neq) + ndcs(nconf_neq)*ndc_neq(nconf_neq)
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
                            i1 = iplace_cj(iconf_neq_rcvd) + 1
                            Call MPI_RECV(ccj_module(i1:i1+ndi_rcvd*ncsfi_rcvd-1), ndi_rcvd * ncsfi_rcvd, &
                                          MPI_DOUBLE_PRECISION, sender, data_tag, MPI_COMM_WORLD, status, ierr)
                        End If
                    Else
                        ndcs(iconf_neq_rcvd) = ncsfi_rcvd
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
            nccj = nccj + ndcs(iconf_neq) * ndc_neq(iconf_neq)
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
            iplace_cj(iconf_neq) = iplace_cj(ic1) + ndcs(ic1)*ndc_neq(ic1)
        End Do

        ! kCSF=1: master assembles ccj_module from eigvec_bufs; then ccj_module is copied to all nodes/ranks
        If (mype == 0 .and. nccj > 0 .and. .not. direct) Then
            Do iconf_neq = 1, nconf_neq
                ncsfi = ndcs(iconf_neq)
                If (ncsfi > 0) Then
                    ndi = ndc_neq(iconf_neq)
                    i1 = iplace_cj(iconf_neq) + 1
                    i2 = i1 + ndi*ncsfi - 1
                    ccj_module(i1:i2) = eigvec_bufs(iconf_neq)%data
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
        Implicit None
        Integer, Intent(In) :: ncsf, nconf

        Integer :: j, jmax, idum, i, k, m, ntop, iconf, ilo, ihi, ios, iu, nlev
        Integer, Allocatable :: itop(:)
        Real(type_real) :: ek, xj
        Real(type_real), Allocatable :: ccs(:)
        Character(Len=512) :: str
        Character(Len=256) :: strfmt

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
        Write(iu,'(/1X,A,I0,A)') 'Leading CSFs of the levels (up to ', ntop, ' per level; set by CONF_CSF_NTOP)'
        Write(iu,'(1X,A)') 'CSF: subshells in coupling order, n l j^q (J_k) [X_k]; J_k = subshell J, with ",v" and'
        Write(iu,'(1X,A)') 'the seniority if the subshell has several states of this J, and a, b, ... if several'
        Write(iu,'(1X,A)') 'of this J and v; X_k = J of subshells 1..k, from the second open subshell on;'
        Write(iu,'(1X,A)') 'closed subshells carry no labels'
        Write(iu,'(1X,80("="))')
        Write(iu,'(1X,A3,A7,A10,A6,A11,A11,3X,A)') 'N', 'J', 'conf', 'csf', 'coef', 'weight', 'CSF'
        Write(iu,'(1X,80("-"))')
        strfmt = '(1X,I3,F7.1,I10,I6,F11.6,F11.6,3X,A)'
        jmax = Min(Nlv, ncsf)
        nlev = 0
        Do j = 1, jmax
            Read(17,iostat=ios) ek, xj, idum, (ccs(i),i=1,ncsf)
            If (ios /= 0) Exit
            nlev = j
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
                Write(iu,strfmt) j, xj, iconf, k-mdcs(iconf), ccs(k), ccs(k)**2, Trim(str)
            End Do
            If (j < jmax) Write(iu,'(1X,80("-"))')
        End Do
        Write(iu,'(1X,80("="))')
        Close(unit=iu)
        Close(unit=17)
        Write(*,'(4X,A,I0,A)') 'kCSF=3: leading CSFs of ', nlev, ' levels written to CSF.RES'
        Deallocate(ccs, itop, class_lab)

    End Subroutine csf_leading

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
        Integer :: nconf, ncsf, nccj, max_ndcs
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
        Real(dp) :: hdrop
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
        ! for kCSF=3). hdrop is read from CONF_HDROP (default 1e-12; 0 drops exact zeros only; a negative
        ! value keeps every element, as before).
        hdrop = 1.d-12
        Call Get_Environment_Variable('CONF_HDROP', envStr, status=envStat)
        If (envStat == 0 .and. Len_Trim(envStr) > 0) Then
            Read(envStr, *, iostat=envStat) hdrop
            If (envStat /= 0) Then
                If (mype == 0) Write(*,'(A)') ' WARNING: CONF_HDROP="'//Trim(envStr)//'" not a number; using 1e-12'
                hdrop = 1.d-12
            End If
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
                Write( 6,'(4X,"NumH kept (all stored, CONF_HDROP < 0) = ",A)') Trim(AdjustL(counterStr))
                Write(11,'(4X,"NumH kept (all stored, CONF_HDROP < 0) = ",A)') Trim(AdjustL(counterStr))
            End If
        End If

        deallocate(buf)
        deallocate(zzc)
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
        ! Compute the CSF-level matrix element block zzc(nci,ncj) for a given (iconf, jconf) pair.
        ! Called by the calculation stage of formh_sym.
        ! Only the determinant pairs whose spectator orbitals can allow a nonzero element reach Hmatrix
        ! (see spectator_prepare; idif = 0, 1, 2); every other pair of the block is zero. The nonzero terms
        ! are added in the same order as in the full loop, so the block is the same to the last bit.
        Implicit None

        Integer,  Intent(In)    :: iconf, jconf, idf, nci, ndi, ncj, ndj, iconf_neq, jconf_neq
        Real(dp), Intent(In)    :: ccj(:)
        Real(dp), Intent(Out)   :: zzc(:,:)
        Real(dp), Intent(InOut) :: buf(:)
        Integer, Allocatable, Intent(InOut) :: idet1(:), idet2(:)
        Integer  :: n1, n2, k1, k2, n, k, id, jd, ic, jc, iccj, jccj, ip, npart
        Logical  :: grouped, any_h
        Real(dp) :: hij

        zzc(1:nci,1:ncj) = 0.d0
        n1 = mdc(iconf) + 1
        n2 = n1 + ndc(iconf) - 1
        k1 = mdc(jconf) + 1
        k2 = k1 + ndc(jconf) - 1
        grouped = .false.
        If (idf <= 2) Call spectator_prepare(n1, k1, ndj, grouped)
        do n = n1, n2
            id = n - n1 + 1
            idet1(1:Ne) = Iarr(1:Ne,n)
            buf(1:ncj) = 0.d0
            any_h = .false.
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
                    any_h = .true.
                    do jc = 1, ncj
                        jccj = jd + (jc-1)*ndj + iplace_cj(jconf_neq)
                        buf(jc) = buf(jc) + hij*ccj(jccj)
                    end do
                end do
            Else
                do k = k1, k2
                    idet2(1:Ne) = Iarr(1:Ne,k)
                    if (Kdsig.NE.0) E_k = Diag(k)
                    call Hmatrix(idf, idet1, idet2, hij)
                    if (dabs(hij).lt.1.d-20) cycle
                    any_h = .true.
                    jd = k - k1 + 1
                    do jc = 1, ncj
                        jccj = jd + (jc-1)*ndj + iplace_cj(jconf_neq)
                        buf(jc) = buf(jc) + hij*ccj(jccj)
                    end do
                end do
            End If
            ! a row without partners adds nothing to zzc
            If (.not. any_h) cycle
            do ic = 1, nci
                iccj = id + (ic-1)*ndi + iplace_cj(iconf_neq)
                do jc = 1, ncj
                    zzc(ic,jc) = zzc(ic,jc) + buf(jc)*ccj(iccj)
                end do
            end do
        end do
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

        Integer :: ncsf, nconf, nccj

        Integer :: jmax, j, idum, i, iconf_neq, nci, ndi, n1, n2, k, n, ic, iccj, iconf, id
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
        Integer, Intent(In) :: nccj, mype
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
        Integer, Intent(In) :: nccj, mype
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