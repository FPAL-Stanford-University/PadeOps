module probesMod

    use kind_parameters, only: rkind,clen
    use constants, only: half
    use exits, only: message
    use reductions, only: p_sum
    use basic_io, only: write_2d_ascii
    use decomp_2d, only: nrank

    implicit none

    type :: probes
        logical :: doIhaveAnyProbes = .false.  
        integer, dimension(:,:), allocatable :: probe_indx
        integer :: nprobes, probeTimeLimit = 100000, probeStartStep = 0 
        real(rkind), dimension(:,:,:), allocatable :: probe_data
        integer :: tpro, numvars, step_indx, dumpFreq
        character(len=clen) :: outputDir

        contains

            procedure :: init
            procedure :: populate_probes
            procedure :: dump_probes
            procedure :: destroy

    end type

contains

  subroutine init(this, nprobesIn, probe_locs, mesh, dxs, dys, dzs, decompdir, step, numvars, outputDir, dumpFreq, debugProbes)
      class(probes), intent(inout) :: this
      real(rkind), dimension(:,:), intent(in)  :: probe_locs
      real(rkind), dimension(:,:,:,:), intent(in)  :: mesh
      real(rkind), dimension(:,:,:),   intent(in)  :: dxs, dys, dzs
      integer, intent(in) :: nprobesIn, decompdir, step, numvars, dumpFreq
      character(len=clen), intent(in) :: outputDir
      logical, intent(in) :: debugProbes

      integer :: idx, ii, jj, kk, temploc(1)
      logical :: point_is_on_proc
      real(rkind) :: xmin, xmax, ymin, ymax, zmin, zmax
      real(rkind), allocatable, dimension(:) :: tempX, tempY, tempZ

      !print '(a,11(i5,1x),L4)', '---', nrank, nprobesIn, size(probe_locs, 1), size(probe_locs,2), size(mesh,1), size(mesh,2),size(mesh,3), decompdir, step, numvars, dumpFreq, debugProbes

      this%nprobes = 0
      if(decompdir == 1) then
        ! assume x - decomposition
        ymin = minval(mesh(:,:,:,2) - half*dys);         ymax = maxval(mesh(:,:,:,2) + half*dys)
        zmin = minval(mesh(:,:,:,3) - half*dzs);         zmax = maxval(mesh(:,:,:,3) + half*dzs)
        do idx = 1,nprobesIn   !size(probe_locs,2)
          ! First check if y lies within decomposition
          if ((probe_locs(2,idx) < ymax) .and. (probe_locs(2,idx) > ymin)) then
            ! Now check if z lies within my decomposition
            if ((probe_locs(3,idx) < zmax) .and. (probe_locs(3,idx) > zmin)) then
              ! Looks like I have the probe!
              this%nprobes = this%nprobes + 1
            end if
          end if
        end do
      elseif(decompdir == 2) then
        ! y - decomposition
        xmin = minval(mesh(:,:,:,1) - half*dxs);         xmax = maxval(mesh(:,:,:,1) + half*dxs)
        zmin = minval(mesh(:,:,:,3) - half*dzs);         zmax = maxval(mesh(:,:,:,3) + half*dzs)
        do idx = 1,nprobesIn   !size(probe_locs,2)
          !print '(a,i5,1x,7(e21.14,1x))', '--++--', nrank, xmin, xmax, zmin, zmax, probe_locs(1:3,idx)
          ! First check if x lies within decomposition
          if ((probe_locs(1,idx) < xmax) .and. (probe_locs(1,idx) > xmin)) then
            ! Now check if z lies within my decomposition
            if ((probe_locs(3,idx) < zmax) .and. (probe_locs(3,idx) > zmin)) then
              ! Looks like I have the probe!
              this%nprobes = this%nprobes + 1
            end if
          end if
        end do
      endif
         
         
      ! If have 1 or more probes, I need to allocate memory for probes
      if (this%nprobes > 0) then
        allocate(this%probe_indx(4,this%nprobes))
        allocate(this%probe_data(numvars+1,this%nprobes,this%probeTimeLimit))
        this%probe_data = 0.d0
        allocate(tempX(size(mesh,1)));   allocate(tempY(size(mesh,2)));    allocate(tempZ(size(mesh,3)))
        ii = 1
        do idx = 1,nprobesIn    !size(probe_locs,2)
          point_is_on_proc = .false.
          if(decompdir == 1) then
            if ((probe_locs(2,idx) < ymax) .and. (probe_locs(2,idx) > ymin)) then
              if ((probe_locs(3,idx) < zmax) .and. (probe_locs(3,idx) > zmin)) then
                point_is_on_proc = .true.
              endif
            endif
          elseif(decompdir == 2) then
            if ((probe_locs(1,idx) < xmax) .and. (probe_locs(1,idx) > xmin)) then
              if ((probe_locs(3,idx) < zmax) .and. (probe_locs(3,idx) > zmin)) then
                point_is_on_proc = .true.
              endif
            endif
          endif

          if(point_is_on_proc) then
            ! store x-index
            tempX = abs(probe_locs(1,idx) - mesh(:,1,1,1)); temploc = minloc(tempX)
            this%probe_indx(1,ii) = temploc(1) 

            ! store y-index
            tempY = abs(probe_locs(2,idx) - mesh(1,:,1,2)); temploc = minloc(tempY)
            this%probe_indx(2,ii) = temploc(1)
            
            ! store z-index
            tempZ = abs(probe_locs(3,idx) - mesh(1,1,:,3)); temploc = minloc(tempZ)
            this%probe_indx(3,ii) = temploc(1) 
            
            this%probe_indx(4,ii) = idx ! Probe ID
            ii = ii + 1
          endif
        enddo
        deallocate(tempX);  deallocate(tempY);   deallocate(tempZ)
        this%doIhaveAnyProbes = .true.
        this%numvars = numvars
      else
        this%doIhaveAnyProbes = .false.  
        this%numvars = 0
      end if
      this%ProbeStartStep = step + 1
      this%step_indx = 1
      this%outputDir = outputDir
      this%dumpFreq  = dumpFreq

      if(debugProbes) then
        if (this%doIhaveAnyProbes) then
          do idx = 1,this%nprobes
            ii = this%probe_indx(1,idx); jj = this%probe_indx(2,idx); kk = this%probe_indx(3,idx)
            print '(5(i5,1x),3(e19.12,1x))', nrank, idx, ii, jj, kk, mesh(ii,1,1,1), mesh(1,jj,1,2), mesh(1,1,kk,3)
          enddo
        endif
      endif

      call message(0,"Total probes initialized:", p_sum(this%nprobes))

  end subroutine

  subroutine populate_probes(this, tsim, fields)
      class(probes), intent(inout) :: this
      real(rkind), intent(in) :: tsim
      real(rkind), dimension(:,:,:,:), intent(in) :: fields
      integer :: idx, ii, jj, kk

      if (this%doIhaveAnyProbes) then
        do idx = 1,this%nprobes
          ii = this%probe_indx(1,idx); jj = this%probe_indx(2,idx); kk = this%probe_indx(3,idx)
          this%probe_data(1,idx,this%step_indx) = tsim
          this%probe_data(2:this%numvars+1,idx,this%step_indx) = fields(ii, jj, kk, 1:this%numvars)

          !! add for T, P if needed separately
        enddo
        this%step_indx = this%step_indx + 1

        if(this%step_indx > this%dumpFreq) then
          ! dump and reset pointers
          call this%dump_probes()
          this%ProbeStartStep = this%ProbeStartStep + this%step_indx - 1;       this%step_indx = 1
        endif
      endif

  end subroutine


  subroutine dump_probes(this)
      class(probes), intent(in) :: this

      character(len=clen) :: tempname, fname
      integer :: pid, idx

      do idx = 1,this%nprobes
        pid = this%probe_indx(4,idx)
        write(tempname,"(A5,I3.3,A4,I6.6,A4,I6.6,A4)") "PROBE",pid,"_tst",this%ProbeStartStep,"_ten",this%step_indx-1,".out"
        fname = this%outputDir(:len_trim(this%outputDir))//"/"//trim(tempname)
        call write_2d_ascii(transpose(this%probe_data(:,idx,1:this%step_indx-1)), fname)
      enddo

  end subroutine

  subroutine destroy(this)
      class(probes), intent(inout) :: this
      if (this%nprobes > 0) then
        deallocate(this%probe_indx)
        deallocate(this%probe_data)
      endif
  end subroutine

end module ProbesMod

