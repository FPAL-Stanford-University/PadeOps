module translshock_data
    use kind_parameters,  only: rkind, clen
    use constants,        only: one,eight
    use FiltersMod,       only: filters
    use MultiBlockTopologyMod, only: multiblocktopol
    implicit none
    
    integer     :: ns     = 1
    real(rkind) :: Lx     = 3.0_rkind
    real(rkind) :: Ly     = 4.0_rkind
    real(rkind) :: Lz     = 0.01_rkind
    real(rkind) :: Pr     = 0.7_rkind 
    real(rkind) :: Sc     = 1.0_rkind  
    real(rkind) :: gam    = 1.4_rkind
    real(rkind) :: Rgas   = 287.053_rkind
    real(rkind) :: mu_ref = 0.00001849_rkind 
    real(rkind) :: pLef   = 1013250.0_rkind
    real(rkind) :: pRig   = 101325.0_rkind
    real(rkind) :: rhoLef = 11.851_rkind
    real(rkind) :: rhoRig = 1.1851_rkind
    real(rkind) :: uLef   = 0.0_rkind
    real(rkind) :: uRig   = 0.0_rkind
    real(rkind) :: TLef   = 1013250.0_rkind/11.851_rkind/287.053_rkind  
    real(rkind) :: TRig   = 101325.0_rkind/1.1851_rkind/287.053_rkind
    real(rkind) :: Mshock = 2.0_rkind
    real(rkind) :: x1, y1, z1
    type(filters) :: mygfil
    logical     :: periodicx = .false., periodicy = .false., periodicz = .false.
    real(rkind), allocatable, dimension(:,:,:) :: dumT    ! for sponge_x

  contains

  subroutine init_sponge_x(decomp, x, Lx)
    use constants,        only: zero, half, two, three, four, five, six, seven
    use decomp_2d,        only: decomp_info, nrank
    use basic_io, only: write_2d_ascii

    type(decomp_info),               intent(in)    :: decomp
    real(rkind), dimension(:,:,:),   intent(in)    :: x
    real(rkind),                     intent(in)    :: Lx

    integer :: i
    real(rkind) :: dx, filpt, thickT
    character(len=clen) :: outputfile

    dx = Lx/real(decomp%xsz(1)-1,rkind)
    filpt = 0.50_rkind/dx 
    thickT = real(2.5D0, rkind)

    allocate(dumT(decomp%ysz(1), decomp%ysz(2), decomp%ysz(3)))

    ! Gaussian Filter for right side of domain 
    do i=1,decomp%ysz(1)
       dumT(i,:,:)=half*(one-tanh( (real(decomp%xsz(1)- (decomp%yst(1) - 1 + i - 1), rkind)-filpt) / thickT ))
    end do

    ! To check whether dumT is calculted correctly !!!
    write(outputfile, '(a,i3.3,a)') 'dumT_line_', nrank, '.dat'
    open(10,file=outputfile,status='unknown')
    do i=1,decomp%ysz(1)
       write(10,'(2(e19.12),1x)') x(i,1,1), dumT(i,1,1)
    end do
    close(10)

    write(outputfile, '(a,i3.3,a)') 'dumT_cont_', nrank, '.dat'
    call write_2d_ascii(dumT(:,:,1), outputfile)

  end subroutine

  subroutine sponge_x(decomp, mygfil, x, Lx, u, v, w, p, rho, x_bc, y_bc, z_bc)
    use constants,        only: zero, half, two, three, four, five, six, seven
    use decomp_2d,        only: decomp_info, nrank
    use operators,        only: filter3D

    type(decomp_info),               intent(in)    :: decomp
    type(filters),                   intent(in)    :: mygfil
    real(rkind), dimension(:,:,:),   intent(in)    :: x
    real(rkind),                     intent(in)    :: Lx
    real(rkind), dimension(:,:,:),   intent(inout) :: u,v,w,p,rho
    integer, dimension(2),           intent(in)    :: x_bc, y_bc, z_bc

    integer :: i, j, k
    integer :: ntf  ! ntf is the parameter represents number of times the filter is applied
    !real(rkind) :: dx, dy, dz, filpt, thickT
    real(rkind), dimension(decomp%ysz(1), decomp%ysz(2), decomp%ysz(3)) :: dumF

    ! number of times to filter
    ntf = 4

    dumF = u
    call filter3D(decomp,mygfil,dumF,ntf,x_bc,y_bc,z_bc)
    u = u + dumT*(dumF-u) 

    dumF = v
    call filter3D(decomp,mygfil,dumF,ntf,x_bc,y_bc,z_bc)
    v = v + dumT*(dumF-v)

    dumF = w
    call filter3D(decomp,mygfil,dumF,ntf,x_bc,y_bc,z_bc)
    w = w + dumT*(dumF-w)

    dumF = p
    call filter3D(decomp,mygfil,dumF,ntf,x_bc,y_bc,z_bc)
    p = p + dumT*(dumF-p)

    dumF = rho
    call filter3D(decomp,mygfil,dumF,ntf,x_bc,y_bc,z_bc)
    rho = rho + dumT*(dumF-rho)

  end subroutine

end module

subroutine meshgen(decomp, dx, dy, dz, mesh, inputfile, xmetric, ymetric, zmetric, xi, eta, zeta, dxs, dys, dzs, xbuf, zbuf)
    use kind_parameters,  only: rkind
    use constants,        only: half,one
    use decomp_2d,        only: decomp_info, nrank, transpose_x_to_y, transpose_y_to_x, transpose_y_to_z, transpose_z_to_y

    use translshock_data

    implicit none

    type(decomp_info),                                          intent(in)    :: decomp
    real(rkind),                                                intent(inout) :: dx,dy,dz
    real(rkind), dimension(:,:,:,:), intent(inout) :: mesh

    integer :: i,j,k
    integer :: nx, ny, nz, ix1, ixn, iy1, iyn, iz1, izn, iounit
    character(len=*),                intent(in)    :: inputfile
    logical,                         intent(in   ) :: xmetric, ymetric, zmetric
    real(rkind), dimension(:,:,:  ), intent(inout) :: xi, eta, zeta
    real(rkind), dimension(:,:,:  ), intent(inout) :: dxs, dys, dzs
    real(rkind), dimension(:,:,:,:), target,intent(in):: xbuf, zbuf
    real(rkind), dimension(:,:,:), pointer :: xtmp1, xtmp2, ztmp1, ztmp2
    real(rkind) :: thick = 2.5d0
    namelist /PROBINPUT/ ns, Lx, Ly, Lz, Pr, Sc, gam, Rgas, mu_ref, Mshock, thick

    ioUnit = 15
    open(unit=ioUnit, file=trim(inputfile), form='FORMATTED')
    read(unit=ioUnit, NML=PROBINPUT)
    close(ioUnit)

    xtmp1 => xbuf(:,:,:,1); xtmp2 => xbuf(:,:,:,2) 
    ztmp1 => zbuf(:,:,:,1); ztmp2 => zbuf(:,:,:,2) 

    nx = decomp%xsz(1); ny = decomp%ysz(2); nz = decomp%zsz(3)

    ! If base decomposition is in Y
    ix1 = decomp%yst(1); iy1 = decomp%yst(2); iz1 = decomp%yst(3)
    ixn = decomp%yen(1); iyn = decomp%yen(2); izn = decomp%yen(3)
    
    ! Create mesh from [0,2*pi)x[0,2*pi)x[0,2*pi) using nx, ny, nz points in x, y and z respectively
    ! Need to set x, y and z as well as  dx, dy and dz

    associate( x => mesh(:,:,:,1), y => mesh(:,:,:,2), z => mesh(:,:,:,3) )

        dx = Lx/real(nx-1,rkind)
        if(ny==1) then ! this is a dummy dimension
          dy = dx
        else
          dy = Ly/real(ny-1,rkind)
        endif
        if(nz==1) then ! this is a dummy dimension
          dz = dx
        else
          dz = Lz/real(nz-1,rkind)
        endif
        
        x1 = -0.3_rkind   ! left end of the domain
        !print*, nx, ny,nz,ix1,ixn,iy1,iyn,iz1,izn

        do k=1,size(mesh,3)
            do j=1,size(mesh,2)
                do i=1,size(mesh,1)
                    x(i,j,k) = real( ix1 - 1 + i - 1, rkind ) * dx + x1
                    y(i,j,k) = real( iy1 - 1 + j - 1, rkind ) * dy
                    z(i,j,k) = real( iz1 - 1 + k - 1, rkind ) * dz
                end do
            end do
        end do
    !For now let's consider it as a uniform mesh..
    dxs = dx
    dys = dy
    dzs = dz
    print *, dx, dy, dz
   
    end associate

end subroutine

subroutine initfields(decomp,dx,dy,dz,inputfile,mesh,fields,mix,tsim,tstop,dt,tviz)
    use kind_parameters,  only: rkind
    use constants,        only: zero,half,one,two,pi,eight
    use CompressibleGrid,            only: rho_index,u_index,v_index,w_index,&
                                           p_index,T_index,e_index,Ys_index
    use decomp_2d,        only: decomp_info
    use MixtureEOSMod,    only: mixture
    use reductions,       only: P_MAXVAL,P_MINVAL
    use IdealGasEOS,                 only: idealgas
    use SutherLandViscosityMod,      only: sutherlandViscosity
    use ConstRatioBulkViscosityMod,  only: constRatioBulkViscosity
    use SutherLandConductivityMod,   only: SutherLandConductivity
    use ConstSchmidtDiffusivityMod,  only: constSchmidtDiffusivity
    use exits,                       only: GracefulExit, message, nancheck, message_min_max
 
    use translshock_data

    implicit none
    character(len=*),                intent(in)    :: inputfile
    type(decomp_info),               intent(in)    :: decomp
    type(mixture),                   intent(inout) :: mix
    real(rkind),                     intent(in)    :: dx,dy,dz
    real(rkind), dimension(:,:,:,:), intent(in)    :: mesh
    real(rkind), dimension(:,:,:,:), intent(inout) :: fields
    real(rkind),                     intent(inout) :: tsim,tstop,dt,tviz
    type(sutherlandViscosity) :: shearvisc
    type(constRatioBulkViscosity) :: bulkvisc
    type(sutherlandConductivity) :: thermcond
    real(rkind) :: S, Sk, T0, thick = 2.5d0
    integer :: i,j, k, iounit, nx, ny, nz, nxl, nyl, nzl
    real(rkind), dimension(decomp%ysz(1),decomp%ysz(2),decomp%ysz(3)) :: tmp
    real(rkind) :: shockspeed, sosRig

    namelist /PROBINPUT/ ns, Lx, Ly, Lz, Pr, Sc, gam, Rgas, mu_ref, Mshock, thick

    ioUnit = 11
    open(unit=ioUnit, file=trim(inputfile), form='FORMATTED')
    read(unit=ioUnit, NML=PROBINPUT)
    close(ioUnit)

    associate( rho => fields(:,:,:,rho_index), u  => fields(:,:,:,u_index),&
                 v => fields(:,:,:,  v_index), w  => fields(:,:,:,w_index),&
                 p => fields(:,:,:,  p_index), T  => fields(:,:,:,T_index),&
                 e => fields(:,:,:,  e_index), &
                Ys => fields(:,:,:,Ys_index:Ys_index+mix%ns-1), &
                 x => mesh(:,:,:,1), y => mesh(:,:,:,2), z => mesh(:,:,:,3) )
        
        if (mix%ns /= ns) call GracefulExit("Wrong number of species. Check your input file and make ns consistent with the problem file.",4562)
        T0     =  pRig/(Rgas*rhoRig)        
        S      = 110.4_rkind
        Sk     = 194.0_rkind
        
        !print*, T0, mu_ref, Pr, S, Sk, Rgas
        !!!! Set each material's transport coefficient object
        shearvisc = sutherlandViscosity(mu_ref, T0, 1.5_rkind, S)
        bulkvisc  = constRatioBulkViscosity( zero )
        thermcond = sutherlandConductivity(Pr, T0, 1.5_rkind, Sk)
        call mix%set_material( 1, idealgas( gam, Rgas ), shearvisc = shearvisc, bulkvisc  = bulkvisc, thermcond = thermcond  )

        Ys(:,:,:,1)  = one 
        call mix%update(Ys)     
     
        ! Initialise the flow field
        tmp = half * ( one+tanh(x/(thick*dx)) )

        ! pre-shock conditions
        pRig = 1.0_rkind; rhoRig = 1.4_rkind; uRig = 0.0_rkind
        sosRig = dsqrt(gam*pRig/rhoRig)
        shockspeed = uRig + Mshock * sosRig

        pLef = pRig * (one + two*gam/(gam+one)*(Mshock*Mshock-one))
        rhoLef = rhoRig * (one + gam) * (Mshock*Mshock) / ((gam-one)*Mshock*Mshock + two)
        uLef = uRig + two * sosRig * (Mshock*Mshock - one) / ( (gam+one)*Mshock )
        TLef = pLef/rhoLef/Rgas
        TRig = pRig/rhoRig/Rgas
        print *, uLef, uRig, rhoLef, rhoRig, pLef, pRig, shockspeed, sosRig

        rho = (one-tmp)*rhoLef + tmp*rhoRig
        u   = (one-tmp)*rhoLef*uLef   + tmp*rhoRig*uRig ! this is actually rho*u
        u   = u / rho                                   ! this is u
        v   = zero
        w   = zero

        ! Option 1 :: p varies smoothly
        p   = (one-tmp)*pLef + tmp*pRig

        !! Option 2 :: [rho * (Cv*T + u*u/2) + p]  = [gam*p + u*u/2] varies smoothly
        !p   = (one-tmp)*(gam*pLef+uLef*uLef*half) + tmp*(gam*pRig+uRig*uRig*half) ! actually [rho * (Cv*T + u*u/2) + p] = [gam*p+u*u/2]
        !p   = ( p - half*u*u ) / gam ! this is p such that [rho * (Cv*T + u*u/2) + p] varies smoothly

        T   = p/(rho*Rgas)

        ! Initialize gaussian filter mygfil
        call mygfil%init(decomp, periodicx, periodicy, periodicz, "gaussian", "gaussian", "gaussian" )

        ! initialize sponge along x direction
        call init_sponge_x(decomp, x, Lx)
 
        call message(1, "Initialized Values:")
        call message_min_max(2,"u  : ", P_MAXVAL(u), P_MINVAL(u))
        call message_min_max(2,"v  : ", P_MAXVAL(v), P_MINVAL(v))
        call message_min_max(2,"w  : ", P_MAXVAL(w), P_MINVAL(w))
        call message_min_max(2,"rho: ", P_MAXVAL(rho), P_MINVAL(rho))
        call message_min_max(2,"p  : ", P_MAXVAL(p), P_MINVAL(p))
        call message_min_max(2,"T  : ", P_MAXVAL(T), P_MINVAL(T))

    end associate

end subroutine

subroutine hook_output(decomp,der,dx,dy,dz,outputdir,mesh,fields,mix,tsim,vizcount)
    use kind_parameters,  only: rkind,clen
    use constants,        only: zero,half,one,two,pi,eight
    use CompressibleGrid, only: rho_index,u_index,v_index,w_index,p_index,T_index,e_index,mu_index,bulk_index,kap_index
    use decomp_2d,        only: decomp_info
    use DerivativesMod,   only: derivatives
    use MixtureEOSMod,    only: mixture

    use translshock_data

    implicit none
    character(len=*),                intent(in) :: outputdir
    type(decomp_info),               intent(in) :: decomp
    type(derivatives),               intent(in) :: der
    type(mixture),                   intent(in) :: mix
    real(rkind),                     intent(in) :: dx,dy,dz,tsim
    integer,                         intent(in) :: vizcount
    real(rkind), dimension(:,:,:,:), intent(in) :: mesh
    real(rkind), dimension(:,:,:,:), intent(in) :: fields
    integer                                     :: outputunit=229

    character(len=clen) :: outputfile
    integer :: i

    associate( rho    => fields(:,:,:, rho_index), u   => fields(:,:,:,  u_index), &
                 v    => fields(:,:,:,   v_index), w   => fields(:,:,:,  w_index), &
                 p    => fields(:,:,:,   p_index), T   => fields(:,:,:,  T_index), &
                 e    => fields(:,:,:,   e_index), mu  => fields(:,:,:, mu_index), &
                 bulk => fields(:,:,:,bulk_index), kap => fields(:,:,:,kap_index), &
                 x => mesh(:,:,:,1), y => mesh(:,:,:,2), z => mesh(:,:,:,3) )

        write(outputfile,'(2A,I4.4,A)') trim(outputdir),"/translshock_", vizcount, ".dat"

        open(unit=outputunit, file=trim(outputfile), form='FORMATTED')
        do i=1,decomp%ysz(1)
            write(outputunit,'(8ES26.16)') x(i,1,1), rho(i,1,1), u(i,1,1), e(i,1,1), p(i,1,1), &
                                           mu(i,1,1), bulk(i,1,1), kap(i,1,1)
        
        end do
        close(outputunit)

    end associate
end subroutine

subroutine hook_bc(decomp,mesh,fields,mix,tsim,x_bc,y_bc,z_bc,newTimeStep,step,xplbc,xplbcInflow,numtbcIn,tbcIn,xplbcin_type,useMultiBlock,mbtopology)
    use kind_parameters,  only: rkind
    use constants,        only: zero
    use CompressibleGrid, only: rho_index,u_index,v_index,w_index,p_index,T_index,e_index,mu_index,bulk_index,kap_index
    use decomp_2d,        only: decomp_info
    use MixtureEOSMod,    only: mixture

    use translshock_data

    implicit none
    type(decomp_info),               intent(in)    :: decomp
    real(rkind), dimension(:,:,:,:), intent(in)    :: mesh
    real(rkind), dimension(:,:,:,:), intent(inout) :: fields
    type(mixture),                   intent(in)    :: mix
    real(rkind),                     intent(in)    :: tsim, tbcIn
    integer, dimension(2),           intent(in)    :: x_bc, y_bc, z_bc
    logical,                         intent(in)    :: newTimeStep, xplbc
    integer,                         intent(in)    :: step, xplbcin_type, numtbcIn
    real(rkind), dimension(:,:,:,:), intent(in)    :: xplbcInflow
    logical, optional,               intent(in)    :: useMultiBlock
    type(multiblocktopol), optional, intent(in)    :: mbtopology

    integer :: i, j, k, imb, i_intbd, ist, ien, jst, jen, kst, ken

    associate( rho    => fields(:,:,:, rho_index), u   => fields(:,:,:,  u_index), &
                 v    => fields(:,:,:,   v_index), w   => fields(:,:,:,  w_index), &
                 p    => fields(:,:,:,   p_index), T   => fields(:,:,:,  T_index), &
                 e    => fields(:,:,:,   e_index), mu  => fields(:,:,:, mu_index), &
                 bulk => fields(:,:,:,bulk_index), kap => fields(:,:,:,kap_index), &
                 x => mesh(:,:,:,1), y => mesh(:,:,:,2), z => mesh(:,:,:,3) )


        ! left boundary condition
        if(decomp%yst(1)==1) then
            rho(1,:,:) = rhoLef
            u(1,:,:)   = uLef
            v(1,:,:)   = zero
            w(1,:,:)   = zero
            p(1,:,:)   = pLef
            T(1,:,:)   = TLef
        endif

        ! top and bottom walls are impenetrable; we are in y-decomposition
        v(:,1,:) = zero
        v(:,decomp%ysz(2),:) = zero

        ! if channel has steps (forward or backward) then internal boundaries
        ! exist. BCs need to be set for such internal boundaries.
        if(present(useMultiBlock)) then
         if(useMultiBlock) then
            do imb = 1, mbtopology%y_num_blocks
              ! lower boundary (jst, jen should be the same) of each y-block
              ist = mbtopology%ybclo_st(1,imb); jst = mbtopology%ybclo_st(2,imb); kst = mbtopology%ybclo_st(3,imb)
              ien = mbtopology%ybclo_en(1,imb); jen = mbtopology%ybclo_en(2,imb); ken = mbtopology%ybclo_en(3,imb)
              do k = kst, ken
                  v(ist:ien, jst, k) = zero
              enddo

              ! left internal boundary (ist, ien should be the same)
              do i_intbd = 1, mbtopology%y_num_intbd_left(imb)
                ist = mbtopology%y_intbd_left_st(1,i_intbd) 
                jst = mbtopology%y_intbd_left_st(2,i_intbd)
                kst = mbtopology%y_intbd_left_st(3,i_intbd)
                ien = mbtopology%y_intbd_left_en(1,i_intbd)
                jen = mbtopology%y_intbd_left_en(2,i_intbd)
                ken = mbtopology%y_intbd_left_en(3,i_intbd)
                !xleftpt = mbtopology%x_dombl_pt1(1,imb)
                do k = kst, ken
                 do j = jst, jen
                    u(ist, j, k) = zero
                 enddo
                enddo
              enddo

              !! right internal boundary (ist, ien should be the same)
              !do i_intbd = 1, mbtopology%y_num_intbd_rght(imb)
              !  ist = mbtopology%y_intbd_rght_st(1,i_intbd) 
              !  jst = mbtopology%y_intbd_rght_st(2,i_intbd)
              !  kst = mbtopology%y_intbd_rght_st(3,i_intbd)
              !  ien = mbtopology%y_intbd_rght_en(1,i_intbd)
              !  jen = mbtopology%y_intbd_rght_en(2,i_intbd)
              !  ken = mbtopology%y_intbd_rght_en(3,i_intbd)
              !  xrightpt = mbtopology%y_dombl_pt1(2,imb)
              !  do k = kst, ken
              !   do j = jst, jen
              !      !u(ist, j, k) = (u(ist-1, j, k) * (xrightpt - x(ist, j, k)))/(xrightpt - x(ist+1, j, k))
              !      u(ist, j, k) = zero
              !      v(ist, j, k) = zero
              !      w(ist, j, k) = zero
              !      !rho(ist, j, k) = rho_ref
              !      !T(ist, j, k) = Tw
              !      p(ist, j, k) = rho(ist, j, k) * Rgas_Tw
              !   enddo
              !  enddo
              !enddo
            enddo
         endif
        endif

        ! Gradually apply the exit boundary conditions
        ! Apply sponge in X-direction on right
        call  sponge_x(decomp, mygfil, x, Lx, u, v, w, p, rho, x_bc, y_bc, z_bc)

    end associate
end subroutine

subroutine hook_timestep(decomp,der,dx,dy,dz,mesh,fields,mix,step,tsim,outputdir,sgsmodel)
    use kind_parameters,  only: rkind
    use CompressibleGrid, only: rho_index,u_index,v_index,w_index,p_index,T_index,e_index,mu_index,bulk_index,kap_index
    use decomp_2d,        only: decomp_info
    use DerivativesMod,   only: derivatives
    use MixtureEOSMod,    only: mixture
    use exits,            only: message, message_min_max
    use sgsmod_cgrid,     only: sgs_cgrid
    use reductions,       only: P_MAXVAL,P_MINVAL

    use translshock_data

    implicit none
    type(decomp_info),               intent(in) :: decomp
    type(derivatives),               intent(in) :: der
    real(rkind),                     intent(in) :: dx,dy,dz,tsim
    real(rkind), dimension(:,:,:,:), intent(in) :: mesh
    real(rkind), dimension(:,:,:,:), intent(in) :: fields
    type(mixture),                   intent(in) :: mix
    integer,                         intent(in) :: step
    character(len=*),                intent(in) :: outputdir
    type(sgs_cgrid), optional,       intent(in) :: sgsmodel

    associate( rho    => fields(:,:,:, rho_index), u   => fields(:,:,:,  u_index), &
                 v    => fields(:,:,:,   v_index), w   => fields(:,:,:,  w_index), &
                 p    => fields(:,:,:,   p_index), T   => fields(:,:,:,  T_index), &
                 e    => fields(:,:,:,   e_index), mu  => fields(:,:,:, mu_index), &
                 bulk => fields(:,:,:,bulk_index), kap => fields(:,:,:,kap_index), &
                 x => mesh(:,:,:,1), y => mesh(:,:,:,2), z => mesh(:,:,:,3) )

        call message_min_max(2,"u  : ", P_MAXVAL(u), P_MINVAL(u))
        call message_min_max(2,"v  : ", P_MAXVAL(v), P_MINVAL(v))
        call message_min_max(2,"w  : ", P_MAXVAL(w), P_MINVAL(w))
        call message_min_max(2,"rho: ", P_MAXVAL(rho), P_MINVAL(rho))
        call message_min_max(2,"p  : ", P_MAXVAL(p), P_MINVAL(p))
        call message_min_max(2,"T  : ", P_MAXVAL(T), P_MINVAL(T))
        call message(2,"Maximum shear viscosity",P_MAXVAL(mu))
        call message(2,"Maximum bulk viscosity",P_MAXVAL(bulk))
        call message(2,"Minimum bulk viscosity",P_MINVAL(bulk))
        call message(2,"Maximum conductivity",P_MAXVAL(kap))

    end associate
end subroutine

subroutine hook_source(decomp,mesh,fields,mix,tsim,rhs)
    use kind_parameters, only: rkind
    use decomp_2d,       only: decomp_info
    use MixtureEOSMod,   only: mixture

    use translshock_data

    implicit none
    type(decomp_info),               intent(in)    :: decomp
    type(mixture),                   intent(in)    :: mix
    real(rkind),                     intent(in)    :: tsim
    real(rkind), dimension(:,:,:,:), intent(in)    :: mesh
    real(rkind), dimension(:,:,:,:), intent(in)    :: fields
    real(rkind), dimension(:,:,:,:), intent(inout) :: rhs

end subroutine

subroutine hook_probes(inputfile, probe_locs, nprobes, probeDumpFreq, debugProbes)
    use kind_parameters, only: rkind,clen
    use translshock_data

    implicit none
    character(len=clen),         intent(in)    :: inputfile
    real(rkind), dimension(1:3,1:20), intent(inout) :: probe_locs
    integer, intent(out) :: nprobes
    integer, intent(out) :: probeDumpFreq
    logical, intent(out) :: debugProbes


end subroutine

