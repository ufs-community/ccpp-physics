!> \file mynnsfc_wrapper.F90
!!

!>  This module contains all of the code related to running the MYNN surface layer scheme
      MODULE mynnsfc_wrapper

          USE module_sf_mynnsfc_driver, only: mynnsfc_init, mynnsfc_driver

          implicit none

          !Global variables:
          INTEGER, PARAMETER :: psi_opt = 0   !0: MYNN
                                              !1: GFS
      contains

!>\defgroup mynn_sfc MYNN Surface Layer Module
!> This scheme (1) performs pre-mynnsfc work, (2) runs the mynn sfc layer scheme, and (3) performs post-mynnsfc work
!>@{
!! \section arg_table_mynnsfc_wrapper_init Argument Table
!! \htmlinclude mynnsfc_wrapper_init.html
!!
      subroutine mynnsfc_wrapper_init(do_mynnsfclay,             &
           con_cp, con_grav, con_rd, con_rv, con_rcp, con_xlv,   &
           con_xlf, con_ep2, con_karman, con_p608, errmsg, errflg)

         use ccpp_kinds,  only : kind_phys
         use module_sf_mynnsfc_common, only: cp, grav, r_d, r_v, &
            rcp, xlv, xlf, ep_2, ep_3, karman, p608, g_inv,      &
            rvovrd

         logical,          intent(in)  :: do_mynnsfclay
         real(kind_phys),  intent(in)  :: con_cp
         real(kind_phys),  intent(in)  :: con_grav
         real(kind_phys),  intent(in)  :: con_rd
         real(kind_phys),  intent(in)  :: con_rv
         real(kind_phys),  intent(in)  :: con_rcp
         real(kind_phys),  intent(in)  :: con_xlv
         real(kind_phys),  intent(in)  :: con_xlf
         real(kind_phys),  intent(in)  :: con_ep2
         real(kind_phys),  intent(in)  :: con_karman
         real(kind_phys),  intent(in)  :: con_p608
         character(len=*), intent(out) :: errmsg
         integer, intent(out) :: errflg

         ! Initialize CCPP error handling variables
         errmsg = ''
         errflg = 0

         cp     = con_cp
         grav   = con_grav
         r_d    = con_rd
         r_v    = con_rv
         rcp    = con_rcp
         xlv    = con_xlv
         xlf    = con_xlf
         ep_2   = con_ep2
         karman = con_karman
         p608   = con_p608

         ep_3   = 1. - ep_2
         g_inv  = 1./grav
         rvovrd = r_v/r_d

        ! Consistency checks
        if (.not. do_mynnsfclay) then
          write(errmsg,fmt='(*(a))') 'Logic error: do_mynnsfclay = .false.'
          errflg = 1
          return
        end if

         ! initialize tables for psih and psim (stable and unstable)
         CALL mynnsfc_init(.true.,errmsg,errflg)

      end subroutine mynnsfc_wrapper_init

!> \section arg_table_mynnsfc_wrapper_run Argument Table
!! \htmlinclude mynnsfc_wrapper_run.html
!!
SUBROUTINE mynnsfc_wrapper_run(            &
     &  im,levs,                           &
     &  itimestep,iter,flag_iter,          &
     &  flag_init,flag_restart,lsm,lsm_ruc,&
     &  sigmaf,vegtype,shdmax,ivegsrc,     &  !intent(in)
     &  z0pert,ztpert,                     &  !intent(in)
     &  redrag,sfc_z0_type,                &  !intent(in)
     &  isftcflx,iz0tlnd,                  &  !intent(in)
     &  delt,dx,                           &
     &  u, v, t3d, qvsh, qc, prsl, phii,   &
     &  exner, ps, PBLH, slmsk,            &
     &         wet,       dry,       icy,  &  !intent(in)
     &   tskin_wat, tskin_lnd, tskin_ice,  &  !intent(in)
     &   tsurf_wat, tsurf_lnd, tsurf_ice,  &  !intent(in)
     &    qsfc_wat,  qsfc_lnd,  qsfc_ice,  &  !intent(in)
     &              snowh_lnd, snowh_ice,  &  !intent(in)
     &     znt_wat,   znt_lnd,   znt_ice,  &  !intent(inout)
     &     ust_wat,   ust_lnd,   ust_ice,  &  !intent(inout)
     &      cm_wat,    cm_lnd,    cm_ice,  &  !intent(inout)
     &      ch_wat,    ch_lnd,    ch_ice,  &  !intent(inout)
     &      rb_wat,    rb_lnd,    rb_ice,  &  !intent(inout)
     &  stress_wat,stress_lnd,stress_ice,  &  !intent(inout)
     &      fm_wat,    fm_lnd,    fm_ice,  &  !intent(inout)
     &      fh_wat,    fh_lnd,    fh_ice,  &  !intent(inout)
     &    fm10_wat,  fm10_lnd,  fm10_ice,  &  !intent(inout)
     &     fh2_wat,   fh2_lnd,   fh2_ice,  &  !intent(inout)
     &    hflx_wat,  hflx_lnd,  hflx_ice,  &
     &    qflx_wat,  qflx_lnd,  qflx_ice,  &
     &  QSFC, qsfc_lnd_ruc, qsfc_ice_ruc,  &
     &  USTM, ZOL, MOL,                    &
     &  RMOL, WSPD, ch, HFLX, QFLX, LH,    &
     &  FLHC, FLQC,                        &
     &  U10, V10, TH2, T2, Q2,             &
     &  wstar, CHS2, CQS2,                 &
     &  spp_wts_sfc, spp_sfc,              &
     &  use_oceanuv, usfco, vsfco,         &
     &  cplwav2atm, zorlwav,               &
     &  lakefrac, fice,                    &
     &  ztmax_wat, ztmax_lnd, ztmax_ice,   &  !intent(inout)
     &  lprnt, errmsg, errflg              )


! should be moved to inside the mynn:
      use ccpp_kinds , only : kind_phys
      use module_sf_mynnsfc_common, only: cp, grav, r_d, r_v, rcp, xlv, &
         xlf, ep_2, ep_3, g_inv, p608, karman, zero, one

!tgs - info on iterations:
!     flag_iter- logical, execution or not (im)
!                when iter = 1, flag_iter = .true. for all grids   im   !
!                when iter = 2, flag_iter = .true. when wind < 2   im   !
!                for both land and ocean (when nstf_name1 > 0)     im   !
!     flag_guess-logical, .true.=  guess step to get CD et al      im   !
!                when iter = 1, flag_guess = .true. when wind < 2  im   !
!                when iter = 2, flag_guess = .false. for all grids im   !


!-------------------------------------------------------------------
      implicit none
!-------------------------------------------------------------------

      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg

!MISC CONFIGURATION OPTIONS
      INTEGER, PARAMETER  :: isfflx   = 1
      integer, intent(in) :: isftcflx,iz0tlnd
      integer, intent(in) :: im, levs
      integer, intent(in) :: iter, itimestep, lsm, lsm_ruc
      logical, dimension(:), intent(in) :: flag_iter
      logical, intent(in) :: flag_init,flag_restart,lprnt
      integer, intent(in) :: ivegsrc
      integer, intent(in) :: sfc_z0_type ! option for calculating surface roughness length over ocean
      logical, intent(in) :: redrag ! reduced drag coeff. flag for high wind over sea (j.han)
      integer, intent(in) :: spp_sfc ! flag for using SPP perturbations
      logical, intent(in) :: use_oceanuv ! flag for including ocean current in the computation of air_sea fluxes
      logical, intent(in) :: cplwav2atm ! flag controlling ocean wave coupling to the atmosphere
      real(kind_phys), intent(in) :: delt

!Input data
      integer, dimension(:), intent(in) :: vegtype
      real(kind_phys), dimension(:), intent(in) ::             &
     &                    sigmaf,shdmax,z0pert,ztpert
      real(kind_phys), dimension(:,:), intent(in), optional :: &
     &                    spp_wts_sfc

      real(kind_phys), dimension(:,:),                      &
     &      intent(in)  ::                  phii
      real(kind_phys), dimension(:,:),                      &
     &      intent(in)  ::         exner, PRSL,             &
     &                     u, v, t3d, qvsh, qc

      logical, dimension(:), intent(in) :: wet, dry, icy

      real(kind_phys), dimension(:), intent(in)    ::       &
     &                    tskin_wat, tskin_lnd, tskin_ice,  &
     &                    tsurf_wat, tsurf_lnd, tsurf_ice,  &
     &                               snowh_lnd, snowh_ice

      real(kind_phys), dimension(:), intent(inout) ::       &
     &                      znt_wat,   znt_lnd,   znt_ice,  &
     &                      ust_wat,   ust_lnd,   ust_ice,  &
     &                       cm_wat,    cm_lnd,    cm_ice,  &
     &                       ch_wat,    ch_lnd,    ch_ice,  &
     &                       rb_wat,    rb_lnd,    rb_ice,  &
     &                   stress_wat,stress_lnd,stress_ice,  &
     &                       fm_wat,    fm_lnd,    fm_ice,  &
     &                       fh_wat,    fh_lnd,    fh_ice,  &
     &                     fm10_wat,  fm10_lnd,  fm10_ice,  &
     &                      fh2_wat,   fh2_lnd,   fh2_ice,  &
     &                     hflx_wat,  hflx_lnd,  hflx_ice,  &
     &                     qflx_wat,  qflx_lnd,  qflx_ice,  &
     &                     qsfc_wat,  qsfc_lnd,  qsfc_ice,  &
     &                    ztmax_wat, ztmax_lnd, ztmax_ice
      real(kind_phys), dimension(:), intent(in)    ::       &
              usfco, vsfco, zorlwav, lakefrac, fice

!MYNN-2D
      real(kind_phys), dimension(:), intent(in)    ::       &
     &        dx, slmsk, ps
      real(kind_phys), dimension(:), intent(in),optional :: &
     &        qsfc_lnd_ruc, qsfc_ice_ruc

      real(kind_phys), dimension(:), intent(inout) ::       &
     &        hflx, qflx, wspd, qsfc,                       &
     &        FLHC, FLQC, U10, V10, TH2, T2, Q2,            &
     &        rmol, ch,   pblh
      real(kind_phys), dimension(:), intent(inout), optional :: &
     &        ustm, zol, mol, lh, wstar, CHS2, CQS2

      !LOCAL
      real(kind_phys), dimension(im) ::                     &
     &        hfx, znt, psim, psih,                         &
     &        chs, ck, cd, mavail, xland, GZ1OZ0,           &
     &        cpm, qgh, qfx, snowh_wat

      real(kind_phys), dimension(im,levs) ::                &
    &        dz, th, qv, rho3d
      real(kind_phys), dimension(levs) :: spp_col
!MYNN-1D
      INTEGER :: k, i
      INTEGER :: IDS,IDE,JDS,JDE,KDS,KDE,                   &
     &            IMS,IME,JMS,JME,KMS,KME,                  &
     &            ITS,ITE,JTS,JTE,KTS,KTE
      real(kind_phys),parameter:: snow_thresh = 50.0_kind_phys !50 mm, needs to be consistent with the mynnsfc_driver
      logical :: ice_phys(1),land_phys(1)
      real(kind_phys) :: uoce(1), voce(1), znt_wav(1), lakemask(1), zt(1)
      real(kind_phys),parameter:: ztmin = 1.0e-6_kind_phys ! from sfcf_diff.f90

!$acc enter data create(hfx, znt, psim, psih, chs,          &
!$acc                   mavail, xland, GZ1OZ0, cpm, qgh,    &
!$acc                   qfx, snowh_wat)

!$acc enter data create(dz, th, qv)

!$acc enter data copyin(rmol, phii, t3d, exner, qvsh, slmsk, xland)

!$acc enter data copyin(dry, wet, icy, znt_lnd, znt_wat, znt_ice, qsfc_lnd, qsfc_ice, qsfc_lnd_ruc, qsfc_ice_ruc)

      ! Initialize CCPP error handling variables
      errmsg = ''
      errflg = 0

!      if (lprnt) then
!         write(0,*)"=============================================="
!         write(0,*)"in mynn surface layer wrapper..."
!         write(0,*)"flag_init=",flag_init
!         write(0,*)"flag_restart=",flag_restart
!         write(0,*)"iter=",iter
!      endif

!$acc kernels
      ! prep MYNN-only variables
      dz(:,:) = zero
      th(:,:) = zero
      qv(:,:) = zero
      hfx(:)  = zero
      qfx(:)  = zero
      rmol(:) = zero
      if (spp_sfc == 0) spp_col(:) = zero
!$acc end kernels

!$acc parallel loop collapse(2) present(dz, phii, th, t3d, exner, qv, qvsh)
      do k=1,2 !levs
        do i=1,im
           dz(i,k)=(phii(i,k+1) - phii(i,k))*g_inv
           th(i,k)=t3d(i,k)/exner(i,k)
           !qc(i,k)=MAX(qgrs(i,k,ntcw),0.0)
           qv(i,k)=qvsh(i,k)/(1.0 - qvsh(i,k))
        enddo
      enddo

!$acc parallel loop present(slmsk, xland, qgh, mavail, cpm, snowh_wat)
      do i=1,im
          if (slmsk(i)==1. .or. slmsk(i)==2.)then !sea/land/ice mask (=0/1/2) in FV3
            xland(i)=1.0                          !but land/water = (1/2) in SFCLAY_mynn
          else
            xland(i)=2.0
          endif
          qgh(i)       = zero
          mavail(i)    = 1.0
          !snowh(i)    = snowd(i)*800. !mm -> m
          !znt_lnd(i)  = znt_lnd(i)*0.01  !cm -> m
          !znt_wat(i)  = znt_wat(i)*0.01  !cm -> m
          !znt_ice(i)  = znt_ice(i)*0.01  !cm -> m
          cpm(i)       = cp
          snowh_wat(i) = zero
      enddo

!$acc kernels
      ! cm -> m
      where (dry) znt_lnd=znt_lnd*0.01
      where (wet) znt_wat=znt_wat*0.01
      where (icy) znt_ice=znt_ice*0.01

      if (itimestep == 1 .and. iter == 1) then
         hflx(:) = zero
         qflx(:) = zero
      end if
      ! qsfc ruc
      if (lsm==lsm_ruc) then
        where (dry) qsfc_lnd = qsfc_lnd_ruc/(1.+qsfc_lnd_ruc) ! spec. hum
        where (icy) qsfc_ice = qsfc_ice_ruc/(1.+qsfc_ice_ruc) ! spec. hum.
      end if
!$acc end kernels

!      if (lprnt) then
!          write(0,*)"CALLING SFCLAY_mynn; input:"
!          write(0,*)"T:",t3d(1,1),t3d(1,2),t3d(1,3)
!          write(0,*)"TH:",th(1,1),th(1,2),th(1,3)
!          write(0,*)"u:",u(1,1:3)
!          write(0,*)"v:",v(1,1:3)
!          !write(0,*)"qv:",qv(1,1:3,1)
!          write(0,*)"p:",prsl(1,1)
!          write(0,*)"dz:",dz(1,1)," qsfc=",qsfc(1)," rmol:",rmol(1)
!          write(0,*)"         land      water    ice"
!          write(0,*)dry(1),wet(1),icy(1)
!          write(0,*)"ust:",ust_lnd(1),ust_wat(1),ust_ice(1)
!          write(0,*)"Tsk:",tskin_lnd(1),tskin_wat(1),tskin_ice(1)
!          write(0,*)"Tsurf:",tsurf_lnd(1),tsurf_wat(1),tsurf_ice(1)
!          write(0,*)"Qsfc:",qsfc_lnd(1),qsfc_wat(1),qsfc_ice(1)
!          write(0,*)"sno:",snowh_lnd(1),snowh_wat(1),snowh_ice(1)
!          write(0,*)"znt:",znt_lnd(1),znt_wat(1),znt_ice(1)
!          !write(0,*)"HFX:",hfx(1)," qfx",qfx(1)
!          write(0,*)"qsfc:",qsfc(1)," ps:",ps(1)
!          write(0,*)"wspd:",wspd(1),"rb=",rb_wat(1)
!          write(0,*)"delt=",delt," im=",im," levs=",levs
!          write(0,*)"flag_init=",flag_init
!          write(0,*)"flag_restart=",flag_restart
!          write(0,*)"iter=",iter
!          write(0,*)"zlvl(1)=",dz(1,1)*0.5
!          write(0,*)"PBLH=",pblh(1)," xland=",xland(1)
!       endif

!$acc exit data delete(qsfc_lnd_ruc, qsfc_ice_ruc)
!$acc exit data delete(phii, qvsh, slmsk)
!$acc update self(dz, th, qv, xland, mavail, cpm, qgh, snowh_wat, hfx, qfx, rmol, &
!$acc             znt_lnd, znt_wat, znt_ice, qsfc_lnd, qsfc_ice)

      do i=1,im      
        if (.not. flag_iter(i)) cycle

        ! Need to initialize ztmax arrays
        ztmax_lnd(i) = one ! log(1) = 0
        ztmax_ice(i) = one ! log(1) = 0
        ztmax_wat(i) = one ! log(1) = 0

        if (spp_sfc == 1) spp_col(:) = spp_wts_sfc(i,:)
        rho3d(i,:) = prsl(i,:)/(r_d*t3d(i,:)*(1.+p608*max(qvsh(i,:),1e-8)))

        if (dry(i)) then
            ice_phys (1) = snowh_lnd(i) >= snow_thresh
            land_phys(1) = .not. ice_phys(1)
            CALL mynnsfc_driver(                                                                        &
                 u3d=u(i,:),v3d=v(i,:),t3d=t3d(i,:),qv3d=qv(i,:),p3d=prsl(i,:),dz8w=dz(i,:),            &
                 th3d=th(i,:),rho3d=rho3d(i,:),                                                         &
                 PSFCPA=ps(i:i),PBLH=pblh(i:i),MAVAIL=mavail(i:i),XLAND=xland(i:i),DX=dx(i:i),          &
                 ISFFLX=isfflx,sf_mynn_sfcflux_water=isftcflx,flag_lsm=lsm,                             &
                 sf_mynn_sfcflux_land=iz0tlnd,                                                          &
                 sigmaf=sigmaf(i:i),vegtype=vegtype(i:i),shdmax=shdmax(i:i),ivegsrc=ivegsrc,            &  !intent(in)
                 z0pert=z0pert(i:i),ztpert=ztpert(i:i),                                                 &  !intent(in)
                 redrag=redrag,sfc_z0_type=sfc_z0_type,                                                 &  !intent(in)
                 itimestep=itimestep,iter=iter,                                                         &  !intent(in)
                 restart=flag_restart,dry=land_phys,icy=ice_phys,                                        &  !intent(in)
                 tsk=tskin_lnd(i:i),tsurf=tsurf_lnd(i:i),qsfc=qsfc_lnd(i:i),                            &
                 snowh=snowh_lnd(i:i)*0.001_kind_phys,                                                  &
                 znt=znt_lnd(i:i),ust=ust_lnd(i:i),cm=cm_lnd(i:i),ch=ch_lnd(i:i),br=rb_lnd(i:i),        &  !intent(inout)
                 stress=stress_lnd(i:i),fm=fm_lnd(i:i),fh=fh_lnd(i:i),fm10=fm10_lnd(i:i),               &  !intent(inout)
                 fh2=fh2_lnd(i:i),hflx=hflx_lnd(i:i),qflx=qflx_lnd(i:i),CHS=chs(i:i),CHS2=chs2(i:i),    &
                 CQS2=cqs2(i:i),CPM=cpm(i:i),USTM=ustm(i:i),ZOL=zol(i:i),MOL=mol(i:i),RMOL=rmol(i:i),   &
                 psim=psim(i:i),psih=psih(i:i),HFX=hfx(i:i),QFX=qfx(i:i),LH=lh(i:i),FLHC=flhc(i:i),     &
                 FLQC=flqc(i:i),QGH=qgh(i:i),U10=u10(i:i),V10=v10(i:i),TH2=th2(i:i),T2=t2(i:i),         &
                 Q2=q2(i:i),GZ1OZ0=GZ1OZ0(i:i),WSPD=wspd(i:i), zt=zt,                                   &
                 spp_pbl=spp_sfc,pattern_spp_pbl=spp_col,                                               &
                 ids=1,ide=1, jds=1,jde=1, kds=1,kde=levs,                                              &
                 ims=1,ime=1, jms=1,jme=1, kms=1,kme=levs,                                              &
                 its=1,ite=1, jts=1,jte=1, kts=1,kte=levs,                                              &
                 errmsg=errmsg, errflg=errflg                                     )
            if (errflg/=0) return
            ztmax_lnd(i)=max(zt(1),ztmin)
        endif

        if (wet(i)) then
            if (use_oceanuv) then
                uoce(1) = usfco(i)
                voce(1) = vsfco(i)
            else
                uoce(1) = zero
                voce(1) = zero
            endif
            if (cplwav2atm) then
                znt_wav(1)=zorlwav(i)*0.01
            else
                znt_wav(1)=zero
            endif
            lakemask(1)=merge(one, zero, lakefrac(i) > zero)
            CALL mynnsfc_driver(                                                                        &
                 u3d=u(i,:),v3d=v(i,:),t3d=t3d(i,:),qv3d=qv(i,:),p3d=prsl(i,:),dz8w=dz(i,:),            &
                 th3d=th(i,:),rho3d=rho3d(i,:),                                                         &
                 PSFCPA=ps(i:i),PBLH=pblh(i:i),MAVAIL=mavail(i:i),XLAND=xland(i:i),DX=dx(i:i),          &
                 ISFFLX=isfflx,sf_mynn_sfcflux_water=isftcflx,flag_lsm=lsm,                             &
                 sf_mynn_sfcflux_land=iz0tlnd,                                                          &
                 sigmaf=sigmaf(i:i),vegtype=vegtype(i:i),shdmax=shdmax(i:i),ivegsrc=ivegsrc,            &  !intent(in)
                 z0pert=z0pert(i:i),ztpert=ztpert(i:i),                                                 &  !intent(in)
                 redrag=redrag,sfc_z0_type=sfc_z0_type,                                                 &  !intent(in)
                 itimestep=itimestep,iter=iter,                                                         &  !intent(in)
                 restart=flag_restart,wet=wet(i:i),                                                     &  !intent(in)
                 tsk=tskin_wat(i:i),tsurf=tsurf_wat(i:i),qsfc=qsfc_wat(i:i),                            & 
                 snowh=snowh_wat(i:i)*0.001_kind_phys,                                                  &
                 znt=znt_wat(i:i),ust=ust_wat(i:i),cm=cm_wat(i:i),ch=ch_wat(i:i),br=rb_wat(i:i),        &  !intent(inout)
                 stress=stress_wat(i:i),fm=fm_wat(i:i),fh=fh_wat(i:i),fm10=fm10_wat(i:i),               &  !intent(inout)
                 fh2=fh2_wat(i:i),hflx=hflx_wat(i:i),qflx=qflx_wat(i:i),CHS=chs(i:i),CHS2=chs2(i:i),    &
                 CQS2=cqs2(i:i),CPM=cpm(i:i),USTM=ustm(i:i),ZOL=zol(i:i),MOL=mol(i:i),RMOL=rmol(i:i),   &
                 psim=psim(i:i),psih=psih(i:i),HFX=hfx(i:i),QFX=qfx(i:i),LH=lh(i:i),FLHC=flhc(i:i),     &
                 FLQC=flqc(i:i),QGH=qgh(i:i),U10=u10(i:i),V10=v10(i:i),TH2=th2(i:i),T2=t2(i:i),         &
                 Q2=q2(i:i),GZ1OZ0=GZ1OZ0(i:i),WSPD=wspd(i:i),                                          &
                 uoce=uoce,voce=voce,                                                                   &
                 lakemask=lakemask,xice=fice(i:i),znt_wav=znt_wav,zt=zt,                                &
                 spp_pbl=spp_sfc,pattern_spp_pbl=spp_col,                                               &
                 ids=1,ide=1, jds=1,jde=1, kds=1,kde=levs,                                              &
                 ims=1,ime=1, jms=1,jme=1, kms=1,kme=levs,                                              &
                 its=1,ite=1, jts=1,jte=1, kts=1,kte=levs,                                              &
                 errmsg=errmsg, errflg=errflg                                     )
            if (errflg/=0) return
            ztmax_wat(i)=max(zt(1),ztmin)
        endif

        if (icy(i)) then
            CALL mynnsfc_driver(                                                                        &
                 u3d=u(i,:),v3d=v(i,:),t3d=t3d(i,:),qv3d=qv(i,:),p3d=prsl(i,:),dz8w=dz(i,:),            &
                 th3d=th(i,:),rho3d=rho3d(i,:),                                                         &
                 PSFCPA=ps(i:i),PBLH=pblh(i:i),MAVAIL=mavail(i:i),XLAND=xland(i:i),DX=dx(i:i),          &
                 ISFFLX=isfflx,sf_mynn_sfcflux_water=isftcflx,flag_lsm=lsm,                             &
                 sf_mynn_sfcflux_land=iz0tlnd,                                                          &
                 sigmaf=sigmaf(i:i),vegtype=vegtype(i:i),shdmax=shdmax(i:i),ivegsrc=ivegsrc,            &  !intent(in)
                 z0pert=z0pert(i:i),ztpert=ztpert(i:i),                                                 &  !intent(in)
                 redrag=redrag,sfc_z0_type=sfc_z0_type,                                                 &  !intent(in)
                 itimestep=itimestep,iter=iter,                                                         &  !intent(in)
                 restart=flag_restart,icy=icy(i:i),                                                     &  !intent(in)
                 tsk=tskin_ice(i:i),tsurf=tsurf_ice(i:i),qsfc=qsfc_ice(i:i),                            &
                 snowh=snowh_ice(i:i)*0.001_kind_phys,                                                  &
                 znt=znt_ice(i:i),ust=ust_ice(i:i),cm=cm_ice(i:i),ch=ch_ice(i:i),br=rb_ice(i:i),        &  !intent(inout)
                 stress=stress_ice(i:i),fm=fm_ice(i:i),fh=fh_ice(i:i),fm10=fm10_ice(i:i),               &  !intent(inout)
                 fh2=fh2_ice(i:i),hflx=hflx_ice(i:i),qflx=qflx_ice(i:i),CHS=chs(i:i),CHS2=chs2(i:i),    &
                 CQS2=cqs2(i:i),CPM=cpm(i:i),USTM=ustm(i:i),ZOL=zol(i:i),MOL=mol(i:i),RMOL=rmol(i:i),   &
                 psim=psim(i:i),psih=psih(i:i),HFX=hfx(i:i),QFX=qfx(i:i),LH=lh(i:i),FLHC=flhc(i:i),     &
                 FLQC=flqc(i:i),QGH=qgh(i:i),U10=u10(i:i),V10=v10(i:i),TH2=th2(i:i),T2=t2(i:i),         &
                 Q2=q2(i:i),GZ1OZ0=GZ1OZ0(i:i),WSPD=wspd(i:i), zt=zt,                                   &
                 spp_pbl=spp_sfc,pattern_spp_pbl=spp_col,                                               &
                 ids=1,ide=1, jds=1,jde=1, kds=1,kde=levs,                                              &
                 ims=1,ime=1, jms=1,jme=1, kms=1,kme=levs,                                              &
                 its=1,ite=1, jts=1,jte=1, kts=1,kte=levs,                                              &
                 errmsg=errmsg, errflg=errflg                                     )
            if (errflg/=0) return
            ztmax_ice(i)=max(zt(1),ztmin)
        endif
    enddo
!$acc update device(znt_lnd, znt_wat, znt_ice, rmol, qsfc_lnd, qsfc_ice)
!$acc exit data delete(hfx, znt, psim, psih, chs,          &
!$acc                   mavail, xland, GZ1OZ0, cpm, qgh,    &
!$acc                   qfx, snowh_wat, t3d, exner)
!$acc exit data delete(dz, th, qv)
!$acc exit data copyout(rmol)
!$acc exit data copyout(qsfc_lnd, qsfc_ice)

        !! POST MYNN SURFACE LAYER (INTERSTITIAL) WORK:
        !do i = 1, im
        !   !* Taken from sfc_nst.f
        !   !* ch         = surface exchange coeff heat & moisture(m/s) im
        !   !* rch(i)     = rho_a(i) * cp * ch(i) * wind(i)
        !   !* hflx(i)    = rch(i) * (tsurf(i) - theta1(i))  !K m s-1
        !   !* hflx(i)=hfx(i)/(rho(i,1)*cp) - now calculated inside module_sf_mynn.F90
        !   !* Taken from sfc_nst.f
        !   !* evap(i)    = elocp * rch(i) * (qss(i) - q0(i)) !kg kg-1 m s-1
        !   !NOTE: evap & qflx will be solved for later
        !   !qflx(i)=QFX(i)/
        !   !evap(i)=QFX(i)   !or /rho ??
        !   ! DH* note - this could be automated (CCPP knows how to convert m to cm)
        !   znt_lnd(i)=znt_lnd(i)*100.   !m -> cm
        !   znt_wat(i)=znt_wat(i)*100.
        !   znt_ice(i)=znt_ice(i)*100.
        !enddo

!$acc kernels
        ! m -> cm
        where (dry) znt_lnd=znt_lnd*100.
        where (wet) znt_wat=znt_wat*100.
        where (icy) znt_ice=znt_ice*100.
!$acc end kernels

!$acc exit data delete(dry, wet, icy)
!$acc exit data copyout(znt_lnd, znt_wat, znt_ice)
!      if (lprnt) then
!         write(0,*)
!         write(0,*)"finished with mynn_surface layer; output:"
!         write(0,*)"         land      water    ice"
!         write(0,*)dry(1),wet(1),icy(1)
!         write(0,*)"ust:",ust_lnd(1),ust_wat(1),ust_ice(1)
!         write(0,*)"Tsk:",tskin_lnd(1),tskin_wat(1),tskin_ice(1)
!         write(0,*)"Tsurf:",tsurf_lnd(1),tsurf_wat(1),tsurf_ice(1)
!         write(0,*)"Qsfc:",qsfc_lnd(1),qsfc_wat(1),qsfc_ice(1)
!         write(0,*)"sno:",snowh_lnd(1),snowh_wat(1),snowh_ice(1)
!         write(0,*)"znt (cm):",znt_lnd(1),znt_wat(1),znt_ice(1)
!         write(0,*)"cm:",cm_lnd(1),cm_wat(1),cm_ice(1)
!         write(0,*)"ch:",ch_lnd(1),ch_wat(1),ch_ice(1)
!         write(0,*)"fm:",fm_lnd(1),fm_wat(1),fm_ice(1)
!         write(0,*)"fh:",fh_lnd(1),fh_wat(1),fh_ice(1)
!         write(0,*)"rb:",rb_lnd(1),rb_wat(1),rb_ice(1)
!         write(0,*)"xland=",xland(1)," wstar:",wstar(1)
!         write(0,*)"HFX:",hfx(1)," qfx:",qfx(1)
!         write(0,*)"HFLX:",hflx(1)," evap:",evap(1)
!         write(0,*)"qsfc:",qsfc(1)," ps:",ps(1)," wspd:",wspd(1)
!         write(0,*)"ZOL:",ZOL(1)," rmol=",rmol(1)
!         write(0,*)"psim:",psim(1)," psih=",psih(1)," pblh:",pblh(1)
!         write(0,*)"FLHC=",FLHC(1)," CHS=",CHS(1)
!         write(0,*)
!      endif

  END SUBROUTINE mynnsfc_wrapper_run

!>@}

END MODULE mynnsfc_wrapper
