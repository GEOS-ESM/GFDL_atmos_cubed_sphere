!***********************************************************************
!*                   GNU Lesser General Public License                 
!*
!* This file is part of the FV3 dynamical core.
!*
!* The FV3 dynamical core is free software: you can redistribute it 
!* and/or modify it under the terms of the
!* GNU Lesser General Public License as published by the
!* Free Software Foundation, either version 3 of the License, or 
!* (at your option) any later version.
!*
!* The FV3 dynamical core is distributed in the hope that it will be 
!* useful, but WITHOUT ANYWARRANTY; without even the implied warranty 
!* of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  
!* See the GNU General Public License for more details.
!*
!* You should have received a copy of the GNU Lesser General Public
!* License along with the FV3 dynamical core.  
!* If not, see <http://www.gnu.org/licenses/>.
!***********************************************************************

!>@brief The module 'fv_tracer2d.F90' performs sub-cycled tracer advection.
!>@see \cite lin2004vertically

! Modules Included:
! <table>
! <tr>
!     <th>Module Name</th>
!     <th>Functions Included</th>
!   </tr>
! <table>
!   <tr>
!     <td>boundary_mod</td>
!     <td>nested_grid_BC_apply_intT</td>
!   </tr>
!   <tr>
!     <td>fv_arrays_mod</td>
!     <td>fv_grid_type, fv_nest_type, fv_atmos_type, fv_grid_bounds_type</td>
!   </tr>
!   <tr>
!   <tr>
!     <td>fv_mp_mod</td>
!     <td>mp_reduce_max, ng, mp_gather, is_master, group_halo_update_type, 
!         start_group_halo_update, complete_group_halo_update</td>
!   </tr>
!    <tr>
!     <td>fv_timing_mod</td>
!     <td>timing_on, timing_off</td>
!   </tr>
!  <tr>
!     <td>mpp_mod</td>
!     <td>mpp_error, FATAL, mpp_broadcast, mpp_send, mpp_recv, mpp_sum, mpp_max</td>
!   </tr>
!   <tr>
!     <td>mpp_domains_mod</td>
!     <td>mpp_update_domains, CGRID_NE, domain2d</td>
!   </tr>
!   <tr>
!     <td>tp_core_mod</td>
!     <td>fv_tp_2d, copy_corners</td>
!   </tr>
! </table>

module fv_tracer2d_mod
   use tp_core_mod,       only: fv_tp_2d, copy_corners
   use fv_mp_mod,         only: mp_barrier, mp_reduce_max, mp_reduce_min
   use fv_mp_mod,         only: mp_ireduce_max, mp_wait_reduce_max
   use fv_mp_mod,         only: ng, mp_gather, is_master
   use fv_mp_mod,         only: group_halo_update_type
   use fv_mp_mod,         only: start_group_halo_update, complete_group_halo_update
   use mpp_domains_mod,   only: mpp_update_domains, CGRID_NE, domain2d, mpp_get_boundary
   use mpp_domains_mod,   only: NON_BITWISE_EXACT_SUM, BITWISE_EXACT_SUM, BITWISE_EFP_SUM
   use fv_timing_mod,     only: timing_on, timing_off
   use boundary_mod,      only: nested_grid_BC_apply_intT
   use fv_arrays_mod,     only: fv_grid_type, fv_flags_type, fv_nest_type, fv_atmos_type, fv_grid_bounds_type, REAL8
   use mpp_mod,           only: mpp_error, FATAL, mpp_broadcast, mpp_send, mpp_recv, mpp_sum, mpp_max
   use fv_grid_utils_mod, only: g_sum_r8

implicit none

#include "mpif.h"

private

public :: tracer_2d, tracer_2d_nested, tracer_2d_1L, tracer_2d_1L_ref, offline_tracer_advection

real, allocatable, dimension(:,:,:) :: nest_fx_west_accum, nest_fx_east_accum, nest_fx_south_accum, nest_fx_north_accum

contains

!>@brief The subroutine 'tracer_2d_1L' performs 2-D horizontal-to-lagrangian transport.
!>@details This subroutine is called if 'z_tracer = .true.'
!! It modifies 'tracer_2d' so that each layer uses a different diagnosed number 
!! of split tracer timesteps. This potentially accelerates tracer advection when there
!! is a large difference in layer-maximum wind speeds (cf. polar night jet).
subroutine tracer_2d_1L(q, dp1, mfx, mfy, cx, cy, cmax, imax_req, gridstruct, bd, domain, npx, npy, npz,   &
                        nq,  hord, dt, id_divg, q_pack, nord_tr, trdm, lim_fac, dpA)

      type(fv_grid_bounds_type), intent(IN) :: bd
      integer, intent(IN) :: npx
      integer, intent(IN) :: npy
      integer, intent(IN) :: npz
      integer, intent(IN) :: nq    !< number of tracers to be advected
      integer, intent(IN) :: hord, nord_tr
      integer, intent(IN) :: id_divg
      real   , intent(IN) :: dt, trdm
      real   , intent(IN) :: lim_fac
      type(group_halo_update_type), intent(inout) :: q_pack
      real   , intent(INOUT) :: q(bd%isd:bd%ied,bd%jsd:bd%jed,npz,nq)   !< Tracers
      real   , intent(INOUT) :: dp1(bd%isd:bd%ied,bd%jsd:bd%jed,npz)    !< DELP before dyn_core

      real(kind=8) , intent(IN   ) :: mfx(bd%is:bd%ie+1,bd%js:bd%je,  npz)    !< Mass Flux X-Dir
      real(kind=8) , intent(IN   ) :: mfy(bd%is:bd%ie  ,bd%js:bd%je+1,npz)    !< Mass Flux Y-Dir
      real(kind=8) , intent(IN   ) ::  cx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)  !< Courant Number X-Dir
      real(kind=8) , intent(IN   ) ::  cy(bd%isd:bd%ied,bd%js :bd%je +1,npz)  !< Courant Number Y-Dir

      real   , intent(INOUT) :: cmax(npz)
      integer, intent(INOUT) :: imax_req

      real   , optional, intent(OUT) :: dpA(bd%is:bd%ie,bd%js:bd%je,npz)    ! DELP after advection
      type(fv_grid_type), intent(IN), target :: gridstruct
      type(domain2d), intent(INOUT) :: domain

! Local Arrays
      real :: qn2(bd%isd:bd%ied,bd%jsd:bd%jed,nq)   !< 3D tracers
      real :: dp2(bd%is:bd%ie,bd%js:bd%je)
      real :: fx(bd%is:bd%ie+1,bd%js:bd%je )
      real :: fy(bd%is:bd%ie , bd%js:bd%je+1)
      real :: ra_x(bd%is:bd%ie,bd%jsd:bd%jed)
      real :: ra_y(bd%isd:bd%ied,bd%js:bd%je)
      real :: xfx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)
      real :: yfx(bd%isd:bd%ied,bd%js: bd%je+1, npz)
      real :: mfx2(bd%is:bd%ie+1,bd%js:bd%je,npz)
      real :: mfy2(bd%is:bd%ie,bd%js:bd%je+1,npz)
      real ::  cx2(bd%is:bd%ie+1,bd%jsd:bd%jed, npz)
      real ::  cy2(bd%isd:bd%ied,bd%js :bd%je +1, npz)
      real :: c2d(bd%is:bd%ie,bd%js:bd%je)
      integer :: icount(npz,nq)
      real :: frac
      integer :: nsplt
      integer :: i,j,k,n,it,iq

      real :: cmax_k
      integer :: mloc_k
 
      real, pointer, dimension(:,:) :: area, rarea
      real, pointer, dimension(:,:,:) :: sin_sg
      real, pointer, dimension(:,:) :: dxa, dya, dx, dy

      real, parameter :: TRACER_EPS = tiny(1.0) ! Adjust threshold as needed

      real(kind=8) :: t_start, t_wait, t_min_wait, t_max_wait

      integer :: is,  ie,  js,  je
      integer :: isd, ied, jsd, jed

      is  = bd%is
      ie  = bd%ie
      js  = bd%js
      je  = bd%je
      isd = bd%isd
      ied = bd%ied
      jsd = bd%jsd
      jed = bd%jed

       area => gridstruct%area
      rarea => gridstruct%rarea

      sin_sg => gridstruct%sin_sg
      dxa    => gridstruct%dxa 
      dya    => gridstruct%dya 
      dx     => gridstruct%dx  
      dy     => gridstruct%dy  

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,xfx,dxa,dy, &
!$OMP                                  sin_sg,cy,yfx,dya,dx) private(i,j,k)
  do k=1,npz
     ! 1. Compute xfx
     do j=jsd,jed
        do i=is,ie+1
           if (cx(i,j,k) > 0.) then
              xfx(i,j,k) = cx(i,j,k)*dxa(i-1,j)*dy(i,j)*sin_sg(i-1,j,3)
           else
              xfx(i,j,k) = cx(i,j,k)*dxa(i,  j)*dy(i,j)*sin_sg(i,  j,1)
           endif
        enddo
     enddo
     
     ! 2. Compute yfx
     do j=js,je+1
        do i=isd,ied
           if (cy(i,j,k) > 0.) then
              yfx(i,j,k) = cy(i,j,k)*dya(i,j-1)*dx(i,j)*sin_sg(i,j-1,4)
           else
              yfx(i,j,k) = cy(i,j,k)*dya(i,j  )*dx(i,j)*sin_sg(i,j,  2)
           endif
        enddo
     enddo
  enddo  ! k-loop

                        call timing_on('COMM_TOTAL')
                            call timing_on('COMM_TRACER_WAIT')
  call mp_wait_reduce_max(cmax, npz, imax_req)
                           call timing_off('COMM_TRACER_WAIT')
                       call timing_off('COMM_TOTAL')

                               call timing_on('COMM_TOTAL')
                         call timing_on('COMM_TRACER')
  call complete_group_halo_update(q_pack, domain)
                        call timing_off('COMM_TRACER')
                              call timing_off('COMM_TOTAL')

  if ( is_master() ) then
     cmax_k=cmax(1)
     mloc_k=1
     do k=1,npz
        if (cmax(k) > cmax_k) then
           cmax_k = cmax(k)
           mloc_k = k
        endif
     enddo  ! k-loop
     write(*,*) 'tracer_2d_1L: k, qsplt =', mloc_k, int(1. + cmax_k)
  endif

! ! check cmax from allreduce array
! do k=1,npz
!    if ( is_master() .and. (cmax(k) > 1.0) )  write(*,*) 'tracer_2d_1L: k, qsplt =', k, int(1. + cmax(k))
! enddo  ! k-loop

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,xfx, &
!$OMP                                  cy,yfx,mfx,mfy,cmax,mfx2,mfy2,cx2,cy2)   &
!$OMP                          private(nsplt, frac)
  do k=1,npz

     mfx2(:,:,k)=mfx(:,:,k)
     mfy2(:,:,k)=mfy(:,:,k)
     cx2(:,:,k)=cx(:,:,k)
     cy2(:,:,k)=cy(:,:,k)
     nsplt = int(1. + cmax(k))
     if ( nsplt > 1 ) then
        frac  = 1. / real(nsplt)
        do j=jsd,jed
           do i=is,ie+1
               cx2(i,j,k) =  cx(i,j,k) * frac
              xfx(i,j,k) = xfx(i,j,k) * frac
           enddo
        enddo
        do j=js,je
           do i=is,ie+1
              mfx2(i,j,k) = mfx(i,j,k) * frac
           enddo
        enddo
        do j=js,je+1
           do i=isd,ied
              cy2(i,j,k) =  cy(i,j,k) * frac
             yfx(i,j,k) = yfx(i,j,k) * frac
           enddo
        enddo
        do j=js,je+1
           do i=is,ie
              mfy2(i,j,k) = mfy(i,j,k) * frac
           enddo
        enddo
     endif

  enddo

! Begin k-independent tracer transport; can not be OpenMPed because the mpp_update call.
  do k=1,npz

!$OMP parallel do default(none) shared(k,is,ie,js,je,isd,ied,jsd,jed,xfx,area,yfx,ra_x,ra_y)
     do j=jsd,jed
        do i=is,ie
           ra_x(i,j) = area(i,j) + (xfx(i,j,k) - xfx(i+1,j,k))
        enddo
        if ( j>=js .and. j<=je ) then
           do i=isd,ied
              ra_y(i,j) = area(i,j) + (yfx(i,j,k) - yfx(i,j+1,k))
           enddo
        endif
     enddo

     nsplt = int(1. + cmax(k))

     do it=1,nsplt

!$OMP parallel do default(none) shared(k,is,ie,js,je,rarea,mfx2,mfy2,dp1,dp2)
        do j=js,je
           do i=is,ie
              dp2(i,j) = dp1(i,j,k) + ((mfx2(i,j,k)-mfx2(i+1,j,k))+(mfy2(i,j,k)-mfy2(i,j+1,k)))*rarea(i,j)
           enddo
        enddo

!$OMP parallel do default(none) shared(k,nsplt,it,is,ie,js,je,isd,ied,jsd,jed,npx,npy,cx2,xfx,hord,trdm, &
!$OMP                                  nord_tr,nq,gridstruct,bd,cy2,yfx,mfx2,mfy2,qn2,q,ra_x,ra_y,dp1,dp2,rarea,lim_fac) & 
!$OMP                          private(fx,fy)
        do iq=1,nq
        if ( nsplt /= 1 ) then
           if ( it==1 ) then
              do j=jsd,jed
                 do i=isd,ied
                    qn2(i,j,iq) = q(i,j,k,iq)
                 enddo
              enddo
           endif
           call fv_tp_2d(qn2(isd,jsd,iq), cx2(is,jsd,k), cy2(isd,js,k), &
                         npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                         gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfx2(is,js,k), mfy=mfy2(is,js,k))
           if ( it < nsplt ) then   ! not last call
              do j=js,je
              do i=is,ie
                 qn2(i,j,iq) = (qn2(i,j,iq)*dp1(i,j,k)+((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j))/dp2(i,j)
              enddo
              enddo
           else
              do j=js,je
              do i=is,ie
                 q(i,j,k,iq) = (qn2(i,j,iq)*dp1(i,j,k)+((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j))/dp2(i,j)
              enddo
              enddo
           endif
        else
           call fv_tp_2d(q(isd,jsd,k,iq), cx2(is,jsd,k), cy2(isd,js,k), &
                         npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                         gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfx2(is,js,k), mfy=mfy2(is,js,k))
           do j=js,je
              do i=is,ie
                 q(i,j,k,iq) = (q(i,j,k,iq)*dp1(i,j,k)+((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j))/dp2(i,j)
              enddo
           enddo
        endif
        enddo   !  tracer-loop

        if ( it < nsplt ) then   ! not last call
             do j=js,je
                do i=is,ie
                   dp1(i,j,k) = dp2(i,j)
                enddo
             enddo
                               call timing_on('COMM_TOTAL')
                         call timing_on('COMM_TRACER')
             call mpp_update_domains(qn2, domain)
                        call timing_off('COMM_TRACER')
                              call timing_off('COMM_TOTAL')
        endif
     enddo  ! time-split loop

     if (present(dpA)) then
        dpA(:,:,k)=dp2
     endif

  enddo    ! k-loop

end subroutine tracer_2d_1L

!> Legacy (JASON/L72) tracer advection, verbatim from GEOSgcm develop/main: R4 mass fluxes and
!! Courant numbers and cmax computed locally with a blocking allreduce. Used when flagstruct%jason_tracer.
subroutine tracer_2d_1L_ref(q, dp1, mfx, mfy, cx, cy, gridstruct, bd, domain, npx, npy, npz,   &
                        nq,  hord, dt, id_divg, q_pack, nord_tr, trdm, lim_fac, dpA)

      type(fv_grid_bounds_type), intent(IN) :: bd
      integer, intent(IN) :: npx
      integer, intent(IN) :: npy
      integer, intent(IN) :: npz
      integer, intent(IN) :: nq    !< number of tracers to be advected
      integer, intent(IN) :: hord, nord_tr
      integer, intent(IN) :: id_divg
      real   , intent(IN) :: dt, trdm
      real   , intent(IN) :: lim_fac
      type(group_halo_update_type), intent(inout) :: q_pack
      real   , intent(INOUT) :: q(bd%isd:bd%ied,bd%jsd:bd%jed,npz,nq)   !< Tracers
      real   , intent(INOUT) :: dp1(bd%isd:bd%ied,bd%jsd:bd%jed,npz)    !< DELP before dyn_core
      real   , intent(IN   ) :: mfx(bd%is:bd%ie+1,bd%js:bd%je,  npz)    !< Mass Flux X-Dir
      real   , intent(IN   ) :: mfy(bd%is:bd%ie  ,bd%js:bd%je+1,npz)    !< Mass Flux Y-Dir
      real   , intent(IN   ) ::  cx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)  !< Courant Number X-Dir
      real   , intent(IN   ) ::  cy(bd%isd:bd%ied,bd%js :bd%je +1,npz)  !< Courant Number Y-Dir
      real   , optional, intent(OUT) :: dpA(bd%is:bd%ie,bd%js:bd%je,npz)    ! DELP after advection
      type(fv_grid_type), intent(IN), target :: gridstruct
      type(domain2d), intent(INOUT) :: domain

! Local Arrays
      real :: qn2(bd%isd:bd%ied,bd%jsd:bd%jed,nq)   !< 3D tracers
      real :: dp2(bd%is:bd%ie,bd%js:bd%je)
      real :: fx(bd%is:bd%ie+1,bd%js:bd%je )
      real :: fy(bd%is:bd%ie , bd%js:bd%je+1)
      real :: ra_x(bd%is:bd%ie,bd%jsd:bd%jed)
      real :: ra_y(bd%isd:bd%ied,bd%js:bd%je)
      real :: xfx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)
      real :: yfx(bd%isd:bd%ied,bd%js: bd%je+1, npz)
      real :: mfx2(bd%is:bd%ie+1,bd%js:bd%je,npz)
      real :: mfy2(bd%is:bd%ie,bd%js:bd%je+1,npz)
      real ::  cx2(bd%is:bd%ie+1,bd%jsd:bd%jed, npz)
      real ::  cy2(bd%isd:bd%ied,bd%js :bd%je +1, npz)
      real :: c2d(bd%is:bd%ie,bd%js:bd%je)
      real :: cmax(npz), cmin(npz)
      real :: qmax(npz*(nq+1)), qmin(npz*(nq+1))
      integer :: icount(npz,nq)
      real :: frac
      integer :: nsplt
      integer :: i,j,k,n,it,iq

      real, pointer, dimension(:,:) :: area, rarea
      real, pointer, dimension(:,:,:) :: sin_sg
      real, pointer, dimension(:,:) :: dxa, dya, dx, dy

      integer :: is,  ie,  js,  je
      integer :: isd, ied, jsd, jed

      is  = bd%is
      ie  = bd%ie
      js  = bd%js
      je  = bd%je
      isd = bd%isd
      ied = bd%ied
      jsd = bd%jsd
      jed = bd%jed

       area => gridstruct%area
      rarea => gridstruct%rarea

      sin_sg => gridstruct%sin_sg
      dxa    => gridstruct%dxa 
      dya    => gridstruct%dya 
      dx     => gridstruct%dx  
      dy     => gridstruct%dy  

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,xfx,dxa,dy, &
!$OMP                                  sin_sg,cy,yfx,dya,dx) private(i,j,k)
  do k=1,npz
     do j=jsd,jed
        do i=is,ie+1
           if (cx(i,j,k) > 0.) then
              xfx(i,j,k) = cx(i,j,k)*dxa(i-1,j)*dy(i,j)*sin_sg(i-1,j,3)
           else
              xfx(i,j,k) = cx(i,j,k)*dxa(i,  j)*dy(i,j)*sin_sg(i,  j,1)
           endif
        enddo
     enddo
     do j=js,je+1
        do i=isd,ied
           if (cy(i,j,k) > 0.) then
              yfx(i,j,k) = cy(i,j,k)*dya(i,j-1)*dx(i,j)*sin_sg(i,j-1,4)
           else
              yfx(i,j,k) = cy(i,j,k)*dya(i,j  )*dx(i,j)*sin_sg(i,j,  2)
           endif
        enddo
     enddo
  enddo  ! k-loop

                               call timing_on('COMM_TOTAL')
                         call timing_on('COMM_TRACER')
  call complete_group_halo_update(q_pack, domain)
                        call timing_off('COMM_TRACER')
                              call timing_off('COMM_TOTAL')

! Check for levels where Q does not need to be advected
!$OMP parallel do default(none) shared(nq,npz,is,ie,js,je,q,qmax) private(iq,i,j,k,n)
   do iq=1,nq
      do k=1,npz
         n=(iq-1)*npz + k
         qmax(n) = 0.0
         do j=js,je
            do i=is,ie
               qmax(n) = max(qmax(n),q(i,j,k,iq))
            enddo
         enddo
      enddo
   enddo
!$OMP parallel do default(none) shared(is,ie,js,je,npz,nq,&
!$OMP                                  sin_sg,cx,cy,cmax,qmax) private(i,j,k,n)
   do k=1,npz
      cmax(k) = 0.
      if ( k < npz/6 ) then
           do j=js,je
              do i=is,ie
                cmax(k) = max( cmax(k), abs(cx(i,j,k)), abs(cy(i,j,k)) )
              enddo
           enddo
      else
           do j=js,je
              do i=is,ie
                cmax(k) = max( cmax(k), max(abs(cx(i,j,k)),abs(cy(i,j,k)))+1.-sin_sg(i,j,5) )
              enddo
           enddo
      endif
 !!!  if ( is_master() )  write(*,*) 'tracer_2d_1L_ref: k, nsplt, cmax =', k, int(1. + cmax(k)), cmax(k)
    ! add to qmax for allreduce
     n=nq*npz + k
     qmax(n) = cmax(k)
   enddo  ! k-loop

                        call timing_on('COMM_TOTAL')
                            call timing_on('COMM_TRACER_MAX')
  call mp_reduce_max(qmax,(nq+1)*npz)
                           call timing_off('COMM_TRACER_MAX')
                       call timing_off('COMM_TOTAL')

  ! get cmax from allreduce array
  do k=1,npz
     n=nq*npz + k
     cmax(k) = qmax(n)
  enddo  ! k-loop

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,xfx, &
!$OMP                                  cy,yfx,mfx,mfy,cmax,mfx2,mfy2,cx2,cy2)   &
!$OMP                          private(nsplt, frac)
  do k=1,npz

     mfx2(:,:,k)=mfx(:,:,k)
     mfy2(:,:,k)=mfy(:,:,k)
     cx2(:,:,k)=cx(:,:,k)
     cy2(:,:,k)=cy(:,:,k)
     nsplt = int(1. + cmax(k))
     if ( nsplt > 1 ) then
        frac  = 1. / real(nsplt)
        do j=jsd,jed
           do i=is,ie+1
               cx2(i,j,k) =  cx(i,j,k) * frac
              xfx(i,j,k) = xfx(i,j,k) * frac
           enddo
        enddo
        do j=js,je
           do i=is,ie+1
              mfx2(i,j,k) = mfx(i,j,k) * frac
           enddo
        enddo
        do j=js,je+1
           do i=isd,ied
              cy2(i,j,k) =  cy(i,j,k) * frac
             yfx(i,j,k) = yfx(i,j,k) * frac
           enddo
        enddo
        do j=js,je+1
           do i=is,ie
              mfy2(i,j,k) = mfy(i,j,k) * frac
           enddo
        enddo
     endif

  enddo

! Begin k-independent tracer transport; can not be OpenMPed because the mpp_update call.
  do k=1,npz

!$OMP parallel do default(none) shared(k,is,ie,js,je,isd,ied,jsd,jed,xfx,area,yfx,ra_x,ra_y)
     do j=jsd,jed
        do i=is,ie
           ra_x(i,j) = area(i,j) + (xfx(i,j,k) - xfx(i+1,j,k))
        enddo
        if ( j>=js .and. j<=je ) then
           do i=isd,ied
              ra_y(i,j) = area(i,j) + (yfx(i,j,k) - yfx(i,j+1,k))
           enddo
        endif
     enddo

     nsplt = int(1. + cmax(k))

     do it=1,nsplt

!$OMP parallel do default(none) shared(k,is,ie,js,je,rarea,mfx2,mfy2,dp1,dp2)
        do j=js,je
           do i=is,ie
              dp2(i,j) = dp1(i,j,k) + ((mfx2(i,j,k)-mfx2(i+1,j,k))+(mfy2(i,j,k)-mfy2(i,j+1,k)))*rarea(i,j)
           enddo
        enddo

!$OMP parallel do default(none) shared(k,nsplt,it,is,ie,js,je,isd,ied,jsd,jed,npx,npy,cx2,xfx,hord,trdm, &
!$OMP                                  nord_tr,nq,gridstruct,bd,cy2,yfx,mfx2,mfy2,qn2,q,ra_x,ra_y,dp1,dp2,rarea,lim_fac) & 
!$OMP                          private(fx,fy)
        do iq=1,nq
        if ( nsplt /= 1 ) then
           if ( it==1 ) then
              do j=jsd,jed
                 do i=isd,ied
                    qn2(i,j,iq) = q(i,j,k,iq)
                 enddo
              enddo
           endif
           call fv_tp_2d(qn2(isd,jsd,iq), cx2(is,jsd,k), cy2(isd,js,k), &
                         npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                         gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfx2(is,js,k), mfy=mfy2(is,js,k))
           if ( it < nsplt ) then   ! not last call
              do j=js,je
              do i=is,ie
                 qn2(i,j,iq) = (qn2(i,j,iq)*dp1(i,j,k)+((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j))/dp2(i,j)
              enddo
              enddo
           else
              do j=js,je
              do i=is,ie
                 q(i,j,k,iq) = (qn2(i,j,iq)*dp1(i,j,k)+((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j))/dp2(i,j)
              enddo
              enddo
           endif
        else
           call fv_tp_2d(q(isd,jsd,k,iq), cx2(is,jsd,k), cy2(isd,js,k), &
                         npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                         gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfx2(is,js,k), mfy=mfy2(is,js,k))
           do j=js,je
              do i=is,ie
                 q(i,j,k,iq) = (q(i,j,k,iq)*dp1(i,j,k)+((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j))/dp2(i,j)
              enddo
           enddo
        endif
        enddo   !  tracer-loop

        if ( it < nsplt ) then   ! not last call
             do j=js,je
                do i=is,ie
                   dp1(i,j,k) = dp2(i,j)
                enddo
             enddo
                               call timing_on('COMM_TOTAL')
                         call timing_on('COMM_TRACER')
             call mpp_update_domains(qn2, domain)
                        call timing_off('COMM_TRACER')
                              call timing_off('COMM_TOTAL')
        endif
     enddo  ! time-split loop

     if (present(dpA)) then
        dpA(:,:,k)=dp2
     endif

  enddo    ! k-loop

end subroutine tracer_2d_1L_ref

!>@brief The subroutine 'tracer_2d' is the standard routine for sub-cycled tracer advection.
subroutine tracer_2d(q, dp1, mfx, mfy, cx, cy, cmax, imax_req, gridstruct, bd, domain, npx, npy, npz,   &
                     nq,  hord, n_sponge, q_split, dt, id_divg, q_pack, nord_tr, trdm, lim_fac, dpA)

      type(fv_grid_bounds_type), intent(IN) :: bd
      integer, intent(IN) :: npx
      integer, intent(IN) :: npy
      integer, intent(IN) :: npz
      integer, intent(IN) :: nq    !< number of tracers to be advected
      integer, intent(IN) :: hord, nord_tr
      integer, intent(IN) :: n_sponge, q_split
      integer, intent(IN) :: id_divg
      real   , intent(IN) :: dt, trdm
      real   , intent(IN) :: lim_fac
      type(group_halo_update_type), intent(inout) :: q_pack
      real   , intent(INOUT) :: q(bd%isd:bd%ied,bd%jsd:bd%jed,npz,nq)   !< Tracers
      real   , intent(INOUT) :: dp1(bd%isd:bd%ied,bd%jsd:bd%jed,npz)    !< DELP before dyn_core

      real(kind=8) , intent(IN   ) :: mfx(bd%is:bd%ie+1,bd%js:bd%je,  npz)    !< Mass Flux X-Dir
      real(kind=8) , intent(IN   ) :: mfy(bd%is:bd%ie  ,bd%js:bd%je+1,npz)    !< Mass Flux Y-Dir
      real(kind=8) , intent(IN   ) ::  cx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)  !< Courant Number X-Dir
      real(kind=8) , intent(IN   ) ::  cy(bd%isd:bd%ied,bd%js :bd%je +1,npz)  !< Courant Number Y-Dir

      real   , intent(INOUT) :: cmax(npz)
      integer, intent(INOUT) :: imax_req

      real   , optional, intent(OUT) :: dpA(bd%is:bd%ie,bd%js:bd%je,npz)! DELP after advection
      type(fv_grid_type), intent(IN), target :: gridstruct
      type(domain2d), intent(INOUT) :: domain

! Local Arrays
      real :: dp2(bd%is:bd%ie,bd%js:bd%je)
      real :: fx(bd%is:bd%ie+1,bd%js:bd%je )
      real :: fy(bd%is:bd%ie , bd%js:bd%je+1)
      real :: ra_x(bd%is:bd%ie,bd%jsd:bd%jed)
      real :: ra_y(bd%isd:bd%ied,bd%js:bd%je)
      real :: xfx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)
      real :: yfx(bd%isd:bd%ied,bd%js: bd%je+1, npz)
      real :: mfx2(bd%is:bd%ie+1,bd%js:bd%je,npz)
      real :: mfy2(bd%is:bd%ie,bd%js:bd%je+1,npz)
      real ::  cx2(bd%is:bd%ie+1,bd%jsd:bd%jed, npz)
      real ::  cy2(bd%isd:bd%ied,bd%js :bd%je +1, npz)

      real, parameter :: cfl_tol = 1.25 ! 25%
      logical :: severe_violation
      character(len=128) :: error_msg

      real :: frac, rdt
      integer :: maxsplt, qsplt(npz)
      integer :: i,j,k,n,it,iq

      real :: cmax_k
      integer :: mloc_k

      real, pointer, dimension(:,:) :: area, rarea
      real, pointer, dimension(:,:,:) :: sin_sg
      real, pointer, dimension(:,:) :: dxa, dya, dx, dy

      integer :: is,  ie,  js,  je
      integer :: isd, ied, jsd, jed

      is  = bd%is
      ie  = bd%ie
      js  = bd%js
      je  = bd%je
      isd = bd%isd
      ied = bd%ied
      jsd = bd%jsd
      jed = bd%jed

       area => gridstruct%area
      rarea => gridstruct%rarea

      sin_sg => gridstruct%sin_sg
      dxa    => gridstruct%dxa 
      dya    => gridstruct%dya 
      dx     => gridstruct%dx  
      dy     => gridstruct%dy  

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,xfx,dxa,dy, &  
!$OMP                                  sin_sg,cy,yfx,dya,dx)
    do k=1,npz
       do j=jsd,jed
          do i=is,ie+1
             if (cx(i,j,k) > 0.) then
                 xfx(i,j,k) = cx(i,j,k)*dxa(i-1,j)*dy(i,j)*sin_sg(i-1,j,3)
             else
                 xfx(i,j,k) = cx(i,j,k)*dxa(i,j)*dy(i,j)*sin_sg(i,j,1)
             endif
          enddo
       enddo
       do j=js,je+1
          do i=isd,ied
              if (cy(i,j,k) > 0.) then
                  yfx(i,j,k) = cy(i,j,k)*dya(i,j-1)*dx(i,j)*sin_sg(i,j-1,4)
              else
                  yfx(i,j,k) = cy(i,j,k)*dya(i,j)*dx(i,j)*sin_sg(i,j,2)
              endif
          enddo
       enddo
    enddo

!--------------------------------------------------------------------------------

    if ( q_split == 0 ) then
       !-------------------------------------------------------
       ! ORIGINAL FV3 PATH (UNCHANGED)
       !-------------------------------------------------------
       call timing_on('COMM_TOTAL')
       call timing_on('COMM_TRACER_MAX')
       call mp_wait_reduce_max(cmax, npz, imax_req)
       call timing_off('COMM_TRACER_MAX')
       call timing_off('COMM_TOTAL')
       if ( is_master() ) then
          cmax_k=cmax(1)
          mloc_k=1
          do k=1,npz
             if (cmax(k) > cmax_k) then
                cmax_k = cmax(k)
                mloc_k = k
             endif
          enddo  ! k-loop
          write(*,*) 'tracer_2d_1L: k, qsplt =', mloc_k, int(1. + cmax_k)
       endif
       maxsplt = 0
       do k=1,npz
          qsplt(k) = int(1. + cmax(k))
          maxsplt = max(maxsplt, qsplt(k))
       enddo
    else
       !-------------------------------------------------------
       ! USER-SUPPLIED q_split PATH (NO GLOBAL REDUCTION)
       !-------------------------------------------------------
       maxsplt = 0
       severe_violation = .false.
       do k=1,npz
          qsplt(k) = q_split
          maxsplt = max(maxsplt, qsplt(k))
          if (cmax(k) > real(qsplt(k))) then
             !-------------------------------
             ! mild violation → allow
             !-------------------------------
             if (cmax(k) <= cfl_tol * real(qsplt(k))) then
                write(*,'(A,I4,A,F10.5,A,F10.5)') &
                   'Tracer CFL warning (mild): k=', k, &
                   ' cmax=', cmax(k), &
                   ' qsplt(k)=', real(qsplt(k))
             !-------------------------------
             ! severe violation → fail
             !-------------------------------
             else
                severe_violation = .true.
                write(error_msg,'(A,I4,A,F10.5,A,F10.5)') &
                  'FATAL tracer_2d CFL violation at k=', k, &
                  ' cmax=', cmax(k), &
                  ' qsplt(k)=', real(qsplt(k))
                call mpp_error(FATAL, trim(error_msg))
             endif
          endif
       enddo
    endif

!--------------------------------------------------------------------------------

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,cx2,xfx,mfx,mfx2,cy,cy2,yfx,mfy,mfy2,cmax,qsplt) &
!$OMP                          private( frac )
    do k=1,npz
        mfx2(:,:,k)=mfx(:,:,k)
        mfy2(:,:,k)=mfy(:,:,k)
        cx2(:,:,k)=cx(:,:,k)
        cy2(:,:,k)=cy(:,:,k)
        frac = 1.0 / real(qsplt(k))
        do j=jsd,jed
           do i=is,ie+1
              cx2(i,j,k) = cx(i,j,k) * frac
              if (abs(cx2(i,j,k)) > 1.0) then
                 cx2(i,j,k) = sign(1.0, cx2(i,j,k))
                 xfx(i,j,k) = xfx(i,j,k) * frac / abs(cx(i,j,k)*frac)
              else
                 xfx(i,j,k) = xfx(i,j,k) * frac
              endif
           enddo
        enddo
        do j=js,je
           do i=is,ie+1
              mfx2(i,j,k) = mfx(i,j,k) * frac
           enddo
        enddo

        do j=js,je+1
           do i=isd,ied
              cy2(i,j,k) = cy(i,j,k) * frac
              if (abs(cy2(i,j,k)) > 1.0) then
                 cy2(i,j,k) = sign(1.0, cy2(i,j,k))
                 yfx(i,j,k) = yfx(i,j,k) * frac / abs(cy(i,j,k)*frac)
              else
                 yfx(i,j,k) = yfx(i,j,k) * frac
              endif
           enddo
        enddo
        do j=js,je+1
           do i=is,ie
              mfy2(i,j,k) = mfy(i,j,k) * frac
           enddo
        enddo
    enddo

    do it=1,maxsplt
                        call timing_on('COMM_TOTAL')
                            call timing_on('COMM_TRACER')
      call complete_group_halo_update(q_pack, domain)
                           call timing_off('COMM_TRACER')
                       call timing_off('COMM_TOTAL')

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,dp1,mfx2,mfy2,rarea,nq,&
!$OMP                                  area,xfx,yfx,q,cx2,cy2,npx,npy,hord,gridstruct,bd,it,qsplt,nord_tr,trdm,lim_fac,dpA) &
!$OMP                          private(dp2, ra_x, ra_y, fx, fy, i, j, k, n, iq)
     do k=1,npz

       if ( it <= qsplt(k) ) then

         do j=js,je
            do i=is,ie
               dp2(i,j) = dp1(i,j,k) + ((mfx2(i,j,k)-mfx2(i+1,j,k))+(mfy2(i,j,k)-mfy2(i,j+1,k)))*rarea(i,j)
            enddo
         enddo

         do j=jsd,jed
            do i=is,ie
               ra_x(i,j) = area(i,j) + (xfx(i,j,k) - xfx(i+1,j,k))
            enddo
         enddo
         do j=js,je
            do i=isd,ied
               ra_y(i,j) = area(i,j) + (yfx(i,j,k) - yfx(i,j+1,k))
            enddo
         enddo

         do iq=1,nq
           if ( it==1 .and. trdm>1.e-4 ) then
            call fv_tp_2d(q(isd,jsd,k,iq), cx2(is,jsd,k), cy2(isd,js,k), &
                          npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                          gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfx2(is,js,k), mfy=mfy2(is,js,k),   &
                          mass=dp1(isd,jsd,k), nord=nord_tr, damp_c=trdm)
           else
            call fv_tp_2d(q(isd,jsd,k,iq), cx2(is,jsd,k), cy2(isd,js,k), &
                          npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                          gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfx2(is,js,k), mfy=mfy2(is,js,k))
           endif
           do j=js,je
              do i=is,ie
                 q(i,j,k,iq) = ( q(i,j,k,iq)*dp1(i,j,k) + &
                               ((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j) )/dp2(i,j)
              enddo
           enddo
         enddo

         if ( it /= qsplt(k) ) then
            do j=js,je
               do i=is,ie
                  dp1(i,j,k) = dp2(i,j)
               enddo
            enddo
         elseif (it == qsplt(k)) then
            if (present(dpA)) then
               dpA(:,:,k)=dp2
            end if
         endif

       endif   ! qsplt(k)

     enddo ! npz

     if ( it /= maxsplt ) then
                      call timing_on('COMM_TOTAL')
                          call timing_on('COMM_TRACER')
           call start_group_halo_update(q_pack, q, domain)
                          call timing_off('COMM_TRACER')
                      call timing_off('COMM_TOTAL')
     endif

   enddo  ! maxsplt


end subroutine tracer_2d


subroutine tracer_2d_nested(q, dp1, mfx, mfy, cx, cy, cmax, imax_req, gridstruct, bd, domain, npx, npy, npz,   &
                     nq,  hord, q_split, dt, id_divg, q_pack, nord_tr, trdm, &
                     k_split, neststruct, parent_grid, lim_fac)

      type(fv_grid_bounds_type), intent(IN) :: bd
      integer, intent(IN) :: npx
      integer, intent(IN) :: npy
      integer, intent(IN) :: npz
      integer, intent(IN) :: nq    !< number of tracers to be advected
      integer, intent(IN) :: hord, nord_tr
      integer, intent(IN) :: q_split, k_split
      integer, intent(IN) :: id_divg
      real   , intent(IN) :: dt, trdm
      real   , intent(IN) :: lim_fac
      type(group_halo_update_type), intent(inout) :: q_pack
      real   , intent(INOUT) :: q(bd%isd:bd%ied,bd%jsd:bd%jed,npz,nq)   !< Tracers
      real   , intent(INOUT) :: dp1(bd%isd:bd%ied,bd%jsd:bd%jed,npz)    !< DELP before dyn_core

      real(kind=8) , intent(IN   ) :: mfx(bd%is:bd%ie+1,bd%js:bd%je,  npz)    !< Mass Flux X-Dir
      real(kind=8) , intent(IN   ) :: mfy(bd%is:bd%ie  ,bd%js:bd%je+1,npz)    !< Mass Flux Y-Dir
      real(kind=8) , intent(IN   ) ::  cx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)  !< Courant Number X-Dir
      real(kind=8) , intent(IN   ) ::  cy(bd%isd:bd%ied,bd%js :bd%je +1,npz)  !< Courant Number Y-Dir

      real   , intent(INOUT) :: cmax(npz)
      integer, intent(INOUT) :: imax_req

      type(fv_grid_type), intent(IN), target :: gridstruct
      type(fv_nest_type), intent(INOUT) :: neststruct
      type(fv_atmos_type), intent(INOUT) :: parent_grid
      type(domain2d), intent(INOUT) :: domain

! Local Arrays
      real :: dp2(bd%is:bd%ie,bd%js:bd%je)
      real :: fx(bd%is:bd%ie+1,bd%js:bd%je )
      real :: fy(bd%is:bd%ie , bd%js:bd%je+1)
      real :: ra_x(bd%is:bd%ie,bd%jsd:bd%jed)
      real :: ra_y(bd%isd:bd%ied,bd%js:bd%je)
      real :: xfx(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)
      real :: yfx(bd%isd:bd%ied,bd%js: bd%je+1, npz)

      real :: mfxL(bd%is:bd%ie+1,bd%js:bd%je,  npz)    !< Mass Flux X-Dir
      real :: mfyL(bd%is:bd%ie  ,bd%js:bd%je+1,npz)    !< Mass Flux Y-Dir
      real ::  cxL(bd%is:bd%ie+1,bd%jsd:bd%jed  ,npz)  !< Courant Number X-Dir
      real ::  cyL(bd%isd:bd%ied,bd%js :bd%je +1,npz)  !< Courant Number Y-Dir

      real :: c_global
      real :: frac, rdt
      integer :: nsplt, nsplt_parent, msg_split_steps = 1
      integer :: i,j,k,it,iq

      real, pointer, dimension(:,:) :: area, rarea
      real, pointer, dimension(:,:,:) :: sin_sg
      real, pointer, dimension(:,:) :: dxa, dya, dx, dy

      integer :: is,  ie,  js,  je
      integer :: isd, ied, jsd, jed

      is  = bd%is
      ie  = bd%ie
      js  = bd%js
      je  = bd%je
      isd = bd%isd
      ied = bd%ied
      jsd = bd%jsd
      jed = bd%jed

       area => gridstruct%area
      rarea => gridstruct%rarea

      sin_sg => gridstruct%sin_sg
      dxa    => gridstruct%dxa 
      dya    => gridstruct%dya 
      dx     => gridstruct%dx  
      dy     => gridstruct%dy  

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,xfx,dxa,dy, &
!$OMP                                  sin_sg,cy,yfx,dya,dx)
      do k=1,npz
         do j=jsd,jed
            do i=is,ie+1
               if (cx(i,j,k) > 0.) then
                  xfx(i,j,k) = cx(i,j,k)*dxa(i-1,j)*dy(i,j)*sin_sg(i-1,j,3)
               else
                  xfx(i,j,k) = cx(i,j,k)*dxa(i,j)*dy(i,j)*sin_sg(i,j,1)
               endif
            enddo
         enddo
         do j=js,je+1
            do i=isd,ied
               if (cy(i,j,k) > 0.) then
                  yfx(i,j,k) = cy(i,j,k)*dya(i,j-1)*dx(i,j)*sin_sg(i,j-1,4)
               else
                  yfx(i,j,k) = cy(i,j,k)*dya(i,j)*dx(i,j)*sin_sg(i,j,2)
               endif
            enddo
         enddo
      enddo

!--------------------------------------------------------------------------------
  if ( q_split == 0 ) then
! Determine nsplt

                        call timing_on('COMM_TOTAL')
                            call timing_on('COMM_TRACER_WAIT')
      call mp_wait_reduce_max(cmax, npz, imax_req)
                           call timing_off('COMM_TRACER_WAIT')
                       call timing_off('COMM_TOTAL')

! find global max courant number and define nsplt to scale cx,cy,mfx,mfy
      c_global = cmax(1)
      if ( npz /= 1 ) then                ! if NOT shallow water test case
         do k=2,npz
            c_global = max(cmax(k), c_global)
         enddo
      endif
      nsplt = int(1. + c_global)
!!    if ( is_master() .and. nsplt > 3 )  write(*,*) 'Tracer_2d_split=', nsplt, c_global
   else
      nsplt = q_split
      if (gridstruct%nested .and. neststruct%nestbctype > 1) msg_split_steps = max(q_split/parent_grid%flagstruct%q_split,1)
   endif

!--------------------------------------------------------------------------------

   frac  = 1. / real(nsplt)

      if( nsplt /= 1 ) then
!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,cx,cxL,frac,xfx,mfx,mfxL,cy,cyL,yfx,mfy,mfyL)
          do k=1,npz
             do j=jsd,jed
                do i=is,ie+1
                   cxL(i,j,k) =  cx(i,j,k) * frac
                   xfx(i,j,k) = xfx(i,j,k) * frac
                enddo
             enddo
             do j=js,je
                do i=is,ie+1
                   mfxL(i,j,k) = mfx(i,j,k) * frac
                enddo
             enddo

             do j=js,je+1
                do i=isd,ied
                   cyL(i,j,k) =  cy(i,j,k) * frac
                  yfx(i,j,k) = yfx(i,j,k) * frac
                enddo
             enddo

             do j=js,je+1
                do i=is,ie
                  mfyL(i,j,k) = mfy(i,j,k) * frac
                enddo
             enddo
          enddo
      else
          cxL= cx
          cyL= cy
         mfxL=mfx
         mfyL=mfy
      endif


    do it=1,nsplt
       if ( gridstruct%nested ) then
          neststruct%tracer_nest_timestep = neststruct%tracer_nest_timestep + 1
       end if
                        call timing_on('COMM_TOTAL')
                            call timing_on('COMM_TRACER')
      call complete_group_halo_update(q_pack, domain)
                           call timing_off('COMM_TRACER')
                       call timing_off('COMM_TOTAL')
	    
      if (gridstruct%nested) then
            do iq=1,nq
                 call nested_grid_BC_apply_intT(q(isd:ied,jsd:jed,:,iq), &
                      0, 0, npx, npy, npz, bd, &
                      real(neststruct%tracer_nest_timestep)+real(nsplt*k_split), real(nsplt*k_split), &
                 neststruct%q_BC(iq), bctype=neststruct%nestbctype  )
           enddo
      endif


!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,npz,dp1,mfxL,mfyL,rarea,nq, &
!$OMP                                  area,xfx,yfx,q,cxL,cyL,npx,npy,hord,gridstruct,bd,it,nsplt,nord_tr,trdm,lim_fac) &
!$OMP                          private(dp2, ra_x, ra_y, fx, fy)
      do k=1,npz

         do j=js,je
            do i=is,ie
               dp2(i,j) = dp1(i,j,k) + ((mfxL(i,j,k)-mfxL(i+1,j,k))+(mfyL(i,j,k)-mfyL(i,j+1,k)))*rarea(i,j)
            enddo
         enddo

         do j=jsd,jed
            do i=is,ie
               ra_x(i,j) = area(i,j) + (xfx(i,j,k) - xfx(i+1,j,k))
            enddo
         enddo
         do j=js,je
            do i=isd,ied
               ra_y(i,j) = area(i,j) + (yfx(i,j,k) - yfx(i,j+1,k))
            enddo
         enddo

         do iq=1,nq
         if ( it==1 .and. trdm>1.e-4 ) then
            call fv_tp_2d(q(isd,jsd,k,iq), cxL(is,jsd,k), cyL(isd,js,k), &
                          npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                          gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfxL(is,js,k), mfy=mfyL(is,js,k),   &
                          mass=dp1(isd,jsd,k), nord=nord_tr, damp_c=trdm)
         else
            call fv_tp_2d(q(isd,jsd,k,iq), cxL(is,jsd,k), cyL(isd,js,k), &
                          npx, npy, hord, fx, fy, xfx(is,jsd,k), yfx(isd,js,k), &
                          gridstruct, bd, ra_x, ra_y, lim_fac, mfx=mfxL(is,js,k), mfy=mfyL(is,js,k))
         endif
            do j=js,je
               do i=is,ie
                  q(i,j,k,iq) = ( q(i,j,k,iq)*dp1(i,j,k) + &
                                ((fx(i,j)-fx(i+1,j))+(fy(i,j)-fy(i,j+1)))*rarea(i,j) )/dp2(i,j)
               enddo
               enddo
          enddo
      enddo ! npz

      if ( it /= nsplt ) then
                      call timing_on('COMM_TOTAL')
                          call timing_on('COMM_TRACER')
           call start_group_halo_update(q_pack, q, domain)
                          call timing_off('COMM_TRACER')
                      call timing_off('COMM_TOTAL')
      endif
           !Apply nested-grid BCs
           if ( gridstruct%nested ) then
              do iq=1,nq


                 call nested_grid_BC_apply_intT(q(isd:ied,jsd:jed,:,iq), &
                      0, 0, npx, npy, npz, bd, &
                      real(neststruct%tracer_nest_timestep), real(nsplt*k_split), &
                 neststruct%q_BC(iq), bctype=neststruct%nestbctype  )

              end do
           end if


   enddo  ! nsplt

   if ( id_divg > 0 ) then
        rdt = 1./(frac*dt)

!$OMP parallel do default(none) shared(is,ie,js,je,npz,dp1,xfx,yfx,rarea,rdt)
        do k=1,npz
        do j=js,je
           do i=is,ie
              dp1(i,j,k) = ((xfx(i+1,j,k)-xfx(i,j,k)) + (yfx(i,j+1,k)-yfx(i,j,k)))*rarea(i,j)*rdt
           enddo
        enddo
        enddo
   endif

 end subroutine tracer_2d_nested

subroutine offline_tracer_advection(q, pleB, pleA, mfx, mfy, cx, cy, &
                                    gridstruct, flagstruct, bd, domain, &
                                    npx, npy, npz,   &
                                    nq, dt, q_split)

      use fv_mapz_mod,        only: mapn_tracer
      use fv_fill_mod,        only: fillz

      integer, intent(IN) :: npx
      integer, intent(IN) :: npy
      integer, intent(IN) :: npz
      integer, intent(IN) :: nq    ! number of tracers to be advected
      integer, intent(IN) :: q_split
      type(fv_grid_bounds_type), intent(IN   ) :: bd
      type(fv_flags_type), intent(INOUT) :: flagstruct
      type(fv_grid_type), intent(IN), target :: gridstruct
      type(domain2D), intent(INOUT) :: domain

      real, intent(IN   ) :: dt
      real, intent(IN   ) ::pleB(bd%is:bd%ie,bd%js:bd%je,npz+1)      ! DELP before dyn_core
      real, intent(INOUT) ::pleA(bd%is:bd%ie,bd%js:bd%je,npz+1)      ! DELP after dyn_core
      real, intent(IN   ) ::  cx(bd%is:bd%ie,bd%js:bd%je,npz)        ! Courant Number X-Dir
      real, intent(IN   ) ::  cy(bd%is:bd%ie,bd%js:bd%je,npz)        ! Courant Number Y-Dir
      real, intent(IN   ) :: mfx(bd%is:bd%ie,bd%js:bd%je,npz)        ! Mass Flux X-Dir
      real, intent(IN   ) :: mfy(bd%is:bd%ie,bd%js:bd%je,npz)        ! Mass Flux Y-Dir
      real, intent(INOUT) ::   q(bd%is:bd%ie,bd%js:bd%je,npz,nq)     ! Tracers
! Local Arrays
      real ::   xL(bd%isd:bd%ied+1,bd%jsd:bd%jed  ,npz)  ! X-Dir for MPP Updates
      real ::   yL(bd%isd:bd%ied  ,bd%jsd:bd%jed+1,npz)  ! Y-Dir for MPP Updates

      real(kind=8) ::  cxL(bd%is :bd%ie +1,bd%jsd:bd%jed  ,npz)  ! Courant Number X-Dir
      real(kind=8) ::  cyL(bd%isd:bd%ied  ,bd%js :bd%je +1,npz)  ! Courant Number Y-Dir
      real(kind=8) :: mfxL(bd%is :bd%ie +1,bd%js :bd%je   ,npz)  ! Mass Flux X-Dir
      real(kind=8) :: mfyL(bd%is :bd%ie   ,bd%js :bd%je +1,npz)  ! Mass Flux Y-Dir

      real    :: cmax
      real    :: cmax_z(npz)
      integer :: imax_req

      real ::  dpL(bd%isd:bd%ied  ,bd%jsd:bd%jed  ,npz)  ! Pressure Thickness
      real ::  dpA(bd%is :bd%ie   ,bd%js :bd%je   ,npz)  ! Pressure Thickness
! Local Tracer Arrays
      real ::   m1(bd%isd:bd%ied,npz,nq)
      real ::   q3(bd%isd:bd%ied,bd%jsd:bd%jed, npz,nq)! Ghosted 3D Tracers
      real ::   q2(bd%is :bd%ie ,               npz   )! 2D Tmp
      integer :: kord_tracers(nq)
! Local Buffer Arrarys
      real :: wbuffer(bd%js:bd%je,npz)
      real :: sbuffer(bd%is:bd%ie,npz)
      real :: ebuffer(bd%js:bd%je,npz)
      real :: nbuffer(bd%is:bd%ie,npz)
! Local Remap Arrays
      real  pe1(bd%is:bd%ie,npz+1)
      real  pe2(bd%is:bd%ie,npz+1)
      real  dp2(bd%is:bd%ie,npz)
! Local Array for scalings
      real :: scalingFactors(nq)

! Local indices
      integer     :: i,j,k,n,iq

      type(group_halo_update_type), save :: i_pack

      integer :: is,  ie,  js,  je
      integer :: isd, ied, jsd, jed

      is  = bd%is
      ie  = bd%ie
      js  = bd%js
      je  = bd%je
      isd = bd%isd
      ied = bd%ied
      jsd = bd%jsd
      jed = bd%jed

! Time-step
! Fill CX/CY C-Grid boundaries and update ghost regions
    xL(is:ie,js:je,:) = cx(:,:,:)
    yL(is:ie,js:je,:) = cy(:,:,:)
    call mpp_get_boundary(xL, yL, domain, &
                          wbufferx=wbuffer, ebufferx=ebuffer, &
                          sbuffery=sbuffer, nbuffery=nbuffer, &
                          gridtype=CGRID_NE )
    xL(ie+1,js:je,:) = ebuffer
    yL(is:ie,je+1,:) = nbuffer
    call mpp_update_domains( xL, yL, domain, gridtype=CGRID_NE, complete=.true.)
    cxL(is:ie+1,jsd:jed,:) = xL(is:ie+1,jsd:jed,:)
    cyL(isd:ied,js:je+1,:) = yL(isd:ied,js:je+1,:)

    ! --- 1. NON-BLOCKING CMAX REDUCTION START ---
    if ( q_split == 0 ) then
      ! A. Compute local cmax_z for this processor
!$OMP parallel do default(none) shared(npz,is,ie,js,je,cx,cy,cmax_z,gridstruct) &
!$OMP                           private(i,j,k,cmax)
      do k = 1, npz
           ! Compute local cmax_z (cx and cy are already hot in cache)
           cmax_z(k) = 0.
           do j=js,je
              do i=is,ie
                cmax = max(abs(cx(i,j,k)),abs(cy(i,j,k)))+1.-gridstruct%sin_sg(i,j,5)
                cmax_z(k) = max( cmax_z(k), cmax )
              enddo
           enddo
      enddo
      ! B. Initiate the non-blocking global reduction
      call timing_on('COMM_TOTAL')
        call timing_on('COMM_TRACER_MAX')
        call mp_ireduce_max(cmax_z, npz, imax_req)
        call timing_off('COMM_TRACER_MAX')
      call timing_off('COMM_TOTAL')
    endif

! Fill MFX/MFY C-Grid boundaries
    xL(is:ie,js:je,:) = mfx(:,:,:)
    yL(is:ie,js:je,:) = mfy(:,:,:)
    call mpp_get_boundary(xL, yL, domain, &
                          wbufferx=wbuffer, ebufferx=ebuffer, &
                          sbuffery=sbuffer, nbuffery=nbuffer, &
                          gridtype=CGRID_NE )
    xL(ie+1,js:je,:) = ebuffer
    yL(is:ie,je+1,:) = nbuffer
    mfxL(is:ie+1,js:je,:) = xL(is:ie+1,js:je,:)
    mfyL(is:ie,js:je+1,:) = yL(is:ie,js:je+1,:)

! Fill local tracer mass and pressure thickness
    dpL(is:ie,js:je,:) = max(pleB(:,:,2:npz+1) - pleB(:,:,1:npz), 1.0)
    do iq=1,nq
       do k=1,npz
          q3(is:ie,js:je,k,iq) = q(is:ie,js:je,k,iq)
       enddo
    enddo
    call start_group_halo_update(i_pack, q3, domain)

    if ( flagstruct%z_tracer .and. q_split==0 ) then
         call tracer_2d_1L(q3, dpL, mfxL, mfyL, cxL, cyL, cmax_z, imax_req, &
                         gridstruct, bd, domain, npx, npy, npz, nq,    &
                         flagstruct%hord_tr, dt, 0, i_pack, &
                         flagstruct%nord_tr, flagstruct%trdm2, flagstruct%lim_fac, dpA=dpA)
    else
         call tracer_2d(q3, dpL, mfxL, mfyL, cxL, cyL, cmax_z, imax_req, gridstruct, bd, domain, npx, npy, npz, nq,    &
                        flagstruct%hord_tr, flagstruct%n_sponge, q_split, dt, 0, i_pack, &
                        flagstruct%nord_tr, flagstruct%trdm2, flagstruct%lim_fac, dpA=dpA)
    endif

!------------------------------------------------------------------
! Re-Map constituents
!------------------------------------------------------------------
       kord_tracers = flagstruct%kord_tr
!$OMP parallel do default(none) shared(is,ie,isd,ied,js,je,jsd,jed,npz,nq, &
!$OMP                                  pleB,dpA,pleA,q3,flagstruct,kord_tracers) &
!$OMP                          private(i,j,k,iq,pe1,pe2,dp2,m1)
       do j=js,je
        ! pressures mapping from (dpA is new delp after tracer_2d)
          pe1(:,1) = pleB(:,j,1)
          do k=2,npz+1
            pe1(:,k) = pe1(:,k-1) + dpA(:,j,k-1)
          enddo
        ! pressures mapping to
          pe2 = pleA(:,j,:)
          do k=1,npz
             dp2(:,k) = max(pe2(:,k+1) - pe2(:,k), 1.0)
          enddo
          call mapn_tracer(nq, npz, pe1, pe2, q3, dp2, kord_tracers, j,     &
                           is, ie, isd, ied, jsd, jed, 0., flagstruct%fill)
       enddo

       !------------------------------------------------------------------
       ! Rescale tracers globally
       !------------------------------------------------------------------
       ! Calculate all scaling factors in one MPI pass
       scalingFactors = calcScalingFactors(q(is:ie,js:je,1:npz,1:nq), q3(is:ie,js:je,1:npz,1:nq), &
                                           pleB, pleA, npz, nq, gridstruct, bd)
      !! Calculate bit-reproducible scaling factors (with verbose logging ON)
      !scalingFactors = calcScalingFactors_BitReproducible(q(is:ie,js:je,1:npz,1:nq), q3(is:ie,js:je,1:npz,1:nq), &
      !                                                    pleB, pleA, npz, nq, gridstruct, bd, domain)
      ! OPTIMIZED SINGLE-PASS STREAMING LOOP
!$OMP parallel do default(none) private(i,j,k,iq) shared(is,ie,js,je,npz,nq,q,q3,scalingFactors)
       do k=1,npz
          do j=js,je
             do i=is,ie
                do iq=1,nq
                   q(i,j,k,iq) = q3(i,j,k,iq) * scalingFactors(iq)
                enddo
             enddo
          enddo
       enddo

end subroutine offline_tracer_advection

!------------------------------------------------------------------------------------

         function calcScalingFactors(q1, q2, ple1, ple2, npz, nq, gridstruct, bd, verbose_opt) result(scalings)
         use mpp_mod, only: mpp_sum, mpp_pe, mpp_root_pe  ! Added mpp_pe to check for master node
         
         integer, intent(in) :: npz, nq
         type(fv_grid_bounds_type), intent(IN) :: bd
         real, intent(in) :: q1(bd%is:bd%ie,bd%js:bd%je,npz,nq)
         real, intent(in) :: q2(bd%is:bd%ie,bd%js:bd%je,npz,nq)
         real, intent(in) :: ple1(bd%is:bd%ie,bd%js:bd%je,npz+1)
         real, intent(in) :: ple2(bd%is:bd%ie,bd%js:bd%je,npz+1)
         type(fv_grid_type), intent(IN) :: gridstruct
         logical, intent(in), optional :: verbose_opt

         real :: scalings(nq)

         integer :: i, j, k, iq
         real(REAL8) :: local_mass(2*nq)
         real(REAL8) :: dp1, dp2, area_wt
         real(REAL8) :: rel_error
         real(REAL8), parameter :: TINY_DENOMINATOR = tiny(1.d0)

         logical :: verbose

         ! Set verbosity (default to false to keep logs clean)
         verbose = .false.
         if (present(verbose_opt)) verbose = verbose_opt

         local_mass = 0.d0

         ! 1. Compute local domain sums directly (including area weighting)
         ! REWRITTEN FOR HIGH CACHE PERFORMANCE INSIDE calcScalingFactors
         do j=bd%js,bd%je
            do i=bd%is,bd%ie
               area_wt = gridstruct%area_64(i,j)  ! Pull out to 2D level to keep hot in L1 cache
               
               do k=1,npz
                  dp1 = (ple1(i,j,k+1) - ple1(i,j,k)) * area_wt
                  dp2 = (ple2(i,j,k+1) - ple2(i,j,k)) * area_wt
                  
                  ! Vectorized tracer array reduction pass
                  do iq=1,nq
                     local_mass(iq)    = local_mass(iq)    + q1(i,j,k,iq) * dp1
                     local_mass(iq+nq) = local_mass(iq+nq) + q2(i,j,k,iq) * dp2
                  enddo
               enddo
               
            enddo
         enddo

         ! 2. ONE Single floating-point MPI sync
         call mpp_sum(local_mass, 2*nq)

         ! 3. Calculate scaling factors and report adjustments
         do iq=1,nq
            if (local_mass(iq+nq) > TINY_DENOMINATOR) then
               ! Calculate the scaling factor
               scalings(iq) = REAL(local_mass(iq) / local_mass(iq+nq), KIND=kind(1.0))
               
               ! Report exactly like the driver did (Master node only)
               if (verbose) then
                   if (mpp_pe() == mpp_root_pe()) then
                      if (local_mass(iq) > 0.0_8) then
                         rel_error = (local_mass(iq+nq) - local_mass(iq)) / local_mass(iq)
                         
                         if (ABS(rel_error) >= epsilon(1.0)) then
                            write(6, 125) iq, rel_error
                         endif
                      endif
                   endif
               endif
               
            else
               scalings(iq) = 1.0
            end if
         enddo

         125 format('Mass Conservation Adjustment Required in offline_advection (Tracer ', I3, '): ', g21.14)

         end function calcScalingFactors

         function calcScalingFactors_BitReproducible(q1, q2, ple1, ple2, npz, nq, gridstruct, bd, domain, verbose_opt) result(scalings)
         use mpp_mod, only: mpp_pe, mpp_root_pe
         
         integer, intent(in) :: npz, nq
         type(fv_grid_bounds_type), intent(IN) :: bd
         real, intent(in) :: q1(bd%is:bd%ie,bd%js:bd%je,npz,nq)
         real, intent(in) :: q2(bd%is:bd%ie,bd%js:bd%je,npz,nq)
         real, intent(in) :: ple1(bd%is:bd%ie,bd%js:bd%je,npz+1)
         real, intent(in) :: ple2(bd%is:bd%ie,bd%js:bd%je,npz+1)
         type(fv_grid_type), intent(IN) :: gridstruct
         type(domain2D), intent(INOUT) :: domain
         logical, intent(in), optional :: verbose_opt

         real :: scalings(nq)

         integer :: i, j, k, iq
         real(REAL8) :: qsum1(bd%is:bd%ie, bd%js:bd%je, nq)
         real(REAL8) :: qsum2(bd%is:bd%ie, bd%js:bd%je, nq)
         real(REAL8) :: global_mass1, global_mass2
         real(REAL8) :: dp1, dp2
         real(REAL8) :: rel_error
         real(REAL8), parameter :: TINY_DENOMINATOR = tiny(1.d0)
         
         logical :: verbose

         ! Set verbosity (default to false)
         verbose = .false.
         if (present(verbose_opt)) verbose = verbose_opt

         qsum1 = 0.d0
         qsum2 = 0.d0

         ! 1. Compute 2D vertical integrals for ALL tracers in ONE cache-friendly pass.
         ! (No area weighting here, because g_sum_r8 does it internally)
         do k=1,npz
            do j=bd%js,bd%je
               do i=bd%is,bd%ie
                  dp1 = ple1(i,j,k+1) - ple1(i,j,k)
                  dp2 = ple2(i,j,k+1) - ple2(i,j,k)
                  
                  do iq=1,nq
                     qsum1(i,j,iq) = qsum1(i,j,iq) + q1(i,j,k,iq) * dp1
                     qsum2(i,j,iq) = qsum2(i,j,iq) + q2(i,j,k,iq) * dp2
                  enddo
               enddo
            enddo
         enddo

         ! 2. Loop to call the Reproducible g_sum_r8 (2D slices)
         do iq=1,nq
            ! Mode 1 tells g_sum_r8 to divide by global_area internally
            global_mass1 = g_sum_r8(domain, qsum1(:,:,iq), bd%is, bd%ie, bd%js, bd%je, 0, &
                                    gridstruct%area_64(bd%is:bd%ie,bd%js:bd%je), 1)
                                    
            global_mass2 = g_sum_r8(domain, qsum2(:,:,iq), bd%is, bd%ie, bd%js, bd%je, 0, &
                                    gridstruct%area_64(bd%is:bd%ie,bd%js:bd%je), 1)

            ! 3. Calculate scaling factor
            if (global_mass2 > TINY_DENOMINATOR) then
               scalings(iq) = REAL(global_mass1 / global_mass2, KIND=kind(1.0))
               
               ! Report exactly like the driver did, if verbose is ON
               if (verbose .and. mpp_pe() == mpp_root_pe()) then
                  if (global_mass1 > 0.0_8) then
                     rel_error = (global_mass2 - global_mass1) / global_mass1
                     if (ABS(rel_error) >= epsilon(1.0)) then
                        write(6, 125) iq, rel_error
                     endif
                  endif
               endif
            else
               scalings(iq) = 1.0
            end if
         enddo

         125 format('Mass Conservation Adjustment Required in offline_advection (Tracer ', I3, '): ', g21.14)

         end function calcScalingFactors_BitReproducible

end module fv_tracer2d_mod
