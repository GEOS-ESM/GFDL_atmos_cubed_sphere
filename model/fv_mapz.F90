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

!>@brief The module 'fv_mapz' contains the vertical mapping routines \cite lin2004vertically
!>@note April 12, 2012 -SJL: This revision may actually produce rounding level differences
!! due to the elimination of KS to compute pressure level for remapping.

module fv_mapz_mod

! Modules Included:
! <table>
! <tr>
!     <th>Module Name</th>
!     <th>Functions Included</th>
!   </tr>
! <table>
!   <tr>
!     <td>constants_mod</td>
!     <td>radius, pi=>pi_8, rvgas, rdgas, grav, hlv, hlf, cp_air, cp_vapor</td>
!   </tr>
!     <td>field_manager_mod</td>
!     <td>MODEL_ATMOS</td>
!   </tr>
!   <tr>
!     <td>fv_arrays_mod</td>
!     <td>fv_grid_type</td>
!   </tr>
!   <tr>
!     <td>fv_cmp_mod</td>
!     <td>qs_init, fv_sat_adj</td>
!   </tr>
!   <tr>
!     <td>fv_fill_mod</td>
!     <td>fillz</td>
!   </tr>
!   <tr>
!     <td>fv_grid_utils_mod</td>
!     <td>ptop_min</td>
!   </tr>
!   <tr>
!     <td>fv_mp_mod</td>
!     <td>is_master</td>
!   </tr>
!   <tr>
!     <td>fv_timing_mod</td>
!     <td>timing_on, timing_off</td>
!   </tr>
!   <tr>
!     <td>fv_tracer2d_mod</td>
!     <td>tracer_2d, tracer_2d_1L, tracer_2d_nested</td>
!   </tr>
!   <tr>
!     <td>mpp_mod/td>
!     <td>NOTE, mpp_error, get_unit, mpp_root_pe, mpp_pe</td>
!   </tr>
!   <tr>
!     <td>mpp_domains_mod/td>
!     <td> mpp_update_domains, domain2d</td>
!   </tr>
!   <tr>
!     <td>tracer_manager_mod</td>
!     <td>get_tracer_index</td>
!   </tr>
! </table>

  use constants_mod,     only: radius, pi=>pi_8, rvgas, rdgas, grav, hlv, hlf, hls, cp_air, cp_vapor
  use tracer_manager_mod,only: get_tracer_index
  use field_manager_mod, only: MODEL_ATMOS
  use fv_grid_utils_mod, only: ptop_min
  use fv_fill_mod,       only: fillz
  use mpp_domains_mod,   only: mpp_update_domains, domain2d, mpp_global_sum
  use mpp_domains_mod,   only: NON_BITWISE_EXACT_SUM, BITWISE_EXACT_SUM, BITWISE_EFP_SUM
  use mpp_mod,           only: NOTE, FATAL, mpp_error, get_unit, mpp_root_pe, mpp_pe
  use fv_arrays_mod,     only: fv_grid_type, fv_flags_type
  use fv_timing_mod,     only: timing_on, timing_off
  use fv_mp_mod,         only: is_master
  use fv_cmp_mod,        only: qs_init, fv_sat_adj

  implicit none
  real, parameter:: consv_min= 0.001         !< below which no correction applies
  real, parameter:: no_min= -1.e25
  real, parameter:: t_min= 184.              !< below which applies stricter constraint
  real, parameter:: r2=1./2., r0=0.0
  real, parameter:: r3 = 1./3., r23 = 2./3., r12 = 1./12.
  real, parameter:: cv_vap = 3.*rvgas        !< 1384.5
  real, parameter:: cv_air =  cp_air - rdgas !< = rdgas * (7/2-1) = 2.5*rdgas=717.68
! real, parameter:: c_ice = 2106.            !< heat capacity of ice at 0.C
  real, parameter:: c_ice = 1972.            !< heat capacity of ice at -15.C
  real, parameter:: c_liq = 4.1855e+3        !< GFS: heat capacity of water at 0C
! real, parameter:: c_liq = 4218.            !< ECMWF-IFS
  real, parameter:: cp_vap = cp_vapor        !< 1846.
  real, parameter:: tice = 273.16

  logical, parameter :: w_limiter = .true.
  real, parameter :: w_max = 90.
  real, parameter :: w_min = -60.

  real(kind=8) :: E_Flux = 0.
  private

  public compute_total_energy, Lagrangian_to_Eulerian, moist_cv, moist_cp,   &
         rst_remap, mappm, E_Flux, map_scalar, mapn_tracer

!---- remap diagnostics (resource REMAP_DIAG; off by default, no effect on the solution) ----
!  Accumulated over the vertical remap calls (k_split) of one dynamics step; FV_StateMod normalizes and exports them.
!  Single-thread only (OMP_NUM_THREADS=1): the per-row work arrays below are shared.
  public rmd_config, rmd_reset, rmd_on, rmd_nc, rmd_dT, rmd_err, rmd_sp0, rmd_sp1, rmd_lim, &
         rmd_du, rmd_dv, rmd_eu, rmd_ev, rmd_cds, rmd_cdl, rmd_gapN, rmd_gapL, rmd_gthN, rmd_gthL, rmd_fix
  logical :: rmd_on = .false.
! REMAP_FIX (0 = original): 1 = double-precision ln p of the new edges (as geopk); 3 = layer-mean p**kappa for the T<->PT conversions
! evaluated in double precision from the edge pressures at both ends of the remap
  integer :: rmd_fix = 0
  integer :: rmd_nc = 0                     ! remap calls in the current dynamics step
  integer :: rmd_ncall = 0                  ! remap calls since the start of the run
  integer :: rmd_dump_ncall = 0             ! >0: dump pre-remap columns of the first rmd_dump_ncall calls
  integer :: rmd_dump_start = 0             ! first dumped call is rmd_dump_start+1
  integer :: rmd_dump_pestride = 20, rmd_dump_ijstride = 4
  character(len=256) :: rmd_dump_dir = '.'
  integer :: rmd_unit = -1
  logical :: rmd_open = .false.
  real, allocatable :: rmd_dT(:,:,:), rmd_err(:,:,:), rmd_sp0(:,:,:), rmd_sp1(:,:,:), rmd_lim(:,:,:)
  real, allocatable :: rmd_du(:,:,:), rmd_dv(:,:,:), rmd_eu(:,:,:), rmd_ev(:,:,:)
  real, allocatable :: rmd_cds(:,:), rmd_cdl(:,:)
  real, allocatable :: rmd_gapN(:,:,:), rmd_gapL(:,:,:), rmd_Tprev(:,:,:)
  real, allocatable :: rmd_gthN(:,:,:), rmd_gthL(:,:,:), rmd_Thprev(:,:,:), rmd_pkzprev(:,:,:)
  logical :: rmd_have_prev = .false., rmd_prev_last = .false.
  real, allocatable :: rmd_Tb(:,:,:), rmd_pn1(:,:,:), rmd_dp1(:,:,:), rmd_lat(:,:), rmd_lon(:,:)
  real, allocatable :: rmd_limcol(:,:)

!---- version number -----
  character(len=128) :: version = '$Id$'
  character(len=128) :: tagname = '$Name$'

contains

!=====================================================================================
! Remap diagnostics
!=====================================================================================
 subroutine rmd_config(on, dump_ncall, pestride, ijstride, dir, dump_start)
   logical,          intent(in) :: on
   integer,          intent(in) :: dump_ncall, pestride, ijstride, dump_start
   character(len=*), intent(in) :: dir
   rmd_on = on
   rmd_dump_ncall = dump_ncall
   rmd_dump_start = dump_start
   rmd_dump_pestride = max(pestride,1)
   rmd_dump_ijstride = max(ijstride,1)
   rmd_dump_dir = dir
 end subroutine rmd_config

 subroutine rmd_init(is,ie,js,je,km)
   integer, intent(in) :: is,ie,js,je,km
   if (allocated(rmd_dT)) return
   allocate( rmd_dT(is:ie,js:je,km), rmd_err(is:ie,js:je,km), rmd_sp0(is:ie,js:je,km), rmd_sp1(is:ie,js:je,km) )
   allocate( rmd_lim(is:ie,js:je,km), rmd_du(is:ie,js:je,km), rmd_dv(is:ie,js:je,km) )
   allocate( rmd_eu(is:ie,js:je,km), rmd_ev(is:ie,js:je,km), rmd_cds(is:ie,js:je), rmd_cdl(is:ie,js:je) )
   allocate( rmd_Tb(is:ie,js:je,km), rmd_pn1(is:ie,km+1,js:je), rmd_dp1(is:ie,js:je,km) )
   allocate( rmd_lat(is:ie,js:je), rmd_lon(is:ie,js:je), rmd_limcol(is:ie+1,km) )
   allocate( rmd_gapN(is:ie,js:je,km), rmd_gapL(is:ie,js:je,km), rmd_Tprev(is:ie,js:je,km) )
   rmd_gapN = 0.; rmd_gapL = 0.; rmd_Tprev = 0.
   allocate( rmd_gthN(is:ie,js:je,km), rmd_gthL(is:ie,js:je,km), rmd_Thprev(is:ie,js:je,km), rmd_pkzprev(is:ie,js:je,km) )
   rmd_gthN = 0.; rmd_gthL = 0.; rmd_Thprev = 0.; rmd_pkzprev = 1.
   rmd_dT = 0.; rmd_err = 0.; rmd_sp0 = 0.; rmd_sp1 = 0.; rmd_lim = 0.; rmd_du = 0.; rmd_dv = 0.
   rmd_eu = 0.; rmd_ev = 0.; rmd_cds = 0.; rmd_cdl = 0.; rmd_Tb = 0.; rmd_pn1 = 0.; rmd_dp1 = 0.
   rmd_lat = 0.; rmd_lon = 0.; rmd_limcol = 0.
 end subroutine rmd_init

 subroutine rmd_reset()
   rmd_nc = 0
   if (.not. allocated(rmd_dT)) return
   rmd_dT = 0.; rmd_err = 0.; rmd_sp0 = 0.; rmd_sp1 = 0.; rmd_lim = 0.; rmd_du = 0.; rmd_dv = 0.
   rmd_eu = 0.; rmd_ev = 0.; rmd_cds = 0.; rmd_cdl = 0.; rmd_gapN = 0.; rmd_gapL = 0.; rmd_gthN = 0.; rmd_gthL = 0.
 end subroutine rmd_reset

! conservative first-order (overlap-weighted layer mean) remap of one column: x = layer edges (increasing)
 subroutine rmd_fo(km, x1, q1, x2, q2)
   integer, intent(in)  :: km
   real,    intent(in)  :: x1(km+1), q1(km), x2(km+1)
   real,    intent(out) :: q2(km)
   integer :: k, l, ll
   real    :: a, b, s, ws
   l = 1
   do k=1,km
      do while (l < km .and. x1(l+1) <= x2(k))
         l = l + 1
      enddo
      a = x2(k); s = 0.; ws = 0.; ll = l
      do while (ll <= km)
         b = min(x2(k+1), x1(ll+1))
         if (b > a) then
            s  = s  + (b-a)*q1(ll)
            ws = ws + (b-a)
            a = b
         endif
         if (x1(ll+1) >= x2(k+1)) exit
         ll = ll + 1
      enddo
      if (ws > 0.) then
         q2(k) = s/ws
      else
         q2(k) = q1(min(max(l,1),km))
      endif
   enddo
 end subroutine rmd_fo

! departure of each layer value from the interpolation of its two neighbours (ln p spaced): the 2dz measure
 subroutine rmd_dep(km, lp, t, dep)
   integer, intent(in)  :: km
   real,    intent(in)  :: lp(km), t(km)
   real,    intent(out) :: dep(km)
   integer :: k
   real    :: h0, h1
   dep = 0.
   do k=2,km-1
      h0 = lp(k)   - lp(k-1)
      h1 = lp(k+1) - lp(k)
      dep(k) = t(k) - (h1*t(k-1) + h0*t(k+1))/(h0+h1)
   enddo
 end subroutine rmd_dep

! before the T remap: virtual temperature (as the remap sees it) and Lagrangian edges
 subroutine rmd_pre(is,ie,js,je,isd,ied,jsd,jed,km, pt, pk, peln, delp, akap, hydrostatic, gridstruct, pe)
   integer, intent(in) :: is,ie,js,je,isd,ied,jsd,jed,km
   real,    intent(in) :: pt(isd:ied,jsd:jed,km), delp(isd:ied,jsd:jed,km)
   real,    intent(in) :: pk(is:ie,js:je,km+1), peln(is:ie,km+1,js:je), akap
   real,    intent(in) :: pe(is-1:ie+1,km+1,js-1:je+1)
   real(kind=8) :: a8
   logical, intent(in) :: hydrostatic
   type(fv_grid_type), intent(IN) :: gridstruct
   integer :: i,j,k
   if (.not. rmd_on .or. .not. hydrostatic) return
   call rmd_init(is,ie,js,je,km)
   a8 = real(akap,8)
   do k=1,km
      do j=js,je
         do i=is,ie
            if (rmd_fix >= 3) then
               rmd_Tb(i,j,k) = pt(i,j,k)*real((real(pe(i,k+1,j),8)**a8 - real(pe(i,k,j),8)**a8) / &
                               (a8*(log(real(pe(i,k+1,j),8)) - log(real(pe(i,k,j),8)))))
            else
               rmd_Tb(i,j,k)  = pt(i,j,k)*(pk(i,j,k+1)-pk(i,j,k))/(akap*(peln(i,k+1,j)-peln(i,k,j)))
            endif
            rmd_dp1(i,j,k) = delp(i,j,k)
         enddo
      enddo
   enddo
   if (rmd_have_prev) then
      ! change of the virtual temperature between the previous remap and this one (Lagrangian phase, plus the
      ! conversions and, after a last step, the physics); split by the kind of the previous remap
      do k=1,km
         do j=js,je
            do i=is,ie
               if (rmd_prev_last) then
                  rmd_gapL(i,j,k) = rmd_gapL(i,j,k) + (rmd_Tb(i,j,k) - rmd_Tprev(i,j,k))
                  rmd_gthL(i,j,k) = rmd_gthL(i,j,k) + (pt(i,j,k) - rmd_Thprev(i,j,k))*rmd_pkzprev(i,j,k)
               else
                  rmd_gapN(i,j,k) = rmd_gapN(i,j,k) + (rmd_Tb(i,j,k) - rmd_Tprev(i,j,k))
                  rmd_gthN(i,j,k) = rmd_gthN(i,j,k) + (pt(i,j,k) - rmd_Thprev(i,j,k))*rmd_pkzprev(i,j,k)
               endif
            enddo
         enddo
      enddo
   endif
   do j=js,je
      do k=1,km+1
         do i=is,ie
            rmd_pn1(i,k,j) = peln(i,k,j)
         enddo
      enddo
      do i=is,ie
         rmd_lon(i,j) = real(gridstruct%agrid(i,j,1)*180.d0/pi)
         rmd_lat(i,j) = real(gridstruct%agrid(i,j,2)*180.d0/pi)
      enddo
   enddo
 end subroutine rmd_pre

! after the remap (pt = virtual temperature on the Eulerian layers, peln updated): accumulate the diagnostics
 subroutine rmd_post(is,ie,js,je,isd,ied,jsd,jed,km, pt, peln, delp, hydrostatic, last_step, pkz)
   integer, intent(in) :: is,ie,js,je,isd,ied,jsd,jed,km
   real,    intent(in) :: pt(isd:ied,jsd:jed,km), delp(isd:ied,jsd:jed,km), peln(is:ie,km+1,js:je)
   logical, intent(in) :: hydrostatic, last_step
   real,    intent(in) :: pkz(is:ie,js:je,km)
   integer :: i,j
   real    :: pn1(km+1), pn2(km+1), tb(km), ta(km), tfo(km), lp(km), dep(km), s1, s2, c1, c2
   if (.not. rmd_on .or. .not. hydrostatic) return
   if (.not. allocated(rmd_Tb)) return
   rmd_nc = rmd_nc + 1
   rmd_ncall = rmd_ncall + 1
   do j=js,je
      do i=is,ie
         pn1 = rmd_pn1(i,:,j); pn2 = peln(i,:,j); tb = rmd_Tb(i,j,:); ta = pt(i,j,1:km)
         rmd_dT(i,j,:) = rmd_dT(i,j,:) + (ta - tb)
         call rmd_fo(km, pn1, tb, pn2, tfo)
         rmd_err(i,j,:) = rmd_err(i,j,:) + (ta - tfo)
         lp = 0.5*(pn1(1:km)+pn1(2:km+1)); call rmd_dep(km, lp, tb, dep); rmd_sp0(i,j,:) = rmd_sp0(i,j,:) + dep
         lp = 0.5*(pn2(1:km)+pn2(2:km+1)); call rmd_dep(km, lp, ta, dep); rmd_sp1(i,j,:) = rmd_sp1(i,j,:) + dep
         s1 = sum(rmd_dp1(i,j,:)*tb);                   s2 = sum(delp(i,j,1:km)*ta)
         c1 = sum((pn1(2:km+1)-pn1(1:km))*tb);          c2 = sum((pn2(2:km+1)-pn2(1:km))*ta)
         rmd_cds(i,j) = rmd_cds(i,j) + (s2-s1)/s1
         rmd_cdl(i,j) = rmd_cdl(i,j) + (c2-c1)/c1
         rmd_Tprev(i,j,:) = ta
         rmd_Thprev(i,j,:) = ta/pkz(i,j,:)
         rmd_pkzprev(i,j,:) = pkz(i,j,:)
      enddo
   enddo
   rmd_have_prev = .true.
   rmd_prev_last = last_step
 end subroutine rmd_post

! limiter activity of the T remap of row j (flags were set by scalar_profile)
 subroutine rmd_store_lim(is,ie,js,je,j,km)
   integer, intent(in) :: is,ie,js,je,j,km
   if (.not. rmd_on .or. .not. allocated(rmd_lim)) return
   if (j < js .or. j > je) return
   rmd_lim(is:ie,j,1:km) = rmd_lim(is:ie,j,1:km) + rmd_limcol(is:ie,1:km)
 end subroutine rmd_store_lim

! u (kind=1) or v (kind=2) remap of row j: increment and difference from the first-order remap
 subroutine rmd_wind(kind, j, is, ie, js, je, km, pe1, pe2, qpre, qpost)
   integer, intent(in) :: kind, j, is, ie, js, je, km
   real,    intent(in) :: pe1(:,:), pe2(:,:), qpre(:,:), qpost(:,:)
   integer :: ii, i, n
   real    :: qfo(km)
   if (.not. rmd_on .or. .not. allocated(rmd_dT)) return
   call rmd_dump_cols(kind, j, is, ie, km, pe1, pe2, qpre, qpost)
   if (j < js .or. j > je) return
   n = ie - is + 1
   do ii=1,n
      i = is + ii - 1
      call rmd_fo(km, pe1(ii,1:km+1), qpre(ii,1:km), pe2(ii,1:km+1), qfo)
      if (kind == 1) then
         rmd_du(i,j,:) = rmd_du(i,j,:) + (qpost(ii,1:km) - qpre(ii,1:km))
         rmd_eu(i,j,:) = rmd_eu(i,j,:) + (qpost(ii,1:km) - qfo)
      else
         rmd_dv(i,j,:) = rmd_dv(i,j,:) + (qpost(ii,1:km) - qpre(ii,1:km))
         rmd_ev(i,j,:) = rmd_ev(i,j,:) + (qpost(ii,1:km) - qfo)
      endif
   enddo
 end subroutine rmd_wind

! column dump for the offline remap tests: stream records, one per column
!   int32 kind(0=T in ln p,1=u,2=v in Pa), call, pe, i, j, km;  real32 lon, lat, x1(km+1), x2(km+1), q_before(km), q_after(km)
 subroutine rmd_dump_cols(kind, j, is, ie, km, x1, x2, q1, q2)
   integer, intent(in) :: kind, j, is, ie, km
   real,    intent(in) :: x1(:,:), x2(:,:), q1(:,:), q2(:,:)
   integer :: ii, i, pe_
   real    :: lonv, latv
   character(len=512) :: fn
   if (.not. rmd_on) return
   if (rmd_dump_ncall <= 0 .or. rmd_ncall+1 <= rmd_dump_start .or. rmd_ncall+1 > rmd_dump_start+rmd_dump_ncall) return
   pe_ = mpp_pe()
   if (mod(pe_, rmd_dump_pestride) /= 0) return
   if (mod(j, rmd_dump_ijstride) /= 0) return
   if (.not. rmd_open) then
      write(fn,'(a,"/rmd_dump.",i6.6,".bin")') trim(rmd_dump_dir), pe_
      open(newunit=rmd_unit, file=trim(fn), access='stream', form='unformatted', status='replace')
      rmd_open = .true.
   endif
   do ii=1,ie-is+1
      i = is + ii - 1
      if (mod(i, rmd_dump_ijstride) /= 0) cycle
      lonv = -999.; latv = -999.
      if (allocated(rmd_lat)) then
         if (i>=lbound(rmd_lat,1) .and. i<=ubound(rmd_lat,1) .and. j>=lbound(rmd_lat,2) .and. j<=ubound(rmd_lat,2)) then
            lonv = rmd_lon(i,j); latv = rmd_lat(i,j)
         endif
      endif
      write(rmd_unit) int(kind,4), int(rmd_ncall+1,4), int(pe_,4), int(i,4), int(j,4), int(km,4),   &
                      real(lonv,4), real(latv,4), real(x1(ii,1:km+1),4), real(x2(ii,1:km+1),4),      &
                      real(q1(ii,1:km),4), real(q2(ii,1:km),4)
   enddo
   flush(rmd_unit)
 end subroutine rmd_dump_cols

!>@brief The subroutine 'Lagrangian_to_Eulerian' remaps deformed Lagrangian layers back to the reference Eulerian coordinate.
!>@details It also includes the entry point for calling fast microphysical processes. This is typically calle on the k_split loop.
 subroutine Lagrangian_to_Eulerian(last_step, consv, ps, pe, delp, pkz, pk,   &
                                   mdt, pdt, km, is,ie,js,je, isd,ied,jsd,jed,       &
                      nq, nwat, sphum, q_con, u, v, w, delz, pt, q, hs, r_vir, cp,  &
                      akap, cappa, kord_mt, kord_wz, kord_tr, kord_tm,  peln, te0_2d,        &
                      ng, ua, va, omga, te, ws, fill, out_dt, dtdt,      &
                      ptop, ak, bk, pfull, flagstruct, gridstruct, domain, do_sat_adj, &
                      hydrostatic, hybrid_z, do_omega, adiabatic, do_adiabatic_init, &
                      remap_option, gmao_remap, gmao_top_bc, gmao_bot_bc, mfx, mfy, cx, cy)
  logical, intent(in):: last_step
  real,    intent(in):: mdt                    !< remap time step
  real,    intent(in):: pdt                    !< phys time step
  integer, intent(in):: km
  integer, intent(in):: nq                     !< number of tracers (including h2o)
  integer, intent(in):: nwat
  integer, intent(in):: sphum                  !< index for water vapor (specific humidity)
  integer, intent(in):: ng
  integer, intent(in):: is,ie,isd,ied          !< starting & ending X-Dir index
  integer, intent(in):: js,je,jsd,jed          !< starting & ending Y-Dir index
  integer, intent(in):: kord_mt                !< Mapping order for the vector winds
  integer, intent(in):: kord_wz                !< Mapping order/option for w
  integer, intent(in):: kord_tr(nq)            !< Mapping order for tracers
  integer, intent(in):: kord_tm                !< Mapping order for thermodynamics

  real, intent(in):: consv                  !< factor for TE conservation
  real, intent(in):: r_vir
  real, intent(in):: cp
  real, intent(in):: akap
  real, intent(in):: hs(isd:ied,jsd:jed)  !< surface geopotential
  real(kind=8), intent(inout):: te0_2d(is:ie,js:je)
  real, intent(in):: ws(is:ie,js:je)

  logical, intent(in):: do_sat_adj
  logical, intent(in):: fill                  !< fill negative tracers
  logical, intent(in):: do_omega, adiabatic, do_adiabatic_init
  real, intent(in) :: ptop
  real, intent(in) :: ak(km+1)
  real, intent(in) :: bk(km+1)
  real, intent(in):: pfull(km)
  type(fv_grid_type), intent(IN), target :: gridstruct
  type(fv_flags_type), intent(INOUT) :: flagstruct
  type(domain2d), intent(INOUT) :: domain
  integer :: sflag

! INPUT/OUTPUT
  real, intent(inout):: pk(is:ie,js:je,km+1)          !< pe to the kappa
  real, intent(inout):: q(isd:ied,jsd:jed,km,nq)
  real, intent(inout):: delp(isd:ied,jsd:jed,km)      !< pressure thickness
  real, intent(inout)::  pe(is-1:ie+1,km+1,js-1:je+1) !< pressure at layer edges
  real, intent(inout):: ps(isd:ied,jsd:jed)           !< surface pressure
 
! u-wind will be ghosted one latitude to the north upon exit
  real, intent(inout)::  u(isd:ied  ,jsd:jed+1,km)   !< u-wind (m/s)
  real, intent(inout)::  v(isd:ied+1,jsd:jed  ,km)   !< v-wind (m/s)
  real, intent(inout)::  w(isd:     ,jsd:     ,1:)   !< vertical velocity (m/s)
  real, intent(inout):: pt(isd:ied  ,jsd:jed  ,km)   !< cp*virtual potential temperature
                                                     !< as input; output: temperature
  real, intent(inout), dimension(isd:,jsd:,1:)::delz, q_con, cappa
  logical, intent(in):: hydrostatic
  logical, intent(in):: hybrid_z
  logical, intent(in):: out_dt

  real, intent(inout)::   ua(isd:ied,jsd:jed,km)   !< u-wind (m/s) on physics grid
  real, intent(inout)::   va(isd:ied,jsd:jed,km)   !< v-wind (m/s) on physics grid
  real, intent(inout):: omga(isd:ied,jsd:jed,km)   !< vertical press. velocity (pascal/sec)
  real, intent(inout)::   peln(is:ie,km+1,js:je)   !< log(pe)
  real, intent(inout)::   dtdt(is:ie,js:je,km)
  real, intent(out)::    pkz(is:ie,js:je,km)       !< layer-mean pk for converting t to pt
  real, intent(out)::     te(isd:ied,jsd:jed,km)
! Mass fluxes
  real, optional, intent(inout):: mfx(is:ie+1,js:je  ,km)   ! X-dir Mass Flux
  real, optional, intent(inout):: mfy(is:ie  ,js:je+1,km)   ! Y-dir Mass Flux
! Courant numbers
  real, optional, intent(inout)::  cx(is:ie+1, jsd:jed,km)
  real, optional, intent(inout)::  cy(isd:ied ,js:je+1,km)

  integer, intent(in):: remap_option, gmao_remap
  logical, intent(in):: gmao_top_bc, gmao_bot_bc

! !DESCRIPTION:
!
! !REVISION HISTORY:
! SJL 03.11.04: Initial version for partial remapping
!
!-----------------------------------------------------------------------
  real(kind=8), dimension(is:ie,js:je):: tmp_2D, te_2d, zsum0, zsum1
  real, dimension(is:ie,js:je):: dpln
  real, dimension(is:ie,km,nq):: q3
  real, dimension(is:ie,km)   :: q2, w2, u2
  real, dimension(is:ie+1,km) :: v2
  real, dimension(is:ie,km)   :: dp2, dpe1,dpe2, dpn1,dpn2
  real, dimension(is:ie,km+1) :: pe1, pe2, pk2, pn1, pn2, phis
  real, dimension(is:ie+1,km+1):: pe0, pe3
  real, dimension(is:ie+1,km)  :: dpe0,dpe3 
  real, dimension(is:ie):: gz, cvm
  real(kind=8):: tesum, zsum, dtmp
  real   :: rcp, rg, tmp, tpe, rrg, bkh, k1k, dlnp
  logical:: fast_mp_consv
  integer:: kord(3)
  integer:: ikord_tm = 1
  integer:: ikord_wz = 2
  integer:: ikord_mt = 3
  integer:: i,j,k
  integer:: nt, liq_wat, ice_wat, rainwat, snowwat, cld_amt, graupel, iq, n, kmp, kp, k_next
  logical:: remap_t, remap_pt, remap_te
  integer:: l_fix
  real(kind=8):: a8

! local versions of full pe/dpe arrays
  real, dimension(is-1:ie+1,km+1,js-1:je+1) ::  peO
  real, dimension(is:ie,km,js:je) :: dpe
  real, dimension(is:ie,km,js:je) :: dpeO

  kord(ikord_tm) = kord_tm
  l_fix = rmd_fix
  a8 = real(akap,8)
  kord(ikord_wz) = kord_wz
  kord(ikord_mt) = kord_mt

  remap_t  = .false.
  remap_pt = .false.
  remap_te = .false.
  select case (remap_option)
  case(0)
    remap_t  = .true.
  case(1)
    remap_pt = .true.
  case(2)
    remap_te = .true.
  case default
    print*, ' INVALID REMAP_OPTION '
    stop
  end select

  select case (gmao_remap)
  case(0)
    ! use GFDL schemes
  case(1)
    ! GMAO linear remap
  case(2)
    ! GMAO quadratic remap
  case(3)
    ! GMAO cubic remap
  case default
    print*, ' INVALID GMAO_REMAP'
    stop
  end select

  if (is_master() .and. flagstruct%fv_debug) then
     print*, ''
     select case (remap_option)
     case(0)
     print*, ' REMAPPING  T in logP'
     case(1)
     print*, ' REMAPPING PT in P'
     case(2)
     print*, ' REMAPPING TE in logP'
     end select

     print*, ''
     select case (gmao_remap)
     case(0)
     print*, ' Using GFDL schemes'
     case(1)
     print*, ' Using GMAO linear scheme'
     case(2)
     print*, ' Using GMAO quadratic scheme'
     case(3)
     print*, ' Using GMAO cubic scheme'
     end select

   ! Total eergy conservation
     print*, ''
     print*, ' REMAPPING CONSV:     ', consv
     print*, ' REMAPPING CONSV_MIN: ', consv_min
     print*, ''
  endif

      sflag = NON_BITWISE_EXACT_SUM
      if (flagstruct%exact_sum==0) sflag = NON_BITWISE_EXACT_SUM
      if (flagstruct%exact_sum==1) sflag = BITWISE_EXACT_SUM
      if (flagstruct%exact_sum==2) sflag = BITWISE_EFP_SUM

       k1k = rdgas/cv_air   ! akap / (1.-akap) = rg/Cv=0.4
        rg = rdgas
       rcp = 1./ cp
       rrg = -rdgas/grav

#ifdef MAPL_MODE
       select case(nwat)
       case(1)
        liq_wat = -1
        ice_wat = -1
        rainwat = -1
        snowwat = -1
        graupel = -1
        cld_amt = -1
       case(3)
        liq_wat = 2
        ice_wat = 3
        rainwat = -1
        snowwat = -1
        graupel = -1
        cld_amt = -1
       case(4)
        liq_wat = 2
        ice_wat = 3
        rainwat = -1
        snowwat = -1
        graupel = -1
        cld_amt = 4
       case(6) 
        liq_wat = 2
        ice_wat = 3
        rainwat = 4
        snowwat = 5
        graupel = 6
        cld_amt = -1
       case(7)
        liq_wat = 2
        ice_wat = 3
        rainwat = 4
        snowwat = 5
        graupel = 6
        cld_amt = 7
       end select
       if (.not. flagstruct%lugh_dyn) then
        ! legacy (non-LUGH) cloud-fraction tracer index: nwat=3:4 -> 4, nwat=6:7 -> 7
          if (nwat==3 .or. nwat==4) cld_amt = 4
          if (nwat==6 .or. nwat==7) cld_amt = 7
       endif
#else
       liq_wat = get_tracer_index (MODEL_ATMOS, 'liq_wat')
       ice_wat = get_tracer_index (MODEL_ATMOS, 'ice_wat')
       rainwat = get_tracer_index (MODEL_ATMOS, 'rainwat')
       snowwat = get_tracer_index (MODEL_ATMOS, 'snowwat')
       graupel = get_tracer_index (MODEL_ATMOS, 'graupel')
       cld_amt = get_tracer_index (MODEL_ATMOS, 'cld_amt')
#endif

       if ( do_sat_adj .and. nwat>=6 ) then
            fast_mp_consv = (.not.do_adiabatic_init) .and. consv>consv_min
            do k=1,km
               kmp = k
               if ( pfull(k) > 10.E2 ) exit
            enddo
            call qs_init(kmp)
       endif

      call rmd_pre(is,ie,js,je,isd,ied,jsd,jed,km, pt, pk, peln, delp, akap, hydrostatic, gridstruct, pe)

      call timing_on('Remap_GetT')

      if (remap_t) then
       ! Remap T in logP
! Note: pt at this stage is Theta_v
             if ( hydrostatic ) then
! Transform virtual pt to virtual Temp
!$OMP parallel do default(none) shared(is,ie,js,je,km,pk,akap,peln,pt,pe,l_fix,a8) &
!$OMP                           private(i,j,k)
               do k=1,km
                 do j=js,je
                   do i=is,ie
                      if (l_fix >= 3) then
                         pt(i,j,k) = pt(i,j,k)*real((real(pe(i,k+1,j),8)**a8 - real(pe(i,k,j),8)**a8) / &
                                     (a8*(log(real(pe(i,k+1,j),8)) - log(real(pe(i,k,j),8)))))
                      else
                         pt(i,j,k) = pt(i,j,k)*(pk(i,j,k+1)-pk(i,j,k))/(akap*(peln(i,k+1,j)-peln(i,k,j)))
                      endif
                   enddo
                 enddo
               enddo
             else
! Transform "density pt" to "density temp"
!$OMP parallel do default(none) shared(is,ie,isd,ied,js,je,jsd,jed,km,nwat, &
!$OMP                                  sphum,liq_wat,rainwat,ice_wat,snowwat,graupel,&
!$OMP                                  q,cappa,r_vir,pt,rrg,delp,delz,k1k) & 
!$OMP                           private(i,j,k,gz,cvm)
               do k=1,km
                 do j=js,je
#ifdef MOIST_CAPPA
                  call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                                ice_wat, snowwat, graupel, q, gz, cvm)
                  do i=is,ie
                     cappa(i,j,k) = rdgas / ( rdgas + cvm(i)/(1.+r_vir*q(i,j,k,sphum)) )
                     pt(i,j,k) = pt(i,j,k)*exp(cappa(i,j,k)/(1.-cappa(i,j,k))*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
                  enddo
#else
                  do i=is,ie
                     pt(i,j,k) = pt(i,j,k)*exp(k1k*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
                  enddo
#endif
                 enddo
               enddo
             endif         ! hydro test
      elseif (remap_pt) then
       ! Remap PT in P
       ! pt is already virtual PT
      elseif (remap_te) then
       ! Remap TE in logP
       ! Transform virtual pt to total energy
           if ( hydrostatic ) then
!$OMP parallel do default(none) shared(is,ie,js,je,km,pt,pe,pk,akap,peln,pkz,ptop, &
!$OMP                                  te,gridstruct,u,v,hs) &
!$OMP                           private(i,j,k,phis)
             do j=js,je
               call pkez(km, is, ie, js, je, j, pe, pk, akap, peln, pkz, ptop)
               do i=is,ie
                  phis(i,km+1) = hs(i,j)
               enddo
               do k=km,1,-1
                 do i=is,ie
                    phis(i,k) = phis(i,k+1) + cp_air*pt(i,j,k)*(pk(i,j,k+1)-pk(i,j,k))
                 enddo
              enddo
              do k=1,km+1
                 do i=is,ie
                    phis(i,k) = phis(i,k) * pe(i,k,j)
                 enddo
              enddo
              ! Compute cp*T + KE
               do k=1,km
                  do i=is,ie
                     te(i,j,k) = 0.25*gridstruct%rsin2(i,j)*(u(i,j,k)**2+u(i,j+1,k)**2 +  &
                                                             v(i,j,k)**2+v(i+1,j,k)**2 -  &
                                (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j))  &
                              + cp_air*pt(i,j,k)*pkz(i,j,k) &
                              + (phis(i,k+1)-phis(i,k))/(pe(i,k+1,j)-pe(i,k,j))
                  enddo
               enddo
             enddo
           else
! TE using 3D winds (pt is virtual potential temperature):
!$OMP parallel do default(none) shared(is,ie,isd,ied,js,je,jsd,jed,km,hs,nwat, &
!$OMP                                  sphum,liq_wat,rainwat,ice_wat,snowwat,graupel,&
!$OMP                                  te,q,cappa,r_vir,pt,pe,pkz,rrg,delp,delz,k1k,& 
!$OMP                                  gridstruct,u,v,w) &
!$OMP                           private(i,j,k,phis,gz,cvm)
             do j=js,je
               do i=is,ie
                  phis(i,km+1) = hs(i,j)
               enddo
               do k=km,1,-1
                  do i=is,ie
                     phis(i,k) = phis(i,k+1) - grav*delz(i,j,k)
                  enddo
               enddo
               do k=1,km+1
                  do i=is,ie
                     phis(i,k) = phis(i,k) * pe(i,k,j)
                  enddo
               enddo
               do k=1,km
#ifdef MOIST_CAPPA
                  call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                                ice_wat, snowwat, graupel, q, gz, cvm)
                  do i=is,ie
                     cappa(i,j,k) = rdgas / ( rdgas + cvm(i)/(1.+r_vir*q(i,j,k,sphum)) )
                     pkz(i,j,k) = exp(cappa(i,j,k)/(1.-cappa(i,j,k))*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
                    ! TE = KE + Cv*T_v + PE
                     te(i,j,k) = 0.5*w(i,j,k)**2 + 0.25*gridstruct%rsin2(i,j)*( &
                                     u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                                    (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j)) &
                                  + cvm(i)*pt(i,j,k)*pkz(i,j,k) &
                                  + (phis(i,k+1)-phis(i,k))/(pe(i,k+1,j)-pe(i,k,j))
                  enddo
#else
                  do i=is,ie
                     pkz(i,j,k) = exp(k1k*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
                    ! TE = KE + Cv*T_v + PE
                     te(i,j,k) = 0.5*w(i,j,k)**2 + 0.25*gridstruct%rsin2(i,j)*( &
                                     u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                                    (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j)) &
                                  + cv_air*pt(i,j,k)*pkz(i,j,k) &
                                  + (phis(i,k+1)-phis(i,k))/(pe(i,k+1,j)-pe(i,k,j))
                  enddo
#endif
               enddo
             enddo
           endif ! hydro test
      endif

! Get output edge pressures
      peO(:,1     ,:) = ptop
      peO(:,  km+1,:) = pe(:,km+1,:)
!$OMP parallel do default(none) shared(is,ie,js,je,km,ak,bk,pe,peO) &
!$OMP                          private(i,j)
      do j=js-1,je+1
        do i=is-1,ie+1
           peO(i,2: km  ,j) = ak(2:km) + bk(2:km)*pe(i,km+1,j)
        enddo
      enddo

      call timing_off('Remap_GetT')

      call timing_on('Remap_T')

!$OMP parallel do default(none) shared(is,ie,isd,ied,js,je,jsd,jed,km,kord,ikord_tm,remap_te, &
!$OMP                                  te,pt,pe,peO,ptop,peln,akap,gmao_remap, &
!$OMP                                  gmao_top_bc, gmao_bot_bc)    &
!$OMP                          private(i,j,k,pn1,pn2,dpn1,dpn2,q2)
  do 1000 j=js,je

      if ( gmao_remap > 0 ) then
         if (remap_te) then
           call map1_gmao (km,  pe (is:ie,1:km+1,j),  te,       &
                           km,  peO(is:ie,1:km+1,j),  te,       &
                           is, ie, j, isd, ied, jsd, jed, akap, gmao_remap, P_MAP=1, conserv=.true.)
         else
           call map1_gmao (km,  pe (is:ie,1:km+1,j),  pt,       &
                           km,  peO(is:ie,1:km+1,j),  pt,       &
                           is, ie, j, isd, ied, jsd, jed, akap, gmao_remap, P_MAP=1, conserv=.false.)
         endif
      else
         pn1(is:ie,1:km+1) = peln(is:ie,1:km+1,j)
         pn2(is:ie,1     ) = peln(is:ie,1     ,j)
         pn2(is:ie,  km+1) = peln(is:ie,  km+1,j)
         do i=is,ie
            pn2(i,2: km  ) = log(peO(i,2:km,j))
         enddo
         dpn1(is:ie,1:km) = pn1(is:ie,2:km+1)-pn1(is:ie,1:km)
         dpn2(is:ie,1:km) = pn2(is:ie,2:km+1)-pn2(is:ie,1:km)  
         if (remap_te) then
           call map_scalar(km,  pn1,  te,       &
                           km,  pn2,  q2,       &
                           dpn1, dpn2,          &
                           is, ie, j, isd, ied, jsd, jed, 1, kord(ikord_tm), &
                           optional_top=gmao_top_bc, optional_bot=gmao_bot_bc)
           call rmd_store_lim(is,ie,js,je,j,km)
           te(is:ie,j,:) = q2
         else
           call map_scalar(km,  pn1,  pt,       &
                           km,  pn2,  q2,       &
                           dpn1, dpn2,          &
                           is, ie, j, isd, ied, jsd, jed, 1, kord(ikord_tm), q_min=t_min, &
                           optional_top=gmao_top_bc, optional_bot=gmao_bot_bc)
           call rmd_store_lim(is,ie,js,je,j,km)
           call rmd_dump_cols(0, j, is, ie, km, pn1(is:ie,1:km+1), pn2(is:ie,1:km+1), pt(is:ie,j,1:km), q2)
           pt(is:ie,j,:) = q2
         endif
      endif

1000  continue             

      call timing_off('Remap_T')  


      call timing_on('Remap_Q')
!----------------
! Map constituents
!----------------
!$OMP parallel do default(none) shared(nq,is,ie,js,je,km,q,kord_tr, &
!$OMP                                  pe,ptop,ak,bk,isd,ied,jsd,jed,fill) &
!$OMP                          private(j,pe1,pe2,dp2)
      do 1001 j=js,je
         do k=1,km+1
            do i=is,ie
               pe1(i,k) = pe(i,k,j)
            enddo
         enddo
         do i=is,ie
            pe2(i,   1) = ptop
            pe2(i,km+1) = pe(i,km+1,j)
         enddo
         do k=2,km
            do i=is,ie
               pe2(i,k) = ak(k) + bk(k)*pe(i,km+1,j)
            enddo
         enddo
         do k=1,km
            do i=is,ie
               dp2(i,k) = pe2(i,k+1) - pe2(i,k)
            enddo
         enddo
         call mapn_tracer(nq, km, pe1, pe2, q, dp2, kord_tr, j,     &
                          is, ie, isd, ied, jsd, jed, 0., fill)
1001  continue
      call timing_off('Remap_Q')


!$OMP parallel do default(none) shared(is,ie,js,je,km,pe,peO,dpe,dpeO) &
!$OMP                          private(i,j,k)
      do j=js,je
        do k=1,km
          do i=is,ie
            dpe (i,k,j) = pe (i,k+1,j) - pe (i,k,j)
            dpeO(i,k,j) = peO(i,k+1,j) - peO(i,k,j)
          enddo
        enddo
      enddo

!----------------
! Map NH W & DZ
!----------------
   if ( .not. hydrostatic ) then

      call timing_on('Remap_NH')           

! Remap delz for hybrid sigma-p coordinate
!$OMP parallel do default(none) shared(is,ie,isd,ied,js,je,jsd,jed,km,kord,ikord_wz, &
!$OMP                                  delz,w,pe,peO,dpe,dpeO,ws) &
!$OMP                          private(i,j,k,q2,w2,gz)
      do 1002 j=js,je
        do k=1,km
           do i=is,ie
              delz(i,j,k) = -delz(i,j,k) / dpe (i,k,j) ! ="specific volume"/grav
           enddo
        enddo
        call map_scalar(km,  pe (is:ie,1:km+1,j),   delz,             &
                        km,  peO(is:ie,1:km+1,j),   q2,               &
                            dpe (is:ie,1:km  ,j),                     &
                            dpeO(is:ie,1:km  ,j),                     &
                        is, ie, j, isd, ied, jsd, jed, 1, kord(ikord_wz))
        do k=1,km
           do i=is,ie
              delz(i,j,k) = -q2(i,k)*dpeO(i,k,j)
           enddo
        enddo

! Remap vertical wind:
        call map_scalar(km,  pe (is:ie,1:km+1,j),   w,                &
                        km,  peO(is:ie,1:km+1,j),   w2,               &
                            dpe (is:ie,1:km  ,j),                     &
                            dpeO(is:ie,1:km  ,j),                     &
                        is, ie, j, isd, ied, jsd, jed, -2, kord(ikord_wz), q_bot=ws(is,j))
         !Fix excessive w - momentum conserving --- sjl
         if ( w_limiter ) then
            do k=1, km-1
               do i=is,ie
                  if ( w2(i,k) > w_max ) then
                     gz(i) = (w2(i,k)-w_max) * dpeO(i,k,j)
                     w2(i,k  ) = w_max
                     w2(i,k+1) = w2(i,k+1) + gz(i)/dpeO(i,k+1,j)
                     !print*, ' W_LIMITER down: ', i,j,k, w2(i,k:k+1), w(i,j,k:k+1)
                  elseif ( w2(i,k) < w_min ) then
                     gz(i) = (w2(i,k)-w_min) * dpeO(i,k,j)
                     w2(i,k  ) = w_min
                     w2(i,k+1) = w2(i,k+1) + gz(i)/dpeO(i,k+1,j)
                     !print*, ' W_LIMITER down: ', i,j,k, w2(i,k:k+1), w(i,j,k:k+1)
                  endif
               enddo
            enddo
            do k=km, 2, -1
               do i=is,ie
                  if ( w2(i,k) > w_max ) then
                     gz(i) = (w2(i,k)-w_max) * dpeO(i,k,j)
                     w2(i,k  ) = w_max
                     w2(i,k-1) = w2(i,k-1) + gz(i)/dpeO(i,k-1,j)
                     !print*, ' W_LIMITER up: ', i,j,k, w2(i,k-1:k), w(i,j,k-1:k)
                  elseif ( w2(i,k) < w_min ) then
                     gz(i) = (w2(i,k)-w_min) * dpeO(i,k,j)
                     w2(i,k  ) = w_min
                     w2(i,k-1) = w2(i,k-1) + gz(i)/dpeO(i,k-1,j)
                     !print*, ' W_LIMITER up: ', i,j,k, w2(i,k-1:k), w(i,j,k-1:k)
                  endif
               enddo
            enddo
            do i=is,ie
               if (w2(i,1) > w_max*2. ) then
                  w2(i,1) = w_max*2 ! sink out of the top of the domain
                  !print*, ' W_LIMITER top limited: ', i,j,1, w2(i,1), w(i,j,1)
               elseif (w2(i,1) < w_min*2. ) then
                  w2(i,1) = w_min*2.
                  !print*, ' W_LIMITER top limited: ', i,j,1, w2(i,1), w(i,j,1)
               endif
            enddo
         endif
        ! fill new W
         w(is:ie,j,:) = w2
1002  continue

      call timing_off('Remap_NH')          

    endif

      call timing_on('Remap_UV')

!$OMP parallel do default(none) shared(is,ie,isd,ied,js,je,jsd,jed,km,pe,ptop,kord,ikord_mt, &
!$OMP                                  u,v,cx,cy,mfx,mfy,ak,bk) &
!$OMP                          private(i,j,k,u2,v2,pe1,pe2,dpe1,dpe2,pe0,pe3,dpe0,dpe3,bkh)
      do 1003 j=js,je+1

!------
! map u
!------
      do i=is,ie
         pe1(i,1) = ptop
      enddo
      do k=2,km+1
         do i=is,ie
            pe1(i,k) = 0.5*(pe(i,k,j-1)+pe(i,k,j))
         enddo
      enddo

      do k=1,km+1
         bkh = 0.5*bk(k)
         do i=is,ie
            pe2(i,k) = ak(k) + bkh*(pe(i,km+1,j-1)+pe(i,km+1,j))
         enddo
      enddo

      do k=1,km
         do i=is,ie
            dpe1(i,k) = pe1(i,k+1) - pe1(i,k)
            dpe2(i,k) = pe2(i,k+1) - pe2(i,k)
         enddo
      enddo

      call map_scalar(km, pe1,   u,         &
                      km, pe2,  u2,         &
                      dpe1, dpe2,           &
                      is, ie, j, isd, ied, jsd, jed+1, -1, kord(ikord_mt))
      call rmd_wind(1, j, is, ie, js, je, km, pe1(is:ie,1:km+1), pe2(is:ie,1:km+1), u(is:ie,j,1:km), u2(is:ie,1:km))
      u(is:ie,j,:) = u2
      if (present(mfy)) then
         call map_scalar(km, pe1, mfy,      &
                         km, pe2,  u2,      &
                         dpe1, dpe2,        &
                         is, ie, j, is, ie, js, je+1, -1, kord(ikord_mt))
         mfy(is:ie,j,:) = u2
      endif
      if (present(cy)) then
         call map_scalar(km, pe1, cy,       &
                         km, pe2, u2,       &
                         dpe1, dpe2,        &
                         is, ie, j, isd, ied, js, je+1, -1, kord(ikord_mt))
         cy(is:ie,j,:) = u2
      endif

!------
! map v
!------
    if (j < je+1) then
      do i=is,ie+1
         pe0(i,1) = 0.5*(pe(i-1,1,j)+pe(i,1,j))
      enddo
      do k=2,km+1
         do i=is,ie+1
            pe0(i,k) = 0.5*(pe(i-1,k,j)+pe(i,k,j))
         enddo
      enddo

      do k=1,km+1
         bkh = 0.5*bk(k)
         do i=is,ie+1
            pe3(i,k) = ak(k) + bkh*(pe(i-1,km+1,j)+pe(i,km+1,j))
         enddo
      enddo

      do k=1,km
         do i=is,ie+1
            dpe0(i,k) = pe0(i,k+1) - pe0(i,k)
            dpe3(i,k) = pe3(i,k+1) - pe3(i,k)
         enddo
      enddo

      call map_scalar(km, pe0,  v,               &
                      km, pe3, v2,               &
                      dpe0, dpe3, is, ie+1,      &
                      j, isd, ied+1, jsd, jed, -1, kord(ikord_mt))
      call rmd_wind(2, j, is, ie, js, je, km, pe0(is:ie,1:km+1), pe3(is:ie,1:km+1), v(is:ie,j,1:km), v2(is:ie,1:km))
      v(is:ie+1,j,:) = v2
      if (present(mfx)) then
         call map_scalar(km, pe0, mfx,           &
                         km, pe3,  v2,           &
                         dpe0, dpe3, is, ie+1,   &
                         j, is, ie+1, js, je, -1, kord(ikord_mt))
         mfx(is:ie+1,j,:) = v2
      endif
      if (present(cx)) then
         call map_scalar(km, pe0, cx,            &
                         km, pe3, v2,            &
                         dpe0, dpe3, is, ie+1,   &
                         j, is, ie+1, jsd, jed, -1, kord(ikord_mt))
         cx(is:ie+1,j,:) = v2
      endif
    endif ! (j < je+1)

1003  continue

      call timing_off('Remap_UV')

! Update pressure variables and get new pkz, T_v, and omega

      call timing_on('Remap_PressureVars')

!$OMP parallel do default(none) shared(is,ie,js,je,km,pe,ptop,remap_t, &
!$OMP                                  remap_pt,remap_te,mfy,mfx,cx,cy,hydrostatic, &
!$OMP                                  pt,pk,rg,peln,q,nwat,liq_wat,rainwat,ice_wat,snowwat,    &
!$OMP                                  graupel,sphum,cappa,r_vir,rcp,cp,k1k,delp, &
!$OMP                                  delz,akap,pkz,te,u,v,gridstruct, &
!$OMP                                  ak,bk,nq,isd,ied,jsd,jed,fill, &
!$OMP                                  hs,w,ws,do_omega,omga,rrg,l_fix,a8)    &
!$OMP                          private(gz,cvm,kp,k_next,bkh,dpe2,   &
!$OMP                                  pe2,pe3,pk2,pn2,phis,tpe,dlnp,tmp)
  do 2000 j=js,je

!----------
! Update pe
!----------
     do i=is,ie
        pe2(i,   1) = ptop
        pe2(i,km+1) = pe(i,km+1,j)
     enddo
     do k=2,km
        do i=is,ie
           pe2(i,k) = ak(k) + bk(k)*pe(i,km+1,j)
        enddo
     enddo
     do k=1,km+1
        do i=is,ie
           pe(i,k,j) = pe2(i,k)
        enddo
     enddo

!-----------------
! Update logP & pk
!-----------------
   do i=is,ie
      pn2(i,   1) = peln(i,   1,j)
      pn2(i,km+1) = peln(i,km+1,j)
      pk2(i,   1) = pk(i,j,   1)
      pk2(i,km+1) = pk(i,j,km+1)
   enddo
   do k=2,km
      do i=is,ie
         if (l_fix == 1 .or. l_fix == 2) then
            pn2(i,k) = real(log(real(pe2(i,k),8)))
         else
            pn2(i,k) = log(pe2(i,k))
         endif
         pk2(i,k) = exp(akap*pn2(i,k))
      enddo
   enddo
   do k=1,km+1
      do i=is,ie
         peln(i,k,j) =  pn2(i,k)
         pk(i,j,k) = pk2(i,k)
      enddo
   enddo

!------------
! update delp
!------------
   do k=1,km
      do i=is,ie
         delp(i,j,k) = pe2(i,k+1) - pe2(i,k)
      enddo
   enddo

!---------------------
! Compute pkz and T_v
!---------------------
   if ( hydrostatic ) then
      do k=1,km
         do i=is,ie
            if (l_fix >= 3) then
               pkz(i,j,k) = real((real(pe2(i,k+1),8)**a8 - real(pe2(i,k),8)**a8) / &
                            (a8*(log(real(pe2(i,k+1),8)) - log(real(pe2(i,k),8)))))
            else
               pkz(i,j,k) = (pk(i,j,k+1)-pk(i,j,k))/(akap*(peln(i,k+1,j)-peln(i,k,j)))
            endif
         enddo
      enddo
      if (.not.remap_t) then
         if (remap_te) then
           ! Get updated T_v (store in pt)
            do i=is,ie
              gz(i) = hs(i,j)
            enddo
            do k=km,1,-1
               do i=is,ie
                  tpe = te(i,j,k) - gz(i) - 0.25*gridstruct%rsin2(i,j)*(    &
                        u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                       (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j) )
                  dlnp = rg*(peln(i,k+1,j) - peln(i,k,j))
                  tmp = tpe / (cp - pe(i,k,j)*dlnp/delp(i,j,k))
                  pt(i,j,k) = tmp
                  gz(i) = gz(i) + dlnp*tmp
               enddo
            enddo           ! end k-loop
         else
           ! Make pt T_v
            do k=1,km
               do i=is,ie
                  pt(i,j,k) = pt(i,j,k)*pkz(i,j,k)
               enddo
            enddo
         endif
      endif
   else
      if (remap_te) then
! Invert TE using 3D winds to get pt (virtual temperature) and pkz:
               do i=is,ie
                  phis(i,km+1) = hs(i,j)
               enddo
               do k=km,1,-1
                  do i=is,ie
                     phis(i,k) = phis(i,k+1) - grav*delz(i,j,k)
                  enddo
               enddo
               do k=1,km+1
                  do i=is,ie
                     phis(i,k) = phis(i,k) * pe(i,k,j)
                  enddo
               enddo
               do k=1,km
#ifdef MOIST_CAPPA
                  call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                                ice_wat, snowwat, graupel, q, gz, cvm)
                  do i=is,ie
                     tpe = te(i,j,k) - &
                                   ( 0.5*w(i,j,k)**2 + 0.25*gridstruct%rsin2(i,j)*( &
                                     u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                                    (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j)) &
                                  + (phis(i,k+1)-phis(i,k))/(pe(i,k+1,j)-pe(i,k,j)) )
                     pt(i,j,k) = tpe/cvm(i)
                     cappa(i,j,k) = rdgas / ( rdgas + cvm(i)/(1.+r_vir*q(i,j,k,sphum)) )
                     pkz(i,j,k) = exp(cappa(i,j,k)*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
                  enddo
#else
                  do i=is,ie
                     tpe = te(i,j,k) - &
                                   ( 0.5*(phis(i,k)+phis(i,k+1) + w(i,j,k)**2 + 0.5*gridstruct%rsin2(i,j)*( &
                                     u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                                    (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j))) )
                     pt(i,j,k) = tpe/cv_air
                     pkz(i,j,k) = exp(akap*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
                  enddo
#endif
               enddo
      endif
      if (remap_t) then
! Note: pt at this stage is T_v or T_m
         do k=1,km
#ifdef MOIST_CAPPA
            call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                          ice_wat, snowwat, graupel, q, gz, cvm)
            do i=is,ie
               cappa(i,j,k) = rdgas / ( rdgas + cvm(i)/(1.+r_vir*q(i,j,k,sphum)) )
               pkz(i,j,k) = exp(cappa(i,j,k)*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
            enddo
#else
         do i=is,ie
            pkz(i,j,k) = exp(akap*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
         enddo
#endif
         enddo
      endif
      if (remap_pt) then
! Note: pt at this stage is Theta_v
         do k=1,km
            do i=is,ie
               pkz(i,j,k) = exp( k1k*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)) )
              ! Make pt T_v
                pt(i,j,k) = pt(i,j,k)*pkz(i,j,k)
             enddo
         enddo
      endif
   endif

! Interpolate omega/pe3 (defined at peln) to remapped cell center (dpe2)
   if ( do_omega ) then
! Copy omega field to pe3
   do i=is,ie
      pe3(i,1) = 0.
   enddo
   do k=2,km+1
      do i=is,ie
         pe3(i,k) = omga(i,j,k-1)
      enddo
   enddo
   do k=1,km
      do i=is,ie
         dpe2(i,k) = 0.5*(peln(i,k,j) + peln(i,k+1,j))
      enddo
   enddo
   do i=is,ie
       k_next = 1
       do n=1,km
          kp = k_next
          do k=kp,km
             if( dpe2(i,n) <= peln(i,k+1,j) .and. dpe2(i,n) >= peln(i,k,j) ) then
                 omga(i,j,n) = pe3(i,k)  +  (pe3(i,k+1) - pe3(i,k)) *    &
                       (dpe2(i,n)-peln(i,k,j)) / (peln(i,k+1,j)-peln(i,k,j) )
                 k_next = k
                 exit
             endif
          enddo
       enddo
   enddo
   endif     ! end do_omega

2000  continue

      call timing_off('Remap_PressureVars')

      call rmd_post(is,ie,js,je,isd,ied,jsd,jed,km, pt, peln, delp, hydrostatic, last_step, pkz)

! Do total energy conservation and fast saturation adjustment as requested
! and fill new PT (Theta_V) for next k_split step or export dry T

      call timing_on('Remap_TotalEnergyConsv')

!$OMP parallel default(none) shared(is,ie,js,je,km,kmp,ptop,u,v,pe,isd,ied,jsd,jed, &
!$OMP                               remap_t,remap_pt,remap_te, tmp_2D, &
!$OMP                               te_2d,te,delp,hydrostatic,hs,rg,pt,peln, adiabatic, &
!$OMP                               cp,delz,nwat,rainwat,liq_wat,ice_wat,snowwat,       &
!$OMP                               graupel,q_con,r_vir,sphum,w,pk,pkz,last_step,consv, &
!$OMP                               do_adiabatic_init,zsum1,zsum0,te0_2d,domain,        &
!$OMP                               ng,sflag,gridstruct,E_Flux,pdt,dtmp,q,              &
!$OMP                               mdt,cld_amt,cappa,dtdt,out_dt,rrg,akap,do_sat_adj,  &
!$OMP                               fast_mp_consv) &
!$OMP                       private(pe0,pe1,pe2,pe3,cvm,gz,phis,tesum,zsum,dpln,dlnp,tmp)

dtmp = 0.
if( last_step .and. (.not.do_adiabatic_init)  ) then

  if ( consv > consv_min ) then

!$OMP do
    do j=js,je
       if ( hydrostatic ) then
            do i=is,ie
               gz(i) = hs(i,j)
               do k=1,km
                  gz(i) = gz(i) + rg*pt(i,j,k)*(peln(i,k+1,j)-peln(i,k,j))
               enddo
            enddo
            do i=is,ie
               te_2d(i,j) = pe(i,km+1,j)*hs(i,j) - pe(i,1,j)*gz(i)
            enddo
            do k=1,km
            do i=is,ie
               te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*(cp*pt(i,j,k) +   &
                            0.25*gridstruct%rsin2(i,j)*(u(i,j,k)**2+u(i,j+1,k)**2 +  &
                                                        v(i,j,k)**2+v(i+1,j,k)**2 -  &
                           (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j)))
            enddo
            enddo
       else
! TE using 3D winds (pt is virtual temperature):
           do i=is,ie
              te_2d(i,j) = 0.
              phis(i,km+1) = hs(i,j)
           enddo
           do k=km,1,-1
              do i=is,ie
                 phis(i,k) = phis(i,k+1) - grav*delz(i,j,k)
              enddo
           enddo
           do k=1,km
#ifdef MOIST_CAPPA
              call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                            ice_wat, snowwat, graupel, q, gz, cvm)
              do i=is,ie
              te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*(cvm(i)*pt(i,j,k) + &
                              0.5*(phis(i,k)+phis(i,k+1) + w(i,j,k)**2 + 0.5*gridstruct%rsin2(i,j)*( &
                              u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                             (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j))))
              enddo
#else
              do i=is,ie
                 te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*(cv_air*pt(i,j,k) + &
                                 0.5*(phis(i,k)+phis(i,k+1) + w(i,j,k)**2 + 0.5*gridstruct%rsin2(i,j)*( &
                                 u(i,j,k)**2+u(i,j+1,k)**2 + v(i,j,k)**2+v(i+1,j,k)**2 -  &
                                (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*gridstruct%cosa_s(i,j))))
              enddo
#endif
           enddo   ! k-loop
       endif  ! end non-hydro

       do i=is,ie
          te_2d(i,j) = te0_2d(i,j) - te_2d(i,j)
          zsum1(i,j) = pkz(i,j,1)*delp(i,j,1)
       enddo
       do k=2,km
          do i=is,ie
             zsum1(i,j) = zsum1(i,j) + pkz(i,j,k)*delp(i,j,k)
          enddo
       enddo
       if ( hydrostatic ) then
          do i=is,ie
             zsum0(i,j) = ptop*(pk(i,j,1)-pk(i,j,km+1)) + zsum1(i,j)
          enddo
       endif

    enddo   ! j-loop

!$OMP single
      tmp_2D = te_2d*gridstruct%area_64(is:ie,js:je)
      tesum = mpp_global_sum(domain, tmp_2D, flags=sflag)
      E_Flux = DBLE(consv)*tesum / DBLE(grav*pdt*4.*pi*radius**2)    ! unit: W/m**2
                                                           ! Note pdt is "phys" time step
      if ( hydrostatic ) then
           tmp_2D = zsum0*gridstruct%area_64(is:ie,js:je)
           zsum = mpp_global_sum(domain, tmp_2D, flags=sflag)
           dtmp = tesum / DBLE(cp*zsum)
      else
           tmp_2D = zsum1*gridstruct%area_64(is:ie,js:je)
           zsum = mpp_global_sum(domain, tmp_2D, flags=sflag)
           dtmp = tesum / DBLE(cv_air*zsum)
      endif
!$OMP end single

  elseif ( consv < -consv_min ) then

!$OMP do
      do j=js,je
         do i=is,ie
            zsum1(i,j) = pkz(i,j,1)*delp(i,j,1)
         enddo
         do k=2,km
            do i=is,ie
               zsum1(i,j) = zsum1(i,j) + pkz(i,j,k)*delp(i,j,k)
            enddo
         enddo
         if ( hydrostatic ) then
            do i=is,ie
               zsum0(i,j) = ptop*(pk(i,j,1)-pk(i,j,km+1)) + zsum1(i,j)
            enddo
         endif
      enddo

      E_Flux = consv
!$OMP single
      if ( hydrostatic ) then
           tmp_2D = zsum0*gridstruct%area_64(is:ie,js:je)
           zsum = mpp_global_sum(domain, tmp_2D, flags=sflag)
           dtmp = E_Flux*(grav*pdt*4.*pi*radius**2) / (cp*zsum)
      else
           tmp_2D = zsum1*gridstruct%area_64(is:ie,js:je) 
           zsum = mpp_global_sum(domain, tmp_2D, flags=sflag)
           dtmp = E_Flux*(grav*pdt*4.*pi*radius**2) / (cv_air*zsum)
      endif
!$OMP end single
  endif        ! end consv check
endif        ! end last_step check

! Note: pt at this stage is T_v
  if ( do_sat_adj .and. nwat>=6 ) then
                                           call timing_on('sat_adj2')
!$OMP do
           do k=kmp,km
              do j=js,je
                 do i=is,ie
                    dpln(i,j) = peln(i,k+1,j) - peln(i,k,j)
                 enddo
              enddo
              if (cld_amt > 0) then
                 call fv_sat_adj(abs(mdt), r_vir, is, ie, js, je, ng, hydrostatic, fast_mp_consv, &
                                te(isd,jsd,k), q(isd,jsd,k,sphum), q(isd,jsd,k,liq_wat),   &
                                q(isd,jsd,k,ice_wat), q(isd,jsd,k,rainwat),    &
                                q(isd,jsd,k,snowwat), q(isd,jsd,k,graupel),    &
                                hs ,dpln, delz(isd:,jsd:,k), pt(isd,jsd,k), delp(isd,jsd,k), &
                                cappa(isd:,jsd:,k), gridstruct%area_64, dtdt(is:,js:,k), out_dt, &
                                last_step, q(isd,jsd,k,cld_amt))
              else
                 call fv_sat_adj(abs(mdt), r_vir, is, ie, js, je, ng, hydrostatic, fast_mp_consv, &
                                te(isd,jsd,k), q(isd,jsd,k,sphum), q(isd,jsd,k,liq_wat),   &
                                q(isd,jsd,k,ice_wat), q(isd,jsd,k,rainwat),    &
                                q(isd,jsd,k,snowwat), q(isd,jsd,k,graupel),    &
                                hs ,dpln, delz(isd:,jsd:,k), pt(isd,jsd,k), delp(isd,jsd,k), &
                                cappa(isd:,jsd:,k), gridstruct%area_64, dtdt(is:,js:,k), out_dt, & 
                                last_step)
              endif
              if ( .not. hydrostatic  ) then
                 do j=js,je
                    do i=is,ie
#ifdef MOIST_CAPPA
                       pkz(i,j,k) = exp(cappa(i,j,k)*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
#else
                       pkz(i,j,k) = exp(akap*log(rrg*delp(i,j,k)/delz(i,j,k)*pt(i,j,k)))
#endif
                    enddo
                 enddo
              endif
           enddo    ! OpenMP k-loop

           if ( fast_mp_consv ) then
!$OMP do
                do j=js,je
                   do i=is,ie
                      do k=kmp,km
                         te0_2d(i,j) = te0_2d(i,j) + te(i,j,k)
                      enddo
                   enddo
                enddo
           endif
                                           call timing_off('sat_adj2')
  endif   ! do_sat_adj


  if ( last_step .and. (.not. adiabatic) ) then
       ! Output temperature if last_step
       if ( .not. hydrostatic  ) then
!$OMP do
        do k=1,km
           do j=js,je
#ifdef USE_COND
              call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                            ice_wat, snowwat, graupel, q, gz, cvm)
              do i=is,ie
                 pt(i,j,k) = (pt(i,j,k)+dtmp*pkz(i,j,k)) / ((1.+r_vir*q(i,j,k,sphum))*(1.-gz(i)))
              enddo
#else
              do i=is,ie
                 pt(i,j,k) = (pt(i,j,k)+dtmp*pkz(i,j,k)) / (1.+r_vir*q(i,j,k,sphum))
              enddo
#endif
           enddo   ! j-loop
        enddo  ! k-loop
#ifdef USE_COND
! Fill condensate output
!$OMP do
        do k=1,km
           do j=js,je
              do i=is,ie
                                  q_con(i,j,k) = 0.0
                 if (liq_wat > 0) q_con(i,j,k) = q_con(i,j,k) + q(i,j,k,liq_wat)
                 if (ice_wat > 0) q_con(i,j,k) = q_con(i,j,k) + q(i,j,k,ice_wat)
                 if (rainwat > 0) q_con(i,j,k) = q_con(i,j,k) + q(i,j,k,rainwat)
                 if (snowwat > 0) q_con(i,j,k) = q_con(i,j,k) + q(i,j,k,snowwat)
                 if (graupel > 0) q_con(i,j,k) = q_con(i,j,k) + q(i,j,k,graupel)
              enddo
           enddo   ! j-loop
        enddo  ! k-loop
#endif
       else
!$OMP do
        do k=1,km
           do j=js,je
                 do i=is,ie
                    pt(i,j,k) = (pt(i,j,k)+dtmp*pkz(i,j,k)) / (1.+r_vir*q(i,j,k,sphum))
                 enddo
           enddo   ! j-loop
        enddo  ! k-loop
       endif

    elseif ( last_step .and. adiabatic ) then

!$OMP do
        do k=1,km                          
           do j=js,je
                 do i=is,ie
                    pt(i,j,k) = (pt(i,j,k)+dtmp*pkz(i,j,k))
                 enddo
           enddo   ! j-loop
        enddo  ! k-loop

    else

     ! Top of the loop expects PT to be Theta_V
!$OMP do
       do k=1,km
          do j=js,je
             do i=is,ie
                pt(i,j,k) = pt(i,j,k)/pkz(i,j,k)
             enddo
          enddo
       enddo

    endif
!$OMP end parallel

      call timing_off('Remap_TotalEnergyConsv')

 end subroutine Lagrangian_to_Eulerian

!>@brief The subroutine 'compute_total_energy' performs the FV3-consistent computation of the global total energy.
!>@details It includes the potential, internal (latent and sensible heat), kinetic terms.
 subroutine compute_total_energy(is, ie, js, je, isd, ied, jsd, jed, km,       &
                                 u, v, w, delz, pt, delp, q, qc, pe, peln, hs, &
                                 rsin2_l, cosa_s_l, &
                                 r_vir,  cp, rg, hlv, te_2d, ua, va, teq, &
                                 moist_phys, nwat, sphum, liq_wat, rainwat, ice_wat, snowwat, graupel, hydrostatic, id_te)
!------------------------------------------------------
! Compute vertically integrated total energy per column
!------------------------------------------------------
! !INPUT PARAMETERS:
   integer,  intent(in):: km, is, ie, js, je, isd, ied, jsd, jed, id_te
   integer,  intent(in):: sphum, liq_wat, ice_wat, rainwat, snowwat, graupel, nwat
   real, intent(inout), dimension(isd:ied,jsd:jed,km):: ua, va
   real, intent(in), dimension(isd:ied,jsd:jed,km):: pt, delp
   real, intent(in), dimension(isd:ied,jsd:jed,km,*):: q
   real, intent(in), dimension(isd:ied,jsd:jed,km):: qc
   real, intent(inout)::  u(isd:ied,  jsd:jed+1,km)
   real, intent(inout)::  v(isd:ied+1,jsd:jed,  km)
   real, intent(in)::  w(isd:,jsd:,1:)   !< vertical velocity (m/s)
   real, intent(in):: delz(isd:,jsd:,1:)
   real, intent(in):: hs(isd:ied,jsd:jed)  !< surface geopotential
   real, intent(in)::   pe(is-1:ie+1,km+1,js-1:je+1) !< pressure at layer edges
   real, intent(in):: peln(is:ie,km+1,js:je)  !< log(pe)
   real, intent(in):: cp, rg, r_vir, hlv
   real, intent(in) :: rsin2_l(isd:ied, jsd:jed)
   real, intent(in) :: cosa_s_l(isd:ied, jsd:jed)
   logical, intent(in):: moist_phys, hydrostatic
!! Output:
   real(kind=8), intent(out):: te_2d(is:ie,js:je)   !< vertically integrated TE
   real, intent(out)::   teq(is:ie,js:je)   !< Moist TE
!! Local
   real, dimension(is:ie,km):: tv
   real  phiz(is:ie,km+1)
   real  cvm(is:ie), qd(is:ie)
   integer i, j, k

!----------------------
! Output lat-lon winds:
!----------------------
!  call cubed_to_latlon(u, v, ua, va, dx, dy, rdxa, rdya, km, flagstruct%c2l_ord)

!$OMP parallel do default(none) shared(is,ie,js,je,isd,ied,jsd,jed,km,hydrostatic,hs,pt,qc,rg,peln,te_2d, &
!$OMP                                  pe,delp,cp,rsin2_l,u,v,cosa_s_l,delz,moist_phys,w, &
!$OMP                                  q,nwat,liq_wat,rainwat,ice_wat,snowwat,graupel,sphum)   &
!$OMP                          private(phiz, tv, cvm, qd)
  do j=js,je

     if ( hydrostatic ) then

        do i=is,ie
           phiz(i,km+1) = hs(i,j)
        enddo
        do k=km,1,-1
           do i=is,ie
                tv(i,k) = pt(i,j,k)*(1.+qc(i,j,k))
              phiz(i,k) = phiz(i,k+1) + rg*tv(i,k)*(peln(i,k+1,j)-peln(i,k,j))
           enddo
        enddo

        do i=is,ie
           te_2d(i,j) = pe(i,km+1,j)*phiz(i,km+1) - pe(i,1,j)*phiz(i,1)
        enddo

        do k=1,km
           do i=is,ie
              te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*(cp*tv(i,k) +            &
                           0.25*rsin2_l(i,j)*(u(i,j,k)**2+u(i,j+1,k)**2 +      &
                                            v(i,j,k)**2+v(i+1,j,k)**2 -      &
                       (u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*cosa_s_l(i,j)))
           enddo
        enddo

     else
!-----------------
! Non-hydrostatic:
!-----------------
     do i=is,ie
        phiz(i,km+1) = hs(i,j)
        do k=km,1,-1
           phiz(i,k) = phiz(i,k+1) - grav*delz(i,j,k)
        enddo
     enddo
     do i=is,ie
        te_2d(i,j) = 0.
     enddo
     if ( moist_phys ) then
     do k=1,km
#ifdef MOIST_CAPPA
        call moist_cv(is,ie,isd,ied,jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                      ice_wat, snowwat, graupel, q, qd, cvm)
#endif
        do i=is,ie
#ifdef MOIST_CAPPA
           te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*( cvm(i)*pt(i,j,k)*(1.+qc(i,j,k))*(1.-qd(i)) +  &
#else
           te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*( cv_air*pt(i,j,k)*(1.+qc(i,j,k)) +  &
#endif
                        0.5*(phiz(i,k)+phiz(i,k+1)+w(i,j,k)**2+0.5*rsin2_l(i,j)*(u(i,j,k)**2+u(i,j+1,k)**2 +  &
                        v(i,j,k)**2+v(i+1,j,k)**2-(u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*cosa_s_l(i,j))))
        enddo
     enddo
     else
       do k=1,km
          do i=is,ie
             te_2d(i,j) = te_2d(i,j) + delp(i,j,k)*( cv_air*pt(i,j,k) +  &
                          0.5*(phiz(i,k)+phiz(i,k+1)+w(i,j,k)**2+0.5*rsin2_l(i,j)*(u(i,j,k)**2+u(i,j+1,k)**2 +  &
                          v(i,j,k)**2+v(i+1,j,k)**2-(u(i,j,k)+u(i,j+1,k))*(v(i,j,k)+v(i+1,j,k))*cosa_s_l(i,j))))
          enddo
       enddo
     endif
     endif
  enddo

!-------------------------------------
! Diganostics computation for moist TE
!-------------------------------------
  if( id_te>0 ) then
!$OMP parallel do default(none) shared(is,ie,js,je,teq,te_2d,moist_phys,km,hlv,sphum,q,delp)
      do j=js,je
         do i=is,ie
            teq(i,j) = te_2d(i,j)
         enddo
         if ( moist_phys ) then
           do k=1,km
              do i=is,ie
                 teq(i,j) = teq(i,j) + hlv*q(i,j,k,sphum)*delp(i,j,k)
              enddo
           enddo
         endif
      enddo
   endif

  end subroutine compute_total_energy


  subroutine pkez(km, ifirst, ilast, jfirst, jlast, j, &
                  pe, pk, akap, peln, pkz, ptop)

! INPUT PARAMETERS:
   integer, intent(in):: km, j
   integer, intent(in):: ifirst, ilast        !< Latitude strip
   integer, intent(in):: jfirst, jlast        !< Latitude strip
   real, intent(in):: akap
   real, intent(in):: pe(ifirst-1:ilast+1,km+1,jfirst-1:jlast+1)
   real, intent(in):: pk(ifirst:ilast,jfirst:jlast,km+1)
   real, intent(IN):: ptop
! OUTPUT
   real, intent(out):: pkz(ifirst:ilast,jfirst:jlast,km)
   real, intent(inout):: peln(ifirst:ilast, km+1, jfirst:jlast)   !< log (pe)
! Local
   real pk2(ifirst:ilast, km+1)
   real pek
   real lnp
   real ak1
   integer i, k

   ak1 = (akap + 1.) / akap

        pek = pk(ifirst,j,1)
        do i=ifirst, ilast
           pk2(i,1) = pek
        enddo

        do k=2,km+1
           do i=ifirst, ilast
!             peln(i,k,j) =  log(pe(i,k,j))
              pk2(i,k) =  pk(i,j,k)
           enddo
        enddo

!---- GFDL modification
       if( ptop < ptop_min ) then
           do i=ifirst, ilast
               peln(i,1,j) = peln(i,2,j) - ak1
           enddo
       else
           lnp = log( ptop )
           do i=ifirst, ilast
              peln(i,1,j) = lnp
           enddo
       endif
!---- GFDL modification

       do k=1,km
          do i=ifirst, ilast
             pkz(i,j,k) = (pk2(i,k+1) - pk2(i,k) )  /  &
                          (akap*(peln(i,k+1,j) - peln(i,k,j)) )
          enddo
       enddo

 end subroutine pkez



 subroutine remap_z(km, pe1, q1, kn, pe2, q2, i1, i2, iv, kord, qs)

! INPUT PARAMETERS:
      integer, intent(in) :: i1                !< Starting longitude
      integer, intent(in) :: i2                !< Finishing longitude
      integer, intent(in) :: kord              !< Method order
      integer, intent(in) :: km                !< Original vertical dimension
      integer, intent(in) :: kn                !< Target vertical dimension
      integer, intent(in) :: iv

      real, intent(in) ::  pe1(i1:i2,km+1)     !< height at layer edges from model top to bottom surface
      real, intent(in) ::  pe2(i1:i2,kn+1)     !< height at layer edges from model top to bottom surface
      real, intent(in) ::  q1(i1:i2,km)        !< Field input

      real, optional, intent(in) ::   qs(i1:i2)

! INPUT/OUTPUT PARAMETERS:
      real, intent(inout)::  q2(i1:i2,kn)      !< Field output

! LOCAL VARIABLES:
      real  dp1(  i1:i2,km)
      real   q4(4,i1:i2,km)
      real   pl, pr, qsum, delp, esl
      integer i, k, l, m, k0

      do k=1,km
         do i=i1,i2
             dp1(i,k) = pe1(i,k+1) - pe1(i,k)      ! negative
            q4(1,i,k) = q1(i,k)
         enddo
      enddo

! Compute vertical subgrid distribution
   if ( kord >7 ) then
        call  cs_profile( q4, dp1, km, i1, i2, iv, kord, qs=qs )
   else
        call ppm_profile( q4, dp1, km, i1, i2, iv, kord )
   endif

! Mapping
      do 3000 i=i1,i2
         k0 = 1
      do 555 k=1,kn
      do 100 l=k0,km
! locate the top edge: pe2(i,k)
      if(pe2(i,k) <= pe1(i,l) .and. pe2(i,k) >= pe1(i,l+1)) then
         pl = (pe2(i,k)-pe1(i,l)) / dp1(i,l)
         if(pe2(i,k+1) >= pe1(i,l+1)) then
! entire new grid is within the original grid
            pr = (pe2(i,k+1)-pe1(i,l)) / dp1(i,l)
            q2(i,k) = q4(2,i,l) + 0.5*(q4(4,i,l)+q4(3,i,l)-q4(2,i,l))  &
                       *(pr+pl)-q4(4,i,l)*r3*(pr*(pr+pl)+pl**2)
               k0 = l
               goto 555
          else
! Fractional area...
            qsum = (pe1(i,l+1)-pe2(i,k))*(q4(2,i,l)+0.5*(q4(4,i,l)+   &
                    q4(3,i,l)-q4(2,i,l))*(1.+pl)-q4(4,i,l)*           &
                     (r3*(1.+pl*(1.+pl))))
              do m=l+1,km
! locate the bottom edge: pe2(i,k+1)
                 if(pe2(i,k+1) < pe1(i,m+1) ) then
! Whole layer..
                    qsum = qsum + dp1(i,m)*q4(1,i,m)
                 else
                    delp = pe2(i,k+1)-pe1(i,m)
                    esl = delp / dp1(i,m)
                    qsum = qsum + delp*(q4(2,i,m)+0.5*esl*               &
                         (q4(3,i,m)-q4(2,i,m)+q4(4,i,m)*(1.-r23*esl)))
                    k0 = m
                 goto 123
                 endif
              enddo
              goto 123
           endif
      endif
100   continue
123   q2(i,k) = qsum / ( pe2(i,k+1) - pe2(i,k) )
555   continue
3000  continue

 end subroutine remap_z

 subroutine map_scalar( km,   pe1,    q1,           &
                        kn,   pe2,    q2,           &
                        dpe1, dpe2,   i1,  i2,      &
                        j,  ibeg, iend, jbeg, jend, iv, kord, q_min, &
                        q_bot, optional_bot, optional_top)
! iv=1
 integer, intent(in) :: i1                !< Starting longitude
 integer, intent(in) :: i2                !< Finishing longitude
 integer, intent(in) :: iv                !< Mode: 0 == constituents 1 == temp 2 == remap temp with cs scheme
 integer, intent(in) :: kord              !< Method order
 integer, intent(in) :: j                 !< Current latitude
 integer, intent(in) :: ibeg, iend, jbeg, jend
 integer, intent(in) :: km                !< Original vertical dimension
 integer, intent(in) :: kn                !< Target vertical dimension
 real, intent(in) ::  pe1(i1:i2,km+1)  !< pressure at layer edges from model top to bottom surface in the original vertical coordinate
 real, intent(in) ::  pe2(i1:i2,kn+1)  !< pressure at layer edges from model top to bottom surface in the new vertical coordinate
 real, intent(in) :: dpe1(i1:i2,km)    !< pressure thickness in the original vertical coordinate
 real, intent(in) :: dpe2(i1:i2,kn)    !< pressure thickness in the new vertical coordinate
 real, intent(in) ::    q1(ibeg:iend,jbeg:jend,1:km) !< Field input
! INPUT/OUTPUT PARAMETERS:
 real, intent(inout)::  q2(i1:i2,1:kn) !< Field output
! Optional aruguments:
 real, optional, intent(in):: q_min              !< minimum for scheme
 real, optional, intent(in):: q_bot(i1:i2)       !< bottom BC
 logical, optional, intent(in):: optional_bot    !< optional GMAO bottom BC
 logical, optional, intent(in):: optional_top    !< optional GMAO top BC

! DESCRIPTION:
! IV = 0: constituents
! pe1: pressure at layer edges (from model top to bottom surface)
!      in the original vertical coordinate
! pe2: pressure at layer edges (from model top to bottom surface)
!      in the new vertical coordinate
! LOCAL VARIABLES:
   real, allocatable :: q4(:,:,:)
   real    qsum, pl, pr, pfac0, pfac1, pfac2, dp, esl
   integer i, k, l, m, k0
   integer LM1,LP0,LP1 
   logical gmao_bot, gmao_top
   integer LP0_start  ! OPTIMIZATION: State tracking variable

   ! Assuming these constants from context (1/3 and 2/3)
   real, parameter :: r3 = 1.0/3.0
   real, parameter :: r23 = 2.0/3.0

                              gmao_bot=.false.
   if (present(optional_bot)) gmao_bot=optional_bot

                              gmao_top=.false.
   if (present(optional_top)) gmao_top=optional_top

   allocate ( q4(4,i1:i2,km) )

   do k=1,km
      do i=i1,i2
         q4(1,i,k) = q1(i,j,k)
      enddo
   enddo
   if ( kord >  7 ) then
     if (present(q_min)) then
       call scalar_profile( q4(1,i1,1), dpe1, km, i1, i2, iv, kord,  q_min, qs=q_bot)
     else
       call scalar_profile( q4(1,i1,1), dpe1, km, i1, i2, iv, kord, no_min, qs=q_bot)
     endif
   else
     call ppm_profile( q4(1,i1,1), dpe1, km, i1, i2, iv, kord)
   endif

! Interpolate field onto target Pressures
! ---------------------------------------
   do i=i1,i2
     k0 = 1
     LP0_start = 1 ! OPTIMIZATION: Track the starting pressure index
     
     k_loop: do k=1,kn
      LM1 = 1
      LP0 = LP0_start ! Start from the previous k's index instead of 1
      
      do while( LP0.le.km )
         if (pe1(i,LP0).lt.pe2(i,k)) then
            LP0 = LP0+1
         else
            exit
         endif
      enddo
      
      LP0_start = LP0 ! Save the state for the next vertical level (k+1)
      
      LM1 = max(LP0-1,1)
      LP0 = min(LP0, km)
      
! Entire grid below old ps
! ----------------------------------------------------
      if( gmao_bot .and. (pe2(i,k) .ge. pe1(i,km+1)) ) then
            q2(i,k) = q1(i,j,km)
! Extrapolate Linearly below last model level
! ----------------------------------------------------
      else if( gmao_bot .and. (LM1.eq.km .and. LP0.eq.km) ) then
            pfac0=(pe2(i,k )-pe1(i,km  ))/(pe1(i,km)-pe1(i,km-1))
            q2(i,k) = q1(i,j,km) + ( q1(i,j,km)-q1(i,j,km-1) )*pfac0
! Interpolate Linearly between levels 1 => 2 and km-1 => km
! -----------------------------------------------------------------
      else if( gmao_bot .and. (LP0.eq.km) ) then
            pfac0=(pe2(i,k  )-pe1(i,LP0))/(pe1(i,LM1)-pe1(i,LP0))
            q2(i,k) = q1(i,j,LP0) + ( q1(i,j,LM1)-q1(i,j,LP0) )*pfac0
! Extrapolate Linearly above first model level
! ----------------------------------------------------
      else if( gmao_top .and. (LM1.eq.1 .and. LP0.eq.1) ) then
            pfac0=(pe2(i,k)-pe1(i,1))/(pe1(i,2)-pe1(i,1))
            q2(i,k) = q1(i,j,1) + ( q1(i,j,2)-q1(i,j,1) )*pfac0
! Interpolate Linearly between levels 1 => 2 and km-1 => km
! -----------------------------------------------------------------
      else if( gmao_top .and. (LM1.eq.1) ) then
            pfac0=(pe2(i,k  )-pe1(i,LP0))/(pe1(i,LM1)-pe1(i,LP0))
            q2(i,k) = q1(i,j,LP0) + ( q1(i,j,LM1)-q1(i,j,LP0) )*pfac0
! Use standard FV3 remapping in between
! ----------------------------------------------------
      else
         l_loop: do l=k0,km
            ! locate the top edge: pe2(i,k)
            if( pe2(i,k) >= pe1(i,l) .and. pe2(i,k) <= pe1(i,l+1) ) then
               pl = (pe2(i,k)-pe1(i,l)) / dpe1(i,l)
               if( pe2(i,k+1) <= pe1(i,l+1) ) then
                  ! entire new grid is within the original grid
                  pr = (pe2(i,k+1)-pe1(i,l)) / dpe1(i,l)
                  pfac1 = (pr+pl)
                  pfac2 = r3*(pr*pfac1+pl**2)
                  q2(i,k) = q4(2,i,l) + 0.5*(q4(4,i,l)+q4(3,i,l)-q4(2,i,l))  &
                             *pfac1-q4(4,i,l)*pfac2
                  k0 = l
                  cycle k_loop ! Replaces goto 555
               else
                  ! Fractional area...
                  pfac0 = pe1(i,l+1)-pe2(i,k)
                  pfac1 = (1.+pl)
                  pfac2 = r3*(1.+pl*pfac1)
                  qsum = pfac0*(q4(2,i,l)+0.5*(q4(4,i,l)+   &
                            q4(3,i,l)-q4(2,i,l))*pfac1-q4(4,i,l)*pfac2)
                  
                  m_loop: do m=l+1,km
                     ! locate the bottom edge: pe2(i,k+1)
                     if( pe2(i,k+1) > pe1(i,m+1) ) then
                        ! Whole layer
                        qsum = qsum + dpe1(i,m)*q4(1,i,m)
                     else
                        dp = pe2(i,k+1)-pe1(i,m)
                        esl = (dp / dpe1(i,m))
                        pfac0 = (1.-r23*esl)
                        qsum = qsum + dp*(q4(2,i,m)+0.5*esl*               &
                                 (q4(3,i,m)-q4(2,i,m)+q4(4,i,m)*pfac0))
                        k0 = m
                        exit l_loop ! Replaces goto 123
                     endif
                  enddo m_loop
                  
                  exit l_loop ! Replaces goto 123
               endif
            endif
         enddo l_loop
         
         ! Equivalent to 123 continue
         q2(i,k) = qsum / dpe2(i,k)
         
      endif
     enddo k_loop
   enddo

  deallocate( q4 )

 end subroutine map_scalar

 subroutine map_scalar_old( km,   pe1,    q1,           &
                        kn,   pe2,    q2,           &
                        dpe1, dpe2,   i1,  i2,      &
                        j,  ibeg, iend, jbeg, jend, iv, kord, q_min, &
                        q_bot, optional_bot, optional_top)
! iv=1
 integer, intent(in) :: i1                !< Starting longitude
 integer, intent(in) :: i2                !< Finishing longitude
 integer, intent(in) :: iv                !< Mode: 0 == constituents 1 == temp 2 == remap temp with cs scheme
 integer, intent(in) :: kord              !< Method order
 integer, intent(in) :: j                 !< Current latitude
 integer, intent(in) :: ibeg, iend, jbeg, jend
 integer, intent(in) :: km                !< Original vertical dimension
 integer, intent(in) :: kn                !< Target vertical dimension
 real, intent(in) ::  pe1(i1:i2,km+1)  !< pressure at layer edges from model top to bottom surface in the original vertical coordinate
 real, intent(in) ::  pe2(i1:i2,kn+1)  !< pressure at layer edges from model top to bottom surface in the new vertical coordinate
 real, intent(in) :: dpe1(i1:i2,km)    !< pressure thickness in the original vertical coordinate
 real, intent(in) :: dpe2(i1:i2,kn)    !< pressure thickness in the new vertical coordinate
 real, intent(in) ::    q1(ibeg:iend,jbeg:jend,1:km) !< Field input
! INPUT/OUTPUT PARAMETERS:
 real, intent(inout)::  q2(i1:i2,1:kn) !< Field output
! Optional aruguments:
 real, optional, intent(in):: q_min              !< minimum for scheme
 real, optional, intent(in):: q_bot(i1:i2)       !< bottom BC
 logical, optional, intent(in):: optional_bot    !< optional GMAO bottom BC
 logical, optional, intent(in):: optional_top    !< optional GMAO top BC

! DESCRIPTION:
! IV = 0: constituents
! pe1: pressure at layer edges (from model top to bottom surface)
!      in the original vertical coordinate
! pe2: pressure at layer edges (from model top to bottom surface)
!      in the new vertical coordinate
! LOCAL VARIABLES:
   real, allocatable :: q4(:,:,:)
   real    qsum, pl, pr, pfac0, pfac1, pfac2, dp, esl
   integer i, k, l, m, k0
   integer LM1,LP0,LP1 
   logical gmao_bot, gmao_top

                              gmao_bot=.false.
   if (present(optional_bot)) gmao_bot=optional_bot

                              gmao_top=.false.
   if (present(optional_top)) gmao_top=optional_top

   allocate ( q4(4,i1:i2,km) )

   do k=1,km
      do i=i1,i2
         q4(1,i,k) = q1(i,j,k)
      enddo
   enddo
   if ( kord >  7 ) then
     if (present(q_min)) then
       call scalar_profile( q4(1,i1,1), dpe1, km, i1, i2, iv, kord,  q_min, qs=q_bot)
     else
       call scalar_profile( q4(1,i1,1), dpe1, km, i1, i2, iv, kord, no_min, qs=q_bot)
     endif
   else
     call ppm_profile( q4(1,i1,1), dpe1, km, i1, i2, iv, kord)
   endif

! Interpolate field onto target Pressures
! ---------------------------------------
   do i=i1,i2
     k0 = 1
     do 555 k=1,kn
      LM1 = 1
      LP0 = 1
      do while( LP0.le.km )
         if (pe1(i,LP0).lt.pe2(i,k)) then
            LP0 = LP0+1
         else
            exit
         endif
      enddo
      LM1 = max(LP0-1,1)
      LP0 = min(LP0, km)
! Entire grid below old ps
! ----------------------------------------------------
      if( gmao_bot .and. (pe2(i,k) .ge. pe1(i,km+1)) ) then
            q2(i,k) = q1(i,j,km)
! Extrapolate Linearly below last model level
! ----------------------------------------------------
      else if( gmao_bot .and. (LM1.eq.km .and. LP0.eq.km) ) then
            pfac0=(pe2(i,k )-pe1(i,km  ))/(pe1(i,km)-pe1(i,km-1))
            q2(i,k) = q1(i,j,km) + ( q1(i,j,km)-q1(i,j,km-1) )*pfac0
! Interpolate Linearly between levels 1 => 2 and km-1 => km
! -----------------------------------------------------------------
      else if( gmao_bot .and. (LP0.eq.km) ) then
            pfac0=(pe2(i,k  )-pe1(i,LP0))/(pe1(i,LM1)-pe1(i,LP0))
            q2(i,k) = q1(i,j,LP0) + ( q1(i,j,LM1)-q1(i,j,LP0) )*pfac0
! Extrapolate Linearly above first model level
! ----------------------------------------------------
      else if( gmao_top .and. (LM1.eq.1 .and. LP0.eq.1) ) then
            pfac0=(pe2(i,k)-pe1(i,1))/(pe1(i,2)-pe1(i,1))
            q2(i,k) = q1(i,j,1) + ( q1(i,j,2)-q1(i,j,1) )*pfac0
! Interpolate Linearly between levels 1 => 2 and km-1 => km
! -----------------------------------------------------------------
      else if( gmao_top .and. (LM1.eq.1) ) then
            pfac0=(pe2(i,k  )-pe1(i,LP0))/(pe1(i,LM1)-pe1(i,LP0))
            q2(i,k) = q1(i,j,LP0) + ( q1(i,j,LM1)-q1(i,j,LP0) )*pfac0
! Use standard FV3 remapping in between
! ----------------------------------------------------
      else
      do l=k0,km
! locate the top edge: pe2(i,k)
      if( pe2(i,k) >= pe1(i,l) .and. pe2(i,k) <= pe1(i,l+1) ) then
         pl = (pe2(i,k)-pe1(i,l)) / dpe1(i,l)
         if( pe2(i,k+1) <= pe1(i,l+1) ) then
! entire new grid is within the original grid
            pr = (pe2(i,k+1)-pe1(i,l)) / dpe1(i,l)
            pfac1 = (pr+pl)
            pfac2 = r3*(pr*pfac1+pl**2)
            q2(i,k) = q4(2,i,l) + 0.5*(q4(4,i,l)+q4(3,i,l)-q4(2,i,l))  &
                       *pfac1-q4(4,i,l)*pfac2
               k0 = l
               goto 555
         else
! Fractional area...
            pfac0 = pe1(i,l+1)-pe2(i,k)
            pfac1 = (1.+pl)
            pfac2 = r3*(1.+pl*pfac1)
            qsum = pfac0*(q4(2,i,l)+0.5*(q4(4,i,l)+   &
                      q4(3,i,l)-q4(2,i,l))*pfac1-q4(4,i,l)*pfac2)
              do m=l+1,km
! locate the bottom edge: pe2(i,k+1)
                 if( pe2(i,k+1) > pe1(i,m+1) ) then
! Whole layer
                     qsum = qsum + dpe1(i,m)*q4(1,i,m)
                 else
                     dp = pe2(i,k+1)-pe1(i,m)
                     esl = (dp / dpe1(i,m))
                     pfac0 = (1.-r23*esl)
                     qsum = qsum + dp*(q4(2,i,m)+0.5*esl*               &
                              (q4(3,i,m)-q4(2,i,m)+q4(4,i,m)*pfac0))
                     k0 = m
                     goto 123
                 endif
              enddo
              goto 123
         endif
      endif
      enddo
123   q2(i,k) = qsum / dpe2(i,k)
      endif
555   continue
   enddo

  deallocate( q4 )

 end subroutine map_scalar_old

 subroutine mapn_tracer(nq, km, pe1, pe2, q1, dp2, kord, j,     &
                        i1, i2, isd, ied, jsd, jed, q_min, fill, qs)
! INPUT PARAMETERS:
      integer, intent(in):: km                !< vertical dimension
      integer, intent(in):: j, nq, i1, i2
      integer, intent(in):: isd, ied, jsd, jed
      integer, intent(in):: kord(nq)
      real, intent(in)::  pe1(i1:i2,km+1)     !< pressure at layer edges from model top to bottom surface in the original vertical coordinate
      real, intent(in)::  pe2(i1:i2,km+1)     !< pressure at layer edges from model top to bottom surface in the new vertical coordinate
      real, intent(in)::  dp2(i1:i2,km)
      real, intent(in)::  q_min
      logical, intent(in):: fill
      real, intent(inout):: q1(isd:ied,jsd:jed,km,nq) ! Field input

      real, optional, intent(in) ::   qs(i1:i2)

! LOCAL VARIABLES:
      real:: q4(4,i1:i2,km,nq)
      real:: q2(i1:i2,km,nq) !< Field output
      real:: qsum(nq)
      real:: dp1(i1:i2,km)
      real:: pl, pr, dp, esl, fac1, fac2
      integer:: i, k, l, m, k0, iq

      do k=1,km
         do i=i1,i2
            dp1(i,k) = pe1(i,k+1) - pe1(i,k)
         enddo
      enddo

      do iq=1,nq
         do k=1,km
            do i=i1,i2
               q4(1,i,k,iq) = q1(i,j,k,iq)
            enddo
         enddo
         call scalar_profile( q4(1,i1,1,iq), dp1, km, i1, i2, 0, kord(iq), q_min, qs=qs)
      enddo

! Mapping
! OPTIMIZATION: Replaced GOTOs with modern named loop exits/cycles for vectorization
      do i=i1,i2
         k0 = 1
         
         k_loop: do k=1,km
            l_loop: do l=k0,km
               ! locate the top edge: pe2(i,k)
               if(pe2(i,k) >= pe1(i,l) .and. pe2(i,k) <= pe1(i,l+1)) then
                  pl = (pe2(i,k)-pe1(i,l)) / dp1(i,l)
                  
                  if(pe2(i,k+1) <= pe1(i,l+1)) then
                     ! entire new grid is within the original grid
                     pr = (pe2(i,k+1)-pe1(i,l)) / dp1(i,l)
                     fac1 = pr + pl
                     fac2 = r3*(pr*fac1 + pl*pl)
                     fac1 = 0.5*fac1
                     do iq=1,nq
                        q2(i,k,iq) = q4(2,i,l,iq) + (q4(4,i,l,iq)+q4(3,i,l,iq)-q4(2,i,l,iq))*fac1  &
                                                  -  q4(4,i,l,iq)*fac2
                     enddo
                     k0 = l
                     cycle k_loop ! Replaces goto 555
                  else
                     ! Fractional area...
                     dp = pe1(i,l+1) - pe2(i,k)
                     fac1 = 1. + pl
                     fac2 = r3*(1.+pl*fac1)
                     fac1 = 0.5*fac1
                     do iq=1,nq
                        qsum(iq) = dp*(q4(2,i,l,iq) + (q4(4,i,l,iq)+   &
                                       q4(3,i,l,iq) - q4(2,i,l,iq))*fac1 - q4(4,i,l,iq)*fac2)
                     enddo
                     
                     m_loop: do m=l+1,km
                        ! locate the bottom edge: pe2(i,k+1)
                        if(pe2(i,k+1) > pe1(i,m+1) ) then
                           ! Whole layer..
                           do iq=1,nq
                              qsum(iq) = qsum(iq) + dp1(i,m)*q4(1,i,m,iq)
                           enddo
                        else
                           dp = pe2(i,k+1)-pe1(i,m)
                           esl = dp / dp1(i,m)
                           fac1 = 0.5*esl
                           fac2 = 1.-r23*esl
                           do iq=1,nq
                              qsum(iq) = qsum(iq) + dp*( q4(2,i,m,iq) + fac1*(         &
                                         q4(3,i,m,iq)-q4(2,i,m,iq)+q4(4,i,m,iq)*fac2 ) )
                           enddo
                           k0 = m
                           exit l_loop ! Replaces goto 123
                        endif
                     enddo m_loop
                     
                     exit l_loop ! Replaces goto 123 (if m_loop finished without exit)
                  endif
               endif
            enddo l_loop
            
            ! 123 continue equivalent
            do iq=1,nq
               q2(i,k,iq) = qsum(iq) / dp2(i,k)
            enddo
         enddo k_loop
      enddo

  if (fill) call fillz(i2-i1+1, km, nq, q2, dp2)

  do iq=1,nq
     do k=1,km
        do i=i1,i2
           q1(i,j,k,iq) = q2(i,k,iq)
        enddo
     enddo
  enddo

 end subroutine mapn_tracer

 subroutine mapn_tracer_old(nq, km, pe1, pe2, q1, dp2, kord, j,     &
                        i1, i2, isd, ied, jsd, jed, q_min, fill, qs)
! INPUT PARAMETERS:
      integer, intent(in):: km                !< vertical dimension
      integer, intent(in):: j, nq, i1, i2
      integer, intent(in):: isd, ied, jsd, jed
      integer, intent(in):: kord(nq)
      real, intent(in)::  pe1(i1:i2,km+1)     !< pressure at layer edges from model top to bottom surface in the original vertical coordinate
      real, intent(in)::  pe2(i1:i2,km+1)     !< pressure at layer edges from model top to bottom surface in the new vertical coordinate
      real, intent(in)::  dp2(i1:i2,km)
      real, intent(in)::  q_min
      logical, intent(in):: fill
      real, intent(inout):: q1(isd:ied,jsd:jed,km,nq) ! Field input

      real, optional, intent(in) ::   qs(i1:i2)

! LOCAL VARIABLES:
      real:: q4(4,i1:i2,km,nq)
      real:: q2(i1:i2,km,nq) !< Field output
      real:: qsum(nq)
      real:: dp1(i1:i2,km)
      real:: pl, pr, dp, esl, fac1, fac2
      integer:: i, k, l, m, k0, iq

      do k=1,km
         do i=i1,i2
            dp1(i,k) = pe1(i,k+1) - pe1(i,k)
         enddo
      enddo

      do iq=1,nq
         do k=1,km
            do i=i1,i2
               q4(1,i,k,iq) = q1(i,j,k,iq)
            enddo
         enddo
         call scalar_profile( q4(1,i1,1,iq), dp1, km, i1, i2, 0, kord(iq), q_min, qs=qs)
      enddo

! Mapping
      do 4000 i=i1,i2
         k0 = 1
      do 555 k=1,km
      do 100 l=k0,km
! locate the top edge: pe2(i,k)
      if(pe2(i,k) >= pe1(i,l) .and. pe2(i,k) <= pe1(i,l+1)) then
         pl = (pe2(i,k)-pe1(i,l)) / dp1(i,l)
         if(pe2(i,k+1) <= pe1(i,l+1)) then
! entire new grid is within the original grid
            pr = (pe2(i,k+1)-pe1(i,l)) / dp1(i,l)
            fac1 = pr + pl
            fac2 = r3*(pr*fac1 + pl*pl)
            fac1 = 0.5*fac1
            do iq=1,nq
               q2(i,k,iq) = q4(2,i,l,iq) + (q4(4,i,l,iq)+q4(3,i,l,iq)-q4(2,i,l,iq))*fac1  &
                                         -  q4(4,i,l,iq)*fac2
            enddo
            k0 = l
            goto 555
          else
! Fractional area...
            dp = pe1(i,l+1) - pe2(i,k)
            fac1 = 1. + pl
            fac2 = r3*(1.+pl*fac1)
            fac1 = 0.5*fac1
            do iq=1,nq
               qsum(iq) = dp*(q4(2,i,l,iq) + (q4(4,i,l,iq)+   &
                              q4(3,i,l,iq) - q4(2,i,l,iq))*fac1 - q4(4,i,l,iq)*fac2)
            enddo
            do m=l+1,km
! locate the bottom edge: pe2(i,k+1)
               if(pe2(i,k+1) > pe1(i,m+1) ) then
                                                   ! Whole layer..
                  do iq=1,nq
                     qsum(iq) = qsum(iq) + dp1(i,m)*q4(1,i,m,iq)
                  enddo
               else
                  dp = pe2(i,k+1)-pe1(i,m)
                  esl = dp / dp1(i,m)
                  fac1 = 0.5*esl
                  fac2 = 1.-r23*esl
                  do iq=1,nq
                     qsum(iq) = qsum(iq) + dp*( q4(2,i,m,iq) + fac1*(         &
                                q4(3,i,m,iq)-q4(2,i,m,iq)+q4(4,i,m,iq)*fac2 ) )
                  enddo
                  k0 = m
                  goto 123
               endif
            enddo
            goto 123
          endif
      endif
100   continue
123   continue
      do iq=1,nq
         q2(i,k,iq) = qsum(iq) / dp2(i,k)
      enddo
555   continue
4000  continue

  if (fill) call fillz(i2-i1+1, km, nq, q2, dp2)

  do iq=1,nq
!    if (fill) call fillz(i2-i1+1, km, 1, q2(i1,1,iq), dp2)
     do k=1,km
        do i=i1,i2
           q1(i,j,k,iq) = q2(i,k,iq)
        enddo
     enddo
  enddo

 end subroutine mapn_tracer_old

 subroutine remap_2d(km,   pe1,   q1,        &
                     kn,   pe2,   q2,        &
                     i1,   i2,    iv,   kord, qs)
   integer, intent(in):: i1, i2
   integer, intent(in):: iv               !< Mode: 0 ==  constituents 1 ==others
   integer, intent(in):: kord
   integer, intent(in):: km               !< Original vertical dimension
   integer, intent(in):: kn               !< Target vertical dimension
   real, intent(in):: pe1(i1:i2,km+1)     !< Pressure at layer edges from model top to bottom surface in the original vertical coordinate
   real, intent(in):: pe2(i1:i2,kn+1)     !< Pressure at layer edges from model top to bottom surface in the new vertical coordinate
   real, intent(in) :: q1(i1:i2,km) !< Field input
   real, intent(out):: q2(i1:i2,kn) !< Field output

   real, optional, intent(in) ::   qs(i1:i2)

! LOCAL VARIABLES:
   real   dp1(i1:i2,km)
   real   q4(4,i1:i2,km)
   real   pl, pr, qsum, dp, esl
   integer i, k, l, m, k0

   do k=1,km
      do i=i1,i2
          dp1(i,k) = pe1(i,k+1) - pe1(i,k)
         q4(1,i,k) = q1(i,k)
      enddo
   enddo

! Compute vertical subgrid distribution
   if ( kord >7 ) then
        call  cs_profile( q4, dp1, km, i1, i2, iv, kord, qs )
   else
        call ppm_profile( q4, dp1, km, i1, i2, iv, kord )
   endif

   do i=i1,i2
      k0 = 1
      do 555 k=1,kn
#ifdef OLD_TOP_EDGE
         if( pe2(i,k+1) <= pe1(i,1) ) then
! Entire grid above old ptop
             q2(i,k) = q4(2,i,1)
         elseif( pe2(i,k) < pe1(i,1) .and. pe2(i,k+1)>pe1(i,1) ) then
! Partially above old ptop:
             q2(i,k) = q1(i,1)
#else
         if( pe2(i,k) <= pe1(i,1) ) then
! above old ptop:
             q2(i,k) = q1(i,1)
#endif
         else
           do l=k0,km
! locate the top edge: pe2(i,k)
           if( pe2(i,k) >= pe1(i,l) .and. pe2(i,k) <= pe1(i,l+1) ) then
               pl = (pe2(i,k)-pe1(i,l)) / dp1(i,l)
               if(pe2(i,k+1) <= pe1(i,l+1)) then
! entire new grid is within the original grid
                  pr = (pe2(i,k+1)-pe1(i,l)) / dp1(i,l)
                  q2(i,k) = q4(2,i,l) + 0.5*(q4(4,i,l)+q4(3,i,l)-q4(2,i,l))  &
                          *(pr+pl)-q4(4,i,l)*r3*(pr*(pr+pl)+pl**2)
                  k0 = l
                  goto 555
               else
! Fractional area...
                 qsum = (pe1(i,l+1)-pe2(i,k))*(q4(2,i,l)+0.5*(q4(4,i,l)+   &
                         q4(3,i,l)-q4(2,i,l))*(1.+pl)-q4(4,i,l)*           &
                        (r3*(1.+pl*(1.+pl))))
                 do m=l+1,km
! locate the bottom edge: pe2(i,k+1)
                    if(pe2(i,k+1) > pe1(i,m+1) ) then
                                                   ! Whole layer..
                       qsum = qsum + dp1(i,m)*q4(1,i,m)
                    else
                       dp = pe2(i,k+1)-pe1(i,m)
                      esl = dp / dp1(i,m)
                      qsum = qsum + dp*(q4(2,i,m)+0.5*esl*               &
                            (q4(3,i,m)-q4(2,i,m)+q4(4,i,m)*(1.-r23*esl)))
                      k0 = m
                      goto 123
                    endif
                 enddo
                 goto 123
               endif
           endif
           enddo
123        q2(i,k) = qsum / ( pe2(i,k+1) - pe2(i,k) )
         endif
555   continue
   enddo

 end subroutine remap_2d


 subroutine scalar_profile(a4, delp, km, i1, i2, iv, kord, qmin, qs)
! Optimized vertical profile reconstruction:
! Latest: Apr 2008 S.-J. Lin, NOAA/GFDL
 integer, intent(in):: i1, i2
 integer, intent(in):: km      !< vertical dimension
 integer, intent(in):: iv      !< iv =-1: winds iv = 0: positive definite scalars iv = 1: others
 integer, intent(in):: kord
 real, intent(in)   :: delp(i1:i2,km)     !< Layer pressure thickness
 real, intent(inout):: a4(4,i1:i2,km)     !< Interpolated values
 real, intent(in):: qmin
 real, optional, intent(in) ::   qs(i1:i2)
!-----------------------------------------------------------------------
 logical, dimension(i1:i2,km):: extm, ext5, ext6
 real  gam(i1:i2,km)
 real    q(i1:i2,km+1)
 real   d4(i1:i2)
 real   bet, a_bot, grat
 real   pmp_1, lac_1, pmp_2, lac_2, x0, x1
 integer i, k, im
 real   qu(i1:i2,km+1), rmd_tol

 if ( iv .eq. -2 ) then
      if (.not. present(qs)) call mpp_error (FATAL, 'fv_mapz::scalar_profile - qs is not present')
      do i=i1,i2
         gam(i,2) = 0.5
           q(i,1) = 1.5*a4(1,i,1)
      enddo
      do k=2,km-1
         do i=i1, i2
                  grat = delp(i,k-1) / delp(i,k)
                   bet =  2. + grat + grat - gam(i,k)
                q(i,k) = (3.*(a4(1,i,k-1)+a4(1,i,k)) - q(i,k-1))/bet
            gam(i,k+1) = grat / bet
         enddo
      enddo
      do i=i1,i2
            grat = delp(i,km-1) / delp(i,km)
         q(i,km) = (3.*(a4(1,i,km-1)+a4(1,i,km)) - grat*qs(i) - q(i,km-1)) /  &
                   (2. + grat + grat - gam(i,km))
         q(i,km+1) = qs(i)
      enddo
      do k=km-1,1,-1
        do i=i1,i2
           q(i,k) = q(i,k) - gam(i,k+1)*q(i,k+1)
        enddo
      enddo
 else
  do i=i1,i2
         grat = delp(i,2) / delp(i,1)   ! grid ratio
          bet = grat*(grat+0.5)
       q(i,1) = ( (grat+grat)*(grat+1.)*a4(1,i,1) + a4(1,i,2) ) / bet
     gam(i,1) = ( 1. + grat*(grat+1.5) ) / bet
  enddo

  do k=2,km
     do i=i1,i2
           d4(i) = delp(i,k-1) / delp(i,k)
             bet =  2. + d4(i) + d4(i) - gam(i,k-1)
          q(i,k) = ( 3.*(a4(1,i,k-1)+d4(i)*a4(1,i,k)) - q(i,k-1) )/bet
        gam(i,k) = d4(i) / bet
     enddo
  enddo

  do i=i1,i2
         a_bot = 1. + d4(i)*(d4(i)+1.5)
     q(i,km+1) = (2.*d4(i)*(d4(i)+1.)*a4(1,i,km)+a4(1,i,km-1)-a_bot*q(i,km))  &
               / ( d4(i)*(d4(i)+0.5) - a_bot*gam(i,km) )
  enddo

  do k=km,1,-1
     do i=i1,i2
        q(i,k) = q(i,k) - gam(i,k)*q(i,k+1)
     enddo
  enddo
 endif

! remap diagnostics: unconstrained cubic edges (before any limiter)  [rmd_unconstrained]
 if (rmd_on) qu(i1:i2,1:km+1) = q(i1:i2,1:km+1)

!----- Perfectly linear scheme --------------------------------
 if ( abs(kord) > 16 ) then
  do k=1,km
     do i=i1,i2
        a4(2,i,k) = q(i,k  )
        a4(3,i,k) = q(i,k+1)
        a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
     enddo
  enddo
  return
 endif
!----- Perfectly linear scheme --------------------------------

!------------------
! Apply constraints
!------------------
  im = i2 - i1 + 1

! Apply *large-scale* constraints
  do i=i1,i2
     q(i,2) = min( q(i,2), max(a4(1,i,1), a4(1,i,2)) )
     q(i,2) = max( q(i,2), min(a4(1,i,1), a4(1,i,2)) )
  enddo

  do k=2,km
     do i=i1,i2
        gam(i,k) = a4(1,i,k) - a4(1,i,k-1)
     enddo
  enddo

! Interior:
  do k=3,km-1
     do i=i1,i2
        if ( gam(i,k-1)*gam(i,k+1)>0. ) then
! Apply large-scale constraint to ALL fields if not local max/min
             q(i,k) = min( q(i,k), max(a4(1,i,k-1),a4(1,i,k)) )
             q(i,k) = max( q(i,k), min(a4(1,i,k-1),a4(1,i,k)) )
        else
          if ( gam(i,k-1) > 0. ) then
! There exists a local max
               q(i,k) = max(q(i,k), min(a4(1,i,k-1),a4(1,i,k)))
          else
! There exists a local min
               q(i,k) = min(q(i,k), max(a4(1,i,k-1),a4(1,i,k)))
               if ( iv==0 ) q(i,k) = max(0., q(i,k))
          endif
        endif
     enddo
  enddo

! Bottom:
  do i=i1,i2
     q(i,km) = min( q(i,km), max(a4(1,i,km-1), a4(1,i,km)) )
     q(i,km) = max( q(i,km), min(a4(1,i,km-1), a4(1,i,km)) )
  enddo

  do k=1,km
     do i=i1,i2
        a4(2,i,k) = q(i,k  )
        a4(3,i,k) = q(i,k+1)
     enddo
  enddo

  do k=1,km
     if ( k==1 .or. k==km ) then
       do i=i1,i2
          extm(i,k) = (a4(2,i,k)-a4(1,i,k)) * (a4(3,i,k)-a4(1,i,k)) > 0.
       enddo
     else
       do i=i1,i2
          extm(i,k) = gam(i,k)*gam(i,k+1) < 0.
       enddo
     endif
     if ( abs(kord) > 9 ) then
       do i=i1,i2
          x0 = 2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k))
          x1 = abs(a4(2,i,k)-a4(3,i,k))
          a4(4,i,k) = 3.*x0
          ext5(i,k) = abs(x0) > x1
          ext6(i,k) = abs(a4(4,i,k)) > x1
       enddo
     endif
  enddo

!---------------------------
! Apply subgrid constraints:
!---------------------------
! f(s) = AL + s*[(AR-AL) + A6*(1-s)]         ( 0 <= s  <= 1 )
! Top 2 and bottom 2 layers always use monotonic mapping

  if ( iv==0 ) then
     do i=i1,i2
        a4(2,i,1) = max(0., a4(2,i,1))
     enddo
  elseif ( iv==-1 ) then
      do i=i1,i2
         if ( a4(2,i,1)*a4(1,i,1) <= 0. ) a4(2,i,1) = 0.
      enddo
  elseif ( iv==2 ) then
     do i=i1,i2
        a4(2,i,1) = a4(1,i,1)
        a4(3,i,1) = a4(1,i,1)
        a4(4,i,1) = 0.
     enddo
  endif

  if ( iv/=2 ) then
     do i=i1,i2
        a4(4,i,1) = 3.*(2.*a4(1,i,1) - (a4(2,i,1)+a4(3,i,1)))
     enddo
     call cs_limiters(im, extm(i1,1), a4(1,i1,1), 1)
  endif

! k=2
   do i=i1,i2
      a4(4,i,2) = 3.*(2.*a4(1,i,2) - (a4(2,i,2)+a4(3,i,2)))
   enddo
   call cs_limiters(im, extm(i1,2), a4(1,i1,2), 2)


!-------------------------------------
! Huynh's 2nd constraint for interior:
!-------------------------------------
! OPTIMIZATION: Hoisted kord select block outside the vertical loop. Loop Fusion applied where possible.
  select case(abs(kord))

  case (0:8)
     do k=3,km-2
        do i=i1,i2
           ! Left  edges
           pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
           lac_1 = pmp_1 + 1.5*gam(i,k+2)
           a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),   &
                                          max(a4(1,i,k), pmp_1, lac_1) )
           ! Right edges
           pmp_2 = a4(1,i,k) + 2.*gam(i,k)
           lac_2 = pmp_2 - 1.5*gam(i,k-1)
           a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),    &
                                          max(a4(1,i,k), pmp_2, lac_2) )
           ! Fused
           a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
     enddo

  case (9)
     do k=3,km-2
        do i=i1,i2
           if ( extm(i,k) .and. extm(i,k-1) ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
           else if ( extm(i,k) .and. extm(i,k+1) ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
           else if ( extm(i,k) .and. a4(1,i,k)<qmin ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
           else
             a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
             if( abs(a4(4,i,k)) > abs(a4(2,i,k)-a4(3,i,k)) ) then
                   pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                   lac_1 = pmp_1 + 1.5*gam(i,k+2)
               a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                              max(a4(1,i,k), pmp_1, lac_1) )
                   pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                   lac_2 = pmp_2 - 1.5*gam(i,k-1)
               a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                              max(a4(1,i,k), pmp_2, lac_2) )
               a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
             endif
           endif
        enddo
     enddo

  case (10)
     do k=3,km-2
        do i=i1,i2
           if( ext5(i,k) ) then
               if( ext5(i,k-1) .or. ext5(i,k+1) ) then
                    a4(2,i,k) = a4(1,i,k)
                    a4(3,i,k) = a4(1,i,k)
               elseif ( ext6(i,k-1) .or. ext6(i,k+1) ) then
                    pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                    lac_1 = pmp_1 + 1.5*gam(i,k+2)
                    a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                                   max(a4(1,i,k), pmp_1, lac_1) )
                    pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                    lac_2 = pmp_2 - 1.5*gam(i,k-1)
                    a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                                   max(a4(1,i,k), pmp_2, lac_2) )
               endif
           elseif( ext6(i,k) ) then
               if( ext5(i,k-1) .or. ext5(i,k+1) ) then
                   pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                   lac_1 = pmp_1 + 1.5*gam(i,k+2)
                   a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                                  max(a4(1,i,k), pmp_1, lac_1) )
                   pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                   lac_2 = pmp_2 - 1.5*gam(i,k-1)
                   a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                                  max(a4(1,i,k), pmp_2, lac_2) )
               endif
           endif
           ! Fused
           a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
     enddo

  case (12)
     do k=3,km-2
        do i=i1,i2
           if( extm(i,k) ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
           else
             a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
             if( abs(a4(4,i,k)) > abs(a4(2,i,k)-a4(3,i,k)) ) then
                   pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                   lac_1 = pmp_1 + 1.5*gam(i,k+2)
               a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                              max(a4(1,i,k), pmp_1, lac_1) )
                   pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                   lac_2 = pmp_2 - 1.5*gam(i,k-1)
               a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                              max(a4(1,i,k), pmp_2, lac_2) )
               a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
             endif
           endif
        enddo
     enddo

  case (13)
     do k=3,km-2
        do i=i1,i2
           if( ext6(i,k) ) then
              if ( ext6(i,k-1) .and. ext6(i,k+1) ) then
                  a4(2,i,k) = a4(1,i,k)
                  a4(3,i,k) = a4(1,i,k)
              endif
           endif
           ! Fused
           a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
     enddo

  case (14)
     do k=3,km-2
        do i=i1,i2
           a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
     enddo

  case (15)
     do k=3,km-2
        do i=i1,i2
           if ( ext5(i,k) .and. ext5(i,k-1) ) then
                a4(2,i,k) = a4(1,i,k)
                a4(3,i,k) = a4(1,i,k)
           else if ( ext5(i,k) .and. ext5(i,k+1) ) then
                a4(2,i,k) = a4(1,i,k)
                a4(3,i,k) = a4(1,i,k)
           else if ( ext5(i,k) .and. a4(1,i,k)<qmin ) then
                a4(2,i,k) = a4(1,i,k)
                a4(3,i,k) = a4(1,i,k)
           elseif( ext6(i,k) ) then
                   pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                   lac_1 = pmp_1 + 1.5*gam(i,k+2)
               a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                              max(a4(1,i,k), pmp_1, lac_1) )
                   pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                   lac_2 = pmp_2 - 1.5*gam(i,k-1)
               a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                              max(a4(1,i,k), pmp_2, lac_2) )
           endif
           ! Fused
           a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
     enddo

  case (16)
     do k=3,km-2
        do i=i1,i2
           if( ext5(i,k) ) then
              if ( ext5(i,k-1) .or. ext5(i,k+1) ) then
                  a4(2,i,k) = a4(1,i,k)
                  a4(3,i,k) = a4(1,i,k)
              elseif ( ext6(i,k-1) .or. ext6(i,k+1) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
                  a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),   &
                                      max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
                  a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),    &
                                      max(a4(1,i,k), pmp_2, lac_2) )
              endif
           endif
           ! Fused
           a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
     enddo

  case (11) ! Evaluates the leftover abs(kord) < 16 criteria not caught by above 
     do k=3,km-2
        do i=i1,i2
          if ( ext5(i,k) .and. (ext5(i,k-1).or.ext5(i,k+1).or.a4(1,i,k)<qmin) ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
          else
               a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
          endif
        enddo
     enddo

  end select

! Additional constraint to ensure positivity (moved outside loop iteration)
  if ( iv==0 ) then
     do k=3,km-2
        call cs_limiters(im, extm(i1,k), a4(1,i1,k), 0)
     enddo
  endif

!----------------------------------
! Bottom layer subgrid constraints:
!----------------------------------
  if ( iv==0 ) then
     do i=i1,i2
        a4(3,i,km) = max(0., a4(3,i,km))
     enddo
  elseif ( iv .eq. -1 ) then
      do i=i1,i2
         if ( a4(3,i,km)*a4(1,i,km) <= 0. )  a4(3,i,km) = 0.
      enddo
  endif

  do k=km-1,km
     do i=i1,i2
        a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
     enddo
     if(k==(km-1)) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 2)
     if(k== km   ) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 1)
  enddo


! remap diagnostics: where did the limiters change the unconstrained edges?
 if (rmd_on .and. allocated(rmd_limcol)) then
    if (i2 <= ubound(rmd_limcol,1) .and. km <= ubound(rmd_limcol,2)) then
       do k=1,km
          do i=i1,i2
             rmd_tol = 1.e-5*max(abs(a4(1,i,k)), abs(a4(2,i,k)), abs(a4(3,i,k)), 1.e-3)
             rmd_limcol(i,k) = 0.
             if ( abs(a4(2,i,k)-qu(i,k)) > rmd_tol .or. abs(a4(3,i,k)-qu(i,k+1)) > rmd_tol ) rmd_limcol(i,k) = 1.
          enddo
       enddo
    endif
 endif
 end subroutine scalar_profile

!>@brief Optimized vertical profile reconstruction:
!> Latest: Apr 2008 S.-J. Lin, NOAA/GFDL
 subroutine scalar_profile_old(a4, delp, km, i1, i2, iv, kord, qmin, qs)
! Optimized vertical profile reconstruction:
! Latest: Apr 2008 S.-J. Lin, NOAA/GFDL
 integer, intent(in):: i1, i2
 integer, intent(in):: km      !< vertical dimension
 integer, intent(in):: iv      !< iv =-1: winds iv = 0: positive definite scalars iv = 1: others
 integer, intent(in):: kord
 real, intent(in)   :: delp(i1:i2,km)     !< Layer pressure thickness
 real, intent(inout):: a4(4,i1:i2,km)     !< Interpolated values
 real, intent(in):: qmin
 real, optional, intent(in) ::   qs(i1:i2)
!-----------------------------------------------------------------------
 logical, dimension(i1:i2,km):: extm, ext5, ext6
 real  gam(i1:i2,km)
 real    q(i1:i2,km+1)
 real   d4(i1:i2)
 real   bet, a_bot, grat
 real   pmp_1, lac_1, pmp_2, lac_2, x0, x1
 integer i, k, im

 if ( iv .eq. -2 ) then
      if (.not. present(qs)) call mpp_error (FATAL, 'fv_mapz::scalar_profile - qs is not present')
      do i=i1,i2
         gam(i,2) = 0.5
           q(i,1) = 1.5*a4(1,i,1)
      enddo
      do k=2,km-1
         do i=i1, i2
                  grat = delp(i,k-1) / delp(i,k)
                   bet =  2. + grat + grat - gam(i,k)
                q(i,k) = (3.*(a4(1,i,k-1)+a4(1,i,k)) - q(i,k-1))/bet
            gam(i,k+1) = grat / bet
         enddo
      enddo
      do i=i1,i2
            grat = delp(i,km-1) / delp(i,km)
         q(i,km) = (3.*(a4(1,i,km-1)+a4(1,i,km)) - grat*qs(i) - q(i,km-1)) /  &
                   (2. + grat + grat - gam(i,km))
         q(i,km+1) = qs(i)
      enddo
      do k=km-1,1,-1
        do i=i1,i2
           q(i,k) = q(i,k) - gam(i,k+1)*q(i,k+1)
        enddo
      enddo
 else
  do i=i1,i2
         grat = delp(i,2) / delp(i,1)   ! grid ratio
          bet = grat*(grat+0.5)
       q(i,1) = ( (grat+grat)*(grat+1.)*a4(1,i,1) + a4(1,i,2) ) / bet
     gam(i,1) = ( 1. + grat*(grat+1.5) ) / bet
  enddo

  do k=2,km
     do i=i1,i2
           d4(i) = delp(i,k-1) / delp(i,k)
             bet =  2. + d4(i) + d4(i) - gam(i,k-1)
          q(i,k) = ( 3.*(a4(1,i,k-1)+d4(i)*a4(1,i,k)) - q(i,k-1) )/bet
        gam(i,k) = d4(i) / bet
     enddo
  enddo

  do i=i1,i2
         a_bot = 1. + d4(i)*(d4(i)+1.5)
     q(i,km+1) = (2.*d4(i)*(d4(i)+1.)*a4(1,i,km)+a4(1,i,km-1)-a_bot*q(i,km))  &
               / ( d4(i)*(d4(i)+0.5) - a_bot*gam(i,km) )
  enddo

  do k=km,1,-1
     do i=i1,i2
        q(i,k) = q(i,k) - gam(i,k)*q(i,k+1)
     enddo
  enddo
 endif

!----- Perfectly linear scheme --------------------------------
 if ( abs(kord) > 16 ) then
  do k=1,km
     do i=i1,i2
        a4(2,i,k) = q(i,k  )
        a4(3,i,k) = q(i,k+1)
        a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
     enddo
  enddo
  return
 endif
!----- Perfectly linear scheme --------------------------------

!------------------
! Apply constraints
!------------------
  im = i2 - i1 + 1

! Apply *large-scale* constraints
  do i=i1,i2
     q(i,2) = min( q(i,2), max(a4(1,i,1), a4(1,i,2)) )
     q(i,2) = max( q(i,2), min(a4(1,i,1), a4(1,i,2)) )
  enddo

  do k=2,km
     do i=i1,i2
        gam(i,k) = a4(1,i,k) - a4(1,i,k-1)
     enddo
  enddo

! Interior:
  do k=3,km-1
     do i=i1,i2
        if ( gam(i,k-1)*gam(i,k+1)>0. ) then
! Apply large-scale constraint to ALL fields if not local max/min
             q(i,k) = min( q(i,k), max(a4(1,i,k-1),a4(1,i,k)) )
             q(i,k) = max( q(i,k), min(a4(1,i,k-1),a4(1,i,k)) )
        else
          if ( gam(i,k-1) > 0. ) then
! There exists a local max
               q(i,k) = max(q(i,k), min(a4(1,i,k-1),a4(1,i,k)))
          else
! There exists a local min
               q(i,k) = min(q(i,k), max(a4(1,i,k-1),a4(1,i,k)))
               if ( iv==0 ) q(i,k) = max(0., q(i,k))
          endif
        endif
     enddo
  enddo

! Bottom:
  do i=i1,i2
     q(i,km) = min( q(i,km), max(a4(1,i,km-1), a4(1,i,km)) )
     q(i,km) = max( q(i,km), min(a4(1,i,km-1), a4(1,i,km)) )
  enddo

  do k=1,km
     do i=i1,i2
        a4(2,i,k) = q(i,k  )
        a4(3,i,k) = q(i,k+1)
     enddo
  enddo

  do k=1,km
     if ( k==1 .or. k==km ) then
       do i=i1,i2
          extm(i,k) = (a4(2,i,k)-a4(1,i,k)) * (a4(3,i,k)-a4(1,i,k)) > 0.
       enddo
     else
       do i=i1,i2
          extm(i,k) = gam(i,k)*gam(i,k+1) < 0.
       enddo
     endif
     if ( abs(kord) > 9 ) then
       do i=i1,i2
          x0 = 2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k))
          x1 = abs(a4(2,i,k)-a4(3,i,k))
          a4(4,i,k) = 3.*x0
          ext5(i,k) = abs(x0) > x1
          ext6(i,k) = abs(a4(4,i,k)) > x1
       enddo
     endif
  enddo

!---------------------------
! Apply subgrid constraints:
!---------------------------
! f(s) = AL + s*[(AR-AL) + A6*(1-s)]         ( 0 <= s  <= 1 )
! Top 2 and bottom 2 layers always use monotonic mapping

  if ( iv==0 ) then
     do i=i1,i2
        a4(2,i,1) = max(0., a4(2,i,1))
     enddo
  elseif ( iv==-1 ) then
      do i=i1,i2
         if ( a4(2,i,1)*a4(1,i,1) <= 0. ) a4(2,i,1) = 0.
      enddo
  elseif ( iv==2 ) then
     do i=i1,i2
        a4(2,i,1) = a4(1,i,1)
        a4(3,i,1) = a4(1,i,1)
        a4(4,i,1) = 0.
     enddo
  endif

  if ( iv/=2 ) then
     do i=i1,i2
        a4(4,i,1) = 3.*(2.*a4(1,i,1) - (a4(2,i,1)+a4(3,i,1)))
     enddo
     call cs_limiters(im, extm(i1,1), a4(1,i1,1), 1)
  endif

! k=2
   do i=i1,i2
      a4(4,i,2) = 3.*(2.*a4(1,i,2) - (a4(2,i,2)+a4(3,i,2)))
   enddo
   call cs_limiters(im, extm(i1,2), a4(1,i1,2), 2)

!-------------------------------------
! Huynh's 2nd constraint for interior:
!-------------------------------------
  do k=3,km-2
     if ( abs(kord)<9 ) then
       do i=i1,i2
! Left  edges
          pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
          lac_1 = pmp_1 + 1.5*gam(i,k+2)
          a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),   &
                                         max(a4(1,i,k), pmp_1, lac_1) )
! Right edges
          pmp_2 = a4(1,i,k) + 2.*gam(i,k)
          lac_2 = pmp_2 - 1.5*gam(i,k-1)
          a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),    &
                                         max(a4(1,i,k), pmp_2, lac_2) )

          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo

     elseif ( abs(kord)==9 ) then
       do i=i1,i2
          if ( extm(i,k) .and. extm(i,k-1) ) then
! grid-scale 2-delta-z wave detected
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
          else if ( extm(i,k) .and. extm(i,k+1) ) then
! grid-scale 2-delta-z wave detected
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
          else if ( extm(i,k) .and. a4(1,i,k)<qmin ) then
! grid-scale 2-delta-z wave detected
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
          else
            a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
! Check within the smooth region if subgrid profile is non-monotonic
            if( abs(a4(4,i,k)) > abs(a4(2,i,k)-a4(3,i,k)) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
              a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                             max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
              a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                             max(a4(1,i,k), pmp_2, lac_2) )
              a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
            endif
          endif
       enddo
     elseif ( abs(kord)==10 ) then
       do i=i1,i2
          if( ext5(i,k) ) then
              if( ext5(i,k-1) .or. ext5(i,k+1) ) then
                   a4(2,i,k) = a4(1,i,k)
                   a4(3,i,k) = a4(1,i,k)
              elseif ( ext6(i,k-1) .or. ext6(i,k+1) ) then
                   pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                   lac_1 = pmp_1 + 1.5*gam(i,k+2)
                   a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                                  max(a4(1,i,k), pmp_1, lac_1) )
                   pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                   lac_2 = pmp_2 - 1.5*gam(i,k-1)
                   a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                                  max(a4(1,i,k), pmp_2, lac_2) )
              endif
          elseif( ext6(i,k) ) then
              if( ext5(i,k-1) .or. ext5(i,k+1) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
                  a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                                 max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
                  a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                                 max(a4(1,i,k), pmp_2, lac_2) )
              endif
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)==12 ) then
       do i=i1,i2
          if( extm(i,k) ) then
              a4(2,i,k) = a4(1,i,k)
              a4(3,i,k) = a4(1,i,k)
              a4(4,i,k) = 0.
          else        ! not a local extremum
            a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
! Check within the smooth region if subgrid profile is non-monotonic
            if( abs(a4(4,i,k)) > abs(a4(2,i,k)-a4(3,i,k)) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
              a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                             max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
              a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                             max(a4(1,i,k), pmp_2, lac_2) )
              a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
            endif
          endif
       enddo
     elseif ( abs(kord)==13 ) then
       do i=i1,i2
          if( ext6(i,k) ) then
             if ( ext6(i,k-1) .and. ext6(i,k+1) ) then
! grid-scale 2-delta-z wave detected
                 a4(2,i,k) = a4(1,i,k)
                 a4(3,i,k) = a4(1,i,k)
             endif
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)==14 ) then

       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo

     elseif ( abs(kord)==15 ) then   ! Revised abs(kord)=9 scheme
       do i=i1,i2
          if ( ext5(i,k) .and. ext5(i,k-1) ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
          else if ( ext5(i,k) .and. ext5(i,k+1) ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
          else if ( ext5(i,k) .and. a4(1,i,k)<qmin ) then
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
          elseif( ext6(i,k) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
              a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                             max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
              a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                             max(a4(1,i,k), pmp_2, lac_2) )
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)==16 ) then
       do i=i1,i2
          if( ext5(i,k) ) then
             if ( ext5(i,k-1) .or. ext5(i,k+1) ) then
                 a4(2,i,k) = a4(1,i,k)
                 a4(3,i,k) = a4(1,i,k)
             elseif ( ext6(i,k-1) .or. ext6(i,k+1) ) then
                 ! Left  edges
                 pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                 lac_1 = pmp_1 + 1.5*gam(i,k+2)
                 a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),   &
                                     max(a4(1,i,k), pmp_1, lac_1) )
                 ! Right edges
                 pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                 lac_2 = pmp_2 - 1.5*gam(i,k-1)
                 a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),    &
                                     max(a4(1,i,k), pmp_2, lac_2) )
             endif
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)<16 ) then ! kord = 11, 13
       do i=i1,i2
         if ( ext5(i,k) .and. (ext5(i,k-1).or.ext5(i,k+1).or.a4(1,i,k)<qmin) ) then
! Noisy region:
              a4(2,i,k) = a4(1,i,k)
              a4(3,i,k) = a4(1,i,k)
              a4(4,i,k) = 0.
         else
              a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
         endif
       enddo
     endif

! Additional constraint to ensure positivity
     if ( iv==0 ) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 0)

  enddo      ! k-loop

!----------------------------------
! Bottom layer subgrid constraints:
!----------------------------------
  if ( iv==0 ) then
     do i=i1,i2
        a4(3,i,km) = max(0., a4(3,i,km))
     enddo
  elseif ( iv .eq. -1 ) then
      do i=i1,i2
         if ( a4(3,i,km)*a4(1,i,km) <= 0. )  a4(3,i,km) = 0.
      enddo
  endif

  do k=km-1,km
     do i=i1,i2
        a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
     enddo
     if(k==(km-1)) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 2)
     if(k== km   ) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 1)
  enddo

 end subroutine scalar_profile_old

!>@brief The subroutine 'cs_profile' performs the optimized vertical profile reconstruction:
!>@date April 2008
!>@author S. J. Lin, NOAA/GFDL
 subroutine cs_profile( a4, delp, km, i1, i2, iv, kord, qs )
! Optimized vertical profile reconstruction:
! Latest: Apr 2008 S.-J. Lin, NOAA/GFDL
 integer, intent(in):: i1, i2
 integer, intent(in):: km      !< vertical dimension
 integer, intent(in):: iv      !< iv =-1: winds
                               !< iv = 0: positive definite scalars
                               !< iv = 1: others
 integer, intent(in):: kord
 real, intent(in)   :: delp(i1:i2,km)     !< layer pressure thickness
 real, intent(inout):: a4(4,i1:i2,km)     !< Interpolated values

 real, optional, intent(in) ::   qs(i1:i2)

!-----------------------------------------------------------------------
 logical, dimension(i1:i2,km):: extm, ext5, ext6
 real  gam(i1:i2,km)
 real    q(i1:i2,km+1)
 real   d4(i1:i2)
 real   bet, a_bot, grat
 real   pmp_1, lac_1, pmp_2, lac_2, x0, x1
 integer i, k, im

 if ( iv .eq. -2 ) then
      if (.not. present(qs)) call mpp_error (FATAL, 'fv_mapz::scalar_profile - qs is not present')
      do i=i1,i2
         gam(i,2) = 0.5
           q(i,1) = 1.5*a4(1,i,1)
      enddo
      do k=2,km-1
         do i=i1, i2
                  grat = delp(i,k-1) / delp(i,k)
                   bet =  2. + grat + grat - gam(i,k)
                q(i,k) = (3.*(a4(1,i,k-1)+a4(1,i,k)) - q(i,k-1))/bet
            gam(i,k+1) = grat / bet
         enddo
      enddo
      do i=i1,i2
            grat = delp(i,km-1) / delp(i,km)
         q(i,km) = (3.*(a4(1,i,km-1)+a4(1,i,km)) - grat*qs(i) - q(i,km-1)) /  &
                   (2. + grat + grat - gam(i,km))
         q(i,km+1) = qs(i)
      enddo
      do k=km-1,1,-1
        do i=i1,i2
           q(i,k) = q(i,k) - gam(i,k+1)*q(i,k+1)
        enddo
      enddo
 else
  do i=i1,i2
         grat = delp(i,2) / delp(i,1)   ! grid ratio
          bet = grat*(grat+0.5)
       q(i,1) = ( (grat+grat)*(grat+1.)*a4(1,i,1) + a4(1,i,2) ) / bet
     gam(i,1) = ( 1. + grat*(grat+1.5) ) / bet
  enddo

  do k=2,km
     do i=i1,i2
           d4(i) = delp(i,k-1) / delp(i,k)
             bet =  2. + d4(i) + d4(i) - gam(i,k-1)
          q(i,k) = ( 3.*(a4(1,i,k-1)+d4(i)*a4(1,i,k)) - q(i,k-1) )/bet
        gam(i,k) = d4(i) / bet
     enddo
  enddo

  do i=i1,i2
         a_bot = 1. + d4(i)*(d4(i)+1.5)
     q(i,km+1) = (2.*d4(i)*(d4(i)+1.)*a4(1,i,km)+a4(1,i,km-1)-a_bot*q(i,km))  &
               / ( d4(i)*(d4(i)+0.5) - a_bot*gam(i,km) )
  enddo

  do k=km,1,-1
     do i=i1,i2
        q(i,k) = q(i,k) - gam(i,k)*q(i,k+1)
     enddo
  enddo
 endif
!----- Perfectly linear scheme --------------------------------
 if ( abs(kord) > 16 ) then
  do k=1,km
     do i=i1,i2
        a4(2,i,k) = q(i,k  )
        a4(3,i,k) = q(i,k+1)
        a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
     enddo
  enddo
  return
 endif
!----- Perfectly linear scheme --------------------------------

!------------------
! Apply constraints
!------------------
  im = i2 - i1 + 1

! Apply *large-scale* constraints
  do i=i1,i2
     q(i,2) = min( q(i,2), max(a4(1,i,1), a4(1,i,2)) )
     q(i,2) = max( q(i,2), min(a4(1,i,1), a4(1,i,2)) )
  enddo

  do k=2,km
     do i=i1,i2
        gam(i,k) = a4(1,i,k) - a4(1,i,k-1)
     enddo
  enddo

! Interior:
  do k=3,km-1
     do i=i1,i2
        if ( gam(i,k-1)*gam(i,k+1)>0. ) then
! Apply large-scale constraint to ALL fields if not local max/min
             q(i,k) = min( q(i,k), max(a4(1,i,k-1),a4(1,i,k)) )
             q(i,k) = max( q(i,k), min(a4(1,i,k-1),a4(1,i,k)) )
        else
          if ( gam(i,k-1) > 0. ) then
! There exists a local max
               q(i,k) = max(q(i,k), min(a4(1,i,k-1),a4(1,i,k)))
          else
! There exists a local min
                 q(i,k) = min(q(i,k), max(a4(1,i,k-1),a4(1,i,k)))
               if ( iv==0 ) q(i,k) = max(0., q(i,k))
          endif
        endif
     enddo
  enddo

! Bottom:
  do i=i1,i2
     q(i,km) = min( q(i,km), max(a4(1,i,km-1), a4(1,i,km)) )
     q(i,km) = max( q(i,km), min(a4(1,i,km-1), a4(1,i,km)) )
  enddo

  do k=1,km
     do i=i1,i2
        a4(2,i,k) = q(i,k  )
        a4(3,i,k) = q(i,k+1)
     enddo
  enddo

  do k=1,km
     if ( k==1 .or. k==km ) then
       do i=i1,i2
          extm(i,k) = (a4(2,i,k)-a4(1,i,k)) * (a4(3,i,k)-a4(1,i,k)) > 0.
       enddo
     else
       do i=i1,i2
          extm(i,k) = gam(i,k)*gam(i,k+1) < 0.
       enddo
     endif
     if ( abs(kord) > 9 ) then
       do i=i1,i2
          x0 = 2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k))
          x1 = abs(a4(2,i,k)-a4(3,i,k))
          a4(4,i,k) = 3.*x0
          ext5(i,k) = abs(x0) > x1
          ext6(i,k) = abs(a4(4,i,k)) > x1
       enddo
     endif
  enddo

!---------------------------
! Apply subgrid constraints:
!---------------------------
! f(s) = AL + s*[(AR-AL) + A6*(1-s)]         ( 0 <= s  <= 1 )
! Top 2 and bottom 2 layers always use monotonic mapping

  if ( iv==0 ) then
     do i=i1,i2
        a4(2,i,1) = max(0., a4(2,i,1))
     enddo
  elseif ( iv==-1 ) then
      do i=i1,i2
         if ( a4(2,i,1)*a4(1,i,1) <= 0. ) a4(2,i,1) = 0.
      enddo
  elseif ( iv==2 ) then
     do i=i1,i2
        a4(2,i,1) = a4(1,i,1)
        a4(3,i,1) = a4(1,i,1)
        a4(4,i,1) = 0.
     enddo
  endif

  if ( iv/=2 ) then
     do i=i1,i2
        a4(4,i,1) = 3.*(2.*a4(1,i,1) - (a4(2,i,1)+a4(3,i,1)))
     enddo
     call cs_limiters(im, extm(i1,1), a4(1,i1,1), 1)
  endif

! k=2
   do i=i1,i2
      a4(4,i,2) = 3.*(2.*a4(1,i,2) - (a4(2,i,2)+a4(3,i,2)))
   enddo
   call cs_limiters(im, extm(i1,2), a4(1,i1,2), 2)

!-------------------------------------
! Huynh's 2nd constraint for interior:
!-------------------------------------
  do k=3,km-2
     if ( abs(kord)<9 ) then
       do i=i1,i2
! Left  edges
          pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
          lac_1 = pmp_1 + 1.5*gam(i,k+2)
          a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),   &
                                         max(a4(1,i,k), pmp_1, lac_1) )
! Right edges
          pmp_2 = a4(1,i,k) + 2.*gam(i,k)
          lac_2 = pmp_2 - 1.5*gam(i,k-1)
          a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),    &
                                         max(a4(1,i,k), pmp_2, lac_2) )

          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo

     elseif ( abs(kord)==9 ) then
       do i=i1,i2
          if ( extm(i,k) .and. extm(i,k-1) ) then  ! c90_mp122
! grid-scale 2-delta-z wave detected
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
          else if ( extm(i,k) .and. extm(i,k+1) ) then  ! c90_mp122
! grid-scale 2-delta-z wave detected
               a4(2,i,k) = a4(1,i,k)
               a4(3,i,k) = a4(1,i,k)
               a4(4,i,k) = 0.
          else
            a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
! Check within the smooth region if subgrid profile is non-monotonic
            if( abs(a4(4,i,k)) > abs(a4(2,i,k)-a4(3,i,k)) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
              a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                             max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
              a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                             max(a4(1,i,k), pmp_2, lac_2) )
              a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
            endif
          endif
       enddo
     elseif ( abs(kord)==10 ) then
       do i=i1,i2
          if( ext5(i,k) ) then
              if( ext5(i,k-1) .or. ext5(i,k+1) ) then
                   a4(2,i,k) = a4(1,i,k)
                   a4(3,i,k) = a4(1,i,k)
              elseif ( ext6(i,k-1) .or. ext6(i,k+1) ) then
                   pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                   lac_1 = pmp_1 + 1.5*gam(i,k+2)
                   a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                                  max(a4(1,i,k), pmp_1, lac_1) )
                   pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                   lac_2 = pmp_2 - 1.5*gam(i,k-1)
                   a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                                  max(a4(1,i,k), pmp_2, lac_2) )
              endif
          elseif( ext6(i,k) ) then
              if( ext5(i,k-1) .or. ext5(i,k+1) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
                  a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                                 max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
                  a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                                 max(a4(1,i,k), pmp_2, lac_2) )
              endif
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)==12 ) then
       do i=i1,i2
          if( extm(i,k) ) then
! grid-scale 2-delta-z wave detected
              a4(2,i,k) = a4(1,i,k)
              a4(3,i,k) = a4(1,i,k)
              a4(4,i,k) = 0.
          else        ! not a local extremum
            a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
! Check within the smooth region if subgrid profile is non-monotonic
            if( abs(a4(4,i,k)) > abs(a4(2,i,k)-a4(3,i,k)) ) then
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
              a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                             max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
              a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                             max(a4(1,i,k), pmp_2, lac_2) )
              a4(4,i,k) = 6.*a4(1,i,k) - 3.*(a4(2,i,k)+a4(3,i,k))
            endif
          endif
       enddo
     elseif ( abs(kord)==13 ) then
       do i=i1,i2
          if( ext6(i,k) ) then
             if ( ext6(i,k-1) .and. ext6(i,k+1) ) then
! grid-scale 2-delta-z wave detected
                 a4(2,i,k) = a4(1,i,k)
                 a4(3,i,k) = a4(1,i,k)
             endif
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)==14 ) then

       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo

     elseif ( abs(kord)==15 ) then   ! revised kord=9 scehem
       do i=i1,i2
          if ( ext5(i,k) ) then  ! c90_mp122
             if ( ext5(i,k-1) .or. ext5(i,k+1) ) then  ! c90_mp122
! grid-scale 2-delta-z wave detected
                  a4(2,i,k) = a4(1,i,k)
                  a4(3,i,k) = a4(1,i,k)
             endif
          elseif( ext6(i,k) ) then
! Check within the smooth region if subgrid profile is non-monotonic
                  pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                  lac_1 = pmp_1 + 1.5*gam(i,k+2)
              a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),  &
                                             max(a4(1,i,k), pmp_1, lac_1) )
                  pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                  lac_2 = pmp_2 - 1.5*gam(i,k-1)
              a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),  &
                                             max(a4(1,i,k), pmp_2, lac_2) )
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     elseif ( abs(kord)==16 ) then
       do i=i1,i2
          if( ext5(i,k) ) then
             if ( ext5(i,k-1) .or. ext5(i,k+1) ) then
                 a4(2,i,k) = a4(1,i,k)
                 a4(3,i,k) = a4(1,i,k)
             elseif ( ext6(i,k-1) .or. ext6(i,k+1) ) then
                 ! Left  edges
                 pmp_1 = a4(1,i,k) - 2.*gam(i,k+1)
                 lac_1 = pmp_1 + 1.5*gam(i,k+2)
                 a4(2,i,k) = min(max(a4(2,i,k), min(a4(1,i,k), pmp_1, lac_1)),   &
                                     max(a4(1,i,k), pmp_1, lac_1) )
                 ! Right edges
                 pmp_2 = a4(1,i,k) + 2.*gam(i,k)
                 lac_2 = pmp_2 - 1.5*gam(i,k-1)
                 a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), pmp_2, lac_2)),    &
                                     max(a4(1,i,k), pmp_2, lac_2) )
             endif
          endif
       enddo
       do i=i1,i2
          a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
       enddo
     else      ! kord = 11
       do i=i1,i2
         if ( ext5(i,k) .and. (ext5(i,k-1) .or. ext5(i,k+1)) ) then
! Noisy region:
              a4(2,i,k) = a4(1,i,k)
              a4(3,i,k) = a4(1,i,k)
              a4(4,i,k) = 0.
         else
              a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
         endif
       enddo
     endif

! Additional constraint to ensure positivity
     if ( iv==0 ) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 0)

  enddo      ! k-loop

!----------------------------------
! Bottom layer subgrid constraints:
!----------------------------------
  if ( iv==0 ) then
     do i=i1,i2
        a4(3,i,km) = max(0., a4(3,i,km))
     enddo
  elseif ( iv .eq. -1 ) then
      do i=i1,i2
         if ( a4(3,i,km)*a4(1,i,km) <= 0. )  a4(3,i,km) = 0.
      enddo
  endif

  do k=km-1,km
     do i=i1,i2
        a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
     enddo
     if(k==(km-1)) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 2)
     if(k== km   ) call cs_limiters(im, extm(i1,k), a4(1,i1,k), 1)
  enddo

 end subroutine cs_profile


 subroutine cs_limiters(im, extm, a4, iv)
 integer, intent(in) :: im
 integer, intent(in) :: iv
 logical, intent(in) :: extm(im)
 real , intent(inout) :: a4(4,im)   !< PPM array
! LOCAL VARIABLES:
 real  da1, da2, a6da
 integer i

 if ( iv==0 ) then
! Positive definite constraint
    do i=1,im
    if( a4(1,i)<=0.) then
        a4(2,i) = a4(1,i)
        a4(3,i) = a4(1,i)
        a4(4,i) = 0.
    else
      if( abs(a4(3,i)-a4(2,i)) < -a4(4,i) ) then
         if( (a4(1,i)+0.25*(a4(3,i)-a4(2,i))**2/a4(4,i)+a4(4,i)*r12) < 0. ) then
! local minimum is negative
             if( a4(1,i)<a4(3,i) .and. a4(1,i)<a4(2,i) ) then
                 a4(3,i) = a4(1,i)
                 a4(2,i) = a4(1,i)
                 a4(4,i) = 0.
             elseif( a4(3,i) > a4(2,i) ) then
                 a4(4,i) = 3.*(a4(2,i)-a4(1,i))
                 a4(3,i) = a4(2,i) - a4(4,i)
             else
                 a4(4,i) = 3.*(a4(3,i)-a4(1,i))
                 a4(2,i) = a4(3,i) - a4(4,i)
             endif
         endif
      endif
    endif
    enddo
 elseif ( iv==1 ) then
    do i=1,im
      if( (a4(1,i)-a4(2,i))*(a4(1,i)-a4(3,i))>=0. ) then
         a4(2,i) = a4(1,i)
         a4(3,i) = a4(1,i)
         a4(4,i) = 0.
      else
         da1  = a4(3,i) - a4(2,i)
         da2  = da1**2
         a6da = a4(4,i)*da1
         if(a6da < -da2) then
            a4(4,i) = 3.*(a4(2,i)-a4(1,i))
            a4(3,i) = a4(2,i) - a4(4,i)
         elseif(a6da > da2) then
            a4(4,i) = 3.*(a4(3,i)-a4(1,i))
            a4(2,i) = a4(3,i) - a4(4,i)
         endif
      endif
    enddo
 else
! Standard PPM constraint
    do i=1,im
      if( extm(i) ) then
         a4(2,i) = a4(1,i)
         a4(3,i) = a4(1,i)
         a4(4,i) = 0.
      else
         da1  = a4(3,i) - a4(2,i)
         da2  = da1**2
         a6da = a4(4,i)*da1
         if(a6da < -da2) then
            a4(4,i) = 3.*(a4(2,i)-a4(1,i))
            a4(3,i) = a4(2,i) - a4(4,i)
         elseif(a6da > da2) then
            a4(4,i) = 3.*(a4(3,i)-a4(1,i))
            a4(2,i) = a4(3,i) - a4(4,i)
         endif
      endif
    enddo
 endif
 end subroutine cs_limiters



 subroutine ppm_profile(a4, delp, km, i1, i2, iv, kord)

! INPUT PARAMETERS:
 integer, intent(in):: iv      !< iv =-1: winds iv = 0: positive definite scalars iv = 1: others iv = 2: temp (if remap_t) and w (iv=-2)
 integer, intent(in):: i1      !< Starting longitude
 integer, intent(in):: i2      !< Finishing longitude
 integer, intent(in):: km      !< Vertical dimension
 integer, intent(in):: kord    !< Order (or more accurately method no.):
                               !
 real , intent(in):: delp(i1:i2,km)     !< Layer pressure thickness

! !INPUT/OUTPUT PARAMETERS:
 real , intent(inout):: a4(4,i1:i2,km)  !< Interpolated values

! DESCRIPTION:
!
!   Perform the piecewise parabolic reconstruction
!
! !REVISION HISTORY:
! S.-J. Lin   revised at GFDL 2007
!-----------------------------------------------------------------------
! local arrays:
      real    dc(i1:i2,km)
      real    h2(i1:i2,km)
      real  delq(i1:i2,km)
      real   df2(i1:i2,km)
      real    d4(i1:i2,km)

! local scalars:
      integer i, k, km1, lmt, it
      real  fac
      real  a1, a2, c1, c2, c3, d1, d2
      real  qm, dq, lac, qmp, pmp

      km1 = km - 1
       it = i2 - i1 + 1

      do k=2,km
         do i=i1,i2
            delq(i,k-1) =   a4(1,i,k) - a4(1,i,k-1)
              d4(i,k  ) = delp(i,k-1) + delp(i,k)
         enddo
      enddo

      do k=2,km1
         do i=i1,i2
                 c1  = (delp(i,k-1)+0.5*delp(i,k))/d4(i,k+1)
                 c2  = (delp(i,k+1)+0.5*delp(i,k))/d4(i,k)
            df2(i,k) = delp(i,k)*(c1*delq(i,k) + c2*delq(i,k-1)) /      &
                                    (d4(i,k)+delp(i,k+1))
            dc(i,k) = sign( min(abs(df2(i,k)),              &
                            max(a4(1,i,k-1),a4(1,i,k),a4(1,i,k+1))-a4(1,i,k),  &
                  a4(1,i,k)-min(a4(1,i,k-1),a4(1,i,k),a4(1,i,k+1))), df2(i,k) )
         enddo
      enddo

!-----------------------------------------------------------
! 4th order interpolation of the provisional cell edge value
!-----------------------------------------------------------

      do k=3,km1
         do i=i1,i2
            c1 = delq(i,k-1)*delp(i,k-1) / d4(i,k)
            a1 = d4(i,k-1) / (d4(i,k) + delp(i,k-1))
            a2 = d4(i,k+1) / (d4(i,k) + delp(i,k))
            a4(2,i,k) = a4(1,i,k-1) + c1 + 2./(d4(i,k-1)+d4(i,k+1)) *    &
                      ( delp(i,k)*(c1*(a1 - a2)+a2*dc(i,k-1)) -          &
                        delp(i,k-1)*a1*dc(i,k  ) )
         enddo
      enddo

!     if(km>8 .and. kord>4) call steepz(i1, i2, km, a4, df2, dc, delq, delp, d4)

! Area preserving cubic with 2nd deriv. = 0 at the boundaries
! Top
      do i=i1,i2
         d1 = delp(i,1)
         d2 = delp(i,2)
         qm = (d2*a4(1,i,1)+d1*a4(1,i,2)) / (d1+d2)
         dq = 2.*(a4(1,i,2)-a4(1,i,1)) / (d1+d2)
         c1 = 4.*(a4(2,i,3)-qm-d2*dq) / ( d2*(2.*d2*d2+d1*(d2+3.*d1)) )
         c3 = dq - 0.5*c1*(d2*(5.*d1+d2)-3.*d1*d1)
         a4(2,i,2) = qm - 0.25*c1*d1*d2*(d2+3.*d1)
! Top edge:
!-------------------------------------------------------
         a4(2,i,1) = d1*(2.*c1*d1**2-c3) + a4(2,i,2)
!-------------------------------------------------------
!        a4(2,i,1) = (12./7.)*a4(1,i,1)-(13./14.)*a4(1,i,2)+(3./14.)*a4(1,i,3)
!-------------------------------------------------------
! No over- and undershoot condition
         a4(2,i,2) = max( a4(2,i,2), min(a4(1,i,1), a4(1,i,2)) )
         a4(2,i,2) = min( a4(2,i,2), max(a4(1,i,1), a4(1,i,2)) )
         dc(i,1) =  0.5*(a4(2,i,2) - a4(1,i,1))
      enddo

! Enforce monotonicity  within the top layer

      if( iv==0 ) then
         do i=i1,i2
            a4(2,i,1) = max(0., a4(2,i,1))
            a4(2,i,2) = max(0., a4(2,i,2))
         enddo
      elseif( iv==-1 ) then
         do i=i1,i2
            if ( a4(2,i,1)*a4(1,i,1) <= 0. ) a4(2,i,1) = 0.
         enddo
      elseif( abs(iv)==2 ) then
         do i=i1,i2
            a4(2,i,1) = a4(1,i,1)
            a4(3,i,1) = a4(1,i,1)
         enddo
      endif

! Bottom
! Area preserving cubic with 2nd deriv. = 0 at the surface
      do i=i1,i2
         d1 = delp(i,km)
         d2 = delp(i,km1)
         qm = (d2*a4(1,i,km)+d1*a4(1,i,km1)) / (d1+d2)
         dq = 2.*(a4(1,i,km1)-a4(1,i,km)) / (d1+d2)
         c1 = (a4(2,i,km1)-qm-d2*dq) / (d2*(2.*d2*d2+d1*(d2+3.*d1)))
         c3 = dq - 2.0*c1*(d2*(5.*d1+d2)-3.*d1*d1)
         a4(2,i,km) = qm - c1*d1*d2*(d2+3.*d1)
! Bottom edge:
!-----------------------------------------------------
         a4(3,i,km) = d1*(8.*c1*d1**2-c3) + a4(2,i,km)
!        dc(i,km) = 0.5*(a4(3,i,km) - a4(1,i,km))
!-----------------------------------------------------
!        a4(3,i,km) = (12./7.)*a4(1,i,km)-(13./14.)*a4(1,i,km-1)+(3./14.)*a4(1,i,km-2)
! No over- and under-shoot condition
         a4(2,i,km) = max( a4(2,i,km), min(a4(1,i,km), a4(1,i,km1)) )
         a4(2,i,km) = min( a4(2,i,km), max(a4(1,i,km), a4(1,i,km1)) )
         dc(i,km) = 0.5*(a4(1,i,km) - a4(2,i,km))
      enddo


! Enforce constraint on the "slope" at the surface

#ifdef BOT_MONO
      do i=i1,i2
         a4(4,i,km) = 0
         if( a4(3,i,km) * a4(1,i,km) <= 0. ) a4(3,i,km) = 0.
         d1 = a4(1,i,km) - a4(2,i,km)
         d2 = a4(3,i,km) - a4(1,i,km)
         if ( d1*d2 < 0. ) then
              a4(2,i,km) = a4(1,i,km)
              a4(3,i,km) = a4(1,i,km)
         else
              dq = sign(min(abs(d1),abs(d2),0.5*abs(delq(i,km-1))), d1)
              a4(2,i,km) = a4(1,i,km) - dq
              a4(3,i,km) = a4(1,i,km) + dq
         endif
      enddo
#else
      if( iv==0 ) then
          do i=i1,i2
             a4(2,i,km) = max(0.,a4(2,i,km))
             a4(3,i,km) = max(0.,a4(3,i,km))
          enddo
      elseif( iv<0 ) then
          do i=i1,i2
             if( a4(1,i,km)*a4(3,i,km) <= 0. )  a4(3,i,km) = 0.
          enddo
      endif
#endif

   do k=1,km1
      do i=i1,i2
         a4(3,i,k) = a4(2,i,k+1)
      enddo
   enddo

!-----------------------------------------------------------
! f(s) = AL + s*[(AR-AL) + A6*(1-s)]         ( 0 <= s  <= 1 )
!-----------------------------------------------------------
! Top 2 and bottom 2 layers always use monotonic mapping
      do k=1,2
         do i=i1,i2
            a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
         enddo
         call ppm_limiters(dc(i1,k), a4(1,i1,k), it, 0)
      enddo

      if(kord >= 7) then
!-----------------------
! Huynh's 2nd constraint
!-----------------------
      do k=2,km1
         do i=i1,i2
! Method#1
!           h2(i,k) = delq(i,k) - delq(i,k-1)
! Method#2 - better
            h2(i,k) = 2.*(dc(i,k+1)/delp(i,k+1) - dc(i,k-1)/delp(i,k-1))  &
                     / ( delp(i,k)+0.5*(delp(i,k-1)+delp(i,k+1)) )        &
                     * delp(i,k)**2
! Method#3
!!!            h2(i,k) = dc(i,k+1) - dc(i,k-1)
         enddo
      enddo

      fac = 1.5           ! original quasi-monotone

      do k=3,km-2
        do i=i1,i2
! Right edges
!        qmp   = a4(1,i,k) + 2.0*delq(i,k-1)
!        lac   = a4(1,i,k) + fac*h2(i,k-1) + 0.5*delq(i,k-1)
!
         pmp   = 2.*dc(i,k)
         qmp   = a4(1,i,k) + pmp
         lac   = a4(1,i,k) + fac*h2(i,k-1) + dc(i,k)
         a4(3,i,k) = min(max(a4(3,i,k), min(a4(1,i,k), qmp, lac)),    &
                                        max(a4(1,i,k), qmp, lac) )
! Left  edges
!        qmp   = a4(1,i,k) - 2.0*delq(i,k)
!        lac   = a4(1,i,k) + fac*h2(i,k+1) - 0.5*delq(i,k)
!
         qmp   = a4(1,i,k) - pmp
         lac   = a4(1,i,k) + fac*h2(i,k+1) - dc(i,k)
         a4(2,i,k) = min(max(a4(2,i,k),  min(a4(1,i,k), qmp, lac)),   &
                     max(a4(1,i,k), qmp, lac))
!-------------
! Recompute A6
!-------------
         a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
        enddo
! Additional constraint to ensure positivity when kord=7
         if (iv == 0 .and. kord >= 6 )                      &
             call ppm_limiters(dc(i1,k), a4(1,i1,k), it, 2)
      enddo

      else

         lmt = kord - 3
         lmt = max(0, lmt)
         if (iv == 0) lmt = min(2, lmt)

         do k=3,km-2
            if( kord /= 4) then
              do i=i1,i2
                 a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
              enddo
            endif
            if(kord/=6) call ppm_limiters(dc(i1,k), a4(1,i1,k), it, lmt)
         enddo
      endif

      do k=km1,km
         do i=i1,i2
            a4(4,i,k) = 3.*(2.*a4(1,i,k) - (a4(2,i,k)+a4(3,i,k)))
         enddo
         call ppm_limiters(dc(i1,k), a4(1,i1,k), it, 0)
      enddo

 end subroutine ppm_profile


 subroutine ppm_limiters(dm, a4, itot, lmt)

! INPUT PARAMETERS:
      real , intent(in):: dm(*)     !< Linear slope
      integer, intent(in) :: itot      !< Total Longitudes
      integer, intent(in) :: lmt       !< 0: Standard PPM constraint 1: Improved full monotonicity constraint
                                       !< (Lin) 2: Positive definite constraint
                                       !< 3: do nothing (return immediately)
! INPUT/OUTPUT PARAMETERS:
      real , intent(inout) :: a4(4,*)   !< PPM array AA <-- a4(1,i) AL <-- a4(2,i) AR <-- a4(3,i) A6 <-- a4(4,i)
! LOCAL VARIABLES:
      real  qmp
      real  da1, da2, a6da
      real  fmin
      integer i

! Developer: S.-J. Lin

      if ( lmt == 3 ) return

      if(lmt == 0) then
! Standard PPM constraint
      do i=1,itot
      if(dm(i) == 0.) then
         a4(2,i) = a4(1,i)
         a4(3,i) = a4(1,i)
         a4(4,i) = 0.
      else
         da1  = a4(3,i) - a4(2,i)
         da2  = da1**2
         a6da = a4(4,i)*da1
         if(a6da < -da2) then
            a4(4,i) = 3.*(a4(2,i)-a4(1,i))
            a4(3,i) = a4(2,i) - a4(4,i)
         elseif(a6da > da2) then
            a4(4,i) = 3.*(a4(3,i)-a4(1,i))
            a4(2,i) = a4(3,i) - a4(4,i)
         endif
      endif
      enddo

      elseif (lmt == 1) then

! Improved full monotonicity constraint (Lin 2004)
! Note: no need to provide first guess of A6 <-- a4(4,i)
      do i=1, itot
           qmp = 2.*dm(i)
         a4(2,i) = a4(1,i)-sign(min(abs(qmp),abs(a4(2,i)-a4(1,i))), qmp)
         a4(3,i) = a4(1,i)+sign(min(abs(qmp),abs(a4(3,i)-a4(1,i))), qmp)
         a4(4,i) = 3.*( 2.*a4(1,i) - (a4(2,i)+a4(3,i)) )
      enddo

      elseif (lmt == 2) then

! Positive definite constraint
      do i=1,itot
      if( abs(a4(3,i)-a4(2,i)) < -a4(4,i) ) then
      fmin = a4(1,i)+0.25*(a4(3,i)-a4(2,i))**2/a4(4,i)+a4(4,i)*r12
         if( fmin < 0. ) then
         if(a4(1,i)<a4(3,i) .and. a4(1,i)<a4(2,i)) then
            a4(3,i) = a4(1,i)
            a4(2,i) = a4(1,i)
            a4(4,i) = 0.
         elseif(a4(3,i) > a4(2,i)) then
            a4(4,i) = 3.*(a4(2,i)-a4(1,i))
            a4(3,i) = a4(2,i) - a4(4,i)
         else
            a4(4,i) = 3.*(a4(3,i)-a4(1,i))
            a4(2,i) = a4(3,i) - a4(4,i)
         endif
         endif
      endif
      enddo

      endif

 end subroutine ppm_limiters



 subroutine steepz(i1, i2, km, a4, df2, dm, dq, dp, d4)
 integer, intent(in) :: km, i1, i2
   real , intent(in) ::  dp(i1:i2,km)       !< Grid size
   real , intent(in) ::  dq(i1:i2,km)       !< Backward diff of q
   real , intent(in) ::  d4(i1:i2,km)       !< Backward sum:  dp(k)+ dp(k-1)
   real , intent(in) :: df2(i1:i2,km)       !< First guess mismatch
   real , intent(in) ::  dm(i1:i2,km)       !< Monotonic mismatch
! INPUT/OUTPUT PARAMETERS:
      real , intent(inout) ::  a4(4,i1:i2,km)  !<First guess/steepened
! LOCAL VARIABLES:
      integer i, k
      real  alfa(i1:i2,km)
      real     f(i1:i2,km)
      real   rat(i1:i2,km)
      real   dg2

! Compute ratio of dq/dp
      do k=2,km
         do i=i1,i2
            rat(i,k) = dq(i,k-1) / d4(i,k)
         enddo
      enddo

! Compute F
      do k=2,km-1
         do i=i1,i2
            f(i,k) =   (rat(i,k+1) - rat(i,k))                          &
                     / ( dp(i,k-1)+dp(i,k)+dp(i,k+1) )
         enddo
      enddo

      do k=3,km-2
         do i=i1,i2
         if(f(i,k+1)*f(i,k-1)<0. .and. df2(i,k)/=0.) then
            dg2 = (f(i,k+1)-f(i,k-1))*((dp(i,k+1)-dp(i,k-1))**2          &
                   + d4(i,k)*d4(i,k+1) )
            alfa(i,k) = max(0., min(0.5, -0.1875*dg2/df2(i,k)))
         else
            alfa(i,k) = 0.
         endif
         enddo
      enddo

      do k=4,km-2
         do i=i1,i2
            a4(2,i,k) = (1.-alfa(i,k-1)-alfa(i,k)) * a4(2,i,k) +         &
                        alfa(i,k-1)*(a4(1,i,k)-dm(i,k))    +             &
                        alfa(i,k)*(a4(1,i,k-1)+dm(i,k-1))
         enddo
      enddo

 end subroutine steepz

!>@brief The subroutine 'rst_remap' remaps all variables required for a restart.
!>@details npz_restart /= npz (i.e., when the number of vertical levels is
!! changed at restart)
 subroutine rst_remap(km, kn, is,ie,js,je, isd,ied,jsd,jed, nq, ntp, &
                      delp_r, u_r, v_r, w_r, delz_r, pt_r, q_r, qdiag_r, &
                      delp,   u,   v,   w,   delz,   pt,   q,   qdiag,   &
                      ak_r, bk_r, ptop, ak, bk, hydrostatic, make_nh, &
                      domain, square_domain)
!------------------------------------
! Assuming hybrid sigma-P coordinate:
!------------------------------------
! INPUT PARAMETERS:
  integer, intent(in):: km                    !< Restart z-dimension
  integer, intent(in):: kn                    !< Run time dimension
  integer, intent(in):: nq, ntp               !< Number of tracers (including H2O)
  integer, intent(in):: is,ie,isd,ied         !< Starting & ending X-Dir index
  integer, intent(in):: js,je,jsd,jed         !< Starting & ending Y-Dir index
  logical, intent(in):: hydrostatic, make_nh, square_domain
  real, intent(IN) :: ptop
  real, intent(in) :: ak_r(km+1)
  real, intent(in) :: bk_r(km+1)
  real, intent(in) :: ak(kn+1)
  real, intent(in) :: bk(kn+1)
  real, intent(in):: delp_r(is:ie,js:je,km) !< Pressure thickness
  real, intent(in)::   u_r(is:ie,  js:je+1,km)   !< u-wind (m/s)
  real, intent(in)::   v_r(is:ie+1,js:je  ,km)   !< v-wind (m/s)
  real, intent(inout)::  pt_r(is:ie,js:je,km)
  real, intent(in)::   w_r(is:ie,js:je,km)
  real, intent(in)::   q_r(is:ie,js:je,km,1:ntp)
  real, intent(in)::   qdiag_r(is:ie,js:je,km,ntp+1:nq)
  real, intent(inout)::delz_r(is:ie,js:je,km)
  type(domain2d), intent(INOUT) :: domain
! Output:
  real, intent(out):: delp(isd:ied,jsd:jed,kn) !< Pressure thickness
  real, intent(out)::  u(isd:ied  ,jsd:jed+1,kn)   !< u-wind (m/s)
  real, intent(out)::  v(isd:ied+1,jsd:jed  ,kn)   !< v-wind (m/s)
  real, intent(out)::  w(isd:     ,jsd:     ,1:)   !< Vertical velocity (m/s)
  real, intent(out):: pt(isd:ied  ,jsd:jed  ,kn)   !< Temperature
  real, intent(out):: q(isd:ied,jsd:jed,kn,1:ntp)
  real, intent(out):: qdiag(isd:ied,jsd:jed,kn,ntp+1:nq)
  real, intent(out):: delz(isd:,jsd:,1:)   !< Delta-height (m)
!-----------------------------------------------------------------------
  real r_vir, rgrav
  real ps(isd:ied,jsd:jed)  !< Surface pressure
  real  pe1(is:ie,km+1)
  real  pe2(is:ie,kn+1)
  real  pv1(is:ie+1,km+1)
  real  pv2(is:ie+1,kn+1)

  integer i,j,k , iq
  integer, parameter:: kord=4

#ifdef HYDRO_DELZ_REMAP
  if (is_master() .and. .not. hydrostatic) then
     print*, ''
     print*, ' REMAPPING IC: INITIALIZING DELZ WITH HYDROSTATIC STATE  '
     print*, ''
  endif
#endif

#ifdef HYDRO_DELZ_EXTRAP
  if (is_master() .and. .not. hydrostatic) then
     print*, ''
     print*, ' REMAPPING IC: INITIALIZING DELZ WITH HYDROSTATIC STATE ABOVE INPUT MODEL TOP  '
     print*, ''
  endif
#endif

#ifdef ZERO_W_EXTRAP
  if (is_master() .and. .not. hydrostatic) then
     print*, ''
     print*, ' REMAPPING IC: INITIALIZING W TO ZERO ABOVE INPUT MODEL TOP  '
     print*, ''
  endif
#endif

  r_vir = rvgas/rdgas - 1.
  rgrav = 1./grav

!$OMP parallel do default(none) shared(is,ie,js,je,ps,ak_r)
  do j=js,je
     do i=is,ie
        ps(i,j) = ak_r(1)
     enddo
  enddo

! this OpenMP do-loop setup cannot work in it's current form....
!$OMP parallel do default(none) shared(is,ie,js,je,km,ps,delp_r)
  do j=js,je
     do k=1,km
        do i=is,ie
           ps(i,j) = ps(i,j) + delp_r(i,j,k)
        enddo
     enddo
  enddo

! only one cell is needed
  if ( square_domain ) then
      call mpp_update_domains(ps, domain,  whalo=1, ehalo=1, shalo=1, nhalo=1, complete=.true.)
  else
      call mpp_update_domains(ps, domain, complete=.true.)
  endif

! Compute virtual Temp
!$OMP parallel do default(none) shared(is,ie,js,je,km,pt_r,r_vir,q_r)
  do k=1,km
     do j=js,je
        do i=is,ie
           pt_r(i,j,k) = pt_r(i,j,k) * (1.+r_vir*q_r(i,j,k,1))
        enddo
     enddo
  enddo

!$OMP parallel do default(none) shared(is,ie,js,je,km,ak_r,bk_r,ps,kn,ak,bk,u_r,u,delp, &
!$OMP                                  ntp,nq,hydrostatic,make_nh,w_r,w,delz_r,delp_r,delz, &
!$OMP                                  pt_r,pt,v_r,v,q,q_r,qdiag,qdiag_r) &
!$OMP                          private(pe1,  pe2, pv1, pv2)
  do 6000 j=js,je+1
!------
! map u
!------
     do k=1,km+1
        do i=is,ie
           pe1(i,k) = ak_r(k) + 0.5*bk_r(k)*(ps(i,j-1)+ps(i,j))
        enddo
     enddo

     do k=1,kn+1
        do i=is,ie
           pe2(i,k) = ak(k) + 0.5*bk(k)*(ps(i,j-1)+ps(i,j))
        enddo
     enddo

     call remap_2d(km, pe1, u_r(is:ie,j:j,1:km),       &
                   kn, pe2,   u(is:ie,j:j,1:kn),       &
                   is, ie, -1, kord)

  if ( j /= (je+1) )  then

!---------------
! Hybrid sigma-p
!---------------
     do k=1,km+1
        do i=is,ie
           pe1(i,k) = ak_r(k) + bk_r(k)*ps(i,j)
        enddo
     enddo

     do k=1,kn+1
        do i=is,ie
           pe2(i,k) =   ak(k) + bk(k)*ps(i,j)
        enddo
     enddo

!-------------
! Compute delp
!-------------
      do k=1,kn
         do i=is,ie
            delp(i,j,k) = pe2(i,k+1) - pe2(i,k)
         enddo
      enddo

!----------------
! Map constituents
!----------------
      if( nq /= 0 ) then
          do iq=1,ntp
             call remap_2d(km, pe1, q_r(is:ie,j:j,1:km,iq:iq),  &
                           kn, pe2,   q(is:ie,j:j,1:kn,iq:iq),  &
                           is, ie, 0, kord)
          enddo
          do iq=ntp+1,nq
             call remap_2d(km, pe1, qdiag_r(is:ie,j:j,1:km,iq:iq),  &
                           kn, pe2,   qdiag(is:ie,j:j,1:kn,iq:iq),  &
                           is, ie, 0, kord)
          enddo
      endif

      if ( .not. hydrostatic .and. .not. make_nh) then
! Remap vertical wind:
         call remap_2d(km, pe1, w_r(is:ie,j:j,1:km),       &
                       kn, pe2,   w(is:ie,j:j,1:kn),       &
                       is, ie, -1, kord)

#ifdef ZERO_W_EXTRAP
       do k=1,kn
       do i=is,ie
          if (pe2(i,k) < pe1(i,1)) then
             w(i,j,k) = 0.
          endif
       enddo
       enddo
#endif

#ifndef HYDRO_DELZ_REMAP
! Remap delz for hybrid sigma-p coordinate
         do k=1,km
            do i=is,ie
               delz_r(i,j,k) = -delz_r(i,j,k)/delp_r(i,j,k) ! ="specific volume"/grav
            enddo
         enddo
         call remap_2d(km, pe1, delz_r(is:ie,j:j,1:km),       &
                       kn, pe2,   delz(is:ie,j:j,1:kn),       &
                       is, ie, 1, kord)
         do k=1,kn
            do i=is,ie
               delz(i,j,k) = -delz(i,j,k)*delp(i,j,k)
            enddo
         enddo
#endif
      endif

! Geopotential conserving remap of virtual temperature:
       do k=1,km+1
          do i=is,ie
             pe1(i,k) = log(pe1(i,k))
          enddo
       enddo
       do k=1,kn+1
          do i=is,ie
             pe2(i,k) = log(pe2(i,k))
          enddo
       enddo

       call remap_2d(km, pe1, pt_r(is:ie,j:j,1:km),       &
                     kn, pe2,   pt(is:ie,j:j,1:kn),       &
                     is, ie, 1, kord)

#ifdef HYDRO_DELZ_REMAP
       !initialize delz from the hydrostatic state
       do k=1,kn
       do i=is,ie
          delz(i,j,k) = (rdgas*rgrav)*pt(i,j,k)*(pe2(i,k)-pe2(i,k+1))
       enddo
       enddo
#endif
#ifdef HYDRO_DELZ_EXTRAP
       !initialize delz from the hydrostatic state
       do k=1,kn
       do i=is,ie
          if (pe2(i,k) < pe1(i,1)) then
             delz(i,j,k) = (rdgas*rgrav)*pt(i,j,k)*(pe2(i,k)-pe2(i,k+1))
          endif
       enddo
       enddo
#endif
!------
! map v
!------
       do k=1,km+1
          do i=is,ie+1
             pv1(i,k) = ak_r(k) + 0.5*bk_r(k)*(ps(i-1,j)+ps(i,j))
          enddo
       enddo
       do k=1,kn+1
          do i=is,ie+1
             pv2(i,k) = ak(k) + 0.5*bk(k)*(ps(i-1,j)+ps(i,j))
          enddo
       enddo

       call remap_2d(km, pv1, v_r(is:ie+1,j:j,1:km),       &
                     kn, pv2,   v(is:ie+1,j:j,1:kn),       &
                     is, ie+1, -1, kord)

  endif !(j < je+1)
6000  continue

!$OMP parallel do default(none) shared(is,ie,js,je,kn,pt,r_vir,q)
  do k=1,kn
     do j=js,je
        do i=is,ie
           pt(i,j,k) = pt(i,j,k) / (1.+r_vir*q(i,j,k,1))
        enddo
     enddo
  enddo

 end subroutine rst_remap

!>@brief The subroutine 'mappm' is a general-purpose routine for remapping
!! one set of vertical levels to another.
 subroutine mappm(km, pe1, q1, kn, pe2, q2, i1, i2, iv, kord, ptop, qs)

! IV = 0: constituents
! IV = 1: potential temp
! IV =-1: winds

! Mass flux preserving mapping: q1(im,km) -> q2(im,kn)

! pe1: pressure at layer edges (from model top to bottom surface)
!      in the original vertical coordinate
! pe2: pressure at layer edges (from model top to bottom surface)
!      in the new vertical coordinate

 integer, intent(in):: i1, i2, km, kn, kord, iv
 real, intent(in ):: pe1(i1:i2,km+1), pe2(i1:i2,kn+1) !< pe1: pressure at layer edges from model top to bottom
                                                      !!      surface in the ORIGINAL vertical coordinate
                                                      !< pe2: pressure at layer edges from model top to bottom
                                                      !!      surface in the NEW vertical coordinate
! Mass flux preserving mapping: q1(im,km) -> q2(im,kn)
 real, intent(in )::  q1(i1:i2,km)
 real, intent(out)::  q2(i1:i2,kn)
 real, intent(IN) :: ptop
 real, intent(in ), optional :: qs(i1:i2)
! local
      real dp1(i1:i2,km)
      real a4(4,i1:i2,km)
      integer i, k, l
      integer k0, k1
      real pl, pr, tt, delp, qsum, dpsum, esl

      do k=1,km
         do i=i1,i2
             dp1(i,k) = pe1(i,k+1) - pe1(i,k)
            a4(1,i,k) = q1(i,k)
         enddo
      enddo

      if ( kord >7 ) then
           call  cs_profile( a4, dp1, km, i1, i2, iv, kord, qs=qs )
      else
           call ppm_profile( a4, dp1, km, i1, i2, iv, kord )
      endif

!------------------------------------
! Lowest layer: constant distribution
!------------------------------------
#ifdef NGGPS_SUBMITTED
      do i=i1,i2
         a4(2,i,km) = q1(i,km)
         a4(3,i,km) = q1(i,km)
         a4(4,i,km) = 0.
      enddo
#endif

      do 5555 i=i1,i2
         k0 = 1
      do 555 k=1,kn

         if(pe2(i,k) .le. pe1(i,1)) then
! above old ptop
            q2(i,k) = q1(i,1)
         elseif(pe2(i,k) .ge. pe1(i,km+1)) then
! Entire grid below old ps
            q2(i,k) = q1(i,km)
         else

         do 45 L=k0,km
! locate the top edge at pe2(i,k)
         if( pe2(i,k) .ge. pe1(i,L) .and.        &
             pe2(i,k) .le. pe1(i,L+1)    ) then
             k0 = L
             PL = (pe2(i,k)-pe1(i,L)) / dp1(i,L)
             if(pe2(i,k+1) .le. pe1(i,L+1)) then

! entire new grid is within the original grid
               PR = (pe2(i,k+1)-pe1(i,L)) / dp1(i,L)
               TT = r3*(PR*(PR+PL)+PL**2)
               q2(i,k) = a4(2,i,L) + 0.5*(a4(4,i,L)+a4(3,i,L)  &
                       - a4(2,i,L))*(PR+PL) - a4(4,i,L)*TT
              goto 555
             else
! Fractional area...
              delp = pe1(i,L+1) - pe2(i,k)
              TT   = r3*(1.+PL*(1.+PL))
              qsum = delp*(a4(2,i,L)+0.5*(a4(4,i,L)+            &
                     a4(3,i,L)-a4(2,i,L))*(1.+PL)-a4(4,i,L)*TT)
              dpsum = delp
              k1 = L + 1
             goto 111
             endif
         endif
45       continue

111      continue
         do 55 L=k1,km
         if( pe2(i,k+1) .gt. pe1(i,L+1) ) then

! Whole layer..

            qsum  =  qsum + dp1(i,L)*q1(i,L)
            dpsum = dpsum + dp1(i,L)
         else
           delp = pe2(i,k+1)-pe1(i,L)
           esl  = delp / dp1(i,L)
           qsum = qsum + delp * (a4(2,i,L)+0.5*esl*            &
                 (a4(3,i,L)-a4(2,i,L)+a4(4,i,L)*(1.-r23*esl)) )
          dpsum = dpsum + delp
           k0 = L
           goto 123
         endif
55       continue
        delp = pe2(i,k+1) - pe1(i,km+1)
        if(delp > 0.) then
! Extended below old ps
#ifdef NGGPS_SUBMITTED
           qsum = qsum + delp * a4(3,i,km)    ! not good.
#else
           qsum = qsum + delp * q1(i,km)
#endif
          dpsum = dpsum + delp
        endif
123     q2(i,k) = qsum / dpsum
      endif
555   continue
5555  continue

 end subroutine mappm

!>@brief The subroutine 'moist_cv' computes the FV3-consistent moist heat capacity under constant volume,
!! including the heating capacity of water vapor and condensates.
!>@details See \cite emanuel1994atmospheric for information on variable heat capacities.
 subroutine moist_cv(is,ie, isd,ied, jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                     ice_wat, snowwat, graupel, q, qd, cvm, t1)
  integer, intent(in):: is, ie, isd,ied, jsd,jed, km, nwat, j, k
  integer, intent(in):: sphum, liq_wat, rainwat, ice_wat, snowwat, graupel
  real, intent(in), dimension(isd:ied,jsd:jed,km,nwat):: q
  real, intent(out), dimension(is:ie):: cvm, qd
  real, intent(in), optional:: t1(is:ie)
!
  real, parameter:: t_i0 = 15.
  real, dimension(is:ie):: qv, ql, qs
  integer:: i

  select case (nwat)

   case(1)
     do i=is,ie
        qv(i) = max(q(i,j,k,sphum)  ,0.0)
        cvm(i) = (1.-qv(i))*cv_air + qv(i)*cv_vap
     enddo
   case(2)
     if ( present(t1) ) then  ! Special case for GFS physics
        do i=is,ie
           qd(i) = max(0., q(i,j,k,liq_wat))
           if ( t1(i) > tice ) then
                qs(i) = 0.
           elseif ( t1(i) < tice-t_i0 ) then
                qs(i) = qd(i)
           else
                qs(i) = qd(i)*(tice-t1(i))/t_i0
           endif
           ql(i) = qd(i) - qs(i)
           qv(i) = max(0.,q(i,j,k,sphum))
           cvm(i) = (1.-(qv(i)+qd(i)))*cv_air + qv(i)*cv_vap + ql(i)*c_liq + qs(i)*c_ice
        enddo
     else
        do i=is,ie
           qv(i) = max(q(i,j,k,sphum)  ,0.0)
           qs(i) = max(q(i,j,k,liq_wat),0.0)
           qd(i) = qs(i)
           cvm(i) = (1.-qv(i))*cv_air + qv(i)*cv_vap
        enddo
     endif
  case (3)
     do i=is,ie
        qv(i) = max(q(i,j,k,sphum)  ,0.0)
        ql(i) = max(q(i,j,k,liq_wat),0.0)
        qs(i) = max(q(i,j,k,ice_wat),0.0)
        qd(i) = ql(i) + qs(i)
        cvm(i) = (1.-(qv(i)+qd(i)))*cv_air + qv(i)*cv_vap + ql(i)*c_liq + qs(i)*c_ice
     enddo
  case(4)              ! K_warm_rain with fake ice
     do i=is,ie
        qv(i) = max(q(i,j,k,sphum)  ,0.0)
        ql(i) = max(q(i,j,k,liq_wat),0.0) + max(q(i,j,k,rainwat),0.0)
        cvm(i) = (1.-(qv(i)+qd(i)))*cv_air + qv(i)*cv_vap + qd(i)*c_liq
     enddo
  case(5)
     do i=is,ie
        qv(i) = max(q(i,j,k,sphum)  ,0.0)
        ql(i) = max(q(i,j,k,liq_wat),0.0) + max(q(i,j,k,rainwat),0.0)
        qs(i) = max(q(i,j,k,ice_wat),0.0) + max(q(i,j,k,snowwat),0.0)
        qd(i) = ql(i) + qs(i)
        cvm(i) = (1.-(qv(i)+qd(i)))*cv_air + qv(i)*cv_vap + ql(i)*c_liq + qs(i)*c_ice
     enddo
  case(6:7)
     do i=is,ie
        qv(i) = max(q(i,j,k,sphum)  ,0.0)
        ql(i) = max(q(i,j,k,liq_wat),0.0) + max(q(i,j,k,rainwat),0.0)
        qs(i) = max(q(i,j,k,ice_wat),0.0) + max(q(i,j,k,snowwat),0.0) + max(q(i,j,k,graupel),0.0)
        qd(i) = ql(i) + qs(i)
        cvm(i) = (1.-(qv(i)+qd(i)))*cv_air + qv(i)*cv_vap + ql(i)*c_liq + qs(i)*c_ice
     enddo
  case default
    !call mpp_error (NOTE, 'fv_mapz::moist_cv - using default cv_air')
     do i=is,ie
         qd(i) = 0.
        cvm(i) = cv_air
     enddo
 end select

 end subroutine moist_cv

!>@brief The subroutine 'moist_cp' computes the FV3-consistent moist heat capacity under constant pressure,
!! including the heating capacity of water vapor and condensates.
 subroutine moist_cp(is,ie, isd,ied, jsd,jed, km, j, k, nwat, sphum, liq_wat, rainwat,    &
                     ice_wat, snowwat, graupel, q, qd, cpm, t1)

  integer, intent(in):: is, ie, isd,ied, jsd,jed, km, nwat, j, k
  integer, intent(in):: sphum, liq_wat, rainwat, ice_wat, snowwat, graupel
  real, intent(in), dimension(isd:ied,jsd:jed,km,nwat):: q
  real, intent(out), dimension(is:ie):: cpm, qd
  real, intent(in), optional:: t1(is:ie)
!
  real, parameter:: t_i0 = 15.
  real, dimension(is:ie):: qv, ql, qs
  integer:: i

  select case (nwat)

  case(2)
     if ( present(t1) ) then  ! Special case for GFS physics
        do i=is,ie
           qd(i) = max(0., q(i,j,k,liq_wat))
           if ( t1(i) > tice ) then
                qs(i) = 0.
           elseif ( t1(i) < tice-t_i0 ) then
                qs(i) = qd(i)
           else
                qs(i) = qd(i)*(tice-t1(i))/t_i0
           endif
           ql(i) = qd(i) - qs(i)
           qv(i) = max(0.,q(i,j,k,sphum))
           cpm(i) = (1.-(qv(i)+qd(i)))*cp_air + qv(i)*cp_vapor + ql(i)*c_liq + qs(i)*c_ice
        enddo
     else
     do i=is,ie
        qv(i) = max(0.,q(i,j,k,sphum))
        qs(i) = max(0.,q(i,j,k,liq_wat))
        qd(i) = qs(i)
        cpm(i) = (1.-qv(i))*cp_air + qv(i)*cp_vapor
     enddo
     endif

  case(3)
     do i=is,ie
        qv(i) = q(i,j,k,sphum)
        ql(i) = q(i,j,k,liq_wat)
        qs(i) = q(i,j,k,ice_wat)
        qd(i) = ql(i) + qs(i)
        cpm(i) = (1.-(qv(i)+qd(i)))*cp_air + qv(i)*cp_vapor + ql(i)*c_liq + qs(i)*c_ice
     enddo
  case(4)    ! K_warm_rain scheme with fake ice
     do i=is,ie
        qv(i) = q(i,j,k,sphum)
        qd(i) = q(i,j,k,liq_wat) + q(i,j,k,rainwat)
        cpm(i) = (1.-(qv(i)+qd(i)))*cp_air + qv(i)*cp_vapor + qd(i)*c_liq
     enddo
  case(5)
     do i=is,ie
        qv(i) = q(i,j,k,sphum)
        ql(i) = q(i,j,k,liq_wat) + q(i,j,k,rainwat)
        qs(i) = q(i,j,k,ice_wat) + q(i,j,k,snowwat)
        qd(i) = ql(i) + qs(i)
        cpm(i) = (1.-(qv(i)+qd(i)))*cp_air + qv(i)*cp_vapor + ql(i)*c_liq + qs(i)*c_ice
     enddo
  case(6:7)
     do i=is,ie
        qv(i) = q(i,j,k,sphum)
        ql(i) = q(i,j,k,liq_wat) + q(i,j,k,rainwat)
        qs(i) = q(i,j,k,ice_wat) + q(i,j,k,snowwat) + q(i,j,k,graupel)
        qd(i) = ql(i) + qs(i)
        cpm(i) = (1.-(qv(i)+qd(i)))*cp_air + qv(i)*cp_vapor + ql(i)*c_liq + qs(i)*c_ice
     enddo
  case default
   ! call mpp_error (NOTE, 'fv_mapz::moist_cp - using default cp_air')
     do i=is,ie
        qd(i) = 0.
        cpm(i) = cp_air
     enddo
  end select

 end subroutine moist_cp

!-----------------------------------------------------------------------
!BOP
! !ROUTINE:  map1_gmao --- GMAO Interpolation for vertical re-mapping
!
! !INTERFACE:
  subroutine map1_gmao( km,   pe1,    q1,                 &
                        kn,   pe2,    q2,   i1, i2,       &
                        j,    ibeg, iend, jbeg, jend, akap, gmao_remap, P_MAP, conserv)
      implicit none

! !INPUT PARAMETERS:
      integer, intent(in) :: i1                ! Starting longitude
      integer, intent(in) :: i2                ! Finishing longitude
      real, intent(in) :: akap
      integer, intent(in) :: P_MAP             ! Thermodynamic variable to remap
                                               ! 1:TE-logP  2:PT-PK  3:T-logP
      integer, intent(in) :: gmao_remap        ! 3:cubic  2:quadratic  1:linear
      logical, intent(in) :: conserv
      integer, intent(in) :: j                 ! Current latitude
      integer, intent(in) :: ibeg, iend, jbeg, jend
      integer, intent(in) :: km                ! Original vertical dimension
      integer, intent(in) :: kn                ! Target vertical dimension

      real, intent(in) ::  pe1(i1:i2,km+1)  ! pressure at layer edges
                                               ! (from model top to bottom surface)
                                               ! in the original vertical coordinate
      real, intent(in) ::  pe2(i1:i2,kn+1)  ! pressure at layer edges
                                               ! (from model top to bottom surface)
                                               ! in the new vertical coordinate

      real, intent(in) ::    q1(ibeg:iend,jbeg:jend,km) ! Field input
! !INPUT/OUTPUT PARAMETERS:
      real, intent(inout)::  q2(ibeg:iend,jbeg:jend,kn) ! Field output

! !DESCRIPTION:
!
!     Perform Cubic Interpolation a given latitude
! pe1: pressure at layer edges (from model top to bottom surface)
!      in the original vertical coordinate
! pe2: pressure at layer edges (from model top to bottom surface)
!      in the new vertical coordinate
!
! !REVISION HISTORY:
!    2005.11.14   Takacs    Initial Code
!    2016.07.20   Putman    Modified to make genaric for any thermodynamic variable
!
!EOP
!-----------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
      real       qx(i1:i2,km)
      real   logpl1(i1:i2,km)
      real   logpl2(i1:i2,kn)
      real   dlogp1(i1:i2,km)
      real    vsum1(i1:i2)
      real    vsum2(i1:i2)
      real   am2,am1,ap0,ap1,P,PLP1,PLP0,PLM1,PLM2,DLP0,DLM1,DLM2

      integer i, k, LM2,LM1,LP0,LP1

! Initialization
! --------------

      select case (P_MAP)
      case(1)
       ! Remapping in Log(P)
        do k=1,km
            qx(:,k) = q1(i1:i2,j,k)
        logpl1(:,k) = log( r2*(pe1(:,k)+pe1(:,k+1)) )
        enddo
        do k=1,kn
        logpl2(:,k) = log( r2*(pe2(:,k)+pe2(:,k+1)) )
        enddo
        do k=1,km-1
        dlogp1(:,k) = logpl1(:,k+1)-logpl1(:,k)
        enddo
      case(2)
       ! Remapping in P^KAPPA
        do k=1,km
            qx(:,k) = q1(i1:i2,j,k)
        logpl1(:,k) = exp( akap*log( r2*(pe1(:,k)+pe1(:,k+1))) )
        enddo
        do k=1,kn
        logpl2(:,k) = exp( akap*log( r2*(pe2(:,k)+pe2(:,k+1))) )
        enddo
        do k=1,km-1
        dlogp1(:,k) = logpl1(:,k+1)-logpl1(:,k)
        enddo
      end select

      if (conserv) then
! Compute vertical integral of Input field
! ----------------------------------------
        vsum1(:) = r0
        do i=i1,i2
        do k=1,km
        vsum1(i) = vsum1(i) + qx(i,k)*( pe1(i,k+1)-pe1(i,k) )
        enddo
        vsum1(i) = vsum1(i) / ( pe1(i,km+1)-pe1(i,1) )
        enddo
      endif

! Interpolate field onto target Pressures
! ---------------------------------------
      do i=i1,i2
      do k=1,kn
         LM1 = 1
         LP0 = 1
         do while( LP0.le.km )
            if (logpl1(i,LP0).lt.logpl2(i,k)) then
               LP0 = LP0+1
            else
               exit
            endif
         enddo
         LM1 = max(LP0-1,1)
         LP0 = min(LP0, km)

! Extrapolate Linearly above first model level
! ----------------------------------------------------
         if( LM1.eq.1 .and. LP0.eq.1 ) then
             q2(i,j,k) = qx(i,1) + ( qx(i,2)-qx(i,1) )*( logpl2(i,k)-logpl1(i,1) ) &
                                                      /( logpl1(i,2)-logpl1(i,1) )

! Extrapolate Linearly below last model level
! ---------------------------------------------------
         else if( LM1.eq.km .and. LP0.eq.km ) then
             q2(i,j,k) = qx(i,km) + ( qx(i,km)-qx(i,km-1) )*( logpl2(i,k )-logpl1(i,km  ) ) &
                                                           /( logpl1(i,km)-logpl1(i,km-1) )

! Interpolate Linearly between levels 1 => 2 and km-1 => km
! -----------------------------------------------------------------
         else if( LM1.eq.1 .or. LP0.eq.km ) then
             q2(i,j,k) = qx(i,LP0) + ( qx(i,LM1)-qx(i,LP0) )*( logpl2(i,k  )-logpl1(i,LP0) ) &
                                                            /( logpl1(i,LM1)-logpl1(i,LP0) )
! Interpolate Cubicly between other model levels
! ------------------------------------------------------
         else
              LP1 = LP0+1
              LM2 = LM1-1
             P    = logpl2(i,k)
             PLP1 = logpl1(i,LP1)
             PLP0 = logpl1(i,LP0)
             PLM1 = logpl1(i,LM1)
             PLM2 = logpl1(i,LM2)
             DLP0 = dlogp1(i,LP0)
             DLM1 = dlogp1(i,LM1)
             DLM2 = dlogp1(i,LM2)

           ! Cubic Coefficients
           ! ------------------
             if( gmao_remap .eq. 3 ) then
                 ap1 = (P-PLP0)*(P-PLM1)*(P-PLM2)/( DLP0*(DLP0+DLM1)*(DLP0+DLM1+DLM2) )
                 ap0 = (PLP1-P)*(P-PLM1)*(P-PLM2)/( DLP0*      DLM1 *(     DLM1+DLM2) )
                 am1 = (PLP1-P)*(PLP0-P)*(P-PLM2)/( DLM1*      DLM2 *(DLP0+DLM1     ) )
                 am2 = (PLP1-P)*(PLP0-P)*(PLM1-P)/( DLM2*(DLM1+DLM2)*(DLP0+DLM1+DLM2) )
                 q2(i,j,k) = ap1*qx(i,LP1) + ap0*qx(i,LP0) + am1*qx(i,LM1) + am2*qx(i,LM2)
             endif

           ! Quadratic Coefficients
           ! ----------------------
             if( gmao_remap .eq. 2 ) then
                 ap1 = (P-PLP0)*(P-PLM1)/( (PLP1-PLP0)*(PLP1-PLM1) )
                 ap0 = (PLP1-P)*(P-PLM1)/( (PLP1-PLP0)*(PLP0-PLM1) )
                 am1 = (PLP1-P)*(PLP0-P)/( (PLP1-PLM1)*(PLP0-PLM1) )
                 q2(i,j,k) = ap1*qx(i,LP1) + ap0*qx(i,LP0) + am1*qx(i,LM1)
             endif

           ! Linear Coefficients
           ! -------------------
             if( gmao_remap .eq. 1 ) then
                 q2(i,j,k) = qx(i,LP0) + ( qx(i,LM1)-qx(i,LP0) )*( logpl2(i,k  )-logpl1(i,LP0) ) &
                                                                /( logpl1(i,LM1)-logpl1(i,LP0) )
             endif

         endif

      enddo
      enddo

      if (conserv) then
! Compute vertical integral of Output field
! -----------------------------------------
        vsum2(:) = r0
        do i=i1,i2
        do k=1,kn
        vsum2(i) = vsum2(i) + q2(i,j,k)*( pe2(i,k+1)-pe2(i,k) )
        enddo
        vsum2(i) = vsum2(i) / ( pe2(i,kn+1)-pe2(i,1) )
        enddo
! Adjust Final field to conserve
! ------------------------------
        do i=i1,i2
        do k=1,kn
           q2(i,j,k) = q2(i,j,k) + vsum1(i)-vsum2(i)
        enddo
        enddo
      endif

      return
!EOC
 end subroutine map1_gmao
!-----------------------------------------------------------------------


end module fv_mapz_mod
