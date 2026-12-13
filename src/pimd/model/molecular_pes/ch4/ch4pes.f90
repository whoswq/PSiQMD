!----------------------------------------------------------------
!> MODULE ch4pes provides the subroutines for calculating
!! potential energy, 1st and 2nd derivatives based on given coordinates
!!  -- Cartesian coordinates: ch4_pot_cart
!!  -- Radau coordinates    : ch4_pot_radau
!! all units are a.u.
!!
!! CH4constants.f90 must be compiled together.
!! Currently parameters are [SP2001], atom are C12, H1.
!! Please modify them in CH4constants.f90 if you want to.
!!
!! @see [SP2001] D. Schwenke and H. Partridge, Spectrochimica Acta Part A 57 (2001) 887–895
!! @see [WC2014] X.-G. Wang and T. Carrington Jr., J. Chem. Phys. 141, 154106 (2014)
!----------------------------------------------------------------
module ch4pes
   use pimd_pes_status
   implicit none

   public  :: ch4_pot_cart, ch4_pot_radau
   private :: correction_polynomial

contains
   !-----------------------------------------------------------------
   !> calculate potential energy and 1st and 2nd derivatives for CH4
   !! with Cartesian coordinates
   !!
   !! @param [out] v, potential energy, in a.u.(hartree)
   !! @param [out] dvdx(15), 1st derivatives, in a.u.
   !! @param [out] ddvdxdx(15,15), 2nd derivatives, in a.u.
   !! @param [in] cart(15), cartesian coordinates, in a.u.
   !! @param [in] flag, integer value, 0 - v; 1 - v,dv; 2 - v,dv,ddv
   ! Keep the Cartesian evaluation work arrays local to each invocation.
   recursive subroutine ch4_pot_cart(v, dvdx, ddvdxdx, cart, flag) bind(c, name="ch4_pot_cart_ccall")
      implicit none
      real(8), intent(out) :: v, dvdx(15), ddvdxdx(15,15)
      real(8), intent(in) :: cart(15)
      integer, intent(in) :: flag

      real(8) :: radau(15), drdx(10,15), ddrdxdx(10,15,15)
      real(8) :: dvdr(10), ddvdrdr(10,10)

      ! convert Cartesian coordinates to Radau coordinates
      ! and get the coordinate derivatives if required (flag > 0)
      call ch4_cart_to_radau(radau, drdx, ddrdxdx, cart, flag)
      if (pes_error /= 0) return

      ! calculate potential energy
      ! and derivatives with respect to Radau if required (flag > 0)
      call ch4_pot_radau(v, dvdr, ddvdrdr, radau, flag)

      ! calculate derivatives with respect to Cartesian if required (flag > 0)
      if (flag > 0) then
         call calc_dvdx_from_dvdy(dvdx, ddvdxdx, dvdr, ddvdrdr, drdx, ddrdxdx, 15, 10, flag)
      end if

      return
   end subroutine ch4_pot_cart

   !--------------------------------------------------------------------------
   !> Potential energy with Radau coordinates,
   !! all units are a.u. (angle in radian),
   !! based on the code by Schwenke and Xiaogang Wang.
   !! @see [SP2001] and [WC2014]
   !! @param [out] v, potential energy in hartree
   !! @param [out] dv(10), 1st derivatives
   !! @param [out] ddv(10,10), 2nd derivatives
   !! @param [in] radau, Radau coordinates, 1:4 - lengths, 5:10 - angles
   !! @param [in] flag, output control, 0: only v, 1: v and dv, 2: v,dv and ddv
   recursive subroutine ch4_pot_radau(v, dv, ddv, radau, flag)
      use ch4constants
      implicit none
      !
      !         H       O: the mass center of CH4
      !  H     /        D: the mass center of H4
      !  |\   /  .D     R: the Radau canonical point
      !  | \ /,O'
      !  | ,R-----H     |RD||RD| = |CD||OD|
      !  C'  `.
      !        `H       vector RH = CH - CR
      !
      !     radau(1)  - length RH1
      !     radau(2)  - length RH2
      !     radau(3)  - length RH3
      !     radau(4)  - length RH4
      !     radau(5)  - angle H1RH2
      !     radau(6)  - angle H1RH3
      !     radau(7)  - angle H1RH4
      !     radau(8)  - angle H2RH3
      !     radau(9)  - angle H2RH4
      !     radau(10) - angle H3RH4
      !
      real(8), intent(out) :: v
      real(8), intent(out) :: dv(10)
      real(8), intent(out) :: ddv(10,10)
      real(8), intent(in) :: radau(10)
      integer, intent(in) :: flag

      real(8) :: v0len(4), dv0len(4), ddv0len(4)
      real(8) :: ang(6,4), v0ang(6), dv0ang(6,3), ddv0ang(6,3,3)
      real(8) :: cosa(6), sina(6)
      real(8) :: v0, dv0(10), ddv0(10,10)
      real(8) :: vc, dvc(10), ddvc(10,10)
      integer :: i, j

      ! calculate zero-order function - V0
      do i = 1,4
         call v0length(v0len(i), dv0len(i), ddv0len(i), radau(i), flag)
      end do

      cosa(1:6) = cos(radau(5:10))
      sina(1:6) = sin(radau(5:10))

      ang(1,1:4) = (/ radau(1), radau(2), cosa(1), sina(1) /)
      ang(2,1:4) = (/ radau(1), radau(3), cosa(2), sina(2) /)
      ang(3,1:4) = (/ radau(1), radau(4), cosa(3), sina(3) /)
      ang(4,1:4) = (/ radau(2), radau(3), cosa(4), sina(4) /)
      ang(5,1:4) = (/ radau(2), radau(4), cosa(5), sina(5) /)
      ang(6,1:4) = (/ radau(3), radau(4), cosa(6), sina(6)/)
      do i = 1,6
         call v0angle(v0ang(i), dv0ang(i,1:3), ddv0ang(i,1:3,1:3), ang(i,1:4), flag)
      end do

      v0 = sum(v0len) + sum(v0ang)

      ! calculate correction function - Vc
      call vCorrection(vc, dvc, ddvc, radau, cosa, sina, flag)

      ! total potential energy
      v=v0 + vc - wellde*cminv_to_au

      ! if derivatives are required
      if (flag > 0) then
         dv0(1)  = dv0len(1) + dv0ang(1,1) + dv0ang(2,1) + dv0ang(3,1)
         dv0(2)  = dv0len(2) + dv0ang(1,2) + dv0ang(4,1) + dv0ang(5,1)
         dv0(3)  = dv0len(3) + dv0ang(2,2) + dv0ang(4,2) + dv0ang(6,1)
         dv0(4)  = dv0len(4) + dv0ang(3,2) + dv0ang(5,2) + dv0ang(6,2)
         dv0(5:10) = dv0ang(1:6,3)

         dv(1:10) = dv0(1:10) + dvc(1:10)

         ! if 2nd derivatives are required
         if (flag > 1) then
            ddv0 = 0d0
            ddv0(1,1) = ddv0len(1) + ddv0ang(1,1,1) + ddv0ang(2,1,1) + ddv0ang(3,1,1)
            ddv0(1,2) = ddv0ang(1,1,2)
            ddv0(1,3) = ddv0ang(2,1,2)
            ddv0(1,4) = ddv0ang(3,1,2)
            ddv0(1,5) = ddv0ang(1,1,3)
            ddv0(1,6) = ddv0ang(2,1,3)
            ddv0(1,7) = ddv0ang(3,1,3)

            ddv0(2,2) = ddv0len(2) + ddv0ang(1,2,2) + ddv0ang(4,1,1) + ddv0ang(5,1,1)
            ddv0(2,3) = ddv0ang(4,1,2)
            ddv0(2,4) = ddv0ang(5,1,2)
            ddv0(2,5) = ddv0ang(1,2,3)
            ddv0(2,8) = ddv0ang(4,1,3)
            ddv0(2,9) = ddv0ang(5,1,3)

            ddv0(3,3) = ddv0len(3) + ddv0ang(2,2,2) + ddv0ang(4,2,2) + ddv0ang(6,1,1)
            ddv0(3,4) = ddv0ang(6,1,2)
            ddv0(3,6) = ddv0ang(2,2,3)
            ddv0(3,8) = ddv0ang(4,2,3)
            ddv0(3,10) = ddv0ang(6,1,3)

            ddv0(4,4) = ddv0len(4) + ddv0ang(3,2,2) + ddv0ang(5,2,2) + ddv0ang(6,2,2)
            ddv0(4,7) = ddv0ang(3,2,3)
            ddv0(4,9) = ddv0ang(5,2,3)
            ddv0(4,10) = ddv0ang(6,2,3)

            ddv0(5,5) = ddv0ang(1,3,3)
            ddv0(6,6) = ddv0ang(2,3,3)
            ddv0(7,7) = ddv0ang(3,3,3)
            ddv0(8,8) = ddv0ang(4,3,3)
            ddv0(9,9) = ddv0ang(5,3,3)
            ddv0(10,10) = ddv0ang(6,3,3)

            do i = 1,10
               ddv(i, i) = ddv0(i,i) + ddvc(i,i)
               do j = i+1, 10
                  ddv(i,j) = ddv0(i, j) + ddvc(i,j)
                  ddv(j,i) = ddv(i,j)
               end do
            end do
         end if
      end if

      return
   end subroutine ch4_pot_radau

   !> zero-order function of 'bond-length' in Radau coordinates
   !! @param [out] v, energy
   !! @param [out] dv, 1st deriv of v
   !! @param [out] ddv, 2nd deriv of v
   !! @param [in] r, input radau coordinates
   !! @param [in] flag, control output, could be 0/1/2
   recursive subroutine v0length(v, dv, ddv, r, flag)
      use ch4constants, only : re0, ex0, r01, r02, r03, r04
      implicit none
      real(8), intent(out) :: v, dv, ddv
      real(8), intent(in) :: r
      integer, intent(in) :: flag

      real(8) :: rr, exr, y, dydr, ddydrdr, dvdy, ddvdydy

      if (flag < 0) then
         pes_error = 1
         return
      end if

      rr = r - re0
      exr = exp(-ex0*rr)
      y = 1d0 - exr

      v = y*(r01+y*(r02+y*(r03+y*r04)))

      if (flag > 0) then
         dydr = ex0*exr
         dvdy = r01 + y*(2d0*r02 + y*(3d0*r03 + y*4d0*r04))
         dv = dvdy*dydr
         if (flag > 1) then
            ddydrdr = -ex0*dydr
            ddvdydy = 2d0*r02 + y*(6d0*r03+y*(12d0*r04))
            ddv = ddvdydy*dydr*dydr + dvdy*ddydrdr
         end if
      end if

      return
   end subroutine v0length

   !-------------------------------------------------------------------------------
   !> zero-order function Va of 'bond-angle' 1--R--2 in Radau coordinates
   !! all units in a.u.
   !! @param [out] v: Va in a.u.
   !! @param [out] dv: 1st derivatives of Va in a.u.
   !! @param [out] ddv: 2nd derivatives of Va in a.u.
   !! @param [in] ang(4): array that contains r1, r2, cos(ang12), sin(ang12)
   !! @param [in] flag: value to control calculation. 0 - v, 1 - v,dv, 2 - v,dv,ddv
   recursive subroutine v0angle(v,dv,ddv, ang, flag)
      use ch4constants, only : thrd, re0, beta0, a02, a03, a04, a06, a08
      implicit none
      real(8), intent(out) :: v
      real(8), intent(out) :: dv(3) ! 1st derivatives for dv/dr1, dv/dr2, dv/dang12
      real(8), intent(out) :: ddv(3,3) ! 2nd derivatives
      real(8), intent(in) :: ang(4)
      integer, intent(in) :: flag

      real(8) :: r1, r2, ang12
      real(8) :: cosa, sina, t, t2, rr1, rr2
      real(8) :: fr, ft
      real(8) :: dfr(2), dt, dft, dftda
      real(8) :: ddfr(2,2), ddt, ddft, ddftda
      real(8) :: b2,b2fr

      if (flag < 0) then
         pes_error = 1
         return
      end if

      r1 = ang(1)
      r2 = ang(2)
      cosa = ang(3)
      sina = ang(4)

      rr1 = r1 - re0
      rr2 = r2 - re0
      fr = exp(-beta0*(rr1*rr1+rr2*rr2))

      t = cosa+thrd
      t2 = t*t
      !ft = t2*(a02+t*(a03+t*(a04+t2*(a06+t2*a08)))) with a06 = a08 = 0
      ft = t2*(a02+t*(a03+t*(a04)))

      v = fr * ft

      if (flag > 0) then
         b2 = 2d0*beta0
         b2fr = b2*fr
         dfr(1) = -b2fr*rr1
         dfr(2) = -b2fr*rr2

         dt = -sina
         dft = t*(2d0*a02 + t*(3d0*a03 + t*(4d0*a04)))
         dftda = dft*dt

         dv(1) = dfr(1) * ft ! dv/dr1
         dv(2) = dfr(2) * ft ! dv/dr2
         dv(3) = fr * dftda  ! dv/dang12

         if (flag > 1) then
            ddfr(1,1) = b2fr*(-1d0+b2*rr1*rr1)
            ddfr(2,2) = b2fr*(-1d0+b2*rr2*rr2)
            ddfr(1,2) = b2fr*b2*rr1*rr2
            ddfr(2,1) = ddfr(1,2)

            ddt = -cosa
            ddft = 2d0*a02 + t*(6d0*a03+t*(12d0*a04))
            ddftda= ddft*dt*dt + dft*ddt

            ddv(1,1) = ddfr(1,1)*ft   ! ddv/dr1dr1
            ddv(1,2) = ddfr(1,2)*ft   ! ddv/dr1dr2
            ddv(2,2) = ddfr(2,2)*ft   ! ddv/dr2dr2
            ddv(1,3) = dfr(1) * dftda ! ddv/dr1dang12
            ddv(2,3) = dfr(2) * dftda ! ddv/dr2dang12
            ddv(3,3) = fr * ddftda    ! ddv/dang12dang12
            ddv(2,1) = ddv(1,2)
            ddv(3,1) = ddv(1,3)
            ddv(3,2) = ddv(2,3)
         end if
      end if

      return
   end subroutine v0angle

   !------------------------------------------------------------------------
   !> correction function, calculate energy with Radau coordinates
   !! all units in a.u.
   !! @param [out] vc, energy
   !! @param [out] dvc, 1st deriv
   !! @param [out] ddvc, 2nd deriv
   !! @param [in] radau, input coordinates
   !! @param [in] cosa, cosine of angles
   !! @param [in] sina, sine of angles
   !! @param [in] flag, control output
   recursive subroutine vCorrection(vc, dvc, ddvc, radau, cosa, sina, flag)
      use ch4constants, only: sr12, srh, reau, beta
      implicit none
      real(8), intent(out) :: vc, dvc(10), ddvc(10,10)
      real(8), intent(in) :: radau(10), cosa(6), sina(6)
      integer, intent(in) :: flag

      real(8) :: rd(4), damp, s(9), fmat(9,9)
      real(8) :: d1damp(4), d2damp(4,4)
      real(8) :: ds(9,10), dds(9,5:10), grad_s(9), hess_s(9,9)
      real(8) :: vcs, dvcs(10), ddvcs(10,10), hess_column(9)
      integer :: i, j, m

      if (flag < 0) then
         pes_error = 1
         return
      end if

      rd(1:4)=radau(1:4)-reau
      damp=exp(-beta*dot_product(rd,rd))

      ! s(1:9) = s1,s2a,s2b,s3x,s3y,s3z,s4x,s4y,s4z
      ! cost = cosa + 1/3, and 1/3 are canceled in the equations
      s(1)=0.5d0*(rd(1)+rd(2)+rd(3)+rd(4))
      s(2)=sr12*(2d0*cosa(1)-cosa(2)-cosa(3)-cosa(4)-cosa(5)+2d0*cosa(6))
      s(3)=0.5d0*(cosa(2)-cosa(3)-cosa(4)+cosa(5))
      s(4)=0.5d0*(rd(1)-rd(2)+rd(3)-rd(4))
      s(5)=0.5d0*(rd(1)-rd(2)-rd(3)+rd(4))
      s(6)=0.5d0*(rd(1)+rd(2)-rd(3)-rd(4))
      s(7)=srh*(cosa(5)-cosa(2))
      s(8)=srh*(cosa(4)-cosa(3))
      s(9)=srh*(cosa(6)-cosa(1))

      ! fmat(i,j) = s(j)**(i-1)
      ! dfmat(i,j) = (i-1)*s(j)**(i-2) = (i-1)*fmat(i-1)
      fmat(1,1:9)=1d0
      fmat(2,1:9)=s(1:9)
      do i=3,9
         do j = 1,9
            fmat(i,j)=fmat(i-1,j)*s(j)
         end do
      end do

      call correction_polynomial(fmat, flag, vcs, grad_s, hess_s)
      vc = damp * vcs

      ! calculate derivatives
      if (flag > 0) then
         ! calculate 1st derivatives
         d1damp(1:4) = -2d0*beta*rd(1:4)*damp

         ds = 0d0
         ds(1,1:4) =  0.5d0
         ds(2,5)   = -2d0*sr12*sina(1)
         ds(2,6:9) =  sr12*sina(2:5)
         ds(2,10)  = -2d0*sr12*sina(6)
         ds(3,6)   = -0.5d0*sina(2)
         ds(3,7)   =  0.5d0*sina(3)
         ds(3,8)   =  0.5d0*sina(4)
         ds(3,9)   = -0.5d0*sina(5)
         ds(4,1)   =  0.5d0
         ds(4,2)   = -0.5d0
         ds(4,3)   =  0.5d0
         ds(4,4)   = -0.5d0
         ds(5,1)   =  0.5d0
         ds(5,2)   = -0.5d0
         ds(5,3)   = -0.5d0
         ds(5,4)   =  0.5d0
         ds(6,1)   =  0.5d0
         ds(6,2)   =  0.5d0
         ds(6,3)   = -0.5d0
         ds(6,4)   = -0.5d0
         ds(7,6)   =  srh*sina(2)
         ds(7,9)   = -srh*sina(5)
         ds(8,7)   =  srh*sina(3)
         ds(8,8)   = -srh*sina(4)
         ds(9,5)   =  srh*sina(1)
         ds(9,10)  = -srh*sina(6)

         dvcs = matmul(grad_s, ds)
         dvc(1:4) = vcs * d1damp(1:4) + dvcs(1:4) * damp
         dvc(5:10) = dvcs(5:10) * damp

         ! calculate 2nd derivatives
         if (flag > 1) then
            do i = 1,4
               d2damp(i,i) = -2d0*beta*(damp + d1damp(i)*rd(i))
               do j = i+1,4
                  d2damp(i,j) = -2d0*beta*d1damp(i)*rd(j)
                  d2damp(j,i) = d2damp(i,j)
               end do
            end do

            ! Only angle coordinates contribute diagonal curvature to s.
            dds = 0d0
            dds(2,5)  = -2d0*sr12*cosa(1)
            dds(2,6)  =  sr12*cosa(2)
            dds(2,7)  =  sr12*cosa(3)
            dds(2,8)  =  sr12*cosa(4)
            dds(2,9)  =  sr12*cosa(5)
            dds(2,10) = -2d0*sr12*cosa(6)
            dds(3,6)  = -0.5d0*cosa(2)
            dds(3,7)  =  0.5d0*cosa(3)
            dds(3,8)  =  0.5d0*cosa(4)
            dds(3,9)  = -0.5d0*cosa(5)
            dds(7,6)  =  srh*cosa(2)
            dds(7,9)  = -srh*cosa(5)
            dds(8,7)  =  srh*cosa(3)
            dds(8,8)  = -srh*cosa(4)
            dds(9,5)  =  srh*cosa(1)
            dds(9,10) = -srh*cosa(6)

            do m = 1,10
               hess_column = matmul(hess_s, ds(:,m))
               ddvcs(:,m) = matmul(hess_column, ds)
            end do
            do m = 5,10
               ddvcs(m,m) = ddvcs(m,m) + dot_product(grad_s, dds(:,m))
            end do

            ! ddvc(1:4,1:10) and ddvc(1:10,1:4)
            do i = 1,4
               ddvc(i,i) = vcs * d2damp(i,i) + 2d0*dvcs(i)*d1damp(i) + ddvcs(i,i)*damp
               do j = i+1,4
                  ddvc(i,j) = vcs * d2damp(i,j) + dvcs(i)*d1damp(j) &
                     + dvcs(j)*d1damp(i)+ ddvcs(i,j)*damp
                  ddvc(j,i) = ddvc(i,j)
               end do
               do j = 5,10
                  ddvc(i,j) = dvcs(j)*d1damp(i) + ddvcs(i,j)*damp
                  ddvc(j,i) = ddvc(i,j)
               end do
            end do

            ! ddvc(5:10,5:10)
            do i = 5,10
               ddvc(i,i) = ddvcs(i,i)*damp
               do j = i+1,10
                  ddvc(i,j) = ddvcs(i,j)*damp
                  ddvc(j,i) = ddvc(i,j)
               end do
            end do

         end if ! (flag > 1) - calculate 2nd derivatives
      end if ! (flag > 0) - calculate 1st derivatives
      return
   end subroutine vCorrection

   ! Differentiate the SP2001 correction in symmetry coordinates. Each
   ! factor has its own axis. Products excluding a factor remain valid at zero.
   recursive subroutine correction_polynomial(power, flag, value, gradient, hessian)
      use ch4constants, only: const, ccc, nx, ixp, ixw
      implicit none
      real(8), intent(in) :: power(9,9)
      integer, intent(in) :: flag
      real(8), intent(out) :: value, gradient(9), hessian(9,9)
      real(8) :: first(9,9), second(9,9)
      integer :: p

      value = const
      if (flag > 0) then
         gradient = 0d0
         do p = 2,9
            first(p,:) = (p-1)*power(p-1,:)
         end do
      end if
      if (flag > 1) then
         hessian = 0d0
         second(2,:) = 0d0
         do p = 3,9
            second(p,:) = (p-1)*(p-2)*power(p-2,:)
         end do
      end if

      ! Fixed factor counts allow unrolling the short product loops.
      call accumulate(1, flag)
      call accumulate(2, flag)
      call accumulate(3, flag)
      call accumulate(4, flag)
      call accumulate(5, flag)
      call accumulate(6, flag)
      call accumulate(7, flag)
      if (flag > 1) then
         do p = 1,8
            hessian(p+1:9,p) = hessian(p,p+1:9)
         end do
      end if
   contains
      recursive subroutine accumulate(k, order)
         integer, value, intent(in) :: k, order
         !dir$ attributes forceinline :: accumulate
         real(8) :: prefix(0:7), suffix(8), factor(7), deriv(7), middle, term
         integer :: i, j, l, w, u

         if (order == 0) then
            do i = 1,nx(k)
               term = ccc(i,k)
               do j = 1,k
                  term = term*power(ixp(i,j,k),ixw(i,j,k))
               end do
               value = value + term
            end do
            return
         end if

         do i = 1,nx(k)
            prefix(0) = ccc(i,k)
            do j = 1,k
               w = ixw(i,j,k)
               factor(j) = power(ixp(i,j,k),w)
               prefix(j) = prefix(j-1)*factor(j)
            end do
            value = value + prefix(k)
            suffix(k+1) = 1d0
            do j = k,1,-1
               w = ixw(i,j,k)
               deriv(j) = first(ixp(i,j,k),w)
               suffix(j) = factor(j)*suffix(j+1)
               middle = prefix(j-1)*deriv(j)
               gradient(w) = gradient(w) + middle*suffix(j+1)
               if (order < 2) cycle
               hessian(w,w) = hessian(w,w) + prefix(j-1)*second(ixp(i,j,k),w)*suffix(j+1)
               ! The SP2001 factor axes are strictly increasing in each term.
               do l = j+1,k
                  u = ixw(i,l,k)
                  hessian(w,u) = hessian(w,u) + middle*deriv(l)*suffix(l+1)
                  middle = middle*factor(l)
               end do
            end do
         end do
      end subroutine accumulate
   end subroutine correction_polynomial

   !------------------------------------------------------------------------------
   !> convert Cartesian coordinates to Radau coordinates to call [SP2001] PES
   !! all units in au, C is the first atom in Cartesian coordinates
   !! @param [out] radau(10), Radau coordinates (nearly bond lengths and bond angles)
   !!              1:4 -- bong length R-H, 5:10 -- bond angle H-R-H
   !! @param [out] dradau(10,15), 1st derivatives
   !! @param [out] ddradau(10,15,15), 2nd derivatives
   !! @param [in] cart(15), Cartesian coordinates
   !!             1:3 -- C, 4:6 -- H1, 7:9 -- H2, 10:12 -- H3, 13:15 -- H4
   !! @param [in] flag, control values to be calculated
   recursive subroutine ch4_cart_to_radau(radau, dRadau, ddRadau, cart, flag)
      use ch4constants, only: coef_shift, alpha0
      implicit none
      real(8), intent(out) :: radau(10), dRadau(10,15), ddRadau(10,15,15)
      real(8), intent(in) :: cart(15)
      integer, intent(in) :: flag

      real(8) :: coefs(3)
      real(8) :: x(5,3), drdx(10,5,3), ddrdxdx(10,5,3,5,3)
      real(8) :: CH(4,3), CR(3), RH(4,3) ! vectors
      real(8) :: dlendRH(4,3), ddlendRHdRH(4,3,3)
      real(8) :: dangdRHa(6,3), dangdRHb(6,3)
      real(8) :: ddangdRHadRHa(6,3,3), ddangdRHbdRHb(6,3,3), ddangdRHadRHb(6,3,3)
      real(8) :: dRHdx(4,5), ddRHdxdx(4,5,5)
      integer :: ia1(6), ia2(6)
      integer :: i, j, k, i1, j1, i2, j2

      coefs(1:3) = (/-alpha0, 1d0-coef_shift, -coef_shift/)

      !         H       O: the mass center of CH4
      !  H     /        D: the mass center of H4
      !  |\   /  .D     R: the Radau canonical point
      !  | \ /,O'
      !  | ,R-----H     |RD||RD| = |CD||OD|
      !  C'  `.
      !        `H       vector RH = CH - CR
      !

      do i = 1,5
         x(i,1:3) = cart(3*i-2:3*i)
      end do

      ! vector of C-H
      do i = 1,4
         CH(i,1:3) = x(i+1,1:3) - x(1,1:3)
      end do

      ! set shift value
      CR(1:3)= coef_shift*(CH(1,1:3)+CH(2,1:3)+CH(3,1:3)+CH(4,1:3))

      ! get vectors
      do i=1,4
         RH(i,1:3)=CH(i,1:3)-CR(1:3)
      enddo

      ! R-H length and derivatives
      do i=1,4
         call vec2length(radau(i), dlendRH(i,1:3), ddlendRHdRH(i,1:3,1:3), RH(i,1:3), flag)
         if (pes_error /= 0) return
      end do

      ! related vectors of each angle
      ia1(1:6) = (/1,1,1,2,2,3/)
      ia2(1:6) = (/2,3,4,3,4,4/)

      ! calculate H-R-H angle and derivatives
      do i = 1,6
         j = ia1(i)
         k = ia2(i)
         call vec2angle(radau(i+4), dangdRHa(i,1:3), dangdRHb(i,1:3), &
            ddangdRHadRHa(i,1:3,1:3), ddangdRHbdRHb(i,1:3,1:3), ddangdRHadRHb(i,1:3,1:3), &
            RH(j,1:3), RH(k,1:3), radau(j), radau(k), dlendRH(j,1:3), dlendRH(k,1:3), &
            ddlendRHdRH(j,1:3,1:3), ddlendRHdRH(k,1:3,1:3), flag)
            if (pes_error /= 0) return
      end do

      ! calculate derivatives
      if (flag > 0) then
         dRHdx(1,1) = coefs(1)
         dRHdx(1,2) = coefs(2)
         dRHdx(1,3) = coefs(3)
         dRHdx(1,4) = coefs(3)
         dRHdx(1,5) = coefs(3)

         dRHdx(2,1) = coefs(1)
         dRHdx(2,2) = coefs(3)
         dRHdx(2,3) = coefs(2)
         dRHdx(2,4) = coefs(3)
         dRHdx(2,5) = coefs(3)

         dRHdx(3,1) = coefs(1)
         dRHdx(3,2) = coefs(3)
         dRHdx(3,3) = coefs(3)
         dRHdx(3,4) = coefs(2)
         dRHdx(3,5) = coefs(3)

         dRHdx(4,1) = coefs(1)
         dRHdx(4,2) = coefs(3)
         dRHdx(4,3) = coefs(3)
         dRHdx(4,4) = coefs(3)
         dRHdx(4,5) = coefs(2)

         ! 1st derivatives
         ! dr1/dx
         drdx(1,1,1:3) = dlendRH(1,1:3)*dRHdx(1,1) ! dRHdx(1,1,1)* + dRHdx(1,2,2)*
         drdx(1,2,1:3) = dlendRH(1,1:3)*dRHdx(1,2)
         drdx(1,3,1:3) = dlendRH(1,1:3)*dRHdx(1,3)
         drdx(1,4,1:3) = drdx(1,3,1:3)
         drdx(1,5,1:3) = drdx(1,3,1:3)

         ! dr2/dx
         drdx(2,1,1:3) = dlendRH(2,1:3)*dRHdx(2,1)
         drdx(2,3,1:3) = dlendRH(2,1:3)*dRHdx(2,3)
         drdx(2,2,1:3) = dlendRH(2,1:3)*dRHdx(2,2)
         drdx(2,4,1:3) = drdx(2,2,1:3)
         drdx(2,5,1:3) = drdx(2,2,1:3)

         ! dr3/dx
         drdx(3,1,1:3) = dlendRH(3,1:3)*dRHdx(3,1)
         drdx(3,4,1:3) = dlendRH(3,1:3)*dRHdx(3,4)
         drdx(3,2,1:3) = dlendRH(3,1:3)*dRHdx(3,2)
         drdx(3,3,1:3) = drdx(3,2,1:3)
         drdx(3,5,1:3) = drdx(3,2,1:3)

         ! dr4/dx
         drdx(4,1,1:3) = dlendRH(4,1:3)*dRHdx(4,1)
         drdx(4,5,1:3) = dlendRH(4,1:3)*dRHdx(4,5)
         drdx(4,2,1:3) = dlendRH(4,1:3)*dRHdx(4,2)
         drdx(4,3,1:3) = drdx(4,2,1:3)
         drdx(4,4,1:3) = drdx(4,2,1:3)

         ! dr5/dx (related to r1, r2)
         drdx(5,2,1:3) = dangdRHa(1,1:3)*coefs(2) + dangdRHb(1,1:3)*coefs(3)
         drdx(5,3,1:3) = dangdRHa(1,1:3)*coefs(3) + dangdRHb(1,1:3)*coefs(2)
         drdx(5,4,1:3) = (dangdRHa(1,1:3)+dangdRHb(1,1:3))*coefs(3)
         drdx(5,5,1:3) = drdx(5,4,1:3)
         drdx(5,1,1:3) = -drdx(5,2,1:3)-drdx(5,3,1:3)-drdx(5,4,1:3)-drdx(5,5,1:3)

         ! dr6/dx (related to r1, r3)
         drdx(6,2,1:3) = dangdRHa(2,1:3)*coefs(2) + dangdRHb(2,1:3)*coefs(3)
         drdx(6,4,1:3) = dangdRHa(2,1:3)*coefs(3) + dangdRHb(2,1:3)*coefs(2)
         drdx(6,3,1:3) = (dangdRHa(2,1:3)+dangdRHb(2,1:3))*coefs(3)
         drdx(6,5,1:3) = drdx(6,3,1:3)
         drdx(6,1,1:3) = -drdx(6,2,1:3)-drdx(6,3,1:3)-drdx(6,4,1:3)-drdx(6,5,1:3)

         ! dr7/dx (related to r1, r4)
         drdx(7,2,1:3) = dangdRHa(3,1:3)*coefs(2) + dangdRHb(3,1:3)*coefs(3)
         drdx(7,5,1:3) = dangdRHa(3,1:3)*coefs(3) + dangdRHb(3,1:3)*coefs(2)
         drdx(7,3,1:3) = (dangdRHa(3,1:3)+dangdRHb(3,1:3))*coefs(3)
         drdx(7,4,1:3) = drdx(7,3,1:3)
         drdx(7,1,1:3) = -drdx(7,2,1:3)-drdx(7,3,1:3)-drdx(7,4,1:3)-drdx(7,5,1:3)

         ! dr8/dx (related to r2, r3)
         drdx(8,3,1:3) = dangdRHa(4,1:3)*coefs(2) + dangdRHb(4,1:3)*coefs(3)
         drdx(8,4,1:3) = dangdRHa(4,1:3)*coefs(3) + dangdRHb(4,1:3)*coefs(2)
         drdx(8,2,1:3) = (dangdRHa(4,1:3)+dangdRHb(4,1:3))*coefs(3)
         drdx(8,5,1:3) = drdx(8,2,1:3)
         drdx(8,1,1:3) = -drdx(8,2,1:3)-drdx(8,3,1:3)-drdx(8,4,1:3)-drdx(8,5,1:3)

         ! dr9/dx (related to r2, r4)
         drdx(9,3,1:3) = dangdRHa(5,1:3)*coefs(2) + dangdRHb(5,1:3)*coefs(3)
         drdx(9,5,1:3) = dangdRHa(5,1:3)*coefs(3) + dangdRHb(5,1:3)*coefs(2)
         drdx(9,2,1:3) = (dangdRHa(5,1:3)+dangdRHb(5,1:3))*coefs(3)
         drdx(9,4,1:3) = drdx(9,2,1:3)
         drdx(9,1,1:3) = -drdx(9,2,1:3)-drdx(9,3,1:3)-drdx(9,4,1:3)-drdx(9,5,1:3)

         ! dr10/dx (related to r3, r4)
         drdx(10,4,1:3) = dangdRHa(6,1:3)*coefs(2) + dangdRHb(6,1:3)*coefs(3)
         drdx(10,5,1:3) = dangdRHa(6,1:3)*coefs(3) + dangdRHb(6,1:3)*coefs(2)
         drdx(10,2,1:3) = (dangdRHa(6,1:3)+dangdRHb(6,1:3))*coefs(3)
         drdx(10,3,1:3) = drdx(10,2,1:3)
         drdx(10,1,1:3) = -drdx(10,2,1:3)-drdx(10,3,1:3)-drdx(10,4,1:3)-drdx(10,5,1:3)

         do i = 1,5
            do j = 1,3
               k = i*3-3+j
               dradau(1:10,k) = drdx(1:10,i,j)
            end do
         end do

         if (flag > 1) then
            ddrdxdx=0d0

            do i = 1,15
               i1 = (i+2)/3
               j1 = i-3*i1+3
               ddrdxdx(1:4,i1,j1,i1,j1) = ddlendRHdRH(1:4,j1,j1)*dRHdx(1:4,i1)*dRHdx(1:4,i1)
               ddrdxdx(5:10,i1,j1,i1,j1) = ddangdRHadRHa(1:6,j1,j1)*dRHdx(ia1(1:6),i1)*dRHdx(ia1(1:6),i1) &
                  +ddangdRHbdRHb(1:6,j1,j1)*dRHdx(ia2(1:6),i1)*dRHdx(ia2(1:6),i1) &
                  +2d0*ddangdRHadRHb(1:6,j1,j1)*dRHdx(ia1(1:6),i1)*dRHdx(ia2(1:6),i1)

               ddradau(1:10,i,i) = ddrdxdx(1:10,i1,j1,i1,j1)
               do j = i+1,15
                  i2 = (j+2)/3
                  j2 = j-3*i2+3
                  ddrdxdx(1:4,i1,j1,i2,j2) = ddlendRHdRH(1:4,j1,j2)*dRHdx(1:4,i1)*dRHdx(1:4,i2)
                  ddrdxdx(5:10,i1,j1,i2,j2) = ddangdRHadRHa(1:6,j1,j2)*dRHdx(ia1(1:6),i1)*dRHdx(ia1(1:6),i2) &
                     +ddangdRHbdRHb(1:6,j1,j2)*dRHdx(ia2(1:6),i1)*dRHdx(ia2(1:6),i2) &
                     +ddangdRHadRHb(1:6,j1,j2)*dRHdx(ia1(1:6),i1)*dRHdx(ia2(1:6),i2) &
                     +ddangdRHadRHb(1:6,j2,j1)*dRHdx(ia2(1:6),i1)*dRHdx(ia1(1:6),i2)
                  ddrdxdx(1:10,i2,j2,i1,j1) = ddrdxdx(1:10,i2,j2,i1,j1)

                  ddradau(1:10,i,j) = ddrdxdx(1:10,i1,j1,i2,j2)
                  ddradau(1:10,j,i) = ddradau(1:10,i,j)
               end do
            end do

         end if
      end if

      return
   end subroutine ch4_cart_to_radau

   !> calculate length of vector, and related derivatives
   !! use flag to control output
   recursive subroutine Vec2Length(r, drdv, ddrdvdv, v, flag)
      implicit none
      real(8), intent(out) :: r
      real(8), intent(out) :: drdv(3)
      real(8), intent(out) :: ddrdvdv(3,3)
      real(8), intent(in)  :: v(3)
      integer, intent(in)  :: flag

      integer :: i, j

      if (flag < 0) then
         pes_error = 1
         return
      end if

      ! length of vector
      r = norm2(v)

      ! if derivatives are required
      if (flag > 0) then
         if (r <= 0d0) then
            pes_error = 1
            return
         end if
         do i = 1,3
            drdv(i) = v(i)/r
         end do
         if (flag > 1) then
            do i = 1,3
               ddrdvdv(i,i) = (1d0 - drdv(i)*drdv(i))/r
               do j = i+1,3
                  ddrdvdv(i,j) = -drdv(i)*drdv(j)/r
                  ddrdvdv(j,i) = ddrdvdv(i,j)
               end do
            end do
         end if
      end if

      return
   end subroutine Vec2Length

   !> calculate angle with vectors and their lengths
   !! the vector-lengths and their derivatives can be obtained with Vec2Length
   !!
   recursive subroutine Vec2Angle(angle, dangle_dv1, dangle_dv2, &
         ddangle_dv1dv1, ddangle_dv2dv2, ddangle_dv1dv2, &
         v1, v2, r1, r2, dr1dv1, dr2dv2, ddr1dv1dv1, ddr2dv2dv2, flag)
      implicit none
      real(8), intent(out) :: angle
      real(8), intent(out) :: dangle_dv1(3), dangle_dv2(3)
      real(8), intent(out) :: ddangle_dv1dv1(3,3), ddangle_dv2dv2(3,3), ddangle_dv1dv2(3,3)
      real(8), intent(in)  :: v1(3), v2(3)
      real(8), intent(in)  :: r1, r2
      real(8), intent(in)  :: dr1dv1(3), dr2dv2(3)
      real(8), intent(in)  :: ddr1dv1dv1(3,3), ddr2dv2dv2(3,3)
      integer, intent(in)  :: flag

      real(8) :: cosa, dcosa_dv1(3), dcosa_dv2(3)
      real(8) :: ddcosa_dv1dv1(3,3), ddcosa_dv2dv2(3,3), ddcosa_dv1dv2(3,3)
      real(8) :: r1inv, r2inv, sinainv, cs3
      integer :: i, j

      ! check input
      if (flag < 0) then
         pes_error = 1
         return
      end if
      if (r1 <= 0d0) then
         pes_error = 1
         return
      end if
      if (r2 <= 0d0) then
         pes_error = 1
         return
      end if

      r1inv = 1d0/r1
      r2inv = 1d0/r2

      ! cosine of angle is dot product of two vectors
      cosa = dot_product(v1, v2)*r1inv*r2inv

      ! check result
      if (cosa < -1d0) then
         cosa = -1d0
      else if (cosa > 1d0) then
         cosa = 1d0
      end if
      angle = acos(cosa)

      !
      if (flag > 0) then
         if (abs(cosa)>=1d0) then
            pes_error = 1
            return
         end if
         sinainv = 1d0/sqrt(1d0-cosa*cosa)
         do i = 1,3
            dcosa_dv1(i) = (v2(i)*r2inv - cosa*v1(i)*r1inv)*r1inv
            dcosa_dv2(i) = (v1(i)*r1inv - cosa*v2(i)*r2inv)*r2inv
            dangle_dv1(i) = -sinainv*dcosa_dv1(i)
            dangle_dv2(i) = -sinainv*dcosa_dv2(i)
         end do
         if (flag > 1) then
            cs3 = cosa*sinainv**3
            do i = 1,3
               ddcosa_dv1dv1(i,i) = -(2d0*dr1dv1(i)*dcosa_dv1(i)+cosa*ddr1dv1dv1(i,i))*r1inv
               ddcosa_dv2dv2(i,i) = -(2d0*dr2dv2(i)*dcosa_dv2(i)+cosa*ddr2dv2dv2(i,i))*r2inv
               ddcosa_dv1dv2(i,i) = -(dr2dv2(i)*dcosa_dv1(i)-ddr1dv1dv1(i,i))*r2inv

               ddangle_dv1dv1(i,i) = -cs3*dcosa_dv1(i)*dcosa_dv1(i)-sinainv*ddcosa_dv1dv1(i,i)
               ddangle_dv2dv2(i,i) = -cs3*dcosa_dv2(i)*dcosa_dv2(i)-sinainv*ddcosa_dv2dv2(i,i)
               ddangle_dv1dv2(i,i) = -cs3*dcosa_dv1(i)*dcosa_dv2(i)-sinainv*ddcosa_dv1dv2(i,i)
               do j = i+1,3
                  ddcosa_dv1dv1(i,j) = -(dr1dv1(j)*dcosa_dv1(i)+dr1dv1(i)*dcosa_dv1(j)&
                     +ddr1dv1dv1(i,j)*cosa)*r1inv
                  ddcosa_dv1dv1(j,i) = ddcosa_dv1dv1(i,j)
                  ddcosa_dv2dv2(i,j) = -(dr2dv2(j)*dcosa_dv2(i)+dr2dv2(i)*dcosa_dv2(j)&
                     +ddr2dv2dv2(i,j)*cosa)*r2inv
                  ddcosa_dv2dv2(j,i) = ddcosa_dv2dv2(i,j)
                  ddcosa_dv1dv2(i,j) = -(dr2dv2(j)*dcosa_dv1(i)-ddr1dv1dv1(i,j))*r2inv
                  ddcosa_dv1dv2(j,i) = -(dr2dv2(i)*dcosa_dv1(j)-ddr1dv1dv1(i,j))*r2inv

                  ddangle_dv1dv1(i,j) = -cs3*dcosa_dv1(i)*dcosa_dv1(j)-sinainv*ddcosa_dv1dv1(i,j)
                  ddangle_dv1dv1(j,i) = ddangle_dv1dv1(i,j)
                  ddangle_dv2dv2(i,j) = -cs3*dcosa_dv2(i)*dcosa_dv2(j)-sinainv*ddcosa_dv2dv2(i,j)
                  ddangle_dv2dv2(j,i) = ddangle_dv2dv2(i,j)
                  ddangle_dv1dv2(i,j) = -cs3*dcosa_dv1(i)*dcosa_dv2(j)-sinainv*ddcosa_dv1dv2(i,j)
                  ddangle_dv1dv2(j,i) = -cs3*dcosa_dv1(j)*dcosa_dv2(i)-sinainv*ddcosa_dv1dv2(j,i)
               end do
            end do
         end if
      end if

      return
   end subroutine Vec2Angle

   !---------------------------------------------------------------------
   !> calculate dv/dx from dv/dy, where y is a function of x
   !! @param [out] dvdx, 1st derivatives of v respect to x
   !! @param [out] ddvdxdx, 2nd derivates of v respect to x
   !! @param [in] dvdy, 1st derivatives of v respect to y
   !! @param [in] ddvdydy, 2nd derivates of v respect to y
   !! @param [in] dydx, 1st derivatives of y respect to x
   !! @param [in] ddydxdx, 2nd derivatives of y respect to x
   !! @param [in] nx, dimension of coordinates x
   !! @param [in] ny, dimension of coordinates y
   !! @param [in] flag, control output, 1 -- only 1st, 2 -- 1st and 2nd
   !---------------------------------------------------------------------
   recursive subroutine calc_dvdx_from_dvdy(dvdx, ddvdxdx, dvdy, ddvdydy, dydx, ddydxdx, nx, ny, flag)
      implicit none
      integer, intent(in) :: nx, ny
      real(8), intent(in) :: dvdy(ny), ddvdydy(ny,ny)
      real(8), intent(in) :: dydx(ny,nx), ddydxdx(ny,nx,nx)
      integer, intent(in) :: flag
      real(8), intent(out):: dvdx(nx), ddvdxdx(nx,nx)

      integer :: ix, iy, jx
      real(8) :: dvtemp, ddvtemp, hessian_column(ny)

      if (flag <= 0) then
         write(*,*)'this subroutine need flag > 0, 1 for 1st deriv, 2 for 1st and 2nd deriv'
         return
      end if

      ! dv/dx(ix) = sum_{iy}(dvdy(iy) * dydx(iy,ix))
      do ix = 1, nx
         dvtemp = 0d0
         do iy = 1, ny
            dvtemp = dvtemp + dvdy(iy)*dydx(iy,ix)
         end do ! loop iy = 1, ny
         dvdx(ix) = dvtemp
      end do ! loop ix = 1, nx

      if (flag > 1) then
         !   d(dv/dx(ix))/dx(jx)
         ! = d/dx(jx)(sum_{iy}(dvdy(iy) * dydx(iy,ix))
         ! = sum_{iy}(dvdy(iy) * ddydxdx(iy,ix,jx))
         !  + sum_{iy}[dydx(iy,ix) * sum_{jy}(dydx(jy,jx)*ddvdydy(iy,jy))]
         do jx = 1, nx
            hessian_column = matmul(ddvdydy, dydx(:,jx))
            do ix = 1, jx
               ddvtemp = dot_product(hessian_column, dydx(:,ix)) + dot_product(dvdy, ddydxdx(:,ix,jx))
               ddvdxdx(ix,jx) = ddvtemp
               ddvdxdx(jx,ix) = ddvtemp
            end do
         end do
      end if

      return
   end subroutine calc_dvdx_from_dvdy

   !------------------------------------------------------------------------
   !     5  -  A12  th14
   !     6  -  A13  th24
   !     7  -  A14  th34
   !     8  -  A23  ph12, azimuthal angle of 2, 4-C-1 is x-z plane
   !     9  -  A24  ph13, azimuthal angle of 3
   !     10 -  A34
   !      1
   !       \
   !        \
   !     2 -- C --- 4
   !        /
   !       /
   !      3

   ! cos(ph12)=( cos(th12) - cos(th14) cos(th24) ) / ( sin(th14) sin(th24) )
   !
   !     convert 5 polyspherical angles to 6 bond angles
   ! unnessary for current main routine
   subroutine ang5to6(five,six)
      implicit none
      real(8), intent(in) :: five(5)
      real(8), intent(out) :: six(6)

      real(8) :: th14, th24, th34, ph12, ph13
      real(8) :: th12, th13, th23, ph23
      real(8) :: s14, s24, s34, c14, c24, c34, cos12, cos13, cos23

      th14 = five(1)
      th24 = five(2)
      th34 = five(3)
      ph12 = five(4)
      ph13 = five(5)
      if (ph12.lt.0d0) then
         ph12 = - ph12
         ph13 = - ph13
      end if
      ph23 = abs(ph13 - ph12)

      s14=sin(th14)
      s24=sin(th24)
      s34=sin(th34)
      c14=cos(th14)
      c24=cos(th24)
      c34=cos(th34)
      !      r2d=180d0/dacos(-1d0)

      cos12 = cos(ph12) * s14 * s24 + c14 * c24
      if (cos12 < -1d0) then
         cos12 = -1d0
      else if (cos12 > 1d0) then
         cos12 = 1d0
      end if
      th12 = acos(cos12)

      cos13 = cos(ph13) * s14 * s34 + c14 * c34
      if (cos13 < -1d0) then
         cos13 = -1d0
      else if (cos13 > 1d0) then
         cos13 = 1d0
      end if
      th13 = acos(cos13)

      cos23 = cos(ph23) * s24 * s34 + c24 * c34
      if (cos23 < -1d0) then
         cos23 = -1d0
      else if (cos23 > 1d0) then
         cos23 = 1d0
      end if
      th23 = acos(cos23)

      six(1) = th12
      six(2) = th13
      six(3) = th14
      six(4) = th23
      six(5) = th24
      six(6) = th34

      return
   end subroutine ang5to6
   !-----------------------------------------------------------
   !> convert internal coordinates to cartesian coordinates, for CH4
   !! @param [in] inter(9), internal coordinates, all angles in radian
   !! @param [out] cart(15), cartesian coordinates
   subroutine ch4_inter_to_cart(cart, inter)
      implicit none
      real(8) :: inter(9)
      real(8) :: cart(15)
      !
      !  internal coordinates of CH4 in Z-matrix form
      !  1 C
      !  2 H   1 C RC1H2
      !  3 H   1 C RC1H3   2 AH3C1H2
      !  4 H   1 C RC1H4   2 AH4C1H2  3 DH4C1H2H3
      !  5 H   1 C RC1H5   2 AH5C1H2  3 DH5C1H2H3
      !
      real(8) :: RC1H2, RC1H3, RC1H4, RC1H5
      real(8) :: AH3C1H2, AH4C1H2, AH5C1H2
      real(8) :: DH4C1H2H3, DH5C1H2H3

      RC1H2     = inter(1)
      RC1H3     = inter(2)
      RC1H4     = inter(3)
      RC1H5     = inter(4)
      AH3C1H2   = inter(5)
      AH4C1H2   = inter(6)
      AH5C1H2   = inter(7)
      DH4C1H2H3 = inter(8)
      DH5C1H2H3 = inter(9)

      ! set C1 as origin
      cart(1:3) = 0d0

      ! set H2 on the z-axis
      cart(4:5) = 0d0
      cart(6) = RC1H2

      ! set H3 on the x-z plane
      cart(7) = RC1H3*sin(AH3C1H2)
      cart(8) = 0d0
      cart(9) = RC1H3*cos(AH3C1H2)

      ! thus H4 can be determined
      cart(10) = RC1H4*sin(AH4C1H2)*cos(DH4C1H2H3)
      cart(11) = RC1H4*sin(AH4C1H2)*sin(DH4C1H2H3)
      cart(12) = RC1H4*cos(AH4C1H2)

      ! and H5 can be determined
      cart(13) = RC1H5*sin(AH5C1H2)*cos(DH5C1H2H3)
      cart(14) = RC1H5*sin(AH5C1H2)*sin(DH5C1H2H3)
      cart(15) = RC1H5*cos(AH5C1H2)

      return
   end subroutine ch4_inter_to_cart

   !---------------------------------------------------------
   !> convert cartesian coordinates to internal coordinates
   !! for CH4
   !! @param [in] cart(15), cartesian coordinates
   !! @param [out] inter(9), internal coordinates, all angles in radian
   subroutine ch4_cart_to_inter(inter, cart)
      implicit none
      real(8) :: cart(15)
      real(8) :: inter(9)

      integer :: i, j
      real(8) :: CH(3,4), eCH(3,4), cosa, n32(3), n42(3), n52(3), n324(3), n325(3)
      real(8) :: rn32, rn42, rn52, cos4123, sin4123, cos5123, sin5123

      j = 1
      do i = 1,4
         CH(1, i) = cart(j+3) - cart(1)
         CH(2, i) = cart(j+4) - cart(2)
         CH(3, i) = cart(j+5) - cart(3)
         j = j+3
      enddo

      ! bond length C1-H2, C1-H3, C1-H4, C1-H5
      do i = 1,4
         inter(i) = norm2(CH(:,i))
         eCH(:,i) = CH(:,i)/inter(i)  ! normalized vectors
      end do

      ! bond angle H3C1H2, H4C1H2, H5C1H2
      do i = 2,4
         cosa = dot_product(eCH(:,1),eCH(:,i))
         inter(i+3) = acos(cosa)
      end do

      ! dihedral angle H4C1H2H3, H5C1H2H3
      call cross_product(n32, eCH(:,2), eCH(:,1))
      rn32 = norm2(n32)

      call cross_product(n42, eCH(:,3), eCH(:,1))
      rn42 = norm2(n42)

      cos4123 = dot_product(n32, n42)/(rn32*rn42)

      call cross_product(n324, n32, n42)
      sin4123 = dot_product(n324, eCH(:,1))

      inter(8) = acos(cos4123)
      if (sin4123 < 0d0) then
         inter(8) = -inter(8)
      end if

      call cross_product(n52, eCH(:,4), eCH(:,1))
      rn52 = norm2(n52)

      cos5123 = dot_product(n32, n52)/(rn32*rn52)

      call cross_product(n325, n32, n52)
      sin5123 = dot_product(n325, eCH(:,1))

      inter(9) = acos(cos5123)
      if (sin5123 < 0d0) then
         inter(9) = -inter(9)
      end if

      return
   end subroutine ch4_cart_to_inter

   !----------------------------------------------------------
   !> calculate cross product of vector a and b
   subroutine cross_product(c, a, b)
      real(8) :: a(3), b(3)
      real(8) :: c(3)
      c(1) = a(2)*b(3) - a(3)*b(2)
      c(2) = a(3)*b(1) - a(1)*b(3)
      c(3) = a(1)*b(2) - a(2)*b(1)
      return
   end subroutine cross_product

   function norm2(vec) result (res)
   implicit none
   real(8) :: vec(3), res
   res = sqrt(dot_product(vec,vec))
   end function

end module ch4pes
