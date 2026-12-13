! CH2O PES adapted from the supplementary material of JCP 134, 244307 (2011).
! The public flag-based path uses the analytic gradient in cartesian_pes.
! The separate H2CO_POT_CART_B_DV entry retains the original Tapenade 3.10
! forward-over-reverse code and its AD stack.
MODULE PES_H2CO
   use pimd_pes_status
  USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
  IMPLICIT NONE
! size of internal coordinates (3*N-6)
  INTEGER, PARAMETER :: nr=6
! size of cartesian coordinates (3*N)
  INTEGER, PARAMETER :: nx=12
  INTEGER, PARAMETER :: nparams=127
! ideg(6,nparams), initializing with fortran intrinsic function
!  reshape([ ..., ..., ... ],[6,nparams])
  INTEGER, PARAMETER :: ideg(6, nparams)=RESHAPE((/0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0&
&   , 0, 2, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, &
&   0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 4&
&   , 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 0, &
&   0, 0, 0, 3, 0, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0&
&   , 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 3, 0, 0, 0, &
&   0, 0, 4, 0, 0, 0, 2, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0, 2, 0&
&   , 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 0, &
&   0, 2, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 2, 1&
&   , 0, 1, 0, 0, 2, 0, 0, 1, 0, 0, 1, 1, 0, 2, 0, 0, 1, 0, 0, 3, 0, 0, &
&   0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 2, 0, 1, 1&
&   , 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0, 2, 0, 1, 0, 0, &
&   0, 0, 2, 1, 0, 0, 1, 0, 2, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 1, 1, 1, 0&
&   , 0, 1, 1, 1, 0, 0, 0, 0, 2, 1, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, &
&   3, 1, 0, 0, 0, 0, 2, 2, 0, 1, 0, 0, 3, 0, 0, 1, 0, 0, 2, 1, 0, 2, 0&
&   , 0, 2, 0, 0, 2, 0, 0, 1, 1, 0, 3, 0, 0, 1, 0, 0, 4, 0, 0, 0, 0, 0, &
&   0, 1, 0, 3, 0, 0, 0, 1, 0, 2, 1, 0, 0, 1, 0, 1, 2, 0, 0, 1, 0, 0, 3&
&   , 0, 1, 1, 0, 2, 0, 0, 1, 1, 0, 0, 2, 0, 2, 1, 0, 1, 0, 0, 3, 1, 0, &
&   0, 0, 0, 0, 2, 0, 2, 0, 0, 0, 2, 0, 1, 1, 0, 0, 2, 0, 0, 2, 0, 1, 2&
&   , 0, 1, 0, 0, 2, 2, 0, 0, 0, 0, 0, 3, 0, 1, 0, 0, 0, 3, 0, 0, 1, 0, &
&   1, 3, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 1, 1, 2, 0, 0, 0, 1, 1, 1, 1&
&   , 0, 1, 1, 1, 1, 0, 0, 2, 1, 1, 0, 0, 0, 0, 2, 1, 1, 0, 0, 0, 2, 1, &
&   0, 1, 0, 1, 2, 1, 0, 0, 0, 0, 3, 1, 0, 0, 0, 0, 5, 0, 0, 0, 0, 5, 0&
&   , 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 3, 2, 0, 0, 0, 0, 4, 1, 0, &
&   0, 0, 0, 5, 1, 0, 0, 0, 0, 2, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 0&
&   , 1, 2, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, &
&   0, 0, 1, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 3, 0, 1, 0, 0&
&   , 0, 2, 1, 1, 2, 0, 0, 1, 0, 1, 3, 0, 0, 0, 0, 1, 0, 1, 0, 2, 0, 1, &
&   0, 1, 0, 1, 1, 1, 0, 3, 0, 0, 0, 1, 0, 0, 0, 4, 0, 1, 0, 0, 0, 3, 1&
&   , 1, 1, 0, 0, 2, 1, 1, 0, 1, 0, 3, 0, 1, 0, 1, 0, 0, 3, 1, 5, 0, 0, &
&   0, 0, 1, 0, 0, 0, 6, 0, 1, 0, 0, 0, 2, 0, 2, 0, 0, 0, 1, 1, 2, 1, 0&
&   , 0, 1, 0, 2, 2, 0, 0, 0, 0, 2, 0, 1, 0, 1, 0, 2, 0, 2, 0, 0, 0, 2, &
&   0, 1, 1, 0, 0, 2, 0, 1, 0, 1, 1, 2, 0, 1, 0, 0, 2, 2, 0, 0, 0, 2, 2&
&   , 2, 2, 0, 0, 1, 1, 2, 4, 0, 0, 0, 0, 2, 0, 1, 0, 0, 3, 2, 0, 2, 0, &
&   1, 1, 2, 0, 0, 0, 5, 0, 2/), (/6, nparams/))
!
  REAL*8 :: param(nparams)=(/1.20754430d0, 1.62744135d-02, &
&   5.92119950d-03, -4.12485709d-03, 4.94739899d-03, 1.10221709d0, &
&   2.08797432d-02, 7.91060546d-03, 3.41265619d-03, 0.0d0, 2.123948763d0&
&   , -1.03629709d-01, -6.63007811d-03, 0.0d0, 0.0d0, &
&   0.24567008829125d+04, 0.15553311510760d+01, 0.13186599387209d+05, &
&   0.51120571979011d+04, -0.74789021644976d+03, 0.44950425119273d+04, &
&   0.30679045180104d+05, 0.20205919045452d+05, 0.31078935581033d+05, &
&   0.33335791424635d+06, 0.48494583585410d+03, -0.76389864268667d+04, &
&   0.41572101580045d+05, 0.12417418295148d+06, 0.37098209693443d+04, &
&   0.11955733464628d+04, 0.21542350211267d+05, -0.28896642841591d+05, &
&   0.15933516837669d+05, -0.36101918809551d+05, -0.45713634260943d+06, &
&   -0.12850801121474d+05, -0.13385590807562d+05, -0.48082199592944d+04&
&   , 0.29375383893740d+05, 0.95988624240341d+05, 0.28767774777197d+05, &
&   0.43888786872078d+04, -0.21876388971459d+05, -0.21868701499004d+05, &
&   -0.12387393018460d+06, 0.60488370529737d+05, 0.12117563121234d+05, &
&   0.13701184815566d+05, 0.35343519379888d+03, 0.37275685121664d+04, &
&   0.11224659156072d+05, 0.12358855747942d+05, -0.41790066350475d+05, &
&   0.58230441180554d+04, -0.68819616420783d+04, -0.20579020604897d+06, &
&   0.21366354504066d+06, 0.54432751161695d+04, -0.95499632102079d+05, -&
&   0.17174882546825d+05, 0.64606918330869d+05, 0.77096690119443d+05, &
&   0.18615897708677d+06, 0.21776256473240d+06, -0.96027574253077d+06, &
&   0.12173439461794d+05, 0.51480792624517d+03, -0.22939900407606d+05, -&
&   0.13780916463570d+06, -0.14046912813151d+06, -0.64160233871952d+05, &
&   0.20917469666047d+05, -0.57319786193043d+05, 0.22286889359128d+05, &
&   0.26367127908558d+05, 0.11121994020079d+06, 0.45983189864024d+06, &
&   0.94518133485709d+05, -0.63236962744159d+05, -0.85797113684513d+05, &
&   -0.28456892947067d+06, -0.42094085989489d+05, 0.77982433797306d+05, &
&   -0.67703860292580d+05, -0.40263946666897d+04, -0.41418386532816d+05&
&   , -0.47974833419733d+04, -0.17708788819713d+05, -&
&   0.36360135485485d+04, -0.35389177756013d+04, -0.15252963237020d+05, &
&   -0.63951302087623d+05, -0.21385791937848d+04, 0.31990507439634d+05, &
&   -0.13901301627252d+05, -0.24225258910867d+05, 0.19787566256501d+05, &
&   -0.21721752736954d+05, -0.12579510269639d+05, 0.30678032088186d+05, &
&   -0.17192278648811d+06, 0.19946923203868d+05, 0.10021494655921d+05, &
&   0.42597963491363d+04, -0.20332832347899d+05, 0.80126631523028d+03, &
&   0.19899623702685d+05, -0.47453132726241d+05, -0.44007717181270d+06, &
&   0.60316094796417d+06, -0.83199729893669d+04, -0.11161272243206d+05, &
&   0.79451837823471d+04, 0.19026451972885d+05, -0.50270932664637d+03, &
&   0.32301275628634d+05, -0.86941435777133d+03, -0.18248603699815d+05, &
&   -0.54257681322310d+05, 0.92022352726839d+05, 0.23250428001081d+04, &
&   0.31144855257018d+06, 0.72517784853771d+06, 0.66432082628965d+06, -&
&   0.94394393803952d+06, -0.25143241256811d+05/)

  private :: fitted_polynomial, cartesian_pes
CONTAINS

! Calculate the potential value and derivatives via cartesian coordinates.
!
! First transform cartesian to internal coordinates,
! then use the original procedure of reference to compute potential.
!
! Derivatives are modified from transformed code by TAPENADE
! with Forward on Reverse mode, automatically generated 
!
!     x(1:3).....O            
!     x(4:6).....C        r(1)...C-O
!     x(7:9).....H1  ==>  r(2)...H1-C   r(4)...H1-C-O
!     x(10:12)...H2       r(3)...H2-C   r(5)...H2-C-O  r(6)...H2-C-O-H1
!                   
! [in] cart  :  cartesian coordinates, in au, see above for details 
! [out]   v  :  potential energy, in au
!      dv :  gradients
!     d2v :  hessian
!
  SUBROUTINE H2CO_POT_CART_B_DV(cart, v, dv, d2v) bind(c, name="pes_hcho_pot_cart_b_dv")
    USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
    IMPLICIT NONE
    REAL*8, INTENT(IN) :: cart(nx)
    REAL*8 :: cartd(nbdirsmax, nx)
    REAL*8 :: dv(nx)
    REAL*8 :: d2v(nbdirsmax, nx)
    REAL*8 :: v
    REAL*8 :: vb
    REAL*8, DIMENSION(nbdirsmax) :: vbd
! angstrom
    REAL*8, PARAMETER :: au2ang=0.5291772d0
! au
    REAL*8, PARAMETER :: cminv=4.5563353d-6
    INTEGER :: i, j
    REAL*8 :: x(nx)
    REAL*8 :: xd(nbdirsmax, nx)
    REAL*8 :: xb(nx)
    REAL*8 :: xbd(nbdirsmax, nx)
! intermediate values, all in func type
    REAL*8 :: cosa, cosb, cosc, sina, sinb, cost
    REAL*8, DIMENSION(nbdirsmax) :: cosad, cosbd, coscd, sinad, sinbd, &
&   costd
    REAL*8 :: cosab, cosbb, coscb, sinab, sinbb, costb
    REAL*8, DIMENSION(nbdirsmax) :: cosabd, cosbbd, coscbd, sinabd, &
&   sinbbd, costbd
    REAL*8 :: vco(3), vch1(3), vch2(3)
    REAL*8 :: vcod(nbdirsmax, 3), vch1d(nbdirsmax, 3), vch2d(nbdirsmax, &
&   3)
    REAL*8 :: vcob(3), vch1b(3), vch2b(3)
    REAL*8 :: vcobd(nbdirsmax, 3), vch1bd(nbdirsmax, 3), vch2bd(&
&   nbdirsmax, 3)
    REAL*8 :: r(nr), cosrho, xieq(5)
    REAL*8 :: rd(nbdirsmax, nr), cosrhod(nbdirsmax), xieqd(nbdirsmax, 5)
    REAL*8 :: rb(nr), cosrhob, xieqb(5)
    REAL*8 :: rbd(nbdirsmax, nr), cosrhobd(nbdirsmax), xieqbd(nbdirsmax&
&   , 5)
    REAL*8 :: y(6), xi(6), xp1, xp2
    REAL*8 :: yd(nbdirsmax, 6), xid(nbdirsmax, 6)
    REAL*8 :: yb(6), xib(6)
    REAL*8 :: ybd(nbdirsmax, 6), xibd(nbdirsmax, 6)
! parameters
    INTEGER :: iparam, kdeg(6)
    INTRINSIC ABS
    INTRINSIC ACOS
    INTRINSIC SQRT
    INTRINSIC EXP
    REAL*8 :: result1
    REAL*8, DIMENSION(nbdirsmax) :: result1d
    REAL*8 :: result1b
    REAL*8, DIMENSION(nbdirsmax) :: result1bd
    INTEGER :: branch
    REAL*8 :: tempb9
    REAL*8, DIMENSION(nbdirsmax) :: tempb9d
    REAL*8 :: tempb8
    REAL*8, DIMENSION(nbdirsmax) :: tempb8d
    REAL*8 :: tempb7
    REAL*8, DIMENSION(nbdirsmax) :: tempb7d
    REAL*8 :: tempb6
    REAL*8, DIMENSION(nbdirsmax) :: tempb6d
    REAL*8 :: tempb5
    REAL*8, DIMENSION(nbdirsmax) :: tempb5d
    REAL*8 :: tempb4
    REAL*8, DIMENSION(nbdirsmax) :: tempb4d
    REAL*8 :: tempb3
    REAL*8, DIMENSION(nbdirsmax) :: tempb3d
    REAL*8 :: tempb2
    REAL*8, DIMENSION(nbdirsmax) :: tempb2d
    REAL*8 :: tempb1
    REAL*8, DIMENSION(nbdirsmax) :: tempb1d
    REAL*8 :: tempb0
    REAL*8, DIMENSION(nbdirsmax) :: tempb0d
    REAL*8 :: tempb
    REAL*8, DIMENSION(nbdirsmax) :: tempbd
    REAL*8 :: abs1
    REAL*8 :: abs0
    EXTERNAL PUSHREAL8
    EXTERNAL PUSHCONTROL1B
    EXTERNAL POPCONTROL1B
    EXTERNAL POPREAL8
    INTRINSIC INT
    REAL*8 :: arg1
    REAL*8, DIMENSION(nbdirsmax) :: arg1d
    REAL*8 :: pwr1
    REAL*8, DIMENSION(nbdirsmax) :: pwr1d
    INTEGER :: pwy1
    REAL*8 :: result10
    REAL*8, DIMENSION(nbdirsmax) :: result10d
    INTEGER :: nd
    INTEGER,parameter :: nbdirs=nbdirsmax

    vb = 1.0d0
    vbd = 0.0d0
    cartd = 0.0d0
    do i =1,nx
       cartd(i,i) = 1.0d0
    end do

    DO nd=1,nbdirs
! input coordinates in au, convert to angstrom
      xd(nd, :) = au2ang*cartd(nd, :)
! vectors
      vcod(nd, :) = xd(nd, 1:3) - xd(nd, 4:6)
      vch1d(nd, :) = xd(nd, 7:9) - xd(nd, 4:6)
      vch2d(nd, :) = xd(nd, 10:12) - xd(nd, 4:6)
! lengths
      rd(nd, :) = 0.0_8
    END DO
    x = cart*au2ang
    vco = x(1:3) - x(4:6)
    vch1 = x(7:9) - x(4:6)
    vch2 = x(10:12) - x(4:6)
    CALL LENGTH_DV(vco, vcod, r(1), rd(:, 1))
    CALL LENGTH_DV(vch1, vch1d, r(2), rd(:, 2))
    CALL LENGTH_DV(vch2, vch2d, r(3), rd(:, 3))
    IF (r(1) .EQ. 0.0d0) THEN
      pes_error = 1
      return
    ELSE IF (r(2) .EQ. 0.0d0) THEN
      pes_error = 1
      return
    ELSE IF (r(3) .EQ. 0.0d0) THEN
      pes_error = 1
      return
    ELSE
! angles
      CALL DOT_DV(vco, vcod, vch1, vch1d, result1, result1d)
      DO nd=1,nbdirs
        cosad(nd) = (result1d(nd)*r(1)*r(2)-result1*(rd(nd, 1)*r(2)+r(1)&
&         *rd(nd, 2)))/(r(1)*r(2))**2
      END DO
      cosa = result1/(r(1)*r(2))
      IF (cosa .GE. 0.) THEN
        abs0 = cosa
      ELSE
        abs0 = -cosa
      END IF
      IF (abs0 .GE. 1d0) THEN
        pes_error = 1
        return
      ELSE
        CALL PUSHREAL8_DV(r(4), rd(:, 4), nbdirs)
        r(4) = ACOS(cosa)
        !CALL PUSHREAL8(result1)
        CALL PUSHREAL8_DV(result1,result1d, nbdirs)
        CALL DOT_DV(vco, vcod, vch2, vch2d, result1, result1d)
        DO nd=1,nbdirs
          IF (cosa .EQ. 1.0 .OR. cosa .EQ. (-1.0)) THEN
            rd(nd, 4) = 0.0_8
          ELSE
            rd(nd, 4) = -(cosad(nd)/SQRT(1.0-cosa**2))
          END IF
          cosbd(nd) = (result1d(nd)*r(1)*r(3)-result1*(rd(nd, 1)*r(3)+r(&
&           1)*rd(nd, 3)))/(r(1)*r(3))**2
        END DO
        cosb = result1/(r(1)*r(3))
        IF (cosb .GE. 0.) THEN
          abs1 = cosb
        ELSE
          abs1 = -cosb
        END IF
        IF (abs1 .GE. 1d0) THEN
          ! Undo the first angle's saves before returning to the caller.
          CALL POPREAL8_DV(result1, result1d, nbdirs)
          CALL POPREAL8_DV(r(4), rd(:, 4), nbdirs)
          pes_error = 1
          return
        ELSE
          CALL PUSHREAL8_DV(r(5), rd(:, 5), nbdirs)
          r(5) = ACOS(cosb)
          !CALL PUSHREAL8(result1)
           CALL PUSHREAL8_dv(result1,result1d, nbdirs)
          CALL DOT_DV(vch1, vch1d, vch2, vch2d, result1, result1d)
          arg1 = 1.0d0 - cosa*cosa
          DO nd=1,nbdirs
            IF (cosb .EQ. 1.0 .OR. cosb .EQ. (-1.0)) THEN
              rd(nd, 5) = 0.0_8
            ELSE
              rd(nd, 5) = -(cosbd(nd)/SQRT(1.0-cosb**2))
            END IF
            coscd(nd) = (result1d(nd)*r(2)*r(3)-result1*(rd(nd, 2)*r(3)+&
&             r(2)*rd(nd, 3)))/(r(2)*r(3))**2
! dihedral angle
!   H1
!    \                        Cos[H1CH2] - Cos[OCH1]*Cos[OCH2]
!     C---O    Cos[H1COH2] =  ------------------------------- 
!    /                              Sin[OCH1]*Sin[OCH2]
!  H2
            arg1d(nd) = -(cosad(nd)*cosa) - cosa*cosad(nd)
            IF (arg1 .EQ. 0.0) THEN
              sinad(nd) = 0.0_8
            ELSE
              sinad(nd) = arg1d(nd)/(2.0*SQRT(arg1))
            END IF
            arg1d(nd) = -(cosbd(nd)*cosb) - cosb*cosbd(nd)
          END DO
          cosc = result1/(r(2)*r(3))
          sina = SQRT(arg1)
          arg1 = 1.0d0 - cosb*cosb
          sinb = SQRT(arg1)
          DO nd=1,nbdirs
            IF (arg1 .EQ. 0.0) THEN
              sinbd(nd) = 0.0_8
            ELSE
              sinbd(nd) = arg1d(nd)/(2.0*SQRT(arg1))
            END IF
            costd(nd) = ((coscd(nd)-cosad(nd)*cosb-cosa*cosbd(nd))*sina*&
&             sinb-(cosc-cosa*cosb)*(sinad(nd)*sinb+sina*sinbd(nd)))/(&
&             sina*sinb)**2
!r(6) = acos(cosT)
! calculate potential v from internal coordinates r(1:6), 
! but r(6) is not used, since only the cosine value of r(6) is required.
            cosrhod(nd) = costd(nd)
          END DO
          cost = (cosc-cosa*cosb)/(sina*sinb)
          cosrho = cost + 1d0
          xieq(1) = 0.0d0
          DO nd=1,nbdirs
            xieqd(nd, :) = 0.0_8
          END DO
          DO i=1,5
            DO nd=1,nbdirs
              IF (cosrho .GT. 0.0 .OR. (cosrho .LT. 0.0 .AND. ideg(1, i)&
&                 .EQ. INT(ideg(1, i)))) THEN
                pwr1d(nd) = ideg(1, i)*cosrho**(ideg(1, i)-1)*cosrhod(nd&
&                 )
              ELSE IF (cosrho .EQ. 0.0 .AND. ideg(1, i) .EQ. 1.0) THEN
                pwr1d(nd) = cosrhod(nd)
              ELSE
                pwr1d(nd) = 0.0
              END IF
              xieqd(nd, 1) = xieqd(nd, 1) + param(i)*pwr1d(nd)
            END DO
            pwr1 = cosrho**ideg(1, i)
            xieq(1) = xieq(1) + param(i)*pwr1
          END DO
          DO nd=1,nbdirs
            xieqd(nd, 2) = 0.0_8
          END DO
          xieq(2) = 0.0d0
          DO i=6,10
            DO nd=1,nbdirs
              IF (cosrho .GT. 0.0 .OR. (cosrho .LT. 0.0 .AND. ideg(2, i)&
&                 .EQ. INT(ideg(2, i)))) THEN
                pwr1d(nd) = ideg(2, i)*cosrho**(ideg(2, i)-1)*cosrhod(nd&
&                 )
              ELSE IF (cosrho .EQ. 0.0 .AND. ideg(2, i) .EQ. 1.0) THEN
                pwr1d(nd) = cosrhod(nd)
              ELSE
                pwr1d(nd) = 0.0
              END IF
              xieqd(nd, 2) = xieqd(nd, 2) + param(i)*pwr1d(nd)
            END DO
            pwr1 = cosrho**ideg(2, i)
            xieq(2) = xieq(2) + param(i)*pwr1
          END DO
          DO nd=1,nbdirs
            xieqd(nd, 3) = xieqd(nd, 2)
            xieqd(nd, 4) = 0.0_8
          END DO
          xieq(3) = xieq(2)
          xieq(4) = 0.0d0
          DO i=11,15
            DO nd=1,nbdirs
              IF (cosrho .GT. 0.0 .OR. (cosrho .LT. 0.0 .AND. ideg(4, i)&
&                 .EQ. INT(ideg(4, i)))) THEN
                pwr1d(nd) = ideg(4, i)*cosrho**(ideg(4, i)-1)*cosrhod(nd&
&                 )
              ELSE IF (cosrho .EQ. 0.0 .AND. ideg(4, i) .EQ. 1.0) THEN
                pwr1d(nd) = cosrhod(nd)
              ELSE
                pwr1d(nd) = 0.0
              END IF
              xieqd(nd, 4) = xieqd(nd, 4) + param(i)*pwr1d(nd)
            END DO
            pwr1 = cosrho**ideg(4, i)
            xieq(4) = xieq(4) + param(i)*pwr1
          END DO
          xieq(5) = xieq(4)
          arg1 = -(r(1)-xieq(1))
          DO nd=1,nbdirs
            xieqd(nd, 5) = xieqd(nd, 4)
            arg1d(nd) = -(rd(nd, 1)-xieqd(nd, 1))
            yd(nd, :) = 0.0_8
            yd(nd, 1) = -(arg1d(nd)*EXP(arg1))
            arg1d(nd) = -(rd(nd, 2)-xieqd(nd, 2))
          END DO
          y(1) = 1.0d0 - EXP(arg1)
          arg1 = -(r(2)-xieq(2))
          DO nd=1,nbdirs
            yd(nd, 2) = -(arg1d(nd)*EXP(arg1))
            arg1d(nd) = -(rd(nd, 3)-xieqd(nd, 3))
          END DO
          y(2) = 1.0d0 - EXP(arg1)
          arg1 = -(r(3)-xieq(3))
          DO nd=1,nbdirs
            yd(nd, 3) = -(arg1d(nd)*EXP(arg1))
            yd(nd, 4) = rd(nd, 4) - xieqd(nd, 4)
            yd(nd, 5) = rd(nd, 5) - xieqd(nd, 5)
            yd(nd, 6) = cosrhod(nd)
          END DO
          y(3) = 1.0d0 - EXP(arg1)
          y(4) = r(4) - xieq(4)
          y(5) = r(5) - xieq(5)
          y(6) = cosrho
          DO nd=1,nbdirs
            xid(nd, :) = 0.0_8
          END DO
          DO iparam=16,nparams
            DO i=1,6
              CALL PUSHREAL8_DV(xi(i), xid(:, i), nbdirs)
              DO nd=1,nbdirs
                IF (y(i) .GT. 0.0 .OR. (y(i) .LT. 0.0 .AND. ideg(i, &
&                   iparam) .EQ. INT(ideg(i, iparam)))) THEN
                  xid(nd, i) = ideg(i, iparam)*y(i)**(ideg(i, iparam)-1)&
&                   *yd(nd, i)
                ELSE IF (y(i) .EQ. 0.0 .AND. ideg(i, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, i) = yd(nd, i)
                ELSE
                  xid(nd, i) = 0.0
                END IF
              END DO
              xi(i) = y(i)**ideg(i, iparam)
            END DO
            IF (ideg(2, iparam) .NE. ideg(3, iparam) .OR. ideg(4, iparam&
&               ) .NE. ideg(5, iparam)) THEN
              CALL PUSHREAL8_DV(xi(1), xid(:, 1), nbdirs)
              DO nd=1,nbdirs
                IF (y(1) .GT. 0.0 .OR. (y(1) .LT. 0.0 .AND. ideg(1, &
&                   iparam) .EQ. INT(ideg(1, iparam)))) THEN
                  xid(nd, 1) = ideg(1, iparam)*y(1)**(ideg(1, iparam)-1)&
&                   *yd(nd, 1)
                ELSE IF (y(1) .EQ. 0.0 .AND. ideg(1, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, 1) = yd(nd, 1)
                ELSE
                  xid(nd, 1) = 0.0
                END IF
              END DO
              xi(1) = y(1)**ideg(1, iparam)
              CALL PUSHREAL8_DV(xi(2), xid(:, 2), nbdirs)
              DO nd=1,nbdirs
                IF (y(2) .GT. 0.0 .OR. (y(2) .LT. 0.0 .AND. ideg(3, &
&                   iparam) .EQ. INT(ideg(3, iparam)))) THEN
                  xid(nd, 2) = ideg(3, iparam)*y(2)**(ideg(3, iparam)-1)&
&                   *yd(nd, 2)
                ELSE IF (y(2) .EQ. 0.0 .AND. ideg(3, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, 2) = yd(nd, 2)
                ELSE
                  xid(nd, 2) = 0.0
                END IF
              END DO
              xi(2) = y(2)**ideg(3, iparam)
              CALL PUSHREAL8_DV(xi(3), xid(:, 3), nbdirs)
              DO nd=1,nbdirs
                IF (y(3) .GT. 0.0 .OR. (y(3) .LT. 0.0 .AND. ideg(2, &
&                   iparam) .EQ. INT(ideg(2, iparam)))) THEN
                  xid(nd, 3) = ideg(2, iparam)*y(3)**(ideg(2, iparam)-1)&
&                   *yd(nd, 3)
                ELSE IF (y(3) .EQ. 0.0 .AND. ideg(2, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, 3) = yd(nd, 3)
                ELSE
                  xid(nd, 3) = 0.0
                END IF
              END DO
              xi(3) = y(3)**ideg(2, iparam)
              CALL PUSHREAL8_DV(xi(4), xid(:, 4), nbdirs)
              DO nd=1,nbdirs
                IF (y(4) .GT. 0.0 .OR. (y(4) .LT. 0.0 .AND. ideg(5, &
&                   iparam) .EQ. INT(ideg(5, iparam)))) THEN
                  xid(nd, 4) = ideg(5, iparam)*y(4)**(ideg(5, iparam)-1)&
&                   *yd(nd, 4)
                ELSE IF (y(4) .EQ. 0.0 .AND. ideg(5, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, 4) = yd(nd, 4)
                ELSE
                  xid(nd, 4) = 0.0
                END IF
              END DO
              xi(4) = y(4)**ideg(5, iparam)
              CALL PUSHREAL8_DV(xi(5), xid(:, 5), nbdirs)
              DO nd=1,nbdirs
                IF (y(5) .GT. 0.0 .OR. (y(5) .LT. 0.0 .AND. ideg(4, &
&                   iparam) .EQ. INT(ideg(4, iparam)))) THEN
                  xid(nd, 5) = ideg(4, iparam)*y(5)**(ideg(4, iparam)-1)&
&                   *yd(nd, 5)
                ELSE IF (y(5) .EQ. 0.0 .AND. ideg(4, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, 5) = yd(nd, 5)
                ELSE
                  xid(nd, 5) = 0.0
                END IF
              END DO
              xi(5) = y(5)**ideg(4, iparam)
              CALL PUSHREAL8_DV(xi(6), xid(:, 6), nbdirs)
              DO nd=1,nbdirs
                IF (y(6) .GT. 0.0 .OR. (y(6) .LT. 0.0 .AND. ideg(6, &
&                   iparam) .EQ. INT(ideg(6, iparam)))) THEN
                  xid(nd, 6) = ideg(6, iparam)*y(6)**(ideg(6, iparam)-1)&
&                   *yd(nd, 6)
                ELSE IF (y(6) .EQ. 0.0 .AND. ideg(6, iparam) .EQ. 1.0) &
&               THEN
                  xid(nd, 6) = yd(nd, 6)
                ELSE
                  xid(nd, 6) = 0.0
                END IF
              END DO
              xi(6) = y(6)**ideg(6, iparam)
              CALL PUSHCONTROL1B(1)
            ELSE
              CALL PUSHCONTROL1B(0)
            END IF
          END DO
          DO nd=1,nbdirs
            vbd(nd) = cminv*vbd(nd)
          END DO
          vb = cminv*vb
          yb = 0.0_8
          xib = 0.0_8
          DO nd=1,nbdirs
            ybd(nd, :) = 0.0_8
            xibd(nd, :) = 0.0_8
          END DO
          DO iparam=nparams,16,-1
            CALL POPCONTROL1B(branch)
            IF (branch .NE. 0) THEN
              DO nd=1,nbdirs
                result1bd(nd) = param(iparam)*vbd(nd)
              END DO
              result1b = param(iparam)*vb
              CALL PROD_B_DV(xi, xid, xib, xibd, result1b, result1bd)
              CALL POPREAL8_DV(xi(6), xid(:, 6), nbdirs)
              IF (.NOT.(y(6) .LE. 0.0 .AND. (ideg(6, iparam) .EQ. 0.0 &
&                 .OR. ideg(6, iparam) .NE. INT(ideg(6, iparam))))) THEN
                pwy1 = ideg(6, iparam) - 1
                pwr1 = y(6)**pwy1
                DO nd=1,nbdirs
                  IF (y(6) .GT. 0.0 .OR. (y(6) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(6)**(pwy1-1)*yd(nd, 6)
                  ELSE IF (y(6) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, 6)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, 6) = ybd(nd, 6) + ideg(6, iparam)*(pwr1d(nd)*&
&                   xib(6)+pwr1*xibd(nd, 6))
                END DO
                yb(6) = yb(6) + ideg(6, iparam)*pwr1*xib(6)
              END IF
              DO nd=1,nbdirs
                xibd(nd, 6) = 0.0_8
              END DO
              xib(6) = 0.0_8
              CALL POPREAL8_DV(xi(5), xid(:, 5), nbdirs)
              IF (.NOT.(y(5) .LE. 0.0 .AND. (ideg(4, iparam) .EQ. 0.0 &
&                 .OR. ideg(4, iparam) .NE. INT(ideg(4, iparam))))) THEN
                pwy1 = ideg(4, iparam) - 1
                pwr1 = y(5)**pwy1
                DO nd=1,nbdirs
                  IF (y(5) .GT. 0.0 .OR. (y(5) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(5)**(pwy1-1)*yd(nd, 5)
                  ELSE IF (y(5) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, 5)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, 5) = ybd(nd, 5) + ideg(4, iparam)*(pwr1d(nd)*&
&                   xib(5)+pwr1*xibd(nd, 5))
                END DO
                yb(5) = yb(5) + ideg(4, iparam)*pwr1*xib(5)
              END IF
              DO nd=1,nbdirs
                xibd(nd, 5) = 0.0_8
              END DO
              xib(5) = 0.0_8
              CALL POPREAL8_DV(xi(4), xid(:, 4), nbdirs)
              IF (.NOT.(y(4) .LE. 0.0 .AND. (ideg(5, iparam) .EQ. 0.0 &
&                 .OR. ideg(5, iparam) .NE. INT(ideg(5, iparam))))) THEN
                pwy1 = ideg(5, iparam) - 1
                pwr1 = y(4)**pwy1
                DO nd=1,nbdirs
                  IF (y(4) .GT. 0.0 .OR. (y(4) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(4)**(pwy1-1)*yd(nd, 4)
                  ELSE IF (y(4) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, 4)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, 4) = ybd(nd, 4) + ideg(5, iparam)*(pwr1d(nd)*&
&                   xib(4)+pwr1*xibd(nd, 4))
                END DO
                yb(4) = yb(4) + ideg(5, iparam)*pwr1*xib(4)
              END IF
              DO nd=1,nbdirs
                xibd(nd, 4) = 0.0_8
              END DO
              xib(4) = 0.0_8
              CALL POPREAL8_DV(xi(3), xid(:, 3), nbdirs)
              IF (.NOT.(y(3) .LE. 0.0 .AND. (ideg(2, iparam) .EQ. 0.0 &
&                 .OR. ideg(2, iparam) .NE. INT(ideg(2, iparam))))) THEN
                pwy1 = ideg(2, iparam) - 1
                pwr1 = y(3)**pwy1
                DO nd=1,nbdirs
                  IF (y(3) .GT. 0.0 .OR. (y(3) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(3)**(pwy1-1)*yd(nd, 3)
                  ELSE IF (y(3) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, 3)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, 3) = ybd(nd, 3) + ideg(2, iparam)*(pwr1d(nd)*&
&                   xib(3)+pwr1*xibd(nd, 3))
                END DO
                yb(3) = yb(3) + ideg(2, iparam)*pwr1*xib(3)
              END IF
              DO nd=1,nbdirs
                xibd(nd, 3) = 0.0_8
              END DO
              xib(3) = 0.0_8
              CALL POPREAL8_DV(xi(2), xid(:, 2), nbdirs)
              IF (.NOT.(y(2) .LE. 0.0 .AND. (ideg(3, iparam) .EQ. 0.0 &
&                 .OR. ideg(3, iparam) .NE. INT(ideg(3, iparam))))) THEN
                pwy1 = ideg(3, iparam) - 1
                pwr1 = y(2)**pwy1
                DO nd=1,nbdirs
                  IF (y(2) .GT. 0.0 .OR. (y(2) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(2)**(pwy1-1)*yd(nd, 2)
                  ELSE IF (y(2) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, 2)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, 2) = ybd(nd, 2) + ideg(3, iparam)*(pwr1d(nd)*&
&                   xib(2)+pwr1*xibd(nd, 2))
                END DO
                yb(2) = yb(2) + ideg(3, iparam)*pwr1*xib(2)
              END IF
              DO nd=1,nbdirs
                xibd(nd, 2) = 0.0_8
              END DO
              xib(2) = 0.0_8
              CALL POPREAL8_DV(xi(1), xid(:, 1), nbdirs)
              IF (.NOT.(y(1) .LE. 0.0 .AND. (ideg(1, iparam) .EQ. 0.0 &
&                 .OR. ideg(1, iparam) .NE. INT(ideg(1, iparam))))) THEN
                pwy1 = ideg(1, iparam) - 1
                pwr1 = y(1)**pwy1
                DO nd=1,nbdirs
                  IF (y(1) .GT. 0.0 .OR. (y(1) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(1)**(pwy1-1)*yd(nd, 1)
                  ELSE IF (y(1) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, 1)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, 1) = ybd(nd, 1) + ideg(1, iparam)*(pwr1d(nd)*&
&                   xib(1)+pwr1*xibd(nd, 1))
                END DO
                yb(1) = yb(1) + ideg(1, iparam)*pwr1*xib(1)
              END IF
              DO nd=1,nbdirs
                xibd(nd, 1) = 0.0_8
              END DO
              xib(1) = 0.0_8
            END IF
            DO nd=1,nbdirs
              result1bd(nd) = param(iparam)*vbd(nd)
            END DO
            result1b = param(iparam)*vb
            CALL PROD_B_DV(xi, xid, xib, xibd, result1b, result1bd  )
            DO i=6,1,-1
              CALL POPREAL8_DV(xi(i), xid(:, i), nbdirs)
              IF (.NOT.(y(i) .LE. 0.0 .AND. (ideg(i, iparam) .EQ. 0.0 &
&                 .OR. ideg(i, iparam) .NE. INT(ideg(i, iparam))))) THEN
                pwy1 = ideg(i, iparam) - 1
                pwr1 = y(i)**pwy1
                DO nd=1,nbdirs
                  IF (y(i) .GT. 0.0 .OR. (y(i) .LT. 0.0 .AND. pwy1 .EQ. &
&                     INT(pwy1))) THEN
                    pwr1d(nd) = pwy1*y(i)**(pwy1-1)*yd(nd, i)
                  ELSE IF (y(i) .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                    pwr1d(nd) = yd(nd, i)
                  ELSE
                    pwr1d(nd) = 0.0
                  END IF
                  ybd(nd, i) = ybd(nd, i) + ideg(i, iparam)*(pwr1d(nd)*&
&                   xib(i)+pwr1*xibd(nd, i))
                END DO
                yb(i) = yb(i) + ideg(i, iparam)*pwr1*xib(i)
              END IF
              DO nd=1,nbdirs
                xibd(nd, i) = 0.0_8
              END DO
              xib(i) = 0.0_8
            END DO
          END DO
          cosrhob = yb(6)
          yb(6) = 0.0_8
          rb = 0.0_8
          xieqb = 0.0_8
          rb(5) = rb(5) + yb(5)
          xieqb(5) = xieqb(5) - yb(5)
          yb(5) = 0.0_8
          rb(4) = rb(4) + yb(4)
          xieqb(4) = xieqb(4) - yb(4)
          yb(4) = 0.0_8
          arg1 = xieq(3) - r(3)
          DO nd=1,nbdirs
            cosrhobd(nd) = ybd(nd, 6)
            ybd(nd, 6) = 0.0_8
            rbd(nd, :) = 0.0_8
            rbd(nd, 5) = ybd(nd, 5)
            xieqbd(nd, :) = 0.0_8
            xieqbd(nd, 5) = -ybd(nd, 5)
            ybd(nd, 5) = 0.0_8
            rbd(nd, 4) = rbd(nd, 4) + ybd(nd, 4)
            xieqbd(nd, 4) = xieqbd(nd, 4) - ybd(nd, 4)
            ybd(nd, 4) = 0.0_8
            arg1d(nd) = xieqd(nd, 3) - rd(nd, 3)
            tempb7d(nd) = -(arg1d(nd)*EXP(arg1)*yb(3)+EXP(arg1)*ybd(nd, &
&             3))
            xieqbd(nd, 3) = xieqbd(nd, 3) + tempb7d(nd)
            rbd(nd, 3) = rbd(nd, 3) - tempb7d(nd)
            ybd(nd, 3) = 0.0_8
            arg1d(nd) = xieqd(nd, 2) - rd(nd, 2)
          END DO
          tempb7 = -(EXP(arg1)*yb(3))
          xieqb(3) = xieqb(3) + tempb7
          rb(3) = rb(3) - tempb7
          yb(3) = 0.0_8
          arg1 = xieq(2) - r(2)
          DO nd=1,nbdirs
            tempb8d(nd) = -(arg1d(nd)*EXP(arg1)*yb(2)+EXP(arg1)*ybd(nd, &
&             2))
            xieqbd(nd, 2) = xieqbd(nd, 2) + tempb8d(nd)
            rbd(nd, 2) = rbd(nd, 2) - tempb8d(nd)
            ybd(nd, 2) = 0.0_8
            arg1d(nd) = xieqd(nd, 1) - rd(nd, 1)
          END DO
          tempb8 = -(EXP(arg1)*yb(2))
          xieqb(2) = xieqb(2) + tempb8
          rb(2) = rb(2) - tempb8
          yb(2) = 0.0_8
          arg1 = xieq(1) - r(1)
          DO nd=1,nbdirs
            tempb9d(nd) = -(arg1d(nd)*EXP(arg1)*yb(1)+EXP(arg1)*ybd(nd, &
&             1))
            xieqbd(nd, 1) = xieqbd(nd, 1) + tempb9d(nd)
            rbd(nd, 1) = rbd(nd, 1) - tempb9d(nd)
            xieqbd(nd, 4) = xieqbd(nd, 4) + xieqbd(nd, 5)
            xieqbd(nd, 5) = 0.0_8
          END DO
          tempb9 = -(EXP(arg1)*yb(1))
          xieqb(1) = xieqb(1) + tempb9
          rb(1) = rb(1) - tempb9
          xieqb(4) = xieqb(4) + xieqb(5)
          xieqb(5) = 0.0_8
          DO i=15,11,-1
            IF (.NOT.(cosrho .LE. 0.0 .AND. (ideg(4, i) .EQ. 0.0 .OR. &
&               ideg(4, i) .NE. INT(ideg(4, i))))) THEN
              pwy1 = ideg(4, i) - 1
              pwr1 = cosrho**pwy1
              DO nd=1,nbdirs
                IF (cosrho .GT. 0.0 .OR. (cosrho .LT. 0.0 .AND. pwy1 &
&                   .EQ. INT(pwy1))) THEN
                  pwr1d(nd) = pwy1*cosrho**(pwy1-1)*cosrhod(nd)
                ELSE IF (cosrho .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                  pwr1d(nd) = cosrhod(nd)
                ELSE
                  pwr1d(nd) = 0.0
                END IF
                cosrhobd(nd) = cosrhobd(nd) + param(i)*ideg(4, i)*(pwr1d&
&                 (nd)*xieqb(4)+pwr1*xieqbd(nd, 4))
              END DO
              cosrhob = cosrhob + param(i)*ideg(4, i)*pwr1*xieqb(4)
            END IF
          END DO
          DO nd=1,nbdirs
            xieqbd(nd, 4) = 0.0_8
            xieqbd(nd, 2) = xieqbd(nd, 2) + xieqbd(nd, 3)
            xieqbd(nd, 3) = 0.0_8
          END DO
          xieqb(4) = 0.0_8
          xieqb(2) = xieqb(2) + xieqb(3)
          xieqb(3) = 0.0_8
          DO i=10,6,-1
            IF (.NOT.(cosrho .LE. 0.0 .AND. (ideg(2, i) .EQ. 0.0 .OR. &
&               ideg(2, i) .NE. INT(ideg(2, i))))) THEN
              pwy1 = ideg(2, i) - 1
              pwr1 = cosrho**pwy1
              DO nd=1,nbdirs
                IF (cosrho .GT. 0.0 .OR. (cosrho .LT. 0.0 .AND. pwy1 &
&                   .EQ. INT(pwy1))) THEN
                  pwr1d(nd) = pwy1*cosrho**(pwy1-1)*cosrhod(nd)
                ELSE IF (cosrho .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                  pwr1d(nd) = cosrhod(nd)
                ELSE
                  pwr1d(nd) = 0.0
                END IF
                cosrhobd(nd) = cosrhobd(nd) + param(i)*ideg(2, i)*(pwr1d&
&                 (nd)*xieqb(2)+pwr1*xieqbd(nd, 2))
              END DO
              cosrhob = cosrhob + param(i)*ideg(2, i)*pwr1*xieqb(2)
            END IF
          END DO
          DO nd=1,nbdirs
            xieqbd(nd, 2) = 0.0_8
          END DO
          xieqb(2) = 0.0_8
          DO i=5,1,-1
            IF (.NOT.(cosrho .LE. 0.0 .AND. (ideg(1, i) .EQ. 0.0 .OR. &
&               ideg(1, i) .NE. INT(ideg(1, i))))) THEN
              pwy1 = ideg(1, i) - 1
              pwr1 = cosrho**pwy1
              DO nd=1,nbdirs
                IF (cosrho .GT. 0.0 .OR. (cosrho .LT. 0.0 .AND. pwy1 &
&                   .EQ. INT(pwy1))) THEN
                  pwr1d(nd) = pwy1*cosrho**(pwy1-1)*cosrhod(nd)
                ELSE IF (cosrho .EQ. 0.0 .AND. pwy1 .EQ. 1.0) THEN
                  pwr1d(nd) = cosrhod(nd)
                ELSE
                  pwr1d(nd) = 0.0
                END IF
                cosrhobd(nd) = cosrhobd(nd) + param(i)*ideg(1, i)*(pwr1d&
&                 (nd)*xieqb(1)+pwr1*xieqbd(nd, 1))
              END DO
              cosrhob = cosrhob + param(i)*ideg(1, i)*pwr1*xieqb(1)
            END IF
          END DO
          costb = cosrhob
          tempb3 = costb/(sina*sinb)
          tempb4 = -((cosc-cosa*cosb)*tempb3/(sina*sinb))
          DO nd=1,nbdirs
            costbd(nd) = cosrhobd(nd)
            tempb3d(nd) = (costbd(nd)*sina*sinb-costb*(sinad(nd)*sinb+&
&             sina*sinbd(nd)))/(sina*sinb)**2
            tempb4d(nd) = -((((coscd(nd)-cosad(nd)*cosb-cosa*cosbd(nd))*&
&             tempb3+(cosc-cosa*cosb)*tempb3d(nd))*sina*sinb-(cosc-cosa*&
&             cosb)*tempb3*(sinad(nd)*sinb+sina*sinbd(nd)))/(sina*sinb)&
&             **2)
            coscbd(nd) = tempb3d(nd)
            sinabd(nd) = sinbd(nd)*tempb4 + sinb*tempb4d(nd)
          END DO
          coscb = tempb3
          sinab = sinb*tempb4
          IF (1.0d0 - cosa**2 .EQ. 0.0) THEN
            DO nd=1,nbdirs
              cosabd(nd) = -(cosbd(nd)*tempb3+cosb*tempb3d(nd))
            END DO
            cosab = -(cosb*tempb3)
          ELSE
            arg1 = 1.0d0 - cosa**2
            result10 = SQRT(arg1)
            DO nd=1,nbdirs
              arg1d(nd) = -(2*cosa*cosad(nd))
              IF (arg1 .EQ. 0.0) THEN
                result10d(nd) = 0.0_8
              ELSE
                result10d(nd) = arg1d(nd)/(2.0*SQRT(arg1))
              END IF
              cosabd(nd) = -((2*(cosad(nd)*sinab+cosa*sinabd(nd))*2.0*&
&               result10-2*cosa*sinab*2.0*result10d(nd))/(2.0*result10)&
&               **2) - cosbd(nd)*tempb3 - cosb*tempb3d(nd)
            END DO
            cosab = -(2*cosa*sinab/(2.0*result10)) - cosb*tempb3
          END IF
          DO nd=1,nbdirs
            sinbbd(nd) = sinad(nd)*tempb4 + sina*tempb4d(nd)
          END DO
          sinbb = sina*tempb4
          IF (1.0d0 - cosb**2 .EQ. 0.0) THEN
            DO nd=1,nbdirs
              cosbbd(nd) = -(cosad(nd)*tempb3+cosa*tempb3d(nd))
            END DO
            cosbb = -(cosa*tempb3)
          ELSE
            arg1 = 1.0d0 - cosb**2
            result10 = SQRT(arg1)
            DO nd=1,nbdirs
              arg1d(nd) = -(2*cosb*cosbd(nd))
              IF (arg1 .EQ. 0.0) THEN
                result10d(nd) = 0.0_8
              ELSE
                result10d(nd) = arg1d(nd)/(2.0*SQRT(arg1))
              END IF
              cosbbd(nd) = -((2*(cosbd(nd)*sinbb+cosb*sinbbd(nd))*2.0*&
&               result10-2*cosb*sinbb*2.0*result10d(nd))/(2.0*result10)&
&               **2) - cosad(nd)*tempb3 - cosa*tempb3d(nd)
            END DO
            cosbb = -(2*cosb*sinbb/(2.0*result10)) - cosa*tempb3
          END IF
          tempb5 = coscb/(r(2)*r(3))
          tempb6 = -(result1*tempb5/(r(2)*r(3)))
          DO nd=1,nbdirs
            tempb5d(nd) = (coscbd(nd)*r(2)*r(3)-coscb*(rd(nd, 2)*r(3)+r(&
&             2)*rd(nd, 3)))/(r(2)*r(3))**2
            tempb6d(nd) = -(((result1d(nd)*tempb5+result1*tempb5d(nd))*r&
&             (2)*r(3)-result1*tempb5*(rd(nd, 2)*r(3)+r(2)*rd(nd, 3)))/(&
&             r(2)*r(3))**2)
            result1bd(nd) = tempb5d(nd)
            rbd(nd, 2) = rbd(nd, 2) + rd(nd, 3)*tempb6 + r(3)*tempb6d(nd&
&             )
            rbd(nd, 3) = rbd(nd, 3) + rd(nd, 2)*tempb6 + r(2)*tempb6d(nd&
&             )
            vch2bd(nd, :) = 0.0_8
            vch1bd(nd, :) = 0.0_8
          END DO
          result1b = tempb5
          rb(2) = rb(2) + r(3)*tempb6
          rb(3) = rb(3) + r(2)*tempb6
          CALL POPREAL8_DV(result1, result1d, nbdirs)
          vch1b = 0.0_8
          vch2b = 0.0_8
          CALL DOT_B_DV(vch1, vch1d, vch1b, vch1bd, vch2, vch2d, vch2b, &
&                 vch2bd, result1b, result1bd)
          CALL POPREAL8_DV(r(5), rd(:, 5), nbdirs)
          IF (.NOT.(cosb .EQ. 1.0 .OR. cosb .EQ. -1.0)) THEN
            arg1 = 1.0 - cosb**2
            result10 = SQRT(arg1)
            DO nd=1,nbdirs
              arg1d(nd) = -(2*cosb*cosbd(nd))
              IF (arg1 .EQ. 0.0) THEN
                result10d(nd) = 0.0_8
              ELSE
                result10d(nd) = arg1d(nd)/(2.0*SQRT(arg1))
              END IF
              cosbbd(nd) = cosbbd(nd) - (rbd(nd, 5)*result10-rb(5)*&
&               result10d(nd))/result10**2
            END DO
            cosbb = cosbb - rb(5)/result10
          END IF
          tempb1 = cosbb/(r(1)*r(3))
          tempb2 = -(result1*tempb1/(r(1)*r(3)))
          DO nd=1,nbdirs
            rbd(nd, 5) = 0.0_8
            tempb1d(nd) = (cosbbd(nd)*r(1)*r(3)-cosbb*(rd(nd, 1)*r(3)+r(&
&             1)*rd(nd, 3)))/(r(1)*r(3))**2
            tempb2d(nd) = -(((result1d(nd)*tempb1+result1*tempb1d(nd))*r&
&             (1)*r(3)-result1*tempb1*(rd(nd, 1)*r(3)+r(1)*rd(nd, 3)))/(&
&             r(1)*r(3))**2)
            result1bd(nd) = tempb1d(nd)
            rbd(nd, 1) = rbd(nd, 1) + rd(nd, 3)*tempb2 + r(3)*tempb2d(nd&
&             )
            rbd(nd, 3) = rbd(nd, 3) + rd(nd, 1)*tempb2 + r(1)*tempb2d(nd&
&             )
            vcobd(nd, :) = 0.0_8
          END DO
          rb(5) = 0.0_8
          result1b = tempb1
          rb(1) = rb(1) + r(3)*tempb2
          rb(3) = rb(3) + r(1)*tempb2
          CALL POPREAL8_DV(result1, result1d, nbdirs)
          vcob = 0.0_8
          CALL DOT_B_DV(vco, vcod, vcob, vcobd, vch2, vch2d, vch2b, &
&                 vch2bd, result1b, result1bd)
          CALL POPREAL8_DV(r(4), rd(:, 4), nbdirs)
          IF (.NOT.(cosa .EQ. 1.0 .OR. cosa .EQ. -1.0)) THEN
            arg1 = 1.0 - cosa**2
            result10 = SQRT(arg1)
            DO nd=1,nbdirs
              arg1d(nd) = -(2*cosa*cosad(nd))
              IF (arg1 .EQ. 0.0) THEN
                result10d(nd) = 0.0_8
              ELSE
                result10d(nd) = arg1d(nd)/(2.0*SQRT(arg1))
              END IF
              cosabd(nd) = cosabd(nd) - (rbd(nd, 4)*result10-rb(4)*&
&               result10d(nd))/result10**2
            END DO
            cosab = cosab - rb(4)/result10
          END IF
          tempb = cosab/(r(1)*r(2))
          tempb0 = -(result1*tempb/(r(1)*r(2)))
          DO nd=1,nbdirs
            rbd(nd, 4) = 0.0_8
            tempbd(nd) = (cosabd(nd)*r(1)*r(2)-cosab*(rd(nd, 1)*r(2)+r(1&
&             )*rd(nd, 2)))/(r(1)*r(2))**2
            tempb0d(nd) = -(((result1d(nd)*tempb+result1*tempbd(nd))*r(1&
&             )*r(2)-result1*tempb*(rd(nd, 1)*r(2)+r(1)*rd(nd, 2)))/(r(1&
&             )*r(2))**2)
            result1bd(nd) = tempbd(nd)
            rbd(nd, 1) = rbd(nd, 1) + rd(nd, 2)*tempb0 + r(2)*tempb0d(nd&
&             )
            rbd(nd, 2) = rbd(nd, 2) + rd(nd, 1)*tempb0 + r(1)*tempb0d(nd&
&             )
            xbd(nd, :) = 0.0_8
          END DO
          rb(4) = 0.0_8
          result1b = tempb
          rb(1) = rb(1) + r(2)*tempb0
          rb(2) = rb(2) + r(1)*tempb0
          CALL DOT_B_DV(vco, vcod, vcob, vcobd, vch1, vch1d, vch1b, &
&                 vch1bd, result1b, result1bd)
          CALL LENGTH_B_DV(vch2, vch2d, vch2b, vch2bd, rb(3), rbd(:, 3)&
&                    )
          DO nd=1,nbdirs
            rbd(nd, 3) = 0.0_8
            xbd(nd, 10:12) = vch2bd(nd, :)
            xbd(nd, 4:6) = xbd(nd, 4:6) - vch2bd(nd, :)
          END DO
          rb(3) = 0.0_8
          CALL LENGTH_B_DV(vch1, vch1d, vch1b, vch1bd, rb(2), rbd(:, 2)&
&                    )
          DO nd=1,nbdirs
            rbd(nd, 2) = 0.0_8
            xbd(nd, 7:9) = xbd(nd, 7:9) + vch1bd(nd, :)
            xbd(nd, 4:6) = xbd(nd, 4:6) - vch1bd(nd, :)
          END DO
          rb(2) = 0.0_8
          CALL LENGTH_B_DV(vco, vcod, vcob, vcobd, rb(1), rbd(:, 1))
          rb(1) = 0.0_8
          xb = 0.0_8
          xb(10:12) = xb(10:12) + vch2b
          xb(4:6) = xb(4:6) - vch2b
          xb(7:9) = xb(7:9) + vch1b
          xb(4:6) = xb(4:6) - vch1b
          DO nd=1,nbdirs
            xbd(nd, 1:3) = xbd(nd, 1:3) + vcobd(nd, :)
            xbd(nd, 4:6) = xbd(nd, 4:6) - vcobd(nd, :)
            d2v(nd, :) = au2ang*xbd(nd, :)
          END DO
          xb(1:3) = xb(1:3) + vcob
          xb(4:6) = xb(4:6) - vcob
          dv = 0.0_8
          dv = au2ang*xb
          vb = 0.0_8
          DO nd=1,nbdirs
            vbd(nd) = 0.0_8
          END DO
        END IF
      END IF
    END IF
  END SUBROUTINE H2CO_POT_CART_B_DV

  ! Group the six axes into (CO, torsion), (CH1, OCH1), (CH2, OCH2).
  ! Exchanging H1 and H2 then only swaps the last two factor indices.
  recursive subroutine fitted_polynomial(y, value, gradient)
    real(8), intent(in) :: y(nr)
    real(8), intent(out) :: value                     ! cm^-1
    real(8), optional, intent(out) :: gradient(nr)    ! d(value)/dy
    integer, parameter :: n = maxval(ideg)+1
    integer, parameter :: co(nparams) = ideg(1,:) + n*ideg(6,:)
    integer, parameter :: h1(nparams) = ideg(2,:) + n*ideg(4,:)
    integer, parameter :: h2(nparams) = ideg(3,:) + n*ideg(5,:)
    integer, parameter :: other(3) = [6,4,5]
    real(8) :: power(0:n-1,nr), pair(0:n*n-1,3), adjoint(0:n*n-1,3)
    real(8) :: weight, hh
    integer :: i, j, k, a, b, c

    power(0,:) = 1d0
    do i = 1,n-1
      power(i,:) = power(i-1,:)*y
    end do
    do k = 1,3
      do j = 0,n-1
        pair(n*j:n*j+n-1,k) = power(:,k)*power(j,other(k))
      end do
    end do

    value = 0d0
    if (present(gradient)) adjoint = 0d0
    do i = 16,nparams
      a = co(i)
      b = h1(i)
      c = h2(i)
      weight = param(i)*pair(a,1)
      hh = pair(b,2)*pair(c,3)
      if (b /= c) hh = hh + pair(c,2)*pair(b,3)
      value = value + weight*hh
      if (present(gradient)) then
        adjoint(a,1) = adjoint(a,1) + param(i)*hh
        adjoint(b,2) = adjoint(b,2) + weight*pair(c,3)
        adjoint(c,3) = adjoint(c,3) + weight*pair(b,2)
        if (b /= c) then
          adjoint(c,2) = adjoint(c,2) + weight*pair(b,3)
          adjoint(b,3) = adjoint(b,3) + weight*pair(c,2)
        end if
      end if
    end do
    if (.not. present(gradient)) return

    ! Lower one exponent at a time. This also works for vanishing y.
    gradient = 0d0
    do k = 1,3
      do j = 0,n-1
        do i = 1,n-1
          gradient(k) = gradient(k) + i*adjoint(i+n*j,k)*pair(i-1+n*j,k)
          gradient(other(k)) = gradient(other(k)) + i*adjoint(j+n*i,k)*pair(j+n*(i-1),k)
        end do
      end do
    end do
  end subroutine fitted_polynomial

  ! Cartesian coordinates in bohr, ordered O, C, H1, H2. The fitted internal
  ! coordinates use angstrom and radians. Return Hartree and Hartree/bohr.
  recursive subroutine cartesian_pes(cart, v, dv)
    real(8), intent(in) :: cart(nx)
    real(8), intent(out) :: v
    real(8), optional, intent(out) :: dv(nx)
    real(8), parameter :: au2ang = 0.5291772d0, cminv = 4.5563353d-6
    real(8) :: x(nx), bond(3,3), r(3), unit(3,3), dr(3), dbond(3,3)
    real(8) :: ca, cb, cc, sa, sb, ct, dca, dcb, dcc, dt
    real(8) :: y(nr), dy(nr), eq(3), deq(3), stretch(3), rho_power(0:4)
    integer :: i, j

    x = cart*au2ang
    bond(:,1) = x(1:3) - x(4:6)
    bond(:,2) = x(7:9) - x(4:6)
    bond(:,3) = x(10:12) - x(4:6)
    do i = 1,3
      r(i) = length(bond(:,i))
    end do
    if (any(r == 0d0)) then
       pes_error = 1
       return
    end if

    ! a = O-C-H1, b = O-C-H2, c = H1-C-H2. Use cos(torsion)
    ! directly so the planar limit does not require differentiating acos(-1).
    ca = dot(bond(:,1), bond(:,2))/(r(1)*r(2))
    cb = dot(bond(:,1), bond(:,3))/(r(1)*r(3))
    if (abs(ca) >= 1d0 .or. abs(cb) >= 1d0) then
       pes_error = 1
       return
    end if
    cc = dot(bond(:,2), bond(:,3))/(r(2)*r(3))
    sa = sqrt(1d0 - ca*ca)
    sb = sqrt(1d0 - cb*cb)
    ct = (cc - ca*cb)/(sa*sb)
    y(6) = 1d0 + ct

    ! The first three blocks of five coefficients give the equilibrium
    ! CO length, CH length and OCH angle as quartics in y(6).
    rho_power(0) = 1d0
    do i = 1,4
      rho_power(i) = rho_power(i-1)*y(6)
    end do
    do j = 1,3
      eq(j) = dot_product(param(5*j-4:5*j), rho_power)
    end do
    stretch = exp(eq([1,2,2]) - r)
    y(1:3) = 1d0 - stretch
    y(4:5) = [acos(ca), acos(cb)] - eq(3)
    if (.not. present(dv)) then
      call fitted_polynomial(y, v)
      v = v*cminv
      return
    end if

    call fitted_polynomial(y, v, dy)
    v = v*cminv
    dy = dy*cminv
    dr = dy(1:3)*stretch
    do j = 1,3
      deq(j) = dot_product(param(5*j-3:5*j), [1,2,3,4]*rho_power(0:3))
    end do
    dt = dy(6) - dr(1)*deq(1) - (dr(2)+dr(3))*deq(2) - (dy(4)+dy(5))*deq(3)
    dcc = dt/(sa*sb)
    dca = dt*ct*ca/(sa*sa) - cb*dcc - dy(4)/sa
    dcb = dt*ct*cb/(sb*sb) - ca*dcc - dy(5)/sb

    ! For cos(i,j), the derivative w.r.t. bond i is (u_j - cos(i,j)*u_i)/r_i.
    do i = 1,3
      unit(:,i) = bond(:,i)/r(i)
    end do
    dbond(:,1) = dr(1)*unit(:,1) + (dca*(unit(:,2)-ca*unit(:,1)) + dcb*(unit(:,3)-cb*unit(:,1)))/r(1)
    dbond(:,2) = dr(2)*unit(:,2) + (dca*(unit(:,1)-ca*unit(:,2)) + dcc*(unit(:,3)-cc*unit(:,2)))/r(2)
    dbond(:,3) = dr(3)*unit(:,3) + (dcb*(unit(:,1)-cb*unit(:,3)) + dcc*(unit(:,2)-cc*unit(:,3)))/r(3)
    dv(1:3) = au2ang*dbond(:,1)
    dv(4:6) = -au2ang*sum(dbond, dim=2)
    dv(7:9) = au2ang*dbond(:,2)
    dv(10:12) = au2ang*dbond(:,3)
  end subroutine cartesian_pes

  recursive subroutine h2co_pot_cart_b(cart, v, dv) bind(c, name="pes_hcho_pot_cart_b")
    real(8), intent(in) :: cart(nx)
    real(8), intent(out) :: v, dv(nx)
    call cartesian_pes(cart, v, dv)
  end subroutine h2co_pot_cart_b

  recursive subroutine h2co_pot_cart(cart, v) bind(c, name="pes_hcho_pot_cart")
    real(8), intent(in) :: cart(nx)
    real(8), intent(out) :: v
    call cartesian_pes(cart, v)
  end subroutine h2co_pot_cart

!--------------------------------------------------------------------------
! set cartesian coordinates from internal coordinates
! 
!  r(1)...C-O                                          x(1:3).....O  
!  r(2)...H1-C   r(4)...H1-C-O                   ==>   x(4:6).....C  
!  r(3)...H2-C   r(5)...H2-C-O  r(6)...H2-C-O-H1       x(7:9).....H1 
!                                                      x(10:12)...H2       
!          
  SUBROUTINE H2CO_INTER_TO_CART(r, x)
    IMPLICIT NONE
    REAL*8, INTENT(IN) :: r(nr)
    REAL*8, INTENT(OUT) :: x(nx)
    INTRINSIC COS
    INTRINSIC SIN
! set C at origin
    x(4:6) = 0d0
! set CO as the x axis
    x(1) = r(1)
    x(2:3) = 0d0
! set H1 on the x-y plane
    x(7) = r(2)*COS(r(4))
    x(8) = r(2)*SIN(r(4))
    x(9) = 0d0
! calculate coordinates of H2  
    x(10) = r(3)*COS(r(5))
    x(11) = r(3)*SIN(r(5))*COS(r(6))
    x(12) = r(3)*SIN(r(5))*SIN(r(6))
    RETURN
  END SUBROUTINE H2CO_INTER_TO_CART
!  Differentiation of length_b in forward (tangent) mode:
!   variations   of useful results: vecb resb
!   with respect to varying inputs: vec vecb resb
!  Differentiation of length in reverse (adjoint) mode:
!   gradient     of useful results: res vec
!   with respect to varying inputs: vec
! function, intrinsic is norm2
  SUBROUTINE LENGTH_B_DV(vec, vecd, vecb, vecbd, resb, resbd)
    USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: vecd(nbdirsmax, size(vec))
    REAL*8 :: vecb(SIZE(vec))
    REAL*8 :: vecbd(nbdirsmax, SIZE(vec))
    REAL*8 :: res
    REAL*8, DIMENSION(nbdirsmax) :: resd
    REAL*8 :: resb
    REAL*8, DIMENSION(nbdirsmax) :: resbd
    INTEGER :: i
    INTRINSIC SIZE
    INTRINSIC SQRT
    INTEGER :: ad_to
    EXTERNAL PUSHINTEGER4
    EXTERNAL POPINTEGER4
    REAL*8 :: result1
    REAL*8, DIMENSION(nbdirsmax) :: result1d
    INTEGER :: nd
    integer,parameter :: nbdirs=nbdirsmax
    res = 0.0d0
    DO nd=1,nbdirs
      resd(nd) = 0.0_8
    END DO
    DO i=1,SIZE(vec)
      DO nd=1,nbdirs
        resd(nd) = resd(nd) + 2*vec(i)*vecd(nd, i)
      END DO
      res = res + vec(i)**2
    END DO
    CALL PUSHINTEGER4(i - 1)
    IF (res .EQ. 0.0) THEN
      resb = 0.0
      DO nd=1,nbdirs
        resbd(nd) = 0.0_8
      END DO
    ELSE
      result1 = SQRT(res)
      DO nd=1,nbdirs
        IF (res .EQ. 0.0) THEN
          result1d(nd) = 0.0_8
        ELSE
          result1d(nd) = resd(nd)/(2.0*SQRT(res))
        END IF
        resbd(nd) = (resbd(nd)*2.0*result1-resb*2.0*result1d(nd))/(2.0*&
&         result1)**2
      END DO
      resb = resb/(2.0*result1)
    END IF
    CALL POPINTEGER4(ad_to)
    DO i=ad_to,1,-1
      DO nd=1,nbdirs
        vecbd(nd, i) = vecbd(nd, i) + 2*(vecd(nd, i)*resb) + 2*(vec(i)*&
&         resbd(nd))
      END DO
      vecb(i) = vecb(i) + 2*vec(i)*resb
    END DO
  END SUBROUTINE LENGTH_B_DV
!  Differentiation of length in reverse (adjoint) mode:
!   gradient     of useful results: res vec
!   with respect to varying inputs: vec
! function, intrinsic is norm2
  SUBROUTINE LENGTH_B(vec, vecb, resb)
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: vecb(SIZE(vec))
    REAL*8 :: res
    REAL*8 :: resb
    INTEGER :: i
    INTRINSIC SIZE
    INTRINSIC SQRT
    INTEGER :: ad_to
    EXTERNAL PUSHINTEGER4
    EXTERNAL POPINTEGER4
    REAL*8 :: result1
    res = 0.0d0
    DO i=1,SIZE(vec)
      res = res + vec(i)**2
    END DO
    CALL PUSHINTEGER4(i - 1)
    IF (res .EQ. 0.0) THEN
      resb = 0.0
    ELSE
      result1 = SQRT(res)
      resb = resb/(2.0*result1)
    END IF
    CALL POPINTEGER4(ad_to)
    DO i=ad_to,1,-1
      vecb(i) = vecb(i) + 2*vec(i)*resb
    END DO
  END SUBROUTINE LENGTH_B
!  Differentiation of length in forward (tangent) mode:
!   variations   of useful results: res
!   with respect to varying inputs: vec
! function, intrinsic is norm2
  SUBROUTINE LENGTH_DV(vec, vecd, res, resd)
    USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: vecd(nbdirsmax, size(vec))
    REAL*8, INTENT(OUT) :: res
    REAL*8, DIMENSION(nbdirsmax), INTENT(OUT) :: resd
    INTEGER :: i
    INTRINSIC SIZE
    INTRINSIC SQRT
    INTEGER :: nd
    integer,parameter :: nbdirs=nbdirsmax
    res = 0.0d0
    DO nd=1,nbdirs
      resd(nd) = 0.0_8
    END DO
    DO i=1,SIZE(vec)
      DO nd=1,nbdirs
        resd(nd) = resd(nd) + 2*vec(i)*vecd(nd, i)
      END DO
      res = res + vec(i)**2
    END DO
    DO nd=1,nbdirs
      IF (res .EQ. 0.0) THEN
        resd(nd) = 0.0_8
      ELSE
        resd(nd) = resd(nd)/(2.0*SQRT(res))
      END IF
    END DO
    res = SQRT(res)
    RETURN
  END SUBROUTINE LENGTH_DV
! function, intrinsic is norm2
  recursive FUNCTION LENGTH(vec) RESULT (RES)
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: res
    INTEGER :: i
    INTRINSIC SIZE
    INTRINSIC SQRT
    res = 0.0d0
    DO i=1,SIZE(vec)
      res = res + vec(i)**2
    END DO
    res = SQRT(res)
    RETURN
  END FUNCTION LENGTH
!  Differentiation of dot_b in forward (tangent) mode:
!   variations   of useful results: ab bb
!   with respect to varying inputs: ab bb a resb b
!  Differentiation of dot in reverse (adjoint) mode:
!   gradient     of useful results: res a b
!   with respect to varying inputs: a b
! function, intrinsic is dot_product
  SUBROUTINE DOT_B_DV(a, ad, ab, abd, b, bd, bb, bbd, resb, resbd)
    USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
    IMPLICIT NONE
    REAL*8 :: a(:), b(:)
    REAL*8 :: ad(nbdirsmax, size(a)), bd(nbdirsmax, size(b))
    REAL*8 :: ab(SIZE(a)), bb(SIZE(b))
    REAL*8 :: abd(nbdirsmax, SIZE(a)), bbd(nbdirsmax, SIZE(b))
    REAL*8 :: res
    REAL*8 :: resb
    REAL*8, DIMENSION(nbdirsmax) :: resbd
    INTEGER :: i
    INTRINSIC SIZE
    INTEGER :: ad_to
    EXTERNAL PUSHINTEGER4
    EXTERNAL POPINTEGER4
    INTEGER :: nd
    integer,parameter :: nbdirs=nbdirsmax
    IF (SIZE(a) .NE. SIZE(b)) THEN
      pes_error = 1
      return
    ELSE
      i = SIZE(a) + 1
      CALL PUSHINTEGER4(i - 1)
      CALL POPINTEGER4(ad_to)
      DO i=ad_to,1,-1
        DO nd=1,nbdirs
          abd(nd, i) = abd(nd, i) + bd(nd, i)*resb + b(i)*resbd(nd)
          bbd(nd, i) = bbd(nd, i) + ad(nd, i)*resb + a(i)*resbd(nd)
        END DO
        ab(i) = ab(i) + b(i)*resb
        bb(i) = bb(i) + a(i)*resb
      END DO
    END IF
  END SUBROUTINE DOT_B_DV
!  Differentiation of dot in reverse (adjoint) mode:
!   gradient     of useful results: res a b
!   with respect to varying inputs: a b
! function, intrinsic is dot_product
  SUBROUTINE DOT_B(a, ab, b, bb, resb)
    IMPLICIT NONE
    REAL*8 :: a(:), b(:)
    REAL*8 :: ab(SIZE(a)), bb(SIZE(b))
    REAL*8 :: res
    REAL*8 :: resb
    INTEGER :: i
    INTRINSIC SIZE
    INTEGER :: ad_to
    EXTERNAL PUSHINTEGER4
    EXTERNAL POPINTEGER4
    IF (SIZE(a) .NE. SIZE(b)) THEN
      pes_error = 1
      return
    ELSE
      i = SIZE(a) + 1
      CALL PUSHINTEGER4(i - 1)
      CALL POPINTEGER4(ad_to)
      DO i=ad_to,1,-1
        ab(i) = ab(i) + b(i)*resb
        bb(i) = bb(i) + a(i)*resb
      END DO
    END IF
  END SUBROUTINE DOT_B
!  Differentiation of dot in forward (tangent) mode:
!   variations   of useful results: res
!   with respect to varying inputs: a b
! function, intrinsic is dot_product
  SUBROUTINE DOT_DV(a, ad, b, bd, res, resd)
    USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
    IMPLICIT NONE
    REAL*8 :: a(:), b(:)
    REAL*8 :: ad(nbdirsmax, size(a)), bd(nbdirsmax, size(b))
    REAL*8, INTENT(OUT) :: res
    REAL*8, DIMENSION(nbdirsmax), INTENT(OUT) :: resd
    INTEGER :: i
    INTRINSIC SIZE
    INTEGER :: nd
    integer,parameter :: nbdirs=nbdirsmax
    IF (SIZE(a) .NE. SIZE(b)) THEN
      pes_error = 1
      return
    ELSE
      res = 0.0d0
      DO nd=1,nbdirs
        resd(nd) = 0.0_8
      END DO
      DO i=1,SIZE(a)
        DO nd=1,nbdirs
          resd(nd) = resd(nd) + ad(nd, i)*b(i) + a(i)*bd(nd, i)
        END DO
        res = res + a(i)*b(i)
      END DO
      RETURN
    END IF
  END SUBROUTINE DOT_DV
! function, intrinsic is dot_product
  recursive FUNCTION DOT(a, b) RESULT (RES)
    IMPLICIT NONE
    REAL*8 :: a(:), b(:)
    REAL*8 :: res
    INTEGER :: i
    INTRINSIC SIZE
    IF (SIZE(a) .NE. SIZE(b)) THEN
      pes_error = 1
      return
    ELSE
      res = 0.0d0
      DO i=1,SIZE(a)
        res = res + a(i)*b(i)
      END DO
      RETURN
    END IF
  END FUNCTION DOT
!  Differentiation of prod_b in forward (tangent) mode:
!   variations   of useful results: vecb
!   with respect to varying inputs: vec vecb resb
!  Differentiation of prod in reverse (adjoint) mode:
!   gradient     of useful results: res vec
!   with respect to varying inputs: vec
! function, intrinsic is product
  SUBROUTINE PROD_B_DV(vec, vecd, vecb, vecbd, resb, resbd)
    USE DIFFSIZES_12
!  Hint: nbdirsmax should be the maximum number of differentiation directions
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: vecd(nbdirsmax, size(vec))
    REAL*8 :: vecb(SIZE(vec))
    REAL*8 :: vecbd(nbdirsmax, SIZE(vec))
    REAL*8 :: res
    REAL*8, DIMENSION(nbdirsmax) :: resd
    REAL*8 :: resb
    REAL*8, DIMENSION(nbdirsmax) :: resbd
    INTEGER :: i
    INTRINSIC SIZE
    INTEGER :: ad_to
    EXTERNAL PUSHREAL8
    EXTERNAL PUSHINTEGER4
    EXTERNAL POPINTEGER4
    EXTERNAL POPREAL8
    INTEGER :: nd
    integer,parameter :: nbdirs=nbdirsmax
    res = 1.0d0
    DO nd=1,nbdirs
      resd(nd) = 0.0_8
    END DO
    DO i=1,SIZE(vec)
      CALL PUSHREAL8_DV(res, resd, nbdirs)
      DO nd=1,nbdirs
        resd(nd) = resd(nd)*vec(i) + res*vecd(nd, i)
      END DO
      res = res*vec(i)
    END DO
    CALL PUSHINTEGER4(i - 1)
    CALL POPINTEGER4(ad_to)
    DO i=ad_to,1,-1
      CALL POPREAL8_DV(res, resd, nbdirs)
      DO nd=1,nbdirs
        vecbd(nd, i) = vecbd(nd, i) + resd(nd)*resb + res*resbd(nd)
        resbd(nd) = vecd(nd, i)*resb + vec(i)*resbd(nd)
      END DO
      vecb(i) = vecb(i) + res*resb
      resb = vec(i)*resb
    END DO
  END SUBROUTINE PROD_B_DV
!  Differentiation of prod in reverse (adjoint) mode:
!   gradient     of useful results: res vec
!   with respect to varying inputs: vec
! function, intrinsic is product
  SUBROUTINE PROD_B(vec, vecb, resb)
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: vecb(SIZE(vec))
    REAL*8 :: res
    REAL*8 :: resb
    INTEGER :: i
    INTRINSIC SIZE
    INTEGER :: ad_to
    EXTERNAL PUSHREAL8
    EXTERNAL PUSHINTEGER4
    EXTERNAL POPINTEGER4
    EXTERNAL POPREAL8
    res = 1.0d0
    DO i=1,SIZE(vec)
      CALL PUSHREAL8(res)
      res = res*vec(i)
    END DO
    CALL PUSHINTEGER4(i - 1)
    CALL POPINTEGER4(ad_to)
    DO i=ad_to,1,-1
      CALL POPREAL8(res)
      vecb(i) = vecb(i) + res*resb
      resb = vec(i)*resb
    END DO
  END SUBROUTINE PROD_B
! function, intrinsic is product
  FUNCTION PROD(vec) RESULT (RES)
    IMPLICIT NONE
    REAL*8 :: vec(:)
    REAL*8 :: res
    INTEGER :: i
    INTRINSIC SIZE
    res = 1.0d0
    DO i=1,SIZE(vec)
      res = res*vec(i)
    END DO
    RETURN
  END FUNCTION PROD

  ! edit by hlshao
  ! interface with C
  ! [in] cart  :  cartesian coordinates, in au, order: O, C, H1, H2
  !      flag  :  0: v; 1: v, dv; 2: v, dv, d2v
  ! [out]   v  :  potential energy, in au
  !        dv  :  gradients, in au
  !       d2v  :  hessian, in au
  recursive subroutine ch2o_pot_cart(cart, v, dv, d2v, flag) bind(c, name="ch2o_pot_cart_ccall")
    implicit none
    real(8), intent(in) :: cart(12)
    real(8), intent(out) :: v
    real(8), intent(out) :: dv(12)
    real(8), intent(out) :: d2v(12, 12)
    integer, intent(in) :: flag

    real(8), parameter :: eps = 1.0d-5
    real(8) :: cart_tmp(12)
    real(8) :: vtmp
    real(8) :: dv_plus(12), dv_minus(12)
    integer :: i, j

    if (flag < 0) then
      pes_error = 1
      return
    end if

    if (flag == 0)then
      call H2CO_POT_CART(cart, v)
    else if (flag == 1) then
      call H2CO_POT_CART_B(cart, v, dv)
      if (pes_error /= 0) return
    else if (flag == 2) then
      call H2CO_POT_CART_B(cart, v, dv)
      if (pes_error /= 0) return
      d2v = 0.0d0
      DO i = 1, 12
        cart_tmp = cart
        cart_tmp(i) = cart_tmp(i) + eps
        call H2CO_POT_CART_B(cart_tmp, vtmp, dv_plus)
        if (pes_error /= 0) return
        cart_tmp(i) = cart_tmp(i) - 2.0d0*eps
        call H2CO_POT_CART_B(cart_tmp, vtmp, dv_minus)
        if (pes_error /= 0) return
        DO j = 1, 12
          d2v(i, j) = d2v(i, j) + (dv_plus(j) - dv_minus(j)) / (4.0d0*eps)
          d2v(j, i) = d2v(j, i) + (dv_plus(j) - dv_minus(j)) / (4.0d0*eps)
        END DO
      END DO
    else
      pes_error = 1
      return
    end if

end subroutine ch2o_pot_cart

END MODULE PES_H2CO

!------------------------------------------------