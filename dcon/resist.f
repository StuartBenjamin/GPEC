c-----------------------------------------------------------------------
c     file resist.f.
c     computes resistive surface quantities.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     code organization.
c-----------------------------------------------------------------------
c     0. resist_mod.
c     1. resist_eval.
c-----------------------------------------------------------------------
c     subprogram 0. resist_mod.
c     module declarations.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     declarations.
c-----------------------------------------------------------------------
      MODULE resist_mod
      USE dcon_mod
      IMPLICIT NONE

      CONTAINS
c-----------------------------------------------------------------------
c     subprogram 1. resist_eval.
c     computes resistive surface quantities.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     declarations.
c-----------------------------------------------------------------------
      SUBROUTINE resist_eval(sing)

      TYPE(sing_type), INTENT(INOUT) :: sing

      LOGICAL, PARAMETER :: diagnose=.FALSE.
      INTEGER :: itheta
      REAL(r8) :: bsq,chi1,dpsisq,eta,jac,lambda,p,p1,psifac,q,q1,r,
     $     rfac,taue,theta,twopif,v1,v2,v21,v22,v23,v33
      REAL(r8), PARAMETER :: ne=1e14,te=3e3,mi=2*mp,gamma=5._r8/3._r8
      REAL(r8), DIMENSION(:), POINTER :: avg
      TYPE(spline_type), TARGET :: ff
c-----------------------------------------------------------------------
c     format statements.
c-----------------------------------------------------------------------
 10   FORMAT(a,1p,e10.3)
c-----------------------------------------------------------------------
c     prepare spline types.
c-----------------------------------------------------------------------
      CALL spline_alloc(ff,mtheta,7)
      ff%xs=rzphi%ys
c-----------------------------------------------------------------------
c     compute surface quantities.
c-----------------------------------------------------------------------
      psifac=sing%psifac
      CALL spline_eval(sq,psifac,1)
      twopif=sq%f(1)
      p=sq%f(2)
      p1=sq%f1(2)
      v1=sq%f(3)
      v2=sq%f1(3)
      q=sq%f(4)
      q1=sq%f1(4)
      chi1=twopi*psio
c-----------------------------------------------------------------------
c     evaluate coordinates and jacobian.
c-----------------------------------------------------------------------
      DO itheta=0,mtheta
         theta=rzphi%ys(itheta)
         CALL bicube_eval(rzphi,psifac,theta,1)
         rfac=SQRT(rzphi%f(1))
         eta=twopi*(theta+rzphi%f(2))
         r=ro+rfac*COS(eta)
         jac=rzphi%f(4)
c-----------------------------------------------------------------------
c     evaluate other local quantities.
c-----------------------------------------------------------------------
         v21=rzphi%fy(1)/(2*rfac*jac)
         v22=(1+rzphi%fy(2))*twopi*rfac/jac
         v23=rzphi%fy(3)*r/jac
         v33=twopi*r/jac
         bsq=chi1**2*(v21**2+v22**2+(v23+q*v33)**2)
         dpsisq=(twopi*r)**2*(v21**2+v22**2)
c-----------------------------------------------------------------------
c     evaluate integrands.
c-----------------------------------------------------------------------
         ff%fs(itheta,1)=bsq/dpsisq
         ff%fs(itheta,2)=1/dpsisq
         ff%fs(itheta,3)=1/bsq
         ff%fs(itheta,4)=1/(bsq*dpsisq)
         ff%fs(itheta,5)=bsq
         ff%fs(itheta,6)=dpsisq/bsq
         ff%fs(itheta,7)=dpsisq
         ff%fs(itheta,:)=ff%fs(itheta,:)*jac/v1
      ENDDO
c-----------------------------------------------------------------------
c     integrate quantities with respect to theta.
c-----------------------------------------------------------------------
      CALL spline_fit(ff,"periodic")
      CALL spline_int(ff)
      avg => ff%fsi(mtheta,:)
c-----------------------------------------------------------------------
c     compute resistive curvature terms E, F, and H.
c-----------------------------------------------------------------------
      sing%restype%e=p1*v1/(q1*chi1**2)**2*avg(1)
     $     *(twopif*q1*chi1/avg(5)-v2)
      sing%restype%f=(p1*v1/(q1*chi1**2))**2*(avg(1)*avg(3)
     $     +(twopif/chi1)**2*(avg(1)*avg(4)-avg(2)**2))
      sing%restype%h=twopif*p1*v1/(q1*chi1**3)*(avg(2)-avg(1)/avg(5))

      !E:
      !sigBsq*term=p1*v1/(q1*chi1**2)**2*avg(1)*(twopif*q1*chi1/avg(5))
      !           =p1*v1/(q1*chi1**2)**2*(twopif*q1*chi1)*avg(1)/avg(5)
      !           =p1*v1/(q1**2*chi1**4)*(twopif*q1*chi1)*avg(1)/avg(5)
      !           =p1*v1/(q1*chi1**3)*(twopif)*avg(1)/avg(5)
      !           =twopif*p1*v1/(q1*chi1**3)*(avg(1)/avg(5))
      !H:
      !-<sigbsq><bsq/dVsq>/(Gam<bsq>)
      !      =twopif*p1*v1/(q1*chi1**3)*(-avg(1)/avg(5))
      !      =twopif*p1*v1/(q1*chi1**3)*(-<bsq/dpsisq>/<bs>)
      !=><sigbsq><bsq/dVsq>/(Gam)=twopif*p1*v1/(q1*chi1**3)*<bsq/dpsisq>

      !We want Hbs:= <bsq/dVsq>*<BJbs_rscld>/(Gam<bsq>)   
            !(defined be dimless when Jbs_rscld has units [T/m])
      !This requires two components, 
      ! <BJbs> from sauter, which we multiply by mu0 to get <BJbs_rscld>
      ! Hbs_Prefactor <bsq/dVsq>/(Gam<bsq>) in terms of DCON coordinates 
            !(should be dimless when multiplied by T^2/m ~ Wb^2/m^5)

      !Building <bsq/dVsq>/(Gam<bsq>) in DCON units:::

      !Shear factor Gamma: going from Glasser '75 to dcon units
      !Gam = (dpsi_p/dV)^2*(diota/dV)/(2pi)
      !     = ((dpsi_p/dpsi)*(dpsi/dV))^2*((diota/dpsi)*(dpsi/dV))/(2pi)
      !     = (chi1**2*(v1)**-2*diota/dpsi*v1**-1)/2pi
      !     = ((chi1**2)*(v1**-3)*diota/dpsi)/2pi
      !     = (chi1**2)*(v1**-3)*d(1/q)/dpsi) (as per Glasser 75's iota)
      !     = (chi1**2)*(v1**-3)*q1*(-1/q**2) 

      !NablaV = dV/dpsi*nablapsi = v1*nablapsi
      !so dVsq = |NablaV|^2 = NablaV.NablaV
      !                     = v1*nablapsi.v1*nablapsi
      !                     = v1**2*|dpsisq|
      !                     = v1**2*dpsisq
      !So <bsq/dVsq>= <bsq/(v1**2*dpsisq)>
      ! = v1**-2*<bsq/dpsisq> since v, and hence v1 is a flux function
      ! = v1**-2* [T^2][m^2]

      !Overall, <bsq/dVsq>/(Gam<bsq>) in DCON units given by
      != v1**-2*<bsq/dpsisq> / ((chi1**2)*(v1**-3)*q1*(-1/q**2) * <bsq>)
      != (<bsq/dpsisq>/<bsq>) / (v1**2*(chi1**2)*(v1**-3)*q1*(-1/q**2)
      != (<bsq/dpsisq>/<bsq>) /       ((chi1**2)*(v1**-1)*q1*(-1/q**2))
      != (<bsq/dpsisq>/<bsq>) *   v1* (-q**2) / (chi1**2 * q1) [DONE]
      !   ([T^2]/([1/m]^2))[T^-2][m^3]    /   [Wb^2]   [[UNIT CHECK]]
      !   [m^5]    /   [Wb^2] 
      !   [m^5]    /   [Wb^2] 
            !Correct units confirmed

      !All we need is to multiply this by <BJbs>*mu0 where 
            !<BJbs> is from sauter... this will give use Hbs

      !So we have Hbs
            !We can calculate Dbs with Hbs, H and Dr
                  !gives us neoclassical interchange stability
      !Whats left...
      !To get neoclassical tearing stability:::
       !need X0, Vs..., 
        !Vs, is a generic term (defined glasser 1976, not used in RDCON)
        !X0 is calculated by sfac ratio of timescales, print prefactor
        !but use local temperatures and mass densities, local m!!!
       !then we throw it all into the gamma function for Delta_crit
            !^do this last step in python


      !Overall...::: FORTRAN TONIGHT:: DONE
      !extract Hbs_prefac (needs local bootstrap current from sauter...)
      !extract X0_prefac (needs local resistivity aka temp, as well as 
      !local mass density)
            !Catch: depends on m!!

      !Then:      NORE FORTRAN TONIGHT:
      !     only print in rdcon second round...
      !     fix dcon_dat and mre_dat

      !Then TOKAMAKER TONIGHT:
      ! Recieve terms... compute surface quantities using local temps 
      !     and densities...
      !     Linear Delta_crit
      !     Nonlinear Dnc (to compare to Drbs)
      !           Leave k0,k1 and ratio of chi's to next week
      
      !Then:
      !     clustered loop OR q<=1 option...
c-----------------------------------------------------------------------
c     computes mass factor and related terms, M, G, and K.
c-----------------------------------------------------------------------
      sing%restype%m=avg(1)*(avg(6)+(twopif/chi1)**2*(avg(3)-1/avg(5)))
      sing%restype%g=avg(5)/(sing%restype%m*gamma*p)
      sing%restype%k=(q1*chi1**2/(p1*v1))**2
     $     *avg(5)/(sing%restype%m*avg(1))
c-----------------------------------------------------------------------
c     compute resistivity and density.
c-----------------------------------------------------------------------
      lambda=24-.5*LOG(ne)+LOG(te)
      taue=3.44e5*te**1.5/(ne*lambda)
      sing%restype%eta=me/(ne*1e6*e**2*taue*1.96)
      sing%restype%rho=ne*mi*1e6
c-----------------------------------------------------------------------
c     compute Alfven and resistive time scales.
c-----------------------------------------------------------------------
      sing%restype%taua=SQRT(sing%restype%rho*sing%restype%m*mu0)
     $     /ABS(twopi*nn*sing%q1*chi1/v1)
      sing%restype%taur=avg(1)/avg(5)*mu0/sing%restype%eta
c-----------------------------------------------------------------------
c     compute Alfven and resistive time scale prefactors.
c-----------------------------------------------------------------------
      !to get taua, multiply by sqrt of local mass density rho
      sing%restype%taua_prefac=SQRT(sing%restype%m*mu0)
     $     /ABS(twopi*nn*sing%q1*chi1/v1)
      !to get taur, divide by local resistivity eta
      sing%restype%taur_prefac=(avg(1)/avg(5))*mu0
c-----------------------------------------------------------------------
c     compute prefactor terms for MRE.
c-----------------------------------------------------------------------
      sing%restype%Di=
     $   sing%restype%e+sing%restype%f+sing%restype%h-.25
      sing%restype%Dr=  
     $   sing%restype%e+sing%restype%f+sing%restype%h*sing%restype%h
      sing%restype%alpha=REAL(SQRT(-CMPLX(sing%restype%Di,0.0,8)))

      !Hegna 99, terms needed for Dnc (unitless)
      sing%restype%Dnc_prefac= -q*(p1/(q1*avg(5)))* !unitless
     $   (v1*twopif/(chi1*q))*  ! \overbar{R^2} ~ [m^2]   
     $   avg(1)/(psio**2) ! [1/m^2] 

      !Schlutt and Hegna 2012, terms needed for Wc, final units Wb^4
      sing%restype%Wc_prefac=v1*avg(5)* ! first term [m^3*Wb^2/m^4]
     $   v1*avg(7)*                          ! second term [m^3/m^2]
     $   q**4/((q1/psio)**2*sing%m**2)       ! 1/(iota'^2*m^2) [Wb^2]

      !Shi et al 2024 terms needed for Hbs, final units [m^5]/[Wb^2]
      sing%restype%Hbs_prefac=(avg(1)/avg(5))*v1*(-q**2)/(q1*chi1**2)
c-----------------------------------------------------------------------
c     diagnose.
c-----------------------------------------------------------------------
      IF(diagnose)THEN
         WRITE(*,10)"q = ",sing%q
         WRITE(*,10)"q1 = ",sing%q1
         WRITE(*,10)"e = ",sing%restype%e
         WRITE(*,10)"f = ",sing%restype%f
         WRITE(*,10)"h = ",sing%restype%h
         WRITE(*,10)"m = ",sing%restype%m
         WRITE(*,10)"g = ",sing%restype%g
         WRITE(*,10)"k = ",sing%restype%k
         WRITE(*,10)"rho = ",sing%restype%rho
         WRITE(*,10)"taue = ",taue
         WRITE(*,10)"taua = ",sing%restype%taua
         WRITE(*,10)"taur = ",sing%restype%taur
         WRITE(*,10)"sfac = ",sing%restype%taur/sing%restype%taua
         WRITE(*,10)"eta = ",sing%restype%eta
         WRITE(*,10)"Di = ",sing%restype%Di
         WRITE(*,10)"Dr = ",sing%restype%Dr
         WRITE(*,10)"alpha = ",sing%restype%alpha
         WRITE(*,10)"Dnc_prefac",sing%restype%Dnc_prefac
         WRITE(*,10)"Wc_prefac",sing%restype%Wc_prefac
         WRITE(*,10)"Hbs_prefac",sing%restype%Hbs_prefac
         WRITE(*,10)"taua_prefac",sing%restype%taua_prefac
         WRITE(*,10)"taur_prefac",sing%restype%taur_prefac
         CALL program_stop("Termination by resist_eval.")
      ENDIF
c-----------------------------------------------------------------------
c     deallocate.
c-----------------------------------------------------------------------
      CALL spline_dealloc(ff)
c-----------------------------------------------------------------------
c     terminate.
c-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE resist_eval
      END MODULE resist_mod
