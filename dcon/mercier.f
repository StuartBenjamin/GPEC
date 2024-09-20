c-----------------------------------------------------------------------
c     file mercier.f.
c     computes mercier criterion and related quantities.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     code organization.
c-----------------------------------------------------------------------
c     0. mercier_mod.
c     1. mercier_scan.
c-----------------------------------------------------------------------
c     subprogram 0. mercier_mod.
c     module declarations.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     declarations.
c-----------------------------------------------------------------------
      MODULE mercier_mod
      USE dcon_mod
      IMPLICIT NONE

      REAL(r8), PRIVATE :: Dnc_prefac,Wc_prefac,
     $   Hbs_prefac,Mloc,taua_prefac,taur_prefac

      CONTAINS
c-----------------------------------------------------------------------
c     subprogram 1. mercier_scan.
c     evaluates mercier criterion and related quantities.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     declarations.
c-----------------------------------------------------------------------
      SUBROUTINE mercier_scan

      INTEGER :: ipsi,itheta
      REAL(r8) :: bsq,chi1,di,dpsisq,eta,h,jac,p1,psifac,q,q1,r,
     $     rfac,term,theta,twopif,v1,v2,v21,v22,v23,v33
      REAL(r8), DIMENSION(:), POINTER :: avg
      TYPE(spline_type), TARGET :: ff
c-----------------------------------------------------------------------
c     prepare spline types.
c-----------------------------------------------------------------------
      CALL spline_alloc(ff,mtheta,10)
      ff%xs=rzphi%ys
c-----------------------------------------------------------------------
c     compute surface quantities.
c-----------------------------------------------------------------------
      DO ipsi=0,mpsi
         psifac=sq%xs(ipsi)
         twopif=sq%fs(ipsi,1)
         p1=sq%fs1(ipsi,2)
         v1=sq%fs(ipsi,3)
         v2=sq%fs1(ipsi,3)
         q=sq%fs(ipsi,4)
         q1=sq%fs1(ipsi,4)
         chi1=twopi*psio
c-----------------------------------------------------------------------
c     evaluate coordinates and jacobian.
c-----------------------------------------------------------------------
         DO itheta=0,mtheta
            CALL bicube_eval(rzphi,rzphi%xs(ipsi),rzphi%ys(itheta),1)
            theta=rzphi%ys(itheta)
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
c     evaluate mercier criterion and related quantities.
c-----------------------------------------------------------------------
         IF(ABS(q1)<1d-14)THEN
            q1=SIGN(one,q1)*1d-14
         ENDIF
         term=twopif*p1*v1/(q1*chi1**3)*avg(2)
         di=-.25+term*(1-term)+p1*(v1/(q1*chi1**2))**2*avg(1)
     $        *(p1*(avg(3)+(twopif/chi1)**2*avg(4))-v2/v1)
         h=twopif*p1*v1/(q1*chi1**3)*(avg(2)-avg(1)/avg(5))
c-----------------------------------------------------------------------
c     evaluate mercier stability.
c-----------------------------------------------------------------------
         IF(di>0 .AND. psifac>0.1)THEN
            !Going to ignore Mercier breaches very close to the axis 
            !since MHD activity there will probably be dominated by 
            !sawteeth in a real device
            mer_passed=0
            WRITE(*,'(1x,2(a,es10.3))')"psifac = ",psifac,", di = ",di
         ENDIF
c-----------------------------------------------------------------------
c     computes mass factor, same as Shi 2024
c-----------------------------------------------------------------------
         Mloc=avg(1)*(avg(6)+(twopif/chi1)**2*(avg(3)-1/avg(5)))
c-----------------------------------------------------------------------
c     compute geometric prefactors of Alfven and resistive time scales.
c           can be used to get lundquist number and X0 for delta_crit
c           in Glasser 75, Shi 2024.
c-----------------------------------------------------------------------
         taua_prefac=SQRT(Mloc*mu0)/ABS(twopi*q1*chi1/v1) 
            !to get taua, multiply by local sqrt(rho) and divide by 
            !toroidal mode number nn (see below)
         taur_prefac=((avg(1)/avg(5))*mu0)
            !to get taur, divide by local resistivity (see eta below)

         !Recipe for taua, taur:
            !   ne in units m^(-3): generic value 1e14
            !   te in units eV: generic value 3e3
            !   mi, me in units kg, note mp=1.672614e-27,me=9.1091e-31.
            !   lambda=24-.5*LOG(ne)+LOG(te)
            !   taue=3.44e5*te**1.5/(ne*lambda)
            !   eta=me/(ne*1e6*e**2*taue*1.96)
            !   rho=ne*mi*1e6
            !taua=SQRT(rho*Mloc*mu0)/
            !           ABS(twopi*nn*q1*chi1/v1)
            !taur=((avg(1)/avg(5))*mu0)/eta
         !Recipe for Sfac, X0, Q0, Vs:
            !sfac=taur/taua
            !X0=sfac**(-1._r8/3._r8)
            !Q0=x0/taua
            !Vs=1 for the outer region (Vs term from Glasser 75, Shi 24)
c-----------------------------------------------------------------------
c     evaluate geometric prefactors of NTM stability terms.
c-----------------------------------------------------------------------
         !Hegna 99, terms needed for Dnc (unitless)
         Dnc_prefac=-q*(p1/(q1*avg(5)))*  !unitless
     $      (v1*twopif/(chi1*q))*         ! \overbar{R^2} ~ [m^2]   
     $      avg(1)/(psio**2)              ! [1/m^2] 
         !Schlutt and Hegna 2012 terms needed for Wc, final units Wb^4
         Wc_prefac=v1*avg(5)*       ! first term [m^3*Wb^2/m^4]
     $      v1*avg(7)*              ! second term [m^3/m^2]
     $      q**4/((q1/psio)**2)     ! 1/(iota'^2) [Wb^2] [needs 1/m^2]
         !Shi et al 2024 terms needed for Hbs, final units [m^5]/[Wb^2]
         Hbs_prefac=(avg(1)/avg(5))*v1*(-q**2)/(q1*chi1**2)
c-----------------------------------------------------------------------
c     save terms.
c-----------------------------------------------------------------------
         locstab%fs(ipsi,1)=di*locstab%xs(ipsi)
         locstab%fs(ipsi,2)=(di+(h-0.5)**2)*locstab%xs(ipsi)
         locstab%fs(ipsi,3)=h
         locstab%fs(ipsi,6)=Dnc_prefac
         locstab%fs(ipsi,7)=Wc_prefac
         locstab%fs(ipsi,8)=Hbs_prefac
         locstab%fs(ipsi,9)=taua_prefac
         locstab%fs(ipsi,10)=taur_prefac
      ENDDO
      CALL spline_dealloc(ff)
c-----------------------------------------------------------------------
c     terminate.
c-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE mercier_scan
      END MODULE mercier_mod
