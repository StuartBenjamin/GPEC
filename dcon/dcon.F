c-----------------------------------------------------------------------
c     file dcon.f.
c     performs ideal MHD stability analysis.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     code organization.
c-----------------------------------------------------------------------
c     1. dcon.
c     2. dcon_dealloc.
c-----------------------------------------------------------------------
c     subprogram 1. dcon.
c     performs ideal & kinetic MHD stability analysis.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     declarations.
c-----------------------------------------------------------------------
      PROGRAM dcon
      USE equil_mod
      USE equil_out_mod
      USE bal_mod
      USE mercier_mod
      USE ode_mod
      USE free_mod
      USE resist_mod
      IMPLICIT NONE

      LOGICAL :: use_classic_splines_for_dcon=.FALSE., cyl_flag=.FALSE.,
     $ reform_eq_with_psilim=.FALSE.
      INTEGER :: mmin,ipsi,m,peak_index
      REAL(r8) :: gse_err_logtol=-2.0
      COMPLEX(r8) :: plasma1,vacuum1,total1

      INTEGER, DIMENSION(:), ALLOCATABLE :: mtmp
      REAL(r8), DIMENSION(:), ALLOCATABLE :: psitmp
      COMPLEX(r8), DIMENSION(:,:), ALLOCATABLE :: xtmp

      INTEGER  :: ierr
      INTEGER  :: hint = 0
      REAL(r8) :: hdbl = 0
      CHARACTER(LEN=8)    :: lmsg
      CHARACTER(LEN=16)    :: hkey
      CHARACTER(LEN=50000) :: hnml
      CHARACTER(LEN=65507) :: hlog
      CHARACTER, PARAMETER :: nul = char(0)

      NAMELIST/dcon_control/bal_flag,mat_flag,ode_flag,vac_flag,
     $     mer_flag,res_flag,fft_flag,node_flag,mthvac,sing_start,nn,
     $     delta_mlow,delta_mhigh,delta_mband,thmax0,nstep,ksing,
     $     tol_nr,tol_r,crossover,ucrit,singfac_min,singfac_max,
     $     cyl_flag,dmlim,lim_flag,sas_flag,sing_order,sort_type,
     $     termbycross_flag,qhigh,kin_flag,con_flag,kinfac1,kinfac2,
     $     kingridtype,ktanh_flag,passing_flag,trapped_flag,
     $     ion_flag,electron_flag,ktc,ktw,parallel_threads,qlow,
     $     use_classic_splines,reform_eq_with_psilim,gse_err_logtol,
     $     psiedge,psi_search_range,nperq_edge,wv_farwall_flag
      NAMELIST/dcon_output/interp,crit_break,out_bal1,
     $     bin_bal1,out_bal2,bin_bal2,out_metric,bin_metric,out_fmat,
     $     bin_fmat,out_gmat,bin_gmat,out_kmat,bin_kmat,out_sol,
     $     out_sol_min,out_sol_max,bin_sol,bin_sol_min,bin_sol_max,
     $     out_fl,bin_fl,out_evals,bin_evals,bin_euler,euler_stride,
     $     ahb_flag,mthsurf0,msol_ahb,out_fund
c-----------------------------------------------------------------------
c     format statements.
c-----------------------------------------------------------------------
 10   FORMAT(/'ipsi',2x,'psifac',6x,'f',7x,'mu0 p',5x,'dvdpsi',
     $     6x,'q',10x,'di',9x,'dr',8x,'ca1'/)
 20   FORMAT(i4,1p,8e11.3)
 21   FORMAT(i4,a,34(e20.12,a),e20.12)
 30   FORMAT(/3x,"mlow",1x,"mhigh",1x,"mpert",1x,"mband",3x,"nn",2x,
     $     "lim_fl",2x,"dmlim",7x,"qlim",6x,"psilim"//5i6,l6,1p,3e11.3/)
 40   FORMAT(2(i2,a),14(es20.12,a),es20.12)
 50   FORMAT(2(i2,a),7(es20.12,a),es20.12)
c-----------------------------------------------------------------------
c     read input data.
c-----------------------------------------------------------------------
      IF(verbose) WRITE(*,*)""
      IF(verbose) WRITE(*,*)"DCON START => "!//TRIM(version)
      IF(verbose) WRITE(*,*)"__________________________________________"
      CALL timer(0,out_unit)
      CALL ascii_open(in_unit,"dcon.in","OLD")
      READ(UNIT=in_unit,NML=dcon_control)
      READ(UNIT=in_unit,NML=dcon_output)
      CALL ascii_close(in_unit)
      IF(.NOT. wv_farwall_flag)THEN
         CALL program_stop("wv_farwall_flag hardcoded true here")
      ENDIF
#ifdef _OPENMP
      ! The code is compiled with the OpenMP option so the preprocessor
      !c will pick include the following line
            CALL OMP_SET_NUM_THREADS(parallel_threads)
#else
      ! No OpenMP so the following line will appear in source code
            parallel_threads = 1
#endif
            delta_mhigh=delta_mhigh*2
            use_classic_splines_for_dcon = use_classic_splines
c-----------------------------------------------------------------------
c     open output files, read, process, and diagnose equilibrium.
c-----------------------------------------------------------------------
      CALL ascii_open(out_unit,"dcon.out","UNKNOWN")
      CALL equil_read(out_unit)
      CALL equil_out_global
      CALL equil_out_qfind   !allocates psiex
c-----------------------------------------------------------------------
c     reform the eq splines to avoid large GradShafranov error near the
c     edge
c-----------------------------------------------------------------------
      IF(reform_eq_with_gse .AND. gse_err_logtol<1)THEN
         psi_gse_tols=1.0 
         q_gse_tols=qmax
         gse_tols=1.0
         CALL equil_out_gse(.FALSE.)
         IF(psi_gse_tols(8+NINT(2*gse_err_logtol))<psihigh)THEN  
            WRITE(lmsg,'(f6.1)')gse_err_logtol
            IF(verbose) WRITE(*,'(1x,a,f11.9,2a)')
     $  "Setting psihigh to ",psi_gse_tols(8+NINT(2*gse_err_logtol)),
     $  " to limit GradShafranov relative error to 1e",TRIM(lmsg) 
            DEALLOCATE(psiex,qex)
            CALL equil_read(out_unit,
     $        psi_gse_tols(8+NINT(2*gse_err_logtol))) 
            CALL equil_out_global
            CALL equil_out_qfind  !allocates psiex
         ENDIF
      ENDIF
      IF(psi_search_range>0.0)THEN
         IF(psiedge /= 1.0)WRITE(*,'(2a)')"Warning, a",
     $   " non-zero psi_search_range will override your psiedge input."
         psiedge=psihigh-psi_search_range
      ENDIF
c-----------------------------------------------------------------------
c     optionally reform the eq splines to concentrate at true truncation
c-----------------------------------------------------------------------
      CALL sing_lim  ! determine if qhigh is truncating before psihigh
      IF(psilim /= psihigh .AND. reform_eq_with_psilim)THEN
         DEALLOCATE(psiex,qex)
         CALL equil_read(out_unit, psilim)
         CALL equil_out_global
         CALL equil_out_qfind   !allocates psiex
      ENDIF
c-----------------------------------------------------------------------
c     record the equilibrium properties
c-----------------------------------------------------------------------
      CALL equil_out_diagnose(.FALSE.,out_unit)
      CALL equil_out_write_2d
      IF(dump_flag .AND. eq_type /= "dump")CALL equil_out_dump
      IF(direct_flag)CALL bicube_dealloc(psi_in)
c-----------------------------------------------------------------------
c     enable different settings for dcon and equilibrium splines
c-----------------------------------------------------------------------
      use_classic_splines = use_classic_splines_for_dcon
c-----------------------------------------------------------------------
c     prepare local stability criteria.
c-----------------------------------------------------------------------
      CALL spline_alloc(locstab,mpsi,29)
      locstab%xs=sq%xs
      locstab%fs=0
      locstab%name="locstb"
      locstab%title=(/"  di  ","  dr  ","  h   "," ca1  ",
     $       " ca2  "," Dnc  ","  Wc  "," Hbs  "," taua "," taur "/)
      IF (mer_flag) THEN
         WRITE(*,*)"Evaluating Mercier criterion"
         CALL mercier_scan
      ENDIF
      IF(bal_flag)THEN
         IF(verbose) WRITE(*,*)"Evaluating ballooning criterion"
         CALL bal_scan
      ENDIF
      CALL spline_fit(locstab,"extrap")
c-----------------------------------------------------------------------
c     output surface quantities.
c-----------------------------------------------------------------------
      IF (mer_flag) THEN
         CALL ascii_open(MRE_out_unit,"equil_dat.csv","UNKNOWN")
         WRITE(MRE_out_unit,'(a)')"mer_pass,psio,volume,q0,q95"
         WRITE(MRE_out_unit,'(i1,a,3(es15.8,a),es15.8)')
     $      mer_passed,",",psio,",",volume,",",q0,",",q95
         CALL ascii_close(MRE_out_unit)
         CALL ascii_open(MRE_out_unit,"prof_dat.csv","UNKNOWN")
         WRITE(MRE_out_unit,'(6a)')
     $ "ipsis,psifacs,fs,mu0_ps,dvdpsis,qs,",
     $ "Dis,Drs,Hs,Dnc_prefacs,Wc_prefacs,Hbs_prefacs,taua_prefacs",
     $ ",taur_prefacs,Dnc_prefacs_no_shear,Avg_Btots,Avg_Btors",
     $ ",Avg_Bpols,Avg_minor_rs,Avg_Rs,Avg_1_on_Rs,JdotBpols,JdotBtors",
     $ ",Jparas,Jpols,Jtors,Jboot_dot_Bs,Dnc_simps,overbar_Rsq,Rsq_bar,"
     $ ,"Avg_Rsq,Dnc_prefacs_no_shear2,Dnc_prefacsFixd"
      ENDIF
      CALL bin_open(bin_unit,"dcon.bin","UNKNOWN","REWIND","none")
      WRITE(out_unit,10)
      DO ipsi=0,mpsi
         IF(mer_flag)WRITE(MRE_out_unit,21)ipsi,",",sq%xs(ipsi),",",
     $        sq%fs(ipsi,1)/twopi,",",
     $        sq%fs(ipsi,2),",",sq%fs(ipsi,3),",",sq%fs(ipsi,4),",",
     $        locstab%fs(ipsi,1)/sq%xs(ipsi),",",
     $        locstab%fs(ipsi,2)/sq%xs(ipsi),",",locstab%fs(ipsi,3),",",
     $        locstab%fs(ipsi,6),",",locstab%fs(ipsi,7),",",
     $        locstab%fs(ipsi,8),",",locstab%fs(ipsi,9),",",
     $        locstab%fs(ipsi,10),",",locstab%fs(ipsi,11),",",
     $        locstab%fs(ipsi,12),",",locstab%fs(ipsi,13),",",
     $        locstab%fs(ipsi,14),",",locstab%fs(ipsi,15),",",
     $        locstab%fs(ipsi,16),",",locstab%fs(ipsi,17),",",
     $        locstab%fs(ipsi,18),",",locstab%fs(ipsi,19),",",
     $        locstab%fs(ipsi,20),",",locstab%fs(ipsi,21),",",
     $        locstab%fs(ipsi,22),",",locstab%fs(ipsi,23),",",
     $        locstab%fs(ipsi,24),",",locstab%fs(ipsi,25),",",
     $        locstab%fs(ipsi,26),",",locstab%fs(ipsi,27),",",
     $        locstab%fs(ipsi,28),",",locstab%fs(ipsi,29)
         WRITE(out_unit,20)ipsi,sq%xs(ipsi),sq%fs(ipsi,1)/twopi,
     $        sq%fs(ipsi,2),sq%fs(ipsi,3),sq%fs(ipsi,4),
     $        locstab%fs(ipsi,1)/sq%xs(ipsi),
     $        locstab%fs(ipsi,2)/sq%xs(ipsi),locstab%fs(ipsi,4)
         WRITE(bin_unit)
     $        REAL(sq%xs(ipsi),4),
     $        REAL(SQRT(sq%xs(ipsi)),4),
     $        REAL(sq%fs(ipsi,1)/twopi,4),
     $        REAL(sq%fs(ipsi,2),4),
     $        REAL(sq%fs(ipsi,4),4),
     $        REAL(asinh(locstab%fs(ipsi,1)/sq%xs(ipsi)),4),
     $        REAL(asinh(locstab%fs(ipsi,2)/sq%xs(ipsi)),4),
     $        REAL(asinh(locstab%fs(ipsi,3)),4),
     $        REAL(asinh(locstab%fs(ipsi,4)),4)
      ENDDO
      IF(mer_flag) CALL ascii_close(MRE_out_unit)
      WRITE(out_unit,10)
      WRITE(bin_unit)
      CALL bin_close(bin_unit)
c-----------------------------------------------------------------------
c     define poloidal mode numbers.
c-----------------------------------------------------------------------
      CALL sing_find  !deallocates psiex, qex
      !CALL sing_lim  ! now done in above test for re-forming equil
      IF(cyl_flag)THEN
         mlow=delta_mlow
         mhigh=delta_mhigh
      ELSEIF(sing_start == 0)THEN
         mlow=MIN(nn*qmin,zero)-4-delta_mlow
         mhigh=nn*qmax+delta_mhigh
      ELSE
         mmin=HUGE(mmin)
         DO ising=INT(sing_start),msing
            mmin=MIN(mmin,sing(ising)%m)
         ENDDO
         mlow=mmin-delta_mlow
         mhigh=nn*qmax+delta_mhigh
      ENDIF
      mpert=mhigh-mlow+1
      mband=mpert-1-delta_mband
      mband=MIN(MAX(mband,0),mpert-1)
c-----------------------------------------------------------------------
c     fit equilibrium quantities to Fourier-spline functions.
c-----------------------------------------------------------------------
      IF(mat_flag .OR. ode_flag)THEN
         IF(verbose) WRITE(*,'(1x,a)')
     $        "Fourier analysis of metric tensor components"
         IF(verbose) WRITE(*,'(1x,1p,4(a,es10.3))')"q0 = ",q0,
     $        ", qmin = ",qmin,", qmax = ",qmax,", q95 = ",q95
         IF(verbose) WRITE(*,'(1x,a,l1,1p,2(a,es10.3),(a,es15.8))')
     $        "sas_flag = ",sas_flag,", dmlim = ",dmlim,
     $        ", qlim = ",qlim,", psilim = ",psilim
         IF(verbose) WRITE(*,'(1x,1p,3(a,es10.3))')"betat = ",betat,
     $        ", betan = ",betan,", betap1 = ",betap1
         IF(verbose) WRITE(*,'(1x,5(a,i4))')"nn = ",nn,", mlow = ",mlow,
     $        ", mhigh = ",mhigh,", mpert = ",mpert,", mband = ",mband
         CALL fourfit_make_metric
         IF(verbose) WRITE(*,*)"Computing F, G, and K Matrices"
         CALL fourfit_make_matrix(out_fund)
         WRITE(out_unit,30)mlow,mhigh,mpert,mband,nn,sas_flag,dmlim,
     $        qlim,psilim
         IF(kin_flag)THEN
            call program_stop("No pentrc for easier compilation")
         ENDIF
c-----------------------------------------------------------------------
c     evaluating singular surfaces.
c-----------------------------------------------------------------------
         CALL sing_scan !allocates sing%p

         IF(print_MRE_data)THEN
            CALL ascii_open(MRE_out_unit,"MRE_dat.csv","UNKNOWN")
            WRITE(MRE_out_unit,'(4a)')"n,m,psifac,",
     $   "Di,Dr,Dnc_prefac,Dh,Wc_prefac,Hbs_prefac,taua_prefac,",
     $   "taur_prefac,Dh_alt,H,alpha_l,alpha_l_alt,",
     $   "alpha_s,alpha_s_alt"
         ENDIF

         DO ising=1,msing
            CALL resist_eval(sing(ising))

            IF(print_MRE_data)WRITE(MRE_out_unit,40)
     $        nn,",",NINT(sing(ising)%q*nn),",",sing(ising)%psifac,",",
     $        sing(ising)%restype%Di,",",sing(ising)%restype%Dr,",",
     $        sing(ising)%restype%Dnc_prefac,",",
     $        (sing(ising)%restype%Dr/
     $   (-0.5D0+sing(ising)%restype%alpha-sing(ising)%restype%h)),",",
     $        sing(ising)%restype%Wc_prefac,",",
     $        sing(ising)%restype%Hbs_prefac,",",
     $        sing(ising)%restype%taua_prefac,",",
     $        sing(ising)%restype%taur_prefac,",",
     $        (sing(ising)%restype%Dr/
     $   (0.5D0+sing(ising)%restype%alpha-sing(ising)%restype%h)),",",
     $        sing(ising)%restype%h,",",
     $        -0.5D0-sing(ising)%restype%alpha,",",
     $        +0.5D0-sing(ising)%restype%alpha,",",
     $        -0.5D0+sing(ising)%restype%alpha,",",
     $        0.5D0+sing(ising)%restype%alpha
         ENDDO
         IF(print_MRE_data)CALL ascii_close(MRE_out_unit)

         IF (kin_flag)THEN
            CALL ksing_find
         ENDIF
      ENDIF
c-----------------------------------------------------------------------
c     integrate main ODE's.
c-----------------------------------------------------------------------
      ALLOCATE(ud(mpert,mpert,2))
      IF(ode_flag)THEN
         IF(verbose) WRITE(*,*)"Starting integration of ODE's"
         CALL ode_run
         IF(size_edge > 0)THEN
            IF(print_MRE_data)THEN
               CALL ascii_open(MRE_out_unit,"dW_edge.csv","UNKNOWN")
               WRITE(MRE_out_unit,'(2a)')"psifac_e,q_e,dW_e"
               DO ipsi=1,size_edge
                  WRITE(MRE_out_unit,'(2(es20.10,a),es20.10)')
     $ psi_edge(ipsi),",",q_edge(ipsi),",",REAL(dw_edge(ipsi))
               ENDDO
            ENDIF
            CALL ascii_close(MRE_out_unit)
            peak_index = MAXLOC(REAL(dw_edge(pre_edge:i_edge)),dim=1) +
     $         (pre_edge - 1)
            qhigh = q_edge(peak_index)
            sas_flag = .FALSE.
            psiedge = psihigh
            CALL sing_lim
            WRITE(*,'(1x,a,f10.6,a10,f10.6)') 
     $   "Re-Integrating to peak dW @ qlim =",qlim,", psilim =",psilim
            ! full re-run because outputs were written to disk each step
            ! making it hard to backtrack
            nzero=0
            IF(bin_euler)CALL bin_close(euler_bin_unit)
            CALL ode_run
c-----------------------------------------------------------------------
c     printing basic equil info to csv.
c-----------------------------------------------------------------------
            IF(print_MRE_data)vac_flag=.TRUE.
         ENDIF
      ENDIF
      DEALLOCATE(ud)
c-----------------------------------------------------------------------
c     compute free boundary energies.
c-----------------------------------------------------------------------
      IF(vac_flag .AND. .NOT.
     $     (ksing > 0 .AND. ksing <= msing+1 .AND. bin_sol))THEN
         IF(verbose) WRITE(*,*)"Computing free boundary energies"
         ALLOCATE(ud(mpert,mpert,2))
         CALL free_run(plasma1,vacuum1,total1,nzero,.FALSE.)
         IF(print_MRE_data .AND. size_edge <= 0)THEN     
            CALL ascii_open(MRE_out_unit,"dcon_dat.csv","UNKNOWN")
            WRITE(MRE_out_unit,'(a)')"n,dcon_nzero,dW_total"
            WRITE(MRE_out_unit,'(2(i4,a),es20.10)')nn,",",nzero,",",
     $                                            REALPART(total1)
            CALL ascii_close(MRE_out_unit)
         ELSEIF(print_MRE_data)THEN
            CALL ascii_open(MRE_out_unit,"dcon_dat.csv","UNKNOWN")
            WRITE(MRE_out_unit,'(2a)')"n,dcon_nzero,"
     $,"dW_total,qlow,qlow_psi,qlow_rho,psilim,qmax"
            WRITE(MRE_out_unit,50)nn,",",nzero,",",
     $             REALPART(total1)
     $            ,",",qlow,",",qlow_psi,",",SQRT(qlow_psi),",",
     $            psilim,",",qmax
            CALL ascii_close(MRE_out_unit)
         ENDIF
         DEALLOCATE(ud)
      ELSE
         plasma1=0
         vacuum1=0
         total1=0
         CALL dcon_dealloc
      ENDIF
      IF(mat_flag .OR. ode_flag)DEALLOCATE(asmat,bsmat,csmat,ipiva,jmat)
      IF(bin_euler)CALL bin_close(euler_bin_unit)
c-----------------------------------------------------------------------
c     the bottom line.
c-----------------------------------------------------------------------
      IF(nzero /= 0)THEN
         IF(verbose) WRITE(*,'(1x,a,i2,".")')
     $        "Fixed-boundary mode unstable for nn = ",nn
      ENDIF
      IF(vac_flag .AND. .NOT.
     $        (ksing > 0 .AND. ksing <= msing+1 .AND. bin_sol))THEN
         IF(REAL(total1) < 0)THEN
            IF(verbose) WRITE(*,'(1x,a,i2,".")')
     $           "Free-boundary mode unstable for nn = ",nn
         ELSE
            IF(verbose) WRITE(*,'(1x,a,i2,".")')
     $           "All free-boundary modes stable for nn = ",nn
         ENDIF
      ENDIF
c-----------------------------------------------------------------------
c     save output in sum1.bin.
c-----------------------------------------------------------------------
      CALL bin_open(sum_unit,"sum1.bin","UNKNOWN","REWIND","none")
      WRITE(sum_unit)mpsi,mtheta,mlow,mhigh,mpert,mband,
     $     REAL(psilow,4),REAL(psihigh,4),REAL(amean,4),REAL(rmean,4),
     $     REAL(aratio,4),REAL(kappa,4),REAL(delta1,4),REAL(delta2,4),
     $     REAL(li1,4),REAL(li2,4),REAL(li3,4),REAL(ro,4),REAL(zo,4),
     $     REAL(psio,4),REAL(betap1,4),REAL(betap2,4),REAL(betap3,4),
     $     REAL(betat,4),REAL(betan,4),REAL(bt0,4),REAL(q0,4),
     $     REAL(qmin,4),REAL(qmax,4),REAL(qa,4),REAL(crnt,4),
     $     REAL(plasma1,4),REAL(vacuum1,4),REAL(total1,4),REAL(q95,4),
     $     REAL(bwall,4),REAL(betaj,4)
      CALL bin_close(sum_unit)
c-----------------------------------------------------------------------
c     terminate.
c-----------------------------------------------------------------------
      CALL program_stop("Normal termination.")
      END PROGRAM dcon
c-----------------------------------------------------------------------
c     subprogram 2. dcon_dealloc.
c     deallocates internal memory.
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c     declarations.
c-----------------------------------------------------------------------
      SUBROUTINE dcon_dealloc
      USE ode_mod
      IMPLICIT NONE

c-----------------------------------------------------------------------
c     deallocate internal memory.
c-----------------------------------------------------------------------
      CALL spline_dealloc(sq)
      CALL spline_dealloc(locstab)
      CALL bicube_dealloc(rzphi)
      IF(mat_flag .OR. ode_flag)THEN
         CALL cspline_dealloc(amats)
         CALL cspline_dealloc(bmats)
         CALL cspline_dealloc(cmats)
         CALL cspline_dealloc(dmats)
         CALL cspline_dealloc(emats)
         CALL cspline_dealloc(hmats)
         CALL cspline_dealloc(dbats)
         CALL cspline_dealloc(ebats)
         CALL cspline_dealloc(fbats)
         CALL cspline_dealloc(fmats)
         CALL cspline_dealloc(gmats)
         CALL cspline_dealloc(kmats)

         DO ising=1,msing
            DEALLOCATE(sing(ising)%vmat)
            DEALLOCATE(sing(ising)%mmat)
            DEALLOCATE(sing(ising)%n1)
            DEALLOCATE(sing(ising)%n2)
         ENDDO
         DEALLOCATE(sing)
      ENDIF
      IF(ode_flag)DEALLOCATE(u,du,u_save)
c-----------------------------------------------------------------------
c     terminate.
c-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE dcon_dealloc
