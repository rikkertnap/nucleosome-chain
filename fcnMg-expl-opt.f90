! --------------------------------------------------------------|
! fcnMg-expl-opt.f90:                                              |
! Constructs the vector function  needed by the                 |
! routine solver, which solves the SCMFT eqs for                |
! nucleosome with inbinding and distubed volume and Mg binding  |
! using phosphate pairs.                                        |
! --------------------------------------------------------------|

module modfcnMgexpl_opt
   
    use precision_definition, only : dp

    implicit none

contains
   
    subroutine compute_fdisPP(fdisPP,fdisP2Mg,fdisP2Fe2,fdisP2Fe3,position1,position2)

        use field, only : xHplus, xNa, xK, xMg, xFe2, xFe3, xsol
        use parameters, only : vNa,vK,vMg,vFe2,vFe3, deltavAA
        use parameters, only : K0aAA
        use parameters, only : Phos,PhosH, PhosK, PhosNa, PhosMg, Phos2Mg, PhosFe2, PhosFe3

        real(dp), intent(inout), dimension(:,:) :: fdisPP
        real(dp), intent(inout) :: fdisP2Mg, fdisP2Fe2, fdisP2Fe3
        integer , intent(in) :: position1, position2

        real(dp) :: xP(7,2), xP2Mg, fPP, sumxP, xP2Fe2, xP2Fe3       ! disociation variables  
        integer :: i, j     
        integer  :: JJ, KK

        ! .. executable statements 
                                                     
        xP(Phos,1)   = 1.0_dp 
        xP(Phos,2)   = 1.0_dp    
      
        i = position1 ! position in lattice numbers
        j = position2

        xP(PhosH,1)  = xHplus(i)/(K0aAA(1)*(xsol(i)**deltavAA(1)))      !  (PH)/P-    : f(PH)P(i,j)/fPP(i,j)
        xP(PhosH,2)  = xHplus(j)/(K0aAA(1)*(xsol(j)**deltavAA(1)))      !  (PH)/P-    : fP(PH)(i,j)/fPP(i,j)
      
        xP(PhosNa,1) = (xNa(i)/vNa)/(K0aAA(2)*(xsol(i)**deltavAA(2)))   !  PNa/P-     : f(PNa)P(i,j)/fPP(i,j) 
        xP(PhosNa,2) = (xNa(j)/vNa)/(K0aAA(2)*(xsol(j)**deltavAA(2)))   !  PNa/P-     : fPPNa(i,j)/fPP(i,j) 
      
        xP(PhosK,1)  = (xK(i)/vK)/(K0aAA(7)*(xsol(i)**deltavAA(7)))     !  PK/P-      : f(PK)P(i,j)/fPP(i,j) 
        xP(PhosK,2)  = (xK(j)/vK)/(K0aAA(7)*(xsol(j)**deltavAA(7)))     !  PK/P-      : fPPK(i,j)/fPP(i,j) 
     
        xP(PhosMg,1) = (xMg(i)/vMg)/(K0aAA(5)*(xsol(i)**deltavAA(5)))   ! PMgP+/PP2-
        xP(PhosMg,2) = (xMg(j)/vMg)/(K0aAA(5)*(xsol(j)**deltavAA(5)))   ! PPAMg+/PP2-

        xP(PhosFe2,1) = (xFe2(i)/vFe2)/(K0aAA(8)*(xsol(i)**deltavAA(8)))   ! PFe(2)+/PP2-
        xP(PhosFe2,2) = (xFe2(j)/vFe2)/(K0aAA(8)*(xsol(j)**deltavAA(8)))   ! PFe(2)+/PP2-

        xP(PhosFe3,1) = (xFe3(i)/vFe3)/(K0aAA(10)*(xsol(i)**deltavAA(10)))   ! PFe(3)2+/PP2-
        xP(PhosFe3,2) = (xFe3(j)/vFe3)/(K0aAA(10)*(xsol(j)**deltavAA(10)))   ! PFe(3)2+/PP2-


        xP2Mg  = sqrt( (xMg(i)/vMg)*(xMg(j)/vMg)/ ((K0aAA(6)**2) *(xsol(i)**deltavAA(6))*(xsol(j)**deltavAA(6)))) ! P2Mg/PP2- 
       
        xP2Fe2 = sqrt( (xFe2(i)/vFe2)*(xFe2(j)/vFe2)/ ((K0aAA(9)**2)  *(xsol(i)**deltavAA(9))*(xsol(j)**deltavAA(9)))) ! P2Fe2/PP2-
 
        xP2Fe3 = sqrt( (xFe3(i)/vFe3)*(xFe3(j)/vFe3)/ ((K0aAA(11)**2) *&
                (xsol(i)**deltavAA(11))*(xsol(j)**deltavAA(11)))) ! P2Fe3/PP2-

        
        sumxP = 0.0_dp
        do JJ=1,7
            do KK=1,7
                sumxP = sumxP + xP(JJ,1) * xP(KK,2)
            enddo
        enddo
        sumxP=sumxP+xP2Mg+xP2Fe2+xP2Fe3

        fPP = 1.0_dp/sumxP    ! fraction of phophate pairs that are both charged
          
        do JJ=1,7             ! fraction of phophate pairs that form a bind with H^+,Na^+,K^+
             do KK=1,7
                 fdisPP(JJ,KK) = fPP * xP(JJ,1) * xP(KK,2)
             enddo
        enddo
            
        fdisP2Mg = fPP * xP2Mg  ! fraction of phophate pairs that form a Mg-bridge
     
        fdisP2Fe2 = fPP * xP2Fe2 ! fraction of phosphate pairs that form a Fe2-bridge

        fdisP2Fe3 = fPP * xP2Fe3 ! fraction of phosphate pairs that form a Fe3-bridge
   
       ! print*,"fdisP2Fe2=", fdisP2Fe2 
                
    end subroutine compute_fdisPP



    ! nucleosome of AA and dna polymers
    ! with ion chargeable group being on one acid (tA) with counterion binding etc 
    ! distribute volume of neighboring cells

    subroutine fcnnucl_Mg_expl_opt(x,f,nn)

        use globals, only    : nsize, nsegtypes, nseg, neq, neqint, local_conf, DEBUG
        use parameters, only : expmu 
        use parameters, only : vsol,vNa,vK,vCl,vFe2,vFe3,vCa,vMg,deltavAA,vnucl,vPP,vO2
        use parameters, only : zNa,zK,zCl,zFe2,zFe3,zCa,zMg,qPP,K0a,K0aion
        use parameters, only : ta,isVdW,isrhoselfconsistent,iter
        use parameters, only : Phos,PhosH, PhosK, PhosNa, PhosMg, Phos2Mg, Phos2Fe2, Phos2Fe3
        use volume, only     : volcell, indexneighbor 
        use chains, only     : indexconf, type_of_monomer, nelem, ismonomer_chargeable
        use chains, only     : type_of_charge, elem_charge, indexconfpair, nneigh
        use chains, only     : energychainLJ, no_overlapchain
        use field, only      : xsol,xNa,xCl,xK,xHplus,xOHmin,xFe2,xFe3,xMg,xCa,xO2,rhopol,rhoqpol,rhoq
        use field, only      : psi,gdisA,gdisB,fdis,fdisA, rhopol_charge
        use field, only      : fdisPP_loc, fdisPP_loc_swap, fdisP2Mg_loc, fdisP2Mg_loc_swap, rhoqphos
        use field, only      : fdisP2Fe2_loc, fdisP2Fe2_loc_swap, fdisP2Fe3_loc, fdisP2Fe3_loc_swap
        use field, only      : q, xpol=>xpol_t, xpol_tot=>xpol
        use vectornorm, only : L2norm, L2norm_sub, L2norm_f90
        use Poisson, only    : Poisson_Equation

        !  .. scalar arguments

        integer(8), intent(in) :: nn

        ! .. array arguments

        real(dp), intent(in) :: x(neq)
        real(dp), intent(out) :: f(neq)

        !  .. local variables
                                    
        real(dp) :: pro                                               ! local normalization q 
        integer  :: n,i,j,k,l,c,s,t,jcharge,kr,m,ii,ind         ! dummy indices
        integer  :: JJ, KK
        real(dp) :: norm, normvol,normPE
        real(dp) :: rhopol0 
        real(dp) :: xA(3),xB(2),sgxA,sgxB                            ! disociation ariables 
        real(dp) :: deltavpolstateCl, deltavpolstateNa, deltavpolstateK, deltaxpol
        real(dp) :: sum_rhoqphos,sum_xphos

        ! .. executable statements 

        deltavpolstateNa = vNa*vsol
        deltavpolstateK = vK*vsol   
        deltavpolstateCl = vCl*vsol

        n=nsize

        ! read out x 
        k=n
        do i=1,n                     
            xsol(i) = x(i)        ! volume fraction solvent
            psi(i)  = x(i+k)      ! potential
        enddo  

        !  .. assign global and local polymer density 
        do t=1,nsegtypes
            do i=1,n
                xpol(i,t)  = 0.0_dp 
                rhopol(i,t) = 0.0_dp 
                rhopol_charge(i,t) = 0.0_dp
            enddo    
        enddo    
       
        do i=1,n                  ! init volume fractions
            xpol_tot(i) = 0.0_dp                                   ! volume fraction polymer
            rhoqpol(i)  = 0.0_dp                                   ! charge density AA monomoer
            xNa(i)      = expmu%Na*(xsol(i)**vNa)*exp(-psi(i)*zNa) ! Na+ volume fraction
            xK(i)       = expmu%K* (xsol(i)**vK) *exp(-psi(i)*zK)  ! K+ volume fraction
            xCl(i)      = expmu%Cl*(xsol(i)**vCl)*exp(-psi(i)*zCl) ! Cl- volume fraction
            xHplus(i)   = expmu%Hplus*(xsol(i))  *exp(-psi(i))     ! H+  volume fraction
            xOHmin(i)   = expmu%OHmin*(xsol(i))  *exp(+psi(i))     ! OH- volume fraction
            xFe2(i)     = expmu%Fe2*(xsol(i)**vFe2)*exp(-psi(i)*zFe2) ! Fe++ volume fraction
            xFe3(i)     = expmu%Fe3*(xsol(i)**vFe3)*exp(-psi(i)*zFe3) ! Fe+++ volume fraction
            xCa(i)      = expmu%Ca*(xsol(i)**vCa)*exp(-psi(i)*zCa) ! Ca++ volume fraction
            xMg(i)      = expmu%Mg*(xsol(i)**vMg)*exp(-psi(i)*zMg) ! Mg++ volume fraction
            xO2(i)      = expmu%O2*(xsol(i)**vO2)                  ! O2 volume fraction
            rhoqphos(i) = 0.0_dp 
        enddo

        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) then
                if(t/=ta) then
                    if(type_of_charge(t)=="A") then  !  acid
                     
                        do i=1,n

                            xA(1) = xHplus(i)/(K0a(t)*xsol(i))           ! AH/A!
                            xA(2) = (xNa(i)/vNa)/(K0aion(t,2))!*xsol(i)) ! ANa/A- :xsol(i)**deltav = xsol(i)**0= 1 
                            xA(3) = (xK(i)/vK)/(K0aion(t,3))!*xsol(i))   ! AK/A-
                            sgxA = 1.0_dp+xA(1)+xA(2)+xA(3)  
                            gdisA(i,1,t) = 1.0_dp/sgxA                    ! A^- 
                            gdisA(i,2,t) = gdisA(i,1,t)*xA(1)             ! AH 
                            gdisA(i,3,t) = gdisA(i,1,t)*xA(2)             ! ANa 
                            gdisA(i,4,t) = gdisA(i,1,t)*xA(3)             ! AK
                       
                            fdis(i,t) = gdisA(i,1,t)
                        
                        enddo

                    else !  base
                        do i=1,n
                            xB(1) = (K0a(t)*xsol(i))/xHplus(i)            ! B/BH+
                            xB(2) = (xCl(i)/vCl)/(K0aion(t,2))!*xsol(i))  ! BHCl/BH+
                            sgxB =  1.0_dp+xB(1)+xB(2)  
                            gdisB(i,1,t) = 1.0_dp/sgxB                    ! BH^+
                            gdisB(i,2,t) = gdisB(i,1,t)*xB(1)             ! B
                            gdisB(i,3,t) = gdisB(i,1,t)*xB(2)             ! BHCl     
                    
                            fdis(i,t) = gdisB(i,2,t)  
                        enddo
        
                    endif  
                                
                else
                    ! t=ta : phosphate
                  
                endif
            else  

                fdis(:,t)  = 0.0_dp

            endif   
        enddo   
    
        !  .. computation polymer/nuclesome density fraction      
 
        do c=local_conf,local_conf                            ! loop over cuantas 

            if(no_overlapchain(c)) then 

                pro = 1.0_dp
               
                do s=1,nseg
                    t=type_of_monomer(s)
                    if(t/=ta) then  ! not phosphates
                        do j=1,nelem(s)
                            k = indexconf(s,c)%elem(j) 
                            xpol(k,t)=xpol(k,t)+vnucl(j,t)          ! unnormed polymer volume fraction
                        enddo
                        if(ismonomer_chargeable(t)) then
                            jcharge=elem_charge(t)
                            k = indexconf(s,c)%elem(jcharge) 
                            rhopol_charge(k,t)=rhopol_charge(k,t)+1.0_dp   ! unnormed density of charge center
                        endif
                    else
                        ! pair density of phosphates 
                        k = indexconf(s,c)%elem(1)
                        ! k_ind = inverse_index_phos(k) 

                        do j=1,nneigh(s,c)

                            m = indexconfpair(s,c)%elem(j)

                            call  compute_fdisPP(fdisPP_loc, fdisP2Mg_loc, fdisP2Fe2_loc, fdisP2Fe3_loc, k , m)
                            call  compute_fdisPP(fdisPP_loc_swap, fdisP2Mg_loc_swap,& 
                                        fdisP2Fe2_loc_swap, fdisP2Fe3_loc_swap, m , k)    

                            ! % first part integral

                            sum_rhoqphos=0.0_dp
                            sum_xphos=0.0_dp 
                        
                            do JJ=1,7
                                do KK=1,7
                                    sum_rhoqphos = sum_rhoqphos+&
                                        (fdisPP_loc(JJ,KK)*qPP(JJ)+fdisPP_loc_swap(JJ,KK)*qPP(KK))/2.0_dp
                                    sum_xphos = sum_xphos   +&
                                        (fdisPP_loc(JJ,KK)*vPP(JJ)+fdisPP_loc_swap(JJ,KK)*vPP(KK))/2.0_dp
                                enddo
                            enddo
        
                            sum_xphos=sum_xphos+(fdisP2Mg_loc+fdisP2Mg_loc_swap)*vPP(Phos2Mg)/4.0_dp 
                            sum_xphos=sum_xphos+(fdisP2Fe2_loc+fdisP2Fe2_loc_swap)*vPP(Phos2Fe2)/4.0_dp 
                            sum_xphos=sum_xphos+(fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*vPP(Phos2Fe3)/4.0_dp 

                            ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 

                            sum_rhoqphos = sum_rhoqphos+((fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*qPP(Phos2Fe3))/4.0_dp
                           
                            ! division 4.0_dp  because symmetry and  qPP(Phos2Fe3)/2 is charge per phosphate of bridge

                            rhoqphos(k) = rhoqphos(k) + sum_rhoqphos /(2.0_dp*nneigh(s,c)) ! nneigh could be zero  hence with in loop 
                            xpol(k,ta) = xpol(k,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                            rhopol_charge(k,ta)= rhopol_charge(k,ta)+1.0_dp/(2.0_dp*nneigh(s,c))
                    
                            ! second integral contributes to location m of rhoqpos and xphol  xpol  
                         
                            sum_rhoqphos=0.0_dp
                            sum_xphos=0.0_dp 
                        
                            ! contributes to location k of rhoqpos and xol
                               
                            do JJ=1,7
                                do KK=1,7   
                                    sum_rhoqphos = sum_rhoqphos+&
                                        (fdisPP_loc_swap(JJ,KK)*qPP(JJ)+fdisPP_loc(JJ,KK)*qPP(KK))/2.0_dp

                                    sum_xphos = sum_xphos   +&
                                        (fdisPP_loc_swap(JJ,KK)*vPP(JJ)+fdisPP_loc(JJ,KK)*vPP(KK))/2.0_dp
                                enddo
                            enddo
        
                            sum_xphos=sum_xphos+(fdisP2Mg_loc_swap +fdisP2Mg_loc)*vPP(Phos2Mg)/4.0_dp
                            sum_xphos=sum_xphos+(fdisP2Fe2_loc_swap +fdisP2Fe2_loc)*vPP(Phos2Fe2)/4.0_dp
                            sum_xphos=sum_xphos+(fdisP2Fe3_loc_swap +fdisP2Fe3_loc)*vPP(Phos2Fe3)/4.0_dp

                            ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 
                            
                            sum_rhoqphos = sum_rhoqphos+((fdisP2Fe3_loc_swap+fdisP2Fe3_loc)*qPP(Phos2Fe3))/4.0_dp

                            ! division 4.0_dp  because symmetry and  qPP(Phos2Fe3)/2 is charge per phosphate of bridge                    

                            rhoqphos(m) = rhoqphos(m) + sum_rhoqphos /(2.0_dp*nneigh(s,c)) ! nneigh could be zero  hence with in loop 
                            xpol(m,ta) = xpol(m,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                            rhopol_charge(m,ta)=rhopol_charge(m,ta)+1.0_dp/(2.0_dp*nneigh(s,c))

                        enddo 
         
                    endif

                enddo
            
            endif 
                
        enddo ! cuantas loop
        
            q = 1.0_dp 
        
            !  .. construction of fcn and volume fraction polymer 
            !  .. volume polymer segment per volume cell

            rhopol0=(1.0_dp/volcell)/q 

            do t=1, nsegtypes
                if(ismonomer_chargeable(t)) then 

                    if(t/=ta) then
                        if(type_of_charge(t)=="A") then ! acid   

                            do i=1,n
                               
                                rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)                ! density nucleosome of type t  
                                rhoqpol(i) = rhoqpol(i) - gdisA(i,1,t)*rhopol_charge(i,t)*vsol   ! total charge density nucleosome in units of vsol 

                                ! volume fraction only consider Na and K ionpairing
                                deltaxpol = rhopol_charge(i,t)*(gdisA(i,3,t)*deltavpolstateNa+gdisA(i,4,t)&
                                    *deltavpolstateK)
                                xpol(i,t) = rhopol0 * xpol(i,t) + deltaxpol                      ! scale xpol(i,t) and add delta xspol due to ionbinding
                            enddo

                        else  ! base   

                            do i=1,n
                                
                                rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)                ! density nucleosome of type t chargeable 
                                rhoqpol(i) = rhoqpol(i) + gdisB(i,1,t)*rhopol_charge(i,t)*vsol   ! total charge density nucleosome in units of vsol 
                                
                                ! volume fraction only consider Cl ionpairing
                                deltaxpol = rhopol_charge(i,t)*gdisB(i,3,t)*deltavpolstateCl
                                xpol(i,t) = rhopol0 * xpol(i,t) + deltaxpol

                            enddo 
                            
                        endif     

                    else
                        ! t=tAA phosphate 
                        
                        do i=1,n

                            rhopol_charge(i,ta) = rhopol0 * rhopol_charge(i,ta) 
                            rhoqphos(i) = rhopol0 * rhoqphos(i) 
                            rhoqpol(i) = rhoqpol(i) + rhoqphos(i)* vsol ! total  charge density in units of vsol 
                            xpol(i,ta) = rhopol0 * xpol(i,ta) 

                        enddo           
                            
                    endif    
                else  

                    ! volume fraction polymer of type t 
                    do i=1,n
                        xpol(i,t)  = rhopol0 * xpol(i,t)   
                    enddo

                endif 

                do i=1,n
                    xpol_tot(i) = xpol_tot(i)+xpol(i,t)  
                enddo

            enddo    

            do i=1,n

                f(i) = xpol_tot(i)+xsol(i)+xNa(i)+xCl(i)+xHplus(i)+xOHmin(i)+xFe2(i)+xCa(i)+xMg(i)+&
                    xK(i)+xFe3(i)+xO2(i)-1.0_dp
                rhoq(i) = rhoqpol(i)+zNa*xNa(i)/vNa +zCl*xCl(i)/vCl +xHplus(i)-xOHmin(i)+ &
                    zCa*xCa(i)/vCa +zMg*xMg(i)/vMg+zFe2*xFe2(i)/vFe2 +zFe3*xFe3(i)/vFe3+zK*xK(i)/vK ! total charge density in units of vsol  

            enddo
          
            ! .. end computation polymer density and charge density  

            ! .. electrostatics 

            call Poisson_Equation(f,psi,rhoq)

            norm=l2norm_f90(f)
            iter=iter+1
                        
            normvol = L2norm_f90(f(1:nsize))
            normPE  = L2norm_f90(f(nsize+1:2*nsize))
           
            print*,'iter=', iter ,'norm=',norm, "normvol=",normvol,"normPE=",normPE
                       
           !  if(DEBUG) call locate_xpol_lager_one(xpol_tot)
           ! print*,"vnucl(1,ta)=",vnucl(1,ta)," ta=",ta
           ! print*,"vPP(Phos)=",vPP(phos)
        

    end subroutine fcnnucl_Mg_expl_opt

    ! nucleosome of AA and dna polymers
    ! with ion chargeable group being on one acid (tA) with counterion binding etc 
    ! distribute volume of neighboring cells

    subroutine fcnnucl_Mg_expl_opt_version2(x,f,nn)

        use globals, only    : nsize, nsegtypes, nseg, neq, neqint, local_conf, DEBUG
        use parameters, only : expmu 
        use parameters, only : vsol,vNa,vK,vCl,vFe2,vFe3,vCa,vMg,deltavAA,vnucl,vPP,vO2
        use parameters, only : zNa,zK,zCl,zFe2,zFe3,zCa,zMg,qPP,K0aAA,K0a,K0aion
        use parameters, only : ta,isVdW,iter
        use parameters, only : Phos,PhosH, PhosK, PhosNa, PhosMg, Phos2Mg, Phos2Fe2, Phos2Fe3
        use volume, only     : volcell, indexneighbor 
        use chains, only     : indexconf, type_of_monomer, logweightchain, nelem, ismonomer_chargeable
        use chains, only     : type_of_charge, elem_charge, indexconfpair, nneigh, maxneigh
        use chains, only     : energychainLJ, no_overlapchain
        use field, only      : xsol,xNa,xCl,xK,xHplus,xOHmin,xFe2,xFe3,xMg,xCa,xO2,rhopol,rhoqpol,rhoq
        use field, only      : psi,gdisA,gdisB,fdis,fdisA, rhopol_charge
        use field, only      : fdisPP_loc, fdisPP_loc_swap, fdisP2Mg_loc, fdisP2Mg_loc_swap, rhoqphos
        use field, only      : fdisP2Fe2_loc, fdisP2Fe2_loc_swap, fdisP2Fe3_loc, fdisP2Fe3_loc_swap
        use field, only      : q, lnproshift, xpol=>xpol_t, xpol_tot=>xpol, xpol_ref
        use vectornorm, only : L2norm, L2norm_sub, L2norm_f90
        use Poisson, only    : Poisson_Equation

        !  .. scalar arguments

        integer(8), intent(in) :: nn

        ! .. array arguments

        real(dp), intent(in) :: x(neq)
        real(dp), intent(out) :: f(neq)

        !  .. local variables
                                    
        real(dp) :: pro                                               ! local normalization q 
        integer  :: n,i,j,k,l,c,s,ln,t,jcharge,kr,m,mr,ii,ind         ! dummy indices
        integer  :: JJ, KK
        real(dp) :: norm, normvol,normPE
        real(dp) :: rhopol0 
        real(dp) :: xA(3),xB(2),sgxA,sgxB                            ! dissociation variables 
        real(dp) :: deltavpolstateCl, deltavpolstateNa, deltavpolstateK, deltaxpol
        real(dp) :: sum_rhoqphos,sum_xphos

        ! .. executable statements 

        deltavpolstateNa = vNa*vsol
        deltavpolstateK = vK*vsol   
        deltavpolstateCl = vCl*vsol

        n=nsize

        ! read out x 
        do i=1,n                     
            xsol(i) = x(i)        ! volume fraction solvent
            psi(i)  = x(i+n)      ! potential
        enddo  

        !  .. assign global and local polymer density 
        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) then
                do i=1,n
                    xpol(i,t)  = 0.0_dp 
                    rhopol(i,t) = 0.0_dp 
                enddo
            endif        
        enddo    
       
        do i=1,n                  ! init volume fractions
            xpol_tot(i) = 0.0_dp                                   ! volume fraction polymer
            rhoqpol(i)  = 0.0_dp                                   ! charge density AA monomoer
            xNa(i)      = expmu%Na*(xsol(i)**vNa)*exp(-psi(i)*zNa) ! Na+ volume fraction
            xK(i)       = expmu%K* (xsol(i)**vK) *exp(-psi(i)*zK)  ! K+ volume fraction
            xCl(i)      = expmu%Cl*(xsol(i)**vCl)*exp(-psi(i)*zCl) ! Cl- volume fraction
            xHplus(i)   = expmu%Hplus*(xsol(i))  *exp(-psi(i))     ! H+  volume fraction
            xOHmin(i)   = expmu%OHmin*(xsol(i))  *exp(+psi(i))     ! OH- volume fraction
            xFe2(i)     = expmu%Fe2*(xsol(i)**vFe2)*exp(-psi(i)*zFe2) ! Fe++ volume fraction
            xFe3(i)     = expmu%Fe3*(xsol(i)**vFe3)*exp(-psi(i)*zFe3) ! Fe+++ volume fraction
            xCa(i)      = expmu%Ca*(xsol(i)**vCa)*exp(-psi(i)*zCa) ! Ca++ volume fraction
            xMg(i)      = expmu%Mg*(xsol(i)**vMg)*exp(-psi(i)*zMg) ! Mg++ volume fraction
            xO2(i)      = expmu%O2*(xsol(i)**vO2)                  ! O2 volume fraction
            rhoqphos(i) = 0.0_dp 
        enddo

        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) then
                if(t/=ta) then
                    if(type_of_charge(t)=="A") then  !  acid
                     
                        do i=1,n

                            xA(1) = xHplus(i)/(K0a(t)*xsol(i))           ! AH/A!
                            xA(2) = (xNa(i)/vNa)/(K0aion(t,2))!*xsol(i)) ! ANa/A- :xsol(i)**deltav = xsol(i)**0= 1 
                            xA(3) = (xK(i)/vK)/(K0aion(t,3))!*xsol(i))   ! AK/A-
                            sgxA = 1.0_dp+xA(1)+xA(2)+xA(3)  
                            gdisA(i,1,t) = 1.0_dp/sgxA                    ! A^- 
                            gdisA(i,2,t) = gdisA(i,1,t)*xA(1)             ! AH 
                            gdisA(i,3,t) = gdisA(i,1,t)*xA(2)             ! ANa 
                            gdisA(i,4,t) = gdisA(i,1,t)*xA(3)             ! AK
                       
                            fdis(i,t) = gdisA(i,1,t)
                        
                        enddo

                    else !  base
                        do i=1,n
                            xB(1) = (K0a(t)*xsol(i))/xHplus(i)            ! B/BH+
                            xB(2) = (xCl(i)/vCl)/(K0aion(t,2))!*xsol(i))  ! BHCl/BH+
                            sgxB =  1.0_dp+xB(1)+xB(2)  
                            gdisB(i,1,t) = 1.0_dp/sgxB                    ! BH^+
                            gdisB(i,2,t) = gdisB(i,1,t)*xB(1)             ! B
                            gdisB(i,3,t) = gdisB(i,1,t)*xB(2)             ! BHCl     
                    
                            fdis(i,t) = gdisB(i,2,t)  
                        enddo
        
                    endif  
                                
                else
                    ! t=ta : phosphate
                  
                endif
            else  

                fdis(:,t)  = 0.0_dp

            endif   
        enddo   
    
        !  .. computation polymer/nuclesome density fraction      
 
        do c=local_conf,local_conf                            ! loop over cuantas 

            if(no_overlapchain(c)) then 

                pro = 1.0_dp
               
                do s=1,nseg
                    t=type_of_monomer(s)
                    if(t/=ta) then  ! not phosphates
                      !  do j=1,nelem(s)
                      !      k = indexconf(s,c)%elem(j) 
                      !      xpol(k,t)=xpol(k,t)+vnucl(j,t)          ! unnormed polymer volume fraction
                      !  enddo
                      !  if(ismonomer_chargeable(t)) then
                      !      jcharge=elem_charge(t)
                      !      k = indexconf(s,c)%elem(jcharge) 
                      !      rhopol_charge(k,t)=rhopol_charge(k,t)+1.0_dp   ! unnormed density of charge center
                      !  endif
                    else
                        ! pair density of phosphates 
                        k = indexconf(s,c)%elem(1)
                        ! k_ind = inverse_index_phos(k) 

                        do j=1,nneigh(s,c)

                            m = indexconfpair(s,c)%elem(j)

                            call  compute_fdisPP(fdisPP_loc, fdisP2Mg_loc, fdisP2Fe2_loc, fdisP2Fe3_loc, k , m)
                            call  compute_fdisPP(fdisPP_loc_swap, fdisP2Mg_loc_swap,& 
                                        fdisP2Fe2_loc_swap, fdisP2Fe3_loc_swap, m , k)    

                            ! % first part integral

                            sum_rhoqphos=0.0_dp
                            sum_xphos=0.0_dp 
                        
                            do JJ=1,7
                                do KK=1,7
                                    sum_rhoqphos = sum_rhoqphos+&
                                        (fdisPP_loc(JJ,KK)*qPP(JJ)+fdisPP_loc_swap(JJ,KK)*qPP(KK))/2.0_dp
                                    sum_xphos = sum_xphos   +&
                                        (fdisPP_loc(JJ,KK)*vPP(JJ)+fdisPP_loc_swap(JJ,KK)*vPP(KK))/2.0_dp
                                enddo
                            enddo
        
                            sum_xphos=sum_xphos+(fdisP2Mg_loc+fdisP2Mg_loc_swap)*vPP(Phos2Mg)/4.0_dp 
                            sum_xphos=sum_xphos+(fdisP2Fe2_loc+fdisP2Fe2_loc_swap)*vPP(Phos2Fe2)/4.0_dp 
                            sum_xphos=sum_xphos+(fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*vPP(Phos2Fe3)/4.0_dp 

                            ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 

                            sum_rhoqphos = sum_rhoqphos+((fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*qPP(Phos2Fe3))/4.0_dp
                           
                            ! division 4.0_dp  because symmetry and  qPP(Phos2Fe3)/2 is charge per phosphate of bridge

                            rhoqphos(k) = rhoqphos(k) + sum_rhoqphos /(2.0_dp*nneigh(s,c)) ! nneigh could be zero  hence with in loop 
                            xpol(k,ta) = xpol(k,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                           !  rhopol_charge(k,ta)= rhopol_charge(k,ta)+1.0_dp/(2.0_dp*nneigh(s,c)) ! not needed anymore
                    
                            ! second integral contributes to location m of rhoqpos and xphol  xpol  
                         
                            sum_rhoqphos=0.0_dp
                            sum_xphos=0.0_dp 
                        
                            ! contributes to location k of rhoqpos and xol
                               
                            do JJ=1,7
                                do KK=1,7   
                                    sum_rhoqphos = sum_rhoqphos+&
                                        (fdisPP_loc_swap(JJ,KK)*qPP(JJ)+fdisPP_loc(JJ,KK)*qPP(KK))/2.0_dp

                                    sum_xphos = sum_xphos   +&
                                        (fdisPP_loc_swap(JJ,KK)*vPP(JJ)+fdisPP_loc(JJ,KK)*vPP(KK))/2.0_dp
                                enddo
                            enddo
        
                            sum_xphos=sum_xphos+(fdisP2Mg_loc_swap +fdisP2Mg_loc)*vPP(Phos2Mg)/4.0_dp
                            sum_xphos=sum_xphos+(fdisP2Fe2_loc_swap +fdisP2Fe2_loc)*vPP(Phos2Fe2)/4.0_dp
                            sum_xphos=sum_xphos+(fdisP2Fe3_loc_swap +fdisP2Fe3_loc)*vPP(Phos2Fe3)/4.0_dp

                            ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 
                            
                            sum_rhoqphos = sum_rhoqphos+((fdisP2Fe3_loc_swap+fdisP2Fe3_loc)*qPP(Phos2Fe3))/4.0_dp

                            ! division 4.0_dp  because symmetry and  qPP(Phos2Fe3)/2 is charge per phosphate of bridge                    

                            rhoqphos(m) = rhoqphos(m) + sum_rhoqphos /(2.0_dp*nneigh(s,c)) ! nneigh could be zero  hence with in loop 
                            xpol(m,ta) = xpol(m,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                           ! rhopol_charge(m,ta)=rhopol_charge(m,ta)+1.0_dp/(2.0_dp*nneigh(s,c))

                        enddo 
         
                    endif

                enddo
            
            endif 
                
        enddo ! cuantas loop
        
            q = 1.0_dp 
        
            !  .. construction of fcn and volume fraction polymer 
            !  .. volume polymer segment per volume cell

            rhopol0=(1.0_dp/volcell)/q 

            do t=1, nsegtypes
                if(ismonomer_chargeable(t)) then 

                    if(t/=ta) then
                        if(type_of_charge(t)=="A") then ! acid   

                            do i=1,n
                               
                                !rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)                ! density nucleosome of type t  
                                rhoqpol(i) = rhoqpol(i) - gdisA(i,1,t)*rhopol_charge(i,t)*vsol   ! total charge density nucleosome in units of vsol 

                                ! volume fraction only consider Na and K ionpairing
                                deltaxpol = rhopol_charge(i,t)*(gdisA(i,3,t)*deltavpolstateNa+gdisA(i,4,t)&
                                    *deltavpolstateK)
                                !xpol(i,t) = rhopol0 * xpol(i,t) + deltaxpol                      ! scale xpol(i,t) and add delta xspol due to ionbinding
                                xpol(i,t) = xpol_ref(i,t) + deltaxpol  
    
                            enddo

                        else  ! base   

                            do i=1,n
                                
                               ! rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)                ! density nucleosome of type t chargeable 
                                rhoqpol(i) = rhoqpol(i) + gdisB(i,1,t)*rhopol_charge(i,t)*vsol   ! total charge density nucleosome in units of vsol 
                                
                                ! volume fraction only consider Cl ionpairing
                                deltaxpol = rhopol_charge(i,t)*gdisB(i,3,t)*deltavpolstateCl
                                ! xpol(i,t) = rhopol0 * xpol(i,t) + deltaxpol

                                xpol(i,t) = xpol_ref(i,t) + deltaxpol

                            enddo 
                            
                        endif     

                    else
                        ! t=tAA phosphate 
                        
                        do i=1,n

                            !rhopol_charge(i,ta) = rhopol0 * rhopol_charge(i,ta) 
                            rhoqphos(i) = rhopol0 * rhoqphos(i) 
                            rhoqpol(i) = rhoqpol(i) + rhoqphos(i)* vsol ! total  charge density in units of vsol 
                            xpol(i,ta) = rhopol0 * xpol(i,ta) 

                        enddo           
                            
                    endif    
                else  

                    ! volume fraction polymer of type t 
                    !do i=1,n
                    !    xpol(i,t)  = rhopol0 * xpol(i,t)   
                    !enddo

                endif 

                do i=1,n
                    xpol_tot(i) = xpol_tot(i)+xpol(i,t)  
                enddo

            enddo    

            do i=1,n

                f(i) = xpol_tot(i)+xsol(i)+xNa(i)+xCl(i)+xHplus(i)+xOHmin(i)+xFe2(i)+xCa(i)+xMg(i)+&
                    xK(i)+xFe3(i)+xO2(i)-1.0_dp
                rhoq(i) = rhoqpol(i)+zNa*xNa(i)/vNa +zCl*xCl(i)/vCl +xHplus(i)-xOHmin(i)+ &
                    zCa*xCa(i)/vCa +zMg*xMg(i)/vMg+zFe2*xFe2(i)/vFe2 +zFe3*xFe3(i)/vFe3+zK*xK(i)/vK ! total charge density in units of vsol  

            enddo
          
            ! .. end computation polymer density and charge density  

            ! .. electrostatics 

            call Poisson_Equation(f,psi,rhoq)

            norm=l2norm_f90(f)
            iter=iter+1
                        
            normvol = L2norm_f90(f(1:nsize))
            normPE  = L2norm_f90(f(nsize+1:2*nsize))
           
            print*,'iter=', iter ,'norm=',norm, "normvol=",normvol,"normPE=",normPE
                       
           !  if(DEBUG) call locate_xpol_lager_one(xpol_tot)
           ! print*,"vnucl(1,ta)=",vnucl(1,ta)," ta=",ta
           ! print*,"vPP(Phos)=",vPP(phos)
        

    end subroutine fcnnucl_Mg_expl_opt_version2



    ! nucleosome of AA and dna polymers
    ! with ion chargeable group being on one acid (tA) with counterion binding etc 
    ! distribute volume of neighboring cells
    ! further  optimization by running  not over the whole lattice but only  the conf locatation 

    subroutine fcnnucl_Mg_expl_opt_version3(x,f,nn)

        use globals, only    : nsize, nsegtypes, nseg, neq, neqint, local_conf, DEBUG
        use parameters, only : expmu 
        use parameters, only : vsol,vNa,vK,vCl,vFe2,vFe3,vCa,vMg,deltavAA,vnucl,vPP,vO2
        use parameters, only : zNa,zK,zCl,zFe2,zFe3,zCa,zMg,qPP,K0aAA,K0a,K0aion
        use parameters, only : ta,isVdW,iter
        use parameters, only : Phos,PhosH, PhosK, PhosNa, PhosMg, Phos2Mg, Phos2Fe2, Phos2Fe3
        use volume, only     : volcell, indexneighbor 
        use chains, only     : indexconf, type_of_monomer, logweightchain, nelem, ismonomer_chargeable
        use chains, only     : type_of_charge, elem_charge, indexconfpair, nneigh, maxneigh
        use chains, only     : energychainLJ, no_overlapchain
        use field, only      : xsol,xNa,xCl,xK,xHplus,xOHmin,xFe2,xFe3,xMg,xCa,xO2,rhopol,rhoqpol,rhoq
        use field, only      : psi,gdisA,gdisB,fdis,fdisA, rhopol_charge
        use field, only      : fdisPP_loc, fdisPP_loc_swap, fdisP2Mg_loc, fdisP2Mg_loc_swap, rhoqphos
        use field, only      : fdisP2Fe2_loc, fdisP2Fe2_loc_swap, fdisP2Fe3_loc, fdisP2Fe3_loc_swap
        use field, only      : q, lnproshift, xpol=>xpol_t, xpol_tot=>xpol, xpol_ref
        use vectornorm, only : L2norm, L2norm_sub, L2norm_f90
        use Poisson, only    : Poisson_Equation

        !  .. scalar arguments

        integer(8), intent(in) :: nn

        ! .. array arguments

        real(dp), intent(in) :: x(neq)
        real(dp), intent(out) :: f(neq)

        !  .. local variables
                                    
        integer  :: n,i,j,k,l,c,s,ln,t,jcharge,kr,m,mr,ii,ind         ! dummy indices
        integer  :: JJ, KK
        real(dp) :: norm, normvol,normPE
        real(dp) :: rhopol0 
        real(dp) :: xA(3),xB(2),sgxA,sgxB                            ! dissociation variables 
        real(dp) :: deltavpolstateCl, deltavpolstateNa, deltavpolstateK, deltaxpol
        real(dp) :: sum_rhoqphos, sum_xphos

        ! .. executable statements 

        deltavpolstateNa = vNa*vsol
        deltavpolstateK = vK*vsol   
        deltavpolstateCl = vCl*vsol

        n=nsize

        ! read out x 
        do i=1,n                     
            xsol(i) = x(i)        ! volume fraction solvent
            psi(i)  = x(i+n)      ! potential
        enddo  

        !  .. assign global and local polymer density 
        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) then
                do i=1,n
                    xpol(i,t)  = 0.0_dp 
                    rhopol(i,t) = 0.0_dp 
                enddo
            endif        
        enddo    
       
        do i=1,n                  ! init volume fractions
            xpol_tot(i) = 0.0_dp                                   ! volume fraction polymer/nucleosome
            rhoqpol(i)  = 0.0_dp                                   ! charge density polymer/nucleosome
            xNa(i)      = expmu%Na*(xsol(i)**vNa)*exp(-psi(i)*zNa) ! Na+ volume fraction
            xK(i)       = expmu%K* (xsol(i)**vK) *exp(-psi(i)*zK)  ! K+ volume fraction
            xCl(i)      = expmu%Cl*(xsol(i)**vCl)*exp(-psi(i)*zCl) ! Cl- volume fraction
            xHplus(i)   = expmu%Hplus*(xsol(i))  *exp(-psi(i))     ! H+  volume fraction
            xOHmin(i)   = expmu%OHmin*(xsol(i))  *exp(+psi(i))     ! OH- volume fraction
            xFe2(i)     = expmu%Fe2*(xsol(i)**vFe2)*exp(-psi(i)*zFe2) ! Fe++ volume fraction
            xFe3(i)     = expmu%Fe3*(xsol(i)**vFe3)*exp(-psi(i)*zFe3) ! Fe+++ volume fraction
            xCa(i)      = expmu%Ca*(xsol(i)**vCa)*exp(-psi(i)*zCa) ! Ca++ volume fraction
            xMg(i)      = expmu%Mg*(xsol(i)**vMg)*exp(-psi(i)*zMg) ! Mg++ volume fraction
            xO2(i)      = expmu%O2*(xsol(i)**vO2)                  ! O2 volume fraction
            rhoqphos(i) = 0.0_dp                                   ! charge density phosphate
        enddo

        c = local_conf

        ! .. computes fdis for the aminino acids 

        do s=1,nseg
            
            t = type_of_monomer(s)

            if(ismonomer_chargeable(t)) then
                if(t/=ta) then

                    j = elem_charge(t)        
                    i = indexconf(s,c)%elem(j) 
                
                    if(type_of_charge(t)=="A") then ! acid 

                        xA(1) = xHplus(i)/(K0a(t)*xsol(i))           ! AH/A!
                        xA(2) = (xNa(i)/vNa)/(K0aion(t,2))!*xsol(i)) ! ANa/A- :xsol(i)**deltav = xsol(i)**0= 1 
                        xA(3) = (xK(i)/vK)/(K0aion(t,3))!*xsol(i))   ! AK/A-
                        sgxA = 1.0_dp+xA(1)+xA(2)+xA(3)  
                        gdisA(i,1,t) = 1.0_dp/sgxA                    ! A^- 
                        gdisA(i,2,t) = gdisA(i,1,t)*xA(1)             ! AH 
                        gdisA(i,3,t) = gdisA(i,1,t)*xA(2)             ! ANa 
                        gdisA(i,4,t) = gdisA(i,1,t)*xA(3)             ! AK
                       
                        fdis(i,t) = gdisA(i,1,t) 
                     
                    else !  base
                        
                        xB(1) = (K0a(t)*xsol(i))/xHplus(i)            ! B/BH+
                        xB(2) = (xCl(i)/vCl)/(K0aion(t,2))!*xsol(i))  ! BHCl/BH+
                        sgxB =  1.0_dp+xB(1)+xB(2)  
                        gdisB(i,1,t) = 1.0_dp/sgxB                    ! BH^+
                        gdisB(i,2,t) = gdisB(i,1,t)*xB(1)             ! B
                        gdisB(i,3,t) = gdisB(i,1,t)*xB(2)             ! BHCl     
                    
                        fdis(i,t) = gdisB(i,2,t)  
                        
                    endif  
                        
                endif
        
            endif  

        enddo   
    
        !  .. computation polymer : nuclesome phoshate charge density fraction      
        !  .. and voluerm fraction

        do s=1,nseg

            t = type_of_monomer(s)
            
            if(t==ta) then ! phosphates 

                ! pair density of phosphates 
                k = indexconf(s,c)%elem(1)
                ! k_ind = inverse_index_phos(k) 

                do j=1,nneigh(s,c)

                    m = indexconfpair(s,c)%elem(j)

                    call  compute_fdisPP(fdisPP_loc, fdisP2Mg_loc, fdisP2Fe2_loc, fdisP2Fe3_loc, k , m)
                    call  compute_fdisPP(fdisPP_loc_swap, fdisP2Mg_loc_swap,& 
                                fdisP2Fe2_loc_swap, fdisP2Fe3_loc_swap, m , k)    

                    ! % first part integral

                    sum_rhoqphos=0.0_dp
                    sum_xphos=0.0_dp 
                
                    do JJ=1,7
                        do KK=1,7
                            sum_rhoqphos = sum_rhoqphos+&
                                (fdisPP_loc(JJ,KK)*qPP(JJ)+fdisPP_loc_swap(JJ,KK)*qPP(KK))/2.0_dp
                            sum_xphos = sum_xphos   +&
                                (fdisPP_loc(JJ,KK)*vPP(JJ)+fdisPP_loc_swap(JJ,KK)*vPP(KK))/2.0_dp
                        enddo
                    enddo

                    sum_xphos=sum_xphos+(fdisP2Mg_loc+fdisP2Mg_loc_swap)*vPP(Phos2Mg)/4.0_dp 
                    sum_xphos=sum_xphos+(fdisP2Fe2_loc+fdisP2Fe2_loc_swap)*vPP(Phos2Fe2)/4.0_dp 
                    sum_xphos=sum_xphos+(fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*vPP(Phos2Fe3)/4.0_dp 

                    ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 

                    sum_rhoqphos = sum_rhoqphos+((fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*qPP(Phos2Fe3))/4.0_dp
                    
                    ! division 4.0_dp  because symmetry and  qPP(Phos2Fe3)/2 is charge per phosphate of bridge

                    rhoqphos(k) = rhoqphos(k) + sum_rhoqphos /(2.0_dp*nneigh(s,c)) ! nneigh could be zero  hence with in loop 
                    xpol(k,ta) = xpol(k,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                    !  rhopol_charge(k,ta)= rhopol_charge(k,ta)+1.0_dp/(2.0_dp*nneigh(s,c)) ! not needed anymore
            
                    ! second integral contributes to location m of rhoqpos and xphol  xpol  
                    
                    sum_rhoqphos=0.0_dp
                    sum_xphos=0.0_dp 
                
                    ! contributes to location k of rhoqpos and xol
                        
                    do JJ=1,7
                        do KK=1,7   
                            sum_rhoqphos = sum_rhoqphos+&
                                (fdisPP_loc_swap(JJ,KK)*qPP(JJ)+fdisPP_loc(JJ,KK)*qPP(KK))/2.0_dp

                            sum_xphos = sum_xphos   +&
                                (fdisPP_loc_swap(JJ,KK)*vPP(JJ)+fdisPP_loc(JJ,KK)*vPP(KK))/2.0_dp
                        enddo
                    enddo

                    sum_xphos=sum_xphos+(fdisP2Mg_loc_swap +fdisP2Mg_loc)*vPP(Phos2Mg)/4.0_dp
                    sum_xphos=sum_xphos+(fdisP2Fe2_loc_swap +fdisP2Fe2_loc)*vPP(Phos2Fe2)/4.0_dp
                    sum_xphos=sum_xphos+(fdisP2Fe3_loc_swap +fdisP2Fe3_loc)*vPP(Phos2Fe3)/4.0_dp

                    ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 
                    
                    sum_rhoqphos = sum_rhoqphos+((fdisP2Fe3_loc_swap+fdisP2Fe3_loc)*qPP(Phos2Fe3))/4.0_dp

                    ! division 4.0_dp  because symmetry and  qPP(Phos2Fe3)/2 is charge per phosphate of bridge                    

                    rhoqphos(m) = rhoqphos(m) + sum_rhoqphos /(2.0_dp*nneigh(s,c)) ! nneigh could be zero  hence with in loop 
                    xpol(m,ta) = xpol(m,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                    ! rhopol_charge(m,ta)=rhopol_charge(m,ta)+1.0_dp/(2.0_dp*nneigh(s,c))

                enddo 
    
            endif

        enddo
    
        !  .. construction of fcn and volume fraction polymer 
        !  .. volume polymer segment per volume cell

        q = 1.0_dp 

        rhopol0=(1.0_dp/volcell)/q 

        do s=1,nseg

            t = type_of_monomer(s)

            if(ismonomer_chargeable(t)) then

                j = elem_charge(t)        
                i = indexconf(s,c)%elem(j)  ! location 
                
                if(t/=ta) then
                    if(type_of_charge(t)=="A") then ! acid   
                        
                        !rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)                ! density nucleosome of type t  
                        !rhoqpol(i) = rhoqpol(i) - gdisA(i,1,t)*rhopol_charge(i,t)*vsol   ! total charge density nucleosome in units of vsol 
                        rhoqpol(i) = rhoqpol(i) - gdisA(i,1,t)*vsol/volcell       


                        ! volume fraction only consider Na and K ionpairing
                        !deltaxpol = rhopol_charge(i,t)*(gdisA(i,3,t)*deltavpolstateNa+gdisA(i,4,t)&
                        !    *deltavpolstateK)
                        
                        deltaxpol = (gdisA(i,3,t)*deltavpolstateNa+gdisA(i,4,t) * deltavpolstateK)/volcell

                        !xpol(i,t) = rhopol0 * xpol(i,t) + deltaxpol                      ! scale xpol(i,t) and add delta xspol due to ionbinding
                        xpol(i,t) = xpol_ref(i,t) + deltaxpol  

                    
                    else  ! base   

                        ! rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)                ! density nucleosome of type t chargeable 
                        rhoqpol(i) = rhoqpol(i) + gdisB(i,1,t)*vsol/volcell                !       rhopol_charge(i,t)*vsol   ! total charge density nucleosome in units of vsol 
                        
                        ! volume fraction only consider Cl ionpairing
                        ! deltaxpol = rhopol_charge(i,t)*gdisB(i,3,t)*deltavpolstateCl
                        deltaxpol = gdisB(i,3,t)*deltavpolstateCl/volcell
                        
                        ! xpol(i,t) = rhopol0 * xpol(i,t) + deltaxpol
                        xpol(i,t) = xpol_ref(i,t) + deltaxpol
                        
                    end if     
                    
                end if    

            end if

        end do    

        do i=1,n
 
            rhoqphos(i) = rhopol0 * rhoqphos(i) 
            rhoqpol(i) = rhoqpol(i) + rhoqphos(i)* vsol ! total  charge density in units of vsol 
            xpol(i,ta) = rhopol0 * xpol(i,ta) 
            
            do t=1,nsegtypes ! this loop can be folded in previous evaulation fo xpol to futher opt
                xpol_tot(i) = xpol_tot(i)+xpol(i,t) 
            enddo

            f(i) = xpol_tot(i)+xsol(i)+xNa(i)+xCl(i)+xHplus(i)+xOHmin(i)+xFe2(i)+xCa(i)+xMg(i)+&
                xK(i)+xFe3(i)+xO2(i)-1.0_dp
            rhoq(i) = rhoqpol(i)+zNa*xNa(i)/vNa +zCl*xCl(i)/vCl +xHplus(i)-xOHmin(i)+ &
                zCa*xCa(i)/vCa +zMg*xMg(i)/vMg+zFe2*xFe2(i)/vFe2 +zFe3*xFe3(i)/vFe3+zK*xK(i)/vK ! total charge density in units of vsol  

        enddo
        
        ! .. end computation polymer density and charge density  

        ! .. electrostatics 

        call Poisson_Equation(f,psi,rhoq)

        norm=l2norm_f90(f)
        iter=iter+1
                    
        normvol = L2norm_f90(f(1:nsize))
        normPE  = L2norm_f90(f(nsize+1:2*nsize))
        
        print*,'iter=', iter ,'norm=',norm, "normvol=",normvol,"normPE=",normPE
                    
        !  if(DEBUG) call locate_xpol_lager_one(xpol_tot)
        ! print*,"vnucl(1,ta)=",vnucl(1,ta)," ta=",ta
        ! print*,"vPP(Phos)=",vPP(phos)
    

    end subroutine fcnnucl_Mg_expl_opt_version3

    ! Computes neutral volume fraction of nucleosome and chargeable number density which is unchanged
    ! this are valueas that need not be updated aka reference

    subroutine xnucl_ref()

        use globals, only    : nsize, nsegtypes, nseg, local_conf
        use parameters, only : vpol,vnucl,vPP, ta        
        use parameters, only : Phos,PhosH, PhosK, PhosNa, PhosMg, Phos2Mg, Phos2Fe2, Phos2Fe3
        use volume, only     : volcell
        use chains, only     : indexconf, type_of_monomer, nelem, ismonomer_chargeable
        use chains, only     : elem_charge, indexconfpair, nneigh, maxneigh
        use field, only      : rhopol_charge,  xpol=>xpol_t, xpol_ref
        use field, only      : fdisPP_loc, fdisPP_loc_swap, fdisP2Mg_loc, fdisP2Mg_loc_swap
        use field, only      : fdisP2Fe2_loc, fdisP2Fe2_loc_swap, fdisP2Fe3_loc, fdisP2Fe3_loc_swap
        
        !  .. local variables
                                                                            
        integer  :: n,i,j,k,s,c,t,jcharge,m    ! dummy indices
        integer  :: JJ, KK
        real(dp) :: rhopol0 
        real(dp) :: sum_rhoqphos,sum_xphos, sumrhophos
        integer  :: ier

        ! .. executable statements 

        n=nsize
       
        !  .. assign global and local polymer/nucleosome density 
        
        xpol  = 0.0_dp 
        rhopol_charge = 0.0_dp
       
        fdisPP_loc = 0.0_dp
        fdisPP_loc_swap = 0.0_dp
        fdisP2Mg_loc = 0.0_dp 
        fdisP2Mg_loc_swap = 0.0_dp 
        fdisP2Fe2_loc = 0.0_dp 
        fdisP2Fe2_loc_swap = 0.0_dp 
        fdisP2Fe3_loc = 0.0_dp 
        fdisP2Fe3_loc_swap = 0.0_dp 

        fdisPP_loc(PhosH,PhosH) = 1.0_dp
        fdisPP_loc_swap(PhosH,PhosH) = 1.0_dp

        do c=local_conf,local_conf                            ! loop over cuantas 
            do s=1,nseg
                t=type_of_monomer(s)
                if(t/=ta) then  ! not phosphates
                    do j=1,nelem(s)
                        k = indexconf(s,c)%elem(j) 
                        xpol(k,t) = xpol(k,t)+vnucl(j,t)          ! unnormed polymer volume fraction
                    enddo
                    if(ismonomer_chargeable(t)) then
                        jcharge = elem_charge(t)
                        k = indexconf(s,c)%elem(jcharge) 
                        rhopol_charge(k,t) = rhopol_charge(k,t)+1.0_dp   ! unnormed density of charge center
                    endif
                else
                    ! pair density of phosphates 
                    k = indexconf(s,c)%elem(1)
                    ! k_ind = inverse_index_phos(k) 

                    do j=1,nneigh(s,c)

                        m = indexconfpair(s,c)%elem(j)

                        !call  compute_fdisPP(fdisPP_loc, fdisP2Mg_loc, fdisP2Fe2_loc, fdisP2Fe3_loc, k , m)
                        !call  compute_fdisPP(fdisPP_loc_swap, fdisP2Mg_loc_swap,& 
                        !            fdisP2Fe2_loc_swap, fdisP2Fe3_loc_swap, m , k)    
                        ! make fdisPP such that fPH,PH state is 1          

                        ! % first part integral

                        sum_rhoqphos=0.0_dp
                        sum_xphos=0.0_dp 
                    
                        do JJ=1,7
                            do KK=1,7
                                sum_xphos = sum_xphos   +&
                                    (fdisPP_loc(JJ,KK)*vPP(JJ)+fdisPP_loc_swap(JJ,KK)*vPP(KK))/2.0_dp
                            enddo
                        enddo

                        sum_xphos=sum_xphos+(fdisP2Mg_loc+fdisP2Mg_loc_swap)*vPP(Phos2Mg)/4.0_dp 
                        sum_xphos=sum_xphos+(fdisP2Fe2_loc+fdisP2Fe2_loc_swap)*vPP(Phos2Fe2)/4.0_dp 
                        sum_xphos=sum_xphos+(fdisP2Fe3_loc+fdisP2Fe3_loc_swap)*vPP(Phos2Fe3)/4.0_dp 

                        ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 

                        
                        xpol(k,ta) = xpol(k,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                        rhopol_charge(k,ta) = rhopol_charge(k,ta)+1.0_dp/(2.0_dp*nneigh(s,c))
                
                        ! second integral contributes to location m of rhoqpos and xphol  xpol  
                        
                        sum_rhoqphos=0.0_dp
                        sum_xphos=0.0_dp 
                    
                        ! contributes to location k of xphos
                            
                        do JJ=1,7
                            do KK=1,7  

                                sum_xphos = sum_xphos   +&
                                    (fdisPP_loc_swap(JJ,KK)*vPP(JJ)+fdisPP_loc(JJ,KK)*vPP(KK))/2.0_dp
                            enddo
                        enddo

                        sum_xphos=sum_xphos+(fdisP2Mg_loc_swap +fdisP2Mg_loc)*vPP(Phos2Mg)/4.0_dp
                        sum_xphos=sum_xphos+(fdisP2Fe2_loc_swap +fdisP2Fe2_loc)*vPP(Phos2Fe2)/4.0_dp
                        sum_xphos=sum_xphos+(fdisP2Fe3_loc_swap +fdisP2Fe3_loc)*vPP(Phos2Fe3)/4.0_dp

                        ! division 4.0_dp  because symmetry and  vPP(Phos2Mg)/2 is volume change per phosphate 
                                            
                        xpol(m,ta) = xpol(m,ta) + sum_xphos /(2.0_dp*nneigh(s,c))

                        rhopol_charge(m,ta) = rhopol_charge(m,ta)+1.0_dp/(2.0_dp*nneigh(s,c))

                    enddo 
            
                endif

            enddo

        enddo        
    
        !  .. construction of volume polymer segment per volume cell
        !  .. output 

        if(.not. allocated(xpol_ref) ) then 
             allocate(xpol_ref(N,nsegtypes),stat=ier)
        endif 

        rhopol0=(1.0_dp/volcell) !/q 

        do t=1, nsegtypes
            do i=1,n
                rhopol_charge(i,t) = rhopol0 * rhopol_charge(i,t)     
                xpol(i,t) = rhopol0 * xpol(i,t)             
                xpol_ref(i,t) = xpol(i,t)  
                ! scale xpol(i,t) and DO NOT delta xspol due to ionbinding 
            enddo
        enddo

        xpol_ref(:,ta) = 0.0_dp ! make phosphate reference zero !!
                
        sumrhophos=sum(rhopol_charge(:,tA))*volcell 
        print*,"xnucl_ref: sumrhophos=",sumrhophos

    end subroutine xnucl_ref


    ! compute the average fraction of charged state of the phosphate pairs 

    subroutine compute_average_charge_PP_expl(avfdisP2Mg,avfdisP2Fe2,avfdisP2Fe3,avfdisPP)
       
        use globals, only    : nsize, nsegtypes, nseg, local_conf, DEBUG
        use parameters, only : vsol,vnucl
        use parameters, only : qPP,K0aAA,K0a,K0aion,Phos
        use parameters, only : ta,isVdW! isrhoselfconsistent 
        use volume, only     : nx, ny, nz
        use volume, only     : volcell, inverse_indexneighbor_phos, indexneighbor
        use chains, only     : indexconf, type_of_monomer, logweightchain, nelem, ismonomer_chargeable
        use chains, only     : type_of_charge, elem_charge, indexconfpair, nneigh, maxneigh
        use chains, only     : energychainLJ, no_overlapchain
        use field, only      : xsol, psi, fdis, rhopol_charge, fdisPP_loc, fdisPP_loc_swap 
        use field, only      : fdisP2Mg_loc, fdisP2Mg_loc_swap, fdisP2Fe2_loc, fdisP2Fe2_loc_swap
        use field, only      : fdisP2Fe3_loc, fdisP2Fe3_loc_swap
        use field, only      : q, lnproshift
        use myutils, only    : error_handler

        real(dp), intent(inout) :: avfdisP2Mg, avfdisP2Fe2, avfdisP2Fe3
        real(dp), intent(inout) :: avfdisPP(7,7)

        !     .. local variables
        
        real(dp) :: lnexppi(nsize,nsegtypes)                          ! auxilairy variable for computing P(\alpha) 
        real(dp) :: lnexppivw(nsize)
        real(dp) :: pro,lnpro
        integer  :: n,i,j,k,l,c,s,kr,m,mr,t,jcharge                ! dummy indices
        integer  :: k_ind, m_ind
        integer  :: JJ, KK
        real(dp) :: local_avfdisP2Mg,local_avfdisPP(7,7),local_avfdisP2Fe2,local_avfdisP2Fe3
        real(dp) :: sumrhopairs
        real(dp) :: K0aPP   ! Kdis of P2Mg pair temporarily define 
        integer  :: nsizepsi
        ! .. executable statements 

        ! .. communication between processors 

        K0aPP=K0aAA(6) ! P2Mg
        nsizepsi=nsize+2*Nx*Ny


        local_avfdisPP = 0.0_dp
        local_avfdisP2Mg = 0.0_dp    
        local_avfdisP2Fe2 = 0.0_dp 
        local_avfdisP2Fe3 = 0.0_dp 
        
        n=nsize

        do i=1,nsize
            lnexppivw(i)=log(xsol(i))/vsol
        enddo

        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) then
                if(t/=ta) then
                    if(type_of_charge(t)=="A") then  !  acid
                     
                        do i=1,n
                            lnexppi(i,t) = psi(i) -log(fdis(i,t))      ! auxilary variable palpha log(xsol)*(delta vpol+0) =0 
                        enddo

                    else !  base
                        do i=1,n
                            lnexppi(i,t) = -log(fdis(i,t))             ! auxilary variable palpha lo 
                        enddo
                    endif  
                                
                else
                    ! t=ta : phosphate
                    do i=1,n  
                        lnexppi(i,t) =  psi(i)!!   ! auxilary variable palpha
                    enddo

                endif
            else  
                lnexppi(:,t) = 0.0_dp
            endif   
        enddo   


        !  .. computation of probability 

        lnpro = 0.0_dp
              
        do c=local_conf,local_conf        ! loop over cuantas

            if( no_overlapchain(c)) then     
            
                lnpro=logweightchain(c) - energychainLJ(c)
               
                do s=1,nseg                       ! loop over segments 
                    t=type_of_monomer(s)
                    if(t/=ta) then 
                        do j=1,nelem(s)               ! loop over elements of segment 
                            k = indexconf(s,c)%elem(j)
                            lnpro = lnpro +lnexppivw(k)*vnucl(j,t)   ! excluded-volume contribution      
                        enddo
                        if(ismonomer_chargeable(t)) then
                            jcharge=elem_charge(t)
                            k = indexconf(s,c)%elem(jcharge) 
                            lnpro = lnpro + lnexppi(k,t)  ! electrostatic, VdW and chemical contribution
                        endif
                    else 
                        ! phosphates 
                        k = indexconf(s,c)%elem(1)

                        do jj=1,nneigh(s,c) ! loop neighbors 
                            m = indexconfpair(s,c)%elem(jj)

                            call compute_fdisPP(fdisPP_loc,fdisP2Mg_loc,fdisP2Fe2_loc,fdisP2Fe3_loc, k ,m)
     
                            lnpro =lnpro + (lnexppi(k,ta) + lnexppi(m,ta)+ (lnexppivw(k) + lnexppivw(m))*vnucl(1,ta) &
                                    -log(fdisPP_loc(Phos,Phos)))/(2.0_dp*nneigh(s,c))
                        enddo    
                    endif        
                enddo    

                pro = exp(lnpro-lnproshift)   
            
                do s=1,nseg
                    
                    t=type_of_monomer(s)

                    if(t==ta) then 
                                    
                        ! pair density of phosphates 
                        k = indexconf(s,c)%elem(1)
       
                        do j=1,nneigh(s,c)

                            m = indexconfpair(s,c)%elem(j)

                            call compute_fdisPP(fdisPP_loc,fdisP2Mg_loc,fdisP2Fe2_loc,fdisP2Fe3_loc, k ,m)
                            call compute_fdisPP(fdisPP_loc_swap,fdisP2Mg_loc_swap,&
                                        fdisP2Fe2_loc_swap, fdisP2Fe3_loc_swap,  m, k )

                            do JJ=1,7
                                do KK=1,7
                                    !local_avfdisPP(JJ,KK) = local_avfdisPP(JJ,KK)+&
                                    !    (fdisPP(k_ind,mr,JJ,KK)+fdisPP(m_ind,kr,JJ,KK))*pro/(2.0_dp*nneigh(s,c))

                                    local_avfdisPP(JJ,KK) = local_avfdisPP(JJ,KK)+&
                                        (fdisPP_loc(JJ,KK)+fdisPP_loc_swap(JJ,KK))*pro/(2.0_dp*nneigh(s,c))
                            
                                enddo
                            enddo
                            
                            local_avfdisP2Mg  = local_avfdisP2Mg  + fdisP2Mg_loc*pro/nneigh(s,c)
                            local_avfdisP2Fe2 = local_avfdisP2Fe2 + fdisP2Fe2_loc*pro/nneigh(s,c)
                            local_avfdisP2Fe3 = local_avfdisP2Fe3 + fdisP2Fe3_loc*pro/nneigh(s,c)
                    
                        enddo 
                    endif
                enddo
            endif    
        enddo
   
        avfdisP2Mg = local_avfdisP2Mg
        avfdisP2Fe2 = local_avfdisP2Fe2
        avfdisP2Fe3 = local_avfdisP2Fe3
        avfdisPP = local_avfdisPP

        ! .. construction of avfdisP2Mg and avfdisPP 
        ! .. normalized avfdisPP with number of average number pairs = integral of rhopol_charge(:,ta)
 
        sumrhopairs=sum(rhopol_charge(:,tA)) 
        sumrhopairs=sumrhopairs*volcell

        avfdisPP=avfdisPP/(sumrhopairs*q) ! also norm with q
        avfdisP2Mg=avfdisP2Mg/(sumrhopairs*q)
        avfdisP2Fe2=avfdisP2Fe2/(sumrhopairs*q)
        avfdisP2Fe3=avfdisP2Fe3/(sumrhopairs*q)

        print*,"sumphos=",sumrhopairs
            
    end subroutine compute_average_charge_PP_expl


    ! compute the average fraction of charged state of the phosphate pairs 

    subroutine compute_FEchem_react_PP_expl(FEchemPP)

        use globals, only    : nsize, nsegtypes, nseg, local_conf, DEBUG
        use parameters, only : vsol,vnucl
        use parameters, only : vPP,qPP,K0aAA,K0a,K0aion,Phos,Phos2Mg,Phos2Fe2,Phos2Fe3, ta 
        use volume, only     : nx, ny, nz
        use volume, only     : volcell, inverse_indexneighbor_phos, indexneighbor
        use chains, only     : indexconf, type_of_monomer, logweightchain, nelem, ismonomer_chargeable
        use chains, only     : type_of_charge, elem_charge, indexconfpair, nneigh, maxneigh
        use chains, only     : energychainLJ, no_overlapchain
        use field, only      : xsol,psi,fdis, rhopol_charge 
        use field, only      : fdisPP_loc, fdisPP_loc_swap, fdisP2Mg_loc, fdisP2Mg_loc_swap
        use field, only      : fdisP2Fe2_loc, fdisP2Fe2_loc_swap, fdisP2Fe3_loc, fdisP2Fe3_loc_swap
        use field, only      : q, lnproshift
        use myutils, only    : error_handler

        real(dp), intent(inout) :: FEchemPP

        !     .. local variables
        
        real(dp) :: lnexppi(nsize,nsegtypes)                          ! auxilairy variable for computing P(\alpha) 
        real(dp) :: lnexppivw(nsize)
        real(dp) :: pro,lnpro
        integer  :: n,i,j,k,l,c,s,kr,m,mr,t,jcharge                ! dummy indices
        integer  :: JJ, KK
        real(dp) :: local_FEchempair, FEchempair
        real(dp) :: K0aPP   ! Kdis of P2Mg pair temporarily define 
        integer  :: nsizepsi
        real(dp) :: betapi_k, betapi_m, psi_k, psi_m, lambda, sum_pi, sum_psi


        ! .. executable statements 

        ! .. communication between processors 

        K0aPP=K0aAA(6) ! P2Mg
        nsizepsi=nsize+2*Nx*Ny

        local_FEchempair =0.0_dp
        n=nsize

        do i=1,nsize
            lnexppivw(i)=log(xsol(i))/vsol
        enddo

        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) then
                if(t/=ta) then
                    if(type_of_charge(t)=="A") then  !  acid
                     
                        do i=1,n
                            lnexppi(i,t) = psi(i) -log(fdis(i,t))      ! auxilary variable palpha log(xsol)*(delta vpol+0) =0 
                        enddo

                    else !  base
                        do i=1,n
                            lnexppi(i,t) = -log(fdis(i,t))             ! auxilary variable palpha lo 
                        enddo
                    endif  
                                
                else
                    ! t=ta : phosphate
                    do i=1,n  
                        lnexppi(i,t) =  psi(i)!!   ! auxilary variable palpha
                    enddo

                endif
            else  
                lnexppi(:,t) = 0.0_dp
            endif   
        enddo   
           

        !  .. computation of probability 

        lnpro = 0.0_dp
              
        do c=local_conf,local_conf         ! loop over cuantas

            if(no_overlapchain(c)) then

                lnpro=logweightchain(c) - energychainLJ(c)
               
                do s=1,nseg                       ! loop over segments 
                    t=type_of_monomer(s)
                    if(t/=ta) then 
                        do j=1,nelem(s)               ! loop over elements of segment 
                            k = indexconf(s,c)%elem(j)
                            lnpro = lnpro +lnexppivw(k)*vnucl(j,t)   ! excluded-volume contribution      
                        enddo
                        if(ismonomer_chargeable(t)) then
                            jcharge=elem_charge(t)
                            k = indexconf(s,c)%elem(jcharge) 
                            lnpro = lnpro + lnexppi(k,t)  ! electrostatic, VdW and chemical contribution
                        endif
                    else 
                        ! phosphates 
                        k = indexconf(s,c)%elem(1)
      
                        do jj=1,nneigh(s,c) ! loop neighbors 
                            m = indexconfpair(s,c)%elem(jj)

                            call compute_fdisPP(fdisPP_loc,fdisP2Mg_loc,fdisP2Fe2_loc, fdisP2Fe3_loc, k, m)

                            lnpro =lnpro + (lnexppi(k,ta) + lnexppi(m,ta)+ (lnexppivw(k) + lnexppivw(m))*vnucl(1,ta) &
                                    -log(fdisPP_loc(Phos,Phos)))/(2.0_dp*nneigh(s,c))
                        enddo    
                    endif        
                enddo    

                pro = exp(lnpro-lnproshift)   
            
                do s=1,nseg
                    
                    t=type_of_monomer(s)

                    if(t==ta) then 
                                    
                        ! pair density of phosphates 
                        k = indexconf(s,c)%elem(1)
                        !k_ind = inverse_index_phos(k)


                        betapi_k=-log(xsol(k))/vsol
                        psi_k = psi(k)
       
                        do j=1,nneigh(s,c)

                            m = indexconfpair(s,c)%elem(j)

                            betapi_m= -log(xsol(m))/vsol
                            psi_m = psi(m)
                        
                            call compute_fdisPP(fdisPP_loc,fdisP2Mg_loc,fdisP2Fe2_loc, fdisP2Fe3_loc, k, m)

                             ! Lagrange multiplier lambd(r,r') 

                            lambda = -(betapi_k +betapi_m)*vPP(Phos) -(psi_k+psi_m)*qPP(Phos) &
                                -log(fdisPP_loc(Phos,Phos))

                            lambda = lambda*pro/nneigh(s,c)        

                            sum_pi  = 0.0_dp
                            sum_psi = 0.0_dp

                            do JJ=1,7
                                do KK=1,7
                                    sum_pi=sum_pi-(vPP(JJ)*betapi_k+vPP(KK)*betapi_m)*fdisPP_loc(JJ,KK)*pro/nneigh(s,c)
                                    sum_psi=sum_psi-(qPP(JJ)*psi_k+qPP(KK)*psi_m)*fdisPP_loc(JJ,KK)*pro/nneigh(s,c)
                                enddo
                            enddo
        
                            sum_pi=sum_pi-(vPP(Phos2Mg)/2.0_dp)*(betapi_k+betapi_m)*fdisP2Mg_loc*pro/nneigh(s,c)
                            sum_pi=sum_pi-(vPP(Phos2Fe2)/2.0_dp)*(betapi_k+betapi_m)*fdisP2Fe2_loc*pro/nneigh(s,c)
                            sum_pi=sum_pi-(vPP(Phos2Fe3)/2.0_dp)*(betapi_k+betapi_m)*fdisP2Fe3_loc*pro/nneigh(s,c)

                            ! division 2.0_dp  because  vPP(Phos2Mg)/2 is volume change per phosphate 

                            sum_psi=sum_psi-((((psi_k+psi_m)*qPP(Phos2Fe3))/(2.0_dp))*fdisP2Fe3_loc)*pro/nneigh(s,c)
                        ! division 2.0_dp  because  qPP(Phos2Fe3)/2 is charge  per phosphate 

                            local_FEchempair = local_FEchempair+(-lambda +sum_pi+sum_psi)/2.0_dp             
                        enddo 
                    endif
                enddo
            endif    
        enddo

       
        !  .. import results 

        FEchempair = local_FEchempair
           
        !  .. normalized FEchempair  with q 
       
        FEchempair = FEchempair/q 
        FEchemPP = FEchempair     
      
    end subroutine compute_FEchem_react_PP_expl

   

end module modfcnMgexpl_opt

   
