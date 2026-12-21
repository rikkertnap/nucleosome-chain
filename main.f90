
! ---------------------------------------------------------------|
! Solves the SCMFT eqs for nucleosomes chains and                |
! weak  polyelectrolytes polymers                                |
! input/output: see myio.f90                                     |
! ---------------------------------------------------------------|


program main

    !  .. variable and constant declaractions
    
    use globals, only : neq, cuantas, nnucl, nseg, nsegAA, nsegtypes, nsegtypesAA, &
        local_conf, systype, runtype, bctype, use_optimized, neqint
    use volume, only : make_geometry, nx, ny, nz, nsurf, delta, &
        allocate_index_neighbors_phos, make_table_index_neighbors_phos
    use field, only : allocate_field, allocate_field_pairs, allocate_field_triplets, init_field, deallocate_field
    use parameters, only : dp, looplist, allocate_chain_parameters, init_chain_parameters, &
        init_constants, init_vars_input, init_vnucl_type, make_isrhoselfconsistent, set_size_neq, &
        avfdisP2Mg, avfdisP2Fe2, avfdisP2Fe3, avfdisPP, avfdisPPP, &
        cFeCl2, cFeCl3, cKCl, cMgCl2, cNaCl, chainmethod, chainperiod, chaintype, &
        deltaGd, dielect_env, dielectscale, fnorm, isAIGC, isAIGCPlus, isVdW, iter, &
        maxnchainsrotations, maxnchainsrotationsxy, pH, pKd, psiS, segcmfname, tol_conv, &
        VdWscale, vnucl, vpol, vsol, write_struct, write_sys_only, zpol
    use matrices, only : init_matrices
    use energy, only : FEconf, Econf, FEchempair, FEchemtriplet
    use conform_entropy, only : FEconf_entropy
    use chains, only : index_phos, inverse_index_phos, len_index_phos, maxneigh, distphoscutoff, &
        ismonomer_chargeable, elem_charge, type_of_charge, no_overlapchain, mapping_num_to_char, segcm, &
        allocate_chains
    use chaingenerator, only : make_charge_table, make_segcom, make_sequence_chain, &
        make_type_of_charge_table, set_mapping_num_to_char, set_properties_chain, &
        make_chains, write_chain_struct, find_phosphate_location, maximum_xnucl
    use VdW, only : make_VdWeps
    use listfcn, only : set_fcn
    use fcnpointer, only : fcnptr
    use initxvector, only : make_guess
    use surface, only : init_surface, init_surface_constpotential_rangepsi
    use myio, only : read_inputfile, write_chain_config, set_value_MgCl2, set_value_FeCl2, &
        set_value_FeCl3, set_value_KCl, set_value_NaCl, set_value_isVdW, &
        compute_vars_and_output, num_cMgCl2, num_cFeCl2, num_cFeCl3, num_cKCl, num_cNaCl, &
        cMgCl2_array, cFeCl2_array, cFeCl3_array, cKCl_array, cNaCl_array, maxlist_step
    use myutils, only : open_logfile, close_logfile, logUnit, print_to_log, error_handler, lenText
    use dielectric_const, only : set_dielect_fcn
    use modfcnMg, only : compute_average_charge_PP, compute_FEchem_react_PP
    use modfcnMgexpl, only : compute_average_charge_PP_expl, compute_FEchem_react_PP_expl
    use modfcnFeexpl, only : compute_average_charge_PPP_expl, compute_FEchem_react_PPP_expl, &
        init_var_compute_fdisPPP
    use modfcnMgexpl_opt, only : xnucl_ref
   

    implicit none

    real(dp),  dimension(:), allocatable :: x         ! iteration vector
    real(dp),  dimension(:), allocatable :: xguess    ! guess iteration vector
    real(dp),  dimension(:), allocatable :: xstored   ! stored iteration vector
    real(dp),  dimension(:), allocatable :: fvec

    integer :: t,i,c,num
    logical :: use_xstored
    logical :: isfirstguess
    logical :: issolution
    integer :: info
    character(len=lenText) :: text, istr
    character(len=20) :: fname
    type (looplist), pointer :: loop
    real(dp) :: loopbegin,  loopstepsizebegin
    real(dp), parameter :: loopeps = 1.0e-10_dp 
    real(dp), parameter :: listeps = 1.0e-7_dp   
    real(dp), dimension(:),  pointer :: list
    real(dp), pointer :: list_val
    real(dp) :: list_step
    integer  :: nlist_elem, maxlist_elem, nlist_step
    
    integer :: phoscutoff
    logical :: isVolfracLargerOne
    
    ! .. executable statements

    ! .. logfile
    
    fname='status.log'
    call open_logfile(logUnit,fname)

    
    text='program begins'
    call print_to_log(LogUnit,text)
    write(istr,'(A40)')VERSION
    text='program version     = '//trim(adjustl(istr))
    call print_to_log(LogUnit,text)
    print*,text

    ! .. init

    call read_inputfile(info)
    call error_handler(info,"read_inputfile")
    call init_constants()
    call make_geometry()                        ! generate volume elements lattice
    call allocate_chain_parameters()            !  
    call init_matrices()                        ! init matrices for MC chain generation
    call allocate_chains(cuantas,nnucl,nseg,nsegAA,nsegtypes,nsegtypesAA,maxnchainsrotations,maxnchainsrotationsxy)
    call init_chain_parameters()                                   ! reads pKa, pKaions zpol and vpol from file
    call make_sequence_chain(chainperiod,chaintype)                ! set isAmonomer, type_of_monomer and  type_of_monomer_char
    call make_charge_table(ismonomer_chargeable,zpol,nsegtypes)    ! set ismonomer_chargeable,
    call make_type_of_charge_table(type_of_charge,zpol,nsegtypes)  ! set type_of_charge
    call make_segcom(segcm,nnucl,segcmfname)
    call set_properties_chain(chainperiod,chaintype) 
    call set_mapping_num_to_char(mapping_num_to_char)
  
    ! .. init distributed volume  
    if(systype=="nucl_ionbin_sv".or.systype=="nucl_neutral_sv".or.systype=="nucl_ionbin_Mg".or. &
        systype=="nucl_ionbin_MgA".or.systype=="nucl_ionbin_Fe") then 
   
        text='parse: main: distributed volume'
        call print_to_log(LogUnit,text)
        print*,text

        call init_vnucl_type(info) ! ismonomer_chargeable etc needs to be set
        call error_handler(info,"init_vnucl_type")
    endif 
 
    call make_VdWeps(info) 
    call error_handler(info,"make_VdWeps")
    ! call set_value_isVdW_on_values(nsegtypes, VdWeps, isVdW) 
    call set_value_isVdW(systype,isVdW)
    write(istr,'(L2)')isVdW
    text='set: VdW interaction: isVdW = '//trim(adjustl(istr))
    call print_to_log(LogUnit,text) 
    print*,text
    print*,'set: isAIGCPlus = ',isAIGCPlus
    print*,'set: isAIGC     = ',isAIGC

 
    if(isAIGC .or. isAIGCPlus) then 

        elem_charge=0
        do t=1,nsegtypes
            if(ismonomer_chargeable(t)) elem_charge(t)= 1
        enddo
         
        print*,"set: charge map" 
        do t=1,size(elem_charge)
            print*,t,"elem_charge(",mapping_num_to_char(t),")=",elem_charge(t)," type of charge = ", type_of_charge(t)
        enddo
        ! .. only backbone      
        if(.not.isAIGCPlus) then 
            vnucl(1,:)=vpol*vsol
            print*,"set: vnucl"
            do i=1,size(vnucl,2)
                print*,"vnucl(1,",i,")=",vnucl(1,i)
            enddo
        endif    

    endif

    call make_chains(chainmethod,systype,isAIGC,isAIGCPlus)

    call allocate_field(nx,ny,nz,nsegtypes)
   
    if(systype=="nucl_ionbin_Mg") then ! auxiliary array index_phos
        call find_phosphate_location(index_phos,inverse_index_phos,len_index_phos) 
        call allocate_index_neighbors_phos(maxneigh,len_index_phos)
        print*,"mesg: warning: check meaning of phoscutoff!" 
        phoscutoff=int(distphoscutoff/delta)+2
        call make_table_index_neighbors_phos(phoscutoff,len_index_phos,index_phos) 
        call allocate_field_pairs(nx,ny,nz,maxneigh,7,len_index_phos) ! internal systype switch !
    endif

    if(systype=="nucl_ionbin_MgA") then 
        call allocate_field_pairs(nx,ny,nz,maxneigh,7,len_index_phos) ! internal systype switch !
    endif   
    
    if(systype=="nucl_ionbin_Fe") then 
        call allocate_field_pairs(nx,ny,nz,maxneigh,7,len_index_phos) ! internal systype switch !
        call allocate_field_triplets(11)
        call init_var_compute_fdisPPP
    endif   
    
    if(systype=="nonuclcp") then 
        no_overlapchain(1)=.true. ! otherwise loop does not start !!
    endif    
    
    call init_field()
    call init_surface(bctype,nsurf)
    call make_isrhoselfconsistent(info)
    call set_size_neq()             ! number of non-linear equation neq
    call set_fcn()
    call set_dielect_fcn(dielect_env)
    call write_chain_config()
    call write_chain_struct(write_struct,info) 
    if(write_struct) call error_handler(1,"stop after write_chains_struct")

    ! call test_index_histone(info)  

    ! .. computation starts

    allocate(xstored(neq))
    allocate(x(neq))
    allocate(xguess(neq))
    allocate(fvec(neq))
   

    ! .. loop over pH, or pKd etc  values

    if(runtype=="inputcspH".or.runtype=="inputMgpH".or.runtype=="inputcsKClpH"&
        .or.runtype=="inputFe2pH".or.runtype=="inputFe3pH") then 
        loop => pH
    else if (runtype=="rangepKd") then
        loop => pKd   
    else if (runtype=="rangedeltaGd") then
        loop => deltaGd  
    else if(runtype=="rangeVdWeps") then 
        loop => VdWscale    
    else if(runtype=="rangedielect") then 
        loop => dielectscale   
    else if(runtype=="rangepsiL".or.runtype=="rangepsiR".or.runtype=="rangepsiLR") then 
        loop => psiS  
    else
        nullify(loop) ! make explicit that no association is made
    endif  

    ! .. select variable with which list_array to associate

    if (runtype=="inputMgpH".or.&
        runtype=="rangepKd".or.runtype=="rangeVdWeps".or.runtype=="rangedeltaGd") then
        call set_value_MgCl2(runtype,info)
        call error_handler(info,"set_value_MgCl2")

        num = num_cMgCl2
        list => cMgCl2_array
        list_val => cMgCl2

    else if(runtype=="inputFe2pH") then
        call set_value_FeCl2(runtype,info)
        call error_handler(info,"set_value_FeCl2")

        num = num_cFeCl2
        list => cFeCl2_array
        list_val => cFeCl2

    else if(runtype=="inputFe3pH".or.runtype=="rangepsiL".or.runtype=="rangepsiR".or.runtype=="rangepsiLR") then
        call set_value_FeCl3(runtype,info)
        call error_handler(info,"set_value_FeCl3")

        num = num_cFeCl3
        list => cFeCl3_array
        list_val => cFeCl3

    else if(runtype=="inputcsKClpH") then
        call set_value_KCl(runtype,info)
        call error_handler(info,"set_value_KCl")
        
        num = num_cKCl
        list => cKCl_array
        list_val => cKCl

    else 

        call set_value_NaCl(runtype,info)
        call error_handler(info,"set_value_NaCl")
        num = num_cNaCl
        list => cNaCl_array
        list_val => cNaCl ! pointer points to target  cNaCl

    endif

    ! call error_handler(1,"stop")

    print*,"set: write_sys_only = ", write_sys_only  
    print*,"parse: solver starts"

    do c=1,cuantas

        local_conf=c
        print*,"main: local_conf = ",local_conf,"no_overlapchain = ",no_overlapchain(c)
        
        call maximum_xnucl(local_conf,isVolfracLargerOne)
        print*,"main: local_conf = ",local_conf,"isVolfracLargerOne = ",isVolfracLargerOne
       
        if(no_overlapchain(c)) then 
          
            isfirstguess = .true.
            use_xstored = .false.       ! with both flags set false make_guess will set xguess equal to x
            iter = 0                    ! iteration counter

            if(loop%stepsize>0) then
                loop%val = loop%min
            else
                loop%val = loop%max
            endif
            
            call set_fcn()
             
            loopstepsizebegin = loop%stepsize
            list_val = list(1)                ! get value from array
            nlist_elem = 1
            maxlist_elem = num
            nlist_step = 0
            maxlist_step = 99

            do while (nlist_elem<=maxlist_elem .and. nlist_step<=maxlist_step )   ! loop over list items

                iter = 0                        ! iteration counter 
                loop%stepsize=loopstepsizebegin ! reset of loopstep size 
                                      
                if(loop%stepsize>0) then        ! sign loops%stepsize determines direction loop
                    loop%val=loop%min
                    loopbegin=loop%min 
                else
                    loop%val=loop%max
                    loopbegin=loop%max
                endif 

                do while (loop%min<=loop%val.and.loop%val<=loop%max.and.&
                        (abs(loop%stepsize)>=loop%delta))

                    isfirstguess=(loop%val==loopbegin) 

                    call init_vars_input()  ! sets chem potential 
                    call init_surface_constpotential_rangepsi

                   ! if(systype=="nucl_ionbin_Fe") call test_compute_fdisPPP
                    if(use_optimized ) call xnucl_ref() 
                    
                    call make_guess(x, xguess, isfirstguess,use_xstored,xstored)

                    call solver(x, xguess, tol_conv, fnorm, isSolution)
                    ! isSolution=.true.
                    call fcnptr(x, fvec, neq)
                
                    call FEconf_entropy(FEconf,Econf) ! parallel computation of conf FEconf_entropy
                
                    if(systype=="nucl_ionbin_Mg") then  
                        call compute_average_charge_PP(avfdisP2Mg,avfdisp2fe2,avfdisPP)
                        call compute_FEchem_react_PP(FEchempair)
                    endif 
                   
                    if(systype=="nucl_ionbin_MgA") then
                        call compute_average_charge_PP_expl(avfdisP2Mg,avfdisP2Fe2,avfdisP2Fe3,avfdisPP)
                        call compute_FEchem_react_PP_expl(FEchempair)
                    endif          

                    if(systype=="nucl_ionbin_Fe") then
                        call compute_average_charge_PPP_expl(avfdisP2Mg,avfdisP2Fe2,avfdisP2Fe3,avfdisPP,avfdisPPP)
                        call compute_FEchem_react_PPP_expl(FEchempair,FEchemtriplet)
                    endif          
                
                    if(isSolution) then
                        call compute_vars_and_output()
                        if(isfirstguess) then
                           do i=1,neqint
                              xstored(i)=x(i)
                           enddo
                           use_xstored=.false.
                        endif
                    
                        isfirstguess =.false.
                        loop%val=loop%val+loop%stepsize
                    
                    else if(abs(loop%val-loopbegin)>loopeps) then ! no solution and not first loop value

                        text="no solution: backstep" 
                        call print_to_log(LogUnit,text)
                        loop%stepsize=loop%stepsize/2.0d0   ! decrease increment
                        loop%val=loop%val-loop%stepsize     ! step back
                        
                        do i=1,neqint
                            x(i)=xguess(i)
                        enddo
                
                    else 
                        ! break while loop over loop%val by making loop%stepsize smaller loop%delta
                        loop%stepsize = loop%delta/2.0_dp 
                    endif
                    

                    iter  = 0              ! reset of iteration counter

                enddo ! end while loop
                
                if(isSolution.or.(abs(loop%val-loopbegin)>loopeps) )then 
                    if(abs(list_val-list(nlist_elem))<listeps) then 
                        if(nlist_elem<maxlist_elem) then ! prevents list exceed upper bond
                            list_step = list(nlist_elem+1) - list(nlist_elem)
                        endif    
                        nlist_step = nlist_step + 1
                        nlist_elem = nlist_elem + 1 ! advance element in input list values 
                    else  
                        if(nlist_elem<maxlist_elem) then ! prevents list exceed upper bond
                            list_step = list(nlist_elem) - list_val
                        endif
                        nlist_step = nlist_step + 1
                    endif        
                    list_val = list_val+list_step                
                else 
                    if(nlist_elem>1) then     ! not first element list
                        list_step = list_step/2.0_dp      
                        nlist_step = nlist_step +1
                        list_val = list_val-list_step  
                    else if(nlist_elem==1) then 
                        nlist_step = maxlist_step+1       ! break out while over list
                        text="no solution first call of double while loop"
                        call print_to_log(LogUnit,text)
                        print*,text
                    endif   
                endif       

                
                use_xstored=.true.

            enddo ! loop list item
        endif     
    enddo ! loop cuantas

    deallocate(x)
    deallocate(xguess)
    deallocate(fvec)
    deallocate(xstored)
      
    call deallocate_field()

    text="program end"

    call print_to_log(LogUnit,text)
    call close_logfile(LogUnit)

end program main
