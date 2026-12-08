module myio_err

    implicit none

    ! list of  error return values

    integer, parameter ::  myio_err_systype   = 1
    integer, parameter ::  myio_err_runtype   = 2
    integer, parameter ::  myio_err_geometry  = 3
    integer, parameter ::  myio_err_method    = 4
    integer, parameter ::  myio_err_chaintype = 5
    integer, parameter ::  myio_err_domain    = 6
    integer, parameter ::  myio_err_inputfile = 7
    integer, parameter ::  myio_err_input     = 8
    integer, parameter ::  myio_err_bctype    = 9
    integer, parameter ::  myio_err_label     = 10
    integer, parameter ::  myio_err_VdWeps    = 11
    integer, parameter ::  myio_err_nsegtypes = 12
    integer, parameter ::  myio_err_chainmethod = 13
    integer, parameter ::  myio_err_chainsfile = 14
    integer, parameter ::  myio_err_energyfile = 15
    integer, parameter ::  myio_err_dielect   = 16
    integer, parameter ::  myio_err_graft     = 17
    integer, parameter ::  myio_err_index     = 18
    integer, parameter ::  myio_err_conf      = 19
    integer, parameter ::  myio_err_nseg      = 20
    integer, parameter ::  myio_err_inputlabel = 21
    integer, parameter ::  myio_err_readfile  = 22
    integer, parameter ::  myio_err_file_exist = 23
    integer, parameter ::  myio_err_equilat   = 24 
    integer, parameter ::  myio_err_GBtype    = 25
    integer, parameter ::  myio_err_GBCOMtype = 26 
    integer, parameter ::  myio_err_GBinputfile = 27
    integer, parameter ::  myio_err_GBinputlabel = 28 
    integer, parameter ::  myio_err_nnucl      = 29 
    integer, parameter ::  myio_err_nucl_elem_type  = 30 

end module     