module simple_dict_mod

    implicit none

    type :: kv_pair       ! kv=keyvalue 
        character(len=:), allocatable :: key
        integer :: val
    end type kv_pair

    type :: dictionary
        type(kv_pair), allocatable :: items(:)
    contains
        procedure :: set => dict_set
        procedure :: get => dict_get
        procedure :: print_values => dict_print_values
        procedure :: invert => dict_invert
        procedure :: is_invertible => dict_is_invertible
         procedure :: size => dict_size
    end type dictionary

contains

    subroutine dict_set(this, key, val)
        class(dictionary), intent(inout) :: this
        character(len=*), intent(in) :: key
        integer, intent(in) :: val

        type(kv_pair), allocatable :: temp(:)
        integer :: i, n

        if (.not. allocated(this%items)) then
            allocate(this%items(1))
            this%items(1) = kv_pair(key, val)
            return
        end if

        ! Update if key already exists
        n = size(this%items)
        do i = 1, n
            if (this%items(i)%key == key) then
                this%items(i)%val = val
                return
            end if
        end do

        ! Otherwise, resize and append
        allocate(temp(n + 1))
        temp(1:n) = this%items
        temp(n + 1) = kv_pair(key, val)
        call move_alloc(temp, this%items)

    end subroutine dict_set

    function dict_get(this, key, found) result(val)
        class(dictionary), intent(in) :: this
        character(len=*), intent(in) :: key
        logical, intent(out), optional :: found
        integer :: val, i

        val = 0
        if (present(found)) found = .false.
        if (.not. allocated(this%items)) return

        do i = 1, size(this%items)
            if (this%items(i)%key == key) then
                val = this%items(i)%val
                if (present(found)) found = .true.
                return
            end if
        end do

    end function dict_get

    subroutine dict_print_values(this)
        class(dictionary), intent(in) :: this
        integer :: i

        if (.not. allocated(this%items)) return

        do i = 1, size(this%items)
            print *, this%items(i)%key, this%items(i)%val
        end do
    end subroutine dict_print_values

    ! Invert a dictionairy
    ! The array is indexed by the dictionary values. 
    ! Unassigned indices are blank; if multiple keys share a value, 
    ! the last one wins. Keys longer than three characters will be truncated.

    subroutine dict_invert(this, mapping_num_to_char)
        class(dictionary), intent(in) :: this
        character(len=3), allocatable, intent(out) :: mapping_num_to_char(:)
        integer :: i, max_value

        if (.not. allocated(this%items)) then
            allocate(mapping_num_to_char(0))
            return
        end if

        max_value = 0
        do i = 1, size(this%items)
            if (this%items(i)%val > max_value) max_value = this%items(i)%val
        end do

        allocate(mapping_num_to_char(max_value))
        mapping_num_to_char = ''

        do i = 1, size(this%items)
            if (this%items(i)%val >= 1) then
                mapping_num_to_char(this%items(i)%val) = this%items(i)%key
            end if
        end do
    end subroutine dict_invert

    ! Checks that values are unique and exactly 1 through the number of entries.

    logical function dict_is_invertible(this) result(is_valid)
        class(dictionary), intent(in) :: this
        logical, allocatable :: seen(:)
        integer :: i, value, n

        is_valid = .false.
        if (.not. allocated(this%items)) then
            is_valid = .true.
            return
        end if

        n = size(this%items)
        allocate(seen(n))
        seen = .false.

        do i = 1, n
            value = this%items(i)%val
            if (value < 1 .or. value > n) return
            if (seen(value)) return
            seen(value) = .true.
        end do

        is_valid = .true.
    end function dict_is_invertible

    subroutine make_invert_type_map(type_map, mapping_num_to_char)
        
        type(dictionary), intent(in) :: type_map
        character(len=3), intent(inout), dimension(:), allocatable :: mapping_num_to_char

        if (.not. type_map%is_invertible()) then  
            print*,"warning type_map is not excately invertible"
        end if         
    
        call type_map%invert(mapping_num_to_char)

    end subroutine make_invert_type_map    
     

    integer function dict_size(this)
        class(dictionary), intent(in) :: this

        if (allocated(this%items)) then
            dict_size = size(this%items)
        else
            dict_size = 0
        endif

    end function dict_size

end module simple_dict_mod


module aa_table
 
    use  simple_dict_mod, only : dictionary

    implicit none

    character(len=3)    :: A_seq(1)
    character(len=3)    :: C_seq(1)
    character(len=3)    :: G_seq(1)
    character(len=3)    :: P_seq(1)
    character(len=3)    :: T_seq(1)
    character(len=3)    :: S_seq(1)
    character(len=3)    :: ALA_seq(6)
    character(len=3)    :: ASP_seq(9)
    character(len=3)    :: ASN_seq(9)
    character(len=3)    :: ARG_seq(12)
    character(len=3)    :: CYS_seq(7)
    character(len=3)    :: GLN_seq(10)
    character(len=3)    :: GLU_seq(10)
    character(len=3)    :: GLY_seq(5)
    character(len=3)    :: HIS_seq(11)
    character(len=3)    :: ILE_seq(9)
    character(len=3)    :: LEU_seq(9)
    character(len=3)    :: LYS_seq(10)
    character(len=3)    :: MET_seq(9)
    character(len=3)    :: PHE_seq(12)
    character(len=3)    :: PRO_seq(8)
    character(len=3)    :: THR_seq(8)
    character(len=3)    :: TYR_seq(13)
    character(len=3)    :: SER_seq(7)
    character(len=3)    :: VAL_seq(8)
    character(len=3)    :: ALY_seq(12)

    type(dictionary)  :: type_map
    character(len=3), allocatable :: aa_elem_type(:,:)
    character(len=3), allocatable :: mapping_num_to_char(:)

contains 

    subroutine init_type_map(type_map)

        use simple_dict_mod, only : dictionary

        type(dictionary), intent(inout) :: type_map

        call type_map%set("A", 1)
        call type_map%set("ALA", 2)
        call type_map%set("ARG", 3)  
        call type_map%set("ASN", 4)
        call type_map%set("ASP", 5)
        call type_map%set("C", 6)
        call type_map%set("CYS", 7)
        call type_map%set("G", 8)
        call type_map%set("GLN", 9) 
        call type_map%set("GLU", 10)
        call type_map%set("GLY", 11)
        call type_map%set("HIS", 12)
        call type_map%set("ILE", 13)
        call type_map%set("LEU", 14)
        call type_map%set("LYS", 15)
        call type_map%set("MET", 16)
        call type_map%set("P", 17)
        call type_map%set("PHE", 18)
        call type_map%set("PRO", 19) 
        call type_map%set("S", 20)
        call type_map%set("SER", 21)
        call type_map%set("T", 22)
        call type_map%set("THR", 23)
        call type_map%set("TYR", 24) 
        call type_map%set("VAL", 25)
        call type_map%set("ALY",26)

    end subroutine init_type_map

    subroutine make_AA_seq

        A_seq = (/"A  "/)  
        C_seq = (/"C  "/) 
        G_seq = (/"G  "/) 
        P_seq = (/"P  "/) 
        T_seq = (/"T  "/)   
        S_seq = (/"S  "/)   
        ALA_seq = (/"CA ","N  ","C  ","O  ","CB ","OXT"/)
        ARG_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","NE ","CZ ","NH1","NH2","OXT"/)
        ASP_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","OD1","OD2","OXT"/)
        ASN_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","OD1","ND2","OXT"/)
        CYS_seq = (/"CA ","N  ","C  ","O  ","CB ","SG ","OXT"/)
        GLN_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","OE1","NE2","OXT"/)
        GLU_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","OE1","OE2","OXT"/)
        GLY_seq = (/"CA ","N  ","C  ","O  ","OXT"/)
        HIS_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","ND1","CD2","CE1","NE2","OXT"/)
        ILE_seq = (/"CA ","N  ","C  ","O  ","CB ","CG1","CG2","CD1","OXT"/)
        LEU_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD1","CD2","OXT"/)
        LYS_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","CE ","NZ ","OXT"/)
        MET_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","SD ","CE ","OXT"/)
        PHE_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD1","CD2","CE1","CE2","CZ ","OXT"/)
        PRO_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","OXT"/)
        THR_seq = (/"CA ","N  ","C  ","O  ","CB ","OG1","CG2","OXT"/)
        TYR_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD1","CD2","CE1","CE2","CZ ","OH ","OXT"/)
        SER_seq = (/"CA ","N  ","C  ","O  ","CB ","OG ","OXT"/)
        VAL_seq = (/"CA ","N  ","C  ","O  ","CB ","CG1","CG2","OXT"/)
        ALY_seq = (/"CA ","N  ","C  ","O  ","CB ","CG ","CD ","CE ","NZ ","CH ", "OH ","CH3"/)

    end subroutine make_AA_seq

    subroutine init_aa_elem_type (type_map, aa_elem_type)

        use  simple_dict_mod

        type(dictionary), intent(in) :: type_map
        character(len=3), intent(inout), allocatable :: aa_elem_type(:,:)

        aa_elem_type="  "

        call make_AA_seq

        aa_elem_type(1:size(A_seq),type_map%get("A")) = A_seq
        aa_elem_type(1:size(C_seq),type_map%get("C")) = C_seq
        aa_elem_type(1:size(G_seq),type_map%get("G")) = G_seq
        aa_elem_type(1:size(P_seq),type_map%get("P")) = P_seq
        aa_elem_type(1:size(T_seq),type_map%get("T")) = T_seq
        aa_elem_type(1:size(S_seq),type_map%get("S")) = S_seq
        aa_elem_type(1:size(ALA_seq),type_map%get("ALA")) = ALA_seq
        aa_elem_type(1:size(ASP_seq),type_map%get("ASP")) = ASP_seq
        aa_elem_type(1:size(ASN_seq),type_map%get("ASN")) = ASN_seq
        aa_elem_type(1:size(ARG_seq),type_map%get("ARG")) = ARG_seq
        aa_elem_type(1:size(CYS_seq),type_map%get("CYS")) = CYS_seq
        aa_elem_type(1:size(GLN_seq),type_map%get("GLN")) = GLN_seq
        aa_elem_type(1:size(GLU_seq),type_map%get("GLU")) = GLU_seq
        aa_elem_type(1:size(GLY_seq),type_map%get("GLY")) = GLY_seq
        aa_elem_type(1:size(HIS_seq),type_map%get("HIS")) = HIS_seq
        aa_elem_type(1:size(ILE_seq),type_map%get("ILE")) = ILE_seq
        aa_elem_type(1:size(LEU_seq),type_map%get("LEU")) = LEU_seq
        aa_elem_type(1:size(LYS_seq),type_map%get("LYS")) = LYS_seq
        aa_elem_type(1:size(MET_seq),type_map%get("MET")) = MET_seq
        aa_elem_type(1:size(PHE_seq),type_map%get("PHE")) = PHE_seq
        aa_elem_type(1:size(PRO_seq),type_map%get("PRO")) = PRO_seq
        aa_elem_type(1:size(THR_seq),type_map%get("THR")) = THR_seq
        aa_elem_type(1:size(TYR_seq),type_map%get("TYR")) = TYR_seq
        aa_elem_type(1:size(SER_seq),type_map%get("SER")) = SER_seq
        aa_elem_type(1:size(VAL_seq),type_map%get("VAL")) = VAL_seq
    !    aa_elem_type(1:size(ALY_seq),type_map%get("ALY")) = ALY_seq

    end subroutine init_aa_elem_type

end module aa_table    