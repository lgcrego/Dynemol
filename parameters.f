MODULE parameters_m 

use EH_parms_module

contains
!
!
!=============================
 subroutine Define_Environment
!=============================
implicit none

! local variables ...
character (len=7) :: argument
logical           :: dynamic

! local parameter ...
logical, parameter :: T_ = .true. , F_ = .false. 

!--------------------------------------------------------------------
!  hereafter only CHECKLIST and  WARNINGS !!!

select case( DRIVER )

    case( "q_dynamics" , "slice_Cheb" , "slice_AO" )
        
        dynamic = T_ 
        NetCharge = T_

    case( "avrg_confgs" , "Genetic_Alg" , "diagnostic" )

        dynamic = ( F_ .OR. Survival )
        NetCharge = F_

        If( Top_Selection > Pop_size ) stop ">> Top_Selection > Pop_size; execution aborted"

    case( "MM_Dynamics" )

        QMMM = F_
        dynamic = T_                                                                                                                                                                                            
        NetCharge = F_
        nuclear_matter = "MDynamics"
        
    case default
        Print*, " >>> Check your driver options <<< :" , driver
        stop

end select

static = .not. dynamic

! verbose is T_ only if ...
verbose = merge( T_ , F_ , (DRIVER /= "Genetic_Alg") .AND. (DRIVER /= "slice_AO") .AND. (DRIVER /= "slice_Cheb") .AND. (DRIVER /= "avrg_confgs") )



If ( DRIVER(1:5)=="slice" .AND. nuclear_matter=="extended_sys" .AND. file_type=="structure" ) then
    Print*," >>> halting: " 
    Print*,"     for fixed nuclei use DRIVER = q_dynamics; " 
    Print*,"     for slice use either file_type=trajectory or nuclear_matter=MDynamics <<<" 
    stop
End If    

If ( QMMM == T_ .AND. HFP_Forces == F_ ) then
    stop ">>> conflict between QMMM and HFP_Forces; execution halted, check parameters.f <<<"
elseif ( QMMM == F_ .AND. HFP_Forces == T_ .AND. driver /= "diagnostic" ) then
    CALL warning("MUST turn off HFP_Forces; execution halted, check parameters.f")
    stop 
end if

If ( driver == "slice_Cheb" .AND. electron_state*hole_state == 0 )  &
stop ">>> execution halted: driver=[slice_Cheb] only propagates ElHl pairs; for individual wvpckts use other drivers <<<"

!-------------------------------------------------------------
! get command line argument to preview input data, then stop  ...
CALL GET_COMMAND_ARGUMENT( 1 , argument )
preview = F_
if( COMMAND_ARGUMENT_COUNT() /= 0 ) then
    select case ( argument )

        case( "preview" )
        preview = .true.

        case( "resume" )
        resume = .true.

    end select
end if
!--------------------------------------------------------------

include 'formats.h'

end subroutine Define_Environment
!
!
!
end module parameters_m
