module main_test
implicit none
    character(len=*),parameter,private::module_name="main_test"
    contains
    
    subroutine main_program_is()
    use test_tools,only:assert
    implicit none
        call assert(module_name,"a program does not work",.true.)
    endsubroutine main_program_is
endmodule main_test
