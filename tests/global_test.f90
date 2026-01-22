module global_test
implicit none
private
    public::run_all_tests

    abstract interface     
        subroutine test_type()
        endsubroutine test_type
    endinterface
    contains
    
    subroutine run_all_tests()
    use main_test
    implicit none
        call declare_module_tests_execution("main_test")
        call run_test("main_program_is", main_program_is)
    endsubroutine run_all_tests
    
    subroutine declare_module_tests_execution(module_name)
    implicit none
        character(len=*),intent(in)::module_name
        
        print*,"!!!!!!!!!!!!!!!!!!MODULE ",module_name,"!!!!!!!!!!!!!!!!!!"
    endsubroutine declare_module_tests_execution
    
    subroutine run_test(test_name,test)
    implicit none
        character(len=*),intent(in)::test_name
        procedure(test_type)::test
        
        call test()
        print*,"success ",test_name
    endsubroutine run_test
endmodule global_test
