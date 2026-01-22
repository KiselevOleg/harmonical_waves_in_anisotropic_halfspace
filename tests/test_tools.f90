module test_tools
implicit none
private
    public::assert
    
    contains
    
    subroutine assert(test_name,text_error,status)
    implicit none
        character(len=*),intent(in)::test_name
        character(len=*),intent(in)::text_error
        logical(1),intent(in)::status
        
        if(status) return
        
        block
            character(len=1024) message
            write(message,*),"failed test ",test_name,":",text_error
            print*,message
            
            pause "print Enter to continue..."
            error stop
        endblock
    endsubroutine assert
endmodule test_tools
