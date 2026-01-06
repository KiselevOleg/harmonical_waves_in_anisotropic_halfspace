!A module for generate polinome based splines (global splines that gearantee equality of the spline with the start points)
!for given points (x(i),f(i)) that represent real onedimension function points
!dimension of the splines can be setted by any nutural value number (from 1)
!
!delta_i=x(i)-x(i-1) can be defferent for each i
!
!generated splines are natural that means that
!s^{(m-1)}(x(1))=s^{(m-1)}(x(N))=0 where m is dimension of spline polinomes and s is the spline)
!
!
!
!
!
!
!usage example
!        use polinome_spline,only:spline_constructor=>constructor,spline_destructor=>destructor,&
!             spline_get_value=>get_value,&
!             spline_get_polinome_dimension=>get_polinome_dimension,&
!             spline_get_N=>get_N,spline_get_x=>get_x,spline_get_f=>get_f,&
!             polinome_spline_obj
!        
!        integer(4),parameter::N=5
!        real(8) xi(N),fi(N)
!        
!        real(8) x
!        type(polinome_spline_obj) spline
!        
!        xi(1)=-1d0; xi(2)=2d0; xi(3)=4d0; xi(4)=5.5d0; xi(5)=6d0
!        fi(1)=0d0; fi(2)=1d0; fi(3)=2d0; fi(4)=-1d0; fi(5)=0.5d0
!        
!        x=1d0
!        
!        !spline=spline_constructor(N=N,x=xi,f=fi,polinome_dimension_=3)
!        spline=spline_constructor(N=N,x=xi,f=fi)
!        
!        print*,spline_get_value(spline,x)
!        
!        call spline_destructor(spline)
!
module polinome_spline
implicit none
    public::constructor,destructor
    public::get_value
    public::get_N,get_x,get_f,get_polinome_dimension
    
    type,public::polinome_spline_obj
        integer(4),private::N
        real(8),allocatable,private::x(:)!X(N)
        real(8),allocatable,private::f(:)!f(N)
        integer(4),private::polinome_dimension
        real(8),allocatable,private::anm(:,:)!anm(N-1,0:polinome_dimension)
    endtype polinome_spline_obj
    
    private::count_anm
    contains
    
    type(polinome_spline_obj) function constructor(N,x,f,polinome_dimension_) result(self)
    use system,only:print_error,print_warning
    implicit none
        integer(4),intent(in)::N!number of a given points set
        real(8),intent(in)::x(N)!given points (x(i),f(i)) that reprresent f(x(i))=f(i)
        real(8),intent(in)::f(N)!the same as x for the second element of the point (x(i),f(i))
        integer(4),optional,intent(in)::polinome_dimension_!dimension of used spline polinome (3 is recomended)
        
        integer(4) polinome_dimension
        integer(4) i
        
        polinome_dimension=3
        if(present(polinome_dimension_)) polinome_dimension=polinome_dimension_
        
        if(N<2) call print_error("polinome_spline.constructor_obj","size of a given points set must contains at least 2 elements")
        do i=2,N
            if(x(i-1).ge.x(i)) call print_error("polinome_spline.constructor_obj",&
                "the first elements of the (x(i),f(i)) set must be in a strictly ascending order")
        enddo
        if(polinome_dimension<1) call print_error("polinome_spline.constructor_obj","polinome_dimension_ must be >=1")
        if(polinome_dimension>10) call print_warning("polinome_spline.constructor_obj",&
            "polinome_dimension_>10 that can be too large for stable counting")
        
        self%N=N
        allocate(self%x(N))
        do i=1,N
            self%x(i)=x(i)
        enddo
        allocate(self%f(N))
        do i=1,N
            self%f(i)=f(i)
        enddo
        self%polinome_dimension=polinome_dimension
        allocate(self%anm(N-1,0:polinome_dimension))
        
        call count_anm(self)
    endfunction constructor
    !count anm koeficients for allocated massives and fulled all in data
    subroutine count_anm(self)
    use linear_system,only:star5_
    use matrix_complex8,only:det
    implicit none
        type(polinome_spline_obj),intent(inout)::self
        
        !complex(8) A((self%N-1)*self%polinome_dimension,(self%N-1)*self%polinome_dimension),B((self%N-1)*self%polinome_dimension,1)
        complex(8) B((self%N-1)*self%polinome_dimension,1)
        complex(8),allocatable::A(:,:)
        complex(8) mult(self%polinome_dimension),h(self%N-1),h_powered
        
        complex(8) v
        integer(4) dim,N
        integer(4) div_start,div_end
        integer(4) i,j,k,l,line
        
        N=self%N
        dim=self%polinome_dimension
        do i=1,dim
            mult(i)=1d0
        enddo
        do i=1,N-1
            h(i)=self%x(i+1)-self%x(i)
        enddo
        allocate(A((N-1)*dim,(N-1)*dim))
        do i=1,(N-1)*dim
            do j=1,(N-1)*dim
                A(i,j)=0d0
            enddo
            B(i,1)=0d0
        enddo
        
        line=0
        do i=1,1
            do j=1,N-1
                line=line+1
                
                h_powered=h(j)
                do k=1,dim
                    A(line,get_A_column_number_from_m_n(m=k,n=j))=mult(k)*h_powered
                    h_powered=h_powered*h(j)
                enddo
                
                B(line,1)=self%f(j+1)-self%f(j)
            enddo
            
            call shift_mult_koeficients()
        enddo
        do i=2,dim
            do j=1,N-2
                !if(i/=1.and.j==N-1) cycle
                
                line=line+1
                
                h_powered=1d0
                do k=i-1,dim
                    A(line,get_A_column_number_from_m_n(m=k,n=j))=mult(k-i+2)*h_powered
                    h_powered=h_powered*h(j)
                enddo
                A(line,get_A_column_number_from_m_n(m=i-1,n=j+1))=-mult(1)
                
                B(line,1)=0d0
            enddo
            
            call shift_mult_koeficients()
        enddo
        
        div_start=(dim+1)/2
        div_end=dim-1
        do i=1,dim
            mult(i)=1d0
        enddo
        do i=1,div_start
            call shift_mult_koeficients()
        enddo
        
        do i=div_start,div_end
            do l=1,2
                if(i==div_start.and.mod(dim,2)==0.and.l==1) cycle
                
                line=line+1
                
                if(l==1) then
                    A(line,get_A_column_number_from_m_n(m=i,n=1))=1d0
                endif
                if(l==2) then
                    j=N-1
                    
                    h_powered=1d0
                    do k=i,dim
                        A(line,get_A_column_number_from_m_n(m=k,n=j))=mult(k-i+1)*h_powered
                        h_powered=h_powered*h(j)
                    enddo
                endif
            enddo
            call shift_mult_koeficients()
        enddo
        
        call star5_(A,B)
        deallocate(A)
        
        do i=1,N-1
            self%anm(i,0)=self%f(i)
        enddo
        do i=1,(N-1)*dim
            self%anm(get_n_from_A_column_number(i),get_m_from_A_column_number(i))=B(i,1)
        enddo
        
        contains
        pure integer(4) function get_A_column_number_from_m_n(m,n) result(f)
        implicit none
            integer(4),intent(in)::m
            integer(4),intent(in)::n
            
            f=m+(n-1)*dim
        endfunction get_A_column_number_from_m_n
        pure integer(4) function get_m_from_A_column_number(num) result(f)
        implicit none
            integer(4),intent(in)::num
            
            f=mod(num-1,dim)+1
        endfunction get_m_from_A_column_number
        pure integer(4) function get_n_from_A_column_number(num) result(f)
        implicit none
            integer(4),intent(in)::num
            
            f=(num-1)/dim+1
        endfunction get_n_from_A_column_number
        
        subroutine shift_mult_koeficients()
        implicit none
            integer(4) i
            
            do i=1,dim-1
                mult(i)=mult(i+1)
                mult(i)=mult(i)*i
            enddo
            mult(dim)=mult(dim)*dim
        endsubroutine shift_mult_koeficients
    endsubroutine
    
    !get a value of spline at x (x is required to be in [x(1),x(N)])
    real(8) function get_value(self,x) result(f)
    use system,only:print_error
    implicit none
        type(polinome_spline_obj),intent(in)::self
        real(8),intent(in)::x!value of x
        
        real(8) h,h_powered
        integer(4) s,e,m
        integer(4) i
        
        if(.not.(self%x(1).le.x.and.x.le.self%x(self%N))) &
            call print_error("polinome_spline.get_value","x is required to be in [x(1),x(N)]")
        
        s=1; e=self%N
        do while(e-s>1)
            m=(s+e)/2
            if(self%x(m).le.x) then
                s=m
            else
                e=m
            endif
        enddo
        
        if(self%x(e)<x) then
            m=e;
        elseif(self%x(s).le.x) then
            m=s;
        elseif(s>1) then
            m=s-1
        else
            call print_error("polinome_spline.get_value","incorrect binary search")
        endif
        
        h=x-self%x(m)
        h_powered=h;
        f=self%f(m)
        do i=1,self%polinome_dimension
            f=f+self%anm(m,i)*h_powered
            
            h_powered=h_powered*h
        enddo
    endfunction get_value
    
    !get fi of the given points set (xi,fi)
    real(4) function get_f(self,i) result(f)
    use system,only:print_error
    implicit none
        type(polinome_spline_obj),intent(in)::self
        integer(4),intent(in)::i!number of xi at a start initializing massive
        
        if(.not.(1.le.i.and.i.le.self%N)) call print_error("polinome_spline.get_f","incorrect index of fi")
        
        f=self%f(i)
    endfunction get_f
    !get xi of the given points set (xi,fi)
    real(4) function get_x(self,i) result(f)
    use system,only:print_error
    implicit none
        type(polinome_spline_obj),intent(in)::self
        integer(4),intent(in)::i!number of xi at a start initializing massive
        
        if(.not.(1.le.i.and.i.le.self%N)) call print_error("polinome_spline.get_x","incorrect index of xi")
        
        f=self%x(i)
    endfunction get_x
    !get size of the given points set (xi,fi)
    pure integer(4) function get_N(self) result(f)
    implicit none
        type(polinome_spline_obj),intent(in)::self
        
        f=self%N
    endfunction get_N
    !get a value of polimone dimension that the spline is based on
    pure integer(4) function get_polinome_dimension(self) result(f)
    implicit none
        type(polinome_spline_obj),intent(in)::self
        
        f=self%polinome_dimension
    endfunction get_polinome_dimension
    
    subroutine destructor(self)
    implicit none
        type(polinome_spline_obj),intent(inout)::self
        
        deallocate(self%x)
        deallocate(self%f)
        deallocate(self%anm)
    endsubroutine destructor
endmodule polinome_spline
