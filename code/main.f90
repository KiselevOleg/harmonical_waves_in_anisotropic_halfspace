program main
use count_K
use main_parameters
use sigma_and_eigenvectors
use math,only:c0
implicit none
    
      
    integer i, j
    real(8) alpha1, alpha2, z
    complex(8) K_(3,3), alpha_complex, gamma
    complex(8) eps, C11, C12, C33
    
    alpha1 = -0.06d0
    alpha2 = -0.06d0
    
    call set_anisotropic_type(2)
    call set_down_border_condition_type(2)    
    call set_number_of_layers(1)
    call set_layer_h(1,1d0)
    call set_layer_rho(1,8.95d0)
    call init_count_K()
    call init_sigma_and_eigenvectors()
        
    do i=1,6
        do j=1,6
            if(i<4.and.j<4.or.i==j) cycle
            call set_layer_Calphabeta(1,i,j,0d0+c0)
        enddo
    enddo
     
    eps=(1d0,0d0)
    C11=1.69d0*eps
    C12=1.22d0*eps
    C33=0.753d0*eps
  
    call set_layer_Calphabeta(layer=1,i=1,j=1,new_value=C11)
    call set_layer_Calphabeta(layer=1,i=1,j=2,new_value=C12)
    call set_layer_Calphabeta(layer=1,i=1,j=3,new_value=C12)
    call set_layer_Calphabeta(layer=1,i=2,j=2,new_value=C11)
    call set_layer_Calphabeta(layer=1,i=2,j=3,new_value=C12)
    call set_layer_Calphabeta(layer=1,i=3,j=3,new_value=C11)
    call set_layer_Calphabeta(layer=1,i=4,j=4,new_value=C33)
    call set_layer_Calphabeta(layer=1,i=5,j=5,new_value=C33)
    call set_layer_Calphabeta(layer=1,i=6,j=6,new_value=C33)
    
    z=0d0
    alpha_complex = sqrt(alpha1**2+alpha2**2)*(1d0, 0d0)
    gamma = atan(alpha2/alpha1)
    do i = 1,1
        do j = 1,1
            K_(i, j) = K(i, j, alpha_complex, gamma, z)
            print *, K_(i,j)
        enddo    
    enddo
    
    
    
	pause
endprogram main
