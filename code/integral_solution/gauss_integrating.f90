module gauss_integrating
implicit none

    contains
    
    !======================================================================
    ! Функция вычисляет определённый интеграл комплекснозначной функции f(x)
    ! на интервале [a, b] методом Гаусса с 8-точечной формулой (полином
    ! восьмой степени).
    !
    ! Аргументы:
    !   f  - функция комплексного значения, задаваемая пользователем
    !   a  - нижняя граница интегрирования
    !   b  - верхняя граница интегрирования
    !
    ! Возвращаемое значение:
    !   result_ - комплексное значение интеграла
    !
    ! Пример использования функции f:
    !   complex(8) function f(x)
    !       real(8), intent(in) :: x
    !       f = cmplx(cos(x), 0.0d0, kind=8)
    !   end function f
    !======================================================================
    complex(8) function gauss_integral_solution_complex(f, a, b) result(result_)
    implicit none

        interface
            complex(8) function f(x) result(fx)
                real(8), intent(in) :: x
            end function f
        end interface
        
        real(8), intent(in) :: a, b

        integer, parameter :: n = 8

        real(8), parameter :: xi(n) = (/ &
            -0.9602898564975363d0, &
            -0.7966664774136267d0, &
            -0.5255324099163290d0, &
            -0.1834346424956498d0, &
             0.1834346424956498d0, &
             0.5255324099163290d0, &
             0.7966664774136267d0, &
             0.9602898564975363d0  /)

        real(8), parameter :: wi(n) = (/ &
             0.1012285362903763d0, &
             0.2223810344533745d0, &
             0.3137066458778873d0, &
             0.3626837833783620d0, &
             0.3626837833783620d0, &
             0.3137066458778873d0, &
             0.2223810344533745d0, &
             0.1012285362903763d0  /)

        integer :: i
        real(8) :: x, c1, c2

        result_ = (0.0d0, 0.0d0)

        c1 = 0.5d0 * (b - a)
        c2 = 0.5d0 * (b + a)

        do i = 1, n
            x = c1 * xi(i) + c2
            result_ = result_ + wi(i) * f(x)
        end do

        result_ = c1 * result_
    end function gauss_integral_solution_complex

end module gauss_integrating
