! The existing marker densities include the normal density. For quadLik
! each callback returns the log density at a physical random effect.
subroutine integrate_marker(value)
    use comon, only: gh_rule, nea
    implicit none
    double precision, intent(out) :: value
    double precision, external :: marker_density
    if (nea < 1 .or. nea > 4) then
        value = -huge(value)
        return
    end if
    call longigh(gh_rule, nea, marker_density, value)
end subroutine

double precision function marker_density(x)
    use comon, only: typeJoint, nea
    implicit none
    double precision, intent(in) :: x(nea)
    double precision, external :: funcG, funcTP4J, func8J, func9J, func11J
    double precision :: u(4)

    u = 0d0
    u(1:nea) = x
    if (typeJoint == 2) then
        if (nea == 4) then
            marker_density = funcTP4J(u(4),u(3),u(2),u(1))
        else
            marker_density = funcG(0d0,0d0,u(3),u(2),u(1))
        end if
    else
        select case (nea)
        case (2)
            marker_density = func8J(u(1),u(2))
        case (3)
            marker_density = func9J(u(1),u(2),u(3))
        case (4)
            marker_density = func11J(u(1),u(2),u(3),u(4))
        end select
    end if
end function

subroutine integrate_nonlinear_marker(value, aux, exposure)
    use comon, only: longi_quadlik, gh_rule, nea
    implicit none
    double precision, intent(out) :: value
    double precision, intent(in) :: aux, exposure
    double precision, external :: nonlinear_density

    if (longi_quadlik) then
        call longigh(gh_rule, nea, nonlinear_density, value)
    else
        call nonlinear_rule(value, aux, exposure)
    end if
end subroutine

double precision function nonlinear_density(x)
    use comon, only: nodes, nea, res1, res3, aux1
    use donnees_indiv, only: numpat
    implicit none
    double precision, intent(in) :: x(nea)

    ! The nonlinear model stores the point in classical Hermite units.
    nodes(1,:) = x/sqrt(2d0)
    call nonlinear_rule(nonlinear_density, aux1(numpat), res1(numpat)-res3(numpat))
end function

subroutine nonlinear_rule(value, aux, exposure)
    use comon, only: which_random
    implicit none
    double precision, intent(out) :: value
    double precision, intent(in) :: aux, exposure
    select case(which_random)
    case(1)
        call gauherJ1_nl(value,aux,exposure)
    case(2)
        call gauherJ2_nl(value,aux,exposure)
    case(3)
        call gauherJ3_nl(value,aux,exposure)
    case(4)
        call gauherJ4_nl(value,aux,exposure)
    case(5)
        call gauherJ5_nl(value,aux,exposure)
    case(6)
        call gauherJ6_nl(value,aux,exposure)
    case(7)
        call gauherJ7_nl(value,aux,exposure)
    case(8)
        call gauherJ8_nl(value,aux,exposure)
    case(9)
        call gauherJ9_nl(value,aux,exposure)
    case(10)
        call gauherJ10_nl(value,aux,exposure)
    case(11)
        call gauherJ11_nl(value,aux,exposure)
    case(12)
        call gauherJ12_nl(value,aux,exposure)
    case(13)
        call gauherJ13_nl(value,aux,exposure)
    case(14)
        call gauherJ14_nl(value,aux,exposure)
    case(15)
        call gauherJ15_nl(value,aux,exposure)
    end select
end subroutine
