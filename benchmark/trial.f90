! A single treated patient with two events and two independent trial effects.
! Compile next to an installed build and run in a fresh R process only.
subroutine checktrial(order,level,copula,out)
    use fonction_A_integrer, only: surrogate_rule, surrogate_gh, integrate_trial
    use comon, only: ve, eta
    use var_surrogate
    implicit none
    integer, intent(in) :: order, level, copula
    double precision, intent(out) :: out
    allocate(ve(1,1),delta(1),deltastar(1),const_res4(1),const_res5(1),res2s_sujet(1),res2_dcs_sujet(1))
    ve = 1d0
    delta = 1
    deltastar = 1
    const_res4 = .25d0
    const_res5 = .35d0
    res2s_sujet = 1d0
    res2_dcs_sujet = 1d0
    posind_i = 1
    eta = .8d0
    alpha_ui = 1d0
    theta2 = .16d0
    gamma_ui = 1d0
    determinant = .25d0*.36d0
    varcovinv = 0d0
    varcovinv(1,1) = 1d0/.25d0
    varcovinv(2,2) = 1d0/.36d0
    copula_function = copula
    theta_copule = 1.2d0
    methodInt = 1
    adaptative = .false.
    surrogate_gh = .true.
    surrogate_rule = [order,level,1]
    call integrate_trial(out,2,1,1,order,copula /= 0)
    if (copula == 0) out = out - 0.5d0*log((2d0*pi)**3*determinant*theta2)
    surrogate_gh = .false.
    deallocate(ve,delta,deltastar,const_res4,const_res5,res2s_sujet,res2_dcs_sujet)
end subroutine
