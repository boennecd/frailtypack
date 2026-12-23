! A single treated patient with two events and two independent trial effects.
! Compile next to an installed build and run in a fresh R process only.
subroutine checktrial(order,level,copula,out)
    use fonction_A_integrer, only: surrogate_rule, surrogate_gh, integrate_trial, mc_trial_log_gh, copula_log_gh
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
    frailt_base = 0
    select case (copula)
    case (3)
        methodInt = 2
        out = mc_trial_log_gh(reshape([.15d0,-.25d0],[1,2]),2,1,order) - 0.5d0*log(2d0*pi*theta2)
    case (6)
        copula_function = 1
        theta_copule = 40d0
        const_res4 = 10d0
        const_res5 = 10d0
        out = copula_log_gh(0d0,0d0,0d0,1)
    case (5)
        methodInt = 2
        deallocate(ve,delta,deltastar,const_res4,const_res5)
        allocate(ve(200,1),delta(200),deltastar(200),const_res4(200),const_res5(200))
        ve = 0d0
        delta = 1
        deltastar = 1
        const_res4 = 2d0
        const_res5 = 2d0
        theta2 = .1d0
        eta = 1d0
        out = mc_trial_log_gh(reshape([.15d0,-.25d0],[1,2]),2,200,order) - 100d0*log(2d0*pi*theta2)
    case (4)
        methodInt = 4
        nsim = 4
        allocate(Vect_sim_MC(nsim,1))
        Vect_sim_MC(:,1) = [-1.5d0,-.5d0,.5d0,1.5d0]
        call integrate_trial(out,2,1,order,.false.)
        out = out - 0.5d0*log((2d0*pi)**2*determinant)
        deallocate(Vect_sim_MC)
    case default
        call integrate_trial(out,2,1,order,copula /= 0)
        if (copula == 0) out = out - 0.5d0*log((2d0*pi)**3*determinant*theta2)
    end select
    surrogate_gh = .false.
    deallocate(ve,delta,deltastar,const_res4,const_res5,res2s_sujet,res2_dcs_sujet)
end subroutine
