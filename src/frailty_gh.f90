! The four models differ only in the loading, event count and cumulative
! hazard of each process. Columns of the 2 x 3 loading matrix correspond
! to processes. Unused rows and columns are zero.
subroutine shared_log_gh(k, total, value)
    use comon, only: gh_rule, sig2, res3, nig, AG, indictronq
    implicit none
    integer, intent(in) :: k
    double precision, intent(out) :: value
    double precision, parameter :: load(6) = [1d0,0d0, 0d0,0d0, 0d0,0d0]
    double precision, intent(in) :: total
    double precision :: exposure, entry

    exposure = total
    if (AG == 1) exposure = exposure - res3(k)
    call frailtygh([gh_rule,1], [sig2,0d0,0d0], load, [dble(nig(k)),0d0,0d0], [exposure,0d0,0d0], value)
    if (AG /= 1 .and. indictronq == 1) then
        ! Survival to entry has its own posterior mode and curvature.
        call frailtygh([gh_rule,1], [sig2,0d0,0d0], load, [0d0,0d0,0d0], [res3(k),0d0,0d0], entry)
        value = value - entry
    end if
end subroutine

subroutine joint_log_gh(k, value)
    use comon, only: gh_rule, sig2, res1, res3, nig, cdc, aux1, alpha, typeJoint
    use comongroup, only: nigdc
    implicit none
    integer, intent(in) :: k
    double precision, intent(out) :: value

    integer :: deaths
    deaths = cdc(k)
    ! In grouped fits a row of cdc describes one subject, not a cluster.
    if (typeJoint == 0 .and. any(gh_rule(2:3) /= 0)) deaths = nigdc(k)
    call frailtygh([gh_rule,1], [sig2,0d0,0d0], [1d0,0d0, alpha,0d0, 0d0,0d0], &
        [dble(nig(k)),dble(deaths),0d0], [res1(k)-res3(k),aux1(k),0d0], value)
end subroutine

subroutine multiv_log_gh(k, value)
    use comonmultiv, only: gh_rule, theta, eta, alpha, alpha1, alpha2, nig, nigmeta, cdc, &
        res1, res3, res1meta, res3meta, aux1
    implicit none
    integer, intent(in) :: k
    double precision, intent(out) :: value

    ! Preserve historical estimates for calls without quadrature controls.
    ! gausshermiteBIS2011 accumulates the inner sum across outer nodes.
    if (gh_rule(1) == 0) then
        call gausshermiteBIS2011(value, 30)
        value = log(value) - log(2d0*acos(-1d0)*sqrt(theta*eta*(1d0-(2d0*exp(alpha)/(exp(alpha)+1d0)-1d0)**2)))
        return
    end if

    call frailtygh([gh_rule,2], [theta,eta,tanh(alpha/2d0)], [1d0,0d0, 0d0,1d0, alpha1,alpha2], &
        [dble(nig(k)),dble(nigmeta(k)),dble(cdc(k))], [res1(k)-res3(k),res1meta(k)-res3meta(k),aux1(k)], value)
end subroutine

subroutine competing_log_gh(k, events, value)
    use comonmultiv, only: gh_rule, typeJoint, theta, theta2, rho, alpha1, alpha2, cdc, cdc2, &
        res1, res3, aux1, aux2
    implicit none
    integer, intent(in) :: k, events
    double precision, intent(out) :: value
    double precision :: load(6), covariance(3)

    if (typeJoint == 0) then
        covariance = [theta,0d0,0d0]
        load = [1d0,0d0, alpha1,0d0, alpha2,0d0]
    else
        covariance = [theta,theta2,rho]
        load = [1d0,1d0, alpha1,0d0, 0d0,alpha2]
    end if
    call frailtygh([gh_rule,typeJoint+1], covariance, load, &
        [dble(events),dble(cdc(k)),dble(cdc2(k))], [res1(k)-res3(k),aux1(k),aux2(k)], value)
end subroutine
