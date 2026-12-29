! Small-strain J2 plasticity. Internal vectors use the orthonormal Mandel
! basis (xx, yy, zz, xy, xz, yz). The interface uses engineering shear
! strain and physical shear stress, as required by the CCX ABAQUS adapter.
recursive subroutine copper_update(phase, temp, young, nu, strain, state, stress, jac, status) bind(C,name="copper_update_")
  use iso_c_binding, only: dp => c_double, c_int
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int), intent(in) :: phase
  integer(c_int), intent(out) :: status
  real(dp), intent(in) :: temp,young,nu,strain(6)
  real(dp), intent(inout) :: state(14)
  real(dp), intent(out) :: stress(6),jac(6,6)
  real(dp), parameter :: knots(4)=[20,200,400,550]
  ! You & Miskiewicz, tables 2,3. Per column: sigma0,Q,b,C,gamma.
  real(dp), parameter :: ph(5,4)=reshape(real([273,-43,6,148575,930, 275,-60,8,140000,975, &
       238,-68,10,117500,1023, 170,-80,12,110000,1040],dp),[5,4])
  real(dp), parameter :: softened(5,4)=reshape(real([25,81,15,55074,729, 20,69,25,51206,858, &
       17,45,50,43335,1054, 18,35,75,36913,1321],dp),[5,4])
  real(dp), parameter :: unit(6)=[1,1,1,0,0,0], a=sqrt(1.5_dp), w=1/sqrt(2._dp)
  real(dp), parameter :: scale(6)=[1._dp,1._dp,1._dp,w,w,w]
  real(dp) :: pars(5),t,f,g,bulk,p,y,q,b,c,gamma,ep(6),x(6),trial(6),dev(6)
  real(dp) :: n(6),h,rnorm,res,fp,lower,upper,delta,pressure,elastic(6)
  real(dp) :: dtrial(6),ddev(6),dr(6),dn(6),ddelta
  integer :: k,j,it
  status=1
  ! CCX shape-function interpolation can round endpoints by a few ulps.
  if (.not.ieee_is_finite(temp) .or. temp < 20-16*spacing(20._dp) .or. temp > 550+16*spacing(550._dp)) return
  status=2
  if (.not.(ieee_is_finite(young).and.ieee_is_finite(nu).and.all(ieee_is_finite(strain)))) return
  if (young<=0 .or. nu<=-1 .or. nu>=0.5_dp .or. (phase/=1.and.phase/=2)) return
  t=max(knots(1),min(knots(4),temp))
  k=1
  do while (k<3)
    if(t<=knots(k+1)) exit
    k=k+1
  end do
  f=(t-knots(k))/(knots(k+1)-knots(k))
  if(phase==1) then
    pars=(1-f)*ph(:,k)+f*ph(:,k+1)
  else
    pars=(1-f)*softened(:,k)+f*softened(:,k+1)
  end if
  y=pars(1); q=pars(2); b=pars(3); c=pars(4); gamma=pars(5)
  p=state(1); ep=state(3:8); x=state(9:14)
  if(state(2)>0) x=x*(c/state(2))
  g=young/(2*(1+nu)); bulk=young/(3*(1-2*nu))
  elastic=scale*strain-ep
  pressure=bulk*dot_product(unit,elastic)
  dev=2*g*(elastic-unit*dot_product(unit,elastic)/3)
  trial=dev+pressure*unit
  delta=0
  call residual
  if(res>1.e-11_dp) then
    lower=0
    upper=(a*(norm2(dev)+norm2(x))+abs(y)+abs(q))/(3*g)
    do it=1,64
      delta=(lower+upper)/2
      call residual
      if(res>0) then
        lower=delta
      else
        upper=delta
      end if
    end do
    ! Exact exponential evolution for a frozen end-of-step flow direction.
    ep=ep+a*delta*n
    x=h*x+(1-h)*c/(a*gamma)*n
  end if
  stress=scale*(trial-2*g*a*delta*n)
  do j=1,6
    ddev=0; ddev(j)=scale(j)
    ddev=2*g*(ddev-unit*unit(j)*scale(j)/3)
    dtrial=ddev+bulk*unit*unit(j)*scale(j)
    if(delta>0) then
      ! x in the residual is the thermally rescaled OLD backstress.
      dr=gamma*h*old_backstress()
      fp=a*dot_product(n,dr)-3*g-c*h-q*b*exp(-b*(p+delta))
      ddelta=-a*dot_product(n,ddev)/fp
      dr=ddev+dr*ddelta
      dn=(dr-n*dot_product(n,dr))/rnorm
      dtrial=dtrial-2*g*a*(n*ddelta+delta*dn)
    end if
    jac(:,j)=scale*dtrial
  end do
  state(1)=p+delta; state(2)=c; state(3:8)=ep; state(9:14)=x
  status=0
contains
  function old_backstress() result(v)
    real(dp) :: v(6)
    v=state(9:14)
    if(state(2)>0) v=v*(c/state(2))
  end function
  subroutine residual
    h=exp(-gamma*delta)
    n=dev-h*x
    rnorm=norm2(n)
    if(rnorm>0) n=n/rnorm
    res=a*rnorm-3*g*delta-(1-h)*c/gamma-y-q*(1-exp(-b*(p+delta)))
  end subroutine
end subroutine
