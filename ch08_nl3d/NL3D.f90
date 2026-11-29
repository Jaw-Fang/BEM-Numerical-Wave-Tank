!=======================================================================
! NL3D.f90  --  3-D fully nonlinear potential-flow BEM wave basin
! Book 3, Chapter 8 (Fortran version of nlbem3d.py, 2026-11-22)
!
! Conventions: u = -grad(Phi), z up, SWL z = 0, flat bed z = -h (image
! source, bed not meshed).  Basin 0<x<Lx, 0<y<W.  Piston paddles on x = 0
! (one column of panels = one paddle segment), other walls reflecting.
! Constant panels on bilinear quadrilaterals, collocation at the
! parametric centre.  Free surface semi-Lagrangian (nodes move vertically);
! unknowns eta, Phi~ at cell centres; RK4.
!   eta_t  = -q sqrt(1+|grad eta|^2) - nu (eta - etabar)     (IDAMP=2)
!   Phi~_t = g eta + |grad Phi|^2/2 + Phi_z eta_t(kin) - nu Phi~
! Paddle at mean position: dPhi/dn = xi_t + xi*Phi_xx - xi_y*Phi_y (Taylor correction;
!   seam flux of segmented paddles, Ch.7 (7-14), namelist seam=1, added 2026-11-27),
!   Phi_xx = -(Phi_yy+Phi_zz), iterated twice with the same LU.
!
! Compile (gfortran + LAPACK; OpenBLAS recommended for speed):
!   gfortran -O3 -march=native NL3D.f90 -o NL3D -lopenblas
!   gfortran -O3 NL3D.f90 -o NL3D -llapack -lblas
! Run:   NL3D case.nml   (or  NL3D < case.nml)   (namelist &BASIN, see README.md)
! Output: <out>_gauges.dat (t, eta at gauges), <out>_etac.dat (eta along
!   the centre line y = W/2 every step), <out>_snap.dat (eta field every
!   SAVE_EVERY steps), <out>_log.txt
!=======================================================================
module nl3d_data
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: g = 9.81_dp, pi = 3.14159265358979323846_dp
  real(dp), parameter :: fourpi = 4.0_dp*pi
  ! input
  real(dp) :: Lx, Wy, h, Tp, Sstk, theta_deg, xd, alpha, ramp, dt, tend
  real(dp) :: seg_y0, seg_y1, near_fac
  integer  :: nx, ny, nz, save_every, ngauge, paddle_corr, damp2, seam
  real(dp) :: gx(100), gy(100)
  character(len=80) :: out
  ! derived
  real(dp) :: dx, dy, om, Kw, theta, tramp
  integer  :: nfs, nx0, nxL, ny0, nyW, Ntot, i_x0, i_xL, i_y0, i_yW
  real(dp), allocatable :: xc(:), yc(:), nu(:,:), padon(:)
  real(dp), allocatable :: Pn(:,:,:), Pc(:,:), diam(:)
  real(dp), allocatable :: Gm(:,:), Hm(:,:), Am(:,:)
  integer,  allocatable :: ipiv(:)
  real(dp) :: x2(2), w2(2), x6(6), w6(6), x8(8), w8(8)
  real(dp) :: lastcorr_t
end module nl3d_data

program nl3d
  use nl3d_data
  implicit none
  real(dp), allocatable :: eta(:,:), phs(:,:), k1e(:,:), k1p(:,:), k2e(:,:), k2p(:,:), &
       k3e(:,:), k3p(:,:), k4e(:,:), k4p(:,:)
  integer :: nstep, n, ig, ia(100), ja(100), i, j
  real(dp) :: tt, t0, t1, vol
  integer(8) :: c0, c1, crate
  character(len=256) :: fin
  integer :: ios
  namelist /basin/ Lx, Wy, h, nx, ny, nz, Tp, Sstk, theta_deg, xd, alpha, ramp, dt, tend, &
       seg_y0, seg_y1, near_fac, paddle_corr, damp2, seam, save_every, ngauge, gx, gy, out

  ! defaults (20 x 10 m basin of the feasibility test)
  Lx=20; Wy=10; h=1; nx=40; ny=20; nz=4; Tp=2; Sstk=0.05_dp; theta_deg=20; xd=14; alpha=1
  ramp=3; dt=0.05_dp; tend=30; seg_y0=-1; seg_y1=-1; near_fac=2.5_dp; paddle_corr=1
  damp2=1; seam=1; save_every=10; ngauge=0; out='nl3d'
  ! input: file name on the command line (NL3D case.nml), otherwise standard input (NL3D < case.nml)
  if (command_argument_count() >= 1) then
     call get_command_argument(1, fin)
     open(10, file=trim(fin), status='old', action='read', iostat=ios)
     if (ios /= 0) then
        print *, 'cannot open input file: ', trim(fin); stop
     end if
     read(10, nml=basin); close(10)
  else
     read(*, nml=basin)
  end if
  if (seg_y0 < 0) seg_y0 = 0.0_dp
  if (seg_y1 < 0) seg_y1 = Wy
  call setup()
  allocate(eta(nx,ny), phs(nx,ny), k1e(nx,ny), k1p(nx,ny), k2e(nx,ny), k2p(nx,ny), &
       k3e(nx,ny), k3p(nx,ny), k4e(nx,ny), k4p(nx,ny))
  eta = 0; phs = 0
  do ig = 1, ngauge
     ia(ig) = minloc(abs(xc-gx(ig)),1); ja(ig) = minloc(abs(yc-gy(ig)),1)
  end do
  open(11, file=trim(out)//'_gauges.dat'); open(12, file=trim(out)//'_etac.dat')
  open(13, file=trim(out)//'_snap.dat');  open(14, file=trim(out)//'_log.txt')
  write(14,'(a,i0,a,i0,a,i0,a,i0)') 'NL3D  nx=',nx,' ny=',ny,' nz=',nz,'  N=',Ntot
  write(14,'(a,f10.6,a,f8.4)') 'K=',Kw,'  dt=',dt
  nstep = nint(tend/dt); tt = 0; call system_clock(c0, crate); t0 = 0
  print '(a,i0,a,i0,a,i0,a,i0,a,i0)', 'NL3D  nx=',nx,' ny=',ny,' nz=',nz,'  N=',Ntot,'  steps=',nstep
  do n = 1, nstep
     call rhs(tt, eta, phs, k1e, k1p)
     call rhs(tt+dt/2, eta+dt/2*k1e, phs+dt/2*k1p, k2e, k2p)
     call rhs(tt+dt/2, eta+dt/2*k2e, phs+dt/2*k2p, k3e, k3p)
     call rhs(tt+dt, eta+dt*k3e, phs+dt*k3p, k4e, k4p)
     eta = eta + dt/6*(k1e+2*k2e+2*k3e+k4e)
     phs = phs + dt/6*(k1p+2*k2p+2*k3p+k4p)
     tt = tt + dt
     write(11,'(f10.4,100es16.8)') tt, (eta(ia(ig),ja(ig)), ig=1,ngauge)
     write(12,'(f10.4,2000es16.8)') tt, eta(:, ny/2+1)
     if (mod(n, save_every) == 0) then
        write(13,'(a,f10.4)') '# t=', tt
        do j = 1, ny
           write(13,'(2000es16.8)') (eta(i,j), i=1,nx)
        end do
     end if
     if (mod(n-1,10) == 0 .or. n == nstep) then
        call system_clock(c1); t1 = real(c1-c0,dp)/real(crate,dp); vol = sum(eta)*dx*dy
        write(14,'(a,i6,a,f9.3,a,f8.4,a,es11.3,a,f10.1,a)') 'step',n,' t=',tt, &
             ' max|eta|=',maxval(abs(eta)),' vol=',vol,'  ',t1-t0,'s'
        flush(14)
        print '(a,i6,a,i6,a,f9.3,a,f8.4,a,f10.1,a)', 'step',n,' /',nstep,'  t=',tt,'  max|eta|=',maxval(abs(eta)),'  ',t1-t0,' s'
     end if
     if (any(eta /= eta)) then
        write(14,*) 'blow-up'; print *, 'blow-up'; exit
     end if
  end do
  close(11); close(12); close(13); close(14)
end program nl3d

!-----------------------------------------------------------------------
subroutine setup()
  use nl3d_data
  implicit none
  integer :: i, j
  real(dp) :: k1, k2, f, km
  dx = Lx/nx; dy = Wy/ny; om = 2*pi/Tp; theta = theta_deg*pi/180; tramp = ramp*Tp
  ! dispersion relation by bisection (as brentq in the Python version)
  k1 = 1e-9_dp; k2 = 100.0_dp
  do i = 1, 200
     km = 0.5_dp*(k1+k2); f = om**2 - g*km*tanh(km*h)
     if (f > 0) then; k1 = km; else; k2 = km; end if
  end do
  Kw = 0.5_dp*(k1+k2)
  allocate(xc(nx), yc(ny), nu(nx,ny), padon(ny))
  do i = 1, nx; xc(i) = (i-0.5_dp)*dx; end do
  do j = 1, ny; yc(j) = (j-0.5_dp)*dy; end do
  padon = 0; where (yc > seg_y0 .and. yc < seg_y1) padon = 1
  nu = 0
  if (xd > 0) then
     do i = 1, nx
        if (xc(i) > xd) nu(i,:) = alpha*om*((xc(i)-xd)/(Lx-xd))**2
     end do
  end if
  nfs = nx*ny; nx0 = ny*nz; nxL = ny*nz; ny0 = nx*nz; nyW = nx*nz
  Ntot = nfs+nx0+nxL+ny0+nyW
  i_x0 = nfs; i_xL = i_x0+nx0; i_y0 = i_xL+nxL; i_yW = i_y0+ny0   ! 0-based offsets
  allocate(Pn(4,3,Ntot), Pc(3,Ntot), diam(Ntot), Gm(Ntot,Ntot), Hm(Ntot,Ntot), Am(Ntot,Ntot), ipiv(Ntot))
  call gauleg(2, x2, w2); call gauleg(6, x6, w6); call gauleg(8, x8, w8)
end subroutine setup

subroutine gauleg(n, x, w)
  use nl3d_data, only: dp, pi
  implicit none
  integer, intent(in) :: n
  real(dp), intent(out) :: x(n), w(n)
  integer :: i, j, it
  real(dp) :: z, p1, p2, p3, pp, z1
  do i = 1, n
     z = cos(pi*(i-0.25_dp)/(n+0.5_dp))
     do it = 1, 100
        p1 = 1; p2 = 0
        do j = 1, n
           p3 = p2; p2 = p1; p1 = ((2*j-1)*z*p2-(j-1)*p3)/j
        end do
        pp = n*(z*p1-p2)/(z*z-1); z1 = z; z = z1-p1/pp
        if (abs(z-z1) < 1e-15_dp) exit
     end do
     x(n+1-i) = z; w(n+1-i) = 2/((1-z*z)*pp*pp)
  end do
end subroutine gauleg

!-----------------------------------------------------------------------
subroutine node_eta(eta, en)
  ! corner-node elevations (0:nx,0:ny) from cell-centre eta
  use nl3d_data
  implicit none
  real(dp), intent(in) :: eta(nx,ny)
  real(dp), intent(out) :: en(0:nx,0:ny)
  real(dp) :: e(0:nx+1,0:ny+1)
  integer :: i, j
  e(1:nx,1:ny) = eta
  e(0,1:ny) = eta(1,:); e(nx+1,1:ny) = eta(nx,:)
  e(:,0) = e(:,1); e(:,ny+1) = e(:,ny)
  e(0,:) = 2*e(1,:)-e(2,:); e(nx+1,:) = 2*e(nx,:)-e(nx-1,:)
  e(:,0) = 2*e(:,1)-e(:,2); e(:,ny+1) = 2*e(:,ny)-e(:,ny-1)
  do j = 0, ny
     do i = 0, nx
        en(i,j) = 0.25_dp*(e(i,j)+e(i+1,j)+e(i,j+1)+e(i+1,j+1))
     end do
  end do
end subroutine node_eta

subroutine panels(eta)
  use nl3d_data
  implicit none
  real(dp), intent(in) :: eta(nx,ny)
  real(dp) :: en(0:nx,0:ny), xs(0:nx), ys(0:ny)
  integer :: i, j, k, a, di(4), dj(4)
  data di /0,1,1,0/, dj /0,0,1,1/
  call node_eta(eta, en)
  do i = 0, nx; xs(i) = i*dx; end do
  do j = 0, ny; ys(j) = j*dy; end do
  do i = 1, nx
     do j = 1, ny
        k = (i-1)*ny + j
        do a = 1, 4
           Pn(a,1,k) = xs(i-1+di(a)); Pn(a,2,k) = ys(j-1+dj(a)); Pn(a,3,k) = en(i-1+di(a), j-1+dj(a))
        end do
     end do
  end do
  call wall(i_x0, ny, [(0.0_dp, j=0,ny)], ys, en(0,:), -1)
  call wall(i_xL, ny, [(Lx, j=0,ny)], ys, en(nx,:), +1)
  call wall(i_y0, nx, xs, [(0.0_dp, i=0,nx)], en(:,0), +1)
  call wall(i_yW, nx, xs, [(Wy, i=0,nx)], en(:,ny), -1)
contains
  subroutine wall(i0, ncol, cx, cy, top, order)
    integer, intent(in) :: i0, ncol, order
    real(dp), intent(in) :: cx(0:ncol), cy(0:ncol), top(0:ncol)
    integer :: c, l, kk, a, ci(4), li(4)
    do c = 0, ncol-1
       do l = 0, nz-1
          kk = i0 + c*nz + l + 1
          if (order > 0) then
             ci = c + [0,1,1,0]; li = l + [0,0,1,1]
          else
             ci = c + [0,1,1,0]; li = l + [1,1,0,0]
          end if
          do a = 1, 4
             Pn(a,1,kk) = cx(ci(a)); Pn(a,2,kk) = cy(ci(a))
             Pn(a,3,kk) = -h + real(li(a),dp)/nz*(h+top(ci(a)))
          end do
       end do
    end do
  end subroutine wall
end subroutine panels

subroutine bilin(Pq, u, v, X, Jv)
  ! point and area vector (Xu x Xv) of a bilinear panel at (u,v)
  use nl3d_data, only: dp
  implicit none
  real(dp), intent(in) :: Pq(4,3), u, v
  real(dp), intent(out) :: X(3), Jv(3)
  real(dp) :: Xu(3), Xv(3)
  X = Pq(1,:)*0.25_dp*(1-u)*(1-v) + Pq(2,:)*0.25_dp*(1+u)*(1-v) &
    + Pq(3,:)*0.25_dp*(1+u)*(1+v) + Pq(4,:)*0.25_dp*(1-u)*(1+v)
  Xu = 0.25_dp*((Pq(2,:)-Pq(1,:))*(1-v) + (Pq(3,:)-Pq(4,:))*(1+v))
  Xv = 0.25_dp*((Pq(4,:)-Pq(1,:))*(1-u) + (Pq(3,:)-Pq(2,:))*(1+u))
  Jv = [Xu(2)*Xv(3)-Xu(3)*Xv(2), Xu(3)*Xv(1)-Xu(1)*Xv(3), Xu(1)*Xv(2)-Xu(2)*Xv(1)]
end subroutine bilin

subroutine quadGH(c, Pq, nq, xq, wq, gs, hs)
  ! direct + image contributions of panel Pq to point c with nq x nq Gauss
  use nl3d_data
  implicit none
  real(dp), intent(in) :: c(3), Pq(4,3), xq(nq), wq(nq)
  integer, intent(in) :: nq
  real(dp), intent(out) :: gs, hs
  real(dp) :: X(3), Jv(3), R(3), r1, dA, ww
  integer :: a, b
  gs = 0; hs = 0
  do a = 1, nq
     do b = 1, nq
        call bilin(Pq, xq(a), xq(b), X, Jv)
        ww = wq(a)*wq(b); dA = sqrt(sum(Jv**2))
        R = X - c; r1 = sqrt(sum(R**2))
        gs = gs + ww*dA/(fourpi*r1); hs = hs - ww*sum(R*Jv)/(fourpi*r1**3)
        R(3) = -2*h - X(3) - c(3); r1 = sqrt(sum(R**2))
        gs = gs + ww*dA/(fourpi*r1)
        hs = hs - ww*(R(1)*Jv(1)+R(2)*Jv(2)-R(3)*Jv(3))/(fourpi*r1**3)
     end do
  end do
end subroutine quadGH

subroutine assemble()
  use nl3d_data
  implicit none
  integer :: i, j, a, b, kt
  real(dp) :: X(3), Jv(3), gs, hs, D, Di, ci(3), rowsum
  real(dp) :: t6(6), wt6(6), cr(2,4), u, v, jp, r1, tot, ww
  ! centres and size
  do j = 1, Ntot
     call bilin(Pn(:,:,j), 0.0_dp, 0.0_dp, Pc(:,j), Jv)
     diam(j) = sqrt(sqrt(sum((Pn(3,:,j)-Pn(1,:,j))**2))*sqrt(sum((Pn(4,:,j)-Pn(2,:,j))**2)))
  end do
  !$omp parallel do private(i,j,gs,hs,D,Di,ci) schedule(dynamic)
  do j = 1, Ntot
     do i = 1, Ntot
        ci = Pc(:,j); ci(3) = -2*h - ci(3)
        D = sqrt(sum((Pc(:,i)-Pc(:,j))**2)); Di = sqrt(sum((Pc(:,i)-ci)**2))
        if (i /= j .and. min(D,Di) < near_fac*diam(j)) then
           call quadGH(Pc(:,i), Pn(:,:,j), 8, x8, w8, gs, hs)
        else
           call quadGH(Pc(:,i), Pn(:,:,j), 2, x2, w2, gs, hs)
        end if
        Gm(i,j) = gs; Hm(i,j) = hs
     end do
  end do
  !$omp end parallel do
  ! self panels: direct part by Duffy on 4 triangles (6x6), image part 8x8
  t6 = 0.5_dp*(x6+1); wt6 = 0.5_dp*w6
  cr = reshape([-1.0_dp,-1.0_dp, 1.0_dp,-1.0_dp, 1.0_dp,1.0_dp, -1.0_dp,1.0_dp], [2,4])
  do i = 1, Ntot
     tot = 0
     do kt = 1, 4
        do a = 1, 6
           do b = 1, 6
              u = t6(a)*(cr(1,kt) + t6(b)*(cr(1,mod(kt,4)+1)-cr(1,kt)))
              v = t6(a)*(cr(2,kt) + t6(b)*(cr(2,mod(kt,4)+1)-cr(2,kt)))
              jp = t6(a)*abs(cr(1,kt)*(cr(2,mod(kt,4)+1)-cr(2,kt)) - cr(2,kt)*(cr(1,mod(kt,4)+1)-cr(1,kt)))
              call bilin(Pn(:,:,i), u, v, X, Jv)
              r1 = sqrt(sum((X-Pc(:,i))**2)); ww = wt6(a)*wt6(b)
              tot = tot + ww*jp*sqrt(sum(Jv**2))/(fourpi*r1)
           end do
        end do
     end do
     ! image part only
     gs = 0
     do a = 1, 8
        do b = 1, 8
           call bilin(Pn(:,:,i), x8(a), x8(b), X, Jv)
           ci = X; ci(3) = -2*h - X(3)
           r1 = sqrt(sum((ci-Pc(:,i))**2))
           gs = gs + w8(a)*w8(b)*sqrt(sum(Jv**2))/(fourpi*r1)
           hs = 0
        end do
     end do
     Gm(i,i) = tot + gs
  end do
  ! Hm diagonal from the rigid mode (row sum = 0)
  do i = 1, Ntot
     Hm(i,i) = 0; rowsum = sum(Hm(i,:)); Hm(i,i) = -rowsum
  end do
end subroutine assemble

!-----------------------------------------------------------------------
subroutine paddle_motion(t, xi, xit)
  use nl3d_data
  implicit none
  real(dp), intent(in) :: t
  real(dp), intent(out) :: xi(ny), xit(ny)
  real(dp) :: R, Rd, ph(ny)
  R = 1; Rd = 0
  if (t < tramp) then
     R = 0.5_dp*(1-cos(pi*t/tramp)); Rd = 0.5_dp*pi/tramp*sin(pi*t/tramp)
  end if
  ph = om*t - Kw*sin(theta)*yc
  xi = Sstk*R*cos(ph)*padon
  xit = Sstk*(Rd*cos(ph) - R*om*sin(ph))*padon
end subroutine paddle_motion

subroutine phixx_paddle(phipad, qfs, res)
  ! Phi_xx = -(Phi_yy + Phi_zz) on the paddle (ny columns x nz layers)
  use nl3d_data
  implicit none
  real(dp), intent(in) :: phipad(nz,ny), qfs(nx,ny)
  real(dp), intent(out) :: res(nz,ny)
  real(dp) :: z(nz), PZ(nz+1), zn(nz+1), Fzz(nz), Fyy(nz), F(nz,0:ny+1)
  integer :: c, l
  F(:,1:ny) = phipad; F(:,0) = phipad(:,1); F(:,ny+1) = phipad(:,ny)
  do c = 1, ny
     do l = 1, nz
        z(l) = Pc(3, i_x0 + (c-1)*nz + l)
     end do
     PZ = 0
     PZ(nz+1) = (15*qfs(1,c)-10*qfs(2,c)+3*qfs(3,c))/8
     do l = 2, nz
        PZ(l) = (phipad(l,c)-phipad(l-1,c))/(z(l)-z(l-1))
     end do
     zn(1) = -h
     do l = 2, nz; zn(l) = 0.5_dp*(z(l)+z(l-1)); end do
     zn(nz+1) = z(nz) + (z(nz)-z(nz-1))/2
     do l = 1, nz; Fzz(l) = (PZ(l+1)-PZ(l))/(zn(l+1)-zn(l)); end do
     Fyy = 0
     if (ny >= 3) Fyy = (F(:,c+1)-2*F(:,c)+F(:,c-1))/dy**2
     res(:,c) = -(Fyy+Fzz)
  end do
end subroutine phixx_paddle

subroutine grad2(f, d1, d2, fx, fy)
  ! numpy.gradient(f, d1, d2, edge_order=2)
  use nl3d_data, only: dp, nx, ny
  implicit none
  real(dp), intent(in) :: f(nx,ny), d1, d2
  real(dp), intent(out) :: fx(nx,ny), fy(nx,ny)
  fx(2:nx-1,:) = (f(3:nx,:)-f(1:nx-2,:))/(2*d1)
  fx(1,:)  = (-3*f(1,:)+4*f(2,:)-f(3,:))/(2*d1)
  fx(nx,:) = (3*f(nx,:)-4*f(nx-1,:)+f(nx-2,:))/(2*d1)
  fy(:,2:ny-1) = (f(:,3:ny)-f(:,1:ny-2))/(2*d2)
  fy(:,1)  = (-3*f(:,1)+4*f(:,2)-f(:,3))/(2*d2)
  fy(:,ny) = (3*f(:,ny)-4*f(:,ny-1)+f(:,ny-2))/(2*d2)
end subroutine grad2

subroutine rhs(t, eta, phs, deta, dphi)
  use nl3d_data
  implicit none
  real(dp), intent(in) :: t, eta(nx,ny), phs(nx,ny)
  real(dp), intent(out) :: deta(nx,ny), dphi(nx,ny)
  real(dp) :: xi(ny), xit(ny), qk(Ntot), b0(Ntot), bb(Ntot), x(Ntot), corr(nz,ny), q(nx,ny)
  real(dp) :: ex(nx,ny), ey(nx,ny), px(nx,ny), py(nx,ny), Sg(nx,ny), phz(nx,ny), phx(nx,ny), &
       phy(nx,ny), etk(nx,ny), etab, sf(nz)
  integer :: info, it, c, l, i, j
  call panels(eta)
  call assemble()
  call paddle_motion(t, xi, xit)
  qk = 0
  do c = 1, ny
     qk(i_x0+(c-1)*nz+1 : i_x0+c*nz) = xit(c)
  end do
  Am(:,1:nfs) = -Gm(:,1:nfs); Am(:,nfs+1:Ntot) = Hm(:,nfs+1:Ntot)
  call dgetrf(Ntot, Ntot, Am, Ntot, ipiv, info)
  if (info /= 0) stop 'dgetrf failed'
  ! b0 = -H_FS phi_FS   (FS panel k = (i-1)*ny + j)
  b0 = 0
  do i = 1, nx
     do j = 1, ny
        b0 = b0 - Hm(:,(i-1)*ny+j)*phs(i,j)
     end do
  end do
  bb = b0 + matmul(Gm(:,nfs+1:Ntot), qk(nfs+1:Ntot))
  x = bb
  call dgetrs('N', Ntot, 1, Am, Ntot, ipiv, x, Ntot, info)
  if (paddle_corr == 1) then
     do it = 1, 2
        do i = 1, nx; do j = 1, ny; q(i,j) = x((i-1)*ny+j); end do; end do
        call phixx_paddle(x(nfs+1:nfs+nx0), q, corr)
        bb = qk
        do c = 1, ny
           bb(i_x0+(c-1)*nz+1 : i_x0+c*nz) = qk(i_x0+(c-1)*nz+1 : i_x0+c*nz) + xi(c)*corr(:,c)
        end do
        if (seam == 1) then
           ! -xi_y Phi_y of segmented paddles (Ch.7 (7-14)): seam between columns c and c+1
           do c = 1, ny-1
              sf = -(xi(c+1)-xi(c))*(x(nfs+c*nz+1:nfs+(c+1)*nz) - x(nfs+(c-1)*nz+1:nfs+c*nz))/dy
              bb(i_x0+(c-1)*nz+1 : i_x0+c*nz) = bb(i_x0+(c-1)*nz+1 : i_x0+c*nz) + sf/(2*dy)
              bb(i_x0+c*nz+1 : i_x0+(c+1)*nz) = bb(i_x0+c*nz+1 : i_x0+(c+1)*nz) + sf/(2*dy)
           end do
        end if
        x = b0 + matmul(Gm(:,nfs+1:Ntot), bb(nfs+1:Ntot))
        call dgetrs('N', Ntot, 1, Am, Ntot, ipiv, x, Ntot, info)
     end do
  end if
  do i = 1, nx; do j = 1, ny; q(i,j) = x((i-1)*ny+j); end do; end do
  call grad2(eta, dx, dy, ex, ey)
  call grad2(phs, dx, dy, px, py)
  Sg = 1 + ex**2 + ey**2
  phz = (q*sqrt(Sg) + px*ex + py*ey)/Sg
  phx = px - phz*ex; phy = py - phz*ey
  etk = -q*sqrt(Sg)
  if (damp2 == 1 .and. sum(nu) > 0) then
     etab = sum(nu*eta)/sum(nu)
     deta = etk - nu*(eta-etab)
  else
     deta = etk - nu*eta
  end if
  dphi = g*eta + 0.5_dp*(phx**2+phy**2+phz**2) + phz*etk - nu*phs
  lastcorr_t = t
end subroutine rhs
